// Benchmark of the replication, written from the paper (the authors did not
// publish theirs): Tables I-III, the EPA figure and the shortcut ablation.
// Usage: pd_benchmark calibrate|primitives|polyhedra|cases ...  (run_demo.py)
#include <ccd/ccd.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "create_primitive_mesh.h"
#include "fcl/cvx_collide/epa.h"
#include "fcl/cvx_collide/gjk.h"
#include "fcl/cvx_collide/mpr.h"
#include "fcl/narrowphase/detail/gjk_solver.h"
#include "mpr_variant.h"
#include "retired_epa.h"
#include "retired_gjk.h"
#include "upstream_epa.h"

using Vec = fcl::Vector3<double>;
using Pose = fcl::Transform3<double>;
using Diff = fcl::cvx_collide::MinkowskiDiff<double>;
using Mpr = fcl::cvx_collide::MPR<double>;
using Shape = fcl::ShapeBase<double>;
using ShapePtr = std::shared_ptr<Shape>;
using Rng = std::mt19937_64;
using Clock = std::chrono::steady_clock;
static_assert(sizeof(ccd_real_t) == sizeof(double), "need double libccd");

static const double kPi = 3.14159265358979323846;

// ---------------------------------------------------------------- libccd
// Both shapes are described by the authors' own support functions, so the cost
// of one support evaluation is the same for libccd and for the new algorithm.
static void support0(const void* obj, const ccd_vec3_t* d, ccd_vec3_t* v) {
  const Vec dir = Vec(d->v[0], d->v[1], d->v[2]).normalized();
  const Vec s = static_cast<const Diff*>(obj)->support0(dir);
  ccdVec3Set(v, s[0], s[1], s[2]);
}
static void support1(const void* obj, const ccd_vec3_t* d, ccd_vec3_t* v) {
  const Vec dir = Vec(d->v[0], d->v[1], d->v[2]).normalized();
  const Vec s = static_cast<const Diff*>(obj)->support1(dir);
  ccdVec3Set(v, s[0], s[1], s[2]);
}
static ccd_t makeCcd(double tol) {
  ccd_t ccd;
  CCD_INIT(&ccd);
  ccd.support1 = support0;
  ccd.support2 = support1;
  ccd.max_iterations = 1000;
  ccd.epa_tolerance = tol;
  return ccd;
}
static bool runCcd(const Diff& m, const ccd_t& ccd, double* depth, Vec* dir) {
  ccd_real_t dep = 0;
  ccd_vec3_t d, p;
  if (ccdGJKPenetration(&m, &m, &ccd, &dep, &d, &p) != 0) return false;
  *depth = dep;
  *dir = Vec(d.v[0], d.v[1], d.v[2]);
  return true;
}

static bool runUpstream(const Diff& m, const ccd_t& ccd, double* depth,
                        Vec* dir) {
  return upstreamFclEpa(&m, &ccd, depth, dir->data());
}

// --------------------------------------------------------------- helpers
static Pose randomPose(Rng& rng, double extent) {
  std::uniform_real_distribution<double> u(-extent, extent);
  std::normal_distribution<double> g;
  Eigen::Quaterniond q(g(rng), g(rng), g(rng), g(rng));
  q.normalize();
  Pose p = Pose::Identity();
  p.linear() = q.toRotationMatrix();
  const double x = u(rng), y = u(rng), z = u(rng);
  p.translation() = Vec(x, y, z);
  return p;
}
static Vec randomUnit(Rng& rng) {
  std::normal_distribution<double> g;
  const double x = g(rng), y = g(rng), z = g(rng);
  return Vec(x, y, z).normalized();
}
// Rotate dir by deg about a random axis perpendicular to it (paper, Sec. IV-A)
static Vec disturb(const Vec& dir, double deg, Rng& rng) {
  const Vec axis = dir.cross(randomUnit(rng)).normalized();
  return (Eigen::AngleAxisd(deg * kPi / 180.0, axis) * dir).normalized();
}
static Diff makeDiff(const Shape* a, const Shape* b, const Pose& pose2) {
  Diff m;
  m.shapes[0] = fcl::detail::constructGJKGeometry(a);
  m.shapes[1] = fcl::detail::constructGJKGeometry(b);
  m.support_function = fcl::detail::computeSupport<double>;
  m.interior_function = fcl::detail::computeInterior<double>;
  m.toshape0 = pose2;
  m.toshape1 = pose2.linear().transpose();
  return m;
}
static double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  const std::size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}
static double angleMrad(const Vec& a, const Vec& b) {
  return 1e3 * std::atan2(a.cross(b).norm(), a.dot(b));
}

// Closest points of two segments given by centre, axis and half length, by
// checking the interior solution and the four end points (own closed form)
static Vec segmentDiff(const Vec& c1, const Vec& u1, double h1, const Vec& c2,
                       const Vec& u2, double h2) {
  const Vec w = c2 - c1;
  const double b = u1.dot(u2), det = 1.0 - b * b;
  auto clamp = [](double x, double h) { return std::max(-h, std::min(h, x)); };
  Vec best = w;
  double best_d = 1e300;
  auto tryPair = [&](double s, double t) {
    const Vec d = w + t * u2 - s * u1;
    if (d.squaredNorm() < best_d) {
      best_d = d.squaredNorm();
      best = d;
    }
  };
  if (det > 1e-14) {
    const double s = (w.dot(u1) - b * w.dot(u2)) / det;
    const double t = (b * w.dot(u1) - w.dot(u2)) / det;
    if (std::abs(s) <= h1 && std::abs(t) <= h2) tryPair(s, t);
  }
  for (double s : {-h1, h1}) tryPair(s, clamp((s * u1 - w).dot(u2), h2));
  for (double t : {-h2, h2}) tryPair(clamp((w + t * u2).dot(u1), h1), t);
  return best;
}

struct PairSpec {
  const char* name;
  ShapeDesc a, b;
};
static double halfLen(const ShapeDesc& s) { return s.kind == 1 ? s.lz / 2 : 0; }

static ShapePtr makeShape(const ShapeDesc& d) {
  if (d.kind == 0) return std::make_shared<fcl::Sphere<double>>(d.r);
  if (d.kind == 1) return std::make_shared<fcl::Capsule<double>>(d.r, d.lz);
  return std::make_shared<fcl::Convex<double>>(
      fcl::test::makeSphereConvexUV<double>(d.r, d.n, d.n));
}

struct Case {
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW
  Diff diff;
  Pose pose;
  Vec gt_dir;
  double gt_depth;
};
using Cases = std::vector<Case, Eigen::aligned_allocator<Case>>;

static Cases primitiveCases(const PairSpec& spec, const Shape* a,
                            const Shape* b, std::size_t n, Rng& rng) {
  Cases cases;
  while (cases.size() < n) {
    Case c;
    c.pose = randomPose(rng, 1.0);
    const Vec d = segmentDiff(Vec::Zero(), Vec::UnitZ(), halfLen(spec.a),
                              c.pose.translation(), c.pose.linear().col(2),
                              halfLen(spec.b));
    c.gt_depth = spec.a.r + spec.b.r - d.norm();
    if (c.gt_depth <= 0 || d.norm() <= 0) continue;
    c.gt_dir = d.normalized();
    c.diff = makeDiff(a, b, c.pose);
    cases.push_back(c);
  }
  return cases;
}

static const ShapeDesc kSphere{0, 0.5, 0, 0};
static const ShapeDesc kCapsule{1, 0.5, 1.0, 0};
static const PairSpec kPairs[3] = {{"sphere-sphere", kSphere, kSphere},
                                   {"capsule-capsule", kCapsule, kCapsule},
                                   {"sphere-capsule", kSphere, kCapsule}};

struct ErrorStat {
  double sum = 0, dir_sum = 0;
  std::vector<double> all;
  long fail = 0, local = 0;
  void add(bool ok, double err, double dir_err) {
    if (!ok) {
      fail++;
      return;
    }
    sum += std::abs(err);
    dir_sum += dir_err;
    all.push_back(std::abs(err));
    if (std::abs(err) > 1e-4) local++;
  }
  double mean() const { return 1e6 * sum / all.size(); }
  double dirMean() const { return dir_sum / all.size(); }
  double med() const { return 1e6 * median(all); }
};
static void printStat(const char* pair, const char* method,
                      const ErrorStat& s) {
  std::printf("ACC,%s,%s,%.4f,%.4f,%.4f,%ld,%ld,%zu\n", pair, method, s.mean(),
              s.med(), s.dirMean(), s.fail, s.local, s.all.size() + s.fail);
}

// Time all methods, interleaved in rotating order, several repetitions.
static std::vector<double> timeAll(
    const std::vector<std::function<void()>>& methods, std::size_t n,
    int reps) {
  std::vector<std::vector<double>> t(methods.size());
  for (int r = 0; r < reps; r++) {
    for (std::size_t k = 0; k < methods.size(); k++) {
      const std::size_t m = (k + r) % methods.size();
      const auto t0 = Clock::now();
      methods[m]();
      const auto t1 = Clock::now();
      t[m].push_back(
          std::chrono::duration<double, std::micro>(t1 - t0).count() / n);
    }
  }
  std::vector<double> out;
  for (auto& v : t) out.push_back(median(v));
  return out;
}

static volatile double g_sink = 0;

// --------------------------------------------------------------- commands
using CcdRunner = bool (*)(const Diff&, const ccd_t&, double*, Vec*);

// Loosest tolerance with median depth error <= 2 um in the three pairs
static double calibrateOne(const char* name, CcdRunner runner,
                           const std::vector<double>& grid, std::size_t n,
                           unsigned seed) {
  for (double tol : grid) {
    bool good = true;
    for (const auto& spec : kPairs) {
      Rng rng(seed);
      auto a = makeShape(spec.a), b = makeShape(spec.b);
      const auto cases = primitiveCases(spec, a.get(), b.get(), n, rng);
      const ccd_t ccd = makeCcd(tol);
      ErrorStat s;
      for (const auto& c : cases) {
        double depth = 0;
        Vec dir = Vec::Zero();
        const bool ok = runner(c.diff, ccd, &depth, &dir);
        s.add(ok, depth - c.gt_depth, angleMrad(dir, c.gt_dir));
      }
      std::printf("CAL,%s,%g,%s,%.4f,%.4f,%.4f,%ld,%ld\n", name, tol,
                  spec.name, s.mean(), s.med(), s.dirMean(), s.fail, s.local);
      std::fflush(stdout);
      if (s.med() > 2.0) good = false;
    }
    if (good) return tol;
  }
  return 0;
}

static int calibrate(std::size_t n, unsigned seed) {
  const double t1 = calibrateOne(
      "libccd", runCcd,
      {1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13, 1e-14}, n, seed);
  const double t2 =
      calibrateOne("fclEPA", runUpstream,
                   {1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8}, n, seed);
  std::printf("CHOSEN,%g,%g\n", t1, t2);
  return t1 > 0 && t2 > 0 ? 0 : 1;
}

static int primitives(std::size_t n, int reps, unsigned seed, double tol,
                      double tol_up) {
  const double angles[3] = {5, 25, 45};
  for (const auto& spec : kPairs) {
    Rng rng(seed);
    auto a = makeShape(spec.a), b = makeShape(spec.b);
    const auto cases = primitiveCases(spec, a.get(), b.get(), n, rng);
    const ccd_t ccd = makeCcd(tol);
    const ccd_t ccd_up = makeCcd(tol_up);
    const Mpr mpr(1000, 1e-6);
    const fcl::cvx_collide::GJK<double> gjk2(1000, 1e-6);
    const fcl::cvx_collide::EPA<double> epa2(1000, 1000, 1e-6);

    std::vector<std::vector<Vec>> guess(3);
    for (int k = 0; k < 3; k++)
      for (const auto& c : cases)
        guess[k].push_back(disturb(c.gt_dir, angles[k], rng));

    for (int k = 0; k < 3; k++) {
      ErrorStat s;
      for (std::size_t i = 0; i < n; i++) {
        Mpr::IncrementalMinimumPenetrationData d;
        const auto st = mpr.IncrementalMinimumPenetrationDistance(
            cases[i].diff, guess[k][i], d);
        s.add(st == Mpr::IncrementalPenetrationStatus::OK,
              d.minimum_penetration - cases[i].gt_depth,
              angleMrad(d.penetration_direction, cases[i].gt_dir));
      }
      printStat(spec.name, ("ours" + std::to_string(int(angles[k]))).c_str(),
                s);
    }
    ErrorStat sc, se, su;
    for (const auto& c : cases) {
      double depth = 0;
      Vec dir = Vec::Zero();
      const bool ok = runCcd(c.diff, ccd, &depth, &dir);
      sc.add(ok, depth - c.gt_depth, angleMrad(dir, c.gt_dir));
      const bool ok3 = runUpstream(c.diff, ccd_up, &depth, &dir);
      su.add(ok3, depth - c.gt_depth, angleMrad(dir, c.gt_dir));
      fcl::cvx_collide::GJKSimplex<double> sx;
      Vec p0, p1;
      bool ok2 = gjk2.Evaluate(c.diff, sx) ==
                 fcl::cvx_collide::GJK_Status::Intersect;
      ok2 = ok2 && epa2.Evaluate(sx, c.diff, &depth, &p0, &p1) ==
                       fcl::cvx_collide::EPA_Status::OK;
      se.add(ok2, depth - c.gt_depth, angleMrad(p0 - p1, c.gt_dir));
    }
    printStat(spec.name, "libccd", sc);
    printStat(spec.name, "newEPA", se);
    printStat(spec.name, "fclEPA", su);

    std::vector<std::function<void()>> methods;
    for (int k = 0; k < 3; k++)
      methods.push_back([&, k]() {
        double acc = 0;
        for (std::size_t i = 0; i < n; i++) {
          Mpr::IncrementalMinimumPenetrationData d;
          mpr.IncrementalMinimumPenetrationDistance(cases[i].diff, guess[k][i],
                                                    d);
          acc += d.minimum_penetration;
        }
        g_sink = acc;
      });
    methods.push_back([&]() {
      double acc = 0, depth = 0;
      Vec dir;
      for (const auto& c : cases)
        if (runCcd(c.diff, ccd, &depth, &dir)) acc += depth;
      g_sink = acc;
    });
    methods.push_back([&]() {
      double acc = 0;
      for (const auto& c : cases) acc += ccdGJKIntersect(&c.diff, &c.diff, &ccd);
      g_sink = acc;
    });
    methods.push_back([&]() {
      double acc = 0, depth = 0;
      for (const auto& c : cases) {
        fcl::cvx_collide::GJKSimplex<double> sx;
        if (gjk2.Evaluate(c.diff, sx) ==
            fcl::cvx_collide::GJK_Status::Intersect) {
          epa2.Evaluate(sx, c.diff, &depth, nullptr, nullptr);
          acc += depth;
        }
      }
      g_sink = acc;
    });
    methods.push_back([&]() {
      double acc = 0, depth = 0;
      Vec dir;
      for (const auto& c : cases)
        if (runUpstream(c.diff, ccd_up, &depth, &dir)) acc += depth;
      g_sink = acc;
    });
    const auto t = timeAll(methods, n, reps);
    std::printf("TIME,%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n", spec.name,
                t[0], t[1], t[2], t[3], t[4], t[5], t[6]);
    std::fflush(stdout);
  }
  return 0;
}

static int polyhedra(std::size_t n, int reps, unsigned seed, double tol,
                     double tol_up) {
  for (int k : {6, 7, 10, 15, 17, 20, 25, 30, 35, 40, 45, 50}) {
    const ShapeDesc poly{2, 0.5, 0, k};
    Rng rng(seed);
    auto a = makeShape(poly), b = makeShape(kCapsule);
    const ccd_t ccd = makeCcd(tol), ccd_up = makeCcd(tol_up);
    std::unique_ptr<VariantBase> with(makeWithShortcut(poly, kCapsule));
    std::unique_ptr<VariantBase> without(makeNoShortcut(poly, kCapsule));
    std::vector<Diff, Eigen::aligned_allocator<Diff>> diffs;
    std::vector<Vec> g5, g45;
    std::vector<double> ref;
    while (diffs.size() < n) {
      const Pose p = randomPose(rng, 1.0);
      Diff m = makeDiff(a.get(), b.get(), p);
      double depth;
      Vec dir;
      if (!runUpstream(m, ccd_up, &depth, &dir)) continue;
      dir.normalize();
      diffs.push_back(m);
      ref.push_back(depth);
      g5.push_back(disturb(dir, 5, rng));
      g45.push_back(disturb(dir, 45, rng));
      double pose[12];
      for (int r = 0; r < 3; r++)
        for (int c = 0; c < 4; c++) pose[4 * r + c] = p.matrix()(r, c);
      with->addPose(pose);
      without->addPose(pose);
    }
    long cw = 0, cwo = 0, fail = 0, fail_ns = 0, larger = 0, larger_ns = 0;
    for (std::size_t i = 0; i < n; i++) {
      cw += with->countSupports(i, g45[i].data(), true);
      cwo += without->countSupports(i, g45[i].data(), false);
      const auto r1 = with->run(i, g45[i].data(), true);
      const auto r2 = without->run(i, g45[i].data(), false);
      fail += !r1.ok + !with->run(i, g5[i].data(), true).ok;
      fail_ns += !r2.ok;
      larger += r1.depth > ref[i] + 1e-4;
      larger_ns += r2.depth > ref[i] + 1e-4;
    }
    auto runner = [&](const VariantBase* v, const std::vector<Vec>& g,
                      bool conv) {
      return [&g, v, conv, n]() {
        double acc = 0;
        for (std::size_t i = 0; i < n; i++)
          acc += v->run(i, g[i].data(), conv).depth;
        g_sink = acc;
      };
    };
    std::vector<std::function<void()>> methods{
        runner(with.get(), g5, true), runner(with.get(), g45, true),
        runner(without.get(), g45, false),
        [&]() {
          double acc = 0, depth = 0;
          Vec dir;
          for (const auto& m : diffs)
            if (runCcd(m, ccd, &depth, &dir)) acc += depth;
          g_sink = acc;
        },
        [&]() {
          double acc = 0;
          for (const auto& m : diffs) acc += ccdGJKIntersect(&m, &m, &ccd);
          g_sink = acc;
        },
        [&]() {
          double acc = 0, depth = 0;
          Vec dir;
          for (const auto& m : diffs)
            if (runUpstream(m, ccd_up, &depth, &dir)) acc += depth;
          g_sink = acc;
        }};
    const auto t = timeAll(methods, n, reps);
    const int nv = k * (k - 1) + 2;
    std::printf("POLY,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.3f,%.3f,%ld,%ld,%ld,%ld,"
                "%.4f\n",
                nv, t[0], t[1], t[2], t[3], t[4], double(cw) / n,
                double(cwo) / n, fail, fail_ns, larger, larger_ns, t[5]);
    std::fflush(stdout);
  }
  return 0;
}

// Shape file: number of shapes, then per shape: name kind r lz nv nf, vertices
// and triangles (kind 0 sphere, 1 capsule, 3 box with half sizes, 4 convex).
struct NamedShape {
  std::string name;
  ShapePtr shape;
};
static std::vector<NamedShape> readShapes(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  int count = 0;
  in >> count;
  std::vector<NamedShape> out;
  for (int s = 0; s < count; s++) {
    NamedShape ns;
    int kind = 0, nv = 0, nf = 0;
    double r = 0, lz = 0;
    in >> ns.name >> kind >> r >> lz >> nv >> nf;
    auto vs = std::make_shared<std::vector<Vec>>(nv);
    for (auto& v : *vs) in >> v[0] >> v[1] >> v[2];
    auto fs = std::make_shared<std::vector<int>>();
    for (int f = 0; f < nf; f++) {
      int i = 0, j = 0, k = 0;
      in >> i >> j >> k;
      fs->insert(fs->end(), {3, i, j, k});
    }
    if (!in) throw std::runtime_error("bad shape file");
    if (kind == 0) {
      ns.shape = std::make_shared<fcl::Sphere<double>>(r);
    } else if (kind == 1) {
      ns.shape = std::make_shared<fcl::Capsule<double>>(r, lz);
    } else if (kind == 3) {
      const Vec e = 2.0 * (*vs)[0].cwiseAbs();
      ns.shape = std::make_shared<fcl::Box<double>>(e[0], e[1], e[2]);
    } else {
      ns.shape = std::make_shared<fcl::Convex<double>>(vs, nf, fs, true);
    }
    out.push_back(ns);
  }
  return out;
}

static double runMpr(const Mpr& mpr, const Diff& m, const Vec& guess,
                     Vec* dir) {
  Mpr::IncrementalMinimumPenetrationData d;
  if (mpr.IncrementalMinimumPenetrationDistance(m, guess, d) !=
      Mpr::IncrementalPenetrationStatus::OK)
    return -1;
  *dir = d.penetration_direction;
  return d.minimum_penetration;
}

// Random colliding poses of every listed pair of the shape file, and the
// result of each method. The exact depth is computed later by exact_depth.py.
static int casesCommand(const std::string& shapes_path,
                        const std::string& out_path, std::size_t n,
                        unsigned seed, double tol, double tol_up) {
  const auto shapes = readShapes(shapes_path);
  std::ofstream out(out_path);
  out.precision(17);
  out << "a,b,r00,r01,r02,tx,r10,r11,r12,ty,r20,r21,r22,tz,ours5,ours45,"
         "ours_centroid,ours_random,dx,dy,dz,libccd,fclepa,newepa,"
         "retiredepa\n";
  Rng rng(seed);
  const Mpr mpr(1000, 1e-6);
  const ccd_t ccd = makeCcd(tol), ccd_up = makeCcd(tol_up);
  const fcl::cvx_collide::GJK<double> gjk2(1000, 1e-6);
  const fcl::cvx_collide::EPA<double> epa2(1000, 1000, 1e-6);
  for (std::size_t s = 0; s + 1 < shapes.size(); s += 2) {
    const auto &a = shapes[s], &b = shapes[s + 1];
    std::size_t done = 0;
    while (done < n) {
      const Pose p = randomPose(rng, 1.0);
      const Diff m = makeDiff(a.shape.get(), b.shape.get(), p);
      double dc = -1, du = -1;
      Vec dir = Vec::Zero();
      if (!runCcd(m, ccd, &dc, &dir)) dc = -1;
      if (!runUpstream(m, ccd_up, &du, &dir)) du = -1;
      if (dc < 0 && du < 0) continue;  // not in collision
      if (du < 0) dir = p.translation();
      dir.normalize();
      Vec d, d45 = Vec::Zero();
      const double o5 = runMpr(mpr, m, disturb(dir, 5, rng), &d);
      const double o45 = runMpr(mpr, m, disturb(dir, 45, rng), &d45);
      const double oc = runMpr(mpr, m, p.translation().normalized(), &d);
      const double orr = runMpr(mpr, m, randomUnit(rng), &d);
      double e2 = -1, er = -1;
      fcl::cvx_collide::GJKSimplex<double> sx;
      if (gjk2.Evaluate(m, sx) == fcl::cvx_collide::GJK_Status::Intersect) {
        if (epa2.Evaluate(sx, m, &e2, nullptr, nullptr) !=
            fcl::cvx_collide::EPA_Status::OK)
          e2 = -1;
      }
      fcl::detail::GJK<double> gjk(1000, 1e-6);
      if (gjk.evaluate(m, dir) == fcl::detail::GJK<double>::Inside) {
        fcl::detail::EPA<double> epa(256, 256, 1000, 1e-6);
        // the other states (InvalidHull ...) mean that it stopped early
        if (epa.evaluate(gjk, dir) == fcl::detail::EPA<double>::AccuracyReached)
          er = epa.depth;
      }
      out << a.name << ',' << b.name;
      for (int r = 0; r < 3; r++)
        for (int c = 0; c < 4; c++) out << ',' << p.matrix()(r, c);
      out << ',' << o5 << ',' << o45 << ',' << oc << ',' << orr << ','
          << d45[0] << ',' << d45[1] << ',' << d45[2] << ',' << dc << ',' << du << ',' << e2
          << ',' << er << '\n';
      done++;
    }
  }
  return 0;
}

int main(int argc, char** argv) {
  const std::string cmd = argc > 1 ? argv[1] : "";
  if (cmd == "calibrate" && argc == 4)
    return calibrate(std::stoul(argv[2]), std::stoul(argv[3]));
  if (cmd == "primitives" && argc == 7)
    return primitives(std::stoul(argv[2]), std::stoi(argv[3]),
                      std::stoul(argv[4]), std::stod(argv[5]),
                      std::stod(argv[6]));
  if (cmd == "polyhedra" && argc == 7)
    return polyhedra(std::stoul(argv[2]), std::stoi(argv[3]),
                     std::stoul(argv[4]), std::stod(argv[5]),
                      std::stod(argv[6]));
  if (cmd == "cases" && argc == 8)
    return casesCommand(argv[2], argv[3], std::stoul(argv[4]),
                        std::stoul(argv[5]), std::stod(argv[6]),
                        std::stod(argv[7]));
  std::cerr << "usage: pd_benchmark calibrate N SEED | primitives N REPS SEED "
               "TOL TOL_FCL | polyhedra N REPS SEED TOL TOL_FCL | cases "
               "SHAPES OUT N SEED TOL TOL_FCL\n";
  return 2;
}

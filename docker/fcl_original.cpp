// Replication helper: depth of the same cases by the original FCL (Ubuntu
// package), solver GST_LIBCCD: fcl::collide (closed forms or MPR) and signed
// fcl::distance (closed forms or EPA). Reads the shape and the case file.
#include <fcl/fcl.h>

#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using Vec = fcl::Vector3<double>;
using Geometry = std::shared_ptr<fcl::CollisionGeometry<double>>;

int main(int argc, char** argv) {
  if (argc != 4) {
    std::cerr << "usage: fcl_original SHAPES CASES OUT\n";
    return 2;
  }
  std::map<std::string, Geometry> shapes;
  std::ifstream in(argv[1]);
  int count = 0;
  in >> count;
  for (int s = 0; s < count; s++) {
    std::string name;
    int kind = 0, nv = 0, nf = 0;
    double r = 0, lz = 0;
    in >> name >> kind >> r >> lz >> nv >> nf;
    auto vs = std::make_shared<std::vector<Vec>>(nv);
    for (auto& v : *vs) in >> v[0] >> v[1] >> v[2];
    auto fs = std::make_shared<std::vector<int>>();
    for (int f = 0; f < nf; f++) {
      int i = 0, j = 0, k = 0;
      in >> i >> j >> k;
      fs->insert(fs->end(), {3, i, j, k});
    }
    if (kind == 0) {
      shapes[name] = std::make_shared<fcl::Sphere<double>>(r);
    } else if (kind == 1) {
      shapes[name] = std::make_shared<fcl::Capsule<double>>(r, lz);
    } else if (kind == 3) {
      const Vec e = 2.0 * (*vs)[0].cwiseAbs();
      shapes[name] = std::make_shared<fcl::Box<double>>(e[0], e[1], e[2]);
    } else {
      shapes[name] = std::make_shared<fcl::Convex<double>>(vs, nf, fs, true);
    }
  }
  std::ifstream cases(argv[2]);
  std::ofstream out(argv[3]);
  out.precision(17);
  std::string line;
  std::getline(cases, line);  // header
  while (std::getline(cases, line)) {
    std::stringstream ss(line);
    std::string a, b, item;
    std::getline(ss, a, ',');
    std::getline(ss, b, ',');
    fcl::Transform3<double> p = fcl::Transform3<double>::Identity();
    for (int r = 0; r < 3; r++)
      for (int c = 0; c < 4; c++) {
        std::getline(ss, item, ',');
        p.matrix()(r, c) = std::stod(item);
      }
    fcl::CollisionRequest<double> req(1, true);
    req.gjk_solver_type = fcl::GST_LIBCCD;
    fcl::CollisionResult<double> res;
    double depth = -1;
    try {
      fcl::collide(shapes.at(a).get(), fcl::Transform3<double>::Identity(),
                   shapes.at(b).get(), p, req, res);
      if (res.isCollision()) depth = res.getContact(0).penetration_depth;
    } catch (const std::exception&) {
      depth = -2;
    }
    double signed_depth = -1;
    try {
      fcl::DistanceRequest<double> dreq(true, true);
      dreq.gjk_solver_type = fcl::GST_LIBCCD;
      fcl::DistanceResult<double> dres;
      fcl::distance(shapes.at(a).get(), fcl::Transform3<double>::Identity(),
                    shapes.at(b).get(), p, dreq, dres);
      signed_depth = -dres.min_distance;
    } catch (const std::exception&) {
      signed_depth = -2;  // FCL throws when its EPA fails
    }
    out << depth << ',' << signed_depth << '\n';
  }
  return 0;
}

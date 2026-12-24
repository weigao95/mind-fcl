// Replication helper (not by the authors). Compiled twice, see CMakeLists.txt.
// The second time "fcl" is a macro for another namespace name, so that both
// versions of the header templates can live in one program.
#include "mpr_variant.h"

#include <memory>

#include "create_primitive_mesh.h"
#include "fcl/cvx_collide/mpr.h"
#include "fcl/narrowphase/detail/gjk_solver.h"

namespace {

using Diff = fcl::cvx_collide::MinkowskiDiff<double>;
using Mpr = fcl::cvx_collide::MPR<double>;

std::unique_ptr<fcl::ShapeBase<double>> makeShape(const ShapeDesc& d) {
  using Ptr = std::unique_ptr<fcl::ShapeBase<double>>;
  if (d.kind == 0) return Ptr(new fcl::Sphere<double>(d.r));
  if (d.kind == 1) return Ptr(new fcl::Capsule<double>(d.r, d.lz));
  return Ptr(new fcl::Convex<double>(
      fcl::test::makeSphereConvexUV<double>(d.r, d.n, d.n)));
}

class Variant : public VariantBase {
 public:
  Variant(const ShapeDesc& a, const ShapeDesc& b)
      : a_(makeShape(a)), b_(makeShape(b)), mpr_(1000, 1e-6) {}

  void addPose(const double* p) override {
    Diff m;
    m.shapes[0] = fcl::detail::constructGJKGeometry(a_.get());
    m.shapes[1] = fcl::detail::constructGJKGeometry(b_.get());
    m.support_function = fcl::detail::computeSupport<double>;
    m.interior_function = fcl::detail::computeInterior<double>;
    m.toshape0.setIdentity();
    for (int r = 0; r < 3; r++)
      for (int c = 0; c < 4; c++) m.toshape0.matrix()(r, c) = p[4 * r + c];
    m.toshape1 = m.toshape0.linear().transpose();
    diffs_.push_back(m);
  }

  VariantResult run(std::size_t i, const double* dir,
                    bool return_on_converge) const override {
    return runOn(diffs_[i], dir, return_on_converge);
  }

  long countSupports(std::size_t i, const double* dir,
                     bool return_on_converge) const override {
    Diff m = diffs_[i];
    long calls = 0;
    m.support_function = [&calls](
                             const fcl::cvx_collide::GJKGeometryData<double>& g,
                             const fcl::Vector3<double>& d) {
      calls++;
      return fcl::detail::computeSupport<double>(g, d);
    };
    runOn(m, dir, return_on_converge);
    return calls / 2;  // each evaluation queries both shapes
  }

 private:
  VariantResult runOn(const Diff& m, const double* dir, bool conv) const {
    Mpr::IncrementalMinimumPenetrationData data;
    const fcl::Vector3<double> d(dir[0], dir[1], dir[2]);
    const auto status =
        mpr_.IncrementalMinimumPenetrationDistance(m, d, data, conv);
    VariantResult r;
    r.ok = status == Mpr::IncrementalPenetrationStatus::OK;
    r.depth = data.minimum_penetration;
    for (int k = 0; k < 3; k++) r.dir[k] = data.penetration_direction[k];
    return r;
  }

  std::unique_ptr<fcl::ShapeBase<double>> a_, b_;
  Mpr mpr_;
  std::vector<Diff, Eigen::aligned_allocator<Diff>> diffs_;
};

}  // namespace

VariantBase* VARIANT_FACTORY(const ShapeDesc& a, const ShapeDesc& b) {
  return new Variant(a, b);
}

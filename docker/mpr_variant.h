// Replication helper (not by the authors): one interface to the incremental
// penetration algorithm, compiled twice, with the released header and with a
// copy in which the shortcut of Sec. III-D of the paper is disabled.
#pragma once
#include <vector>

struct ShapeDesc {
  // kind 0: sphere (r), 1: capsule (r, lz), 2: UV sphere (r, n slices/stacks)
  int kind;
  double r;
  double lz;
  int n;
};

struct VariantResult {
  bool ok;
  double depth;
  double dir[3];
};

class VariantBase {
 public:
  virtual ~VariantBase() = default;
  // pose: 3x4 row-major pose of shape 2 in the frame of shape 1
  virtual void addPose(const double* pose) = 0;
  virtual VariantResult run(std::size_t i, const double* dir,
                            bool return_on_converge) const = 0;
  // Same, but returns the number of Minkowski-difference support evaluations
  virtual long countSupports(std::size_t i, const double* dir,
                             bool return_on_converge) const = 0;
};

VariantBase* makeWithShortcut(const ShapeDesc& a, const ShapeDesc& b);
VariantBase* makeNoShortcut(const ShapeDesc& a, const ShapeDesc& b);

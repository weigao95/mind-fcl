// Compiled against the original FCL headers (Ubuntu package) with "fcl"
// renamed, because mind-fcl uses the same namespace.
#include "upstream_epa.h"

#include <exception>
#include <stdexcept>
#include <string>

#include "fcl/narrowphase/detail/convexity_based_algorithm/gjk_libccd.h"

// The one compiled function that the header needs from libfcl
namespace fcl {
namespace detail {
void ThrowFailedAtThisConfiguration(const std::string& message, const char*,
                                    const char*, int) {
  throw std::runtime_error(message);
}
}  // namespace detail
}  // namespace fcl

bool upstreamFclEpa(const void* obj, const ccd_t* ccd, double* depth,
                    double* dir) {
  try {
    ccd_vec3_t p1, p2;
    const double d = fcl::detail::libccd_extension::ccdGJKSignedDist(
        obj, obj, ccd, &p1, &p2);
    if (d >= 0) return false;
    *depth = -d;
    for (int i = 0; i < 3; i++) dir[i] = (p1.v[i] - p2.v[i]) / -d;
    return true;
  } catch (const std::exception&) {
    return false;  // FCL throws when its EPA cannot go on
  }
}

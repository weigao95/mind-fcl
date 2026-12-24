// Replication helper: the corrected libccd EPA of the original FCL 0.7.
#pragma once
#include <ccd/ccd.h>

// obj is passed to the support functions of ccd. Returns false on failure.
// dir * depth is the displacement of the second shape that separates the pair.
bool upstreamFclEpa(const void* obj, const ccd_t* ccd, double* depth,
                    double* dir);

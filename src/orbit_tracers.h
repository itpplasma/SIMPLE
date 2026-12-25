// What simple_simd_create and simple_fo_create return.
#ifndef SIMPLE_ORBIT_TRACERS_H
#define SIMPLE_ORBIT_TRACERS_H

#include <vector>

#include "bspline_form.h"
#include "orbit_simd_params.h"

struct GcTracer {
  BsplineForm form;
  std::vector<float> nodes;
  SimdField field;
};

struct FoTracer {
  std::vector<float> nodes;
  FoField field;
};

#endif

// The field as the vector kernels of orbit_simd_kernels.cpp read it.
#ifndef SIMPLE_ORBIT_SIMD_PARAMS_H
#define SIMPLE_ORBIT_SIMD_PARAMS_H

#include "orbit_fo_simd.h"
#include "orbit_simd.h"

struct SimdProfile {
  const double *coeff;
  int num_points;
  double x_min, h_step;
};

struct SimdField {
  int kind;
  SimdProfile aphi, bcov;
  const float *nodes;
  const double *profiles;
  int num_points[3], node_count[2];
  double x_min[3], inv_h_step[3];
  float mean[8];
  double torflux, potential_slope, phi_period, rmax;
  // Below r_double the step is taken in double precision, which continues it across the
  // axis. momentum is the flux by which p_phi ro0 is scaled in the convergence test.
  double r_double, momentum;
};

// The chart relative to `origin` and |B| in cubic B-spline form, and dtheta/dphi of the
// field lines in grid.aphi.
struct FoField {
  SimdField grid;
  double origin[3];
  double direction;
  bool pauli;
};

using FoTrace = void (*)(const FoField &, const simple_trace_callbacks &, void *);
using SimdTrace = void (*)(const SimdField &, const simple_trace_callbacks &, void *);

#define SIMPLE_SIMD_DECLARE(isa) \
  namespace isa {                \
  extern const int kLanes;       \
  extern const SimdTrace kTrace; \
  extern const FoTrace kFoTrace; \
  }
SIMPLE_SIMD_DECLARE(simd_baseline)
SIMPLE_SIMD_DECLARE(simd_avx2)
SIMPLE_SIMD_DECLARE(simd_avx512)

#endif

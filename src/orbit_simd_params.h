// The field as the vector kernels of orbit_simd_kernels.cpp read it.
#ifndef SIMPLE_ORBIT_SIMD_PARAMS_H
#define SIMPLE_ORBIT_SIMD_PARAMS_H

#include "trace_types.h"
#include "address_space.h"

// Collisions of the markers with the background: rows over the radius with strength,
// v0/v_thermal, E0/T, the logarithm of the ratio of the classical and the quantum impact
// parameter at v0 and the inverse Coulomb logarithm of three species, and the smallest
// thermal speed over v0.
CONSTANT int kCollisionColumns = 16;
using CollisionTable = simple_collision_table;

struct SimdProfile {
  TABLE const double *coeff;
  int num_points;
  double x_min, h_step;
};

struct SimdField {
  int kind;
  SimdProfile aphi, bcov;
  TABLE const float *nodes;
  TABLE const double *profiles;
  int num_points[3], node_count[2];
  double x_min[3], inv_h_step[3];
  float mean[8];
  double torflux, potential_slope, phi_period, rmax;
  // Below r_double the step is taken in double precision, which continues it across the
  // axis. momentum is the flux by which p_phi ro0 is scaled in the convergence test.
  double r_double, momentum;
  CollisionTable collisions;
};

// The chart relative to `origin` and |B| in cubic B-spline form, and dtheta/dphi of the
// field lines in grid.aphi.
struct FoField {
  SimdField grid;
  double origin[3];
  double direction;
  bool pauli;
};

#endif

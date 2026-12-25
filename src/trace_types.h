/* Markers, collision table and kinds of field that the tracers share with the kernels of
   every device. */
#ifndef SIMPLE_TRACE_TYPES_H
#define SIMPLE_TRACE_TYPES_H

#ifndef __METAL_VERSION__
#include <stdint.h>
#endif

#include "address_space.h"

enum {
  SIMPLE_FIELD_BOOZER = 0,
  SIMPLE_FIELD_FLUX = 1,
  SIMPLE_FIELD_MEISS = 2,
  SIMPLE_FIELD_ALBERT = 3,
  SIMPLE_FIELD_GENERAL = 4,
};

/* Guiding centre. */
struct simple_simd_marker {
  double z[4]; /* r, theta, phi, p_phi. r is an extrapolation, p_theta decides it. */
  double pth, mu, ro0, dt;
  int64_t id; /* selects the random numbers of the collisions */
};

/* Full orbit or Pauli particle. */
struct simple_fo_marker {
  double x[3], v[3];
  double u[3];      /* flux coordinates (rho, theta, phi) of the last push */
  double dv[3];     /* change of v in the last step, for Pauli particles */
  double dt, qm;    /* step, and gyrofrequency per unit of |B| */
  double mu, vperp; /* mirror force per unit of grad |B|, limit of the odd-even mode */
  int64_t history;  /* number of steps before, up to 2 */
  int64_t id;       /* selects the random numbers of the collisions */
};

/* Collisions with the background, tabulated over the radius (see CollisionTable). They act
   after every `interval` steps and after the last one, never if interval is 0. */
struct simple_collision_table {
  TABLE const float *rows;
  int num_points, interval;
  int mode; /* 1 full operator, 2 without pitch scattering, 3 drag only, 4 pitch scattering
               only, 5 Lorentz operator of constant rate */
  double x_min, inv_h_step;
  double lorentz_rate;
  double substep_fraction; /* largest relative change of the velocity in a substep */
  double thermal_stop;     /* E/T of the first species below which a trace ends */
  int64_t seed;
};

#endif

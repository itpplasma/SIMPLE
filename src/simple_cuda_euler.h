#ifndef SIMPLE_CUDA_EULER_H
#define SIMPLE_CUDA_EULER_H

#include <stddef.h>
#include <stdint.h>

#include "spline_field.h"

#ifdef __cplusplus
extern "C" {
#endif

enum {
  SIMPLE_CUDA_EULER_PROFILE_ALLOCATE = 0,
  SIMPLE_CUDA_EULER_PROFILE_UPLOAD = 1,
  SIMPLE_CUDA_EULER_PROFILE_KERNEL = 2,
  SIMPLE_CUDA_EULER_PROFILE_DOWNLOAD = 3,
  SIMPLE_CUDA_EULER_PROFILE_TOTAL = 4,
  SIMPLE_CUDA_EULER_PROFILE_COUNT = 5,
};

/* Per-particle real state, structure of arrays state[field*n + i] in this
   order: z(1:4), pthold, pth, dt, atol, rtol, warning_factor, mu, ro0,
   hist_dt, hist_z(1:4), hist_dz(1:4,1), hist_dz(1:4,2), A_phi, H at the start (set by
   the Runge-Kutta step). The integer state is
   istate[i] = ntau, istate[n + i] = nhist. */
enum { SIMPLE_CUDA_EULER_STATE_COUNT = 27 };

/* z(4) is v_par instead of p_phi for the Runge-Kutta step in Meiss, Albert and general
   coordinates. The Euler step takes the Boozer field, the midpoint step all but the
   general one, the Runge-Kutta step all of them. */
enum {
  SIMPLE_CUDA_EULER_SCHEME_EULER = 0, /* explicit-implicit Euler */
  SIMPLE_CUDA_EULER_SCHEME_MIDPOINT = 1,
  SIMPLE_CUDA_EULER_SCHEME_RK4 = 2, /* fixed step, energy restored */
  SIMPLE_CUDA_EULER_SCHEME_MIDPOINT_REAL32 = 3, /* rates in single precision */
};

struct simple_cuda_euler_controls {
  double rmax, stop_kappa;
  int predictor, stop_rule, warning_mode;
  int scheme; /* SIMPLE_CUDA_EULER_SCHEME_* */
};

/* Trace n markers over nsteps steps. status is 0 for a marker that completed
   them, else its SYMPLECTIC_STEP_* code, and stopped the number of the step in
   which it stopped, counted from 1. */
/* Returned if the Runge-Kutta step finds no B-spline form of the field splines and if the
   scheme does not take the field. */
enum { SIMPLE_CUDA_EULER_SPLINE_NOT_SMOOTH = -1, SIMPLE_CUDA_EULER_UNSUPPORTED = -2 };

int simple_cuda_euler_trace(
    int n, const struct simple_spline_field *field,
    const struct simple_cuda_euler_controls *controls, double *state,
    int *istate, int64_t nsteps, int *status, int64_t *stopped, int64_t *nfev,
    double profile_ms[SIMPLE_CUDA_EULER_PROFILE_COUNT]);

/* Field and generated Euler system at n points, for tests. Inputs per point:
   r, theta, phi, p_phi, mu, ro0, dt, pthold, z4. Outputs per point: fvec(2),
   the Jacobian (11, 21, 12, 22), p_theta, dp_theta/dr, dp_theta/dp_phi,
   dH/dr, d2H/dr2, d2H/drdp_phi, d2p_theta/dr2, d2p_theta/drdp_phi, v_par,
   dv_par/dr, dv_par/dp_phi, h_theta, dh_theta/dr, h_phi, dh_phi/dr. */
enum {
  SIMPLE_CUDA_EULER_PROBE_INPUTS = 9,
  SIMPLE_CUDA_EULER_PROBE_OUTPUTS = 21,
};

int simple_cuda_euler_system_probe(
    int n, const struct simple_spline_field *field, const double *in,
    double *out);

#ifdef __cplusplus
}
#endif

#endif

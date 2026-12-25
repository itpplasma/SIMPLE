#ifndef SIMPLE_ORBIT_FO_SIMD_H
#define SIMPLE_ORBIT_FO_SIMD_H

#include <stdint.h>

#include "orbit_simd.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Boris step of full orbits and Pauli particles, one marker per lane of the vector
   registers. Position and velocity are carried in double precision, the field is
   evaluated in single precision. */

struct simple_fo_marker {
  double x[3], v[3];
  double u[3];      /* flux coordinates (rho, theta, phi) of the last push */
  double dv[3];     /* change of v in the last step, for Pauli particles */
  double dt, qm;    /* step, and gyrofrequency per unit of |B| */
  double mu, vperp; /* mirror force per unit of grad |B|, limit of the odd-even mode */
  int64_t history;  /* number of steps before, up to 2 */
  int64_t id;       /* selects the random numbers of the collisions */
};

/* The chart and |B| on a grid over (rho, theta, phi) as values(4, i, j, k): the position in
   the frame that rotates by phi about z, and |B|. The angles span a period with both ends.
   The field line direction dtheta/dphi is a quintic spline over rho. */
struct simple_fo_field {
  const double *values;
  const double *pitch;
  int num_points[3], pitch_points;
  double x_min[3], h_step[3], pitch_x_min, pitch_h_step;
  double phi_period;
  double direction; /* +1 if B points along increasing phi, else -1 */
  int pauli;        /* nonzero for Pauli particles */
};

void *simple_fo_create(const struct simple_fo_field *field,
                       const struct simple_collision_table *collisions);
void simple_fo_destroy(void *tracer);

/* As simple_simd_kick. */
int simple_fo_kick(const void *tracer, struct simple_fo_marker *marker, int steps,
                    int64_t index);

/* Trace markers until next returns 0. Each thread calls it with its own context. */
void simple_fo_trace(const void *tracer, const struct simple_trace_callbacks *callbacks,
                     void *context);
int simple_fo_trace_cuda(const void *tracer, const struct simple_trace_callbacks *callbacks,
                         int threads, int lanes, void *const *contexts);

#ifdef __cplusplus
}
#endif

#endif

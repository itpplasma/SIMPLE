#ifndef SIMPLE_ORBIT_SIMD_H
#define SIMPLE_ORBIT_SIMD_H

#include <stdint.h>

#include "spline_field.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Midpoint step of the guiding centre in single precision, one marker per lane of the
   vector registers. Radius, angles, p_phi and p_theta are carried in double precision. */

struct simple_simd_marker {
  double z[4]; /* r, theta, phi, p_phi. r is an extrapolation, p_theta decides it. */
  double pth, mu, ro0, dt;
  int64_t id; /* selects the random numbers of the collisions */
};

/* Collisions with the background, tabulated over the radius (see CollisionTable). They act
   after every `interval` steps and after the last one, never if interval is 0. */
struct simple_collision_table {
  const float *rows;
  int num_points, interval;
  int mode; /* 1 full operator, 2 without pitch scattering, 3 drag only, 4 pitch scattering
               only, 5 Lorentz operator of constant rate */
  double x_min, inv_h_step;
  double lorentz_rate;
  double substep_fraction; /* largest relative change of the velocity in a substep */
  double thermal_stop;     /* E/T of the first species below which a trace ends */
  int64_t seed;
};

/* The callbacks of the calling thread. next writes a marker, a simple_simd_marker or
   simple_fo_marker, and returns the number of its steps, or 0 when none is left. step
   advances a marker by one step in double precision, next to the axis and the boundary and
   wherever the iteration fails, and returns 0, or leaves it unchanged and returns another
   value, which ends its trace. done takes a marker after `steps` steps. */
struct simple_trace_callbacks {
  int64_t (*next)(void *context, int lane, void *marker);
  int (*step)(void *context, int lane, void *marker);
  void (*done)(void *context, int lane, const void *marker, int64_t steps);
};

/* Lanes of the widest vector registers of this processor. */
int simple_simd_lanes(void);

/* The field for the tracer, or NULL if the splines have no B-spline form because their
   fourth derivatives jump. */
void *simple_simd_create(const struct simple_spline_field *field, double rmax,
                         const struct simple_collision_table *collisions);
void simple_simd_destroy(void *tracer);

/* Trace markers until next returns 0. Each thread calls it with its own context. */
void simple_simd_trace(const void *tracer, const struct simple_trace_callbacks *callbacks,
                       void *context);

/* Collisions of one marker after `steps` steps, as within a trace. Returns nonzero if its
   trace ends. */
int simple_simd_kick(const void *tracer, struct simple_simd_marker *marker, int steps,
                      int64_t index);
/* The same over the path length tau at the radius x for the speed p over that at birth and
   its component par along the field, and for the velocity v, whose size is sqrt(2) p.
   Return 4 if a substep is too short to advance and 5 if there are too many. */
int simple_collide(const struct simple_collision_table *collisions, double x, double tau,
                   int64_t id, int64_t index, double *p, double *par);
int simple_collide_velocity(const struct simple_collision_table *collisions, double x,
                            double tau, int64_t id, int64_t index, double *v);

/* simple_simd_trace on the CUDA device. contexts has one entry per host thread, each of which serves
   `lanes` markers at once. Returns a CUDA error code. */
int simple_simd_trace_cuda(const void *tracer,
                           const struct simple_trace_callbacks *callbacks, int threads,
                           int lanes, void *const *contexts);

#ifdef __cplusplus
}
#endif

#endif

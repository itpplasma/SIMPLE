#ifndef SIMPLE_ORBIT_SIMD_H
#define SIMPLE_ORBIT_SIMD_H

#include <stdint.h>

#include "spline_field.h"
#include "trace_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Midpoint step of the guiding centre in single precision, one marker per lane of the
   vector registers. Radius, angles, p_phi and p_theta are carried in double precision. */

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

/* simple_simd_trace on the GPU. contexts has one entry per host thread, each of which
   serves `lanes` markers at once. Returns 0 or the error code of the device. */
int simple_simd_trace_gpu(const void *tracer,
                           const struct simple_trace_callbacks *callbacks, int threads,
                           int lanes, void *const *contexts);

#ifdef __cplusplus
}
#endif

#endif

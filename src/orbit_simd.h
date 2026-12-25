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
void *simple_simd_create(const struct simple_spline_field *field, double rmax);
void simple_simd_destroy(void *tracer);

/* Trace markers until next returns 0. Each thread calls it with its own context. */
void simple_simd_trace(const void *tracer, const struct simple_trace_callbacks *callbacks,
                       void *context);

/* The same on the CUDA device. contexts has one entry per host thread, each of which serves
   `lanes` markers at once. Returns a CUDA error code. */
int simple_simd_trace_cuda(const void *tracer,
                           const struct simple_trace_callbacks *callbacks, int threads,
                           int lanes, void *const *contexts);

#ifdef __cplusplus
}
#endif

#endif

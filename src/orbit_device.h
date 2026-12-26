/* The GPU of the build for orbit_tracer.f90: orbit_cuda.cu or orbit_metal.mm. */
#ifndef SIMPLE_ORBIT_DEVICE_H
#define SIMPLE_ORBIT_DEVICE_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

struct collisions_t;
struct trace_range_t;
struct simple_device;

enum { SIMPLE_MIDPOINT = 0, SIMPLE_FULL_ORBIT = 1, SIMPLE_RK4 = 2 };

/* Load the field of a method, a gc_field_t of a kind or for full orbits an fo_field_t (kind 1
   for Pauli particles), with the given sizes of its arrays, and room for the states of
   `markers` markers. *steps is the largest number of steps in a call. */
struct simple_device *simple_device_open(int method, int kind, const void *field,
                                         size_t nodes, size_t profiles,
                                         const struct collisions_t *collisions, int markers,
                                         int *steps, int *error);
/* Trace n gc_marker_t or fo_marker_t over their ranges. Returns 0 or an error code. */
int simple_device_run(struct simple_device *device, int n, void *markers,
                      struct trace_range_t *ranges);
void simple_device_close(struct simple_device *device);

#ifdef __cplusplus
}
#endif

#endif

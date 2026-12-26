// The generated orbit steps on the CUDA device.
#include <cuda_runtime.h>

#include <vector>

#include "generated/orbit_gc_steps.h"
#include "generated/orbit_fo_steps.h"
#include "orbit_device.h"

namespace {

// Threads of a block, steps of a marker in one kernel call, and columns of the collision
// table.
constexpr int kBlock = 64, kSteps = 1024, kColumns = 16;

template <typename Field, typename Marker, typename State>
using Advance = void (*)(const Field, const collisions_t, int, Marker *, trace_range_t *,
                         State *);

#define KERNEL(name, Field, Marker, State)                                                  \
  __global__ void __launch_bounds__(kBlock) name##_kernel(                                  \
      const Field f, const collisions_t c, int n, Marker *markers, trace_range_t *ranges,   \
      State *states) {                                                                      \
    const int i = blockIdx.x * blockDim.x + threadIdx.x;                                    \
    if (i >= n) return;                                                                     \
    Marker m = markers[i];                                                                  \
    trace_range_t range = ranges[i];                                                        \
    name(f, c, m, range, states[range.slot]);                                               \
    markers[i] = m;                                                                         \
    ranges[i] = range;                                                                      \
  }
#define GC_KERNELS(kind)                                              \
  KERNEL(gc_advance_##kind, gc_field_t, gc_marker_t, gc_state_t)      \
  KERNEL(gc_advance_##kind##_collide, gc_field_t, gc_marker_t, gc_state_t)
#define FO_KERNELS(kind)                                              \
  KERNEL(fo_advance_##kind, fo_field_t, fo_marker_t, fo_state_t)      \
  KERNEL(fo_advance_##kind##_collide, fo_field_t, fo_marker_t, fo_state_t)
GC_KERNELS(boozer)
GC_KERNELS(flux)
GC_KERNELS(meiss)
GC_KERNELS(albert)
FO_KERNELS(boris)
FO_KERNELS(pauli)

constexpr Advance<gc_field_t, gc_marker_t, gc_state_t> kGuidingCentre[4][2] = {
    {gc_advance_boozer_kernel, gc_advance_boozer_collide_kernel},
    {gc_advance_flux_kernel, gc_advance_flux_collide_kernel},
    {gc_advance_meiss_kernel, gc_advance_meiss_collide_kernel},
    {gc_advance_albert_kernel, gc_advance_albert_collide_kernel}};
constexpr Advance<fo_field_t, fo_marker_t, fo_state_t> kFullOrbit[2][2] = {
    {fo_advance_boris_kernel, fo_advance_boris_collide_kernel},
    {fo_advance_pauli_kernel, fo_advance_pauli_collide_kernel}};

}  // namespace

struct simple_device {
  int full_orbit, kind;
  gc_field_t gc;
  fo_field_t fo;
  collisions_t collisions;
  void *markers = nullptr, *states = nullptr;
  trace_range_t *ranges = nullptr;
  std::vector<void *> buffers;
  cudaError_t error = cudaSuccess;

  template <typename T>
  void make(T *&p, size_t bytes) {
    void *at = nullptr;
    if (error == cudaSuccess) error = cudaMalloc(&at, bytes);
    buffers.push_back(at);
    p = static_cast<T *>(at);
  }
  // Replace the array of the host by a copy on the device.
  template <typename T>
  void move(const T *&p, size_t count) {
    const T *host = p;
    p = nullptr;
    if (!host || count == 0) return;
    T *to;
    make(to, count * sizeof(T));
    if (error == cudaSuccess)
      error = cudaMemcpy(to, host, count * sizeof(T), cudaMemcpyHostToDevice);
    p = to;
  }
  template <typename Field, typename Marker, typename State>
  int run(Advance<Field, Marker, State> kernel, const Field &field, int n, void *host,
          trace_range_t *host_ranges) {
    Marker *on_device = static_cast<Marker *>(markers);
    cudaError_t e = cudaMemcpy(on_device, host, n * sizeof(Marker), cudaMemcpyHostToDevice);
    if (e == cudaSuccess)
      e = cudaMemcpy(ranges, host_ranges, n * sizeof(trace_range_t), cudaMemcpyHostToDevice);
    if (e != cudaSuccess) return e;
    kernel<<<(n + kBlock - 1) / kBlock, kBlock>>>(field, collisions, n, on_device, ranges,
                                                  static_cast<State *>(states));
    e = cudaGetLastError();
    if (e == cudaSuccess)
      e = cudaMemcpy(host, on_device, n * sizeof(Marker), cudaMemcpyDeviceToHost);
    if (e == cudaSuccess)
      e = cudaMemcpy(host_ranges, ranges, n * sizeof(trace_range_t), cudaMemcpyDeviceToHost);
    return e;
  }
};

extern "C" simple_device *simple_device_open(int full_orbit, int kind, const void *field,
                                             size_t nodes, size_t profiles,
                                             const collisions_t *collisions, int markers,
                                             int *steps, int *error) {
  simple_device *d = new simple_device;
  d->full_orbit = full_orbit;
  d->kind = kind;
  if (full_orbit) {
    d->fo = *static_cast<const fo_field_t *>(field);
    d->move(d->fo.nodes, nodes);
    d->move(d->fo.pitch, 6 * (size_t)d->fo.pitch_points);
  } else {
    d->gc = *static_cast<const gc_field_t *>(field);
    d->move(d->gc.nodes, nodes);
    d->move(d->gc.profiles, profiles);
    d->move(d->gc.aphi, 6 * (size_t)d->gc.aphi_points);
    d->move(d->gc.bcov, 12 * (size_t)d->gc.bcov_points);
  }
  d->collisions = *collisions;
  d->move(d->collisions.rows,
          collisions->interval > 0 ? (size_t)collisions->num_points * kColumns : 0);
  d->make(d->markers, markers * (full_orbit ? sizeof(fo_marker_t) : sizeof(gc_marker_t)));
  d->make(d->states, markers * (full_orbit ? sizeof(fo_state_t) : sizeof(gc_state_t)));
  d->make(d->ranges, markers * sizeof(trace_range_t));
  *steps = kSteps;
  *error = d->error;
  return d;
}

extern "C" int simple_device_run(simple_device *d, int n, void *markers,
                                 trace_range_t *ranges) {
  const int collide = d->collisions.interval > 0;
  return d->full_orbit ? d->run(kFullOrbit[d->kind][collide], d->fo, n, markers, ranges)
                       : d->run(kGuidingCentre[d->kind][collide], d->gc, n, markers, ranges);
}

extern "C" void simple_device_close(simple_device *d) {
  for (void *p : d->buffers) cudaFree(p);
  delete d;
}

// The generated orbit steps on the CUDA device.
#include <cuda_runtime.h>

#include <algorithm>
#include <future>
#include <vector>

#include "generated/orbit_gc_steps.h"
#include "generated/orbit_fo_steps.h"
#include "generated/orbit_rk4_steps.h"
#include "orbit_device.h"

namespace {

// Threads of a block, of which `active` trace markers, steps of a marker in one kernel call,
// and columns of the collision table.
// The spline coefficients that a marker needs take 0.9 kB per quantity, and with several
// quantities 256 markers push each other out of the cache of the core.
constexpr int kBlock = 256, kSteps = 1024, kColumns = 16, kBoozer = 0;

template <typename Field, typename Marker, typename State>
using Advance = void (*)(const Field, const collisions_t, int, int, Marker *,
                         trace_range_t *, State *);

#define KERNEL(name, Field, Marker, State)                                                  \
  __global__ void __launch_bounds__(kBlock) name##_kernel(                                  \
      const Field f, const collisions_t c, int active, int n, Marker *markers,              \
      trace_range_t *ranges, State *states) {                                               \
    const int i = blockIdx.x * active + threadIdx.x;                                        \
    if ((int)threadIdx.x >= active || i >= n) return;                                       \
    Marker m = markers[i];                                                                  \
    trace_range_t range = ranges[i];                                                        \
    name(f, c, m, range, states[range.slot]);                                               \
    markers[i] = m;                                                                         \
    ranges[i] = range;                                                                      \
  }
#define GC_KERNELS(kind)                                              \
  KERNEL(gc_advance_##kind, gc_field_t, gc_marker_t, gc_state_t)      \
  KERNEL(gc_advance_##kind##_collide, gc_field_t, gc_marker_t, gc_state_t)
#define RK4_KERNELS(kind)                                             \
  KERNEL(rk4_advance_##kind, gc_field_t, gc_marker_t, rk4_state_t)    \
  KERNEL(rk4_advance_##kind##_collide, gc_field_t, gc_marker_t, rk4_state_t)
#define FO_KERNELS(kind)                                              \
  KERNEL(fo_advance_##kind, fo_field_t, fo_marker_t, fo_state_t)      \
  KERNEL(fo_advance_##kind##_collide, fo_field_t, fo_marker_t, fo_state_t)
GC_KERNELS(boozer)
GC_KERNELS(flux)
GC_KERNELS(meiss)
GC_KERNELS(albert)
RK4_KERNELS(boozer)
RK4_KERNELS(flux)
RK4_KERNELS(meiss)
RK4_KERNELS(albert)
RK4_KERNELS(reference)
RK4_KERNELS(general)
FO_KERNELS(boris)
FO_KERNELS(pauli)

constexpr Advance<gc_field_t, gc_marker_t, gc_state_t> kGuidingCentre[4][2] = {
    {gc_advance_boozer_kernel, gc_advance_boozer_collide_kernel},
    {gc_advance_flux_kernel, gc_advance_flux_collide_kernel},
    {gc_advance_meiss_kernel, gc_advance_meiss_collide_kernel},
    {gc_advance_albert_kernel, gc_advance_albert_collide_kernel}};
constexpr Advance<gc_field_t, gc_marker_t, rk4_state_t> kExplicit[6][2] = {
    {rk4_advance_boozer_kernel, rk4_advance_boozer_collide_kernel},
    {rk4_advance_flux_kernel, rk4_advance_flux_collide_kernel},
    {rk4_advance_meiss_kernel, rk4_advance_meiss_collide_kernel},
    {rk4_advance_albert_kernel, rk4_advance_albert_collide_kernel},
    {rk4_advance_reference_kernel, rk4_advance_reference_collide_kernel},
    {rk4_advance_general_kernel, rk4_advance_general_collide_kernel}};
constexpr Advance<fo_field_t, fo_marker_t, fo_state_t> kFullOrbit[2][2] = {
    {fo_advance_boris_kernel, fo_advance_boris_collide_kernel},
    {fo_advance_pauli_kernel, fo_advance_pauli_collide_kernel}};

}  // namespace

struct simple_device {
  // Cores of the device and markers that one traces at most at the same time.
  int method, kind, cores = 1, most;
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
    // One block per core at a time, with the same number of markers. Two blocks, which the
    // device runs at once if the kernel needs few registers, would share the cache.
    const int rounds = (n - 1) / (cores * most) + 1, active = (n - 1) / (cores * rounds) + 1;
    for (int first = 0; first < n; first += cores * active) {
      const int count = std::min(n - first, cores * active);
      kernel<<<(count - 1) / active + 1, kBlock>>>(field, collisions, active, count,
                                                   on_device + first, ranges + first,
                                                   static_cast<State *>(states));
    }
    e = cudaGetLastError();
    if (e == cudaSuccess)
      e = cudaMemcpy(host, on_device, n * sizeof(Marker), cudaMemcpyDeviceToHost);
    if (e == cudaSuccess)
      e = cudaMemcpy(host_ranges, ranges, n * sizeof(trace_range_t), cudaMemcpyDeviceToHost);
    return e;
  }
};

// Runs the task next to the caller. The end of the program waits for it.
extern "C" void simple_run_aside(void (*task)(int), int argument) {
  static const std::future<void> started = std::async(std::launch::async, task, argument);
}

extern "C" simple_device *simple_device_open(int method, int kind, const void *field,
                                             size_t nodes, size_t profiles,
                                             const collisions_t *collisions, int markers,
                                             int *steps, int *error) {
  simple_device *d = new simple_device;
  const bool full_orbit = method == SIMPLE_FULL_ORBIT;
  d->method = method;
  d->kind = kind;
  d->most = !full_orbit && kind == kBoozer ? kBlock : kBlock / 2;
  int device;
  d->error = cudaGetDevice(&device);
  if (d->error == cudaSuccess)
    d->error = cudaDeviceGetAttribute(&d->cores, cudaDevAttrMultiProcessorCount, device);
  if (full_orbit) {
    d->fo = *static_cast<const fo_field_t *>(field);
    d->move(d->fo.nodes, nodes);
    d->move(d->fo.pitch, 6 * (size_t)d->fo.pitch_points);
  } else {
    d->gc = *static_cast<const gc_field_t *>(field);
    d->move(d->gc.nodes, nodes);
    d->move(d->gc.profiles, profiles);
    d->move(d->gc.weights, 144);
    d->move(d->gc.aphi, 6 * (size_t)d->gc.aphi_points);
    d->move(d->gc.bcov, 12 * (size_t)d->gc.bcov_points);
  }
  d->collisions = *collisions;
  d->move(d->collisions.rows,
          collisions->interval > 0 ? (size_t)collisions->num_points * kColumns : 0);
  d->make(d->markers, markers * (full_orbit ? sizeof(fo_marker_t) : sizeof(gc_marker_t)));
  d->make(d->states, markers * (full_orbit             ? sizeof(fo_state_t)
                                 : method == SIMPLE_RK4 ? sizeof(rk4_state_t)
                                                        : sizeof(gc_state_t)));
  d->make(d->ranges, markers * sizeof(trace_range_t));
  *steps = kSteps;
  *error = d->error;
  return d;
}

extern "C" int simple_device_run(simple_device *d, int n, void *markers,
                                 trace_range_t *ranges) {
  const int collide = d->collisions.interval > 0;
  if (d->method == SIMPLE_FULL_ORBIT)
    return d->run(kFullOrbit[d->kind][collide], d->fo, n, markers, ranges);
  if (d->method == SIMPLE_RK4)
    return d->run(kExplicit[d->kind][collide], d->gc, n, markers, ranges);
  return d->run(kGuidingCentre[d->kind][collide], d->gc, n, markers, ranges);
}

extern "C" void simple_device_close(simple_device *d) {
  for (void *p : d->buffers) cudaFree(p);
  delete d;
}

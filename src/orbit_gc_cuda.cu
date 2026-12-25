// The midpoint step of the guiding centre on the CUDA device.
#include "cuda_device.h"
#include "orbit_gc_step.h"
#include "orbit_tracers.h"

template <int kind, bool kCollide>
__global__ void __launch_bounds__(kBlock)
    advance_kernel(const SimdField F, int n, Entry<simple_simd_marker> *entries,
                   Lanes *lanes) {
  SIMPLE_ADVANCE(simple_simd_marker, Lanes, F, blockIdx.x * blockDim.x + threadIdx.x, n,
                 entries, lanes, F.collisions.interval, step<kind>, kick<kind>);
}

using Kernel = void (*)(const SimdField, int, Entry<simple_simd_marker> *, Lanes *);

template <bool kCollide>
Kernel kernel_of(int kind) {
  switch (kind) {
    case SIMPLE_FIELD_BOOZER: return advance_kernel<SIMPLE_FIELD_BOOZER, kCollide>;
    case SIMPLE_FIELD_FLUX: return advance_kernel<SIMPLE_FIELD_FLUX, kCollide>;
    case SIMPLE_FIELD_MEISS: return advance_kernel<SIMPLE_FIELD_MEISS, kCollide>;
    default: return advance_kernel<SIMPLE_FIELD_ALBERT, kCollide>;
  }
}

extern "C" int simple_simd_trace_gpu(const void *tracer,
                                      const struct simple_trace_callbacks *callbacks,
                                      int threads, int lanes, void *const *contexts) {
  const GcTracer &t = *static_cast<const GcTracer *>(tracer);
  DeviceBuffers device;
  SimdField field = t.field;
  field.nodes = device.copy(t.nodes.data(), t.nodes.size());
  field.profiles = device.copy(t.form.profiles.data(), t.form.profiles.size());
  field.aphi.coeff = device.copy(t.field.aphi.coeff, 6 * (size_t)t.field.aphi.num_points);
  field.bcov.coeff =
      device.copy(t.field.bcov.coeff, 12 * (size_t)t.field.bcov.num_points);
  Lanes *state = device.make<Lanes>((size_t)threads * lanes);
  field.collisions = copy_collisions(device, field.collisions);
  const int interval = field.collisions.interval;
  const Kernel kernel = interval > 0 ? kernel_of<true>(field.kind) : kernel_of<false>(field.kind);
  auto *on_device = device.make<Entry<simple_simd_marker>>((size_t)threads * lanes);
  return trace_device<simple_simd_marker>(
      *callbacks, threads, lanes, contexts, interval, kDeviceSteps,
      [&](int n, Entry<simple_simd_marker> *entries) {
        return run_kernel(device, kernel, field, n, entries, on_device, state);
      },
      [&](simple_simd_marker *marker, int steps, int64_t index) {
        return simple_simd_kick(tracer, marker, steps, index);
      });
}

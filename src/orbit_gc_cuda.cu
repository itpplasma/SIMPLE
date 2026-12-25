// The midpoint step of the guiding centre on the CUDA device.
#include "device_trace.h"
#include "orbit_gc_step.h"
#include "orbit_tracers.h"

template <int kind>
__global__ void __launch_bounds__(kBlock)
    advance_kernel(const SimdField F, int n, Entry<simple_simd_marker> *entries,
                   Lanes *lanes) {
  SIMPLE_ADVANCE(simple_simd_marker, Lanes, F, n, entries, lanes, step<kind>);
}

extern "C" int simple_simd_trace_cuda(const void *tracer,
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
  const auto kernel = field.kind == SIMPLE_FIELD_BOOZER  ? advance_kernel<SIMPLE_FIELD_BOOZER>
                      : field.kind == SIMPLE_FIELD_FLUX  ? advance_kernel<SIMPLE_FIELD_FLUX>
                      : field.kind == SIMPLE_FIELD_MEISS ? advance_kernel<SIMPLE_FIELD_MEISS>
                                                         : advance_kernel<SIMPLE_FIELD_ALBERT>;
  return trace_device<simple_simd_marker>(
      device, *callbacks, threads, lanes, contexts,
      [&](int n, Entry<simple_simd_marker> *entries) {
        kernel<<<(n + kBlock - 1) / kBlock, kBlock>>>(field, n, entries, state);
      });
}

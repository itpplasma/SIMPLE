// Full orbits and Pauli particles on the CUDA device.
#include "device_trace.h"
#include "orbit_fo_step.h"
#include "orbit_tracers.h"

template <bool kPauli, bool kCollide>
__global__ void advance_kernel(const FoField F, int n, Entry<simple_fo_marker> *entries,
                               Lanes *lanes) {
  SIMPLE_ADVANCE(simple_fo_marker, Lanes, F, n, entries, lanes,
                 F.grid.collisions.interval, step<kPauli>, kick<kPauli>);
}

extern "C" int simple_fo_trace_cuda(const void *tracer,
                                    const struct simple_trace_callbacks *callbacks,
                                    int threads, int lanes, void *const *contexts) {
  const FoTracer &t = *static_cast<const FoTracer *>(tracer);
  DeviceBuffers device;
  FoField field = t.field;
  field.grid.nodes = device.copy(t.nodes.data(), t.nodes.size());
  field.grid.aphi.coeff =
      device.copy(t.field.grid.aphi.coeff, 6 * (size_t)t.field.grid.aphi.num_points);
  field.grid.collisions = copy_collisions(device, field.grid.collisions);
  const int interval = field.grid.collisions.interval;
  Lanes *state = device.make<Lanes>((size_t)threads * lanes);
  return trace_device<simple_fo_marker>(
      device, *callbacks, threads, lanes, contexts, interval,
      [&](int n, Entry<simple_fo_marker> *entries) {
        const auto kernel =
            field.pauli ? (interval > 0 ? advance_kernel<true, true> : advance_kernel<true, false>)
                        : (interval > 0 ? advance_kernel<false, true>
                                        : advance_kernel<false, false>);
        kernel<<<(n + kBlock - 1) / kBlock, kBlock>>>(field, n, entries, state);
      },
      [&](simple_fo_marker *marker, int steps, int64_t index) {
        return simple_fo_kick(tracer, marker, steps, index);
      });
}

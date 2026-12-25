// The vectorised midpoint tracer of one instruction set, in the namespace SIMPLE_SIMD_ISA.
#include "orbit_gc_step.h"

namespace {

template <int kind>
void trace(const SimdField &F, const simple_trace_callbacks &call, void *context) {
  Lanes G;
  for (int l = 0; l < L; ++l) put(F, G, l, {{0.5, 0, 0, 0}, 0, 1, 1, 0});
  trace_lanes<simple_simd_marker>(
      call, context, [&](int l, const simple_simd_marker &m) { put(F, G, l, m); },
      [&](int l, simple_simd_marker &m) { read(G, l, m); },
      [&](const M &take) { return step<kind>(F, G, take); });
}

void trace_any(const SimdField &F, const simple_trace_callbacks &call, void *context) {
  switch (F.kind) {
    case SIMPLE_FIELD_BOOZER: return trace<SIMPLE_FIELD_BOOZER>(F, call, context);
    case SIMPLE_FIELD_FLUX: return trace<SIMPLE_FIELD_FLUX>(F, call, context);
    case SIMPLE_FIELD_MEISS: return trace<SIMPLE_FIELD_MEISS>(F, call, context);
    default: return trace<SIMPLE_FIELD_ALBERT>(F, call, context);
  }
}

}  // namespace

namespace SIMPLE_SIMD_ISA {
const int kLanes = L;
const SimdTrace kTrace = trace_any;
}  // namespace SIMPLE_SIMD_ISA

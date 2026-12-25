// The Boris step with one marker per lane of the vector registers, compiled once per
// instruction set.
#include "orbit_fo_step.h"

namespace {

template <bool kPauli>
void trace(const FoField &F, const simple_trace_callbacks &call, void *context) {
  Lanes G = {};
  trace_lanes<simple_fo_marker>(
      call, context, [&](int l, const simple_fo_marker &m) { put(F, G, l, m); },
      [&](int l, simple_fo_marker &m) { read(G, l, m); },
      [&](const M &take) { return step<kPauli>(F, G, take); });
}

void trace_any(const FoField &F, const simple_trace_callbacks &call, void *context) {
  if (F.pauli) return trace<true>(F, call, context);
  trace<false>(F, call, context);
}

}  // namespace

namespace SIMPLE_SIMD_ISA {
const FoTrace kFoTrace = trace_any;
}  // namespace SIMPLE_SIMD_ISA

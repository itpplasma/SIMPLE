// The Boris step with one marker per lane of the vector registers, compiled once per
// instruction set.
#include "orbit_fo_step.h"

namespace {

template <bool kPauli>
void trace(const FoField &F, const simple_trace_callbacks &call, void *context) {
  Lanes G = {};
  trace_lanes<simple_fo_marker>(
      call, context, F.grid.collisions.interval,
      [&](int l, const simple_fo_marker &m) { put(F, G, l, m); },
      [&](int l, simple_fo_marker &m) { read(G, l, m); },
      [&](const M &take) { return step<kPauli>(F, G, take); },
      [&](const M &take, const D &steps, const int64_t *index) {
        return kick<kPauli>(F, G, take, steps, index);
      });
}

void trace_any(const FoField &F, const simple_trace_callbacks &call, void *context) {
  if (F.pauli) return trace<true>(F, call, context);
  trace<false>(F, call, context);
}

int kick_any(const FoField &F, simple_fo_marker &m, int steps, int64_t index) {
  Lanes G = {};
  for (int l = 0; l < L; ++l) put(F, G, l, m);
  int64_t indices[L] = {index};
  const D n((double)steps);
  const M go_on = F.pauli ? kick<true>(F, G, first_lane(), n, indices)
                          : kick<false>(F, G, first_lane(), n, indices);
  read(G, 0, m);
  return bits(go_on) & 1 ? 0 : 1;
}

}  // namespace

namespace SIMPLE_SIMD_ISA {
const FoTrace kFoTrace = trace_any;
const FoKick kFoKick = kick_any;
}  // namespace SIMPLE_SIMD_ISA

// The vectorised midpoint tracer of one instruction set, in the namespace SIMPLE_SIMD_ISA.
#include "orbit_gc_step.h"

namespace {

template <int kind>
struct Tracer {
  static void trace(const SimdField &F, const simple_trace_callbacks &call, void *context) {
    Lanes G = empty(F);
    trace_lanes<simple_simd_marker>(
        call, context, F.collisions.interval,
        [&](int l, const simple_simd_marker &m) { put(F, G, l, m); },
        [&](int l, simple_simd_marker &m) { read(G, l, m); },
        [&](const M &take) { return step<kind>(F, G, take); },
        [&](const M &take, const D &steps, const int64_t *index) {
          return ::kick<kind>(F, G, take, steps, index);
        });
  }
  static int kick(const SimdField &F, simple_simd_marker &m, int steps, int64_t index) {
    Lanes G = empty(F);
    put(F, G, 0, m);
    int64_t indices[L] = {index};
    const M go_on = ::kick<kind>(F, G, first_lane(), D((double)steps), indices);
    read(G, 0, m);
    return bits(go_on) & 1 ? 0 : 1;
  }
  static Lanes empty(const SimdField &F) {
    Lanes G;
    for (int l = 0; l < L; ++l) put(F, G, l, {{0.5, 0, 0, 0}, 0, 1, 1, 0, 0});
    return G;
  }
};

void trace_any(const SimdField &F, const simple_trace_callbacks &call, void *context) {
  switch (F.kind) {
    case SIMPLE_FIELD_BOOZER: return Tracer<SIMPLE_FIELD_BOOZER>::trace(F, call, context);
    case SIMPLE_FIELD_FLUX: return Tracer<SIMPLE_FIELD_FLUX>::trace(F, call, context);
    case SIMPLE_FIELD_MEISS: return Tracer<SIMPLE_FIELD_MEISS>::trace(F, call, context);
    default: return Tracer<SIMPLE_FIELD_ALBERT>::trace(F, call, context);
  }
}

int kick_any(const SimdField &F, simple_simd_marker &m, int steps, int64_t index) {
  switch (F.kind) {
    case SIMPLE_FIELD_BOOZER: return Tracer<SIMPLE_FIELD_BOOZER>::kick(F, m, steps, index);
    case SIMPLE_FIELD_FLUX: return Tracer<SIMPLE_FIELD_FLUX>::kick(F, m, steps, index);
    case SIMPLE_FIELD_MEISS: return Tracer<SIMPLE_FIELD_MEISS>::kick(F, m, steps, index);
    default: return Tracer<SIMPLE_FIELD_ALBERT>::kick(F, m, steps, index);
  }
}

int collide_one(const CollisionTable &T, double x, double tau, int64_t id, int64_t index,
                double *p, double *par) {
  const Kick kick = {{(uint64_t)id}, {index}};
  D speed(1.0), parallel(0.0);
  speed.set(0, *p);
  parallel.set(0, *par);
  const Outcome end =
      collide(T, V(x), first_lane(), D(tau), kick, speed, parallel,
              [](const M &, const D &, const collision_kick_out<V> &, const D &) {});
  *p = speed.get(0);
  *par = parallel.get(0);
  return status(end);
}

int collide_velocity(const CollisionTable &T, double x, double tau, int64_t id, int64_t index,
                     double *v, double *) {
  const Kick kick = {{(uint64_t)id}, {index}};
  D all[3] = {D(v[0]), D(v[1]), D(v[2])};
  const Outcome end = collide(T, V(x), first_lane(), D(tau), kick, all);
  for (int k = 0; k < 3; ++k) v[k] = all[k].get(0);
  return status(end);
}

}  // namespace

namespace SIMPLE_SIMD_ISA {
const int kLanes = L;
const SimdTrace kTrace = trace_any;
const SimdKick kKick = kick_any;
const SimdCollide kCollide = collide_one;
const SimdCollide kCollideVelocity = collide_velocity;
}  // namespace SIMPLE_SIMD_ISA

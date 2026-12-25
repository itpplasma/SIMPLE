// The instruction sets of the vector kernels and the best one of this processor.
#ifndef SIMPLE_SIMD_ISA_H
#define SIMPLE_SIMD_ISA_H

#include "orbit_fo_simd.h"
#include "orbit_simd.h"
#include "orbit_simd_params.h"

using FoTrace = void (*)(const FoField &, const simple_trace_callbacks &, void *);
using FoKick = int (*)(const FoField &, simple_fo_marker &, int, int64_t);
using SimdTrace = void (*)(const SimdField &, const simple_trace_callbacks &, void *);
using SimdKick = int (*)(const SimdField &, simple_simd_marker &, int, int64_t);
using SimdCollide = int (*)(const CollisionTable &, double, double, int64_t, int64_t, double *,
                            double *);

#define SIMPLE_SIMD_DECLARE(isa)     \
  namespace isa {                    \
  extern const int kLanes;           \
  extern const SimdTrace kTrace;     \
  extern const SimdKick kKick;       \
  extern const SimdCollide kCollide; \
  extern const SimdCollide kCollideVelocity; \
  extern const FoTrace kFoTrace;     \
  extern const FoKick kFoKick;       \
  }
SIMPLE_SIMD_DECLARE(simd_baseline)
SIMPLE_SIMD_DECLARE(simd_avx2)
SIMPLE_SIMD_DECLARE(simd_avx512)

enum Isa { kBaseline, kAvx2, kAvx512 };

inline Isa best_isa() {
#ifdef SIMPLE_SIMD_X86
  __builtin_cpu_init();
  if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq") &&
      __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx512bw"))
    return kAvx512;
  if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) return kAvx2;
#endif
  return kBaseline;
}

// The entry `name` of the kernels for this processor.
#ifdef SIMPLE_SIMD_X86
#define SIMPLE_BEST(name)                              \
  (best_isa() == kAvx512 ? simd_avx512::name           \
                         : best_isa() == kAvx2 ? simd_avx2::name : simd_baseline::name)
#else
#define SIMPLE_BEST(name) (simd_baseline::name)
#endif

#endif

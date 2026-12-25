// The instruction sets of the vector kernels and the best one of this processor.
#ifndef SIMPLE_SIMD_ISA_H
#define SIMPLE_SIMD_ISA_H

#include "orbit_simd_params.h"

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

// Set-up of the vectorised tracer and choice of its kernels for this processor. The
// kernels are compiled once per instruction set, this file for the baseline only.
#include "orbit_simd.h"

#include <algorithm>
#include <new>
#include <vector>

#include "bspline_form.h"
#include "orbit_simd_params.h"

namespace {

enum Isa { kBaseline, kAvx2, kAvx512 };

Isa best_isa() {
#ifdef SIMPLE_SIMD_X86
  __builtin_cpu_init();
  if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq") &&
      __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx512bw"))
    return kAvx512;
  if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) return kAvx2;
#endif
  return kBaseline;
}

struct Tracer {
  BsplineForm form;
  std::vector<float> nodes;
  SimdField field;
};

}  // namespace

extern "C" int simple_simd_lanes(void) {
#ifdef SIMPLE_SIMD_X86
  if (best_isa() == kAvx512) return simd_avx512::kLanes;
  if (best_isa() == kAvx2) return simd_avx2::kLanes;
#endif
  return simd_baseline::kLanes;
}

extern "C" void *simple_simd_create(const struct simple_spline_field *field, double rmax) {
  constexpr double kTwoPi = 6.28318530717958;  // as in libneo and SIMPLE util
  const int nq = field->kind == SIMPLE_FIELD_BOOZER ? 1
                 : field->kind == SIMPLE_FIELD_FLUX ? 3
                                                    : 5;
  const int potentials = field->kind == SIMPLE_FIELD_MEISS    ? 2
                         : field->kind == SIMPLE_FIELD_ALBERT ? 1
                                                              : 0;
  Tracer *t = new (std::nothrow) Tracer;
  if (!t) return nullptr;
  if (!bspline_form(field, nq, potentials, t->form)) {
    delete t;
    return nullptr;
  }
  // The kernels load whole registers from the end of a row.
  t->nodes.assign(t->form.nodes.size() + 32, 0.0f);
  std::transform(t->form.nodes.begin(), t->form.nodes.end(), t->nodes.begin(),
                 [](double v) { return (float)v; });
  SimdField &f = t->field;
  f.kind = field->kind;
  f.aphi = {field->aphi_coeff, field->aphi_num_points, field->aphi_x_min,
            field->aphi_h_step};
  f.bcov = {field->bcov_coeff, field->bcov_num_points, field->bcov_x_min,
            field->bcov_h_step};
  f.nodes = t->nodes.data();
  f.profiles = t->form.profiles.data();
  for (int d = 0; d < 3; ++d) {
    f.num_points[d] = field->field_num_points[d];
    f.x_min[d] = field->field_x_min[d];
    f.inv_h_step[d] = field->field_inv_h_step[d];
    if (d < 2) f.node_count[d] = field->field_num_points[d] + 4;
  }
  for (int q = 0; q < nq; ++q) f.mean[q] = q < potentials ? 0.0f : t->form.mean[q];
  f.torflux = field->torflux;
  f.potential_slope = field->potential_slope;
  f.phi_period = kTwoPi / field->nper;
  f.rmax = rmax;
  const StepScales scales = step_scales(field, t->form);
  f.r_double = scales.r_double;
  f.momentum = scales.momentum;
  return t;
}

extern "C" void simple_simd_destroy(void *tracer) { delete static_cast<Tracer *>(tracer); }

extern "C" void simple_simd_trace(const void *tracer,
                                  const struct simple_simd_callbacks *callbacks,
                                  void *context) {
  const SimdField &f = static_cast<const Tracer *>(tracer)->field;
#ifdef SIMPLE_SIMD_X86
  if (best_isa() == kAvx512) return simd_avx512::kTrace(f, *callbacks, context);
  if (best_isa() == kAvx2) return simd_avx2::kTrace(f, *callbacks, context);
#endif
  simd_baseline::kTrace(f, *callbacks, context);
}

// Set-up of the vectorised tracer and choice of its kernels for this processor. The
// kernels are compiled once per instruction set, this file for the baseline only.
#include "orbit_simd.h"

#include <algorithm>
#include <new>

#include "orbit_tracers.h"
#include "simd_isa.h"

extern "C" int simple_simd_lanes(void) {
  return SIMPLE_BEST(kLanes);
}

extern "C" void *simple_simd_create(const struct simple_spline_field *field, double rmax,
                                    const struct simple_collision_table *collisions) {
  constexpr double kTwoPi = 6.28318530717958;  // as in libneo and SIMPLE util
  const int nq = field->kind == SIMPLE_FIELD_BOOZER ? 1
                 : field->kind == SIMPLE_FIELD_FLUX ? 3
                                                    : 5;
  const int potentials = field->kind == SIMPLE_FIELD_MEISS    ? 2
                         : field->kind == SIMPLE_FIELD_ALBERT ? 1
                                                              : 0;
  GcTracer *t = new (std::nothrow) GcTracer;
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
  f.collisions = *collisions;
  const StepScales scales = step_scales(field, t->form);
  f.r_double = scales.r_double;
  f.momentum = scales.momentum;
  return t;
}

extern "C" void simple_simd_destroy(void *tracer) { delete static_cast<GcTracer *>(tracer); }

extern "C" void simple_simd_trace(const void *tracer,
                                  const struct simple_trace_callbacks *callbacks,
                                  void *context) {
  SIMPLE_BEST(kTrace)(static_cast<const GcTracer *>(tracer)->field, *callbacks, context);
}

extern "C" int simple_simd_kick(const void *tracer, struct simple_simd_marker *marker,
                                 int steps, int64_t index) {
  return SIMPLE_BEST(kKick)(static_cast<const GcTracer *>(tracer)->field, *marker, steps, index);
}

extern "C" int simple_collide(const struct simple_collision_table *collisions, double x,
                              double tau, int64_t id, int64_t index, double *p, double *par) {
  return SIMPLE_BEST(kCollide)(*collisions, x, tau, id, index, p, par);
}

extern "C" int simple_collide_velocity(const struct simple_collision_table *collisions,
                                       double x, double tau, int64_t id, int64_t index,
                                       double *v) {
  return SIMPLE_BEST(kCollideVelocity)(*collisions, x, tau, id, index, v, nullptr);
}

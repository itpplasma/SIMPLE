// Set-up of the vectorised full orbit and choice of its kernels for this processor.
#include "orbit_fo_simd.h"

#include <math.h>

#include <new>
#include <vector>

#include "orbit_tracers.h"
#include "simd_isa.h"

namespace {

constexpr int kQuantities = 4;

// Coefficients c(-1..n) of the cubic B-splines through f(0..n-1), stored in c[0..n+1].
// They solve c(j-1) + 4 c(j) + c(j+1) = 6 f(j). A periodic f has f(n-1) = f(0). Otherwise
// the third derivative is continuous at the points next to the ends.
void cubic_coefficients(const std::vector<double> &f, bool periodic,
                        std::vector<double> &c) {
  const int n = (int)f.size();
  double *a = c.data() + 1;
  if (periodic) {
    // The inverse of the operator is a pair of recursive filters with this pole.
    const double z = sqrt(3.0) - 2.0;
    const int m = n - 1, reach = 32;
    double sum = 0.0;  // of z^j f(-j), by Horner's rule
    for (int j = reach; j >= 0; --j) sum = sum * z + f[((-j) % m + m) % m];
    std::vector<double> forward(m);
    forward[0] = sum;
    for (int j = 1; j < m; ++j) forward[j] = f[j] + z * forward[j - 1];
    sum = 0.0;
    for (int j = reach; j >= 0; --j) sum = sum * z + forward[(m - 1 + j) % m];
    a[m - 1] = -z * sum;
    for (int j = m - 2; j >= 0; --j) a[j] = z * (a[j + 1] - forward[j]);
    for (int j = 0; j < m; ++j) a[j] *= 6.0;
    a[-1] = a[m - 1];
    a[m] = a[0];
    a[m + 1] = a[1 % m];
    return;
  }
  a[1] = (8.0 * f[1] - f[0] - f[2]) / 6.0;
  a[n - 2] = (8.0 * f[n - 2] - f[n - 1] - f[n - 3]) / 6.0;
  std::vector<double> pivot(n);
  for (int j = 2; j < n - 2; ++j) {
    pivot[j] = 1.0 / (4.0 - (j > 2 ? pivot[j - 1] : 0.0));
    a[j] = (6.0 * f[j] - a[j - 1]) * pivot[j];
  }
  for (int j = n - 3; j >= 2; --j) a[j] -= pivot[j] * a[j + 1];
  a[0] = 6.0 * f[1] - 4.0 * a[1] - a[2];
  a[-1] = 6.0 * f[0] - 4.0 * a[0] - a[1];
  a[n - 1] = 6.0 * f[n - 2] - 4.0 * a[n - 2] - a[n - 3];
  a[n] = 6.0 * f[n - 1] - 4.0 * a[n - 1] - a[n - 2];
}

// The coefficients over the grid of f, along one direction after the other.
std::vector<double> cubic_nodes(const simple_fo_field &f) {
  std::vector<double> from(f.values, f.values + (size_t)kQuantities * f.num_points[0] *
                                                    f.num_points[1] * f.num_points[2]);
  size_t stride = kQuantities;
  for (int d = 0; d < 3; ++d) {
    const size_t n = f.num_points[d], m = n + 2, outer = from.size() / (stride * n);
    std::vector<double> to(stride * m * outer), line(n), c(m);
    for (size_t o = 0; o < outer; ++o)
      for (size_t i = 0; i < stride; ++i) {
        for (size_t k = 0; k < n; ++k) line[k] = from[(o * n + k) * stride + i];
        cubic_coefficients(line, d > 0, c);
        for (size_t k = 0; k < m; ++k) to[(o * m + k) * stride + i] = c[k];
      }
    from.swap(to);
    stride *= m;
  }
  return from;
}

}  // namespace

extern "C" void *simple_fo_create(const struct simple_fo_field *f,
                                  const struct simple_collision_table *collisions) {
  FoTracer *t = new (std::nothrow) FoTracer();
  if (!t) return nullptr;
  const std::vector<double> nodes = cubic_nodes(*f);
  double mean[kQuantities] = {};
  for (size_t i = 0; i < nodes.size(); ++i) mean[i % kQuantities] += nodes[i];
  for (double &m : mean) m /= nodes.size() / kQuantities;
  // The kernels load whole registers from the end of a row.
  t->nodes.assign(nodes.size() + 32, 0.0f);
  for (size_t i = 0; i < nodes.size(); ++i)
    t->nodes[i] = (float)(nodes[i] - mean[i % kQuantities]);
  SimdField &g = t->field.grid;
  g.nodes = t->nodes.data();
  g.aphi = {f->pitch, f->pitch_points, f->pitch_x_min, f->pitch_h_step};
  for (int d = 0; d < 3; ++d) {
    g.num_points[d] = f->num_points[d];
    g.x_min[d] = f->x_min[d];
    g.inv_h_step[d] = 1.0 / f->h_step[d];
    if (d < 2) g.node_count[d] = f->num_points[d] + 2;
    t->field.origin[d] = mean[d];
  }
  g.mean[3] = (float)mean[3];
  g.phi_period = f->phi_period;
  g.collisions = *collisions;
  t->field.direction = f->direction;
  t->field.pauli = f->pauli != 0;
  return t;
}

extern "C" void simple_fo_destroy(void *tracer) { delete static_cast<FoTracer *>(tracer); }

extern "C" void simple_fo_trace(const void *tracer,
                                const struct simple_trace_callbacks *callbacks,
                                void *context) {
  SIMPLE_BEST(kFoTrace)(static_cast<const FoTracer *>(tracer)->field, *callbacks, context);
}

extern "C" int simple_fo_kick(const void *tracer, struct simple_fo_marker *marker, int steps,
                               int64_t index) {
  return SIMPLE_BEST(kFoKick)(static_cast<const FoTracer *>(tracer)->field, *marker, steps, index);
}

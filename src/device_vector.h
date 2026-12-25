// The vector types of simd_vector.h with a single lane, for the threads of CUDA and Metal.
#ifndef SIMPLE_DEVICE_VECTOR_H
#define SIMPLE_DEVICE_VECTOR_H

#include "orbit_simd_params.h"

#ifdef __METAL_VERSION__
#define SIMPLE_BOTH
#define SIMPLE_UNROLL _Pragma("clang loop unroll(full)")
// A call would keep the arrays of a step in memory, which costs up to a factor of five.
#define SIMPLE_OUTLINE AI
#else
#include <math.h>
#include <stdint.h>
#define AI __device__ __forceinline__
#define SIMPLE_BOTH __host__ __device__
#define SIMPLE_UNROLL _Pragma("unroll")
#define SIMPLE_OUTLINE __device__
#endif

SHARED_STEPS {

CONSTANT int L = 1;
typedef float VT;
typedef int MT;

struct V {
  VT v;
  AI V() {}
  AI V(double x) : v((float)x) {}
  AI V(VT x) : v(x) {}
  AI void set(int, float x) { v = x; }
  AI float get(int) const { return v; }
};
AI V operator+(V a, V b) { return V(a.v + b.v); }
AI V operator-(V a, V b) { return V(a.v - b.v); }
AI V operator*(V a, V b) { return V(a.v * b.v); }
AI V operator/(V a, V b) { return V(a.v / b.v); }
AI V operator-(V a) { return V(-a.v); }
#ifndef __METAL_VERSION__
using ::sqrt;
#endif
AI V sqrt(V a) { return V(sqrtf(a.v)); }
AI V sel(MT m, V a, V b) { return m ? a : b; }
AI V vabs(V a) { return V(fabsf(a.v)); }
AI V vmax(V a, V b) { return V(a.v > b.v ? a.v : b.v); }
AI V vmin(V a, V b) { return V(a.v < b.v ? a.v : b.v); }
AI MT vless(V a, V b) { return a.v < b.v; }
AI V vexp(V a) { return V(expf(a.v)); }
AI V vlog(V a) { return V(logf(a.v)); }
AI V verf_above_1(V x, V) { return V(erff(x.v)); }

struct M {
  bool p;
};
struct D {
  double p;
  AI D() {}
  AI D(double x) : p(x) {}
  AI double get(int) const { return p; }
  AI void set(int, double x) { p = x; }
};
AI D operator+(D a, D b) { return D(a.p + b.p); }
AI D operator-(D a, D b) { return D(a.p - b.p); }
AI D operator*(D a, D b) { return D(a.p * b.p); }
AI D operator/(D a, D b) { return D(a.p / b.p); }
AI D operator-(D a) { return D(-a.p); }
AI M operator<(D a, D b) { return M{a.p < b.p}; }
AI M operator>(D a, D b) { return M{a.p > b.p}; }
AI M operator&(M a, M b) { return M{a.p && b.p}; }
AI M operator|(M a, M b) { return M{a.p || b.p}; }
AI M operator~(M a) { return M{!a.p}; }
AI D sel(M m, D a, D b) { return m.p ? a : b; }
AI D dmin(D a, D b) { return a.p < b.p ? a : b; }
AI D dmax(D a, D b) { return a.p > b.p ? a : b; }
AI D sqrt(D a) { return D(sqrt(a.p)); }
AI D dfloor(D a) { return D(floor(a.p)); }
AI unsigned bits(M m) { return m.p; }
AI V low(D a) { return V((float)a.p); }
AI D high(V a) { return D((double)a.v); }
AI MT narrow(M m) { return m.p; }

#define SIMPLE_KERNEL AI
#include "generated/quintic.h"

CONSTANT double kTwoPi = PRECISE(6.2831854820251465, -1.748455600074497e-07);

template <int n>
AI void load(TABLE const float *from, LOCAL float (&to)[n]) {
#ifdef __METAL_VERSION__
  // The compiler joins no loads itself.
  SIMPLE_UNROLL for (int i = 0; i + 4 <= n; i += 4) {
    const float4 four = float4(*(TABLE const packed_float4 *)(from + i));
    SIMPLE_UNROLL for (int k = 0; k < 4; ++k) to[i + k] = four[k];
  }
  SIMPLE_UNROLL for (int i = n / 4 * 4; i < n; ++i) to[i] = from[i];
#else
  SIMPLE_UNROLL for (int i = 0; i < n; ++i) to[i] = from[i];
#endif
}

// As field_v of simd_vector.h. The values of the potentials are left out if `potential` is
// null.
template <int nq, int np, bool kSecond, int N = 6>
AI void field_v(LOCAL const SimdField &F, const D x[3], LOCAL D *potential, LOCAL V *y, LOCAL V *dy, LOCAL V *d2y) {
  constexpr int nd = kSecond ? 3 : 2, kPlane = kSecond ? 6 : 3, kResults = kSecond ? 10 : 4;
  float w[3][nd][N];
  int cell[3];
  double t0 = 0.0;
  SIMPLE_UNROLL for (int j = 0; j < 3; ++j) {
    const double xn = (x[j].p - F.x_min[j]) * F.inv_h_step[j];
    cell[j] = max(0, min(F.num_points[j] - 2, (int)xn));
    if (j == 0) t0 = xn - cell[0];
    const float t = (float)(xn - cell[j]);
    auto store = [&](int d, LOCAL const float(&a)[N]) {
      SIMPLE_UNROLL for (int i = 0; i < N; ++i) w[j][d][i] = a[i];
    };
    if constexpr (N == 4) {
      const auto o = bspline3_weights(bspline3_weights_in<float>{t});
      store(0, {o.w0, o.w1, o.w2, o.w3});
      store(1, {o.d0, o.d1, o.d2, o.d3});
    } else {
      const auto o = bspline5_weights(bspline5_weights_in<float>{t});
      store(0, {o.w0, o.w1, o.w2, o.w3, o.w4, o.w5});
      store(1, {o.d0, o.d1, o.d2, o.d3, o.d4, o.d5});
    }
    if constexpr (kSecond) {
      const auto e = bspline5_curvatures(bspline5_curvatures_in<float>{t});
      store(2, {e.e0, e.e1, e.e2, e.e3, e.e4, e.e5});
    }
  }
  const int row = F.node_count[0] * nq;
  TABLE const float *corner =
      F.nodes + ((size_t)cell[2] * F.node_count[1] + cell[1]) * row + cell[0] * nq;
  // Orders of the derivative in (rho, theta) of the sums over a plane, and of each result
  // the plane sum and the order in phi.
  constexpr int kRho[6] = {0, 1, 0, 2, 1, 0}, kTheta[6] = {0, 0, 1, 0, 1, 2};
  constexpr int kSum[10] = {0, 1, 2, 0, 3, 4, 1, 5, 2, 0},
                kPhi[10] = {0, 0, 0, 1, 0, 0, 1, 0, 1, 2};
  // The weights of a derivative add up to zero, so the grid spacing divides the sums only.
  const float h[3] = {(float)F.inv_h_step[0], (float)F.inv_h_step[1],
                      (float)F.inv_h_step[2]};
  const float unit[10] = {1.0f,        h[0],        h[1],        h[2],        h[0] * h[0],
                          h[0] * h[1], h[0] * h[2], h[1] * h[1], h[1] * h[2], h[2] * h[2]};
  float sum[nq][kResults] = {};
  SIMPLE_UNROLL for (int k = 0; k < N; ++k) {
    TABLE const float *plane = corner + (size_t)k * F.node_count[1] * row;
    float a[nq][kPlane] = {};
    SIMPLE_UNROLL for (int j = 0; j < N; ++j) {
      float c[N * nq];
      load(plane + j * row, c);
      SIMPLE_UNROLL for (int q = 0; q < nq; ++q) {
        float b[nd] = {};
        SIMPLE_UNROLL for (int i = 0; i < N; ++i)
          SIMPLE_UNROLL for (int d = 0; d < nd; ++d) b[d] = fmaf(w[0][d][i], c[i * nq + q], b[d]);
        SIMPLE_UNROLL for (int m = 0; m < kPlane; ++m)
          a[q][m] = fmaf(w[1][kTheta[m]][j], b[kRho[m]], a[q][m]);
      }
    }
    SIMPLE_UNROLL for (int q = 0; q < nq; ++q)
      SIMPLE_UNROLL for (int m = 0; m < kResults; ++m)
        sum[q][m] = fmaf(w[2][kPhi[m]][k], a[q][kSum[m]], sum[q][m]);
  }
  SIMPLE_UNROLL for (int q = 0; q < nq; ++q) {
    y[q] = V(F.mean[q] + sum[q][0]);
    SIMPLE_UNROLL for (int j = 0; j < 3; ++j) dy[3 * q + j] = V(sum[q][1 + j] * unit[1 + j]);
    if constexpr (kSecond) {
      SIMPLE_UNROLL for (int j = 0; j < 6; ++j) d2y[6 * q + j] = V(sum[q][4 + j] * unit[4 + j]);
    }
  }
  if constexpr (np > 0) {
    // The radial profile of the potentials, relative to its first coefficient.
    double wd[6] = {};
    if (potential) {
      const auto o = bspline5_weights(bspline5_weights_in<double>{t0});
      wd[1] = o.w1, wd[2] = o.w2, wd[3] = o.w3, wd[4] = o.w4, wd[5] = o.w5;
    }
    SIMPLE_UNROLL for (int q = 0; q < np; ++q) {
      TABLE const double *c = F.profiles + q * F.node_count[0] + cell[0];
      double value = 0.0;
      float slope = 0.0f, curvature = 0.0f;
      SIMPLE_UNROLL for (int i = 1; i < 6; ++i) {
        const double step = c[i] - c[0];
        value = fma(wd[i], step, value);
        slope = fmaf(w[0][1][i], (float)step, slope);
        if constexpr (kSecond) curvature = fmaf(w[0][2][i], (float)step, curvature);
      }
      if (potential) potential[q] = D(c[0] + value + y[q].v);
      dy[3 * q] = dy[3 * q] + V(slope * unit[1]);
      if constexpr (kSecond) d2y[6 * q] = d2y[6 * q] + V(curvature * unit[4]);
    }
  }
}

template <int nq>
AI void profile_v(LOCAL const SimdProfile &s, const D x, LOCAL D *y, LOCAL V *y_r, LOCAL V *y_rr, LOCAL V *y_rrr) {
  const double xn = (x.p - s.x_min) / s.h_step;
  const int c = max(0, min(s.num_points - 2, (int)floor(xn)));
  TABLE const double *p = s.coeff + (int64_t)c * (6 * nq);
  for (int q = 0; q < nq; ++q) {
    const auto o = quintic_profile(quintic_profile_in<float>{
        (float)((xn - c) * s.h_step), (float)p[nq + q], (float)p[2 * nq + q],
        (float)p[3 * nq + q], (float)p[4 * nq + q], (float)p[5 * nq + q]});
    y[q] = D(p[q] + (double)o.dy);
    y_r[q] = V(o.y_r);
    y_rr[q] = V(o.y_rr);
    y_rrr[q] = V(o.y_rrr);
  }
}

}  // namespace

#endif

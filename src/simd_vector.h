// Vector types and the spline evaluation of the vectorised tracers, one marker per lane
// of the vector registers. Each kernel file includes it once per instruction set.
#ifndef SIMPLE_SIMD_VECTOR_H
#define SIMPLE_SIMD_VECTOR_H

#include <math.h>
#include <stdint.h>
#include <string.h>

#include "orbit_simd_params.h"
#if defined(__AVX2__)
#include <immintrin.h>
#endif

#define AI inline __attribute__((always_inline))

namespace {

#if defined(__AVX512F__)
constexpr int L = 16;
#elif defined(__AVX2__)
constexpr int L = 8;
#else
constexpr int L = 4;
#endif
constexpr int H = L / 2;

// Single-precision lanes fill one register, double-precision ones two: GCC splits longer
// vectors into scalars.
typedef float VT __attribute__((vector_size(4 * L)));
typedef int32_t MT __attribute__((vector_size(4 * L)));
typedef double DV __attribute__((vector_size(4 * L)));
typedef int64_t LV __attribute__((vector_size(4 * L)));
typedef float VH __attribute__((vector_size(2 * L)));
typedef int32_t MH __attribute__((vector_size(2 * L)));

struct V {
  VT v;
  AI V() {}
  AI V(double x) : v(VT{} + (float)x) {}
  AI V(VT x) : v(x) {}
  AI void set(int l, float x) { v[l] = x; }
  AI float get(int l) const { return v[l]; }
};
AI V operator+(V a, V b) { return V(a.v + b.v); }
AI V operator-(V a, V b) { return V(a.v - b.v); }
AI V operator*(V a, V b) { return V(a.v * b.v); }
AI V operator/(V a, V b) { return V(a.v / b.v); }
AI V operator-(V a) { return V(-a.v); }
AI V sqrt(V a) {
#if defined(__AVX512F__)
  return V((VT)_mm512_sqrt_ps((__m512)a.v));
#elif defined(__AVX2__)
  return V((VT)_mm256_sqrt_ps((__m256)a.v));
#else
  for (int l = 0; l < L; ++l) a.v[l] = __builtin_sqrtf(a.v[l]);
  return a;
#endif
}
AI V sel(MT m, V a, V b) { return V(m ? a.v : b.v); }
AI V vabs(V a) { return sel(a.v < 0, -a, a); }
AI V vmax(V a, V b) { return sel(a.v > b.v, a, b); }
AI V vmin(V a, V b) { return sel(a.v < b.v, a, b); }
AI MT vless(V a, V b) { return a.v < b.v; }
// The polynomials of Cephes' expf and logf. exp vanishes below -87.
AI V vexp(V a) {
  const V x = vmax(a, V(-87.0));
  const MT n = __builtin_convertvector((x.v * 1.44269504f) - 0.5f, MT);
  const V k((VT)__builtin_convertvector(n, VT));
  const V r = (x - k * V(0.693359375)) - k * V(-2.12194440e-4);
  const V y = ((((V(1.9875691500e-4) * r + V(1.3981999507e-3)) * r + V(8.3334519073e-3)) * r +
                V(4.1665795894e-2)) * r + V(1.6666665459e-1)) * r + V(5.0000001201e-1);
  const V m = V(1.0) + r + r * r * y;
  return sel(a.v < -87.0f, V(0.0), V((VT)((MT)m.v + (n << 23))));
}
AI V vlog(V a) {
  // a = 2^n m with sqrt(1/2) <= m < sqrt(2).
  const MT n = ((MT)a.v - 0x3f3504f3) >> 23;
  const V m((VT)((MT)a.v - (n << 23)));
  const V k((VT)__builtin_convertvector(n, VT));
  const V r = m - V(1.0), z = r * r;
  const V y = ((((((((V(7.0376836292e-2) * r + V(-1.1514610310e-1)) * r + V(1.1676998740e-1)) * r +
                    V(-1.2420140846e-1)) * r + V(1.4249322787e-1)) * r + V(-1.6668057665e-1)) * r +
                 V(2.0000714765e-1)) * r + V(-2.4999993993e-1)) * r + V(3.3333331174e-1)) * r * z;
  return k * V(0.693359375) + (r + (y + k * V(-2.12194440e-4) - V(0.5) * z));
}
// erf(x) for x >= 1 to 1.5e-7, Abramowitz and Stegun 7.1.26, with x2 = x**2.
AI V verf_above_1(V x, V x2) {
  const V t = V(1.0) / (V(1.0) + V(0.3275911) * x);
  return V(1.0) - ((((V(1.061405429) * t + V(-1.453152027)) * t + V(1.421413741)) * t +
                    V(-0.284496736)) * t + V(0.254829592)) * t * vexp(-x2);
}

struct M {
  LV p[2];
};
struct D {
  DV p[2];
  AI D() {}
  AI D(double x) { p[0] = p[1] = DV{} + x; }
  AI double get(int l) const { return p[l / H][l % H]; }
  AI void set(int l, double x) { p[l / H][l % H] = x; }
};
#define BINARY(R, A, op)                  \
  AI R operator op(const A &a, const A &b) { \
    R c;                                  \
    c.p[0] = a.p[0] op b.p[0];            \
    c.p[1] = a.p[1] op b.p[1];            \
    return c;                             \
  }
BINARY(D, D, +)
BINARY(D, D, -)
BINARY(D, D, *)
BINARY(D, D, /)
BINARY(M, D, <)
BINARY(M, D, >)
BINARY(M, M, &)
BINARY(M, M, |)
#undef BINARY
AI D operator-(D a) {
  a.p[0] = -a.p[0];
  a.p[1] = -a.p[1];
  return a;
}
AI M operator~(M a) {
  a.p[0] = ~a.p[0];
  a.p[1] = ~a.p[1];
  return a;
}
AI M first_lane() {
  M m = {};
  m.p[0][0] = -1;
  return m;
}
AI D sel(const M &m, const D &a, const D &b) {
  D c;
  c.p[0] = m.p[0] ? a.p[0] : b.p[0];
  c.p[1] = m.p[1] ? a.p[1] : b.p[1];
  return c;
}
AI D dmin(const D &a, const D &b) { return sel(a < b, a, b); }
AI D dmax(const D &a, const D &b) { return sel(a > b, a, b); }
AI D sqrt(D a) {
#if defined(__AVX512F__)
  for (DV &q : a.p) q = (DV)_mm512_sqrt_pd((__m512d)q);
#elif defined(__AVX2__)
  for (DV &q : a.p) q = (DV)_mm256_sqrt_pd((__m256d)q);
#else
  for (DV &q : a.p)
    for (int l = 0; l < H; ++l) q[l] = __builtin_sqrt(q[l]);
#endif
  return a;
}
AI D dfloor(D a) {
#if defined(__AVX512F__)
  for (DV &q : a.p) q = (DV)_mm512_floor_pd((__m512d)q);
#elif defined(__AVX2__)
  for (DV &q : a.p) q = (DV)_mm256_floor_pd((__m256d)q);
#else
  for (DV &q : a.p)
    for (int l = 0; l < H; ++l) q[l] = __builtin_floor(q[l]);
#endif
  return a;
}
AI unsigned bits(const M &m) {
#if defined(__AVX512F__)
  return (unsigned)_mm512_movepi64_mask((__m512i)m.p[0]) |
         (unsigned)_mm512_movepi64_mask((__m512i)m.p[1]) << H;
#elif defined(__AVX2__)
  return (unsigned)_mm256_movemask_pd((__m256d)m.p[0]) |
         (unsigned)_mm256_movemask_pd((__m256d)m.p[1]) << H;
#else
  unsigned r = 0;
  for (int l = 0; l < L; ++l) r |= (unsigned)(m.p[l / H][l % H] & 1) << l;
  return r;
#endif
}
AI V low(const D &d) {
  const VH h[2] = {__builtin_convertvector(d.p[0], VH), __builtin_convertvector(d.p[1], VH)};
  VT v;
  memcpy(&v, h, sizeof v);
  return V(v);
}
AI D high(V a) {
  VH h[2];
  memcpy(h, &a.v, sizeof h);
  D d;
  d.p[0] = __builtin_convertvector(h[0], DV);
  d.p[1] = __builtin_convertvector(h[1], DV);
  return d;
}
AI MT narrow(const M &m) {
  const MH h[2] = {__builtin_convertvector(m.p[0], MH), __builtin_convertvector(m.p[1], MH)};
  MT v;
  memcpy(&v, h, sizeof v);
  return v;
}

#define SIMPLE_KERNEL static AI
#define SIMPLE_BOTH
#define SIMPLE_UNROLL
#define SIMPLE_OUTLINE __attribute__((noinline))
#include "generated/quintic.h"

constexpr double kTwoPi = 6.28318530717958;  // as in libneo and SIMPLE util

AI void transpose(VT r[L]) {
#if defined(__AVX2__) && !defined(__AVX512F__)
  __m256 *m = (__m256 *)r, t[8], u[8];
  for (int i = 0; i < 4; ++i) {
    t[2 * i] = _mm256_unpacklo_ps(m[2 * i], m[2 * i + 1]);
    t[2 * i + 1] = _mm256_unpackhi_ps(m[2 * i], m[2 * i + 1]);
  }
  for (int i = 0; i < 2; ++i) {
    u[4 * i + 0] = _mm256_shuffle_ps(t[4 * i], t[4 * i + 2], 0x44);
    u[4 * i + 1] = _mm256_shuffle_ps(t[4 * i], t[4 * i + 2], 0xee);
    u[4 * i + 2] = _mm256_shuffle_ps(t[4 * i + 1], t[4 * i + 3], 0x44);
    u[4 * i + 3] = _mm256_shuffle_ps(t[4 * i + 1], t[4 * i + 3], 0xee);
  }
  for (int i = 0; i < 4; ++i) {
    m[i] = _mm256_permute2f128_ps(u[i], u[i + 4], 0x20);
    m[i + 4] = _mm256_permute2f128_ps(u[i], u[i + 4], 0x31);
  }
#else
  // log2(L) interleavings of the rows i and i + L/2.
  for (int n = 1; n < L; n *= 2) {
    VT t[L];
    for (int i = 0; i < L / 2; ++i) {
#if defined(__AVX512F__)
      const __m512i lo = _mm512_setr_epi32(0, 16, 1, 17, 2, 18, 3, 19, 4, 20, 5, 21, 6, 22, 7, 23);
      const __m512i hi = _mm512_add_epi32(lo, _mm512_set1_epi32(8));
      t[2 * i] = (VT)_mm512_permutex2var_ps((__m512)r[i], lo, (__m512)r[i + L / 2]);
      t[2 * i + 1] = (VT)_mm512_permutex2var_ps((__m512)r[i], hi, (__m512)r[i + L / 2]);
#else
      const VT a = r[i], b = r[i + L / 2];
      t[2 * i] = VT{a[0], b[0], a[1], b[1]};
      t[2 * i + 1] = VT{a[2], b[2], a[3], b[3]};
#endif
    }
    memcpy(r, t, sizeof t);
  }
#endif
}

// Values y, gradients dy and with kSecond the second derivatives d2y (rr rt rp tt tp pp)
// of the quantities at x. The values of the potentials go to `potential` in double
// precision. The angles are contracted per lane over whole rows of coefficients, x_1
// across the lanes. N is 6 for quintic and 4 for cubic B-splines.
template <int nq, int np, bool kSecond, int N = 6>
AI void field_v(const SimdField &F, const D x[3], D *potential, V *y, V *dy, V *d2y) {
  constexpr int nd = kSecond ? 3 : 2, W = (N * nq + L - 1) / L, nc = kSecond ? 6 : 3;
  alignas(64) float w[3][3][N][L];
  int64_t cell[3][L];
  D t0;
  for (int j = 0; j < 3; ++j) {
    const D xn = (x[j] - D(F.x_min[j])) * D(F.inv_h_step[j]);
    const D c = dmax(D(0.0), dmin(D(F.num_points[j] - 2), dfloor(xn)));
    for (int l = 0; l < L; ++l) cell[j][l] = (int64_t)c.get(l);
    if (j == 0) t0 = xn - c;
    const V t = low(xn - c);
    auto store = [&](int d, const V(&a)[N]) __attribute__((always_inline)) {
      for (int i = 0; i < N; ++i) memcpy(w[j][d][i], &a[i], sizeof(V));
    };
    if constexpr (N == 4) {
      const auto o = bspline3_weights(bspline3_weights_in<V>{t});
      store(0, {o.w0, o.w1, o.w2, o.w3});
      store(1, {o.d0, o.d1, o.d2, o.d3});
    } else {
      const auto o = bspline5_weights(bspline5_weights_in<V>{t});
      store(0, {o.w0, o.w1, o.w2, o.w3, o.w4, o.w5});
      store(1, {o.d0, o.d1, o.d2, o.d3, o.d4, o.d5});
    }
    if constexpr (kSecond) {
      const auto e = bspline5_curvatures(bspline5_curvatures_in<V>{t});
      store(2, {e.e0, e.e1, e.e2, e.e3, e.e4, e.e5});
    }
  }
  const size_t row = (size_t)F.node_count[0] * nq, plane = row * F.node_count[1];
  // Derivatives (theta, phi) of order 00 10 01 and 20 11 02.
  VT buf[nc][W][L];
  for (int l = 0; l < L; ++l) {
    const float *corner = F.nodes + cell[2][l] * plane + cell[1][l] * row + cell[0][l] * nq;
    VT r[nc][W] = {};
    for (int j = 0; j < N; ++j) {
      VT a[nd][W] = {};
      for (int k = 0; k < N; ++k) {
        const float *p = corner + k * plane + j * row;
        for (int m = 0; m < W; ++m) {
          VT c;
          memcpy(&c, p + m * L, sizeof c);
          for (int d = 0; d < nd; ++d) a[d][m] += w[2][d][k][l] * c;
        }
      }
      for (int m = 0; m < W; ++m) {
        r[0][m] += w[1][0][j][l] * a[0][m];
        r[1][m] += w[1][1][j][l] * a[0][m];
        r[2][m] += w[1][0][j][l] * a[1][m];
        if constexpr (kSecond) {
          r[3][m] += w[1][2][j][l] * a[0][m];
          r[4][m] += w[1][1][j][l] * a[1][m];
          r[5][m] += w[1][0][j][l] * a[2][m];
        }
      }
    }
    for (int c = 0; c < nc; ++c)
      for (int m = 0; m < W; ++m) buf[c][m][l] = r[c][m];
  }
  for (int c = 0; c < nc; ++c)
    for (int m = 0; m < W; ++m) transpose(buf[c][m]);
  auto dot = [&](int c, int d, int q) __attribute__((always_inline)) {
    VT s{};
    for (int i = 0; i < N; ++i) {
      const int e = i * nq + q;
      VT weight;
      memcpy(&weight, w[0][d][i], sizeof weight);
      s += weight * buf[c][e / L][e % L];
    }
    return V(s);
  };
  // The weights of a derivative add up to zero, so the grid spacing divides the sums only.
  const V h1(F.inv_h_step[0]), h2(F.inv_h_step[1]), h3(F.inv_h_step[2]);
  const V h11 = h1 * h1, h12 = h1 * h2, h13 = h1 * h3, h22 = h2 * h2, h23 = h2 * h3,
          h33 = h3 * h3;
  for (int q = 0; q < nq; ++q) {
    y[q] = dot(0, 0, q) + V((double)F.mean[q]);
    dy[3 * q] = dot(0, 1, q) * h1;
    dy[3 * q + 1] = dot(1, 0, q) * h2;
    dy[3 * q + 2] = dot(2, 0, q) * h3;
    if constexpr (kSecond) {
      d2y[6 * q] = dot(0, 2, q) * h11;
      d2y[6 * q + 1] = dot(1, 1, q) * h12;
      d2y[6 * q + 2] = dot(2, 1, q) * h13;
      d2y[6 * q + 3] = dot(3, 0, q) * h22;
      d2y[6 * q + 4] = dot(4, 0, q) * h23;
      d2y[6 * q + 5] = dot(5, 0, q) * h33;
    }
  }
  if constexpr (np > 0) {
    // The radial profile of the potentials, relative to its first coefficient.
    bspline5_weights_in<D> in;
    in.t = t0;
    const auto o = bspline5_weights(in);
    const D wd[5] = {o.w1, o.w2, o.w3, o.w4, o.w5};
    for (int q = 0; q < np; ++q) {
      D c[6];
      for (int l = 0; l < L; ++l) {
        const double *p = F.profiles + (size_t)q * F.node_count[0] + cell[0][l];
        for (int i = 0; i < 6; ++i) c[i].set(l, p[i]);
      }
      D value(0.0);
      V slope(0.0), curvature(0.0);
      for (int i = 1; i < 6; ++i) {
        const D step = c[i] - c[0];
        value = value + wd[i - 1] * step;
        V d1, d2;
        memcpy(&d1, w[0][1][i], sizeof d1);
        slope = slope + d1 * low(step);
        if constexpr (kSecond) {
          memcpy(&d2, w[0][2][i], sizeof d2);
          curvature = curvature + d2 * low(step);
        }
      }
      potential[q] = c[0] + value + high(y[q]);
      dy[3 * q] = dy[3 * q] + slope * h1;
      if constexpr (kSecond) d2y[6 * q] = d2y[6 * q] + curvature * h11;
    }
  }
}

// nq quintic profiles at x: the values in double, three derivatives in single precision.
template <int nq>
AI void profile_v(const SimdProfile &s, const D &x, D *y, V *y_r, V *y_rr, V *y_rrr) {
  const D xn = (x - D(s.x_min)) * D(1.0 / s.h_step);
  const D c = dmax(D(0.0), dmin(D(s.num_points - 2), dfloor(xn)));
  const V xl = low((xn - c) * D(s.h_step));
  D co[nq][6];
  for (int l = 0; l < L; ++l) {
    const double *p = s.coeff + (int64_t)c.get(l) * (6 * nq);
    for (int q = 0; q < nq; ++q)
      for (int i = 0; i < 6; ++i) co[q][i].set(l, p[i * nq + q]);
  }
  for (int q = 0; q < nq; ++q) {
    quintic_profile_in<V> in;
    in.x = xl;
    in.c1 = low(co[q][1]);
    in.c2 = low(co[q][2]);
    in.c3 = low(co[q][3]);
    in.c4 = low(co[q][4]);
    in.c5 = low(co[q][5]);
    const auto o = quintic_profile(in);
    y[q] = co[q][0] + high(o.dy);
    y_r[q] = o.y_r;
    y_rr[q] = o.y_rr;
    y_rrr[q] = o.y_rrr;
  }
}

// Trace markers on the lanes until call.next returns 0. put loads a marker into a lane,
// read stores it, and step advances the lanes of a mask and returns those that it moved.
// kick(mask, steps, index) applies the collisions of the last steps after every `interval`
// steps and at the end, and returns the lanes to trace on. All lanes collide together: a marker starts with an interval.
template <typename Marker, typename Put, typename Read, typename Step, typename Collide>
AI void trace_lanes(const simple_trace_callbacks &call, void *context, int interval, Put put,
                    Read read, Step step, Collide kick) {
  Marker marker[L];
  int64_t left[L], done[L];
  unsigned live = 0, waiting = 0;
  int64_t phase = 0;
  auto refill = [&](int l) {
    live &= ~(1u << l);
    done[l] = 0;
    left[l] = call.next(context, l, &marker[l]);
    if (left[l] <= 0) return;
    live |= 1u << l;
    if (interval > 0) waiting |= 1u << l;
    put(l, marker[l]);
  };
  auto finish = [&](int l) {
    read(l, marker[l]);
    call.done(context, l, &marker[l], done[l]);
    refill(l);
  };
  for (int l = 0; l < L; ++l) refill(l);
  while (live) {
    if (phase == 0 || !(live & ~waiting)) phase = waiting = 0;
    const unsigned moving = live & ~waiting;
    M take = {};
    int64_t run = 0, until = interval > 0 ? interval - phase : INT64_MAX;
    for (int l = 0; l < L; ++l) {
      const bool on = moving >> l & 1;
      take.p[l / H][l % H] = on ? -1 : 0;
      if (on && left[l] < until) until = left[l];
    }
    unsigned fail = 0;
    while (run < until && !fail) {
      fail = moving & ~bits(step(take));
      ++run;
    }
    unsigned over = 0;
    for (int l = 0; l < L; ++l) {
      if (!(moving >> l & 1)) continue;
      const bool retry = fail >> l & 1;
      done[l] += run - retry;
      left[l] -= run - retry;
      if (!retry) continue;
      read(l, marker[l]);
      if (call.step(context, l, &marker[l]) != 0) {
        over |= 1u << l;
        continue;
      }
      put(l, marker[l]);
      ++done[l];
      --left[l];
    }
    if (interval > 0) {
      phase = (phase + run) % interval;
      D steps(0.0);
      int64_t index[L] = {};
      bool any = false;
      for (int l = 0; l < L; ++l) {
        const bool due = (moving & ~over) >> l & 1 && (phase == 0 || left[l] == 0);
        take.p[l / H][l % H] = due ? -1 : 0;
        if (!due) continue;
        any = true;
        index[l] = (done[l] - 1) / interval;
        steps.set(l, (double)(done[l] - index[l] * interval));
      }
      if (any) over |= bits(take) & ~bits(kick(take, steps, index));
    }
    for (int l = 0; l < L; ++l)
      if ((moving >> l & 1) && (over >> l & 1 || left[l] == 0)) finish(l);
  }
}

}  // namespace

#endif

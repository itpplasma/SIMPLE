// The midpoint step of the guiding centre with one marker per lane of the vector
// registers, compiled once per instruction set into the namespace SIMPLE_SIMD_ISA. Every
// pointwise formula comes from gen/generate_orbit_systems.f90 and is shared with the CUDA
// tracer. The result for a marker does not depend on the others in the register.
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
AI D sel(const M &m, const D &a, const D &b) {
  D c;
  c.p[0] = m.p[0] ? a.p[0] : b.p[0];
  c.p[1] = m.p[1] ? a.p[1] : b.p[1];
  return c;
}
AI D dmin(const D &a, const D &b) { return sel(a < b, a, b); }
AI D dmax(const D &a, const D &b) { return sel(a > b, a, b); }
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
#include "generated/midpoint_boozer.h"
#include "generated/midpoint_canonical.h"
#include "generated/midpoint_flux.h"
#include "generated/quintic.h"

constexpr double kTwoPi = 6.28318530717958;  // as in libneo and SIMPLE util

constexpr int quantities(int kind) {
  return kind == SIMPLE_FIELD_BOOZER ? 1 : kind == SIMPLE_FIELD_FLUX ? 3 : 5;
}
constexpr int potentials(int kind) {
  return kind == SIMPLE_FIELD_MEISS ? 2 : kind == SIMPLE_FIELD_ALBERT ? 1 : 0;
}
constexpr bool canonical(int kind) {
  return kind == SIMPLE_FIELD_MEISS || kind == SIMPLE_FIELD_ALBERT;
}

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
// across the lanes.
template <int nq, int np, bool kSecond>
AI void field_v(const SimdField &F, const D x[3], D *potential, V *y, V *dy, V *d2y) {
  constexpr int nd = kSecond ? 3 : 2, W = (6 * nq + L - 1) / L, nc = kSecond ? 6 : 3;
  alignas(64) float w[3][3][6][L];
  int64_t cell[3][L];
  D t0;
  for (int j = 0; j < 3; ++j) {
    const D xn = (x[j] - D(F.x_min[j])) * D(F.inv_h_step[j]);
    const D c = dmax(D(0.0), dmin(D(F.num_points[j] - 2), dfloor(xn)));
    for (int l = 0; l < L; ++l) cell[j][l] = (int64_t)c.get(l);
    if (j == 0) t0 = xn - c;
    bspline5_weights_in<V> in;
    in.t = low(xn - c);
    const auto o = bspline5_weights(in);
    const V a[6] = {o.w0, o.w1, o.w2, o.w3, o.w4, o.w5};
    const V b[6] = {o.d0, o.d1, o.d2, o.d3, o.d4, o.d5};
    for (int i = 0; i < 6; ++i) {
      memcpy(w[j][0][i], &a[i], sizeof(V));
      memcpy(w[j][1][i], &b[i], sizeof(V));
    }
    if constexpr (kSecond) {
      bspline5_curvatures_in<V> in2;
      in2.t = in.t;
      const auto e = bspline5_curvatures(in2);
      const V c2[6] = {e.e0, e.e1, e.e2, e.e3, e.e4, e.e5};
      for (int i = 0; i < 6; ++i) memcpy(w[j][2][i], &c2[i], sizeof(V));
    }
  }
  const size_t row = (size_t)F.node_count[0] * nq, plane = row * F.node_count[1];
  // Derivatives (theta, phi) of order 00 10 01 and 20 11 02.
  VT buf[nc][W][L];
  for (int l = 0; l < L; ++l) {
    const float *corner = F.nodes + cell[2][l] * plane + cell[1][l] * row + cell[0][l] * nq;
    VT r[nc][W] = {};
    for (int j = 0; j < 6; ++j) {
      VT a[nd][W] = {};
      for (int k = 0; k < 6; ++k) {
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
    for (int i = 0; i < 6; ++i) {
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

struct Lanes {
  // h0, h1, h2 are the last three (r at the midpoint, d theta, d phi, d p_phi) and
  // -nhist their number.
  D z[4], pth, h0[4], h1[4], h2[4], nhist, mu, inv_ro0, dt;
  V scale[4], mu32, ro0, dt32, inv_ro0_32;
};

struct System {
  V f[4], dpth, grad[4], jac[16], label;
};

template <typename Out>
AI void unpack(const Out &o, System &m) {
  const V f[4] = {o.fvec1, o.fvec2, o.fvec3, o.fvec4};
  const V g[4] = {o.dpth_r, o.dpth_t, o.dpth_p, o.dpth_pph};
  for (int k = 0; k < 4; ++k) {
    m.f[k] = f[k];
    m.grad[k] = g[k];
  }
  m.dpth = o.dpth;
}
template <typename Out>
AI void unpack_jacobian(const Out &o, System &m) {
  const V j[16] = {o.jac11, o.jac21, o.jac31, o.jac41, o.jac12, o.jac22, o.jac32, o.jac42,
                   o.jac13, o.jac23, o.jac33, o.jac43, o.jac14, o.jac24, o.jac34, o.jac44};
  for (int k = 0; k < 16; ++k) m.jac[k] = j[k];
}

template <bool kSecond, typename A, typename B>
struct If {
  using type = A;
};
template <typename A, typename B>
struct If<false, A, B> {
  using type = B;
};

// The midpoint equations at the midpoint z with the increments d over the step.
template <int kind, bool kJacobian>
__attribute__((noinline)) void system_v(const SimdField &F, const Lanes &S, const D z[4],
                                        const V d[4], System &m) {
  constexpr int nq = quantities(kind), np = potentials(kind);
  const D theta = z[1] - dfloor(z[1] * D(1.0 / kTwoPi)) * D(kTwoPi);
  const D phi = z[2] - dfloor(z[2] * D(1.0 / F.phi_period)) * D(F.phi_period);
  V y[nq], dy[3 * nq], d2y[6 * nq];
#define FIRST(name, q)           \
  in.name = y[q];                \
  in.name##_r = dy[3 * (q)];     \
  in.name##_t = dy[3 * (q) + 1]; \
  in.name##_p = dy[3 * (q) + 2]
#define SECOND(name, q)            \
  in.name##_rr = d2y[6 * (q)];     \
  in.name##_rt = d2y[6 * (q) + 1]; \
  in.name##_rp = d2y[6 * (q) + 2]; \
  in.name##_tt = d2y[6 * (q) + 3]; \
  in.name##_tp = d2y[6 * (q) + 4]; \
  in.name##_pp = d2y[6 * (q) + 5]
  if constexpr (canonical(kind)) {
    const D x[3] = {z[0], theta, phi};
    D a[2];
    field_v<nq, np, kJacobian>(F, x, a, y, dy, d2y);
    typename If<kJacobian, midpoint_canonical_step_system_in<V>,
                midpoint_canonical_step_residual_in<V>>::type in;
    constexpr int a3 = np - 1;
    in.mu = S.mu32;
    in.ro0 = S.ro0;
    in.dt = S.dt32;
    in.dth = d[1];
    in.dph = d[2];
    in.dpph = d[3];
    in.pph = low(z[3] - a[a3] * S.inv_ro0);
    FIRST(aphi, a3);
    in.aphi = V(0.0);
    FIRST(hth, np);
    FIRST(hph, np + 1);
    FIRST(bmod, np + 2);
    in.ath = V(0.0);
    if constexpr (kind == SIMPLE_FIELD_MEISS) {
      in.gap = low(a[0] * S.inv_ro0 - S.pth);
      in.ath_r = dy[0];
      in.ath_t = dy[1];
      in.ath_p = dy[2];
    } else {
      in.gap = low(D(F.potential_slope) * S.inv_ro0 * z[0] - S.pth);
      in.ath_r = V(F.potential_slope);
      in.ath_t = in.ath_p = V(0.0);
      m.label = y[4];
    }
    in.gap_r = in.ath_r * S.inv_ro0_32;
    in.gap_t = in.ath_t * S.inv_ro0_32;
    in.gap_p = in.ath_p * S.inv_ro0_32;
    if constexpr (kJacobian) {
      SECOND(aphi, a3);
      SECOND(hth, np);
      SECOND(hph, np + 1);
      SECOND(bmod, np + 2);
      if constexpr (kind == SIMPLE_FIELD_MEISS) {
        SECOND(ath, 0);
      } else {
        in.ath_rr = in.ath_rt = in.ath_rp = in.ath_tt = in.ath_tp = in.ath_pp = V(0.0);
      }
      const auto o = midpoint_canonical_step_system(in);
      unpack(o, m);
      unpack_jacobian(o, m);
    } else {
      unpack(midpoint_canonical_step_residual(in), m);
    }
  } else {
    // sqrt(s) from the single-precision root and one Newton step.
    const V root = sqrt(low(z[0]));
    const D rd = high(root);
    const D rho = rd + (z[0] - rd * rd) * high(V(0.5) / root);
    const D x[3] = {rho, theta, phi};
    D aphi;
    V a1, a2, a3;
    profile_v<1>(F.aphi, z[0], &aphi, &a1, &a2, &a3);
    field_v<nq, 0, kJacobian>(F, x, nullptr, y, dy, d2y);
    auto common = [&](auto &in) __attribute__((always_inline)) {
      in.r = low(z[0]);
      in.sigma = V(1.0);
      in.pph = low(z[3] - aphi * S.inv_ro0);
      in.aphi = V(0.0);
      in.mu = S.mu32;
      in.ro0 = S.ro0;
      in.torflux = V(F.torflux);
      in.dt = S.dt32;
      const D slope = D(F.torflux) * S.inv_ro0;
      in.gap = low(slope * z[0] - S.pth);
      in.gap_r = low(slope);
      in.dth = d[1];
      in.dph = d[2];
      in.dpph = d[3];
      in.aphi_r = a1;
    };
    if constexpr (kind == SIMPLE_FIELD_FLUX) {
      typename If<kJacobian, midpoint_flux_step_system_in<V>,
                  midpoint_flux_step_residual_in<V>>::type in;
      common(in);
      in.aphi_rr = a2;
      FIRST(sqg, 0);
      FIRST(bth, 1);
      FIRST(bph, 2);
      if constexpr (kJacobian) {
        in.aphi_rrr = a3;
        SECOND(sqg, 0);
        SECOND(bth, 1);
        SECOND(bph, 2);
        const auto o = midpoint_flux_step_system(in);
        unpack(o, m);
        unpack_jacobian(o, m);
      } else {
        unpack(midpoint_flux_step_residual(in), m);
      }
    } else {
      typename If<kJacobian, midpoint_boozer_step_system_in<V>,
                  midpoint_boozer_step_residual_in<V>>::type in;
      common(in);
      FIRST(bmod, 0);
      D b[2];
      V b1[2], b2[2], b3[2];
      profile_v<2>(F.bcov, rho, b, b1, b2, b3);
      in.bth = low(b[0]);
      in.bph = low(b[1]);
      in.bth_r = b1[0];
      in.bph_r = b1[1];
      if constexpr (kJacobian) {
        in.aphi_rr = a2;
        in.bth_rr = b2[0];
        in.bph_rr = b2[1];
        SECOND(bmod, 0);
        const auto o = midpoint_boozer_step_system(in);
        unpack(o, m);
        unpack_jacobian(o, m);
      } else {
        unpack(midpoint_boozer_step_residual(in), m);
      }
    }
  }
#undef FIRST
#undef SECOND
}

// LU factors of a column-major 4x4 matrix. Rows are exchanged with each lower one that
// has the larger pivot, which the masks swap record.
struct Factors {
  V a[16];
  MT swap[6];
};
AI void factor(const V jac[16], Factors &g) {
  V *a = g.a;
  for (int k = 0; k < 16; ++k) a[k] = jac[k];
  int s = 0;
  for (int k = 0; k < 4; ++k) {
    for (int i = k + 1; i < 4; ++i, ++s) {
      g.swap[s] = vabs(a[i + 4 * k]).v > vabs(a[k + 4 * k]).v;
      for (int j = 0; j < 4; ++j) {
        const V p = a[k + 4 * j], q = a[i + 4 * j];
        a[k + 4 * j] = sel(g.swap[s], q, p);
        a[i + 4 * j] = sel(g.swap[s], p, q);
      }
    }
    const V inv = V(1.0) / a[5 * k];
    for (int i = k + 1; i < 4; ++i) {
      a[i + 4 * k] = a[i + 4 * k] * inv;
      for (int j = k + 1; j < 4; ++j) a[i + 4 * j] = a[i + 4 * j] - a[i + 4 * k] * a[k + 4 * j];
    }
    a[5 * k] = inv;
  }
}
AI void solve(const Factors &g, V b[4]) {
  int s = 0;
  for (int k = 0; k < 4; ++k)
    for (int i = k + 1; i < 4; ++i, ++s) {
      const V p = b[k], q = b[i];
      b[k] = sel(g.swap[s], q, p);
      b[i] = sel(g.swap[s], p, q);
    }
  for (int k = 0; k < 4; ++k)
    for (int i = k + 1; i < 4; ++i) b[i] = b[i] - g.a[i + 4 * k] * b[k];
  for (int k = 3; k >= 0; --k) {
    b[k] = b[k] * g.a[5 * k];
    for (int i = 0; i < k; ++i) b[i] = b[i] - g.a[i + 4 * k] * b[k];
  }
}

// One step of the lanes in `take`, whose states change only where it converges and the
// marker stays inside. Returns those lanes. p_theta is carried and r solved at the midpoint
// only, so no field is evaluated at the end point: z[0] is an extrapolation. The Jacobian
// of the first iterate serves the next ones too.
template <int kind>
AI M step(const SimdField &F, Lanes &G, const M &take) {
  constexpr double kTolerance = 1e-8;
  constexpr int kMaxIterations = 8;
  const D rmin(0.5 * F.r_double), rmax(F.rmax);
  const M three = G.nhist < D(-2.5), two = G.nhist < D(-1.5);
  const D c0 = sel(three, D(3.0), sel(two, D(2.0), D(1.0)));
  const D c1 = sel(three, D(-3.0), sel(two, D(-1.0), D(0.0)));
  const D c2 = sel(three, D(1.0), D(0.0));
  D start[4];
  for (int k = 0; k < 4; ++k) start[k] = c0 * G.h0[k] + c1 * G.h1[k] + c2 * G.h2[k];
  M open = take & (G.z[0] > D(F.r_double)) & (start[0] > rmin) & (start[0] < rmax);
  D r = sel(open, start[0], D(0.5));
  V d[4] = {V(0.0), low(start[1]), low(start[2]), low(start[3])};
  System m;
  Factors lu;
  V f[4], dpth, grad[4], label(0.0);
  D last(1.0);
  M good = open & ~open, refresh = good;
  for (int kit = 1; kit <= kMaxIterations; ++kit) {
    const D z[4] = {r, G.z[1] + D(0.5) * high(d[1]), G.z[2] + D(0.5) * high(d[2]),
                    G.z[3] + D(0.5) * high(d[3])};
    if (kit == 1) {
      system_v<kind, true>(F, G, z, d, m);
      factor(m.jac, lu);
    } else {
      system_v<kind, false>(F, G, z, d, m);
      if (bits(refresh & open)) {
        // Each lane decides for itself, so that its result is that of the marker alone.
        const MT mine = narrow(refresh);
        System fresh;
        Factors lu2;
        system_v<kind, true>(F, G, z, d, fresh);
        factor(fresh.jac, lu2);
        for (int k = 0; k < 16; ++k) lu.a[k] = sel(mine, lu2.a[k], lu.a[k]);
        for (int k = 0; k < 6; ++k) lu.swap[k] = mine ? lu2.swap[k] : lu.swap[k];
      }
    }
    solve(lu, m.f);
    V norm(0.0);
    for (int k = 0; k < 4; ++k) norm = vmax(norm, vabs(m.f[k]) * G.scale[k]);
    const D nd = high(norm);
    const D rate = kit > 1 ? nd / last : D(1.0);
    const D rn = r - high(m.f[0]);
    const M converged = (nd < D(0.01 * kTolerance)) |
                        ((rate < D(1.0)) & (rate * nd < D(kTolerance) * (D(1.0) - rate)));
    const M sane = (rn > rmin) & (rn < rmax) & (nd < D(1e30));
    const M now = open & converged & sane;
    const MT now32 = narrow(now), open32 = narrow(open);
    for (int k = 0; k < 4; ++k) {
      f[k] = sel(now32, m.f[k], f[k]);
      grad[k] = sel(now32, m.grad[k], grad[k]);
    }
    dpth = sel(now32, m.dpth, dpth);
    if constexpr (kind == SIMPLE_FIELD_ALBERT) label = sel(now32, m.label, label);
    r = sel(open & sane, rn, r);
    for (int k = 1; k < 4; ++k) d[k] = sel(open32, d[k] - m.f[k], d[k]);
    good = good | now;
    open = open & sane & ~converged;
    if (!bits(open)) break;
    refresh = kit > 1 ? rate > D(0.3) : open & ~open;
    last = nd;
  }
  const D r_end = sel(G.nhist < D(0.0), D(1.5) * r - D(0.5) * G.h0[0], D(2.0) * r - G.z[0]);
  // The double-precision step decides whether a marker next to the boundary is lost.
  const D dr = r_end - G.z[0];
  good = good & (r_end + D(0.25) * dmax(dr, -dr) < rmax) & (r_end > rmin);
  if constexpr (kind == SIMPLE_FIELD_ALBERT) good = good & (high(label) < D(1.0 - 1e-3));
  const D dp = high(dpth - grad[0] * f[0] -
                    V(0.5) * (grad[1] * f[1] + grad[2] * f[2] + grad[3] * f[3]));
  G.pth = sel(good, G.pth + D(2.0) * dp, G.pth);
  G.z[0] = sel(good, r_end, G.z[0]);
  for (int k = 0; k < 4; ++k) {
    const D now = k ? high(d[k]) : r;
    if (k) G.z[k] = sel(good, G.z[k] + now, G.z[k]);
    G.h2[k] = sel(good, G.h1[k], G.h2[k]);
    G.h1[k] = sel(good, G.h0[k], G.h1[k]);
    G.h0[k] = sel(good, now, G.h0[k]);
  }
  G.nhist = sel(good, dmax(G.nhist - D(1.0), D(-3.0)), G.nhist);
  return good;
}

void put(const SimdField &F, Lanes &G, int l, const simple_simd_marker &m) {
  for (int k = 0; k < 4; ++k) {
    G.z[k].set(l, m.z[k]);
    G.h0[k].set(l, k == 0 ? m.z[0] : 0.0);
    G.h1[k].set(l, 0.0);
    G.h2[k].set(l, 0.0);
  }
  G.nhist.set(l, 0.0);
  G.pth.set(l, m.pth);
  G.mu.set(l, m.mu);
  G.inv_ro0.set(l, 1.0 / m.ro0);
  G.dt.set(l, m.dt);
  G.mu32.v[l] = (float)m.mu;
  G.ro0.v[l] = (float)m.ro0;
  G.inv_ro0_32.v[l] = (float)(1.0 / m.ro0);
  G.dt32.v[l] = (float)m.dt;
  G.scale[0].v[l] = 1.0f;
  G.scale[1].v[l] = G.scale[2].v[l] = (float)(1.0 / kTwoPi);
  G.scale[3].v[l] = (float)fabs(m.ro0 / F.momentum);
}

template <int kind>
void trace(const SimdField &F, const simple_simd_callbacks &call, void *context) {
  Lanes G;
  simple_simd_marker marker[L];
  int64_t left[L], done[L];
  unsigned live = 0;
  for (int l = 0; l < L; ++l) put(F, G, l, {{0.5, 0, 0, 0}, 0, 1, 1, 0});
  auto refill = [&](int l) {
    live &= ~(1u << l);
    done[l] = 0;
    left[l] = call.next(context, l, &marker[l]);
    if (left[l] <= 0) return;
    live |= 1u << l;
    put(F, G, l, marker[l]);
  };
  auto read = [&](int l) {
    for (int k = 0; k < 4; ++k) marker[l].z[k] = G.z[k].get(l);
    marker[l].pth = G.pth.get(l);
  };
  auto finish = [&](int l) {
    read(l);
    call.done(context, l, &marker[l], done[l]);
    refill(l);
  };
  for (int l = 0; l < L; ++l) refill(l);
  while (live) {
    M take;
    int64_t run = 0, until = INT64_MAX;
    for (int l = 0; l < L; ++l) {
      const bool on = live >> l & 1;
      take.p[l / H][l % H] = on ? -1 : 0;
      if (on && left[l] < until) until = left[l];
    }
    unsigned fail = 0;
    while (run < until && !fail) {
      fail = live & ~bits(step<kind>(F, G, take));
      ++run;
    }
    for (int l = 0; l < L; ++l) {
      if (!(live >> l & 1)) continue;
      const bool retry = fail >> l & 1;
      done[l] += run - retry;
      left[l] -= run - retry;
      if (retry) {
        read(l);
        if (call.step(context, l, &marker[l]) != 0) {
          finish(l);
          continue;
        }
        put(F, G, l, marker[l]);
        ++done[l];
        --left[l];
      }
      if (left[l] == 0) finish(l);
    }
  }
}

void trace_any(const SimdField &F, const simple_simd_callbacks &call, void *context) {
  switch (F.kind) {
    case SIMPLE_FIELD_BOOZER: return trace<SIMPLE_FIELD_BOOZER>(F, call, context);
    case SIMPLE_FIELD_FLUX: return trace<SIMPLE_FIELD_FLUX>(F, call, context);
    case SIMPLE_FIELD_MEISS: return trace<SIMPLE_FIELD_MEISS>(F, call, context);
    default: return trace<SIMPLE_FIELD_ALBERT>(F, call, context);
  }
}

}  // namespace

namespace SIMPLE_SIMD_ISA {
const int kLanes = L;
const SimdTrace kTrace = trace_any;
}  // namespace SIMPLE_SIMD_ISA

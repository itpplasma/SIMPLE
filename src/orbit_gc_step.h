// The midpoint step of the guiding centre in single precision for the lanes of a vector
// register or, compiled by nvcc, for one marker of a CUDA thread. Every pointwise formula
// comes from gen/generate_orbit_systems.f90. The result for a marker does not depend on the
// others in the register.
#ifndef SIMPLE_ORBIT_GC_STEP_H
#define SIMPLE_ORBIT_GC_STEP_H

#include "collision_step.h"

SHARED_STEPS {

#include "generated/midpoint_boozer.h"
#include "generated/midpoint_canonical.h"
#include "generated/midpoint_flux.h"

SIMPLE_BOTH constexpr int quantities(int kind) {
  return kind == SIMPLE_FIELD_BOOZER ? 1 : kind == SIMPLE_FIELD_FLUX ? 3 : 5;
}
SIMPLE_BOTH constexpr int potentials(int kind) {
  return kind == SIMPLE_FIELD_MEISS ? 2 : kind == SIMPLE_FIELD_ALBERT ? 1 : 0;
}
SIMPLE_BOTH constexpr bool canonical(int kind) {
  return kind == SIMPLE_FIELD_MEISS || kind == SIMPLE_FIELD_ALBERT;
}

struct Lanes {
  // h0, h1, h2 are the last three (r at the midpoint, d theta, d phi, d p_phi) and
  // -nhist their number.
  D z[4], pth, h0[4], h1[4], h2[4], nhist, mu, inv_ro0, dt;
  V scale[4], mu32, ro0, dt32, inv_ro0_32;
  uint64_t id[L];
};

// What system_v returns: the equations, also with their Jacobian, or in f, dpth and label
// the end of the step, where p_theta decides the radius.
enum Result { kResidual, kSystem, kSettled };

struct System {
  V f[4], dpth, grad[4], jac[16], label;
  V dr, vpar, hth, hph, bmod;
};

template <typename Out>
AI void unpack(LOCAL const Out &o, LOCAL System &m) {
  const V f[4] = {o.fvec1, o.fvec2, o.fvec3, o.fvec4};
  const V g[4] = {o.dpth_r, o.dpth_t, o.dpth_p, o.dpth_pph};
  SIMPLE_UNROLL for (int k = 0; k < 4; ++k) {
    m.f[k] = f[k];
    m.grad[k] = g[k];
  }
  m.dpth = o.dpth;
}
template <typename Out>
AI void unpack_settled(LOCAL const Out &o, LOCAL System &m) {
  m.dr = o.dr;
  m.vpar = o.vpar_end;
  m.hth = o.hth_end;
  m.hph = o.hph_end;
  m.bmod = o.bmod_end;
}
template <typename Out>
AI void unpack_jacobian(LOCAL const Out &o, LOCAL System &m) {
  const V j[16] = {o.jac11, o.jac21, o.jac31, o.jac41, o.jac12, o.jac22, o.jac32, o.jac42,
                   o.jac13, o.jac23, o.jac33, o.jac43, o.jac14, o.jac24, o.jac34, o.jac44};
  SIMPLE_UNROLL for (int k = 0; k < 16; ++k) m.jac[k] = j[k];
}

template <Result kResult, typename Residual, typename WithJacobian, typename Settled>
struct Select {
  using type = Residual;
};
template <typename A, typename B, typename C>
struct Select<kSystem, A, B, C> {
  using type = B;
};
template <typename A, typename B, typename C>
struct Select<kSettled, A, B, C> {
  using type = C;
};

// The midpoint equations at the midpoint z with the increments d over the step.
template <int kind, Result kResult>
SIMPLE_OUTLINE void system_v(LOCAL const SimdField &F, LOCAL const Lanes &S, const D z[4],
                                        const V d[4], LOCAL System &m) {
  constexpr bool kJacobian = kResult == kSystem;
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
    typename Select<kResult, midpoint_canonical_step_residual_in<V>,
                    midpoint_canonical_step_system_in<V>,
                    midpoint_canonical_settled_in<V>>::type in;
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
    } else if constexpr (kResult == kSettled) {
      unpack_settled(midpoint_canonical_settled(in), m);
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
    auto common = [&](LOCAL auto &in) __attribute__((always_inline)) {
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
      typename Select<kResult, midpoint_flux_step_residual_in<V>,
                      midpoint_flux_step_system_in<V>,
                      midpoint_flux_settled_in<V>>::type in;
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
      } else if constexpr (kResult == kSettled) {
        unpack_settled(midpoint_flux_settled(in), m);
      } else {
        unpack(midpoint_flux_step_residual(in), m);
      }
    } else {
      typename Select<kResult, midpoint_boozer_step_residual_in<V>,
                      midpoint_boozer_step_system_in<V>,
                      midpoint_boozer_settled_in<V>>::type in;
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
      } else if constexpr (kResult == kSettled) {
        unpack_settled(midpoint_boozer_settled(in), m);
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
AI void factor(const V jac[16], LOCAL Factors &g) {
  LOCAL V *a = g.a;
  SIMPLE_UNROLL for (int k = 0; k < 16; ++k) a[k] = jac[k];
  int s = 0;
  SIMPLE_UNROLL for (int k = 0; k < 4; ++k) {
    SIMPLE_UNROLL for (int i = k + 1; i < 4; ++i, ++s) {
      g.swap[s] = vabs(a[i + 4 * k]).v > vabs(a[k + 4 * k]).v;
      SIMPLE_UNROLL for (int j = 0; j < 4; ++j) {
        const V p = a[k + 4 * j], q = a[i + 4 * j];
        a[k + 4 * j] = sel(g.swap[s], q, p);
        a[i + 4 * j] = sel(g.swap[s], p, q);
      }
    }
    const V inv = V(1.0) / a[5 * k];
    SIMPLE_UNROLL for (int i = k + 1; i < 4; ++i) {
      a[i + 4 * k] = a[i + 4 * k] * inv;
      SIMPLE_UNROLL for (int j = k + 1; j < 4; ++j) a[i + 4 * j] = a[i + 4 * j] - a[i + 4 * k] * a[k + 4 * j];
    }
    a[5 * k] = inv;
  }
}
AI void solve(LOCAL const Factors &g, V b[4]) {
  int s = 0;
  SIMPLE_UNROLL for (int k = 0; k < 4; ++k)
    SIMPLE_UNROLL for (int i = k + 1; i < 4; ++i, ++s) {
      const V p = b[k], q = b[i];
      b[k] = sel(g.swap[s], q, p);
      b[i] = sel(g.swap[s], p, q);
    }
  SIMPLE_UNROLL for (int k = 0; k < 4; ++k)
    SIMPLE_UNROLL for (int i = k + 1; i < 4; ++i) b[i] = b[i] - g.a[i + 4 * k] * b[k];
  SIMPLE_UNROLL for (int k = 3; k >= 0; --k) {
    b[k] = b[k] * g.a[5 * k];
    SIMPLE_UNROLL for (int i = 0; i < k; ++i) b[i] = b[i] - g.a[i + 4 * k] * b[k];
  }
}

// One step of the lanes in `take`, whose states change only where it converges and the
// marker stays inside. Returns those lanes. p_theta is carried and r solved at the midpoint
// only, so no field is evaluated at the end point: z[0] is an extrapolation. The Jacobian
// of the first iterate serves the next ones too.
template <int kind>
AI M step(LOCAL const SimdField &F, LOCAL Lanes &G, const M take) {
  constexpr double kTolerance = 1e-8;
  constexpr int kMaxIterations = 8;
  const D rmin(0.5 * F.r_double), rmax(F.rmax);
  const M three = G.nhist < D(-2.5), two = G.nhist < D(-1.5);
  const D c0 = sel(three, D(3.0), sel(two, D(2.0), D(1.0)));
  const D c1 = sel(three, D(-3.0), sel(two, D(-1.0), D(0.0)));
  const D c2 = sel(three, D(1.0), D(0.0));
  D start[4];
  SIMPLE_UNROLL for (int k = 0; k < 4; ++k) start[k] = c0 * G.h0[k] + c1 * G.h1[k] + c2 * G.h2[k];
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
    if constexpr (L == 1) {
      if (kit == 1 || bits(refresh)) {
        system_v<kind, kSystem>(F, G, z, d, m);
        factor(m.jac, lu);
      } else {
        system_v<kind, kResidual>(F, G, z, d, m);
      }
    } else if (kit == 1) {
      system_v<kind, kSystem>(F, G, z, d, m);
      factor(m.jac, lu);
    } else {
      system_v<kind, kResidual>(F, G, z, d, m);
      if (bits(refresh & open)) {
        // Each lane decides for itself, so that its result is that of the marker alone.
        const MT mine = narrow(refresh);
        System fresh;
        Factors lu2;
        system_v<kind, kSystem>(F, G, z, d, fresh);
        factor(fresh.jac, lu2);
        SIMPLE_UNROLL for (int k = 0; k < 16; ++k) lu.a[k] = sel(mine, lu2.a[k], lu.a[k]);
        SIMPLE_UNROLL for (int k = 0; k < 6; ++k) lu.swap[k] = mine ? lu2.swap[k] : lu.swap[k];
      }
    }
    solve(lu, m.f);
    V norm(0.0);
    SIMPLE_UNROLL for (int k = 0; k < 4; ++k) norm = vmax(norm, vabs(m.f[k]) * G.scale[k]);
    const D nd = high(norm);
    const D rate = kit > 1 ? nd / last : D(1.0);
    const D rn = r - high(m.f[0]);
    const M converged = (nd < D(0.01 * kTolerance)) |
                        ((rate < D(1.0)) & (rate * nd < D(kTolerance) * (D(1.0) - rate)));
    const M sane = (rn > rmin) & (rn < rmax) & (nd < D(1e30));
    const M now = open & converged & sane;
    const MT now32 = narrow(now), open32 = narrow(open);
    SIMPLE_UNROLL for (int k = 0; k < 4; ++k) {
      f[k] = sel(now32, m.f[k], f[k]);
      grad[k] = sel(now32, m.grad[k], grad[k]);
    }
    dpth = sel(now32, m.dpth, dpth);
    if constexpr (kind == SIMPLE_FIELD_ALBERT) label = sel(now32, m.label, label);
    r = sel(open & sane, rn, r);
    SIMPLE_UNROLL for (int k = 1; k < 4; ++k) d[k] = sel(open32, d[k] - m.f[k], d[k]);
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
  SIMPLE_UNROLL for (int k = 0; k < 4; ++k) {
    const D now = k ? high(d[k]) : r;
    if (k) G.z[k] = sel(good, G.z[k] + now, G.z[k]);
    G.h2[k] = sel(good, G.h1[k], G.h2[k]);
    G.h1[k] = sel(good, G.h0[k], G.h1[k]);
    G.h0[k] = sel(good, now, G.h0[k]);
  }
  G.nhist = sel(good, dmax(G.nhist - D(1.0), D(-3.0)), G.nhist);
  return good;
}

// Collisions of the lanes in `take` after `steps` steps. They change the momentum at the
// radius that p_theta decides and leave the position, so p_phi and p_theta change by the
// parallel velocity times the covariant unit vector of the field. Returns the lanes to
// trace on.
template <int kind>
AI M kick(LOCAL const SimdField &F, LOCAL Lanes &G, const M take, const D steps, LOCAL const int64_t *index) {
  const V zero[4] = {V(0.0), V(0.0), V(0.0), V(0.0)};
  System m;
  system_v<kind, kSettled>(F, G, G.z, zero, m);
  const V radius = kind == SIMPLE_FIELD_ALBERT ? m.label : low(G.z[0]) + m.dr;
  Kick k;
  for (int l = 0; l < L; ++l) {
    k.id[l] = G.id[l];
    k.index[l] = index[l];
  }
  const D before = high(m.vpar);
  D vpar = before;
  const Outcome end = collide(F.collisions, radius, take, steps * G.dt * D(kSqrt2), k,
                              high(m.bmod), G.mu, vpar);
  G.z[0] = sel(take, G.z[0] + high(m.dr), G.z[0]);
  G.z[3] = G.z[3] + high(m.hph) * (vpar - before);
  G.pth = G.pth + high(m.hth) * (vpar - before);
  G.mu32 = low(G.mu);
  return end.finished & end.fast;
}

AI void put(LOCAL const SimdField &F, LOCAL Lanes &G, int l, LOCAL const simple_simd_marker &m) {
  SIMPLE_UNROLL for (int k = 0; k < 4; ++k) {
    G.z[k].set(l, m.z[k]);
    G.h0[k].set(l, k == 0 ? m.z[0] : 0.0);
    G.h1[k].set(l, 0.0);
    G.h2[k].set(l, 0.0);
  }
  G.nhist.set(l, 0.0);
  G.pth.set(l, m.pth);
  G.id[l] = (uint64_t)m.id;
  G.mu.set(l, m.mu);
  G.inv_ro0.set(l, 1.0 / m.ro0);
  G.dt.set(l, m.dt);
  G.mu32.set(l, (float)m.mu);
  G.ro0.set(l, (float)m.ro0);
  G.inv_ro0_32.set(l, (float)(1.0 / m.ro0));
  G.dt32.set(l, (float)m.dt);
  G.scale[0].set(l, 1.0f);
  G.scale[1].set(l, (float)(1.0 / kTwoPi));
  G.scale[2].set(l, (float)(1.0 / kTwoPi));
  G.scale[3].set(l, (float)fabs(m.ro0 / F.momentum));
}

AI void read(LOCAL const Lanes &G, int l, LOCAL simple_simd_marker &m) {
  SIMPLE_UNROLL for (int k = 0; k < 4; ++k) m.z[k] = G.z[k].get(l);
  m.pth = G.pth.get(l);
  m.mu = G.mu.get(l);
}

}  // namespace

#endif

// The Boris step of orbit_fo_boris.f90 in single precision for the lanes of a vector
// register or, compiled by nvcc, for one marker of a CUDA thread. The position of a push is
// known, so its flux coordinates follow from those of the last push to third order in the
// step. Newton corrections then remove the rest, and the last evaluation of the chart
// yields the field. The coordinates only locate the field: their rounding does not
// accumulate.
#ifndef SIMPLE_ORBIT_FO_STEP_H
#define SIMPLE_ORBIT_FO_STEP_H

#include "collision_step.h"

SHARED_STEPS {

// Largest Newton correction, relative to the minor radius, at which the field is taken.
CONSTANT double kTolerance(1e-5);
CONSTANT int kMaxIterations = 6;
// The scalar step takes over next to the axis and where the guiding centre may be lost.
CONSTANT double kInner(0.03), kOuter(0.999);

struct Lanes {
  D x[3], v[3], u[3], dv[3], push[3];
  V inverse[9], c, s, correction[3];
  D history, dt, qm, mu, vperp;
  uint64_t id[L];
};

AI void sincos(const D angle, LOCAL V &s, LOCAL V &c) {
  const D q = dfloor(angle * D(2.0 / 3.14159265358979323846) + D(0.5));
  const V x = low(angle - q * D(PRECISE(1.5707963705062866, -4.3711390001862426e-08)));
  const V y = x * x;
  const V sine = x + x * y * (V(-1.6666654611e-1) + y * (V(8.3321608736e-3) +
                                                         y * V(-1.9515295891e-4)));
  const V cosine =
      V(1.0) - V(0.5) * y +
      y * y * (V(4.166664568298827e-2) +
               y * (V(-1.388731625493765e-3) + y * V(2.443315711809948e-5)));
  const V quadrant = low(q - D(4.0) * dfloor(q * D(0.25)));
  const MT odd = (quadrant.v == 1.0f) | (quadrant.v == 3.0f);
  const V a = sel(odd, cosine, sine), b = sel(odd, sine, cosine);
  s = sel(quadrant.v > 1.5f, -a, a);
  c = sel((quadrant.v == 1.0f) | (quadrant.v == 2.0f), -b, b);
}

// The chart at the flux coordinates u of the push at x: the rows of inverse are the
// gradients of u in the frame rotated by (c, s), du = inverse (x - x(u)).
struct Chart {
  V bmod, dbmod[3], along[3], inverse[9], c, s, du[3];
};

SIMPLE_OUTLINE void chart_v(LOCAL const FoField &F, const D u[3], const D x[3],
                                       LOCAL Chart &g) {
  const D at[3] = {u[0], u[1] - dfloor(u[1] * D(1.0 / kTwoPi)) * D(kTwoPi),
                   u[2] - dfloor(u[2] * D(1.0 / F.grid.phi_period)) * D(F.grid.phi_period)};
  V y[4], dy[12];
  field_v<4, 0, false, 4>(F.grid, at, nullptr, y, dy, nullptr);
  sincos(u[2], g.s, g.c);
  const D c = high(g.c), s = high(g.s);
  const V r[3] = {low(c * x[0] + s * x[1] - D(F.origin[0])) - y[0],
                  low(c * x[1] - s * x[0] - D(F.origin[1])) - y[1],
                  low(x[2] - D(F.origin[2])) - y[2]};
  const V er[3] = {dy[0], dy[3], dy[6]}, et[3] = {dy[1], dy[4], dy[7]};
  const V ep[3] = {dy[2] - y[1] - V(F.origin[1]), dy[5] + y[0] + V(F.origin[0]),
                   dy[8]};
  LOCAL V *gr = g.inverse, *gt = gr + 3, *gp = gr + 6;
  cross(et, ep, gr);
  cross(ep, er, gt);
  cross(er, et, gp);
  const V inv = V(1.0) / dot3(er, gr);
  for (int k = 0; k < 9; ++k) g.inverse[k] = g.inverse[k] * inv;
  for (int k = 0; k < 3; ++k) {
    g.du[k] = dot3(g.inverse + 3 * k, r);
    g.dbmod[k] = dy[9 + k];
  }
  D pitch;
  V p1, p2, p3;
  profile_v<1>(F.grid.aphi, u[0] + high(g.du[0]), &pitch, &p1, &p2, &p3);
  for (int k = 0; k < 3; ++k) g.along[k] = ep[k] + low(pitch) * et[k];
  g.bmod = y[3];
}

// The flux coordinates u of the position x near the last push. turned is the distance in
// the rotated frame of the chart. Returns the lanes that have such a push.
AI M predict(LOCAL const Lanes &G, const D x[3], D u[3], V turned[3]) {
  V dx[3];
  for (int k = 0; k < 3; ++k) dx[k] = low(x[k] - G.push[k]);
  turned[0] = G.c * dx[0] + G.s * dx[1];
  turned[1] = G.c * dx[1] - G.s * dx[0];
  turned[2] = dx[2];
  const M known = G.history > D(0.5);
  for (int k = 0; k < 3; ++k)
    u[k] = sel(known, G.u[k] + high(dot3(G.inverse + 3 * k, turned) + G.correction[k]),
               G.u[k]);
  return known;
}

// The magnetic field.
AI void field_vector(LOCAL const FoField &F, LOCAL const Chart &g, V b[3]) {
  const V scale = V(F.direction) * g.bmod / sqrt(dot3(g.along, g.along));
  b[0] = (g.c * g.along[0] - g.s * g.along[1]) * scale;
  b[1] = (g.s * g.along[0] + g.c * g.along[1]) * scale;
  b[2] = g.along[2] * scale;
}

// One step of the lanes in `take`. Changes and returns those that it can decide.
template <bool kPauli>
AI M step(LOCAL const FoField &F, LOCAL Lanes &G, const M take) {
  const D half_step = D(0.5) * G.dt;
  D x[3], u[3];
  for (int k = 0; k < 3; ++k) x[k] = G.x[k] + half_step * G.v[k];
  V turned[3];
  const M known = predict(G, x, u, turned);
  Chart g;
  M good = take & ~take, open = take;
  // A lane that has converged repeats the evaluation at the same point, so its result
  // does not depend on the others.
  for (int kit = 0; kit < kMaxIterations; ++kit) {
    open = open & (u[0] > D(kInner)) & (u[0] < D(kOuter));
    for (int k = 0; k < 3; ++k) u[k] = sel(open | good, u[k], D(k ? 0.0 : 0.5));
    chart_v(F, u, x, g);
    const V size = vmax(vabs(g.du[0]), vmax(low(u[0]) * vabs(g.du[1]), vabs(g.du[2])));
    const M now = open & (high(size) < D(kTolerance));
    good = good | now;
    open = open & ~now & (high(size) < D(0.3));
    if (!bits(open)) break;
    for (int k = 0; k < 3; ++k) u[k] = sel(open, u[k] + high(g.du[k]), u[k]);
  }
  V b[3];
  field_vector(F, g, b);
  const V gradrho[3] = {g.c * g.inverse[0] - g.s * g.inverse[1],
                        g.s * g.inverse[0] + g.c * g.inverse[1], g.inverse[2]};
  D v[3], kick[3];
  for (int k = 0; k < 3; ++k) v[k] = G.v[k];
  if constexpr (kPauli) {
    V a[3];
    for (int k = 0; k < 3; ++k)
      a[k] = g.dbmod[0] * g.inverse[k] + g.dbmod[1] * g.inverse[3 + k] +
             g.dbmod[2] * g.inverse[6 + k];
    const V grad[3] = {g.c * a[0] - g.s * a[1], g.s * a[0] + g.c * a[1], a[2]};
    for (int k = 0; k < 3; ++k) {
      kick[k] = half_step * G.mu * high(grad[k]);
      v[k] = v[k] - kick[k];
    }
  }
  D t[3], w[3], r[3];
  for (int k = 0; k < 3; ++k) t[k] = G.qm * half_step * high(b[k]);
  const D factor = D(2.0) / (D(1.0) + dot3(t, t));
  cross(v, t, w);
  for (int k = 0; k < 3; ++k) w[k] = (v[k] + w[k]) * factor;
  cross(w, t, r);
  for (int k = 0; k < 3; ++k) v[k] = v[k] + r[k];
  D dv[3];
  if constexpr (kPauli) {
    D jump[3], across[3];
    for (int k = 0; k < 3; ++k) {
      v[k] = v[k] - kick[k];
      dv[k] = v[k] - G.v[k];
      jump[k] = dv[k] - G.dv[k];
    }
    const D bd[3] = {high(b[0]), high(b[1]), high(b[2])};
    cross(jump, bd, across);
    const D bound = D(4.0) * G.vperp * high(g.bmod);
    good = good & ((G.history < D(1.5)) | (dot3(across, across) < bound * bound));
  }
  // The guiding centre x - b x v/(qm B) to first order in the gyroradius. The scalar step
  // decides within twice the second order below the edge.
  const V vf[3] = {low(v[0]), low(v[1]), low(v[2])};
  V offset[3];
  cross(b, vf, offset);
  const V radius = V(1.0) / (low(G.qm) * g.bmod * g.bmod);
  const V end = low(u[0]) + g.du[0] + dot3(gradrho, vf) * low(half_step) -
                dot3(gradrho, offset) * radius;
  const V larmor2 = dot3(gradrho, gradrho) * dot3(vf, vf) * radius * radius * g.bmod * g.bmod;
  good = good & (high(end + V(2.0) * larmor2) < D(kOuter));

  const MT now = narrow(good);
  const M before = good & known;
  for (int k = 0; k < 3; ++k) {
    // The curvature of the coordinate lines displaces the prediction by nearly the same
    // amount in consecutive steps.
    const D found = u[k] + high(g.du[k]);
    const V linear = low(found - G.u[k]) - dot3(G.inverse + 3 * k, turned);
    G.correction[k] = sel(narrow(before), linear, sel(now, V(0.0), G.correction[k]));
    G.u[k] = sel(good, found, G.u[k]);
    G.push[k] = sel(good, x[k], G.push[k]);
    if constexpr (kPauli) G.dv[k] = sel(good, dv[k], G.dv[k]);
    G.v[k] = sel(good, v[k], G.v[k]);
    G.x[k] = sel(good, x[k] + half_step * v[k], G.x[k]);
  }
  for (int k = 0; k < 9; ++k) G.inverse[k] = sel(now, g.inverse[k], G.inverse[k]);
  G.c = sel(now, g.c, G.c);
  G.s = sel(now, g.s, G.s);
  G.history = sel(good, dmin(G.history + D(1.0), D(2.0)), G.history);
  return good;
}

// Collisions of the lanes in `take` after `steps` steps. A full orbit has the whole
// velocity, a Pauli particle that along the field and the magnetic moment. Returns the
// lanes to trace on.
template <bool kPauli>
AI M kick(LOCAL const FoField &F, LOCAL Lanes &G, const M take, const D steps, LOCAL const int64_t *index) {
  Kick k;
  for (int l = 0; l < L; ++l) {
    k.id[l] = G.id[l];
    k.index[l] = index[l];
  }
  const D tau = steps * G.dt * D(kSqrt2);
  LOCAL const CollisionTable &T = F.grid.collisions;
  Outcome end;
  D energy, start;
  if constexpr (kPauli) {
    D u[3], bd[3];
    V turned[3], b[3];
    predict(G, G.x, u, turned);
    u[0] = dmin(dmax(u[0], D(1e-3)), D(kOuter));
    Chart g;
    chart_v(F, u, G.x, g);
    field_vector(F, g, b);
    for (int j = 0; j < 3; ++j) bd[j] = high(b[j] / g.bmod);
    const D before = dot3(G.v, bd);
    const D bmod = high(g.bmod);
    D vpar = before;
    start = G.mu * bmod + D(0.5) * before * before;
    end = collide(T, low(u[0]), take, tau, k, bmod, G.mu, vpar);
    energy = G.mu * bmod + D(0.5) * vpar * vpar;
    for (int j = 0; j < 3; ++j) G.v[j] = G.v[j] + (vpar - before) * bd[j];
  } else {
    start = dot3(G.v, G.v);
    end = collide(T, low(G.u[0]), take, tau, k, G.v);
    energy = dot3(G.v, G.v);
  }
  // The limit of the odd-even mode follows the speed.
  G.vperp = sel(take, G.vperp * sqrt(energy / start), G.vperp);
  return end.finished & end.fast;
}

AI void put(LOCAL const FoField &, LOCAL Lanes &G, int l, LOCAL const simple_fo_marker &m) {
  for (int k = 0; k < 3; ++k) {
    G.x[k].set(l, m.x[k]);
    G.v[k].set(l, m.v[k]);
    G.u[k].set(l, m.u[k]);
    G.dv[k].set(l, m.dv[k]);
  }
  G.dt.set(l, m.dt);
  G.qm.set(l, m.qm);
  G.mu.set(l, m.mu);
  G.vperp.set(l, m.vperp);
  G.id[l] = (uint64_t)m.id;
  // The prediction of the flux coordinates starts anew.
  G.history.set(l, 0.0);
}

// history of m is that before put.
AI void read(LOCAL const Lanes &G, int l, LOCAL simple_fo_marker &m) {
  for (int k = 0; k < 3; ++k) {
    m.x[k] = G.x[k].get(l);
    m.v[k] = G.v[k].get(l);
    m.u[k] = G.u[k].get(l);
    m.dv[k] = G.dv[k].get(l);
  }
  m.mu = G.mu.get(l);
  m.vperp = G.vperp.get(l);
  const int64_t n = m.history + (int64_t)G.history.get(l);
  m.history = n < 2 ? n : 2;
}

}  // namespace

#endif

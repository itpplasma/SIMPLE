// Collisions of the markers in the lanes of a vector register or, compiled by nvcc, of a
// GPU thread with a Maxwellian background. The velocity takes a drift and a diffusion
// along its direction and a diffusion across it, a form that stays regular at rest. Every
// pointwise formula comes from gen/generate_orbit_systems.f90.
#ifndef SIMPLE_COLLISION_STEP_H
#define SIMPLE_COLLISION_STEP_H

#if defined(__CUDACC__) || defined(__METAL_VERSION__)
#include "device_vector.h"
#else
#include "simd_vector.h"
#endif

SHARED_STEPS {

#include "generated/collisions.h"

CONSTANT double kSqrt2 = PRECISE(1.4142135381698608, 2.420323420895794e-08);

// The kick number `index` of the marker `id` in each lane.
struct Kick {
  uint64_t id[L];
  int64_t index[L];
};

AI uint64_t mix(uint64_t z) {
  z += 0x9e3779b97f4a7c15ULL;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

// Three numbers of mean 0 and variance 1, uniform in +-sqrt(3), so that no kick is large.
// They depend on the marker and its kick only.
AI void noise(uint64_t seed, LOCAL const Kick &kick, uint64_t substep, V n[3]) {
  constexpr uint64_t kStream = 1ULL << 32, kMask = (1ULL << 21) - 1;
  constexpr float kScale = 3.46410161513775f / (1 << 21);
  const uint64_t sub = mix(kStream + substep);
  for (int l = 0; l < L; ++l) {
    const uint64_t r = mix(mix(seed ^ mix(kick.id[l] ^ mix((uint64_t)kick.index[l] ^ sub))));
    for (int k = 0; k < 3; ++k)
      n[k].set(l, ((float)(int32_t)((r >> (21 * k)) & kMask) - 1048575.5f) * kScale);
  }
}

struct Rates {
  V dpar, dperp, drift;
};

// Rates at the speed p, summed over the field species, from the row c of the table.
AI Rates collision_sum(const V c[kCollisionColumns], const V p) {
  Rates sum = {V(0.0), V(0.0), V(0.0)};
  SIMPLE_UNROLL for (int s = 0; s < 3; ++s) {
    const V strength = c[5 * s], velrat = c[5 * s + 1], enrat = c[5 * s + 2];
    const V log_ratio = c[5 * s + 3], inv_clog = c[5 * s + 4];
    const V x = p * velrat, x2 = x * x;
    const V gauss = vexp(-x2) * V(0.564189583547756287);
    const V small = chandrasekhar_series(chandrasekhar_series_in<V>{x2, V(0.564189583547756287)}).g;
    const V large = chandrasekhar_closed(chandrasekhar_closed_in<V>{x, verf_above_1(x, x2), gauss}).g;
    const V g = sel(vless(x, V(1.0)), small, large);
    const V log_q = vlog((V(1.0) + x2) / (V(1.0) + velrat * velrat));
    const MT classical = vless(V(0.5) * log_q, log_ratio);
    const V offset = sel(classical, log_ratio, V(0.0)) - vmax(log_ratio, V(0.0));
    const auto log = coulomb_logarithm(coulomb_logarithm_in<V>{
        p, x2, velrat, log_q, sel(classical, V(1.0), V(0.5)), offset, inv_clog});
    const auto r = collision_rates(
        collision_rates_in<V>{p, x2, g, gauss, strength, velrat, enrat, log.f, log.df});
    sum.dpar = sum.dpar + r.dpar;
    sum.dperp = sum.dperp + r.dperp;
    sum.drift = sum.drift + r.drift;
  }
  return sum;
}

template <typename T>
AI void cross(const T a[3], const T b[3], T r[3]) {
  r[0] = a[1] * b[2] - a[2] * b[1];
  r[1] = a[2] * b[0] - a[0] * b[2];
  r[2] = a[0] * b[1] - a[1] * b[0];
}
template <typename T>
AI T dot3(const T a[3], const T b[3]) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

CONSTANT uint64_t kMaxSubsteps = 100000;

// Lanes that reached the end, and those above the energy at which a marker counts as
// thermal. A lane fails if a rate is negative or not finite, or if its substeps are too
// short to advance or too many.
struct Outcome {
  M finished, fast, valid;
  uint64_t substeps;
};
AI int status(LOCAL const Outcome &end) {
  if (bits(end.finished) & 1) return 0;
  if (!(bits(end.valid) & 1)) return 1;
  return end.substeps < kMaxSubsteps ? 4 : 5;
}

// Collisions of the lanes in `take` over the path length tau at the radius x. p is the
// speed over that at birth and par its component along the field. Each substep calls
// moved(active, speed before, increments, factor), with the change of the speed by factor
// that follows them, for a caller that carries the whole velocity. The change of the
// velocity in a substep is bounded relative to the larger of the speed and the smallest
// thermal speed.
template <typename Moved>
AI Outcome collide(LOCAL const CollisionTable &T, const V x, const M take, const D tau,
                LOCAL const Kick &kick, LOCAL D &p, LOCAL D &par, Moved moved) {
  V c[kCollisionColumns];
  const V xn = vmin(vmax((x - V(T.x_min)) * V(T.inv_h_step), V(0.0)),
                    V((double)(T.num_points - 1) - 1e-3));
  for (int l = 0; l < L; ++l) {
    const float at = xn.get(l);
    const int i = (int)at;
    const float t = at - (float)i;
    TABLE const float *row = T.rows + (size_t)i * kCollisionColumns;
    for (int k = 0; k < kCollisionColumns; ++k)
      c[k].set(l, row[k] + t * (row[k + kCollisionColumns] - row[k]));
  }
  const bool speed_kept = T.mode >= 4;
  V left = sel(narrow(take), low(tau), V(0.0));
  M active = take & (high(left) > D(0.0)), failed = active & ~active, valid = ~failed;
  uint64_t substep = 0;
  for (; bits(active) && substep < kMaxSubsteps; ++substep) {
    const V pv = low(p), lam = vmin(vmax(low(par / p), V(-1.0)), V(1.0));
    const V perp = sqrt(vmax(V(0.0), V(1.0) - lam * lam));
    Rates r;
    if (T.mode == 5)
      r = {V(0.0), V(T.lorentz_rate) * pv * pv, V(0.0)};
    else
      r = collision_sum(c, pv);
    valid = valid & (~active | ((high(r.dpar) > D(-1e-30)) & (high(r.dperp) > D(-1e-30)) &
                                (high(vabs(r.drift)) < D(1e30))));
    const V scale = speed_kept ? pv : vmax(pv, c[15]);
    const V fastest = speed_kept ? r.dperp : vmax(r.dpar, r.dperp);
    const V tiny(1e-30);
    V h = vmin(left, V(T.substep_fraction * T.substep_fraction / 6.0) * scale * scale / (fastest + tiny));
    if (!speed_kept) h = vmin(h, V(T.substep_fraction) * scale / (vabs(r.drift) + tiny));
    const M stuck = active & ~(valid & (high(left - h) < high(left)));
    failed = failed | stuck;
    active = active & ~stuck;
    V n[3];
    noise(T.seed, kick, substep, n);
    if (T.mode == 3) {
      r.drift = r.drift + V(2.0) * r.dperp / pv;
      r.dpar = r.dperp = V(0.0);
    }
    auto o = collision_kick(collision_kick_in<V>{pv, lam, perp, r.dpar, r.dperp,
                                                       r.drift, h, n[0], n[1], n[2]});
    const D before = p, after = sqrt(p * p + high(o.dp2));
    D factor(1.0);
    if (speed_kept) factor = before / after;
    const D p_new = speed_kept ? before : after;
    const D par_new = T.mode == 2 || T.mode == 3 ? par * (p_new / before)
                                                 : (par + high(o.dparallel)) * factor;
    if (T.mode == 2 || T.mode == 3) {
      o.along = low(after - before);
      o.across1 = o.across2 = V(0.0);
    }
    moved(active, before, o, factor);
    p = sel(active, p_new, p);
    par = sel(active, dmin(dmax(par_new, -p_new), p_new), par);
    left = sel(narrow(active), left - h, left);
    active = active & (high(left) > D(0.0));
  }
  return {take & ~active & ~failed, ~(p * p * high(c[2]) < D(T.thermal_stop)), valid, substep};
}

// The same for the whole velocity v, sqrt(2) times that over the speed at birth.
AI Outcome collide(LOCAL const CollisionTable &T, const V x, const M take, const D tau,
                   LOCAL const Kick &kick, D v[3]) {
  D p = sqrt(dot3(v, v)) * D(1.0 / kSqrt2), par(0.0);
  return collide(T, x, take, tau, kick, p, par,
                 [&](const M active, const D before, LOCAL const collision_kick_out<V> &o,
                     const D factor) __attribute__((always_inline)) {
                   V n[3], e1[3], e2[3];
                   for (int j = 0; j < 3; ++j) n[j] = low(v[j] / (D(kSqrt2) * before));
                   // Any two unit vectors across n.
                   const MT upright = vless(vabs(n[2]), V(0.8));
                   const V axis[3] = {sel(upright, V(0.0), V(1.0)), V(0.0),
                                      sel(upright, V(1.0), V(0.0))};
                   cross(axis, n, e1);
                   const V size = V(1.0) / sqrt(dot3(e1, e1));
                   for (int j = 0; j < 3; ++j) e1[j] = e1[j] * size;
                   cross(n, e1, e2);
                   for (int j = 0; j < 3; ++j) {
                     const V dv = o.along * n[j] + o.across1 * e1[j] + o.across2 * e2[j];
                     v[j] = sel(active, (v[j] + D(kSqrt2) * high(dv)) * factor, v[j]);
                   }
                 });
}

// The same for the magnetic moment mu and the velocity vpar along a field of size bmod.
AI Outcome collide(LOCAL const CollisionTable &T, const V x, const M take, const D tau,
                   LOCAL const Kick &kick, const D bmod, LOCAL D &mu, LOCAL D &vpar) {
  const D par0 = vpar * D(1.0 / kSqrt2), p0 = sqrt(mu * bmod + par0 * par0);
  D p = p0, par = par0;
  const Outcome end =
      collide(T, x, take, tau, kick, p, par,
              [](M, D, LOCAL const collision_kick_out<V> &, D) {});
  // Differences keep the rounding of the field out of the energy.
  const D dmu = ((p - p0) * (p + p0) - (par - par0) * (par + par0)) / bmod;
  mu = sel(take, dmax(mu + dmu, D(0.0)), mu);
  vpar = sel(take, vpar + D(kSqrt2) * (par - par0), vpar);
  return end;
}

}  // namespace

#endif

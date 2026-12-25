// Direct-CUDA orbit tracing, one particle per thread: the Euler (EXPL_IMPL_EULER) step on
// the Boozer splines and the explicit fourth-order Runge-Kutta step on the Boozer,
// canonical flux, Meiss, Albert or reference splines. The midpoint step is in
// orbit_gc_cuda.cu. The double-precision Newton driver mirrors gpu_newton1 and
// gpu_timestep_euler in simple_gpu.f90; every pointwise formula (spline cell polynomials, the
// guiding-centre chain, residuals, Jacobians and the extrapolated angle
// advance) comes from gen/generate_orbit_systems.f90.
#include "simple_cuda_euler.h"

#include <cuda_runtime.h>
#include <math.h>
#include <stdint.h>

#include <algorithm>
#include <chrono>
#include <numeric>
#include <type_traits>
#include <vector>

#include "generated/cuda_euler1_boozer.cuh"
#include "generated/cuda_rates_boozer.cuh"
#include "generated/cuda_rates_covariant.cuh"
#include "generated/cuda_rates_flux.cuh"
#include "bspline_form.h"
#include "device_vector.h"

namespace {

// FP64 throughput bounds the step on consumer GPUs: capping registers to raise
// occupancy (168 or 128 per thread) and blocks of 64 or 256 threads measured
// no faster than 128 threads at the compiler's 254 registers.
constexpr int kBlock = 128;

// Truncated constants as in libneo boozer_converter and SIMPLE util.
constexpr double kPi = 3.14159265358979;

enum {
  kStepOk = 0,
  kStepOutsideDomain = 1,
  kStepMaxIter = 2,
  kStepLinearSolve = 3,
  kStepBoundaryLimited = 6,
};
// Contents of Params::field. Meiss: A_2, A_3, h_2, h_3, |B|. Albert: A_3, h_2, h_3, |B|
// and the flux label that decides the losses, with A_2 = potential_slope x_1. General:
// A_i, h_i, |B|.
enum Field { kBoozer, kFlux, kMeiss, kAlbert, kGeneral };
constexpr int kMaxQuantities = kMaxSplineQuantities;
__host__ __device__ constexpr int quantities(Field f) {
  return f == kBoozer ? 1 : f == kFlux ? 3 : f == kGeneral ? 7 : 5;
}
__host__ __device__ constexpr int potentials(Field f) {
  return f == kMeiss ? 2 : f == kAlbert ? 1 : f == kGeneral ? 3 : 0;
}
__host__ __device__ constexpr bool covariant(Field f) { return f >= kMeiss; }
enum { kPredictNone = 0, kPredictLinear = 1 };
enum { kStopCorrection = 0 };
constexpr int kMaxIt = 32;

struct Spline1D {
  const double *coeff;
  int num_points;
  int periodic;
  double x_min, h_step;
};

struct Spline3D {
  const double *coeff;
  int num_points[3];
  int periodic[3];
  double x_min[3], h_step[3], inv_h_step[3], period[3];
};

struct Params {
  Spline1D aphi, bcov;
  Spline3D field;
  SimdField spline;  // `field` in B-spline form
  double potential_slope;
  double torflux, phi_period, inv_phi_period;
  double rmax, stop_kappa;
  int predictor, stop_rule, warning_mode;
};

__device__ __forceinline__ double fmodulo(double a, double p) {
  return a - floor(a / p) * p;
}

// Cell location of libneo locate_cell_1d / locate_cell_3d.
__device__ __forceinline__ const double *cell_1d(const Spline1D &s, int nq,
                                                 double x, double *x_local) {
  double xj = x;
  if (s.periodic) {
    const double period = s.h_step * (double)(s.num_points - 1);
    xj = fmodulo(x - s.x_min, period) + s.x_min;
  }
  const double x_norm = (xj - s.x_min) / s.h_step;
  const int idx = max(0, min(s.num_points - 2, (int)x_norm));
  *x_local = (x_norm - (double)idx) * s.h_step;
  return s.coeff + (size_t)idx * (size_t)(6 * nq);
}

template <int kQuantities = 1>
__device__ __forceinline__ const double *cell_3d(const Spline3D &s,
                                                 const double x[3],
                                                 double xl[3]) {
  int interval[3];
#pragma unroll
  for (int j = 0; j < 3; ++j) {
    double xj = x[j];
    if (s.periodic[j] &&
        (xj < s.x_min[j] || xj >= s.x_min[j] + s.period[j]))
      xj = fmodulo(xj - s.x_min[j], s.period[j]) + s.x_min[j];
    const double x_norm = (xj - s.x_min[j]) * s.inv_h_step[j];
    interval[j] = max(0, min(s.num_points[j] - 2, (int)x_norm));
    xl[j] = (x_norm - (double)interval[j]) * s.h_step[j];
  }
  const size_t cell =
      ((size_t)interval[2] * s.num_points[1] + interval[1]) * s.num_points[0] +
      interval[0];
  return s.coeff + cell * (216 * kQuantities);
}

struct Aux {
  double pth, dpth_r, dpth_p, dh_r, d2h_rr, d2h_rp, d2pth_rr, d2pth_rp;
  double vpar, dvpar_r, dvpar_p, hth, dhth_r, hph, dhph_r;
};

// Field at (r, th, ph) with the axis continuation of gpu_eval_field_rmix
// (r < 0 maps to (|r|, th + pi)), then the generated Euler system.
__device__ __forceinline__ void euler_system(
    const Params &P, double r, double th, double ph, double pph, double mu,
    double ro0, double dt, double pthold, double z4, double fvec[2],
    double jac[4], Aux &a) {
  const bool crossed = r < 0.0;
  const double sigma = crossed ? -1.0 : 1.0;
  const double s = crossed ? -r : r;
  const double th_cont = crossed ? th + 0.5 * kTwoPi : th;

  double xl, aphi, aphi_r, aphi_rr;
  const double *c = cell_1d(P.aphi, 1, s, &xl);
  spline1d_o5_d2_nq1(c, xl, &aphi, &aphi_r, &aphi_rr);

  const double rho = sqrt(s);
  double x[3] = {rho, fmodulo(th_cont, kTwoPi), fmodulo(ph, P.phi_period)};
  double x3l[3], b, db[3], d2b[3];
  c = cell_3d(P.field, x, x3l);
  spline3d_o555_rmix_nq1(c, x3l[0], x3l[1], x3l[2], &b, db, d2b);

  double bc[2], dbc[2], d2bc[2];
  c = cell_1d(P.bcov, 2, rho, &xl);
  spline1d_o5_d2_nq2(c, xl, bc, dbc, d2bc);

  euler1_boozer_system_in in;
  in.r = r;
  in.th = th;
  in.ph = ph;
  in.pph = pph;
  in.sigma = sigma;
  in.mu = mu;
  in.ro0 = ro0;
  in.torflux = P.torflux;
  in.dt = dt;
  in.pthold = pthold;
  in.pph_old = z4;
  in.aphi = aphi;
  in.aphi_r = aphi_r;
  in.aphi_rr = aphi_rr;
  in.bth = bc[0];
  in.bth_r = dbc[0];
  in.bth_rr = d2bc[0];
  in.bph = bc[1];
  in.bph_r = dbc[1];
  in.bph_rr = d2bc[1];
  in.bmod = b;
  in.bmod_r = db[0];
  in.bmod_t = db[1];
  in.bmod_p = db[2];
  in.bmod_rr = d2b[0];
  in.bmod_rt = d2b[1];
  in.bmod_rp = d2b[2];
  const auto out = euler1_boozer_system(in);
  fvec[0] = out.fvec1;
  fvec[1] = out.fvec2;
  jac[0] = out.jac11;
  jac[1] = out.jac21;
  jac[2] = out.jac12;
  jac[3] = out.jac22;
  a.pth = out.pth;
  a.dpth_r = out.dpth_r;
  a.dpth_p = out.dpth_p;
  a.dh_r = out.dh_r;
  a.d2h_rr = out.d2h_rr;
  a.d2h_rp = out.d2h_rp;
  a.d2pth_rr = out.d2pth_rr;
  a.d2pth_rp = out.d2pth_rp;
  a.vpar = out.vpar;
  a.dvpar_r = out.dvpar_r;
  a.dvpar_p = out.dvpar_p;
  a.hth = out.hth;
  a.dhth_r = out.dhth_r;
  a.hph = out.hph;
  a.dhph_r = out.dhph_r;
}

struct State {
  double z[4], pthold, pth, dt, atol, rtol, warning_factor, mu, ro0;
  double hist_dt, hist_z[4], hist_dz[4][2], aph, energy, inv_ro0;
  int ntau, nhist;
};

__device__ __forceinline__ bool history_valid(const State &S) {
  if (S.nhist <= 0) return false;
  return S.hist_dt == S.dt && S.hist_z[0] == S.z[0] && S.hist_z[1] == S.z[1] &&
         S.hist_z[2] == S.z[2] && S.hist_z[3] == S.z[3];
}

__device__ __forceinline__ void predict_state(const Params &P, const State &S,
                                              double zp[4], double c = 1.0) {
  for (int k = 0; k < 4; ++k) zp[k] = S.z[k];
  if (P.predictor == kPredictNone || !history_valid(S)) return;
  for (int k = 0; k < 4; ++k) zp[k] = S.z[k] + c * S.hist_dz[k][0];
  if (P.predictor != kPredictLinear && S.nhist > 1)
    for (int k = 0; k < 4; ++k)
      zp[k] = zp[k] + 0.5 * c * (c + 1.0) * (S.hist_dz[k][0] - S.hist_dz[k][1]);
  if (!(zp[0] > 0.0 && zp[0] < P.rmax))
    for (int k = 0; k < 4; ++k) zp[k] = S.z[k];
}

__device__ __forceinline__ void record_history(State &S, const double z0[4],
                                               bool keep) {
  if (!keep) {
    S.nhist = 0;
    return;
  }
  if (S.nhist > 0 && S.hist_dt == S.dt && S.hist_z[0] == z0[0] &&
      S.hist_z[1] == z0[1] && S.hist_z[2] == z0[2] && S.hist_z[3] == z0[3]) {
    for (int k = 0; k < 4; ++k) S.hist_dz[k][1] = S.hist_dz[k][0];
    S.nhist = min(S.nhist + 1, 2);
  } else {
    S.nhist = 1;
  }
  for (int k = 0; k < 4; ++k) {
    S.hist_dz[k][0] = S.z[k] - z0[k];
    S.hist_z[k] = S.z[k];
  }
  S.hist_dt = S.dt;
}

__device__ __forceinline__ bool rate_converged(const Params &P, double dnorm,
                                               double dnorm_prev) {
  if (P.stop_rule == kStopCorrection) return false;
  if (!(dnorm_prev > 0.0)) return false;
  const double theta = dnorm / dnorm_prev;
  if (!(theta < 1.0)) return false;
  return theta / (1.0 - theta) * dnorm <= P.stop_kappa;
}

__device__ __forceinline__ bool finite(double x) { return isfinite(x); }

// gpu_newton1 with sympl_euler1_newton_iter inlined.
__device__ int newton1(const Params &P, const State &S, double x[2],
                       double xlast[2], Aux &a, int *nfev) {
  int status = kStepMaxIter;
  *nfev = 0;
  bool boundary_limited = false, step_boundary_limited = false;
  double dnorm_prev = 0.0;
  const double tolref1 = 1.0;
  double tolref2 = fabs(1e1 * P.torflux / S.ro0);

  for (int kit = 1; kit <= kMaxIt; ++kit) {
    if (fabs(x[0]) > 1.0) return kStepOutsideDomain;
    double fvec[2], fjac[4];  // fjac column-major: 11, 21, 12, 22
    euler_system(P, x[0], S.z[1], S.z[2], x[1], S.mu, S.ro0, S.dt, S.pthold,
                 S.z[3], fvec, fjac, a);
    *nfev += 1;

    const double j11 = fjac[0], j21 = fjac[1], j12 = fjac[2], j22 = fjac[3];
    const double det = j11 * j22 - j12 * j21;
    const double scale =
        fmax(fmax(fabs(j11), fabs(j21)), fmax(fabs(j12), fabs(j22)));
    if (scale == 0.0 || fabs(det) <= 2.220446049250313e-16 * scale * scale) {
      xlast[0] = x[0];
      xlast[1] = x[1];
      return kStepLinearSolve;
    }
    double i11, i12, i21, i22;
    if (j11 != 0.0 && j21 != 0.0 && j12 != 0.0 && j22 != 0.0) {
      i11 = 1.0 / (j11 - j12 * j21 / j22);
      i12 = -1.0 / (j11 * j22 / j12 - j21);
      i21 = -1.0 / (j11 * j22 / j21 - j12);
      i22 = 1.0 / (j22 - j12 * j21 / j11);
    } else {
      i11 = j22 / det;
      i12 = -j12 / det;
      i21 = -j21 / det;
      i22 = j11 / det;
    }
    xlast[0] = x[0];
    xlast[1] = x[1];
    const double c1 = i11 * fvec[0] + i12 * fvec[1];
    const double c2 = i21 * fvec[0] + i22 * fvec[1];
    double step_scale = 1.0;
    if (P.rmax <= 1.0 && c1 < 0.0)
      step_scale = fmin(1.0, 0.8 * fmax(0.0, P.rmax - x[0]) / (-c1));
    step_boundary_limited = step_scale < 1.0;
    x[0] = x[0] - step_scale * c1;
    x[1] = x[1] - step_scale * c2;
    tolref2 = fmax(fabs(x[1]), tolref2);
    const bool converged =
        !step_boundary_limited &&
        ((fabs(fvec[0]) < S.atol && fabs(fvec[1]) < S.atol) ||
         (fabs(x[0] - xlast[0]) < S.rtol * tolref1 &&
          fabs(x[1] - xlast[1]) < S.rtol * tolref2));
    boundary_limited = boundary_limited || step_boundary_limited;

    if (fabs(x[0]) > 1.0) return kStepOutsideDomain;
    if (converged) return kStepOk;
    if (step_boundary_limited || !(S.rtol > 0.0)) {
      dnorm_prev = 0.0;
    } else {
      const double dnorm =
          fmax(fabs(x[0] - xlast[0]) / (S.rtol * tolref1),
               fabs(x[1] - xlast[1]) / (S.rtol * tolref2));
      if (rate_converged(P, dnorm, dnorm_prev)) return kStepOk;
      dnorm_prev = dnorm;
    }
  }
  if (boundary_limited) {
    if (step_boundary_limited &&
        fabs(1.0 - x[0]) <= fmax(1e-10, 10.0 * S.rtol))
      status = kStepOutsideDomain;
    else
      status = kStepBoundaryLimited;
  } else if (P.warning_mode && finite(x[0]) && finite(x[1]) &&
             finite(xlast[0]) && finite(xlast[1]) && finite(tolref2) &&
             fabs(x[0] - xlast[0]) <= S.warning_factor * S.rtol * tolref1 &&
             fabs(x[1] - xlast[1]) <= S.warning_factor * S.rtol * fabs(tolref2)) {
    status = kStepOk;
  }
  return status;
}

// gpu_timestep_euler.
__device__ int timestep_euler(const Params &P, State &S, int *nfev) {
  *nfev = 0;
  for (int ktau = 0; ktau < S.ntau; ++ktau) {
    const double accepted_pthold = S.pthold;
    S.pthold = S.pth;
    double z_start[4] = {S.z[0], S.z[1], S.z[2], S.z[3]};
    double zg[4];
    predict_state(P, S, zg);
    double x[2] = {zg[0], zg[3]}, xlast[2];
    Aux a;
    int n;
    int status = newton1(P, S, x, xlast, a, &n);
    *nfev += n;
    if (status != kStepOk) {
      S.pthold = accepted_pthold;
      return status;
    }
    if (x[0] > 1.0) {
      S.pthold = accepted_pthold;
      return kStepOutsideDomain;
    }
    bool crossed = false;
    if (x[0] < 0.0) {
      x[0] = -x[0];
      crossed = true;
      if (x[0] > 1.0) {
        S.pthold = accepted_pthold;
        return kStepOutsideDomain;
      }
      S.z[1] = S.z[1] + kPi;
    }
    S.z[0] = x[0];
    S.z[3] = x[1];
    double dr = x[0] - xlast[0], dp = x[1] - xlast[1];
    if (crossed) {
      // xlast lives in the other chart: evaluate the field afresh.
      double fvec[2], fjac[4];
      euler_system(P, S.z[0], S.z[1], S.z[2], S.z[3], S.mu, S.ro0, S.dt,
                   S.pthold, S.z[3], fvec, fjac, a);
      *nfev += 1;
      dr = 0.0;
      dp = 0.0;
    }
    euler1_boozer_advance_in in;
    in.dr = dr;
    in.dp = dp;
    in.dt = S.dt;
    in.z2 = S.z[1];
    in.z3 = S.z[2];
    in.pth = a.pth;
    in.dpth_r = a.dpth_r;
    in.dpth_p = a.dpth_p;
    in.dh_r = a.dh_r;
    in.d2h_rr = a.d2h_rr;
    in.d2h_rp = a.d2h_rp;
    in.d2pth_rr = a.d2pth_rr;
    in.d2pth_rp = a.d2pth_rp;
    in.vpar = a.vpar;
    in.dvpar_r = a.dvpar_r;
    in.dvpar_p = a.dvpar_p;
    in.hth = a.hth;
    in.dhth_r = a.dhth_r;
    in.hph = a.hph;
    in.dhph_r = a.dhph_r;
    const auto out = euler1_boozer_advance(in);
    S.pth = out.pth_new;
    S.z[1] = out.z2_new;
    S.z[2] = out.z3_new;
    record_history(S, z_start, !crossed);
  }
  return 0;
}

// The explicit step reads the field in single precision from the coefficients of
// the same quintic splines in B-spline form, one per grid point and quantity
// instead of 216 per cell: the cell polynomials do not fit into the cache, and
// their transfer bounds the speed. Positions, angles and p_phi - A_phi/ro0 stay in
// double precision. The rounding of the rates, 1e-7 to 1e-5, is far below the
// error of the step.
struct Rk4Field {
  double aphi;
  float r, sigma, aphi_r, aphi_rr, y[kMaxQuantities], dy[3 * kMaxQuantities];
};

struct Rates {
  float zdot[4], vpar, h, hph;
};

// The quintic profile q of nq in the cell with the coefficients c at x from its lower
// end: the value in double, the first two derivatives in single precision.
__device__ __forceinline__ double profile(const double *c, int nq, int q, double x,
                                          float *slope, float *curvature,
                                              float *third = nullptr) {
  quintic_profile_in<float> in;
  in.x = (float)x;
  in.c1 = (float)c[nq + q];
  in.c2 = (float)c[2 * nq + q];
  in.c3 = (float)c[3 * nq + q];
  in.c4 = (float)c[4 * nq + q];
  in.c5 = (float)c[5 * nq + q];
  const auto out = quintic_profile(in);
  *slope = out.y_r;
  *curvature = out.y_rr;
  if (third) *third = out.y_rrr;
  return c[q] + out.dy;
}

// Values y and gradients dy of the quantities at x, relative to the potentials.
template <int kQuantities, int kPotentials>
__device__ __forceinline__ void spline_field(const Params &P, const double x[3], float *y,
                                             float *dy) {
  const D at[3] = {D(x[0]), D(x[1]), D(x[2])};
  V value[kQuantities], gradient[3 * kQuantities];
  field_v<kQuantities, kPotentials, false>(P.spline, at, nullptr, value, gradient, nullptr);
#pragma unroll
  for (int q = 0; q < kQuantities; ++q) y[q] = value[q].v;
#pragma unroll
  for (int q = 0; q < 3 * kQuantities; ++q) dy[q] = gradient[q].v;
}

template <Field kField>
__device__ __forceinline__ void rk4_field(const Params &P, const double z[4],
                                          Rk4Field &F) {
  constexpr double kInvTwoPi = 1.0 / kTwoPi;
  if constexpr (covariant(kField)) {
    const double x[3] = {z[0], z[1] - floor(z[1] * kInvTwoPi) * kTwoPi,
                         z[2] - floor(z[2] * P.inv_phi_period) * P.phi_period};
    spline_field<quantities(kField), potentials(kField)>(P, x, F.y, F.dy);
    return;
  }
  const bool crossed = z[0] < 0.0;
  const double s = fabs(z[0]);
  F.r = (float)z[0];
  F.sigma = crossed ? -1.0f : 1.0f;
  // sqrt(s) from the single-precision root and one Newton step.
  const float root = fmaxf(sqrtf((float)s), 1e-20f);
  const double rho = root + (s - (double)root * root) * (0.5f / root);
  const double th = crossed ? z[1] + 0.5 * kTwoPi : z[1];
  const double x[3] = {rho, th - floor(th * kInvTwoPi) * kTwoPi,
                       z[2] - floor(z[2] * P.inv_phi_period) * P.phi_period};
  double xl;
  const double *c = cell_1d(P.aphi, 1, s, &xl);
  F.aphi = profile(c, 1, 0, xl, &F.aphi_r, &F.aphi_rr);
  spline_field<quantities(kField), 0>(P, x, F.y, F.dy);
  if (kField == kFlux) return;
  c = cell_1d(P.bcov, 2, rho, &xl);
  float unused;
#pragma unroll
  for (int q = 0; q < 2; ++q)
    F.y[1 + q] = (float)profile(c, 2, q, xl, &F.dy[3 + 3 * q], &unused);
}

template <typename In>
__device__ __forceinline__ Rates rk4_rates_of(const Params &P, const State &S,
                                              const Rk4Field &F, double pph, In in) {
  in.r = F.r;
  in.sigma = F.sigma;
  in.pph = (float)(pph - F.aphi * S.inv_ro0);
  in.aphi = 0.0f;
  in.aphi_r = F.aphi_r;
  in.mu = (float)S.mu;
  in.ro0 = (float)S.ro0;
  in.torflux = (float)P.torflux;
  const auto o = [&] {
    if constexpr (std::is_same_v<In, gc_rates_flux_real32_in>)
      return gc_rates_flux_real32(in);
    else
      return gc_rates_boozer_real32(in);
  }();
  return {{o.zdot1, o.zdot2, o.zdot3, o.zdot4}, o.vpar_out, o.h_out, o.hph_out};
}

// The momentum is p_phi in Boozer and canonical flux coordinates and v_par in the others.
template <Field kField>
__device__ __forceinline__ void rk4_rates(const Params &P, const State &S,
                                          const Rk4Field &F, double pph,
                                          Rates &k) {
  if constexpr (covariant(kField)) {
    using In = std::conditional_t<kField == kGeneral, gc_rates_covariant_real32_in,
                                  gc_rates_canonical_covariant_real32_in>;
    // Quantity and derivative index of A_2, A_3, h_2, h_3 and |B|.
    constexpr int a2 = kField == kGeneral ? 1 : 0;
    constexpr int a3 = kField == kAlbert ? 0 : a2 + 1;
    constexpr int h2 = kField == kGeneral ? 4 : a3 + 1, h3 = h2 + 1, b = h3 + 1;
    In in;
    in.vpar = (float)pph;
    in.mu = (float)S.mu;
    in.ro0 = (float)S.ro0;
    in.b = F.y[b];
    in.b_1 = F.dy[3 * b];
    in.b_2 = F.dy[3 * b + 1];
    in.b_3 = F.dy[3 * b + 2];
    in.h2 = F.y[h2];
    in.h2_1 = F.dy[3 * h2];
    in.h2_3 = F.dy[3 * h2 + 2];
    in.h3 = F.y[h3];
    in.h3_1 = F.dy[3 * h3];
    in.h3_2 = F.dy[3 * h3 + 1];
    in.a2_1 = kField == kAlbert ? (float)P.potential_slope : F.dy[3 * a2];
    in.a2_3 = kField == kAlbert ? 0.0f : F.dy[3 * a2 + 2];
    in.a3_1 = F.dy[3 * a3];
    in.a3_2 = F.dy[3 * a3 + 1];
    if constexpr (kField == kGeneral) {
      in.a1_2 = F.dy[1];
      in.a1_3 = F.dy[2];
      in.h1 = F.y[3];
      in.h1_2 = F.dy[10];
      in.h1_3 = F.dy[11];
      const auto o = gc_rates_covariant_real32(in);
      k = {{o.zdot1, o.zdot2, o.zdot3, o.zdot4}, in.vpar, o.h_out, 1.0f};
    } else {
      const auto o = gc_rates_canonical_covariant_real32(in);
      k = {{o.zdot1, o.zdot2, o.zdot3, o.zdot4}, in.vpar, o.h_out, 1.0f};
    }
  } else if constexpr (kField == kFlux) {
    gc_rates_flux_real32_in in;
    in.aphi_rr = F.aphi_rr;
    in.sqg = F.y[0];
    in.sqg_r = F.dy[0];
    in.sqg_t = F.dy[1];
    in.sqg_p = F.dy[2];
    in.bth = F.y[1];
    in.bth_r = F.dy[3];
    in.bth_t = F.dy[4];
    in.bth_p = F.dy[5];
    in.bph = F.y[2];
    in.bph_r = F.dy[6];
    in.bph_t = F.dy[7];
    in.bph_p = F.dy[8];
    k = rk4_rates_of(P, S, F, pph, in);
  } else {
    gc_rates_boozer_real32_in in;
    in.bmod = F.y[0];
    in.bmod_r = F.dy[0];
    in.bmod_t = F.dy[1];
    in.bmod_p = F.dy[2];
    in.bth = F.y[1];
    in.bth_r = F.dy[3];
    in.bph = F.y[2];
    in.bph_r = F.dy[6];
    k = rk4_rates_of(P, S, F, pph, in);
  }
}

// step_polar, step_axis and restore_energy of orbit_rk4.f90. The radius is s in Boozer and
// canonical flux coordinates and sqrt(s) in Meiss and general ones. k holds the rates
// at S.z on entry and on return, so a step costs four field evaluations. Threads
// next to the axis and elsewhere share each evaluation.
template <Field kField>
__device__ __forceinline__ int timestep_rk4(const Params &P, State &S, Rates &k,
                                            int64_t *nfev) {
  constexpr bool kRho = kField == kMeiss || kField == kGeneral;
  constexpr double kSMin = 1e-16;
  // s = 0.05. Albert's radius is a flux with another zero.
  const bool axis = kField != kAlbert && S.z[0] < (kRho ? 0.223606797749979 : 0.05);
  const float dt = (float)S.dt;
  // sqrt(s) (cos, sin) of the angle since the start of the step, or (r, theta).
  const double w0[2] = {axis && !kRho ? sqrt(fmax(S.z[0], kSMin)) : S.z[0],
                        axis ? 0.0 : S.z[1]};
  double w[2] = {w0[0], w0[1]};
  float sum[4] = {0.0f, 0.0f, 0.0f, 0.0f};
  Rk4Field F;
#pragma unroll
  for (int stage = 0; stage < 4; ++stage) {
    float q[4] = {k.zdot[0], k.zdot[1], k.zdot[2], k.zdot[3]};
    if (axis) {
      const float w1 = (float)w[0], w2 = (float)w[1];
      const float s = fmaxf(w1 * w1 + w2 * w2, (float)kSMin);
      const float g = kRho ? q[0] / sqrtf(s) : 0.5f * q[0] / s;
      const float turn = q[1];
      q[0] = g * w1 - turn * w2;
      q[1] = g * w2 + turn * w1;
    }
    const float weight = stage == 0 || stage == 3 ? 1.0f : 2.0f;
    for (int j = 0; j < 4; ++j) sum[j] += weight * q[j];
    const float c = stage < 2 ? 0.5f * dt : stage == 2 ? dt : dt / 6.0f;
    if (stage == 3)
      for (int j = 0; j < 4; ++j) q[j] = sum[j];
    w[0] = w0[0] + c * q[0];
    w[1] = w0[1] + c * q[1];
    double z[4] = {w[0], w[1], S.z[2] + c * q[2], S.z[3] + c * q[3]};
    if (axis) {
      z[0] = w[0] * w[0] + w[1] * w[1];
      z[1] = S.z[1] + atan2f((float)w[1], (float)w[0]);
      if (stage < 3) z[0] = fmax(z[0], kSMin);
      if (kRho) z[0] = sqrt(z[0]);
    }
    if (stage == 3) {
      bool valid = true;
      for (int j = 0; j < 4; ++j) valid = valid && finite(z[j]);
      if (!valid) return kStepMaxIter;
      if (z[0] < 0.0) {
        z[0] = -z[0];
        z[1] += kPi;
      }
      for (int j = 0; j < 4; ++j) S.z[j] = z[j];
      if (z[0] > P.rmax) return kStepOutsideDomain;
    }
    rk4_field<kField>(P, z, F);
    if (kField == kAlbert && stage == 3 && F.y[4] >= 1.0f) return kStepOutsideDomain;
    rk4_rates<kField>(P, S, F, z[3], k);
    *nfev += 1;
  }
  const float energy = (float)S.energy, square = k.vpar * k.vpar;
  const float restored = square + 2.0f * (energy - k.h);
  if (!(restored < 0.0f) && !(square < 0.01f * energy)) {
    S.z[3] += (copysignf(sqrtf(restored), k.vpar) - k.vpar) * k.hph;
    rk4_rates<kField>(P, S, F, S.z[3], k);
  }
  return kStepOk;
}

enum Step { kEuler, kRk4 };

// Step-halving retry of advance_symplectic_with_retry (retry_split and
// retry_next). A failed step leaves the state at the start of its sub-interval
// (ntau = 1), so the start of the whole step is saved on the first failure only.
__device__ __forceinline__ int advance(const Params &P, State &S, int64_t *nfev) {
  constexpr int kMaxDepth = 8;
  const double interval = S.dt;
  State initial;
  int level = 0, slot = 0, status;
  for (;;) {
    int nf;
    S.dt = ldexp(interval, -level);
    status = timestep_euler(P, S, &nf);
    *nfev += nf;
    if (status == kStepOk) {
      ++slot;
      while (level > 0 && slot % 2 == 0) {
        --level;
        slot /= 2;
      }
      if (level == 0) break;
      continue;
    }
    if (level == 0) initial = S;
    if (!P.warning_mode || level == kMaxDepth ||
        (status != kStepMaxIter && status != kStepLinearSolve)) {
      if (level > 0) S = initial;
      break;
    }
    ++level;
    slot *= 2;
  }
  S.dt = interval;
  return status;
}

// Steps first <= k < last of the markers index[0..n). A marker that stops
// writes the number of its last step, counted from 1, to stopped.
template <Step kStep, Field kField>
__global__ void __launch_bounds__(kBlock)
    trace_kernel(Params P,
                 int n,
                 size_t stride,
                 const int *__restrict__ index,
                 int64_t first,
                 int64_t last,
                 double *__restrict__ dstate,
                 int *__restrict__ istate,
                 int *__restrict__ status,
                 int64_t *__restrict__ stopped,
                 int64_t *__restrict__ nfev_out) {
  const int slot = blockIdx.x * blockDim.x + threadIdx.x;
  if (slot >= n) return;
  const int i = index[slot];
  State S;
  const double *d = dstate;
#define LD(field) S.field = d[(size_t)(k++) * stride + i]
  int k = 0;
  for (int j = 0; j < 4; ++j) LD(z[j]);
  LD(pthold); LD(pth); LD(dt); LD(atol); LD(rtol); LD(warning_factor);
  LD(mu); LD(ro0); LD(hist_dt);
  for (int j = 0; j < 4; ++j) LD(hist_z[j]);
  for (int j = 0; j < 4; ++j) LD(hist_dz[j][0]);
  for (int j = 0; j < 4; ++j) LD(hist_dz[j][1]);
  LD(aph); LD(energy);
#undef LD
  S.ntau = istate[i];
  S.nhist = istate[stride + i];

  int ierr = 0;
  int64_t nfev = 0;
  Rates rates;
  S.inv_ro0 = 1.0 / S.ro0;
  if constexpr (kStep == kRk4) {
    Rk4Field F;
    rk4_field<kField>(P, S.z, F);
    rk4_rates<kField>(P, S, F, S.z[3], rates);
    if (first == 0) S.energy = rates.h;
    nfev = 1;
  }
  for (int64_t step = first; step < last && ierr == 0; ++step) {
    if constexpr (kStep == kRk4)
      for (int ktau = 0; ktau < S.ntau && ierr == 0; ++ktau)
        ierr = timestep_rk4<kField>(P, S, rates, &nfev);
    else
      ierr = advance(P, S, &nfev);
    if (ierr != 0) stopped[i] = step + 1;
  }
  status[i] = ierr;
  nfev_out[i] += nfev;

  double *o = dstate;
#define ST(field) o[(size_t)(k++) * stride + i] = S.field
  k = 0;
  for (int j = 0; j < 4; ++j) ST(z[j]);
  ST(pthold); ST(pth); ST(dt); ST(atol); ST(rtol); ST(warning_factor);
  ST(mu); ST(ro0); ST(hist_dt);
  for (int j = 0; j < 4; ++j) ST(hist_z[j]);
  for (int j = 0; j < 4; ++j) ST(hist_dz[j][0]);
  for (int j = 0; j < 4; ++j) ST(hist_dz[j][1]);
  ST(aph); ST(energy);
#undef ST
  istate[stride + i] = S.nhist;
}

__global__ void euler_system_probe_kernel(Params P, int n,
                                          const double *__restrict__ in,
                                          double *__restrict__ out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const double *p = in + (size_t)SIMPLE_CUDA_EULER_PROBE_INPUTS * i;
  double fvec[2], jac[4];
  Aux a;
  euler_system(P, p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], fvec,
               jac, a);
  const double v[SIMPLE_CUDA_EULER_PROBE_OUTPUTS] = {
      fvec[0], fvec[1], jac[0], jac[1], jac[2], jac[3], a.pth, a.dpth_r,
      a.dpth_p, a.dh_r, a.d2h_rr, a.d2h_rp, a.d2pth_rr, a.d2pth_rp, a.vpar,
      a.dvpar_r, a.dvpar_p, a.hth, a.dhth_r, a.hph, a.dhph_r};
  for (int k = 0; k < SIMPLE_CUDA_EULER_PROBE_OUTPUTS; ++k)
    out[(size_t)SIMPLE_CUDA_EULER_PROBE_OUTPUTS * i + k] = v[k];
}

Params make_params(const struct simple_spline_field *field,
                   const struct simple_cuda_euler_controls *ctl,
                   double *const d_coeff[3]) {
  Params P{};
  P.aphi = {d_coeff[0], field->aphi_num_points, field->aphi_periodic,
            field->aphi_x_min, field->aphi_h_step};
  P.bcov = {d_coeff[1], field->bcov_num_points, field->bcov_periodic,
            field->bcov_x_min, field->bcov_h_step};
  P.field.coeff = d_coeff[2];
  for (int j = 0; j < 3; ++j) {
    P.field.num_points[j] = field->field_num_points[j];
    P.field.periodic[j] = field->field_periodic[j];
    P.field.x_min[j] = field->field_x_min[j];
    P.field.h_step[j] = field->field_h_step[j];
    P.field.inv_h_step[j] = field->field_inv_h_step[j];
    P.field.period[j] = field->field_period[j];
  }
  P.torflux = field->torflux;
  P.potential_slope = field->potential_slope;
  P.phi_period = kTwoPi / (double)field->nper;
  P.inv_phi_period = 1.0 / P.phi_period;
  if (ctl) {
    P.rmax = ctl->rmax;
    P.stop_kappa = ctl->stop_kappa;
    P.predictor = ctl->predictor;
    P.stop_rule = ctl->stop_rule;
    P.warning_mode = ctl->warning_mode;
  }
  return P;
}

cudaError_t upload_field(const struct simple_spline_field *field,
                         bool with_cells, double *d_coeff[3]) {
  const double *src[3] = {field->aphi_coeff, field->bcov_coeff,
                          field->field_coeff};
  const size_t count[3] = {field->aphi_count, field->bcov_count,
                           with_cells ? field->field_count : 0};
  for (int k = 0; k < 3; ++k) {
    if (count[k] == 0) continue;
    cudaError_t e = cudaMalloc(&d_coeff[k], count[k] * sizeof(double));
    if (e != cudaSuccess) return e;
    e = cudaMemcpy(d_coeff[k], src[k], count[k] * sizeof(double),
                   cudaMemcpyHostToDevice);
    if (e != cudaSuccess) return e;
  }
  return cudaSuccess;
}

double ms_since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double, std::milli>(
             std::chrono::steady_clock::now() - t0)
      .count();
}

}  // namespace

extern "C" int simple_cuda_euler_trace(
    int n, const struct simple_spline_field *field,
    const struct simple_cuda_euler_controls *ctl, double *state, int *istate,
    int64_t nsteps, int *status, int64_t *stopped, int64_t *nfev,
    double profile_ms[SIMPLE_CUDA_EULER_PROFILE_COUNT]) {
  // Lost markers leave idle lanes, so the live ones are packed anew this often.
  constexpr int64_t kSegments = 64, kMinSegment = 64;
  const auto t_total = std::chrono::steady_clock::now();
  for (int k = 0; k < SIMPLE_CUDA_EULER_PROFILE_COUNT; ++k) profile_ms[k] = 0;
  if (n <= 0) return 0;
  Params P{};
  double *d_coeff[3] = {nullptr, nullptr, nullptr};
  double *d_state = nullptr;
  int *d_istate = nullptr, *d_index = nullptr, *d_status = nullptr;
  int64_t *d_stopped = nullptr, *d_nfev = nullptr;
  std::vector<int> live(n);
  std::iota(live.begin(), live.end(), 0);
  const Field kind = (Field)field->kind;
  BsplineForm form;
  float *d_nodes = nullptr;
  double *d_profiles = nullptr;
  const int scheme = ctl->scheme;
  if (kind != kBoozer && scheme != SIMPLE_CUDA_EULER_SCHEME_RK4)
    return SIMPLE_CUDA_EULER_UNSUPPORTED;
  const bool rk4 = scheme == SIMPLE_CUDA_EULER_SCHEME_RK4;
  if (rk4 &&
      !bspline_form(field, quantities(kind), potentials(kind), form))
    return SIMPLE_CUDA_EULER_SPLINE_NOT_SMOOTH;
  cudaError_t e = cudaSuccess;
  const size_t nd = (size_t)SIMPLE_CUDA_EULER_STATE_COUNT * n;
  auto t0 = std::chrono::steady_clock::now();
#define CK(call)                \
  do {                          \
    e = (call);                 \
    if (e != cudaSuccess) goto done; \
  } while (0)
  CK(cudaMalloc(&d_state, nd * sizeof(double)));
  CK(cudaMalloc(&d_istate, 2 * (size_t)n * sizeof(int)));
  CK(cudaMalloc(&d_index, n * sizeof(int)));
  CK(cudaMalloc(&d_status, n * sizeof(int)));
  CK(cudaMalloc(&d_stopped, n * sizeof(int64_t)));
  CK(cudaMalloc(&d_nfev, n * sizeof(int64_t)));
  profile_ms[SIMPLE_CUDA_EULER_PROFILE_ALLOCATE] = ms_since(t0);

  t0 = std::chrono::steady_clock::now();
  CK(upload_field(field, !rk4, d_coeff));
  CK(cudaMemcpy(d_state, state, nd * sizeof(double), cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_istate, istate, 2 * (size_t)n * sizeof(int),
                cudaMemcpyHostToDevice));
  CK(cudaMemset(d_status, 0, n * sizeof(int)));
  CK(cudaMemset(d_stopped, 0, n * sizeof(int64_t)));
  CK(cudaMemset(d_nfev, 0, n * sizeof(int64_t)));
  profile_ms[SIMPLE_CUDA_EULER_PROFILE_UPLOAD] = ms_since(t0);

  P = make_params(field, ctl, d_coeff);
  if (!form.nodes.empty()) {
    const std::vector<float> nodes(form.nodes.begin(), form.nodes.end());
    CK(cudaMalloc(&d_nodes, nodes.size() * sizeof(float)));
    CK(cudaMemcpy(d_nodes, nodes.data(), nodes.size() * sizeof(float),
                  cudaMemcpyHostToDevice));
    P.spline.nodes = d_nodes;
    for (int d = 0; d < 3; ++d) {
      P.spline.num_points[d] = field->field_num_points[d];
      P.spline.x_min[d] = field->field_x_min[d];
      P.spline.inv_h_step[d] = field->field_inv_h_step[d];
      if (d < 2) P.spline.node_count[d] = field->field_num_points[d] + 4;
    }
    for (int q = 0; q < quantities(kind); ++q)
      P.spline.mean[q] = q < potentials(kind) ? 0.0f : form.mean[q];
    if (!form.profiles.empty()) {
      CK(cudaMalloc(&d_profiles, form.profiles.size() * sizeof(double)));
      CK(cudaMemcpy(d_profiles, form.profiles.data(),
                    form.profiles.size() * sizeof(double), cudaMemcpyHostToDevice));
      P.spline.profiles = d_profiles;
    }
  }

  {
    t0 = std::chrono::steady_clock::now();
    const auto kernel =
        scheme == SIMPLE_CUDA_EULER_SCHEME_EULER ? trace_kernel<kEuler, kBoozer>
        : kind == kBoozer ? trace_kernel<kRk4, kBoozer>
        : kind == kFlux   ? trace_kernel<kRk4, kFlux>
        : kind == kMeiss  ? trace_kernel<kRk4, kMeiss>
        : kind == kAlbert ? trace_kernel<kRk4, kAlbert>
                          : trace_kernel<kRk4, kGeneral>;
    const int64_t segment = std::max(kMinSegment, nsteps / kSegments + 1);
    for (int64_t first = 0; first < nsteps && !live.empty(); first += segment) {
      const int m = (int)live.size();
      CK(cudaMemcpy(d_index, live.data(), m * sizeof(int), cudaMemcpyHostToDevice));
      kernel<<<(m + kBlock - 1) / kBlock, kBlock>>>(
          P, m, n, d_index, first, std::min(first + segment, nsteps), d_state,
          d_istate, d_status, d_stopped, d_nfev);
      CK(cudaGetLastError());
      CK(cudaMemcpy(status, d_status, n * sizeof(int), cudaMemcpyDeviceToHost));
      live.erase(std::remove_if(live.begin(), live.end(),
                                [&](int i) { return status[i] != 0; }),
                 live.end());
    }
    profile_ms[SIMPLE_CUDA_EULER_PROFILE_KERNEL] = ms_since(t0);
  }

  t0 = std::chrono::steady_clock::now();
  CK(cudaMemcpy(state, d_state, nd * sizeof(double), cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(istate, d_istate, 2 * (size_t)n * sizeof(int),
                cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(status, d_status, n * sizeof(int), cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(stopped, d_stopped, n * sizeof(int64_t), cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(nfev, d_nfev, n * sizeof(int64_t), cudaMemcpyDeviceToHost));
  profile_ms[SIMPLE_CUDA_EULER_PROFILE_DOWNLOAD] = ms_since(t0);
#undef CK
done:
  for (double *p : d_coeff) cudaFree(p);
  cudaFree(d_nodes);
  cudaFree(d_profiles);
  cudaFree(d_state);
  cudaFree(d_istate);
  cudaFree(d_index);
  cudaFree(d_status);
  cudaFree(d_stopped);
  cudaFree(d_nfev);
  profile_ms[SIMPLE_CUDA_EULER_PROFILE_TOTAL] = ms_since(t_total);
  return (int)e;
}

extern "C" int simple_cuda_euler_system_probe(
    int n, const struct simple_spline_field *field, const double *in,
    double *out) {
  if (n <= 0) return 0;
  double *d_coeff[3] = {nullptr, nullptr, nullptr};
  double *d_in = nullptr, *d_out = nullptr;
  const size_t nin = (size_t)SIMPLE_CUDA_EULER_PROBE_INPUTS * n;
  const size_t nout = (size_t)SIMPLE_CUDA_EULER_PROBE_OUTPUTS * n;
  cudaError_t e = upload_field(field, true, d_coeff);
  if (e == cudaSuccess) e = cudaMalloc(&d_in, nin * sizeof(double));
  if (e == cudaSuccess) e = cudaMalloc(&d_out, nout * sizeof(double));
  if (e == cudaSuccess)
    e = cudaMemcpy(d_in, in, nin * sizeof(double), cudaMemcpyHostToDevice);
  if (e == cudaSuccess) {
    euler_system_probe_kernel<<<(n + kBlock - 1) / kBlock, kBlock>>>(
        make_params(field, nullptr, d_coeff), n, d_in, d_out);
    e = cudaGetLastError();
  }
  if (e == cudaSuccess)
    e = cudaMemcpy(out, d_out, nout * sizeof(double), cudaMemcpyDeviceToHost);
  for (double *p : d_coeff) cudaFree(p);
  cudaFree(d_in);
  cudaFree(d_out);
  return (int)e;
}

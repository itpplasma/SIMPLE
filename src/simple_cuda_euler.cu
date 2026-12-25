// Direct-CUDA orbit tracing, one particle per thread: the Euler
// (EXPL_IMPL_EULER) step on the Boozer splines, the midpoint step on the Boozer
// or canonical flux splines, in double or single precision, and the explicit
// fourth-order Runge-Kutta step on either or on Meiss, Albert or reference
// coordinates. The double-precision Newton drivers mirror gpu_newton1,
// gpu_timestep_euler, gpu_newton_midpoint and gpu_step_midpoint in
// simple_gpu.f90; every pointwise formula (spline cell polynomials, the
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
#include "generated/cuda_midpoint_boozer.cuh"
#include "generated/cuda_midpoint_flux.cuh"
#include "generated/cuda_rates_boozer.cuh"
#include "generated/cuda_rates_covariant.cuh"
#include "generated/cuda_rates_flux.cuh"
#define SIMPLE_KERNEL __device__ __forceinline__
#include "bspline_form.h"
#include "generated/midpoint_boozer.h"
#include "generated/midpoint_canonical.h"
#include "generated/midpoint_flux.h"
#include "generated/quintic.h"

namespace {

// FP64 throughput bounds the step on consumer GPUs: capping registers to raise
// occupancy (168 or 128 per thread) and blocks of 64 or 256 threads measured
// no faster than 128 threads at the compiler's 254 registers.
constexpr int kBlock = 128;

// Truncated constants as in libneo boozer_converter and SIMPLE util.
constexpr double kTwoPi = 6.28318530717958;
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
// Coordinates with A_1 = h_1 = 0 in which the midpoint step reads A and h themselves.
__host__ __device__ constexpr bool canonical(Field f) {
  return f == kMeiss || f == kAlbert;
}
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
  // B-spline coefficients of `field`, minus the radial profile of their mean over the
  // angles for the potentials and minus their mean for the others.
  const float *nodes;
  const double *nodes64;
  const double *profiles;
  int node_count[2];
  float node_mean[kMaxQuantities];
  double potential_slope;
  double torflux, phi_period, inv_phi_period;
  double r_double, momentum;  // StepScales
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

// Field at (r, th, ph) with the axis continuation of eval_field_booz and
// evaluate_flux, then the generated midpoint system. r and pph belong to the midpoint, x = (r mid,
// theta, phi, p_phi at the end point).
// Residual of the midpoint equations at the midpoint z = (r, theta, phi, p_phi) with the
// increments d of theta, phi and p_phi over the step, p_theta minus its start value and its
// gradient, in Albert coordinates the radius that decides the losses, and with kJacobian
// the Jacobian.
template <typename Real>
struct Midpoint {
  Real f[4], dpth, grad[4], jac[16], label;
  double aphi;
};
template <Field kField, bool kJacobian, typename Real>
__device__ void midpoint_equations(const Params &P, const State &S, const double z[4],
                                   const Real d[4], Midpoint<Real> &m);

struct MidAux {
  double pth, dpth[4];
};

template <Field kField>
__device__ __forceinline__ void midpoint_system(const Params &P, const State &S,
                                                const double x[4],
                                                double fvec[4], double j[16],
                                                MidAux &a) {
  if constexpr (canonical(kField)) {
    const double z[4] = {x[0], 0.5 * (x[1] + S.z[1]), 0.5 * (x[2] + S.z[2]),
                         0.5 * (x[3] + S.z[3])};
    const double d[4] = {0.0, x[1] - S.z[1], x[2] - S.z[2], x[3] - S.z[3]};
    Midpoint<double> m;
    midpoint_equations<kField, true>(P, S, z, d, m);
    for (int k = 0; k < 4; ++k) {
      fvec[k] = m.f[k];
      a.dpth[k] = m.grad[k];
    }
    for (int k = 0; k < 16; ++k) j[k] = m.jac[k];
    a.pth = S.pth + m.dpth;
    return;
  }
  const double r = x[0];
  const double th = 0.5 * (x[1] + S.z[1]);
  const double ph = 0.5 * (x[2] + S.z[2]);
  const double pph = 0.5 * (x[3] + S.z[3]);
  const bool crossed = r < 0.0;
  const double sigma = crossed ? -1.0 : 1.0;
  const double s = crossed ? -r : r;
  const double th_cont = crossed ? th + 0.5 * kTwoPi : th;

  const double rho = sqrt(s);
  const double xf[3] = {rho, fmodulo(th_cont, kTwoPi),
                        fmodulo(ph, P.phi_period)};
  double xl, xf_l[3], aphi, aphi_r, aphi_rr;
  const double *c = cell_1d(P.aphi, 1, s, &xl);
  if (kField == kFlux) {
    double aphi_rrr, y[3], dy[9], d2y[18];
    spline1d_o5_d3_nq1(c, xl, &aphi, &aphi_r, &aphi_rr, &aphi_rrr);
    c = cell_3d<3>(P.field, xf, xf_l);
    spline3d_o555_d2_nq3(c, xf_l[0], xf_l[1], xf_l[2], y, dy, d2y);
    midpoint_flux_system_in in;
    in.r = r;
    in.th = th;
    in.ph = ph;
    in.pph = pph;
    in.sigma = sigma;
    in.mu = S.mu;
    in.ro0 = S.ro0;
    in.torflux = P.torflux;
    in.dt = S.dt;
    in.pthold = S.pthold;
    in.dth = x[1] - S.z[1];
    in.dph = x[2] - S.z[2];
    in.dpph = x[3] - S.z[3];
    in.aphi = aphi;
    in.aphi_r = aphi_r;
    in.aphi_rr = aphi_rr;
    in.aphi_rrr = aphi_rrr;
    in.sqg = y[0];
    in.sqg_r = dy[0];
    in.sqg_t = dy[1];
    in.sqg_p = dy[2];
    in.sqg_rr = d2y[0];
    in.sqg_rt = d2y[1];
    in.sqg_rp = d2y[2];
    in.sqg_tt = d2y[3];
    in.sqg_tp = d2y[4];
    in.sqg_pp = d2y[5];
    in.bth = y[1];
    in.bth_r = dy[3];
    in.bth_t = dy[4];
    in.bth_p = dy[5];
    in.bth_rr = d2y[6];
    in.bth_rt = d2y[7];
    in.bth_rp = d2y[8];
    in.bth_tt = d2y[9];
    in.bth_tp = d2y[10];
    in.bth_pp = d2y[11];
    in.bph = y[2];
    in.bph_r = dy[6];
    in.bph_t = dy[7];
    in.bph_p = dy[8];
    in.bph_rr = d2y[12];
    in.bph_rt = d2y[13];
    in.bph_rp = d2y[14];
    in.bph_tt = d2y[15];
    in.bph_tp = d2y[16];
    in.bph_pp = d2y[17];
    const auto out = midpoint_flux_system(in);
    fvec[0] = out.fvec1;
    fvec[1] = out.fvec2;
    fvec[2] = out.fvec3;
    fvec[3] = out.fvec4;
    j[0] = out.jac11;
    j[1] = out.jac21;
    j[2] = out.jac31;
    j[3] = out.jac41;
    j[4] = out.jac12;
    j[5] = out.jac22;
    j[6] = out.jac32;
    j[7] = out.jac42;
    j[8] = out.jac13;
    j[9] = out.jac23;
    j[10] = out.jac33;
    j[11] = out.jac43;
    j[12] = out.jac14;
    j[13] = out.jac24;
    j[14] = out.jac34;
    j[15] = out.jac44;
    a.pth = out.pth;
    a.dpth[0] = out.dpth_r;
    a.dpth[1] = out.dpth_t;
    a.dpth[2] = out.dpth_p;
    a.dpth[3] = out.dpth_pph;
    return;
  }
  spline1d_o5_d2_nq1(c, xl, &aphi, &aphi_r, &aphi_rr);

  double b, db[3], d2b[6];
  c = cell_3d(P.field, xf, xf_l);
  spline3d_o555_d2_nq1(c, xf_l[0], xf_l[1], xf_l[2], &b, db, d2b);

  double bc[2], dbc[2], d2bc[2];
  c = cell_1d(P.bcov, 2, rho, &xl);
  spline1d_o5_d2_nq2(c, xl, bc, dbc, d2bc);

  midpoint_boozer_system_in in;
  in.r = r;
  in.th = th;
  in.ph = ph;
  in.pph = pph;
  in.sigma = sigma;
  in.mu = S.mu;
  in.ro0 = S.ro0;
  in.torflux = P.torflux;
  in.dt = S.dt;
  in.pthold = S.pthold;
  in.dth = x[1] - S.z[1];
  in.dph = x[2] - S.z[2];
  in.dpph = x[3] - S.z[3];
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
  in.bmod_tt = d2b[3];
  in.bmod_tp = d2b[4];
  in.bmod_pp = d2b[5];
  const auto out = midpoint_boozer_system(in);
  fvec[0] = out.fvec1;
  fvec[1] = out.fvec2;
  fvec[2] = out.fvec3;
  fvec[3] = out.fvec4;
  j[0] = out.jac11;
  j[1] = out.jac21;
  j[2] = out.jac31;
  j[3] = out.jac41;
  j[4] = out.jac12;
  j[5] = out.jac22;
  j[6] = out.jac32;
  j[7] = out.jac42;
  j[8] = out.jac13;
  j[9] = out.jac23;
  j[10] = out.jac33;
  j[11] = out.jac43;
  j[12] = out.jac14;
  j[13] = out.jac24;
  j[14] = out.jac34;
  j[15] = out.jac44;
  a.pth = out.pth;
  a.dpth[0] = out.dpth_r;
  a.dpth[1] = out.dpth_t;
  a.dpth[2] = out.dpth_p;
  a.dpth[3] = out.dpth_pph;
}

// p_theta, its radial derivative and A_phi of the marker S at another point, in Albert
// coordinates also the flux label that decides the losses.
template <Field kField>
__device__ __forceinline__ void end_pth(const Params &P, const State &S, double r,
                                        double th, double ph, double pph, double *pth,
                                        double *dpth_r, double *aph,
                                        double *label = nullptr) {
  const double ro0 = S.ro0;
  if constexpr (canonical(kField)) {
    // The residual without a step holds p_theta - S.pth.
    const double z[4] = {r, th, ph, pph}, still[4] = {};
    Midpoint<double> m;
    midpoint_equations<kField, false>(P, S, z, still, m);
    *pth = S.pth + m.dpth;
    *dpth_r = m.grad[0];
    *aph = m.aphi;
    if (label) *label = m.label;
    return;
  }
  const bool crossed = r < 0.0;
  const double sigma = crossed ? -1.0 : 1.0;
  const double s = crossed ? -r : r;
  const double th_cont = crossed ? th + 0.5 * kTwoPi : th;

  const double rho = sqrt(s);
  const double xf[3] = {rho, fmodulo(th_cont, kTwoPi),
                        fmodulo(ph, P.phi_period)};
  double xl, xf_l[3], aphi_r;
  const double *c = cell_1d(P.aphi, 1, s, &xl);
  if (kField == kFlux) {
    double aphi_rr, y[3], dy[3];
    spline1d_o5_d2_nq1(c, xl, aph, &aphi_r, &aphi_rr);
    c = cell_3d<3>(P.field, xf, xf_l);
    spline3d_o555_dr_nq3(c, xf_l[0], xf_l[1], xf_l[2], y, dy);
    flux_pth_radial_in in;
    in.r = r;
    in.pph = pph;
    in.sigma = sigma;
    in.ro0 = ro0;
    in.torflux = P.torflux;
    in.aphi = *aph;
    in.aphi_r = aphi_r;
    in.aphi_rr = aphi_rr;
    in.sqg = y[0];
    in.sqg_r = dy[0];
    in.bth = y[1];
    in.bth_r = dy[1];
    in.bph = y[2];
    in.bph_r = dy[2];
    const auto out = flux_pth_radial(in);
    *pth = out.pth;
    *dpth_r = out.dpth_r;
    return;
  }
  spline1d_o5_d1_nq1(c, xl, aph, &aphi_r);

  double b, db_r;
  c = cell_3d(P.field, xf, xf_l);
  spline3d_o555_dr_nq1(c, xf_l[0], xf_l[1], xf_l[2], &b, &db_r);

  double bc[2], dbc[2];
  c = cell_1d(P.bcov, 2, rho, &xl);
  spline1d_o5_d1_nq2(c, xl, bc, dbc);

  boozer_pth_radial_in in;
  in.r = r;
  in.pph = pph;
  in.sigma = sigma;
  in.ro0 = ro0;
  in.torflux = P.torflux;
  in.aphi = *aph;
  in.aphi_r = aphi_r;
  in.bth = bc[0];
  in.bth_r = dbc[0];
  in.bph = bc[1];
  in.bph_r = dbc[1];
  in.bmod = b;
  in.bmod_r = db_r;
  const auto out = boozer_pth_radial(in);
  *pth = out.pth;
  *dpth_r = out.dpth_r;
}

// rk_solve for n = 4: Gaussian elimination with partial pivoting, column-major
// a; false for a singular column.
__device__ __forceinline__ bool solve4(double a[16], double b[4]) {
#pragma unroll
  for (int k = 0; k < 4; ++k) {
    int piv = k;
    double amax = fabs(a[5 * k]);
    for (int i = k + 1; i < 4; ++i)
      if (fabs(a[i + 4 * k]) > amax) {
        amax = fabs(a[i + 4 * k]);
        piv = i;
      }
    if (!(amax > 0.0)) return false;
    if (piv != k) {
      for (int j = k; j < 4; ++j) {
        const double t = a[k + 4 * j];
        a[k + 4 * j] = a[piv + 4 * j];
        a[piv + 4 * j] = t;
      }
      const double t = b[k];
      b[k] = b[piv];
      b[piv] = t;
    }
    const double inv = 1.0 / a[5 * k];
#pragma unroll
    for (int i = k + 1; i < 4; ++i) {
      const double l = a[i + 4 * k] * inv;
#pragma unroll
      for (int j = k + 1; j < 4; ++j) a[i + 4 * j] -= l * a[k + 4 * j];
      b[i] -= l * b[k];
    }
  }
#pragma unroll
  for (int k = 3; k >= 0; --k) {
#pragma unroll
    for (int j = k + 1; j < 4; ++j) b[k] -= a[k + 4 * j] * b[j];
    b[k] /= a[5 * k];
  }
  return true;
}

// The Newton iteration of newton_begin/newton_advance for SYSTEM_MIDPOINT.
template <Field kField>
__device__ int newton_midpoint_solve(const Params &P, const State &S,
                                     double x[4], double xlast[4], MidAux &a,
                                     int *nfev) {
  bool boundary_limited = false, step_limited = false;
  double dnorm_prev = 0.0;
  double tolref[4] = {1.0, kTwoPi, kTwoPi,
                      fmax(fabs(S.aph), fabs(10.0 * P.torflux / S.ro0))};
  for (int k = 0; k < 4; ++k) xlast[k] = x[k];

  for (int kit = 1; kit <= kMaxIt; ++kit) {
    if (fabs(x[0]) > P.rmax) return kStepOutsideDomain;
    double fvec[4], fjac[16], cor[4];
    midpoint_system<kField>(P, S, x, fvec, fjac, a);
    *nfev += 1;
    for (int k = 0; k < 4; ++k) {
      xlast[k] = x[k];
      cor[k] = fvec[k];
    }
    if (!solve4(fjac, cor)) return kStepLinearSolve;
    double scale = 1.0;
    if (P.rmax <= 1.0 && cor[0] < 0.0)
      scale = fmin(1.0, 0.8 * fmax(0.0, P.rmax - x[0]) / (-cor[0]));
    step_limited = scale < 1.0;
    boundary_limited = boundary_limited || step_limited;
    for (int k = 0; k < 4; ++k) x[k] -= scale * cor[k];
    if (fabs(x[0]) > P.rmax) return kStepOutsideDomain;
    tolref[3] = fmax(fabs(x[3]), tolref[3]);

    bool residual_small = true, correction_small = true;
    double dnorm = 0.0;
    for (int k = 0; k < 4; ++k) {
      const double dx = fabs(x[k] - xlast[k]), tol = S.rtol * tolref[k];
      residual_small = residual_small && fabs(fvec[k]) < S.atol;
      correction_small = correction_small && dx < tol;
      dnorm = fmax(dnorm, dx / tol);
    }
    if (!step_limited && (residual_small || correction_small)) return kStepOk;
    if (step_limited || !(S.rtol > 0.0)) {
      dnorm_prev = 0.0;
    } else {
      if (rate_converged(P, dnorm, dnorm_prev)) return kStepOk;
      dnorm_prev = dnorm;
    }
  }

  if (boundary_limited)
    return step_limited && fabs(P.rmax - x[0]) <= fmax(1e-10, 10.0 * S.rtol)
               ? kStepOutsideDomain
               : kStepBoundaryLimited;
  if (!P.warning_mode || !(S.rtol > 0.0)) return kStepMaxIter;
  bool all_finite = true, angles_small = true;
  for (int k = 0; k < 4; ++k)
    all_finite = all_finite && finite(x[k]) && finite(xlast[k]);
  for (int k = 1; k < 4; ++k)
    angles_small = angles_small && fabs(x[k] - xlast[k]) <=
                                       S.warning_factor * S.rtol * tolref[k];
  if (!all_finite || !angles_small) return kStepMaxIter;
  // A local chart crossing next to the axis, axis_crossing_converged.
  constexpr double kAxisRadius = 1e-6;
  if (S.z[0] >= 0.0 && S.z[0] <= kAxisRadius && 2.0 * x[0] - S.z[0] < 0.0 &&
      fabs(x[0]) <= kAxisRadius)
    return kStepOk;
  return fabs(x[0] - xlast[0]) <= S.warning_factor * S.rtol ? kStepOk
                                                            : kStepMaxIter;
}

// gpu_newton_midpoint: on return x = (r, theta, phi, p_phi) at the end point.
template <Field kField>
__device__ int newton_midpoint(const Params &P, State &S, double x[4],
                               double r_mid, int *nfev) {
  constexpr double kCorrectionMax = 1e-5;
  double y[4] = {r_mid, x[1], x[2], x[3]}, ylast[4];
  MidAux a;
  int status = newton_midpoint_solve<kField>(P, S, y, ylast, a, nfev);
  if (status != kStepOk) return status;

  const double pth_end = 2.0 * (a.pth + a.dpth[0] * (y[0] - ylast[0])) +
                         a.dpth[1] * (y[1] - ylast[1]) +
                         a.dpth[2] * (y[2] - ylast[2]) +
                         a.dpth[3] * (y[3] - ylast[3]) - S.pthold;
  double r = fmax(-P.rmax, fmin(P.rmax, x[0] + 2.0 * (y[0] - r_mid)));
  for (int k = 1; k < 4; ++k) x[k] = y[k];
  for (int kit = 1; kit <= kMaxIt; ++kit) {
    double pth, dpth_r, label = 0.0;
    end_pth<kField>(P, S, r, x[1], x[2], x[3], &pth, &dpth_r, &S.aph, &label);
    *nfev += 1;
    const double dr = (pth_end - pth) / dpth_r;
    if (!finite(dr)) return kStepLinearSolve;
    if (fabs(r + dr) > P.rmax) {
      if (fabs(r) >= P.rmax) return kStepOutsideDomain;
      r = copysign(P.rmax, r + dr);
      continue;
    }
    r += dr;
    if (fabs(dr) < kCorrectionMax) {
      if (kField == kAlbert && !(label < 1.0)) return kStepOutsideDomain;
      x[0] = r;
      S.pth = pth_end;
      return kStepOk;
    }
  }
  return kStepMaxIter;
}

// gpu_step_midpoint.
template <Field kField>
__device__ int timestep_midpoint(const Params &P, State &S, int *nfev) {
  *nfev = 0;
  for (int ktau = 0; ktau < S.ntau; ++ktau) {
    const double accepted_pthold = S.pthold, accepted_pth = S.pth;
    const double accepted_aph = S.aph;
    S.pthold = S.pth;
    const double z_start[4] = {S.z[0], S.z[1], S.z[2], S.z[3]};
    double x[4], mid[4];
    predict_state(P, S, x);
    predict_state(P, S, mid, 0.5);
    int status = newton_midpoint<kField>(P, S, x, mid[0], nfev);
    const bool crossed = status == kStepOk && x[0] < 0.0;
    if (crossed) {
      x[0] = -x[0];
      x[1] += kPi;
    }
    if (status == kStepOk && x[0] > (canonical(kField) ? P.rmax : 1.0))
      status = kStepOutsideDomain;
    if (status != kStepOk) {
      S.pthold = accepted_pthold;
      S.pth = accepted_pth;
      S.aph = accepted_aph;
      return status;
    }
    for (int k = 0; k < 4; ++k) S.z[k] = x[k];
    if (crossed) {
      // The end values do not hold in the switched chart.
      double dpth_r;
      double pth;
      end_pth<kField>(P, S, S.z[0], S.z[1], S.z[2], S.z[3], &pth, &dpth_r, &S.aph);
      S.pth = pth;
      *nfev += 1;
    }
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

template <typename Real>
__device__ __forceinline__ const Real *spline_nodes(const Params &P) {
  if constexpr (std::is_same_v<Real, double>) return P.nodes64;
  else return P.nodes;
}

// The B-spline sums at x: values y, gradients dy and with kSecond the second derivatives
// rr, rt, rp, tt, tp, pp. The first kPotentials quantities are potentials, whose values
// go to `potential`, if given, in double precision.
template <int kQuantities, int kPotentials, bool kSecond = false, typename Real>
__device__ __forceinline__ void bspline_field(const Params &P, const double x[3], Real *y,
                                              Real *dy, Real *d2y = nullptr,
                                              double *potential = nullptr) {
  constexpr int kOrders = kSecond ? 3 : 2, kPlane = kSecond ? 6 : 3,
                kResults = kSecond ? 10 : 4;
  Real w[3][kOrders][6];
  double t0 = 0.0;
  int cell[3];
#pragma unroll
  for (int j = 0; j < 3; ++j) {
    const double xn = (x[j] - P.field.x_min[j]) * P.field.inv_h_step[j];
    cell[j] = max(0, min(P.field.num_points[j] - 2, (int)xn));
    if (j == 0) t0 = xn - cell[j];
    bspline5_weights_in<Real> in;
    in.t = (Real)(xn - cell[j]);
    const auto o = bspline5_weights(in);
    const Real value[2][6] = {{o.w0, o.w1, o.w2, o.w3, o.w4, o.w5},
                              {o.d0, o.d1, o.d2, o.d3, o.d4, o.d5}};
#pragma unroll
    for (int i = 0; i < 6; ++i) {
      w[j][0][i] = value[0][i];
      w[j][1][i] = value[1][i];
    }
    if constexpr (kSecond) {
      bspline5_curvatures_in<Real> in2;
      in2.t = in.t;
      const auto e = bspline5_curvatures(in2);
      const Real curvature[6] = {e.e0, e.e1, e.e2, e.e3, e.e4, e.e5};
#pragma unroll
      for (int i = 0; i < 6; ++i) w[j][2][i] = curvature[i];
    }
  }
  const int row = P.node_count[0] * kQuantities;
  const Real *corner = spline_nodes<Real>(P) +
                       ((size_t)cell[2] * P.node_count[1] + cell[1]) * row +
                       cell[0] * kQuantities;
  // Orders of the derivative in (rho, theta) of the sums over a plane, and of each result
  // the plane sum and the order in phi.
  constexpr int kRho[6] = {0, 1, 0, 2, 1, 0}, kTheta[6] = {0, 0, 1, 0, 1, 2};
  constexpr int kSum[10] = {0, 1, 2, 0, 3, 4, 1, 5, 2, 0},
                kPhi[10] = {0, 0, 0, 1, 0, 0, 1, 0, 1, 2};
  // The weights of a derivative add up to zero, so the grid spacing divides the sums only.
  const Real ih[3] = {(Real)P.field.inv_h_step[0], (Real)P.field.inv_h_step[1],
                      (Real)P.field.inv_h_step[2]};
  const Real unit[10] = {Real(1),       ih[0],         ih[1],         ih[2],
                         ih[0] * ih[0], ih[0] * ih[1], ih[0] * ih[2], ih[1] * ih[1],
                         ih[1] * ih[2], ih[2] * ih[2]};
  Real sum[kQuantities][kResults] = {};
#pragma unroll
  for (int k = 0; k < 6; ++k) {
    const Real *plane = corner + (size_t)k * P.node_count[1] * row;
    Real a[kQuantities][kPlane] = {};
#pragma unroll
    for (int j = 0; j < 6; ++j) {
      const Real *c = plane + j * row;
#pragma unroll
      for (int q = 0; q < kQuantities; ++q) {
        Real b[kOrders] = {};
#pragma unroll
        for (int i = 0; i < 6; ++i)
#pragma unroll
          for (int d = 0; d < kOrders; ++d)
            b[d] = fma(w[0][d][i], c[i * kQuantities + q], b[d]);
#pragma unroll
        for (int m = 0; m < kPlane; ++m)
          a[q][m] = fma(w[1][kTheta[m]][j], b[kRho[m]], a[q][m]);
      }
    }
#pragma unroll
    for (int q = 0; q < kQuantities; ++q)
#pragma unroll
      for (int m = 0; m < kResults; ++m)
        sum[q][m] = fma(w[2][kPhi[m]][k], a[q][kSum[m]], sum[q][m]);
  }
#pragma unroll
  for (int q = 0; q < kQuantities; ++q) {
    y[q] = (Real)P.node_mean[q] + sum[q][0];
#pragma unroll
    for (int j = 0; j < 3; ++j) dy[3 * q + j] = sum[q][1 + j] * unit[1 + j];
    if constexpr (kSecond) {
#pragma unroll
      for (int j = 0; j < 6; ++j) d2y[6 * q + j] = sum[q][4 + j] * unit[4 + j];
    }
  }
  if constexpr (kPotentials > 0) {
    // The radial profile of the potentials, relative to its first coefficient.
    double weight[6] = {};
    if (potential) {
      bspline5_weights_in<double> in;
      in.t = t0;
      const auto o = bspline5_weights(in);
      const double value[6] = {o.w0, o.w1, o.w2, o.w3, o.w4, o.w5};
#pragma unroll
      for (int i = 0; i < 6; ++i) weight[i] = value[i];
    }
#pragma unroll
    for (int q = 0; q < kPotentials; ++q) {
      const double *c = P.profiles + q * P.node_count[0] + cell[0];
      double value = 0.0;
      Real slope = 0, curvature = 0;
#pragma unroll
      for (int i = 1; i < 6; ++i) {
        const double step = c[i] - c[0];
        if (potential) value = fma(weight[i], step, value);
        slope = fma(w[0][1][i], (Real)step, slope);
        if constexpr (kSecond) curvature = fma(w[0][2][i], (Real)step, curvature);
      }
      if (potential) potential[q] = c[0] + value + y[q];
      dy[3 * q] += slope * unit[1];
      if constexpr (kSecond) d2y[6 * q] += curvature * unit[4];
    }
  }
}

template <Field kField>
__device__ __forceinline__ void rk4_field(const Params &P, const double z[4],
                                          Rk4Field &F) {
  constexpr double kInvTwoPi = 1.0 / kTwoPi;
  if constexpr (covariant(kField)) {
    const double x[3] = {z[0], z[1] - floor(z[1] * kInvTwoPi) * kTwoPi,
                         z[2] - floor(z[2] * P.inv_phi_period) * P.phi_period};
    bspline_field<quantities(kField), potentials(kField)>(P, x, F.y, F.dy);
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
  bspline_field<quantities(kField), 0>(P, x, F.y, F.dy);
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


template <typename Real, typename In>
__device__ __forceinline__ void midpoint_common(const Params &P, const State &S,
                                                  const double z[4], const Real d[4],
                                                  double aphi, In &in) {
  in.r = (Real)z[0];
  in.sigma = Real(1);
  in.pph = (Real)(z[3] - aphi * S.inv_ro0);
  in.aphi = Real(0);
  in.mu = (Real)S.mu;
  in.ro0 = (Real)S.ro0;
  in.torflux = (Real)P.torflux;
  in.dt = (Real)S.dt;
  const double slope = P.torflux * S.inv_ro0;
  in.gap = (Real)(slope * z[0] - S.pth);
  in.gap_r = (Real)slope;
  in.dth = d[1];
  in.dph = d[2];
  in.dpph = d[3];
}

template <typename Real, typename Out>
__device__ __forceinline__ void midpoint_unpack(const Out &o, Midpoint<Real> &m) {
  const Real f[4] = {o.fvec1, o.fvec2, o.fvec3, o.fvec4};
  const Real g[4] = {o.dpth_r, o.dpth_t, o.dpth_p, o.dpth_pph};
#pragma unroll
  for (int k = 0; k < 4; ++k) {
    m.f[k] = f[k];
    m.grad[k] = g[k];
  }
  m.dpth = o.dpth;
}

template <typename Real, typename Out>
__device__ __forceinline__ void midpoint_jacobian(const Out &o, Midpoint<Real> &m) {
  const Real j[16] = {o.jac11, o.jac21, o.jac31, o.jac41, o.jac12, o.jac22,
                       o.jac32, o.jac42, o.jac13, o.jac23, o.jac33, o.jac43,
                       o.jac14, o.jac24, o.jac34, o.jac44};
#pragma unroll
  for (int k = 0; k < 16; ++k) m.jac[k] = j[k];
}

template <Field kField, bool kJacobian, typename Real>
__device__ void midpoint_equations(const Params &P, const State &S, const double z[4],
                           const Real d[4], Midpoint<Real> &m) {
  constexpr int nq = quantities(kField);
  constexpr double kInvTwoPi = 1.0 / kTwoPi;
  double x[3] = {z[0], z[1] - floor(z[1] * kInvTwoPi) * kTwoPi,
                 z[2] - floor(z[2] * P.inv_phi_period) * P.phi_period};
  Real y[nq], dy[3 * nq], d2y[6 * nq];
#define FIRST(name, q)        \
  in.name = y[q];             \
  in.name##_r = dy[3 * (q)];  \
  in.name##_t = dy[3 * (q) + 1]; \
  in.name##_p = dy[3 * (q) + 2]
#define SECOND(name, q)            \
  in.name##_rr = d2y[6 * (q)];     \
  in.name##_rt = d2y[6 * (q) + 1]; \
  in.name##_rp = d2y[6 * (q) + 2]; \
  in.name##_tt = d2y[6 * (q) + 3]; \
  in.name##_tp = d2y[6 * (q) + 4]; \
  in.name##_pp = d2y[6 * (q) + 5]
  if constexpr (canonical(kField)) {
    using In = std::conditional_t<kJacobian, midpoint_canonical_step_system_in<Real>,
                                  midpoint_canonical_step_residual_in<Real>>;
    // Quantity indices of A_3 and h_2.
    constexpr int np = potentials(kField), a3 = np - 1, h2 = np;
    double a[2];
    bspline_field<nq, np, kJacobian>(P, x, y, dy, d2y, a);
    In in;
    m.aphi = a[a3];
    in.pph = (Real)(z[3] - a[a3] * S.inv_ro0);
    in.mu = (Real)S.mu;
    in.ro0 = (Real)S.ro0;
    in.dt = (Real)S.dt;
    in.dth = d[1];
    in.dph = d[2];
    in.dpph = d[3];
    FIRST(aphi, a3);
    in.aphi = Real(0);
    FIRST(hth, h2);
    FIRST(hph, h2 + 1);
    FIRST(bmod, h2 + 2);
    in.ath = Real(0);
    if constexpr (kField == kMeiss) {
      in.gap = (Real)(a[0] * S.inv_ro0 - S.pth);
      in.ath_r = dy[0];
      in.ath_t = dy[1];
      in.ath_p = dy[2];
    } else {
      in.gap = (Real)(P.potential_slope * S.inv_ro0 * z[0] - S.pth);
      in.ath_r = (Real)P.potential_slope;
      in.ath_t = in.ath_p = Real(0);
      m.label = y[4];
    }
    in.gap_r = in.ath_r * (Real)S.inv_ro0;
    in.gap_t = in.ath_t * (Real)S.inv_ro0;
    in.gap_p = in.ath_p * (Real)S.inv_ro0;
    if constexpr (kJacobian) {
      SECOND(aphi, a3);
      SECOND(hth, h2);
      SECOND(hph, h2 + 1);
      SECOND(bmod, h2 + 2);
      if constexpr (kField == kMeiss) {
        SECOND(ath, 0);
      } else {
        in.ath_rr = in.ath_rt = in.ath_rp = in.ath_tt = in.ath_tp = in.ath_pp = Real(0);
      }
      const auto o = midpoint_canonical_step_system(in);
      midpoint_unpack(o, m);
      midpoint_jacobian(o, m);
    } else {
      midpoint_unpack(midpoint_canonical_step_residual(in), m);
    }
    return;
  } else {
  static_assert(std::is_same_v<Real, float>);
  const float root = fmaxf(sqrtf((float)z[0]), 1e-20f);
  const double rho = root + (z[0] - (double)root * root) * (0.5f / root);
  x[0] = rho;
  float aphi_r, aphi_rr, aphi_rrr;
  double xl;
  const double *c = cell_1d(P.aphi, 1, z[0], &xl);
  const double aphi = profile(c, 1, 0, xl, &aphi_r, &aphi_rr, &aphi_rrr);
  bspline_field<nq, 0, kJacobian>(P, x, y, dy, d2y);
  if constexpr (kField == kFlux) {
    using In = std::conditional_t<kJacobian, midpoint_flux_step_system_in<Real>,
                                  midpoint_flux_step_residual_in<Real>>;
    In in;
    midpoint_common<Real, In>(P, S, z, d, aphi, in);
    in.aphi_r = aphi_r;
    in.aphi_rr = aphi_rr;
    FIRST(sqg, 0);
    FIRST(bth, 1);
    FIRST(bph, 2);
    if constexpr (kJacobian) {
      in.aphi_rrr = aphi_rrr;
      SECOND(sqg, 0);
      SECOND(bth, 1);
      SECOND(bph, 2);
      const auto o = midpoint_flux_step_system(in);
      midpoint_unpack(o, m);
      midpoint_jacobian(o, m);
    } else {
      midpoint_unpack(midpoint_flux_step_residual(in), m);
    }
  } else {
    using In = std::conditional_t<kJacobian, midpoint_boozer_step_system_in<Real>,
                                  midpoint_boozer_step_residual_in<Real>>;
    In in;
    midpoint_common<Real, In>(P, S, z, d, aphi, in);
    in.aphi_r = aphi_r;
    FIRST(bmod, 0);
    float b_rr[2];
    c = cell_1d(P.bcov, 2, rho, &xl);
    in.bth = (Real)profile(c, 2, 0, xl, &in.bth_r, &b_rr[0]);
    in.bph = (Real)profile(c, 2, 1, xl, &in.bph_r, &b_rr[1]);
    if constexpr (kJacobian) {
      in.aphi_rr = aphi_rr;
      in.bth_rr = b_rr[0];
      in.bph_rr = b_rr[1];
      SECOND(bmod, 0);
      const auto o = midpoint_boozer_step_system(in);
      midpoint_unpack(o, m);
      midpoint_jacobian(o, m);
    } else {
      midpoint_unpack(midpoint_boozer_step_residual(in), m);
    }
  }
  }
#undef FIRST
#undef SECOND
}

// LU factors with row exchanges of a column-major 4x4 matrix, and the solution with them.
template <typename Real>
__device__ __forceinline__ bool factor4(Real a[16], int pivot[4]) {
#pragma unroll
  for (int k = 0; k < 4; ++k) {
    int p = k;
    for (int i = k + 1; i < 4; ++i)
      if (fabs(a[i + 4 * k]) > fabs(a[p + 4 * k])) p = i;
    pivot[k] = p;
    if (!(fabs(a[p + 4 * k]) > Real(0))) return false;
    if (p != k)
      for (int j = 0; j < 4; ++j) {
        const Real t = a[k + 4 * j];
        a[k + 4 * j] = a[p + 4 * j];
        a[p + 4 * j] = t;
      }
    const Real inv = Real(1) / a[5 * k];
#pragma unroll
    for (int i = k + 1; i < 4; ++i) {
      a[i + 4 * k] *= inv;
#pragma unroll
      for (int j = k + 1; j < 4; ++j) a[i + 4 * j] -= a[i + 4 * k] * a[k + 4 * j];
    }
  }
  return true;
}

template <typename Real>
__device__ __forceinline__ void solve_factored4(const Real a[16], const int pivot[4],
                                                Real b[4]) {
#pragma unroll
  for (int k = 0; k < 4; ++k) {
    const Real t = b[pivot[k]];
    b[pivot[k]] = b[k];
    b[k] = t;
  }
#pragma unroll
  for (int k = 0; k < 4; ++k)
#pragma unroll
    for (int i = k + 1; i < 4; ++i) b[i] -= a[i + 4 * k] * b[k];
#pragma unroll
  for (int k = 3; k >= 0; --k) {
    b[k] /= a[5 * k];
#pragma unroll
    for (int i = 0; i < k; ++i) b[i] -= a[i + 4 * k] * b[k];
  }
}

enum { kStepFallback = 100 };

// The midpoint step with the field and the Jacobian in single precision. p_theta is
// carried and r solved at the midpoint only, so no field is evaluated at the end point:
// z[0] is an extrapolation. The Jacobian of the first iterate serves the next ones too.
// hist_z and hist_dz hold the last three (r, d theta, d phi, d p_phi) for the predictor,
// their number is -nhist. Next to the axis and the boundary, and where the iteration
// fails, it leaves the step to the one in double precision.
template <Field kField>
__device__ __forceinline__ int timestep_midpoint_real(const Params &P, State &S,
                                                      int64_t *nfev) {
  constexpr float kTolerance = 1e-8f;
  constexpr int kMaxIterations = 8;
  const double r_min = 0.5 * P.r_double;
  if (S.z[0] < P.r_double) return kStepFallback;
  double start[4] = {S.z[0], 0.0, 0.0, 0.0};
#pragma unroll
  for (int k = 0; k < 4; ++k) {
    const double a = S.hist_z[k], b = S.hist_dz[k][0], c = S.hist_dz[k][1];
    if (S.nhist == -3) start[k] = 3.0 * (a - b) + c;
    if (S.nhist == -2) start[k] = 2.0 * a - b;
    if (S.nhist == -1) start[k] = a;
  }
  double r = start[0];
  float d[4] = {0.0f, (float)start[1], (float)start[2], (float)start[3]};
  const float scale[4] = {1.0f, 1.0f / (float)kTwoPi, 1.0f / (float)kTwoPi,
                         (float)fabs(S.ro0 / P.momentum)};
  Midpoint<float> m;
  float last = 0;
  int pivot[4];
  bool refresh = true, converged = false;
  for (int kit = 1; kit <= kMaxIterations && !converged; ++kit) {
    if (!(r < P.rmax && r > r_min)) return kStepFallback;
    const double z[4] = {r, S.z[1] + 0.5f * d[1], S.z[2] + 0.5f * d[2],
                         S.z[3] + 0.5f * d[3]};
    if (refresh) {
      midpoint_equations<kField, true>(P, S, z, d, m);
      if (!factor4(m.jac, pivot)) return kStepFallback;
    } else {
      midpoint_equations<kField, false>(P, S, z, d, m);
    }
    *nfev += 1;
    solve_factored4(m.jac, pivot, m.f);
    float norm = 0;
#pragma unroll
    for (int k = 0; k < 4; ++k) norm = fmax(norm, fabs(m.f[k]) * scale[k]);
    if (!isfinite(norm)) return kStepFallback;
    r -= m.f[0];
#pragma unroll
    for (int k = 1; k < 4; ++k) d[k] -= m.f[k];
    const float rate = kit > 1 ? norm / last : 1.0f;
    converged = norm < 0.01f * kTolerance ||
                (rate < 1.0f && rate * norm < kTolerance * (1.0f - rate));
    refresh = kit > 1 && rate > 0.3f;
    last = norm;
  }
  if (!converged) return kStepFallback;
  const double r_end = S.nhist < 0 ? 1.5 * r - 0.5 * S.hist_z[0] : 2.0 * r - S.z[0];
  if (!(r_end + 0.25 * fabs(r_end - S.z[0]) < P.rmax)) return kStepFallback;
  if (kField == kAlbert && !(m.label < 1.0f - 1e-3f)) return kStepFallback;
  S.pth += 2.0 * (m.dpth - m.grad[0] * m.f[0] -
                  0.5f * (m.grad[1] * m.f[1] + m.grad[2] * m.f[2] +
                          m.grad[3] * m.f[3]));
#pragma unroll
  for (int k = 1; k < 4; ++k) S.z[k] += d[k];
  S.z[0] = r_end;
  const double now[4] = {r, d[1], d[2], d[3]};
#pragma unroll
  for (int k = 0; k < 4; ++k) {
    S.hist_dz[k][1] = S.hist_dz[k][0];
    S.hist_dz[k][0] = S.hist_z[k];
    S.hist_z[k] = now[k];
  }
  S.nhist = S.nhist < 0 ? max(S.nhist - 1, -3) : -1;
  return kStepOk;
}

// The radius of S.z from p_theta after steps of timestep_midpoint_real.
template <Field kField>
__device__ void settle_radius(const Params &P, State &S) {
  if (S.nhist >= 0) return;
  S.nhist = 0;
  const double r_min = canonical(kField) ? P.field.x_min[0] : 1e-12;
  S.z[0] = fmin(fmax(S.z[0], r_min), P.rmax);
  for (int kit = 0; kit < kMaxIt; ++kit) {
    double pth, dpth_r;
    end_pth<kField>(P, S, S.z[0], S.z[1], S.z[2], S.z[3], &pth, &dpth_r, &S.aph);
    const double dr = (S.pth - pth) / dpth_r;
    if (!finite(dr)) return;
    S.z[0] = fmin(fmax(S.z[0] + dr, 0.5 * S.z[0]), P.rmax);
    if (fabs(dr) < 1e-12) return;
  }
}

enum Step { kEuler, kMidpoint, kMidpoint32, kRk4 };

// Step-halving retry of advance_symplectic_with_retry (retry_split and
// retry_next). A failed step leaves the state at the start of its sub-interval
// (ntau = 1), so the start of the whole step is saved on the first failure only.
template <Step kStep, Field kField>
__device__ __forceinline__ int advance(const Params &P, State &S, int64_t *nfev) {
  constexpr int kMaxDepth = 8;
  const double interval = S.dt;
  State initial;
  int level = 0, slot = 0, status;
  for (;;) {
    int nf;
    S.dt = ldexp(interval, -level);
    status = kStep == kEuler ? timestep_euler(P, S, &nf)
                             : timestep_midpoint<kField>(P, S, &nf);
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

// One step in double precision in place of a rejected one of timestep_midpoint_real. Not
// inlined, because it is rare and larger than the rest of the kernel.
template <Field kField>
__device__ __noinline__ int double_step(const Params &P, State &S, int64_t *nfev) {
  settle_radius<kField>(P, S);
  const int ntau = S.ntau;
  S.ntau = 1;
  int64_t nf = 0;
  const int status = advance<kMidpoint, kField>(P, S, &nf);
  *nfev += nf;
  S.ntau = ntau;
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
    else if constexpr (kStep == kMidpoint32)
      for (int ktau = 0; ktau < S.ntau && ierr == 0; ++ktau) {
        ierr = timestep_midpoint_real<kField>(P, S, &nfev);
        if (ierr != kStepFallback) continue;
        // A copy, so that S stays in registers across the call.
        State T = S;
        ierr = double_step<kField>(P, T, &nfev);
        S = T;
      }
    else
      ierr = advance<kStep, kField>(P, S, &nfev);
    if (ierr != 0) stopped[i] = step + 1;
  }
  if constexpr (kStep == kMidpoint32) settle_radius<kField>(P, S);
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
  double *d_nodes64 = nullptr;
  double *d_profiles = nullptr;
  const int scheme = ctl->scheme;
  if (covariant(kind) && (scheme == SIMPLE_CUDA_EULER_SCHEME_EULER ||
                          (scheme != SIMPLE_CUDA_EULER_SCHEME_RK4 && !canonical(kind))))
    return SIMPLE_CUDA_EULER_UNSUPPORTED;
  const bool real32 = scheme == SIMPLE_CUDA_EULER_SCHEME_RK4 ||
                      scheme == SIMPLE_CUDA_EULER_SCHEME_MIDPOINT_REAL32;
  // The double-precision step in canonical coordinates reads the B-spline form too.
  const bool real64 = canonical(kind) && scheme != SIMPLE_CUDA_EULER_SCHEME_RK4;
  if ((real32 || real64) &&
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
  CK(upload_field(field, scheme != SIMPLE_CUDA_EULER_SCHEME_RK4 && !real64, d_coeff));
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
    P.nodes = d_nodes;
    if (real64) {
      CK(cudaMalloc(&d_nodes64, form.nodes.size() * sizeof(double)));
      CK(cudaMemcpy(d_nodes64, form.nodes.data(), form.nodes.size() * sizeof(double),
                    cudaMemcpyHostToDevice));
      P.nodes64 = d_nodes64;
    }
    if (kind != kGeneral) {
      const StepScales scales = step_scales(field, form);
      P.r_double = scales.r_double;
      P.momentum = scales.momentum;
    }
    for (int d = 0; d < 2; ++d) P.node_count[d] = field->field_num_points[d] + 4;
    for (int q = 0; q < quantities(kind); ++q)
      P.node_mean[q] = q < potentials(kind) ? 0.0f : form.mean[q];
    if (!form.profiles.empty()) {
      CK(cudaMalloc(&d_profiles, form.profiles.size() * sizeof(double)));
      CK(cudaMemcpy(d_profiles, form.profiles.data(),
                    form.profiles.size() * sizeof(double), cudaMemcpyHostToDevice));
      P.profiles = d_profiles;
    }
  }

  {
    t0 = std::chrono::steady_clock::now();
    const auto kernel =
        scheme == SIMPLE_CUDA_EULER_SCHEME_EULER ? trace_kernel<kEuler, kBoozer>
        : scheme == SIMPLE_CUDA_EULER_SCHEME_MIDPOINT
            ? (kind == kFlux     ? trace_kernel<kMidpoint, kFlux>
               : kind == kMeiss  ? trace_kernel<kMidpoint, kMeiss>
               : kind == kAlbert ? trace_kernel<kMidpoint, kAlbert>
                                 : trace_kernel<kMidpoint, kBoozer>)
        : scheme == SIMPLE_CUDA_EULER_SCHEME_MIDPOINT_REAL32
            ? (kind == kFlux     ? trace_kernel<kMidpoint32, kFlux>
               : kind == kMeiss  ? trace_kernel<kMidpoint32, kMeiss>
               : kind == kAlbert ? trace_kernel<kMidpoint32, kAlbert>
                                 : trace_kernel<kMidpoint32, kBoozer>)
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
  cudaFree(d_nodes64);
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

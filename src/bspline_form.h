// B-spline form of quintic libneo batch splines: one coefficient per grid point and
// quantity instead of the 216 of each cell polynomial, for the tracers that evaluate the
// field in single precision on the GPU and in vector registers.
#ifndef SIMPLE_BSPLINE_FORM_H
#define SIMPLE_BSPLINE_FORM_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "spline_field.h"

constexpr int kMaxSplineQuantities = 7;

// Coefficient (j1, j2, j3) of the B-spline form of quantity q, from the polynomial of
// the cell with index j - 2 - shift in each direction, or the nearest one. `coeff` holds
// the cell polynomials of nq quantities on the grid of `field`.
inline double bspline_node(const struct simple_spline_field *field, const double *coeff,
                           int nq, int q, const int j[3], int shift) {
  // Inverse of the matrix with the powers of t of the weights B_i(t) of
  // bspline5_weights_real32 in column i.
  static const double kInverse[6][6] = {
      {1, -2, 7. / 2, -5, 24. / 5, 0},         {1, -1, 1. / 2, 1. / 2, -6. / 5, 0},
      {1, 0, -1. / 2, 0, 4. / 5, 0},           {1, 1, 1. / 2, -1. / 2, -6. / 5, 0},
      {1, 2, 7. / 2, 5, 24. / 5, 0},           {1, 3, 17. / 2, 45. / 2, 274. / 5, 120}};
  double weight[3][6];
  size_t cell[3];
  for (int d = 0; d < 3; ++d) {
    const int last = field->field_num_points[d] - 2;
    cell[d] = std::max(std::max(0, j[d] - 5), std::min(last, j[d] - 2 - shift));
    double power = 1.0;
    for (int p = 0; p < 6; ++p) {
      weight[d][p] = kInverse[j[d] - cell[d]][p] * power;
      power *= field->field_h_step[d];
    }
  }
  const double *c = coeff + q +
                    ((cell[2] * field->field_num_points[1] + cell[1]) *
                         field->field_num_points[0] +
                     cell[0]) *
                        216 * nq;
  double value = 0.0;
  for (int p3 = 0; p3 < 6; ++p3)
    for (int p2 = 0; p2 < 6; ++p2) {
      double line = 0.0;
      for (int p1 = 0; p1 < 6; ++p1)
        line += weight[0][p1] * c[nq * (p1 + 6 * (p2 + 6 * p3))];
      value += weight[2][p3] * weight[1][p2] * line;
    }
  return value;
}

struct BsplineForm {
  std::vector<double> nodes;
  std::vector<double> profiles;
  float mean[kMaxSplineQuantities];
};

// The B-spline form nodes(q, j1, j2, j3), 0 <= j < num_points + 4, of nq quantities, the
// last of which is that of field->label_coeff if it is set, and of
// which the first are potentials. Their profile over j1, whose derivative far exceeds that
// of the rest, is kept in double precision.
// False if adjacent cells disagree, so that the fourth derivatives of the splines
// are not continuous and the form does not exist.
inline bool bspline_form(const struct simple_spline_field *field, int nq,
                         int potentials, BsplineForm &form) {
  constexpr double kTolerance = 1e-6;
  int n[3];
  for (int d = 0; d < 3; ++d) n[d] = field->field_num_points[d] + 4;
  const size_t row = (size_t)nq * n[0], angles = (size_t)n[1] * n[2];
  std::vector<double> value(row * angles), profile(row, 0.0);
  double scale[kMaxSplineQuantities] = {}, jump[kMaxSplineQuantities] = {};
  size_t at = 0;
  for (int j3 = 0; j3 < n[2]; ++j3)
    for (int j2 = 0; j2 < n[1]; ++j2)
      for (int j1 = 0; j1 < n[0]; ++j1)
        for (int q = 0; q < nq; ++q, ++at) {
          const int j[3] = {j1, j2, j3};
          const bool label = field->label_coeff && q == nq - 1;
          const double *coeff = label ? field->label_coeff : field->field_coeff;
          const int stride = label ? 1 : field->label_coeff ? nq - 1 : nq;
          const int at_q = label ? 0 : q;
          const double v = bspline_node(field, coeff, stride, at_q, j, 0);
          value[at] = v;
          profile[(size_t)nq * j1 + q] += v / (double)angles;
          scale[q] = std::max(scale[q], std::fabs(v));
          if (at % 61 == 0)
            jump[q] = std::max(
                jump[q],
                std::fabs(v - bspline_node(field, coeff, stride, at_q, j, 1)));
        }
  form.profiles.resize((size_t)potentials * n[0]);
  for (int q = 0; q < nq; ++q) {
    if (!(jump[q] <= kTolerance * scale[q])) return false;
    double mean = 0.0;
    for (int j1 = 0; j1 < n[0]; ++j1) mean += profile[(size_t)nq * j1 + q] / n[0];
    form.mean[q] = (float)mean;
    for (int j1 = 0; j1 < n[0]; ++j1) {
      double &p = profile[(size_t)nq * j1 + q];
      if (q < potentials)
        form.profiles[(size_t)q * n[0] + j1] = p;
      else
        p = (double)form.mean[q];
    }
  }
  form.nodes.resize(value.size());
  for (size_t k = 0; k < value.size(); ++k)
    form.nodes[k] = value[k] - profile[k % row];
  return true;
}

// Radius below which a single-precision step is taken in double precision, which continues
// it across the axis, and the flux that scales p_phi ro0 in its convergence test.
struct StepScales {
  double r_double, momentum;
};
inline StepScales step_scales(const struct simple_spline_field *field,
                              const BsplineForm &form) {
  if (field->kind == SIMPLE_FIELD_ALBERT)
    return {field->field_x_min[0] +
                1e-2 * (field->field_num_points[0] - 1) * field->field_h_step[0],
            std::fabs(field->potential_slope)};
  if (field->kind != SIMPLE_FIELD_MEISS) return {1e-2, std::fabs(field->torflux)};
  StepScales scales{1e-1, 0.0};  // the radius is rho
  for (int j = 0; j < field->field_num_points[0] + 4; ++j)
    scales.momentum = std::max(scales.momentum, std::fabs(form.profiles[j]));
  return scales;
}

#endif

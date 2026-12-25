#ifndef SIMPLE_SPLINE_FIELD_H
#define SIMPLE_SPLINE_FIELD_H

#include <stddef.h>

/* Quintic libneo batch splines with the coefficient arrays in libneo's Fortran
   layout. Boozer field: A_phi(s) (one quantity), B_vartheta and B_varphi (rho)
   (two quantities) and |B|(rho, vartheta, varphi). Canonical flux field:
   A_phi(s) and sqrt(g), B_vartheta and B_varphi (rho, vartheta, varphi) (three
   quantities), without bcov. Without the one-dimensional splines, in the
   coordinates x of the field: Meiss A_2, A_3, h_2, h_3, |B|. Albert A_3, h_2,
   h_3, |B|, with the radius that is 1 on the boundary in label_coeff. General A_i, h_i, |B|. */
struct simple_spline_field {
  const double *aphi_coeff;
  size_t aphi_count;
  int aphi_num_points, aphi_periodic;
  double aphi_x_min, aphi_h_step;
  const double *bcov_coeff;
  size_t bcov_count;
  int bcov_num_points, bcov_periodic;
  double bcov_x_min, bcov_h_step;
  const double *field_coeff;
  size_t field_count;
  const double *label_coeff; /* one quantity on the grid of field_coeff */
  int field_num_points[3], field_periodic[3];
  double field_x_min[3], field_h_step[3], field_inv_h_step[3], field_period[3];
  double torflux;
  double potential_slope; /* dA_2/dx_1 in Albert coordinates */
  int nper;
  int kind; /* SIMPLE_FIELD_* */
};

enum {
  SIMPLE_FIELD_BOOZER = 0,
  SIMPLE_FIELD_FLUX = 1,
  SIMPLE_FIELD_MEISS = 2,
  SIMPLE_FIELD_ALBERT = 3,
  SIMPLE_FIELD_GENERAL = 4,
};

#endif

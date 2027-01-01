/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The saddle-point series: the overview and the planning (sd_series.c),
   the sums and their bounds (sd_series_sum.c), the pieces
   (sd_series_piece.c), the contours of a real saddle (sd_series_line.c),
   the drivers, values and jets (sd_series_driver.c); what they share. */

#ifndef ACB_HYPGEOM_SD_SERIES_IMPL_H
#define ACB_HYPGEOM_SD_SERIES_IMPL_H

#include <math.h>
#include <string.h>
#include "acb.h"
#include "acb_poly.h"
#include "gr.h"
#include "nfloat.h"
#include "dfloat.h"
#include "fmpq.h"
#include "fmpzi.h"
#include "fmpz_mat.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/sd.h"

/* (bits of the terms kept by sds_sum beyond which they are kept in a
   ring and summed forward) */
#define SDS_SUM_MAXBITS 2e9

/* the plan for one piece */
typedef struct
{
    slong K;              /* number of terms of rho (even), or 0 for a piece
                             estimated to be below the tolerance, which is
                             left to the quadrature (-1: not yet checked) */
    double r, V;
    int j[2];             /* the vertices beyond which the polygon is only bounded */
    double logtol;        /* log of the tolerance, relative to e^c */
    slong prec;           /* relative precision needed for this piece */
    double cost;
    int rat;              /* expand at a Gaussian rational point near the
                             saddle (1: step by step, 2: binary splitting) */
    sdc_plan * cub;       /* or the cubic kernel (sd_cubic.c), if not NULL */
    int quad;             /* a piece without a saddle, left to the
                             quadrature (K = 0), with its cost in cost */
    int start;            /* the piece from the starting point (_acb_hypgeom_sd_series_piece_start), */
    cd ws, d;             /* with the saddle and the direction of the line, */
    slong loss;           /* and the bits lost in the sum */
    int lower;            /* for a pair of saddles: at the lower one */
    double jadl;          /* for jets in nu (_acb_hypgeom_sd_series_jet): the radius of
                             the disk in nu, as a linear term in the bound
                             (0 for values) */
}
sds_plan;

/* allows for the difference between phi'' at the double saddle and at
   the true saddle (checked by the caller) */
#define SDS_SLACK 2e-6

/* the largest |phi'| at a rational point near a saddle */
#define SDS_RAT_DELTA 0.5

int _acb_hypgeom_sd_series_get_rational_mode(void);
int _acb_hypgeom_sd_series_rational_choice(const acb_t alpha, const acb_t nu, slong prec, int real);
double _acb_hypgeom_sd_series_logM(double aA, double anu, double adl, double r);
double _acb_hypgeom_sd_series_log_trunc(double aA, double anu, double adl, double K, double r, double V);
cd _acb_hypgeom_sd_series_P(cd A, cd nu, cd s);
double _acb_hypgeom_sd_series_cost0(slong K, slong wp, int real);
cd _acb_hypgeom_sd_series_tanh_half(cd u);
slong _acb_hypgeom_sd_series_param_bits(const sd_problem * P);
cd _acb_hypgeom_sd_series_acb_get_cd2(const acb_t x);
cd _acb_hypgeom_sd_series_mid_d2(cd * ws, cd * wsr, const sd_problem * P, const sd_piece * pc, int mid, int lower);
int _acb_hypgeom_sd_series_mid(const sd_problem * P, const sd_piece * pc);
int _acb_hypgeom_sd_series_prepare(sds_plan * pl, const sd_problem * P, const sd_piece * pc, double logL, slong prec, slong wp, int check, double maxcost, int rat, int exact);
int _acb_hypgeom_sd_series_saddle_sym(acb_t w, acb_t A, acb_t c, const acb_t alpha, int sym, const acb_t nu, cd w0, cd A0, slong wp);
int _acb_hypgeom_sd_series_bound_trunc(mag_t err, const acb_t A, const acb_t nu, const acb_t delta, slong K, double r, double V);
int _acb_hypgeom_sd_series_bound_rest(mag_t err, const sd_problem * P, const sd_piece * pc, const acb_t alpha, const acb_t nu, const acb_t W, const acb_t c, int j, int end, double logtol);
void _acb_hypgeom_sd_series_sum(acb_t S, const acb_t A, const acb_t nu, slong K, slong wp);
int _acb_hypgeom_sd_series_rational_point(acb_t wt, acb_t At, acb_t dlt, acb_t ct, fmpzi_t a, fmpzi_t n, fmpzi_t cc, fmpz_t D, const acb_t alpha, const acb_t nu, const acb_t ws, slong wp);
void _acb_hypgeom_sd_series_inexact_tau(mag_t tau, const acb_t Am, const acb_t nm, const mag_t dA, const mag_t dnu, slong K);
int _acb_hypgeom_sd_series_piece(acb_t res, const sds_plan * pl, const sd_problem * P, const sd_piece * pc, const acb_t alpha, const acb_t nu, slong prec, slong wp);
int _acb_hypgeom_sd_series_prepare_start(sds_plan * pl, const sd_problem * P, const sd_piece * pc, double logL, slong prec, slong wp, double maxcost);
int _acb_hypgeom_sd_series_bound_start(mag_t err, const acb_t A, const acb_t nu, const acb_t s0, const acb_t d, slong K, double r, double V);
int _acb_hypgeom_sd_series_piece_start(acb_t res, const sds_plan * pl, const sd_problem * P, const sd_piece * pc, const acb_t alpha, const acb_t nu, slong prec, slong wp);
int _acb_hypgeom_sd_series_line_real_impl(arb_t res, mag_t imerr, int * m, int * imag, const acb_t alpha, const acb_t nu, sd_end a, sd_end b, slong prec);

#endif

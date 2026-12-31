/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The Bessel dispatcher (bessel.c), its cost model (bessel_model.c) and
   its routes for inexact input (bessel_inexact.c): what they share. */

#ifndef ACB_HYPGEOM_BESSEL_IMPL_H
#define ACB_HYPGEOM_BESSEL_IMPL_H

#include <math.h>
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "acb_hypgeom/sd.h"

#define KIND_J ACB_HYPGEOM_KIND_BESSEL_J
#define KIND_Y ACB_HYPGEOM_KIND_BESSEL_Y
#define KIND_I ACB_HYPGEOM_KIND_BESSEL_I
#define KIND_K ACB_HYPGEOM_KIND_BESSEL_K

/* the bit-burst algorithm: from this precision */
#define BESSEL_BB_PREC 50000
/* (the bits by which a first result on rounded input may fall short,
   see bessel_slack) */
#define LAZY_SLACK 2
/* (up to this accuracy of the input: the monotone route of
   bessel_inexact.c, see there) */
#define MONOTONE_MAX_ACC 64

/* The estimates on which the choice of method is based.  All of this
   is heuristic, in double precision: it decides which method is tried
   first and with how many guard bits, and nothing else; every result
   is verified a posteriori. */
typedef struct
{
    double num, zn;     /* |nu|, |z| */
    double nr, ni, zr, zi;
    double lz, az;      /* log |z/2|, arg z */
    double nser;        /* index of the largest term of the series for J and I */
    double xi;          /* Re(xi) of the Debye approximations (see below; 0 for small orders) */
    double eta;         /* Re(eta) for I and K with a complex order (see _acb_hypgeom_bessel_debye_eta_re) */
    int have_eta;
    double cancel;      /* bits lost by the series to cancellation */
    double cancel_pos, cancel_neg;  /* for Y at noninteger order (see series_cancellation) */
    double areach;      /* bits which the asymptotic expansion can reach */
    double aloss;       /* bits lost by the asymptotic expansion */
    double asumloss;    /* the part of aloss from terms beyond the sum
                           (not the rounding of the phase of J and Y),
                           which also inflates the radii of the input */
    double apen;        /* bits by which its error bound exceeds the first omitted term */
    double apeak;       /* size of its largest term, in bits */
    int real;
    int intorder;
    int hp;             /* which cost model (see series_cost) */
    int shortin;        /* exact nu and z of at most 64 bits */
    slong hbits;        /* the bits of exact nu and z (WORD_MAX if inexact) */
}
bessel_model;

void _acb_hypgeom_bessel_disp(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec);
int _acb_hypgeom_bessel_bb_better_est(slong prec, double c_first, int asymp_first, double c_int, int kind, double rfac, double fother);
double _acb_hypgeom_bessel_bb_rfac(int kind, const acb_t nu, const acb_t z);
int _acb_hypgeom_bessel_bb_transition(int kind, const acb_t nu, const acb_t z, slong prec);
int _acb_hypgeom_bessel_note(char c, slong wp);
void _acb_hypgeom_bessel_slack(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, slong slack);
void _acb_hypgeom_bessel_method_nointegration(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong wp);
int _acb_hypgeom_bessel_model_asymp_converges(const bessel_model * B, slong wp);
double _acb_hypgeom_bessel_model_asymp_cost(int kind, const bessel_model * B, slong wp);
slong _acb_hypgeom_bessel_model_asymp_prec(const bessel_model * B, slong wp);
double _acb_hypgeom_bessel_model_asymp_term_cost(double wpe);
int _acb_hypgeom_bessel_model_asymp_truncated(const acb_t t, const bessel_model * B, int inexact, slong acc, slong ap);
double _acb_hypgeom_bessel_model_j_cancellation(int kind, const bessel_model * B, const acb_t nu, const acb_t z, int real_case, slong goal);
void _acb_hypgeom_bessel_model_init(bessel_model * B, int kind, const acb_t nu, const acb_t z, int real_case, int intorder, slong goal);
int _acb_hypgeom_bessel_model_real_case(int kind, const acb_t nu, const acb_t z);
double _acb_hypgeom_bessel_model_first_cost(int * asymp_first, int kind, const bessel_model * B, int series_plausible, slong goal);
int _acb_hypgeom_bessel_model_half_order(const acb_t nu);
double _acb_hypgeom_bessel_model_half_order_loss(const bessel_model * B, int kind);
int _acb_hypgeom_bessel_model_integration_applicable(const acb_t nu, const acb_t z);
double _acb_hypgeom_bessel_model_integration_cost(int kind, const bessel_model * B, double absA, slong prec, double other, int realz, int inexact);
double _acb_hypgeom_bessel_model_saddle_curvature(int kind, const acb_t nu, const acb_t z);
double _acb_hypgeom_bessel_model_series_cost(int kind, const bessel_model * B, slong wp);
void _acb_hypgeom_bessel_keep_best(acb_t best, slong * best_acc, const acb_t cand);
void _acb_hypgeom_bessel_inexact_midpoint_route(acb_t res, int * mid_failed, int kind, int scaled, const acb_t nu, const acb_t z, slong mprec);
int _acb_hypgeom_bessel_inexact_midpoint_route_cauchy(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, double num, double zn, slong mprec);
int _acb_hypgeom_bessel_inexact_midpoint_route_ode(acb_t res, int * mid_failed, int kind, int scaled, const acb_t nu, const acb_t z, double zn, slong mprec);
int _acb_hypgeom_bessel_inexact_monotone_applicable(int kind, int scaled, const acb_t nu, const acb_t z);
int _acb_hypgeom_bessel_inexact_monotone_route(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong mprec, slong prec);
int _acb_hypgeom_bessel_inexact_nu_enclosure_is_tight(const acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, double num, double zn, int real_case, int bits, int plain);
int _acb_hypgeom_bessel_inexact_ode_enclosure_is_tight(const acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, double zn, int real_case, int bits, int plain);
int _acb_hypgeom_bessel_inexact_oscillatory_enclosure_is_tight(const acb_t res, int kind, double nr, double zr, const acb_t z, int real_case, int bits);

#endif

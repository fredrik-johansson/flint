/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Taylor chords for the exp-log integrals (exp_log_chord.c). */

#ifndef ACB_HYPGEOM_EXP_LOG_CHORD_H
#define ACB_HYPGEOM_EXP_LOG_CHORD_H

#include "acb.h"
#include "acb_hypgeom/sd.h"

#define ELC_MAXTERMS 4

typedef struct
{
    int mode;                /* 0: quadratic kernel, 1: linear, 2: none */
    slong K;                 /* terms */
    slong wp;                /* working precision */
    double rho;              /* radius of the Cauchy majorant in sigma */
    double lM;               /* estimate of log max |g| on |sigma| = rho */
    double logtol;           /* the tolerance (relative to e^c) */
    double R;                /* the normalization: sigma = s / R (a power of two) */
    double cost;             /* estimate */
}
elc_plan;

/* The plan for the integral of exp(phi(m + s) - c) for s from sa to sb,
   in doubles: the nt terms with be_j != 0 by mu_j and d_j =
   (al_j + be_j m) / be_j, g1 = phi'(m), g2 = phi''(m) / 2, phimc =
   Re(phi(m) - c), R a power of two below the distance from m to the
   singular points and the cuts.  0 if none within wpmax bits. */
int _acb_hypgeom_exp_log_chord_plan(elc_plan * pl, int nt, const cd * mu, const cd * d,
    cd g1, cd g2, cd sa, cd sb, double R, double phimc, double logtol, slong wpmax);

/* The integral in ball arithmetic for the plan, with pref = exp(phi(m) - c)
   (the disk |s| < R must avoid the cuts; mu, d, g1, g2 as balls). */
int _acb_hypgeom_exp_log_chord(acb_t res, const elc_plan * pl, int nt, acb_srcptr mu,
    acb_srcptr d, const acb_t g1, const acb_t g2, const acb_t sa, const acb_t sb,
    const acb_t pref);

#endif

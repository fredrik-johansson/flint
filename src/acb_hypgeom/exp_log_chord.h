/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef ACB_HYPGEOM_EXP_LOG_CHORD_H
#define ACB_HYPGEOM_EXP_LOG_CHORD_H

#include "acb.h"
#include "fmpq.h"

#define ELC_MAXTERMS 4

/* By binary splitting, for exact data: the integral of exp(phi(m + s) - c)
   for s from -R y to R y, R = 2^e, with pref = exp(phi(m) - c), the nt
   terms with be_j != 0 by mu_j, w_j = al_j + be_j m and be_j, and lambda
   (Gaussian rationals as pairs of fmpq); the disk |s| < R must avoid the
   singular points and the cuts, and logtol is the logarithm of the
   tolerance for the result.  The estimated cost (in multiplications at
   the precision prec, from estimates in double precision) goes to cost;
   returns -1 if it exceeds maxcost or if pref is NULL (then only the
   cost, with log |pref| = lpref0), nothing computed; 0 on failure, 1 on
   success. */
int _acb_hypgeom_exp_log_chord_bs(acb_t res, double * cost, int nt, const fmpq * mu,
    const fmpq * w, const fmpq * be, const fmpq * lam, slong e, const fmpq * y,
    const acb_t pref, double lpref0, double logtol, double maxcost, slong prec);

#endif

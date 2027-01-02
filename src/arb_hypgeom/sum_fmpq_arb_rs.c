/*
    Copyright (C) 2021 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "ulong_extras.h"
#include "fmpz_vec.h"
#include "fmpq.h"
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/* Return approximation of log2(|x|), approximately clamped between COEFF_MIN and COEFF_MAX. */
double arf_get_d_log2_abs_approx_clamped(const arf_t x)
{
    if (arf_is_zero(x))
    {
        return (double) COEFF_MIN;
    }
    else if (!arf_is_finite(x))
    {
        return (double) COEFF_MAX;
    }
    else if (COEFF_IS_MPZ(ARF_EXP(x)))
    {
        if (fmpz_sgn(ARF_EXPREF(x)) < 0)
            return (double) COEFF_MIN;
        else
            return (double) COEFF_MAX;
    }
    else
    {
        nn_srcptr tp;
        slong tn;
        double v;
        slong e = ARF_EXP(x);

        ARF_GET_MPN_READONLY(tp, tn, x);

        if (tn == 1)
            v = (double)(tp[0]);
        else
            v = (double)(tp[tn - 1]) + (double)(tp[tn - 2]) * ldexp(1.0, -FLINT_BITS);

        v *= ldexp(1.0, -FLINT_BITS);

        return 1.4426950408889634074 * mag_d_log_upper_bound(v) + (double) e;
    }
}

#define RS(x) arb_##x
#define RSV(x) _arb_vec_##x
#define RS_FUNC _arb_hypgeom_sum_fmpq_arb_rs_balls
#define RS_LOG2_ABS(z) arf_get_d_log2_abs_approx_clamped(arb_midref(z))
#include "sum_fmpq_rs.inc"

/* (the fixed-point kernel where it applies, see sum_fmpq_arb_fxrs.c:
   0.45 to 0.55 of the time of the rectangular splitting in balls from 64
   to 512 bits, 0.65 at 768 and 0.7 to 0.85 at 1024 bits, for 0F1 with 30
   to 400 terms) */
#define FX_MAX_PREC 1024

void
arb_hypgeom_sum_fmpq_arb_rs(arb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen, const arb_t z, int reciprocal, slong N, slong prec)
{
    if (N > 8 && prec <= FX_MAX_PREC
        && _arb_hypgeom_sum_fmpq_arb_fxrs(res, a, alen, b, blen, z, reciprocal, N, prec))
        return;

    _arb_hypgeom_sum_fmpq_arb_rs_balls(res, a, alen, b, blen, z, reciprocal, N, prec);
}

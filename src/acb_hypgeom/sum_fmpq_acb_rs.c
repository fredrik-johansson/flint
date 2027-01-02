/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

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
#include "acb.h"
#include "arb_hypgeom/impl.h"
#include "impl.h"

/* log2 |z| from the approximations of log2 |Re z| and log2 |Im z| (from
   above): the adaptive precision of the tail lowers the precision of a
   term by how far it lies below the largest term, which depends on |z|
   only, and must not take |z| too large (up to sqrt(2) times for the
   larger of the two parts) */
static double
_acb_log2_abs_approx(const acb_t z)
{
    double x, y, m, d;

    x = arf_get_d_log2_abs_approx_clamped(arb_midref(acb_realref(z)));
    y = arf_get_d_log2_abs_approx_clamped(arb_midref(acb_imagref(z)));
    m = FLINT_MAX(x, y);
    d = FLINT_MIN(x, y) - m;

    if (d < -60.0)
        return m;

    return m + 0.5 * log2(1.0 + exp2(2.0 * d));
}

/* arb_hypgeom_sum_fmpq_arb_rs for complex z: the rational parameters
   give exact integer block numerators and one division per block, the
   powers of z and the sums are complex */
#define RS(x) acb_##x
#define RSV(x) _acb_vec_##x
#define RS_FUNC _acb_hypgeom_sum_fmpq_acb_rs_balls
#define RS_LOG2_ABS(z) _acb_log2_abs_approx(z)
#include "arb_hypgeom/sum_fmpq_rs.inc"

/* (the fixed-point kernel where it applies, see sum_fmpq_acb_fxrs.c:
   0.3 to 0.65 of the time of the rectangular splitting in balls from 64
   to 32768 bits, for 0F1 with 12 to 11000 terms) */
void
_acb_hypgeom_sum_fmpq_acb_rs(acb_t res, const fmpq * a, slong alen,
    const fmpq * b, slong blen, const acb_t z, int reciprocal, slong N,
    slong prec)
{
    if (N > 8 && _acb_hypgeom_sum_fmpq_acb_fxrs(res, a, alen, b, blen, z, reciprocal, N, prec))
        return;

    _acb_hypgeom_sum_fmpq_acb_rs_balls(res, a, alen, b, blen, z, reciprocal, N, prec);
}

void
_acb_hypgeom_sum_fmpq_acb_rs_multi(acb_ptr res, slong count,
    const fmpq * const * a, const slong * alen, const fmpq * const * b, const slong * blen,
    const int * negs, const acb_t z, int reciprocal, const slong * N, slong prec)
{
    slong c;
    int together = (count >= 2);
    acb_t mz;

    for (c = 0; c < count && together; c++)
        if (N[c] <= 8)
            together = 0;

    if (together && _acb_hypgeom_sum_fmpq_acb_fxrs_multi(res, count, a, alen, b, blen, negs, z, reciprocal, N, prec))
        return;

    acb_init(mz);
    acb_neg(mz, z);
    for (c = 0; c < count; c++)
        _acb_hypgeom_sum_fmpq_acb_rs(res + c, a[c], alen[c], b[c], blen[c],
            (negs != NULL && negs[c]) ? mz : z, reciprocal, N[c], prec);
    acb_clear(mz);
}

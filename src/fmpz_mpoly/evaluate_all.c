/*
    Copyright (C) 2018 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

/* given the exponent and the bit count of the base, can we expect b^e to fail */
int _fmpz_pow_fmpz_is_not_feasible(flint_bitcnt_t bbits, const fmpz_t e)
{
    ulong limit = (ulong)(WORD_MAX)/(ulong)(2*sizeof(fmpz));
    FLINT_ASSERT(fmpz_sgn(e) >= 0);
    return bbits > 1 && fmpz_cmp_ui(e, limit/bbits) >= 0;
}

int _fmpz_pow_ui_is_not_feasible(flint_bitcnt_t bbits, ulong e)
{
    ulong limit = (ulong)(WORD_MAX)/(ulong)(2*sizeof(fmpz));
    return bbits > 1 && e >= limit/bbits;
}

/* evaluate A(xbar) at xbar = vals */
int fmpz_mpoly_evaluate_all_fmpz(fmpz_t ev, const fmpz_mpoly_t A,
                               fmpz * const * vals, const fmpz_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t B;
    slong i, nvars = ctx->minfo->nvars;
    fmpz * w;
    fmpz_t t;
    int success = 1;
    TMP_INIT;

    if (fmpz_mpoly_is_zero(A, ctx))
    {
        fmpz_zero(ev);
        return 1;
    }

    TMP_START;
    w = TMP_ARRAY_ALLOC(nvars, fmpz);
    for (i = 0; i < nvars; i++)
        w[i] = *vals[i];    /* shallow, read-only */

    if (A->bits <= FLINT_BITS)
    {
        slong * degs = TMP_ARRAY_ALLOC(nvars, slong);
        mpoly_degrees_si(degs, A->exps, A->length, A->bits, ctx->minfo);
        for (i = 0; i < nvars && success; i++)
            if (_fmpz_pow_ui_is_not_feasible(fmpz_bits(vals[i]), degs[i]))
                success = 0;
    }
    else
    {
        fmpz * degs = _fmpz_vec_init(nvars);
        mpoly_degrees_ffmpz(degs, A->exps, A->length, A->bits, ctx->minfo);
        for (i = 0; i < nvars && success; i++)
            if (_fmpz_pow_fmpz_is_not_feasible(fmpz_bits(vals[i]), degs + i))
                success = 0;
        _fmpz_vec_clear(degs, nvars);
    }

    if (success)
    {
        fmpz_init(t);
        _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);
        _gr_mpoly_shallow_from_fmpz_mpoly(B, A, gctx);
        success = (gr_mpoly_evaluate(t, B, w, gctx) == GR_SUCCESS);
        if (success)
            fmpz_swap(ev, t);
        fmpz_clear(t);
    }

    TMP_END;

    return success;
}

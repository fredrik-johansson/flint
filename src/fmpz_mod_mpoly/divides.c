/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "ulong_extras.h"
#include "mpoly.h"
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"
#include "thread_support.h"

/* Dense division needs the dense size of A to fit in max_bit_size bits. */
static int _fmpz_mod_mpoly_divides_try_dense(
    const fmpz * maxAfields,
    const fmpz * maxBfields,
    slong Alen,
    slong Blen,
    const mpoly_ctx_t mctx,
    flint_bitcnt_t modulus_bits)
{
    const int max_bit_size = FLINT_MIN(FLINT_BITS/3 + 16, FLINT_BITS - 4);
    ulong * Adegs, * Bdegs;
    int res;
    TMP_INIT;

    FLINT_ASSERT(Alen > 0);
    FLINT_ASSERT(Blen > 0);

    if (mctx->nvars < 1 || mctx->nvars > FLINT_BITS)
        return 0;

    TMP_START;

    Adegs = TMP_ARRAY_ALLOC(2 * mctx->nvars, ulong);
    Bdegs = Adegs + mctx->nvars;
    mpoly_get_monomial_ui_unpacked_ffmpz(Adegs, maxAfields, mctx);
    mpoly_get_monomial_ui_unpacked_ffmpz(Bdegs, maxBfields, mctx);

    res = mpoly_divides_use_dense(Adegs, Bdegs, mctx->nvars, Alen, Blen,
                            0.3 + 0.06 * modulus_bits, ldexp(1.0, max_bit_size));
    TMP_END;

    return res;
}


int fmpz_mod_mpoly_divides(
    fmpz_mod_mpoly_t Q,
    const fmpz_mod_mpoly_t A,
    const fmpz_mod_mpoly_t B,
    const fmpz_mod_mpoly_ctx_t ctx)
{
    int success;
    slong i;
    fmpz * maxAfields, * maxBfields;
    TMP_INIT;

    if (fmpz_mod_mpoly_is_zero(B, ctx))
    {
        if (!fmpz_mod_mpoly_is_zero(A, ctx) &&
            !fmpz_is_one(fmpz_mod_mpoly_ctx_modulus(ctx)))
        {
            flint_throw(FLINT_DIVZERO, "fmpz_mod_mpoly_divides: divide by zero");
        }

        fmpz_mod_mpoly_zero(Q, ctx);
        return 1;
    }

    /* as nmod_mpoly_divides: the leading coefficient of B must be a unit
       (else the generic division reports GR_DOMAIN, which also means that
       B does not divide A) */
    {
        fmpz_t g;
        int unit;
        fmpz_init(g);
        fmpz_gcd(g, B->coeffs + 0, fmpz_mod_mpoly_ctx_modulus(ctx));
        unit = fmpz_is_one(g);
        fmpz_clear(g);
        if (!unit)
            flint_throw(FLINT_IMPINV, "fmpz_mod_mpoly_divides: leading coefficient is not invertible");
    }

    if (fmpz_mod_mpoly_is_zero(A, ctx))
    {
        fmpz_mod_mpoly_zero(Q, ctx);
        return 1;
    }

    TMP_START;

    maxAfields = TMP_ARRAY_ALLOC(2*ctx->minfo->nfields, fmpz);
    maxBfields = maxAfields + ctx->minfo->nfields;
    for (i = 0; i < 2*ctx->minfo->nfields; i++)
        fmpz_init(maxAfields + i);

    mpoly_max_fields_fmpz(maxAfields, A->exps, A->length, A->bits, ctx->minfo);
    mpoly_max_fields_fmpz(maxBfields, B->exps, B->length, B->bits, ctx->minfo);

    /* quick degree check */
    for (i = 0; i < ctx->minfo->nfields; i++)
    {
        if (fmpz_cmp(maxAfields + i, maxBfields + i) < 0)
        {
            fmpz_mod_mpoly_zero(Q, ctx);
            success = 0;
            goto cleanup;
        }
    }

    if (A->length < 30 || A->bits > FLINT_BITS || B->bits > FLINT_BITS)
    {
        goto do_heap;
    }

    if (_fmpz_mod_mpoly_divides_try_dense(maxAfields, maxBfields,
                A->length, B->length, ctx->minfo, fmpz_bits(fmpz_mod_mpoly_ctx_modulus(ctx))))
    {
        success = _fmpz_mod_mpoly_divides_dense_maxfields(Q,
                                            A, maxAfields, B, maxBfields, ctx);
        if (success >= 0)
            goto cleanup;
    }

do_heap:

    /* the generic heap division (threaded for large inputs), faster than
       the typed one; it decides divisibility whenever the leading
       coefficient of B is invertible, in any ring (gr_mpoly_divides_generic
       would require an integral domain) */
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t gctx;
        int status;

        _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
        if (A->length > 500 && B->length > 2 && flint_get_num_available_threads() > 1)
            status = gr_mpoly_divides_heap_threaded((gr_mpoly_struct *) Q,
                    (const gr_mpoly_struct *) A, (const gr_mpoly_struct *) B, gctx);
        else
            status = gr_mpoly_divides_heap((gr_mpoly_struct *) Q,
                    (const gr_mpoly_struct *) A, (const gr_mpoly_struct *) B, gctx);
        if (status == GR_SUCCESS)
            success = 1;
        else
        {
            fmpz_mod_mpoly_zero(Q, ctx);
            if (status != GR_DOMAIN)
                flint_throw(FLINT_ERROR, "fmpz_mod_mpoly_divides: unable to divide");
            success = 0;
        }
    }

cleanup:

    for (i = 0; i < 2*ctx->minfo->nfields; i++)
        fmpz_clear(maxAfields + i);

    TMP_END;
    return success;
}

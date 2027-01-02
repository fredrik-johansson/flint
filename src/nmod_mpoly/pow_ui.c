/*
    Copyright (C) 2018,2021 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "nmod_mpoly.h"
#include "gr_mpoly.h"

/* Returns 0 only if the result would be too large. */
int nmod_mpoly_pow_ui(nmod_mpoly_t A, const nmod_mpoly_t B, ulong k, const nmod_mpoly_ctx_t ctx)
{
    int status;
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    /* small powers of few terms by the typed repeated multiplication (the
       generic code took up to 1.4 times as long on (x + y + 1)^5, from the
       dispatch of each product), outside the characteristic-p splitting */
    if (B->length >= 2 && B->length <= 8 && k >= 3 && k <= 16 &&
        k < ctx->mod.n && B->bits <= FLINT_BITS)
    {
        slong i, N;
        flint_bitcnt_t exp_bits;
        fmpz * maxBfields;
        ulong * cmpmask, * Bexps;
        nmod_mpoly_t T, R;
        TMP_INIT;

        TMP_START;
        maxBfields = TMP_ARRAY_ALLOC(ctx->minfo->nfields, fmpz);
        for (i = 0; i < ctx->minfo->nfields; i++)
            fmpz_init(maxBfields + i);
        mpoly_max_fields_fmpz(maxBfields, B->exps, B->length, B->bits, ctx->minfo);
        _fmpz_vec_scalar_mul_ui(maxBfields, maxBfields, ctx->minfo->nfields, k);
        exp_bits = _fmpz_vec_max_bits(maxBfields, ctx->minfo->nfields);
        exp_bits = FLINT_MAX(MPOLY_MIN_BITS, exp_bits + 1);
        exp_bits = FLINT_MAX(exp_bits, B->bits);
        exp_bits = mpoly_fix_bits(exp_bits, ctx->minfo);
        for (i = 0; i < ctx->minfo->nfields; i++)
            fmpz_clear(maxBfields + i);

        if (exp_bits <= FLINT_BITS)
        {
            N = mpoly_words_per_exp(exp_bits, ctx->minfo);
            Bexps = B->exps;
            if (exp_bits > B->bits)
            {
                Bexps = TMP_ARRAY_ALLOC(N * B->length, ulong);
                mpoly_repack_monomials(Bexps, exp_bits, B->exps, B->bits, B->length, ctx->minfo);
            }
            cmpmask = TMP_ARRAY_ALLOC(N, ulong);
            mpoly_get_cmpmask(cmpmask, N, exp_bits, ctx->minfo);
            nmod_mpoly_init3(R, B->length, exp_bits, ctx);
            nmod_mpoly_init3(T, B->length, exp_bits, ctx);
            _nmod_mpoly_pow_rmul(R, B->coeffs, Bexps, B->length, k, N, cmpmask, ctx->mod, T);
            nmod_mpoly_swap(A, R, ctx);
            nmod_mpoly_clear(R, ctx);
            nmod_mpoly_clear(T, ctx);
            TMP_END;
            return 1;
        }
        TMP_END;
    }

    _gr_mpoly_ctx_view_nmod_mpoly(gctx, cctx, ctx);
    status = gr_mpoly_pow_ui((gr_mpoly_struct *) A, (const gr_mpoly_struct *) B, k, gctx);
    GR_MUST_SUCCEED(status & ~GR_UNABLE);
    return status == GR_SUCCESS;
}

/*
    Copyright (C) 2018,2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "mpoly.h"
#include "nmod_mpoly.h"
#include "gr_mpoly.h"

ulong _nmod_mpoly_eval_all_ui(
    const ulong * Acoeffs,
    const ulong * Aexps,
    slong Alen,
    flint_bitcnt_t Abits,
    const ulong * alphas,
    const mpoly_ctx_t mctx,
    nmod_t mod)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_struct A[1];
    slong j, nvars = mctx->nvars;
    ulong eval, * t;
    TMP_INIT;

    if (Alen == 0)
        return 0;

    TMP_START;
    t = TMP_ARRAY_ALLOC(nvars, ulong);
    for (j = 0; j < nvars; j++)
        NMOD_RED(t[j], alphas[j], mod);

    A->coeffs = (ulong *) Acoeffs;
    A->exps = (ulong *) Aexps;
    A->length = Alen;
    A->bits = Abits;
    A->coeffs_alloc = Alen;
    A->exps_alloc = Alen * mpoly_words_per_exp(Abits, mctx);

    _gr_ctx_init_nmod(cctx, &mod);
    _gr_mpoly_ctx_init_view(gctx, cctx, mctx);
    GR_MUST_SUCCEED(gr_mpoly_evaluate(&eval, A, t, gctx));

    TMP_END;

    return eval;
}

ulong nmod_mpoly_evaluate_all_ui(const nmod_mpoly_t A,
                                const ulong * vals, const nmod_mpoly_ctx_t ctx)
{
    return _nmod_mpoly_eval_all_ui(A->coeffs, A->exps, A->length, A->bits,
                                                   vals, ctx->minfo, ctx->mod);
}

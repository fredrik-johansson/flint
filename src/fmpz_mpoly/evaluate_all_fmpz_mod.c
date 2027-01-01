/*
    Copyright (C) 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_mod.h"
#include "fmpz_mod_vec.h"
#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

void fmpz_mpoly_evaluate_all_fmpz_mod(
    fmpz_t ev,
    const fmpz_mpoly_t A,
    const fmpz * alphas,
    const fmpz_mpoly_ctx_t ctx,
    const fmpz_mod_ctx_t fpctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_struct B[1];
    slong nvars = ctx->minfo->nvars;
    fmpz * t;

    if (A->length == 0)
    {
        fmpz_zero(ev);
        return;
    }

    t = _fmpz_vec_init(A->length + nvars);
    _fmpz_mod_vec_set_fmpz_vec(t, A->coeffs, A->length, fpctx);
    _fmpz_mod_vec_set_fmpz_vec(t + A->length, alphas, nvars, fpctx);

    B->coeffs = t;
    B->exps = A->exps;
    B->length = A->length;
    B->bits = A->bits;
    B->coeffs_alloc = A->length;
    B->exps_alloc = A->length * mpoly_words_per_exp(A->bits, ctx->minfo);

    _gr_ctx_init_fmpz_mod_from_ref(cctx, fpctx);
    _gr_mpoly_ctx_init_view(gctx, cctx, ctx->minfo);
    GR_MUST_SUCCEED(gr_mpoly_evaluate(ev, B, t + A->length, gctx));

    _fmpz_vec_clear(t, A->length + nvars);
}

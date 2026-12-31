/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fq_nmod.h"
#include "n_poly.h"
#include "fq_nmod_mpoly_factor.h"
#include "gr_mpoly.h"

/* the content factorization of the generic gr_mpoly factorization: the
   factors are primitive with respect to each variable */
int fq_nmod_mpoly_factor_content(
    fq_nmod_mpoly_factor_t f,
    const fq_nmod_mpoly_t A,
    const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    slong i, deg = fq_nmod_ctx_degree(ctx->fqctx);
    ulong * c;
    int status;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    gr_mpoly_vec_init(fac, 0, gctx);
    fmpz_vec_init(exp, 0);
    c = flint_malloc(deg * sizeof(ulong));

    _gr_mpoly_from_fq_nmod_mpoly_inplace((void *) A, 1, deg);
    status = _gr_mpoly_factor_content(c, fac, exp,
                                (const gr_mpoly_struct *) A, gctx);
    _gr_mpoly_to_fq_nmod_mpoly_inplace((void *) A, 1, deg);

    if (status == GR_SUCCESS)
    {
        fq_nmod_mpoly_factor_fit_length(f, fac->length, ctx);
        n_fq_get_fq_nmod(f->constant, c, ctx->fqctx);
        f->num = fac->length;
        _gr_mpoly_to_fq_nmod_mpoly_inplace(fac->entries, fac->length, deg);
        for (i = 0; i < fac->length; i++)
        {
            fq_nmod_mpoly_swap(f->poly + i, (fq_nmod_mpoly_struct *) (fac->entries + i), ctx);
            fmpz_swap(f->exp + i, exp->entries + i);
        }
        _gr_mpoly_from_fq_nmod_mpoly_inplace(fac->entries, fac->length, deg);
    }

    flint_free(c);
    gr_mpoly_vec_clear(fac, gctx);
    fmpz_vec_clear(exp);

    FLINT_ASSERT(status != GR_SUCCESS || fq_nmod_mpoly_factor_matches(A, f, ctx));
    return status == GR_SUCCESS;
}

/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fq_nmod.h"
#include "fq_nmod_poly.h"
#include "n_poly.h"
#include "mpoly.h"
#include "fq_nmod_mpoly.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

int fq_nmod_mpoly_compose_fq_nmod_poly(fq_nmod_poly_t A,
            const fq_nmod_mpoly_t B, fq_nmod_poly_struct * const * C,
                                                 const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong i, j, n = ctx->minfo->nvars, d = fq_nmod_ctx_degree(ctx->fqctx);
    gr_poly_struct * Cs, ** Cp;
    gr_poly_t a;
    gr_mpoly_t b;
    int status = GR_SUCCESS;

    if (B->length == 0)
    {
        fq_nmod_poly_zero(A, ctx->fqctx);
        return 1;
    }

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    /* the univariate polynomials in the packed form */
    Cs = FLINT_ARRAY_ALLOC(n, gr_poly_struct);
    Cp = FLINT_ARRAY_ALLOC(n, gr_poly_struct *);
    for (i = 0; i < n; i++)
    {
        gr_poly_init2(Cs + i, C[i]->length, cctx);
        for (j = 0; j < C[i]->length; j++)
            n_fq_set_fq_nmod((ulong *) Cs[i].coeffs + d*j, C[i]->coeffs + j, ctx->fqctx);
        _gr_poly_set_length(Cs + i, C[i]->length, cctx);
        Cp[i] = Cs + i;
    }

    _gr_mpoly_shallow_from_fq_nmod_mpoly(b, B, d);
    gr_poly_init(a, cctx);
    status = gr_mpoly_compose_gr_poly(a, b, Cp, gctx);

    if (status == GR_SUCCESS)
    {
        fq_nmod_poly_fit_length(A, a->length, ctx->fqctx);
        for (j = 0; j < a->length; j++)
            n_fq_get_fq_nmod(A->coeffs + j, (const ulong *) a->coeffs + d*j, ctx->fqctx);
        _fq_nmod_poly_set_length(A, a->length, ctx->fqctx);
        _fq_nmod_poly_normalise(A, ctx->fqctx);
    }

    gr_poly_clear(a, cctx);
    for (i = 0; i < n; i++)
        gr_poly_clear(Cs + i, cctx);
    flint_free(Cs);
    flint_free(Cp);

    return status == GR_SUCCESS;
}

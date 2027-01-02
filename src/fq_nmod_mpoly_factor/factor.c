/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "long_extras.h"
#include "fmpz.h"
#include "fq_nmod.h"
#include "fq_nmod_poly.h"
#include "fq_nmod_poly_factor.h"
#include "n_poly.h"
#include "mpoly.h"
#include "fq_nmod_mpoly_factor.h"
#include "gr_mpoly.h"
#include "fmpz_vec.h"

/* the core of the generic reductions of gr_mpoly, by the methods of algo
   (data) in three or more variables */
static int
_gr_core(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t gctx, void * data)
{
    return _gr_mpoly_factor_irred_generic_algo(Af, A,
                                        *(const unsigned int *) data, gctx);
}

/* The reductions (content, separable factorization, compression, one
   variable) are those of the generic gr_mpoly factorization over the
   packed fq_nmod ring, with the core above. */
int fq_nmod_mpoly_factor_algo(
    fq_nmod_mpoly_factor_t f,
    const fq_nmod_mpoly_t A,
    const fq_nmod_mpoly_ctx_t ctx,
    unsigned int algo)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    slong i, deg = fq_nmod_ctx_degree(ctx->fqctx);
    gr_mpoly_struct A_view[1];   /* read-only: A may be shared */
    ulong * c;
    int status;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    gr_mpoly_vec_init(fac, 0, gctx);
    fmpz_vec_init(exp, 0);
    c = flint_malloc(deg * sizeof(ulong));

    _gr_mpoly_shallow_from_fq_nmod_mpoly(A_view, A, deg);
    status = _gr_mpoly_factor_reduce(c, fac, exp, A_view,
                                                        gctx, _gr_core, &algo);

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


int fq_nmod_mpoly_factor(
    fq_nmod_mpoly_factor_t f,
    const fq_nmod_mpoly_t A,
    const fq_nmod_mpoly_ctx_t ctx)
{
    return fq_nmod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_ALL);
}


int fq_nmod_mpoly_factor_zassenhaus(
    fq_nmod_mpoly_factor_t f,
    const fq_nmod_mpoly_t A,
    const fq_nmod_mpoly_ctx_t ctx)
{
    return fq_nmod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_ZAS);
}


int fq_nmod_mpoly_factor_wang(
    fq_nmod_mpoly_factor_t f,
    const fq_nmod_mpoly_t A,
    const fq_nmod_mpoly_ctx_t ctx)
{
    return fq_nmod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_WANG);
}


int fq_nmod_mpoly_factor_zippel(
    fq_nmod_mpoly_factor_t f,
    const fq_nmod_mpoly_t A,
    const fq_nmod_mpoly_ctx_t ctx)
{
    return fq_nmod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_ZIP);
}

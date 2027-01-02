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
#include "fmpz_vec.h"
#include "n_poly.h"
#include "nmod_poly_factor.h"
#include "mpoly.h"
#include "nmod_mpoly_factor.h"
#include "gr_mpoly.h"

/* the core of the generic reductions of gr_mpoly, by the methods of algo
   (data) in three or more variables */
static int
_gr_core(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t gctx, void * data)
{
    return _gr_mpoly_factor_irred_generic_algo(Af, A,
                                        *(const unsigned int *) data, gctx);
}

/* The reductions (content, separable factorization, compression, one
   variable) are those of the generic gr_mpoly factorization, with the
   core above. The modulus is assumed prime. */
int nmod_mpoly_factor_algo(
    nmod_mpoly_factor_t f,
    const nmod_mpoly_t A,
    const nmod_mpoly_ctx_t ctx,
    unsigned int algo)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    ulong c;
    slong i;
    int status;

    _gr_mpoly_ctx_view_nmod_mpoly(gctx, cctx, ctx);
    GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

    gr_mpoly_vec_init(fac, 0, gctx);
    fmpz_vec_init(exp, 0);

    status = _gr_mpoly_factor_reduce(&c, fac, exp, (const gr_mpoly_struct *) A,
                                                       gctx, _gr_core, &algo);

    if (status == GR_SUCCESS)
    {
        nmod_mpoly_factor_fit_length(f, fac->length, ctx);
        f->constant = c;
        f->num = fac->length;
        for (i = 0; i < fac->length; i++)
        {
            nmod_mpoly_swap(f->poly + i, (nmod_mpoly_struct *) (fac->entries + i), ctx);
            fmpz_swap(f->exp + i, exp->entries + i);
        }
    }

    gr_mpoly_vec_clear(fac, gctx);
    fmpz_vec_clear(exp);

    FLINT_ASSERT(status != GR_SUCCESS || nmod_mpoly_factor_matches(A, f, ctx));
    return status == GR_SUCCESS;
}


int nmod_mpoly_factor(
    nmod_mpoly_factor_t f,
    const nmod_mpoly_t A,
    const nmod_mpoly_ctx_t ctx)
{
    return nmod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_ALL);
}


int nmod_mpoly_factor_zassenhaus(
    nmod_mpoly_factor_t f,
    const nmod_mpoly_t A,
    const nmod_mpoly_ctx_t ctx)
{
    return nmod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_ZAS);
}


int nmod_mpoly_factor_wang(
    nmod_mpoly_factor_t f,
    const nmod_mpoly_t A,
    const nmod_mpoly_ctx_t ctx)
{
    return nmod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_WANG);
}


int nmod_mpoly_factor_zippel(
    nmod_mpoly_factor_t f,
    const nmod_mpoly_t A,
    const nmod_mpoly_ctx_t ctx)
{
    return nmod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_ZIP);
}

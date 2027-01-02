/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "fmpz_mod.h"
#include "fmpz_mod_poly_factor.h"
#include "mpoly.h"
#include "nmod_mpoly_factor.h"
#include "fmpz_mod_mpoly_factor.h"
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

int fmpz_mod_mpoly_factor_algo(
    fmpz_mod_mpoly_factor_t f,
    const fmpz_mod_mpoly_t A,
    const fmpz_mod_mpoly_ctx_t ctx,
    unsigned int algo)
{
    int success;
    slong i;

    if (fmpz_abs_fits_ui(fmpz_mod_ctx_modulus(ctx->ffinfo)))
    {
        nmod_mpoly_ctx_t nctx;
        nmod_mpoly_t nA;
        nmod_mpoly_factor_t nf;

        *nctx->minfo = *ctx->minfo;
        nmod_init(&nctx->mod, fmpz_get_ui(fmpz_mod_ctx_modulus(ctx->ffinfo)));
        nmod_mpoly_init(nA, nctx);
        nmod_mpoly_factor_init(nf, nctx);

        _fmpz_mod_mpoly_get_nmod_mpoly(nA, nctx, A, ctx);
        success = nmod_mpoly_factor_algo(nf, nA, nctx, algo);
        _fmpz_mod_mpoly_factor_set_nmod_mpoly_factor(f, ctx, nf, nctx);

        nmod_mpoly_factor_clear(nf, nctx);
        nmod_mpoly_clear(nA, nctx);

        return success;
    }

    /* the reductions of the generic gr_mpoly factorization, with the core
       above (the modulus is assumed prime) */
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t gctx;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        fmpz_t c;
        int status;

        _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

        gr_mpoly_vec_init(fac, 0, gctx);
        fmpz_vec_init(exp, 0);
        fmpz_init(c);

        status = _gr_mpoly_factor_reduce(c, fac, exp, (const gr_mpoly_struct *) A,
                                                       gctx, _gr_core, &algo);

        if (status == GR_SUCCESS)
        {
            fmpz_mod_mpoly_factor_fit_length(f, fac->length, ctx);
            fmpz_swap(f->constant, c);
            f->num = fac->length;
            for (i = 0; i < fac->length; i++)
            {
                fmpz_mod_mpoly_swap(f->poly + i, (fmpz_mod_mpoly_struct *) (fac->entries + i), ctx);
                fmpz_swap(f->exp + i, exp->entries + i);
            }
        }

        fmpz_clear(c);
        gr_mpoly_vec_clear(fac, gctx);
        fmpz_vec_clear(exp);

        success = (status == GR_SUCCESS);
    }

    FLINT_ASSERT(!success || fmpz_mod_mpoly_factor_matches(A, f, ctx));
    return success;
}


int fmpz_mod_mpoly_factor(
    fmpz_mod_mpoly_factor_t f,
    const fmpz_mod_mpoly_t A,
    const fmpz_mod_mpoly_ctx_t ctx)
{
    return fmpz_mod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_ALL);
}


int fmpz_mod_mpoly_factor_zassenhaus(
    fmpz_mod_mpoly_factor_t f,
    const fmpz_mod_mpoly_t A,
    const fmpz_mod_mpoly_ctx_t ctx)
{
    return fmpz_mod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_ZAS);
}


int fmpz_mod_mpoly_factor_wang(
    fmpz_mod_mpoly_factor_t f,
    const fmpz_mod_mpoly_t A,
    const fmpz_mod_mpoly_ctx_t ctx)
{
    return fmpz_mod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_WANG);
}


int fmpz_mod_mpoly_factor_zippel(
    fmpz_mod_mpoly_factor_t f,
    const fmpz_mod_mpoly_t A,
    const fmpz_mod_mpoly_ctx_t ctx)
{
    return fmpz_mod_mpoly_factor_algo(f, A, ctx, MPOLY_FACTOR_USE_ZIP);
}

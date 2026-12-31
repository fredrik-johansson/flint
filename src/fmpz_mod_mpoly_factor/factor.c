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

/*
    The property "sep" used here is that of the returned factors of
    _nmod_mpoly_factor_separable with sep = 1, namely:
        (1) monic
        (2) primitive wrt each variable
        (3) for all i, derivative(A, gen(i)) = 0, or
                       gcd(A, derivative(A, gen(i))) = 1
        (4) there is at least one i for which derivative(A, gen(i)) != 0

    Input A is sep and compressed.

    return 1 for success, 0 for failure
*/
static int _factor_irred_compressed(
    fmpz_mod_mpolyv_t Af,
    fmpz_mod_mpoly_t A,
    const fmpz_mod_mpoly_ctx_t ctx,
    unsigned int algo)
{
    slong i;
    int success;
    slong nvars = ctx->minfo->nvars;
    flint_bitcnt_t Abits;
    flint_rand_t state;
#if FLINT_WANT_ASSERT
    fmpz_mod_mpoly_t Aorg;
#endif

    FLINT_ASSERT(A->length > 0);
    FLINT_ASSERT(fmpz_is_one(A->coeffs + 0));
    FLINT_ASSERT(ctx->minfo->ord == ORD_LEX);
    FLINT_ASSERT(!fmpz_abs_fits_ui(fmpz_mod_ctx_modulus(ctx->ffinfo)));

    if (A->length < 2)
    {
        FLINT_ASSERT(A->length == 1);
        FLINT_ASSERT(!fmpz_mod_mpoly_is_fmpz(A, ctx));
        fmpz_mod_mpolyv_fit_length(Af, 1, ctx);
        fmpz_mod_mpoly_swap(Af->coeffs + 0, A, ctx);
        Af->length = 1;
        return 1;
    }

    if (A->bits > FLINT_BITS &&
        !fmpz_mod_mpoly_repack_bits_inplace(A, FLINT_BITS, ctx))
    {
        return 0;
    }

#if FLINT_WANT_ASSERT
    fmpz_mod_mpoly_init(Aorg, ctx);
    fmpz_mod_mpoly_set(Aorg, A, ctx);
#endif

    Abits = A->bits;

    flint_rand_init(state);

    if (nvars < 2)
    {
        fmpz_mod_poly_t Au;
        fmpz_mod_poly_factor_t Auf;

        FLINT_ASSERT(nvars == 1);

        fmpz_mod_poly_init(Au, ctx->ffinfo);
        fmpz_mod_poly_factor_init(Auf, ctx->ffinfo);

        FLINT_ASSERT(fmpz_mod_mpoly_is_fmpz_mod_poly(A, 0, ctx));
        success = fmpz_mod_mpoly_get_fmpz_mod_poly(Au, A, 0, ctx);
        FLINT_ASSERT(success);
        fmpz_mod_poly_factor(Auf, Au, ctx->ffinfo);

        fmpz_mod_mpolyv_fit_length(Af, Auf->num, ctx);
        Af->length = Auf->num;
        for (i = 0; i < Auf->num; i++)
        {
            FLINT_ASSERT(Auf->exp[i] == 1);
            _fmpz_mod_mpoly_set_fmpz_mod_poly(Af->coeffs + i, Abits,
                             Auf->poly[i].coeffs, Auf->poly[i].length, 0, ctx);
        }

        fmpz_mod_poly_clear(Au, ctx->ffinfo);
        fmpz_mod_poly_factor_clear(Auf, ctx->ffinfo);

        success = 1;
    }
    else if (nvars == 2)
    {
        fmpz_mod_poly_t c;
        fmpz_mod_bpoly_t Ab;
        fmpz_mod_tpoly_t Abf;

        fmpz_mod_poly_init(c, ctx->ffinfo);
        fmpz_mod_bpoly_init(Ab, ctx->ffinfo);
        fmpz_mod_tpoly_init(Abf, ctx->ffinfo);

        fmpz_mod_mpoly_get_fmpz_mod_bpoly(Ab, A, 0, 1, ctx);
        success = fmpz_mod_bpoly_factor_smprime(c, Abf, Ab, 1, ctx->ffinfo);

        FLINT_ASSERT(!success || fmpz_mod_poly_degree(c, ctx->ffinfo) == 0);

        fmpz_mod_mpolyv_fit_length(Af, Abf->length, ctx);
        Af->length = Abf->length;
        for (i = 0; i < Abf->length; i++)
        {
            fmpz_mod_mpoly_set_fmpz_mod_bpoly(Af->coeffs + i, Abits,
                                                   Abf->coeffs + i, 0, 1, ctx);
            fmpz_mod_mpoly_make_monic(Af->coeffs + i, Af->coeffs + i, ctx);
        }

        fmpz_mod_poly_clear(c, ctx->ffinfo);
        fmpz_mod_bpoly_clear(Ab, ctx->ffinfo);
        fmpz_mod_tpoly_clear(Abf, ctx->ffinfo);
    }
    else
    {
		fmpz_mod_mpoly_t lcA;
        fmpz_mod_mpoly_factor_t lcAf;

        fmpz_mod_mpoly_init(lcA, ctx);
        fmpz_mod_mpoly_factor_init(lcAf, ctx);

        #if FLINT_WANT_ASSERT
        {
            fmpz_mod_mpoly_t g;
            fmpz_mod_mpoly_init(g, ctx);
            fmpz_mod_mpoly_derivative(g, A, 0, ctx);
            FLINT_ASSERT(fmpz_mod_mpoly_gcd(g, g, A, ctx));
            FLINT_ASSERT(fmpz_mod_mpoly_is_one(g, ctx));
            fmpz_mod_mpoly_clear(g, ctx);
        }
        #endif

        success = 0;

        if (!(algo & (MPOLY_FACTOR_USE_WANG | MPOLY_FACTOR_USE_ZIP)))
            goto try_zassenhaus;

        /* TODO lcc_kaltofen */
        _fmpz_mod_mpoly_get_lead0(lcA, A, ctx);
        if (!fmpz_mod_mpoly_factor(lcAf, lcA, ctx))
            goto try_zassenhaus;

        if (!(algo & MPOLY_FACTOR_USE_ZIP))
        {
            if (success == 0)
                success = fmpz_mod_mpoly_factor_irred_smprime_wang(
                                                Af, A, lcAf, lcA, ctx, state);
        }
        else if (!(algo & MPOLY_FACTOR_USE_WANG))
        {
            if (success == 0)
                success = fmpz_mod_mpoly_factor_irred_smprime_zippel(
                                                 Af, A, lcAf, lcA, ctx, state);
        }
        else
        {
            double tdensity = 0;
            fmpz_t x;
            fmpz_init(x);
            fmpz_mod_mpoly_total_degree_fmpz(x, A, ctx);
            if (fmpz_fits_si(x))
            {
                fmpz_bin_uiui(x, fmpz_get_si(x) + nvars, nvars);
                tdensity = A->length/fmpz_get_d(x);
            }
            fmpz_clear(x);

            if (tdensity > 0.005)
            {
                if (success == 0)
                    success = fmpz_mod_mpoly_factor_irred_smprime_wang(
                                                 Af, A, lcAf, lcA, ctx, state);
                if (success == 0)
                    success = fmpz_mod_mpoly_factor_irred_smprime_zippel(
                                                 Af, A, lcAf, lcA, ctx, state);
            }
            else
            {
                if (success == 0)
                    success = fmpz_mod_mpoly_factor_irred_smprime_zippel(
                                                 Af, A, lcAf, lcA, ctx, state);
                if (success == 0)
                    success = fmpz_mod_mpoly_factor_irred_smprime_wang(
                                                 Af, A, lcAf, lcA, ctx, state);
            }
        }

    try_zassenhaus:

        if (algo & MPOLY_FACTOR_USE_ZAS)
        {
            if (success == 0)
    		    success = fmpz_mod_mpoly_factor_irred_smprime_zassenhaus(
                                                            Af, A, ctx, state);
        }

        success = (success > 0);

	    fmpz_mod_mpoly_clear(lcA, ctx);
        fmpz_mod_mpoly_factor_clear(lcAf, ctx);
    }

    flint_rand_clear(state);

#if FLINT_WANT_ASSERT
    if (success)
    {
        fmpz_mod_mpoly_t prod;
        fmpz_mod_mpoly_init(prod, ctx);
        fmpz_mod_mpoly_one(prod, ctx);
        for (i = 0; i < Af->length; i++)
            fmpz_mod_mpoly_mul(prod, prod, Af->coeffs + i, ctx);

        FLINT_ASSERT(fmpz_mod_mpoly_equal(prod, Aorg, ctx));
        fmpz_mod_mpoly_clear(prod, ctx);
    }
    fmpz_mod_mpoly_clear(Aorg, ctx);
#endif

    FLINT_ASSERT(success == 0 || success == 1);
    return success;
}


/* the core of the generic reductions of gr_mpoly: A in two or more
   variables, monic, separable, primitive, every variable used */
static int
_gr_core(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t gctx, void * data)
{
    const fmpz_mod_mpoly_ctx_struct * ctx = (const fmpz_mod_mpoly_ctx_struct *) GR_MPOLY_MCTX(gctx);

    /* two variables: the generic factorization (in three or more, the
       generic one is not yet as fast as the typed one) */
    if (GR_MPOLY_NVARS(gctx) == 2)
        return _gr_mpoly_factor_irred_generic(Af, A, gctx);

    return _factor_irred_compressed((fmpz_mod_mpolyv_struct *) Af,
                (fmpz_mod_mpoly_struct *) A, ctx, *(const unsigned int *) data)
                ? GR_SUCCESS : GR_UNABLE;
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

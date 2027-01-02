/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Kernel methods of the fmpq ring, through fmpz_mpoly on the polynomials
   with denominators cleared. */

#include "fmpz.h"
#include "fmpq.h"
#include "mpoly.h"
#include "fmpz_vec.h"
#include "fmpz_mpoly.h"
#include "fmpz_mpoly_factor.h"
#include "gr_mpoly.h"

#define FCTX(ctx) ((const fmpz_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx))

/* Z = A times the lcm of its denominators */
static void
_fmpz_mpoly_set_gr_fmpq(fmpz_mpoly_t Z, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    const fmpq * Ac = A->coeffs;
    slong i, N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    fmpz_t L, t;

    fmpz_init_set_ui(L, 1);
    fmpz_init(t);

    for (i = 0; i < A->length; i++)
        fmpz_lcm(L, L, fmpq_denref(Ac + i));

    fmpz_mpoly_fit_length_reset_bits(Z, A->length, A->bits, FCTX(ctx));
    for (i = 0; i < A->length; i++)
    {
        fmpz_divexact(t, L, fmpq_denref(Ac + i));
        fmpz_mul(Z->coeffs + i, fmpq_numref(Ac + i), t);
    }
    mpoly_copy_monomials(Z->exps, A->exps, A->length, N);
    _fmpz_mpoly_set_length(Z, A->length, FCTX(ctx));

    fmpz_clear(L);
    fmpz_clear(t);
}

/* G = Z made monic, over the rationals */
static int
_gr_fmpq_mpoly_set_monic_fmpz_mpoly(gr_mpoly_t G, const fmpz_mpoly_t Z, gr_mpoly_ctx_t ctx)
{
    slong i, N = mpoly_words_per_exp(Z->bits, GR_MPOLY_MCTX(ctx));
    fmpq * Gc;

    gr_mpoly_fit_length_reset_bits(G, Z->length, Z->bits, ctx);
    Gc = G->coeffs;
    for (i = 0; i < Z->length; i++)
        fmpq_set_fmpz_frac(Gc + i, Z->coeffs + i, Z->coeffs + 0);
    mpoly_copy_monomials(G->exps, Z->exps, Z->length, N);
    _gr_mpoly_set_length(G, Z->length, ctx);

    return GR_SUCCESS;
}

int
_gr_fmpq_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    fmpz_mpoly_t ZA, ZB, ZG;
    gr_mpoly_t T;
    int status = GR_SUCCESS;

    fmpz_mpoly_init(ZA, FCTX(ctx));
    fmpz_mpoly_init(ZB, FCTX(ctx));
    fmpz_mpoly_init(ZG, FCTX(ctx));
    gr_mpoly_init(T, ctx);

    _fmpz_mpoly_set_gr_fmpq(ZA, A, ctx);
    _fmpz_mpoly_set_gr_fmpq(ZB, B, ctx);

    if (!fmpz_mpoly_gcd(ZG, ZA, ZB, FCTX(ctx)))
        status = GR_UNABLE;
    else
        status |= _gr_fmpq_mpoly_set_monic_fmpz_mpoly(T, ZG, ctx);

    fmpz_mpoly_clear(ZA, FCTX(ctx));
    fmpz_mpoly_clear(ZB, FCTX(ctx));
    fmpz_mpoly_clear(ZG, FCTX(ctx));

    /* the cofactors by exact division, before writing G, which may alias
       A or B */
    if (status == GR_SUCCESS && (Abar != NULL || Bbar != NULL))
    {
        gr_mpoly_t U, V;
        gr_mpoly_init(U, ctx);
        gr_mpoly_init(V, ctx);
        if (T->length == 0)
        {
            status |= gr_mpoly_zero(U, ctx);
            status |= gr_mpoly_zero(V, ctx);
        }
        else
        {
            if (Abar != NULL)
                status |= gr_mpoly_divides(U, A, T, ctx);
            if (Bbar != NULL)
                status |= gr_mpoly_divides(V, B, T, ctx);
        }
        if (status == GR_SUCCESS)
        {
            if (Abar != NULL)
                gr_mpoly_swap(Abar, U, ctx);
            if (Bbar != NULL)
                gr_mpoly_swap(Bbar, V, ctx);
        }
        gr_mpoly_clear(U, ctx);
        gr_mpoly_clear(V, ctx);
    }

    if (status == GR_SUCCESS)
        gr_mpoly_swap(G, T, ctx);

    gr_mpoly_clear(T, ctx);

    return status;
}

/* through fmpz_mpoly_factor (with algo, fmpz_mpoly_factor_wang and the
   others) with the denominators cleared: the factors made monic, and c the
   leading coefficient of A */
int
_gr_fmpq_mpoly_factor_algo(fmpq_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
            const gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)
{
    fmpz_mpoly_t Z;
    fmpz_mpoly_factor_t f;
    slong i;
    int status = GR_SUCCESS;

    fmpz_mpoly_init(Z, FCTX(ctx));
    fmpz_mpoly_factor_init(f, FCTX(ctx));

    _fmpz_mpoly_set_gr_fmpq(Z, A, ctx);

    if (!(algo == MPOLY_FACTOR_USE_WANG ? fmpz_mpoly_factor_wang(f, Z, FCTX(ctx)) :
          algo == MPOLY_FACTOR_USE_ZIP ? fmpz_mpoly_factor_zippel(f, Z, FCTX(ctx)) :
          algo == MPOLY_FACTOR_USE_ZAS ? fmpz_mpoly_factor_zassenhaus(f, Z, FCTX(ctx)) :
                                         fmpz_mpoly_factor(f, Z, FCTX(ctx))))
    {
        status = GR_UNABLE;
    }
    else
    {
        if (A->length == 0)
            fmpq_zero(c);
        else
            fmpq_set(c, (const fmpq *) A->coeffs + 0);

        gr_mpoly_vec_set_length(fac, f->num, ctx);
        fmpz_vec_set_length(exp, f->num);
        for (i = 0; i < f->num; i++)
        {
            status |= _gr_fmpq_mpoly_set_monic_fmpz_mpoly(fac->entries + i, f->poly + i, ctx);
            fmpz_swap(exp->entries + i, f->exp + i);
        }
    }

    fmpz_mpoly_clear(Z, FCTX(ctx));
    fmpz_mpoly_factor_clear(f, FCTX(ctx));

    return status;
}

int
_gr_fmpq_mpoly_factor(fmpq_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
            const gr_mpoly_t A, int FLINT_UNUSED(flags), gr_mpoly_ctx_t ctx)
{
    return _gr_fmpq_mpoly_factor_algo(c, fac, exp, A, MPOLY_FACTOR_USE_ALL, ctx);
}

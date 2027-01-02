/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Kernel methods of the fmpz ring. fmpz_mpoly_ctx_struct is just an
   mpoly_ctx_t, so the context casts directly; the polynomials are
   converted to the fmpz_mpoly layout without copying any data. */

#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "fmpz_mpoly_factor.h"
#include "gr_mpoly.h"

#define FCTX(ctx) ((const fmpz_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx))

typedef void (*_fmpz_mpoly_binary_func)(fmpz_mpoly_t, const fmpz_mpoly_t, const fmpz_mpoly_t, const fmpz_mpoly_ctx_t);
typedef int (*_fmpz_mpoly_binary_func_int)(fmpz_mpoly_t, const fmpz_mpoly_t, const fmpz_mpoly_t, const fmpz_mpoly_ctx_t);

/* whether the storage of A is worth reusing for a result from inputs of
   len terms in all */
static int
_reuse_suits(const gr_mpoly_t A, slong len)
{
    return A->coeffs_alloc <= 64 + 8 * (double) len * len;
}

/* Calls func or ifunc with A, B, C in the fmpz_mpoly layout; returns the
   int result of ifunc, or 1 for func. */
static int
_fmpz_binary(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx,
    _fmpz_mpoly_binary_func func, _fmpz_mpoly_binary_func_int ifunc)
{
    fmpz_mpoly_t T, Bv, Cv;
    int res = 1;

    _gr_mpoly_shallow_to_fmpz_mpoly(Bv, B, ctx);
    _gr_mpoly_shallow_to_fmpz_mpoly(Cv, C, ctx);
    fmpz_mpoly_init(T, FCTX(ctx));

    /* If A is not an input, its storage is reused for the result, unless
       it is much larger than the inputs: the swap clears the coefficients
       past the length of A (the whole allocation: 1 ms per tiny product
       into a destination of 10^6 coefficients) */
    if (A != B && A != C && _reuse_suits(A, B->length + C->length))
        _gr_mpoly_swap_fmpz_mpoly(A, T, ctx);

    /* the same struct for a square, which fmpz_mpoly_mul detects */
    if (func != NULL)
        func(T, Bv, (B == C) ? Bv : Cv, FCTX(ctx));
    else
        res = ifunc(T, Bv, (B == C) ? Bv : Cv, FCTX(ctx));

    _gr_mpoly_swap_fmpz_mpoly(A, T, ctx);
    fmpz_mpoly_clear(T, FCTX(ctx));

    return res;
}

int
_gr_fmpz_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    /* small squares: the generic squaring, without the conversions */
    if (B == C && B->length < 50)
        return gr_mpoly_mul_generic(A, B, C, ctx);

    _fmpz_binary(A, B, C, ctx, fmpz_mpoly_mul, NULL);
    return GR_SUCCESS;
}

/* the typed division for divisors with single-word coefficients, where
   it was 1.1-1.4 times faster than the generic heap division on random
   exact quotients of 20 to 6000 terms; the generic one was 0.86-0.95
   times the time of the typed one with larger coefficients */
int
_gr_fmpz_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    slong bits;

    if (B->length == 0)
        return gr_mpoly_divides_generic(Q, A, B, ctx);

    bits = _fmpz_vec_max_bits((const fmpz *) B->coeffs, B->length);
    if (FLINT_ABS(bits) > SMALL_FMPZ_BITCOUNT_MAX)
        return gr_mpoly_divides_generic(Q, A, B, ctx);

    return _fmpz_binary(Q, A, B, ctx, NULL, fmpz_mpoly_divides) ? GR_SUCCESS : GR_DOMAIN;
}

int
_gr_fmpz_mpoly_pow_ui(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx)
{
    fmpz_mpoly_t T, Bv;
    int res;

    /* the FPS algorithm needs three or more terms to pay off */
    if (B->length <= 2 || k <= 2)
        return gr_mpoly_pow_ui_generic(A, B, k, ctx);

    _gr_mpoly_shallow_to_fmpz_mpoly(Bv, B, ctx);
    fmpz_mpoly_init(T, FCTX(ctx));
    if (A != B && _reuse_suits(A, B->length * (double) k))
        _gr_mpoly_swap_fmpz_mpoly(A, T, ctx);
    res = fmpz_mpoly_pow_ui(T, Bv, k, FCTX(ctx));
    _gr_mpoly_swap_fmpz_mpoly(A, T, ctx);
    fmpz_mpoly_clear(T, FCTX(ctx));

    return res ? GR_SUCCESS : GR_UNABLE;
}

/* the result of an fmpz_mpoly computation into the gr_mpoly A (if not NULL) */
static void
_fmpz_mpoly_move_out(gr_mpoly_t A, fmpz_mpoly_t T, gr_mpoly_ctx_t ctx)
{
    if (A != NULL)
        _gr_mpoly_swap_fmpz_mpoly(A, T, ctx);
    fmpz_mpoly_clear(T, FCTX(ctx));
}

int
_gr_fmpz_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    fmpz_mpoly_t TG, TA, TB, Av, Bv;
    int ok;

    _gr_mpoly_shallow_to_fmpz_mpoly(Av, A, ctx);
    _gr_mpoly_shallow_to_fmpz_mpoly(Bv, B, ctx);
    fmpz_mpoly_init(TG, FCTX(ctx));
    fmpz_mpoly_init(TA, FCTX(ctx));
    fmpz_mpoly_init(TB, FCTX(ctx));

    if (Abar == NULL && Bbar == NULL)
        ok = fmpz_mpoly_gcd(TG, Av, Bv, FCTX(ctx));
    else
        ok = fmpz_mpoly_gcd_cofactors(TG, TA, TB, Av, Bv, FCTX(ctx));

    /* the outputs, which may alias the inputs, are written last */
    if (ok)
    {
        _fmpz_mpoly_move_out(G, TG, ctx);
        _fmpz_mpoly_move_out(Abar, TA, ctx);
        _fmpz_mpoly_move_out(Bbar, TB, ctx);
    }
    else
    {
        fmpz_mpoly_clear(TG, FCTX(ctx));
        fmpz_mpoly_clear(TA, FCTX(ctx));
        fmpz_mpoly_clear(TB, FCTX(ctx));
    }

    return ok ? GR_SUCCESS : GR_UNABLE;
}

/* the typed factorization by the methods of algo (all of them, or one) */
static int
_fmpz_mpoly_factor_by(fmpz_mpoly_factor_t f, const fmpz_mpoly_t A,
                                unsigned int algo, const fmpz_mpoly_ctx_t ctx)
{
    if (algo == MPOLY_FACTOR_USE_WANG)
        return fmpz_mpoly_factor_wang(f, A, ctx);
    if (algo == MPOLY_FACTOR_USE_ZIP)
        return fmpz_mpoly_factor_zippel(f, A, ctx);
    if (algo == MPOLY_FACTOR_USE_ZAS)
        return fmpz_mpoly_factor_zassenhaus(f, A, ctx);
    return fmpz_mpoly_factor(f, A, ctx);
}

/* the factorization of fmpz_mpoly_factor (which runs the generic reductions
   with the typed core), so that gr_mpoly_factor works over Z; with algo,
   that of fmpz_mpoly_factor_wang and the others */
int
_gr_fmpz_mpoly_factor_algo(fmpz_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
            const gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)
{
    fmpz_mpoly_t Av;
    fmpz_mpoly_factor_t f;
    slong i;
    int status = GR_SUCCESS;

    _gr_mpoly_shallow_to_fmpz_mpoly(Av, A, ctx);
    fmpz_mpoly_factor_init(f, FCTX(ctx));

    if (!_fmpz_mpoly_factor_by(f, Av, algo, FCTX(ctx)))
    {
        status = GR_UNABLE;
    }
    else
    {
        fmpz_swap(c, f->constant);
        gr_mpoly_vec_set_length(fac, f->num, ctx);
        fmpz_vec_set_length(exp, f->num);
        for (i = 0; i < f->num; i++)
        {
            _gr_mpoly_swap_fmpz_mpoly(fac->entries + i, f->poly + i, ctx);
            fmpz_swap(exp->entries + i, f->exp + i);
        }
    }

    fmpz_mpoly_factor_clear(f, FCTX(ctx));

    return status;
}

int
_gr_fmpz_mpoly_factor(fmpz_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
            const gr_mpoly_t A, int FLINT_UNUSED(flags), gr_mpoly_ctx_t ctx)
{
    return _gr_fmpz_mpoly_factor_algo(c, fac, exp, A, MPOLY_FACTOR_USE_ALL, ctx);
}

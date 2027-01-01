/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/* R[0] = the ground ring, R[k] a gr_poly or gr_mpoly ring over R[k - 1];
   returns the depth */
static slong
_nested_rings(gr_ctx_struct * R, flint_rand_t state)
{
    slong k, depth = 2 + (n_randint(state, 4) == 0);

    switch (n_randint(state, 4))
    {
        case 0:
            gr_ctx_init_fmpz(R + 0);
            break;
        case 1:
            gr_ctx_init_fmpq(R + 0);
            break;
        case 2:
            gr_ctx_init_nmod(R + 0, n_randtest_prime(state, 0));
            GR_MUST_SUCCEED(gr_ctx_set_is_field(R + 0, T_TRUE));
            break;
        default:
            gr_ctx_init_fq_nmod(R + 0, 5, 2, "a");
    }

    for (k = 1; k <= depth; k++)
    {
        if (n_randint(state, 2))
            gr_ctx_init_gr_poly(R + k, R + k - 1);
        else
            gr_ctx_init_gr_mpoly(R + k, R + k - 1, 1 + n_randint(state, 2),
                                            mpoly_ordering_randtest(state));
    }

    return depth;
}

static void
_nested_rings_clear(gr_ctx_struct * R, slong depth)
{
    slong k;
    for (k = depth; k >= 0; k--)
        gr_ctx_clear(R + k);
}

/* a random element of R through the flat ring */
static void
_rand_nested(gr_ptr x, flint_rand_t state, slong len, ulong deg,
                                gr_ctx_t R, gr_mpoly_ctx_t fctx)
{
    gr_mpoly_t B;
    gr_mpoly_init(B, fctx);
    GR_MUST_SUCCEED(gr_mpoly_randtest_bound(B, state, len, deg, fctx));
    GR_MUST_SUCCEED(_gr_nested_set_flat(x, R, B, fctx));
    gr_mpoly_clear(B, fctx);
}

/* y divides x in R, in the flat ring */
static int
_divides(gr_srcptr x, gr_srcptr y, gr_ctx_t R, gr_mpoly_ctx_t fctx)
{
    gr_mpoly_t X, Y, Q;
    int ok;

    gr_mpoly_init(X, fctx);
    gr_mpoly_init(Y, fctx);
    gr_mpoly_init(Q, fctx);
    GR_MUST_SUCCEED(_gr_nested_get_flat(X, x, R, fctx));
    GR_MUST_SUCCEED(_gr_nested_get_flat(Y, y, R, fctx));
    ok = (Y->length == 0) ? (X->length == 0) :
                (gr_mpoly_divides(Q, X, Y, fctx) == GR_SUCCESS);
    gr_mpoly_clear(X, fctx);
    gr_mpoly_clear(Y, fctx);
    gr_mpoly_clear(Q, fctx);
    return ok;
}

TEST_FUNCTION_START(gr_mpoly_nested, state)
{
    slong iter;

    /* conversions, gcds and factorizations */
    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        gr_ctx_struct R[4];
        gr_ctx_struct * T, * K;
        gr_mpoly_ctx_t fctx;
        gr_mpoly_t B, B2;
        gr_ptr a, b, g, h, t, c, u;
        gr_vec_t fac;
        fmpz_vec_t exp;
        slong depth, i, n, nfac, total;
        int status;

        depth = _nested_rings(R, state);
        T = R + depth;
        n = _gr_ctx_nested_poly_nvars(&K, T);
        gr_mpoly_ctx_init(fctx, K, n, ORD_LEX);

        gr_mpoly_init(B, fctx);
        gr_mpoly_init(B2, fctx);
        a = gr_heap_init(T);
        b = gr_heap_init(T);
        g = gr_heap_init(T);
        h = gr_heap_init(T);
        t = gr_heap_init(T);
        c = gr_heap_init(T);
        u = gr_heap_init(T);
        gr_vec_init(fac, 0, T);
        fmpz_vec_init(exp, 0);

        /* the conversions are inverse */
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(B, state, n_randint(state, 20), 4, fctx));
        GR_MUST_SUCCEED(_gr_nested_set_flat(a, T, B, fctx));
        GR_MUST_SUCCEED(_gr_nested_get_flat(B2, a, T, fctx));
        if (gr_mpoly_equal(B, B2, fctx) != T_TRUE || (gr_is_zero(a, T) == T_TRUE) != (B->length == 0))
        {
            flint_printf("FAIL: conversions\n");
            gr_ctx_println(T);
            flint_abort();
        }

        /* gcd(a g, b g) = g up to a unit, canonical */
        _rand_nested(a, state, 1 + n_randint(state, 6), 3, T, fctx);
        _rand_nested(b, state, 1 + n_randint(state, 6), 3, T, fctx);
        _rand_nested(g, state, 1 + n_randint(state, 6), 3, T, fctx);
        GR_MUST_SUCCEED(gr_mul(a, a, g, T));
        GR_MUST_SUCCEED(gr_mul(b, b, g, T));
        status = gr_gcd(h, a, b, T);
        if (status != GR_SUCCESS)
        {
            flint_printf("FAIL: gcd status %d\n", status);
            gr_ctx_println(T);
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_canonical_associate(t, u, h, T));
        if (gr_equal(t, h, T) != T_TRUE || !_divides(h, g, T, fctx) ||
            !_divides(a, h, T, fctx) || !_divides(b, h, T, fctx))
        {
            flint_printf("FAIL: gcd\n");
            gr_ctx_println(T);
            flint_printf("a = "); gr_println(a, T);
            flint_printf("b = "); gr_println(b, T);
            flint_printf("g = "); gr_println(g, T);
            flint_printf("h = "); gr_println(h, T);
            flint_abort();
        }

        /* cofactors, over a gr_mpoly ring */
        if (T->which_ring == GR_CTX_GR_MPOLY)
        {
            GR_MUST_SUCCEED(gr_mpoly_gcd_cofactors(h, t, u, a, b, T));
            GR_MUST_SUCCEED(gr_mul(t, t, h, T));
            GR_MUST_SUCCEED(gr_mul(u, u, h, T));
            if (gr_equal(t, a, T) != T_TRUE || gr_equal(u, b, T) != T_TRUE)
            {
                flint_printf("FAIL: gcd cofactors\n");
                gr_ctx_println(T);
                flint_abort();
            }
        }

        /* a = product of random powers, factored */
        nfac = n_randint(state, 4);
        GR_MUST_SUCCEED(gr_one(a, T));
        if (n_randint(state, 2))
        {
            GR_MUST_SUCCEED(gr_set_si(a, 1 + n_randint(state, 5), T));
            GR_MUST_SUCCEED(gr_neg(a, a, T));
        }
        for (i = 0; i < nfac; i++)
        {
            _rand_nested(b, state, 2 + n_randint(state, 4), 3, T, fctx);
            if (gr_is_zero(b, T) == T_TRUE)
                continue;
            GR_MUST_SUCCEED(gr_pow_ui(b, b, 1 + n_randint(state, 2), T));
            GR_MUST_SUCCEED(gr_mul(a, a, b, T));
        }

        if (gr_is_zero(a, T) == T_TRUE)
            GR_MUST_SUCCEED(gr_one(a, T));

        status = gr_factor(c, fac, exp, a, 0, T);
        if (status != GR_SUCCESS)
        {
            flint_printf("FAIL: factor status %d\n", status);
            gr_ctx_println(T);
            flint_printf("a = "); gr_println(a, T);
            flint_abort();
        }

        /* the product, canonical factors, as many as in the flat ring */
        GR_MUST_SUCCEED(gr_set(t, c, T));
        for (i = 0; i < fac->length; i++)
        {
            gr_srcptr f = gr_vec_entry_srcptr(fac, i, T);
            GR_MUST_SUCCEED(gr_canonical_associate(h, u, f, T));
            if (gr_equal(h, f, T) != T_TRUE || gr_is_one(f, T) == T_TRUE)
            {
                flint_printf("FAIL: factor not canonical\n");
                gr_ctx_println(T);
                flint_printf("f = "); gr_println(f, T);
                flint_abort();
            }
            GR_MUST_SUCCEED(gr_pow_fmpz(h, f, exp->entries + i, T));
            GR_MUST_SUCCEED(gr_mul(t, t, h, T));
        }
        if (gr_equal(t, a, T) != T_TRUE)
        {
            flint_printf("FAIL: factor product\n");
            gr_ctx_println(T);
            flint_printf("a = "); gr_println(a, T);
            flint_printf("c = "); gr_println(c, T);
            for (i = 0; i < fac->length; i++)
            {
                gr_print(gr_vec_entry_srcptr(fac, i, T), T);
                flint_printf(" ^ "); fmpz_print(exp->entries + i); flint_printf("\n");
            }
            flint_abort();
        }

        {
            gr_mpoly_vec_t ffac;
            fmpz_vec_t fexp;
            gr_ptr fc = gr_heap_init(K);
            gr_mpoly_vec_init(ffac, 0, fctx);
            fmpz_vec_init(fexp, 0);
            GR_MUST_SUCCEED(_gr_nested_get_flat(B, a, T, fctx));
            GR_MUST_SUCCEED(gr_mpoly_factor(fc, ffac, fexp, B, 0, fctx));
            for (total = 0, i = 0; i < fexp->length; i++)
                total += fmpz_get_si(fexp->entries + i);
            for (i = 0; i < exp->length; i++)
                total -= fmpz_get_si(exp->entries + i);
            if (total != 0 || ffac->length != fac->length)
            {
                flint_printf("FAIL: number of factors\n");
                gr_ctx_println(T);
                flint_abort();
            }
            gr_heap_clear(fc, K);
            gr_mpoly_vec_clear(ffac, fctx);
            fmpz_vec_clear(fexp);
        }

        gr_vec_clear(fac, T);
        fmpz_vec_clear(exp);
        gr_heap_clear(a, T);
        gr_heap_clear(b, T);
        gr_heap_clear(g, T);
        gr_heap_clear(h, T);
        gr_heap_clear(t, T);
        gr_heap_clear(c, T);
        gr_heap_clear(u, T);
        gr_mpoly_clear(B, fctx);
        gr_mpoly_clear(B2, fctx);
        gr_mpoly_ctx_clear(fctx);
        _nested_rings_clear(R, depth);
    }

    TEST_FUNCTION_END(state);
}

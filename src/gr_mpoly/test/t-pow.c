/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "nmod.h"
#include "gr_mpoly.h"

static int
_char_2(gr_ctx_t cctx)
{
    fmpz_t p;
    int res;

    if (cctx->which_ring == GR_CTX_NMOD)
        return NMOD_CTX(cctx).n == 2;

    fmpz_init(p);
    res = (gr_ctx_fq_prime(p, cctx) == GR_SUCCESS && fmpz_equal_ui(p, 2));
    fmpz_clear(p);
    return res;
}

/* B^k against repeated multiplication, B^(k+m) = B^k B^m (which takes the
   characteristic-p splitting for k + m >= p in small prime fields), the
   generic version against the method, pow_fmpz against pow_ui, and
   aliasing. */
TEST_FUNCTION_START(gr_mpoly_pow, state)
{
    slong iter, tested = 0, tested_char = 0, tested_huge = 0;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, D;
        ulong k, m, j;
        fmpz_t kk;
        int status = GR_SUCCESS;

        switch (n_randint(state, 6))
        {
            case 3:
                /* composite moduli, whose rings may report the modulus
                   as the characteristic */
                if (n_randint(state, 2))
                    GR_MUST_SUCCEED(gr_ctx_init_nmod8(cctx, 4 + 2 * n_randint(state, 4)));
                else
                    GR_MUST_SUCCEED(gr_ctx_init_nmod32(cctx, 4 + 2 * n_randint(state, 4)));
                break;
            case 0:
                gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0) % 16 + 2);
                if (gr_ctx_is_field(cctx) != T_TRUE)
                {
                    gr_ctx_clear(cctx);
                    gr_ctx_init_nmod(cctx, 3);
                }
                break;
            case 1:
                gr_ctx_init_fq_nmod(cctx, 2 + 3 * n_randint(state, 2), 1 + n_randint(state, 3), "a");
                break;
            case 2:
                gr_ctx_init_nmod(cctx, 2);
                break;
            default:
                gr_ctx_init_random(cctx, state);
        }

        gr_mpoly_ctx_init_rand(ctx, state, cctx, 4);
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx);
        gr_mpoly_init(C, ctx); gr_mpoly_init(D, ctx);
        fmpz_init(kk);

        status |= gr_mpoly_randtest_bits(B, state, 1 + n_randint(state, 5), 1 + n_randint(state, 6), ctx);
        k = n_randint(state, 9);
        m = n_randint(state, 9);

        /* B^k by repeated multiplication */
        status |= gr_mpoly_pow_ui(A, B, k, ctx);
        if (status == GR_SUCCESS)
            gr_mpoly_assert_canonical(A, ctx);
        status |= gr_mpoly_one(C, ctx);
        for (j = 0; j < k; j++)
            status |= gr_mpoly_mul(C, C, B, ctx);
        if (status == GR_SUCCESS && gr_mpoly_equal(A, C, ctx) == T_FALSE)
        {
            flint_printf("FAIL: pow_ui against products\n");
            gr_ctx_println(ctx);
            flint_printf("k = %wu\n", k);
            flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("C = "); gr_mpoly_print_pretty(C, ctx); flint_printf("\n");
            flint_abort();
        }

        /* the generic version */
        status |= gr_mpoly_pow_ui_generic(D, B, k, ctx);
        if (status == GR_SUCCESS && gr_mpoly_equal(A, D, ctx) == T_FALSE)
        {
            flint_printf("FAIL: pow_ui_generic\n");
            flint_abort();
        }

        /* B^(k+m) = B^k B^m; for small primes p this exercises the
           splitting into powers of p */
        status |= gr_mpoly_pow_ui(D, B, m, ctx);
        status |= gr_mpoly_mul(C, A, D, ctx);
        status |= gr_mpoly_pow_ui(D, B, k + m, ctx);
        if (status == GR_SUCCESS)
            gr_mpoly_assert_canonical(D, ctx);
        if (status == GR_SUCCESS && gr_mpoly_equal(C, D, ctx) == T_FALSE)
        {
            flint_printf("FAIL: B^(k+m) = B^k B^m\n");
            gr_ctx_println(ctx);
            flint_printf("k = %wu, m = %wu\n", k, m);
            flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
            flint_printf("C = "); gr_mpoly_print_pretty(C, ctx); flint_printf("\n");
            flint_printf("D = "); gr_mpoly_print_pretty(D, ctx); flint_printf("\n");
            flint_abort();
        }
        tested_char += (status == GR_SUCCESS && B->length > 1 && k + m >= 2 &&
            (cctx->which_ring == GR_CTX_NMOD || cctx->which_ring == GR_CTX_FQ_NMOD));

        /* pow_fmpz, and aliasing */
        fmpz_set_ui(kk, k);
        status |= gr_mpoly_pow_fmpz(C, B, kk, ctx);
        status |= gr_mpoly_set(D, B, ctx);
        status |= gr_mpoly_pow_ui(D, D, k, ctx);
        if (status == GR_SUCCESS && (gr_mpoly_equal(C, A, ctx) == T_FALSE || gr_mpoly_equal(D, A, ctx) == T_FALSE))
        {
            flint_printf("FAIL: pow_fmpz or aliasing\n");
            flint_abort();
        }

        /* huge exponents: only monomials (and zero), with coefficients in a
           finite ring, where their powers stay small */
        fmpz_set_ui(kk, 1);
        fmpz_mul_2exp(kk, kk, 70 + n_randint(state, 50));
        if (B->length <= 1)
        {
            if (gr_ctx_is_finite(cctx) == T_TRUE)
                status |= gr_mpoly_pow_fmpz(C, B, kk, ctx);
            else
                status = GR_UNABLE;

            if (status == GR_SUCCESS)
            {
                gr_mpoly_assert_canonical(C, ctx);
                /* C^2 = B^(2 kk) */
                status |= gr_mpoly_mul(D, C, C, ctx);
                fmpz_mul_2exp(kk, kk, 1);
                status |= gr_mpoly_pow_fmpz(C, B, kk, ctx);
                if (status == GR_SUCCESS && gr_mpoly_equal(C, D, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: huge power of a monomial\n");
                    gr_ctx_println(ctx);
                    flint_abort();
                }
            }
        }
        else if (B->length == 2 && _char_2(cctx) && gr_mpoly_pow_fmpz(C, B, kk, ctx) == GR_SUCCESS)
        {
            /* characteristic 2 (2 | kk): a binomial to a power of two is
               the sum of the powers of its terms; check C^2 = B^(2 kk) */
            gr_mpoly_assert_canonical(C, ctx);
            status |= gr_mpoly_mul(D, C, C, ctx);
            fmpz_mul_2exp(kk, kk, 1);
            status |= gr_mpoly_pow_fmpz(C, B, kk, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(C, D, ctx) == T_FALSE)
            {
                flint_printf("FAIL: huge power of a binomial in characteristic p\n");
                gr_ctx_println(ctx);
                flint_abort();
            }
            tested_huge += (status == GR_SUCCESS);
        }

        tested += (status == GR_SUCCESS && B->length > 1 && k > 2);

        fmpz_clear(kk);
        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(C, ctx); gr_mpoly_clear(D, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* huge powers of binomials in characteristic 2, independently of the
       multiplier (rare in the loop above) */
    for (iter = 0; iter < 10; iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t B, C, D;
        fmpz_t kk;
        int status = GR_SUCCESS;

        if (iter % 2)
            gr_ctx_init_nmod(cctx, 2);
        else
            gr_ctx_init_fq_nmod(cctx, 2, 2 + n_randint(state, 3), "a");
        gr_mpoly_ctx_init(ctx, cctx, 1 + n_randint(state, 4), (ordering_t) n_randint(state, 3));
        gr_mpoly_init(B, ctx); gr_mpoly_init(C, ctx); gr_mpoly_init(D, ctx);
        fmpz_init(kk);

        do {
            status = gr_mpoly_randtest_bits(B, state, 2, 2 + n_randint(state, 5), ctx);
        } while (status != GR_SUCCESS || B->length != 2);

        fmpz_one(kk);
        fmpz_mul_2exp(kk, kk, 70 + n_randint(state, 50));
        status = gr_mpoly_pow_fmpz(C, B, kk, ctx);
        if (status == GR_SUCCESS)
        {
            gr_mpoly_assert_canonical(C, ctx);
            status |= gr_mpoly_mul(D, C, C, ctx);
            fmpz_mul_2exp(kk, kk, 1);
            status |= gr_mpoly_pow_fmpz(C, B, kk, ctx);
        }
        if (status != GR_SUCCESS || gr_mpoly_equal(C, D, ctx) != T_TRUE)
        {
            flint_printf("FAIL: huge power of a binomial in characteristic 2\n");
            gr_ctx_println(ctx);
            flint_abort();
        }

        fmpz_clear(kk);
        gr_mpoly_clear(B, ctx); gr_mpoly_clear(C, ctx); gr_mpoly_clear(D, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    if (tested < 20 * flint_test_multiplier() || tested_char < 10 * flint_test_multiplier())
    {
        flint_printf("FAIL: only %wd and %wd nontrivial cases (%wd huge)\n", tested, tested_char, tested_huge);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}

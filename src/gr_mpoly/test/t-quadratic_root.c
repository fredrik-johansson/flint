/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr_mpoly.h"

/* Q^2 + A Q = B with B made from a random Q: a solution must be found
   (unless GR_UNABLE over rings without the needed coefficient methods) and
   be right; for arbitrary B, a solution found must be right */
TEST_FUNCTION_START(gr_mpoly_quadratic_root, state)
{
    slong iter;

    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, Q, R, T;
        slong len;
        flint_bitcnt_t ebits;
        int status, exact = 1, which = n_randint(state, 4);

        if (which == 0)
        {
            gr_ctx_init_fmpq(cctx);
        }
        else if (which == 1)
        {
            gr_ctx_init_fq_nmod(cctx, 2, 1 + n_randint(state, 6), NULL);
        }
        else
        {
            gr_ctx_init_random_finite_field(cctx, state);
            exact = 0;
        }

        gr_mpoly_ctx_init_rand(ctx, state, cctx, 5);
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(B, ctx);
        gr_mpoly_init(Q, ctx);
        gr_mpoly_init(R, ctx);
        gr_mpoly_init(T, ctx);

        len = 1 + n_randint(state, 12);
        ebits = 1 + n_randint(state, n_randint(state, 8) == 0 ? 100 : 6);

        status = gr_mpoly_randtest_bits(A, state, len, ebits, ctx);
        status |= gr_mpoly_randtest_bits(Q, state, len, ebits, ctx);
        status |= gr_mpoly_mul(B, Q, Q, ctx);
        status |= gr_mpoly_mul(T, A, Q, ctx);
        status |= gr_mpoly_add(B, B, T, ctx);

        if (status == GR_SUCCESS)
        {
            if (n_randint(state, 2))
            {
                status = gr_mpoly_quadratic_root(R, A, B, ctx);
            }
            else
            {
                status = gr_mpoly_set(R, B, ctx);
                status |= gr_mpoly_quadratic_root(R, A, R, ctx);
            }

            if ((exact && status != GR_SUCCESS) || status == GR_DOMAIN)
            {
                flint_printf("FAIL: no solution found, status %d\n", status);
                gr_ctx_println(cctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("Q = "); gr_mpoly_print_pretty(Q, ctx); flint_printf("\n");
                fflush(stdout);
                flint_abort();
            }

            if (status == GR_SUCCESS)
            {
                gr_mpoly_assert_canonical(R, ctx);
                status = gr_mpoly_mul(T, R, R, ctx);
                status |= gr_mpoly_mul(Q, A, R, ctx);
                status |= gr_mpoly_add(T, T, Q, ctx);
                if (status == GR_SUCCESS && gr_mpoly_equal(T, B, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: wrong solution\n");
                    gr_ctx_println(cctx);
                    fflush(stdout);
                    flint_abort();
                }
            }
        }

        /* arbitrary right-hand side */
        status = gr_mpoly_randtest_bits(B, state, len, ebits, ctx);
        if (status == GR_SUCCESS && gr_mpoly_quadratic_root(R, A, B, ctx) == GR_SUCCESS)
        {
            status = gr_mpoly_mul(T, R, R, ctx);
            status |= gr_mpoly_mul(Q, A, R, ctx);
            status |= gr_mpoly_add(T, T, Q, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(T, B, ctx) == T_FALSE)
            {
                flint_printf("FAIL: wrong solution (arbitrary B)\n");
                gr_ctx_println(cctx);
                fflush(stdout);
                flint_abort();
            }
        }

        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(Q, ctx);
        gr_mpoly_clear(R, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

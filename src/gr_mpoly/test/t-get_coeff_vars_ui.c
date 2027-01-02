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

/* A is the sum of C_e x^e over the exponents e of the chosen variables
   that occur in A, where C_e is the coefficient of x^e; in place too */
TEST_FUNCTION_START(gr_mpoly_get_coeff_vars_ui, state)
{
    slong iter;

    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, C, S, M, T;
        slong i, j, nvars, num, vars[8];
        ulong * texp, exps[8];
        int status = GR_SUCCESS;

        gr_ctx_init_random(cctx, state);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, 5);
        nvars = GR_MPOLY_NVARS(ctx);

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(C, ctx);
        gr_mpoly_init(S, ctx);
        gr_mpoly_init(M, ctx);
        gr_mpoly_init(T, ctx);
        texp = flint_malloc((nvars + 1) * sizeof(ulong));

        /* distinct variables in random order */
        num = n_randint(state, nvars + 1);
        for (i = 0; i < nvars; i++)
            vars[i] = i;
        for (i = nvars - 1; i > 0; i--)
        {
            j = n_randint(state, i + 1);
            FLINT_SWAP(slong, vars[i], vars[j]);
        }

        status |= gr_mpoly_randtest_bits(A, state, n_randint(state, 30),
                    1 + n_randint(state, n_randint(state, 6) == 0 ? 100 : 8), ctx);
        status |= gr_mpoly_randtest_bits(C, state, 5, 4, ctx);    /* garbage */

        if (status != GR_SUCCESS || A->bits > FLINT_BITS)
            goto cleanup;

        /* sum over the exponent tuples of the terms of A */
        status |= gr_mpoly_zero(S, ctx);
        for (i = 0; i < A->length && status == GR_SUCCESS; i++)
        {
            gr_mpoly_get_term_exp_ui(texp, A, i, ctx);
            for (j = 0; j < num; j++)
                exps[j] = texp[vars[j]];

            /* once per tuple: skip if an earlier term has it */
            for (j = 0; j < i; j++)
            {
                slong k;
                gr_mpoly_get_term_exp_ui(texp, A, j, ctx);
                for (k = 0; k < num; k++)
                    if (texp[vars[k]] != exps[k])
                        break;
                if (k == num)
                    break;
            }
            if (j < i)
                continue;

            status |= gr_mpoly_get_coeff_vars_ui(C, A, vars, exps, num, ctx);
            gr_mpoly_assert_canonical(C, ctx);

            for (j = 0; j < nvars; j++)
                texp[j] = 0;
            for (j = 0; j < num; j++)
                texp[vars[j]] = exps[j];
            status |= gr_mpoly_zero(M, ctx);
            {
                /* (on the heap: this is in a loop) */
                gr_ptr c = gr_heap_init(cctx);
                status |= gr_one(c, cctx);
                status |= gr_mpoly_set_coeff_scalar_ui(M, c, texp, ctx);
                gr_heap_clear(c, cctx);
            }
            status |= gr_mpoly_mul(T, C, M, ctx);
            status |= gr_mpoly_add(S, S, T, ctx);
        }

        if (status == GR_SUCCESS && gr_mpoly_equal(S, A, ctx) == T_FALSE)
        {
            flint_printf("FAIL: sum of the coefficients\n");
            gr_ctx_println(cctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("S = "); gr_mpoly_print_pretty(S, ctx); flint_printf("\n");
            flint_abort();
        }

        /* in place, and an exponent too large gives zero */
        if (num > 0)
        {
            for (j = 0; j < num; j++)
                exps[j] = n_randint(state, 4);
            status = gr_mpoly_get_coeff_vars_ui(C, A, vars, exps, num, ctx);
            status |= gr_mpoly_set(T, A, ctx);
            status |= gr_mpoly_get_coeff_vars_ui(T, T, vars, exps, num, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(C, T, ctx) == T_FALSE)
            {
                flint_printf("FAIL: aliasing\n");
                flint_abort();
            }

            exps[0] = -UWORD(1);
            status = gr_mpoly_get_coeff_vars_ui(C, A, vars, exps, num, ctx);
            if (status == GR_SUCCESS && gr_mpoly_is_zero(C, ctx) == T_FALSE)
            {
                flint_printf("FAIL: large exponent\n");
                flint_abort();
            }

            vars[0] = nvars;
            if (gr_mpoly_get_coeff_vars_ui(C, A, vars, exps, num, ctx) != GR_DOMAIN)
            {
                flint_printf("FAIL: variable out of range\n");
                flint_abort();
            }
        }

cleanup:
        flint_free(texp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(S, ctx);
        gr_mpoly_clear(M, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

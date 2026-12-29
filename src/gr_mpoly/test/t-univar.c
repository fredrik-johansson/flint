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
#include "mpoly.h"
#include "gr_mpoly.h"

TEST_FUNCTION_START(gr_mpoly_univar, state)
{
    slong iter, tested = 0;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t f, g, c;
        gr_mpoly_univar_t U;
        slong var, nvars, i;
        flint_bitcnt_t ebits;
        int status = GR_SUCCESS;

        gr_ctx_init_random(cctx, state);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, 5);
        nvars = GR_MPOLY_NVARS(ctx);

        gr_mpoly_init(f, ctx);
        gr_mpoly_init(g, ctx);
        gr_mpoly_init(c, ctx);
        gr_mpoly_univar_init(U, ctx);

        if (nvars == 0)
            goto cleanup;

        var = n_randint(state, nvars);
        ebits = n_randint(state, 6) ? 1 + n_randint(state, 10) : 1 + n_randint(state, 200);
        status |= gr_mpoly_randtest_bits(f, state, n_randint(state, 40), ebits, ctx);

        /* to and from univariate form is the identity */
        status |= gr_mpoly_to_univar(U, f, var, ctx);
        if (status == GR_SUCCESS)
        {
            if (gr_mpoly_univar_is_canonical(U, ctx) == T_FALSE)
            {
                flint_printf("FAIL: to_univar not canonical\n");
                flint_abort();
            }

            /* the coefficients do not depend on var */
            for (i = 0; i < U->length; i++)
            {
                slong * degs = flint_malloc(sizeof(slong) * nvars);
                if (U->coeffs[i].bits <= FLINT_BITS)
                {
                    mpoly_degrees_si(degs, U->coeffs[i].exps, U->coeffs[i].length,
                                                U->coeffs[i].bits, GR_MPOLY_MCTX(ctx));
                    if (degs[var] > 0)
                    {
                        flint_printf("FAIL: coefficient depends on var\n");
                        flint_abort();
                    }
                }
                flint_free(degs);
            }

            status |= gr_mpoly_from_univar(g, U, var, ctx);
            if (status == GR_SUCCESS)
            {
                tested += (U->length > 1);
                gr_mpoly_assert_canonical(g, ctx);
                if (gr_mpoly_equal(f, g, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: from_univar(to_univar(f)) != f\n");
                    gr_ctx_println(ctx);
                    flint_printf("f = "); gr_mpoly_print_pretty(f, ctx); flint_printf("\n");
                    flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        /* setting coefficients: insert, overwrite and remove */
        if (status == GR_SUCCESS && U->length > 0)
        {
            ulong e = n_randint(state, 5);
            slong len0 = U->length;

            status |= gr_mpoly_set(c, U->coeffs + U->length - 1, ctx);
            status |= gr_mpoly_univar_set_coeff_ui(U, e, c, ctx);
            if (status == GR_SUCCESS && gr_mpoly_univar_is_canonical(U, ctx) == T_FALSE)
            {
                flint_printf("FAIL: set_coeff_ui not canonical\n");
                flint_abort();
            }

            status |= gr_mpoly_zero(c, ctx);
            status |= gr_mpoly_univar_set_coeff_ui(U, e, c, ctx);
            if (status == GR_SUCCESS)
            {
                if (gr_mpoly_univar_is_canonical(U, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: set_coeff_ui zero not canonical\n");
                    flint_abort();
                }
                for (i = 0; i < U->length; i++)
                    if (fmpz_equal_ui(U->exps + i, e))
                    {
                        flint_printf("FAIL: zero coefficient kept\n");
                        flint_abort();
                    }
                if (U->length > len0)
                {
                    flint_printf("FAIL: length grew\n");
                    flint_abort();
                }
            }
        }

cleanup:
        gr_mpoly_univar_clear(U, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(g, ctx);
        gr_mpoly_clear(c, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    if (tested < 30 * flint_test_multiplier())
    {
        flint_printf("FAIL: only %wd nontrivial cases\n", tested);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}

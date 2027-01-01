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

/* the product rule D(f g) = D(f) g + f D(g), in rings of all kinds
   (Z/nZ with n composite, fields of small characteristic, long inputs
   beyond the length where the characteristic is queried), in place too */
TEST_FUNCTION_START(gr_mpoly_derivative, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t f, g, h, fp, gp, hp, t;
        slong var, nvars;
        flint_bitcnt_t ebits;
        int status = GR_SUCCESS, which = n_randint(state, 3);

        if (which == 0)
            gr_ctx_init_nmod(cctx, 2 + n_randint(state, 30));
        else if (which == 1)
            gr_ctx_init_random_finite_field(cctx, state);
        else
            gr_ctx_init_random(cctx, state);

        gr_mpoly_ctx_init_rand(ctx, state, cctx, 4);
        nvars = GR_MPOLY_NVARS(ctx);

        gr_mpoly_init(f, ctx);
        gr_mpoly_init(g, ctx);
        gr_mpoly_init(h, ctx);
        gr_mpoly_init(fp, ctx);
        gr_mpoly_init(gp, ctx);
        gr_mpoly_init(hp, ctx);
        gr_mpoly_init(t, ctx);

        if (nvars == 0 || gr_ctx_is_commutative_ring(cctx) != T_TRUE)
            goto cleanup;

        var = n_randint(state, nvars);
        ebits = 1 + n_randint(state, n_randint(state, 5) == 0 ? 100 : 6);
        status |= gr_mpoly_randtest_bits(f, state, n_randint(state, 40), ebits, ctx);
        status |= gr_mpoly_randtest_bits(g, state, n_randint(state, 20), ebits, ctx);
        status |= gr_mpoly_mul(h, f, g, ctx);

        status |= gr_mpoly_derivative(fp, f, var, ctx);
        status |= gr_mpoly_set(gp, g, ctx);
        status |= gr_mpoly_derivative(gp, gp, var, ctx);
        status |= gr_mpoly_derivative(hp, h, var, ctx);

        if (status == GR_SUCCESS)
        {
            gr_mpoly_assert_canonical(fp, ctx);
            gr_mpoly_assert_canonical(gp, ctx);
            gr_mpoly_assert_canonical(hp, ctx);

            status |= gr_mpoly_mul(t, fp, g, ctx);
            status |= gr_mpoly_mul(fp, f, gp, ctx);
            status |= gr_mpoly_add(t, t, fp, ctx);

            if (status == GR_SUCCESS && gr_mpoly_equal(t, hp, ctx) == T_FALSE)
            {
                flint_printf("FAIL: product rule\n");
                gr_ctx_println(cctx);
                flint_printf("var = %wd\n", var);
                flint_printf("f = "); gr_mpoly_print_pretty(f, ctx); flint_printf("\n");
                flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
                flint_printf("hp = "); gr_mpoly_print_pretty(hp, ctx); flint_printf("\n");
                flint_printf("t = "); gr_mpoly_print_pretty(t, ctx); flint_printf("\n");
                flint_abort();
            }
        }

cleanup:
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(g, ctx);
        gr_mpoly_clear(h, ctx);
        gr_mpoly_clear(fp, ctx);
        gr_mpoly_clear(gp, ctx);
        gr_mpoly_clear(hp, ctx);
        gr_mpoly_clear(t, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

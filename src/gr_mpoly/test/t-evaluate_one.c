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

/* Evaluation at x_var = c is a ring homomorphism, and works in place. */
TEST_FUNCTION_START(gr_mpoly_evaluate_one, state)
{
    slong iter, tested = 0;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t f, g, h, ef, eg, eh, t;
        gr_ptr c;
        slong var;
        flint_bitcnt_t ebits;
        int status = GR_SUCCESS;

        gr_ctx_init_random(cctx, state);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, 4);

        gr_mpoly_init(f, ctx); gr_mpoly_init(g, ctx); gr_mpoly_init(h, ctx);
        gr_mpoly_init(ef, ctx); gr_mpoly_init(eg, ctx); gr_mpoly_init(eh, ctx);
        gr_mpoly_init(t, ctx);
        c = gr_heap_init(cctx);

        if (GR_MPOLY_NVARS(ctx) == 0 || gr_ctx_is_commutative_ring(cctx) != T_TRUE)
            goto cleanup;

        var = n_randint(state, GR_MPOLY_NVARS(ctx));
        /* exponents beyond one word, and beyond the table of powers */
        ebits = n_randint(state, 5) ? 1 + n_randint(state, 8) : 1 + n_randint(state, 100);
        status |= gr_mpoly_randtest_bits(f, state, n_randint(state, 20), ebits, ctx);
        status |= gr_mpoly_randtest_bits(g, state, n_randint(state, 20), ebits, ctx);
        status |= gr_randtest_small(c, state, cctx);
        /* large powers of anything else would not fit in memory */
        if (n_randint(state, 4) == 0 || (ebits > 8 && gr_ctx_is_finite(cctx) != T_TRUE))
            status |= gr_set_si(c, n_randint(state, 3) - 1, cctx);
        /* (a failed step may have left c large) */
        if (status != GR_SUCCESS)
            goto cleanup;

        status |= gr_mpoly_mul(h, f, g, ctx);
        status |= gr_mpoly_evaluate_one(ef, f, var, c, ctx);
        status |= gr_mpoly_evaluate_one(eg, g, var, c, ctx);
        status |= gr_mpoly_evaluate_one(eh, h, var, c, ctx);

        if (status == GR_SUCCESS)
        {
            gr_mpoly_assert_canonical(ef, ctx);
            gr_mpoly_assert_canonical(eh, ctx);
            status |= gr_mpoly_mul(t, ef, eg, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(t, eh, ctx) == T_FALSE)
            {
                flint_printf("FAIL: eval(f*g) != eval(f)*eval(g)\n");
                gr_ctx_println(ctx);
                flint_printf("f = "); gr_mpoly_print_pretty(f, ctx); flint_printf("\n");
                flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
                flint_printf("c = "); gr_println(c, cctx);
                flint_abort();
            }

            status |= gr_mpoly_add(h, f, g, ctx);
            status |= gr_mpoly_evaluate_one(eh, h, var, c, ctx);
            status |= gr_mpoly_add(t, ef, eg, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(t, eh, ctx) == T_FALSE)
            {
                flint_printf("FAIL: eval(f+g) != eval(f)+eval(g)\n");
                flint_abort();
            }

            /* aliasing */
            status |= gr_mpoly_set(t, f, ctx);
            status |= gr_mpoly_evaluate_one(t, t, var, c, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(t, ef, ctx) == T_FALSE)
            {
                flint_printf("FAIL: aliasing\n");
                flint_abort();
            }

            tested += (status == GR_SUCCESS && f->length > 1);
        }

cleanup:
        gr_mpoly_clear(f, ctx); gr_mpoly_clear(g, ctx); gr_mpoly_clear(h, ctx);
        gr_mpoly_clear(ef, ctx); gr_mpoly_clear(eg, ctx); gr_mpoly_clear(eh, ctx);
        gr_mpoly_clear(t, ctx);
        gr_heap_clear(c, cctx);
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

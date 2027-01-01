/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr_vec.h"
#include "gr_mpoly.h"

/* Evaluation at a point agrees with evaluating one variable at a time, and
   is a ring homomorphism. The lengths and degrees cover the paths: few
   terms, one variable (dense and sparse), tables and binary powers, and
   exponents beyond one word. */
TEST_FUNCTION_START(gr_mpoly_evaluate, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t f, g, h, t;
        gr_ptr vals, ef, eg, eh, u;
        slong i, nvars, len, maxvars;
        flint_bitcnt_t ebits;
        int status = GR_SUCCESS, status_f, which = n_randint(state, 4), huge;

        if (which == 0)
            gr_ctx_init_nmod(cctx, n_randtest_not_zero(state));
        else if (which == 1)
            gr_ctx_init_random_finite_field(cctx, state);
        else
            gr_ctx_init_random(cctx, state);

        maxvars = n_randint(state, 3) ? 4 : 1;
        gr_mpoly_ctx_init_rand(ctx, state, cctx, maxvars);
        nvars = GR_MPOLY_NVARS(ctx);

        gr_mpoly_init(f, ctx);
        gr_mpoly_init(g, ctx);
        gr_mpoly_init(h, ctx);
        gr_mpoly_init(t, ctx);
        vals = gr_heap_init_vec(nvars + 4, cctx);
        ef = GR_ENTRY(vals, nvars, cctx->sizeof_elem);
        eg = GR_ENTRY(ef, 1, cctx->sizeof_elem);
        eh = GR_ENTRY(eg, 1, cctx->sizeof_elem);
        u = GR_ENTRY(eh, 1, cctx->sizeof_elem);

        if (gr_ctx_is_commutative_ring(cctx) != T_TRUE)
            goto cleanup;

        /* large powers need a finite ring or values 0 and +-1 */
        huge = (gr_ctx_is_finite(cctx) == T_TRUE) || n_randint(state, 4) == 0;
        switch (n_randint(state, 4))
        {
            case 0: ebits = 1 + n_randint(state, 4); break;
            case 1: ebits = 1 + n_randint(state, 8); break;
            case 2: ebits = huge ? 10 + n_randint(state, 12) : 1 + n_randint(state, 8); break;
            default: ebits = huge ? 1 + n_randint(state, 100) : 1 + n_randint(state, 8);
        }
        len = n_randint(state, 3) ? n_randint(state, 8) : n_randint(state, 300);

        status |= gr_mpoly_randtest_bits(f, state, len, ebits, ctx);
        status |= gr_mpoly_randtest_bits(g, state, 1 + n_randint(state, 10), ebits, ctx);
        for (i = 0; i < nvars; i++)
        {
            gr_ptr v = GR_ENTRY(vals, i, cctx->sizeof_elem);
            if (gr_ctx_is_finite(cctx) == T_TRUE || (ebits <= 8 && n_randint(state, 2)))
                status |= gr_randtest_small(v, state, cctx);
            else
                status |= gr_set_si(v, (slong) n_randint(state, 3) - 1, cctx);
        }
        status |= gr_mpoly_mul(h, f, g, ctx);

        if (status != GR_SUCCESS)
            goto cleanup;

        status_f = gr_mpoly_evaluate(ef, f, vals, ctx);
        status = status_f;
        status |= gr_mpoly_evaluate(eg, g, vals, ctx);
        status |= gr_mpoly_evaluate(eh, h, vals, ctx);

        if (status == GR_SUCCESS)
        {
            status = gr_mul(u, ef, eg, cctx);
            if (status == GR_SUCCESS && gr_equal(u, eh, cctx) == T_FALSE)
            {
                flint_printf("FAIL: homomorphism\n");
                gr_ctx_println(cctx);
                flint_printf("f = "); gr_mpoly_print_pretty(f, ctx); flint_printf("\n");
                flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
                flint_printf("vals = "); _gr_vec_print(vals, nvars, cctx); flint_printf("\n");
                flint_abort();
            }

            /* one variable at a time */
            status = gr_mpoly_set(t, f, ctx);
            for (i = 0; i < nvars; i++)
                status |= gr_mpoly_evaluate_one(t, t, i, GR_ENTRY(vals, i, cctx->sizeof_elem), ctx);
            if (status == GR_SUCCESS)
            {
                if (t->length == 0)
                    status = gr_zero(u, cctx);
                else
                    status = gr_set(u, t->coeffs, cctx);

                if (status == GR_SUCCESS && gr_equal(u, ef, cctx) == T_FALSE)
                {
                    flint_printf("FAIL: evaluate_one\n");
                    gr_ctx_println(cctx);
                    flint_printf("f = "); gr_mpoly_print_pretty(f, ctx); flint_printf("\n");
                    flint_printf("vals = "); _gr_vec_print(vals, nvars, cctx); flint_printf("\n");
                    flint_printf("ef = "); gr_println(ef, cctx);
                    flint_printf("u = "); gr_println(u, cctx);
                    flint_abort();
                }
            }
        }

        /* aliasing a value */
        if (nvars > 0 && status_f == GR_SUCCESS)
        {
            status = gr_set(u, vals, cctx);
            status |= gr_mpoly_evaluate(vals, f, vals, ctx);
            if (status == GR_SUCCESS && gr_equal(vals, ef, cctx) == T_FALSE)
            {
                flint_printf("FAIL: aliasing\n");
                flint_abort();
            }
            gr_swap(vals, u, cctx);
        }

cleanup:
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(g, ctx);
        gr_mpoly_clear(h, ctx);
        gr_mpoly_clear(t, ctx);
        gr_heap_clear_vec(vals, nvars + 4, cctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "gr_mpoly.h"

/* Inflation and deflation by the same shift and stride are inverse,
   deflation by the deflation of f is exact, and f is divisible by its
   term content. */
TEST_FUNCTION_START(gr_mpoly_deflate, state)
{
    slong iter, tested = 0;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t f, g, h, m;
        fmpz * shift, * stride;
        slong j, nvars;
        flint_bitcnt_t ebits;
        int status = GR_SUCCESS;

        gr_ctx_init_random(cctx, state);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, 5);
        nvars = GR_MPOLY_NVARS(ctx);

        gr_mpoly_init(f, ctx); gr_mpoly_init(g, ctx);
        gr_mpoly_init(h, ctx); gr_mpoly_init(m, ctx);
        shift = _fmpz_vec_init(nvars);
        stride = _fmpz_vec_init(nvars);

        ebits = n_randint(state, 5) ? 1 + n_randint(state, 10) : 1 + n_randint(state, 100);
        status |= gr_mpoly_randtest_bits(f, state, n_randint(state, 20), ebits, ctx);

        /* inflate, then deflate back */
        for (j = 0; j < nvars; j++)
        {
            fmpz_randtest_unsigned(shift + j, state, n_randint(state, 2) ? 5 : 80);
            fmpz_randtest_unsigned(stride + j, state, n_randint(state, 2) ? 3 : 80);
            fmpz_add_ui(stride + j, stride + j, 1);
        }

        status |= gr_mpoly_inflate(g, f, shift, stride, ctx);
        if (status == GR_SUCCESS)
            gr_mpoly_assert_canonical(g, ctx);
        status |= gr_mpoly_deflate(h, g, shift, stride, ctx);
        if (status == GR_SUCCESS && gr_mpoly_equal(h, f, ctx) == T_FALSE)
        {
            flint_printf("FAIL: deflate(inflate(f))\n");
            gr_ctx_println(ctx);
            flint_printf("f = "); gr_mpoly_print_pretty(f, ctx); flint_printf("\n");
            flint_printf("h = "); gr_mpoly_print_pretty(h, ctx); flint_printf("\n");
            flint_abort();
        }

        /* the same in place */
        status |= gr_mpoly_set(h, f, ctx);
        status |= gr_mpoly_inflate(h, h, shift, stride, ctx);
        if (status == GR_SUCCESS && gr_mpoly_equal(h, g, ctx) == T_FALSE)
        {
            flint_printf("FAIL: inflate aliasing\n");
            flint_abort();
        }
        status |= gr_mpoly_deflate(h, h, shift, stride, ctx);
        if (status == GR_SUCCESS && gr_mpoly_equal(h, f, ctx) == T_FALSE)
        {
            flint_printf("FAIL: deflate aliasing\n");
            flint_abort();
        }

        /* deflation of g by its own deflation, inflated back */
        gr_mpoly_deflation(shift, stride, g, ctx);
        status |= gr_mpoly_deflate(h, g, shift, stride, ctx);
        if (status == GR_SUCCESS)
            gr_mpoly_assert_canonical(h, ctx);
        status |= gr_mpoly_inflate(h, h, shift, stride, ctx);
        if (status == GR_SUCCESS && gr_mpoly_equal(h, g, ctx) == T_FALSE)
        {
            flint_printf("FAIL: inflate(deflate(g))\n");
            gr_ctx_println(ctx);
            flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
            flint_printf("h = "); gr_mpoly_print_pretty(h, ctx); flint_printf("\n");
            flint_abort();
        }

        /* a zero stride collapses the variable, combining terms */
        if (nvars > 0)
        {
            j = n_randint(state, nvars);
            for (slong k = 0; k < nvars; k++)
            {
                fmpz_set_ui(shift + k, 0);
                fmpz_set_ui(stride + k, k != j);
            }
            status |= gr_mpoly_inflate(h, g, shift, stride, ctx);
            if (status == GR_SUCCESS)
                gr_mpoly_assert_canonical(h, ctx);
        }

        /* term content */
        status |= gr_mpoly_term_content(m, g, ctx);
        if (status == GR_SUCCESS && g->length > 0)
        {
            gr_mpoly_assert_canonical(m, ctx);
            if (m->length != 1)
            {
                flint_printf("FAIL: term content length\n");
                flint_abort();
            }
            gr_mpoly_deflation(shift, stride, g, ctx);

            /* the monomial of m is the shift of g */
            {
                fmpz * e = _fmpz_vec_init(nvars);
                mpoly_get_monomial_ffmpz(e, m->exps, m->bits, GR_MPOLY_MCTX(ctx));
                if (!_fmpz_vec_equal(e, shift, nvars))
                {
                    flint_printf("FAIL: term content monomial\n");
                    gr_ctx_println(ctx);
                    flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
                    flint_printf("m = "); gr_mpoly_print_pretty(m, ctx); flint_printf("\n");
                    flint_abort();
                }
                _fmpz_vec_clear(e, nvars);
            }

            status |= gr_mpoly_set(h, g, ctx);
            status |= gr_mpoly_term_content(h, h, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(h, m, ctx) == T_FALSE)
            {
                flint_printf("FAIL: term content aliasing\n");
                flint_abort();
            }
        }

        tested += (status == GR_SUCCESS && f->length > 1);

        gr_mpoly_clear(f, ctx); gr_mpoly_clear(g, ctx);
        gr_mpoly_clear(h, ctx); gr_mpoly_clear(m, ctx);
        _fmpz_vec_clear(shift, nvars);
        _fmpz_vec_clear(stride, nvars);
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

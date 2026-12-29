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
#include "gr_vec.h"
#include "gr_mpoly.h"

/* Inflation and deflation by the same shift and stride are inverse,
   deflation by the deflation of f is exact, the monomial content has the
   minimal exponents, and the term content is canonical with a primitive
   cofactor. */
TEST_FUNCTION_START(gr_mpoly_deflate, state)
{
    slong iter, tested = 0, tested_content = 0;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t f, g, h, m;
        fmpz * shift, * stride;
        slong j, nvars;
        flint_bitcnt_t ebits;
        int status = GR_SUCCESS, one_is_zero;

        gr_ctx_init_random(cctx, state);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, 5);
        nvars = GR_MPOLY_NVARS(ctx);

        gr_mpoly_init(f, ctx); gr_mpoly_init(g, ctx);
        gr_mpoly_init(h, ctx); gr_mpoly_init(m, ctx);
        shift = _fmpz_vec_init(nvars);
        stride = _fmpz_vec_init(nvars);

        /* (where one is provably zero, so are the contents) */
        status |= gr_mpoly_one(h, ctx);
        one_is_zero = (h->length == 0);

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

        /* monomial content: the minimal exponents, coefficient one */
        status |= gr_mpoly_monomial_content(m, g, ctx);
        if (status == GR_SUCCESS && g->length > 0)
        {
            fmpz * e = _fmpz_vec_init(nvars);

            gr_mpoly_assert_canonical(m, ctx);
            gr_mpoly_deflation(shift, stride, g, ctx);
            mpoly_get_monomial_ffmpz(e, m->exps, m->bits, GR_MPOLY_MCTX(ctx));
            if (one_is_zero)
            {
                if (m->length != 0)
                {
                    flint_printf("FAIL: monomial content where one is zero\n");
                    flint_abort();
                }
            }
            else if (m->length != 1 || !_fmpz_vec_equal(e, shift, nvars) ||
                gr_is_one(m->coeffs, cctx) == T_FALSE)
            {
                flint_printf("FAIL: monomial content\n");
                gr_ctx_println(ctx);
                flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
                flint_printf("m = "); gr_mpoly_print_pretty(m, ctx); flint_printf("\n");
                flint_abort();
            }
            _fmpz_vec_clear(e, nvars);

            status |= gr_mpoly_set(h, g, ctx);
            status |= gr_mpoly_monomial_content(h, h, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(h, m, ctx) == T_FALSE)
            {
                flint_printf("FAIL: monomial content aliasing\n");
                flint_abort();
            }
        }

        /* term content: the monomial content times the canonical gcd of
           the coefficients, which needs gcds in the coefficient ring */
        if (status == GR_SUCCESS && g->length > 0 && !one_is_zero)
        {
            gr_mpoly_t tc, q;
            int s2;

            gr_mpoly_init(tc, ctx);
            gr_mpoly_init(q, ctx);

            s2 = gr_mpoly_term_content(tc, g, ctx);
            if (s2 == GR_SUCCESS)
            {
                gr_ptr u, cu;

                gr_mpoly_assert_canonical(tc, ctx);
                if (tc->length != 1 || mpoly_monomial_equal(tc->exps, m->exps,
                        mpoly_words_per_exp(m->bits, GR_MPOLY_MCTX(ctx))) == 0 ||
                        tc->bits != m->bits)
                {
                    flint_printf("FAIL: term content monomial\n");
                    flint_abort();
                }

                if (gr_ctx_is_field(cctx) == T_TRUE && gr_is_one(tc->coeffs, cctx) == T_FALSE)
                {
                    flint_printf("FAIL: term content over a field\n");
                    gr_ctx_println(ctx);
                    flint_printf("tc = "); gr_mpoly_print_pretty(tc, ctx); flint_printf("\n");
                    flint_abort();
                }

                /* canonical, and the cofactor has content one */
                u = gr_heap_init(cctx);
                cu = gr_heap_init(cctx);
                s2 |= gr_canonical_associate(cu, u, tc->coeffs, cctx);
                if (s2 == GR_SUCCESS && gr_equal(cu, tc->coeffs, cctx) == T_FALSE)
                {
                    flint_printf("FAIL: term content not canonical\n");
                    gr_ctx_println(ctx);
                    flint_printf("tc = "); gr_mpoly_print_pretty(tc, ctx); flint_printf("\n");
                    flint_abort();
                }

                if (s2 == GR_SUCCESS && gr_mpoly_divides(q, g, tc, ctx) == GR_SUCCESS)
                {
                    if (_gr_vec_content(cu, q->coeffs, q->length, cctx) == GR_SUCCESS &&
                        gr_is_one(cu, cctx) == T_FALSE)
                    {
                        flint_printf("FAIL: g / term content is not primitive\n");
                        gr_ctx_println(ctx);
                        flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
                        flint_printf("tc = "); gr_mpoly_print_pretty(tc, ctx); flint_printf("\n");
                        flint_abort();
                    }
                    tested_content += (gr_ctx_is_field(cctx) != T_TRUE);
                }

                gr_heap_clear(u, cctx);
                gr_heap_clear(cu, cctx);

                /* in place */
                status |= gr_mpoly_set(h, g, ctx);
                if (gr_mpoly_term_content(h, h, ctx) == GR_SUCCESS &&
                    gr_mpoly_equal(h, tc, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: term content aliasing\n");
                    flint_abort();
                }
            }

            gr_mpoly_clear(tc, ctx);
            gr_mpoly_clear(q, ctx);
        }

        tested += (status == GR_SUCCESS && f->length > 1);

        gr_mpoly_clear(f, ctx); gr_mpoly_clear(g, ctx);
        gr_mpoly_clear(h, ctx); gr_mpoly_clear(m, ctx);
        _fmpz_vec_clear(shift, nvars);
        _fmpz_vec_clear(stride, nvars);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    if (tested < 30 * flint_test_multiplier() || tested_content == 0)
    {
        flint_printf("FAIL: only %wd nontrivial cases, %wd contents outside fields\n", tested, tested_content);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}

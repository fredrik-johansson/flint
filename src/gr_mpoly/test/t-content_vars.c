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
#include "gr_mpoly.h"

/* the content c of A = F G with respect to some variables, G free of
   them: c is free of the variables, divides A, is divisible by G, is the
   same for another order of the variables (the general and the lex code)
   and in place */
TEST_FUNCTION_START(gr_mpoly_content_vars, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, F, G, C, D, Q;
        slong i, nvars, num, vars[8], vars2[8], len;
        int huge;
        flint_bitcnt_t ebits;
        int status, which = n_randint(state, 4);

        if (which == 0)
            gr_ctx_init_fmpz(cctx);
        else if (which == 1)
            gr_ctx_init_fmpq(cctx);
        else
            gr_ctx_init_random_finite_field(cctx, state);

        gr_mpoly_ctx_init_rand(ctx, state, cctx, 5);
        nvars = GR_MPOLY_NVARS(ctx);
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(F, ctx);
        gr_mpoly_init(G, ctx);
        gr_mpoly_init(C, ctx);
        gr_mpoly_init(D, ctx);
        gr_mpoly_init(Q, ctx);

        /* the first num variables, in random order */
        num = n_randint(state, nvars + 1);
        for (i = 0; i < num; i++)
            vars[i] = i;
        for (i = num - 1; i > 0; i--)
        {
            slong j = n_randint(state, i + 1);
            FLINT_SWAP(slong, vars[i], vars[j]);
        }
        for (i = 0; i < num; i++)
            vars2[i] = vars[num - 1 - i];
        if (num > 0 && n_randint(state, 2))
            for (i = 0; i < num; i++)
                vars[i] = i;

        len = n_randint(state, 12);
        ebits = 1 + n_randint(state, n_randint(state, 8) == 0 ? 100 : 6);

        status = gr_mpoly_randtest_bits(F, state, len, ebits, ctx);
        status |= gr_mpoly_randtest_bits(G, state, 1 + n_randint(state, 5), ebits, ctx);
        /* make G free of the variables */
        for (i = 0; i < num; i++)
        {
            /* (on the heap: stack space taken in a loop is only given
               back when the function returns) */
            gr_ptr c = gr_heap_init(cctx);
            status |= gr_set_si(c, (slong) n_randint(state, 3) - 1, cctx);
            status |= gr_mpoly_evaluate_one(G, G, i, c, ctx);
            gr_heap_clear(c, cctx);
        }
        status |= gr_mpoly_mul(A, F, G, ctx);

        if (status != GR_SUCCESS)
            goto cleanup;

        status = gr_mpoly_content_vars(C, A, vars, num, ctx);

        /* over Z and Q, GR_UNABLE only for exponents over one word, or
           degrees out of the reach of dense univariate gcds */
        huge = (A->bits > FLINT_BITS);
        if (!huge && A->length > 0)
        {
            slong * degs = flint_malloc(nvars * sizeof(slong));
            gr_mpoly_degrees_si(degs, A, ctx);
            for (i = 0; i < nvars; i++)
                huge = huge || degs[i] > (WORD(1) << 20);
            flint_free(degs);
        }

        if (status == GR_DOMAIN || (status != GR_SUCCESS && which <= 1 && !huge))
        {
            flint_printf("FAIL: status %d\n", status);
            gr_ctx_println(cctx); flint_printf("num %wd A = ", num); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        if (status != GR_SUCCESS)
            goto cleanup;

        gr_mpoly_assert_canonical(C, ctx);

        for (i = 0; i < num; i++)
        {
            fmpz_t deg;
            int bad;
            fmpz_init(deg);
            gr_mpoly_degree_fmpz(deg, C, vars[i], ctx);
            bad = (C->length > 0 && !fmpz_is_zero(deg));
            fmpz_clear(deg);
            if (bad)
            {
                flint_printf("FAIL: content involves x%wd\n", vars[i]);
                gr_ctx_println(cctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("C = "); gr_mpoly_print_pretty(C, ctx); flint_printf("\n");
                flint_abort();
            }
        }

        if (A->length > 0 && (gr_mpoly_divides(Q, A, C, ctx) == GR_DOMAIN ||
                              gr_mpoly_divides(Q, C, G, ctx) == GR_DOMAIN))
        {
            flint_printf("FAIL: divisibility\n");
            gr_ctx_println(cctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
            flint_printf("C = "); gr_mpoly_print_pretty(C, ctx); flint_printf("\n");
            flint_abort();
        }

        status = gr_mpoly_content_vars(D, A, vars2, num, ctx);
        if (status == GR_SUCCESS && gr_mpoly_equal(C, D, ctx) == T_FALSE)
        {
            flint_printf("FAIL: variable order\n");
            gr_ctx_println(cctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("C = "); gr_mpoly_print_pretty(C, ctx); flint_printf("\n");
            flint_printf("D = "); gr_mpoly_print_pretty(D, ctx); flint_printf("\n");
            flint_abort();
        }

        status = gr_mpoly_set(D, A, ctx);
        status |= gr_mpoly_content_vars(D, D, vars, num, ctx);
        if (status == GR_SUCCESS && gr_mpoly_equal(C, D, ctx) == T_FALSE)
        {
            flint_printf("FAIL: aliasing\n");
            flint_abort();
        }

        if (nvars > 0)
        {
            vars[0] = nvars + n_randint(state, 3);
            if (gr_mpoly_content_vars(D, A, vars, 1, ctx) != GR_DOMAIN)
            {
                flint_printf("FAIL: variable out of range\n");
                flint_abort();
            }
        }

cleanup:
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(F, ctx);
        gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(D, ctx);
        gr_mpoly_clear(Q, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "gr_poly.h"

/* gr_poly_gcd_batch agrees with gr_poly_gcd pair by pair: over nmod (its
   own batch), finite fields and other rings (the generic lockstep, or one
   by one); pairs of equal lengths with a common factor, some of other
   lengths, zero polynomials, the output in place of the first input */
TEST_FUNCTION_START(gr_poly_gcd_batch, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t ctx;
        gr_poly_struct * A, * B, * G, * H;
        slong n, i, len, glen;
        int status = GR_SUCCESS, status1 = GR_SUCCESS, status2 = GR_SUCCESS, inplace, same;

        switch (n_randint(state, 4))
        {
            case 0:
                gr_ctx_init_nmod(ctx, n_randprime(state, 2 + n_randint(state, FLINT_BITS - 1), 1));
                break;
            case 1:
                gr_ctx_init_fq_nmod(ctx, n_randprime(state, 2 + n_randint(state, 10), 1),
                                                    1 + n_randint(state, 3), NULL);
                break;
            default:
                gr_ctx_init_random(ctx, state);
        }

        n = 1 + n_randint(state, 8);
        /* long ones only over finite rings (coefficient growth) */
        if (gr_ctx_is_finite(ctx) == T_TRUE)
            len = 1 + n_randint(state, n_randint(state, 5) == 0 ? 150 : 20);
        else
            len = 1 + n_randint(state, 6);
        glen = 1 + n_randint(state, len);
        inplace = n_randint(state, 2);
        same = n_randint(state, 2);

        A = flint_malloc(4 * n * sizeof(gr_poly_struct));
        B = A + n;
        G = B + n;
        H = G + n;
        for (i = 0; i < 4 * n; i++)
            gr_poly_init(A + i, ctx);

        for (i = 0; i < n; i++)
        {
            gr_poly_t c;
            gr_poly_init(c, ctx);

            if (same)
            {
                /* the lengths exactly len + glen - 1 and len + glen - 2 */
                slong tries;
                for (tries = 0; tries < 10; tries++)
                {
                    status |= gr_poly_randtest(c, state, glen, ctx);
                    status |= gr_poly_randtest(A + i, state, len, ctx);
                    status |= gr_poly_randtest(B + i, state, FLINT_MAX(len - 1, 1), ctx);
                    status |= gr_poly_mul(A + i, A + i, c, ctx);
                    status |= gr_poly_mul(B + i, B + i, c, ctx);
                    if (A[i].length == len + glen - 1 && B[i].length == FLINT_MAX(len - 1, 1) + glen - 1)
                        break;
                }
            }
            else if (n_randint(state, 8) == 0)
            {
                /* anything, zero included */
                status |= gr_poly_randtest(A + i, state, n_randint(state, len + 1), ctx);
                status |= gr_poly_randtest(B + i, state, n_randint(state, len + 1), ctx);
            }
            else
            {
                slong la = (n_randint(state, 4) == 0) ? 1 + n_randint(state, len) : len;
                status |= gr_poly_randtest(c, state, glen, ctx);
                status |= gr_poly_randtest(A + i, state, la, ctx);
                status |= gr_poly_randtest(B + i, state, la - (la > 1), ctx);
                status |= gr_poly_mul(A + i, A + i, c, ctx);
                status |= gr_poly_mul(B + i, B + i, c, ctx);
            }

            gr_poly_clear(c, ctx);
        }

        for (i = 0; i < n; i++)
            status2 |= gr_poly_gcd(H + i, A + i, B + i, ctx);

        if (inplace)
        {
            for (i = 0; i < n; i++)
                status |= gr_poly_set(G + i, A + i, ctx);
            status1 = gr_poly_gcd_batch(G, G, B, n, ctx);
        }
        else
        {
            status1 = gr_poly_gcd_batch(G, A, B, n, ctx);
        }

        if (status == GR_SUCCESS && status1 == GR_SUCCESS && status2 == GR_SUCCESS)
        {
            for (i = 0; i < n; i++)
            {
                if (gr_poly_equal(G + i, H + i, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: pair %wd of %wd (inplace %d)\n\n", i, n, inplace);
                    gr_ctx_println(ctx);
                    flint_printf("A = "); gr_poly_print(A + i, ctx); flint_printf("\n");
                    flint_printf("B = "); gr_poly_print(B + i, ctx); flint_printf("\n");
                    flint_printf("G = "); gr_poly_print(G + i, ctx); flint_printf("\n");
                    flint_printf("H = "); gr_poly_print(H + i, ctx); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        /* over a finite field the batch succeeds */
        if (gr_ctx_is_finite(ctx) == T_TRUE && gr_ctx_is_field(ctx) == T_TRUE &&
            status == GR_SUCCESS && status2 == GR_SUCCESS && status1 != GR_SUCCESS)
        {
            flint_printf("FAIL: the batch failed over a finite field\n");
            gr_ctx_println(ctx);
            flint_abort();
        }

        for (i = 0; i < 4 * n; i++)
            gr_poly_clear(A + i, ctx);
        flint_free(A);
        gr_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}

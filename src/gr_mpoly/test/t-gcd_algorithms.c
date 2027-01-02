/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "gr_mpoly.h"

/*
    The GCD by one algorithm (gr_mpoly_gcd_brown and the others) agrees with
    the generic GCD where it succeeds. Brown's and Zippel's algorithms and
    the subresultants succeed over finite fields (in extensions where the
    field is small) and over Z and Q; Zippel2 and Hensel lifting may give
    up on some inputs, but not on most.
*/

typedef int (*_gcd_func)(gr_mpoly_t, gr_mpoly_t, gr_mpoly_t,
                        const gr_mpoly_t, const gr_mpoly_t, gr_mpoly_ctx_t);

static const char * _gcd_algo_names[] = {"brown", "zippel", "zippel2", "hensel", "subresultant"};

static void
_algo_ring(gr_ctx_t cctx, flint_rand_t state)
{
    fmpz_t p;

    switch (n_randint(state, 8))
    {
        case 0:
            gr_ctx_init_fmpz(cctx);
            break;
        case 1:
            gr_ctx_init_fmpq(cctx);
            break;
        case 2:
            gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0));
            break;
        case 3:
            gr_ctx_init_nmod(cctx, n_randint(state, 2) ? 2 : 7);
            break;
        case 4:
            fmpz_init(p);
            fmpz_randprime(p, state, 70, 0);
            gr_ctx_init_fmpz_mod(cctx, p);
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
            fmpz_clear(p);
            break;
        case 5:
            gr_ctx_init_fq_nmod(cctx, n_randint(state, 2) ? 3 : 1048583, 1 + n_randint(state, 3), "a");
            break;
        case 6:
            gr_ctx_init_fq_zech(cctx, 5, 2, "a");
            break;
        default:
            gr_ctx_init_nmod(cctx, n_randprime(state, 20, 1));
    }
}

TEST_FUNCTION_START(gr_mpoly_gcd_algorithms, state)
{
    _gcd_func funcs[5] = {gr_mpoly_gcd_brown, gr_mpoly_gcd_zippel,
        gr_mpoly_gcd_zippel2, gr_mpoly_gcd_hensel, gr_mpoly_gcd_subresultant};
    slong iter, k, tries[5] = {0}, ok[5] = {0};

    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, G0, Ab0, Bb0, G, Ab, Bb, T;
        slong nvars, len;
        int status, s;

        _algo_ring(cctx, state);
        nvars = 1 + n_randint(state, 4);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, nvars);
        nvars = GR_MPOLY_NVARS(ctx);
        len = 2 + n_randint(state, 8);

        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(C, ctx);
        gr_mpoly_init(G0, ctx); gr_mpoly_init(Ab0, ctx); gr_mpoly_init(Bb0, ctx);
        gr_mpoly_init(G, ctx); gr_mpoly_init(Ab, ctx); gr_mpoly_init(Bb, ctx);
        gr_mpoly_init(T, ctx);

        status = gr_mpoly_randtest_bound(A, state, len, 4, ctx);
        status |= gr_mpoly_randtest_bound(B, state, len, 4, ctx);
        status |= gr_mpoly_randtest_bound(C, state, 1 + n_randint(state, 6), 4, ctx);
        /* sometimes a variable of A missing in B (a content of A) */
        if (nvars >= 2 && n_randint(state, 4) == 0)
        {
            slong v = n_randint(state, nvars);
            gr_ptr c = gr_heap_init(cctx);
            status |= gr_set_si(c, 1 + n_randint(state, 3), cctx);
            status |= gr_mpoly_evaluate_one(B, B, v, c, ctx);
            status |= gr_mpoly_evaluate_one(C, C, v, c, ctx);
            gr_heap_clear(c, cctx);
        }
        status |= gr_mpoly_mul(A, A, C, ctx);
        status |= gr_mpoly_mul(B, B, C, ctx);
        if (n_randint(state, 4) == 0)
            status |= gr_mpoly_mul(B, B, C, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;

        status = gr_mpoly_gcd_cofactors(G0, Ab0, Bb0, A, B, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;

        for (k = 0; k < 5; k++)
        {
            int with_cofactors = n_randint(state, 2);

            /* the subresultants only for small inputs (over Q, 21 and 28
               terms in three variables took seconds) */
            if (k == 4 && (A->length * B->length > 400 ||
                    (gr_ctx_is_finite(cctx) != T_TRUE && nvars > 2)))
                continue;

            tries[k]++;
            s = funcs[k](G, with_cofactors ? Ab : NULL, with_cofactors ? Bb : NULL, A, B, ctx);

            if (s == GR_SUCCESS)
            {
                ok[k]++;
                if (gr_mpoly_equal(G, G0, ctx) == T_FALSE ||
                    (with_cofactors && (gr_mpoly_equal(Ab, Ab0, ctx) == T_FALSE ||
                                        gr_mpoly_equal(Bb, Bb0, ctx) == T_FALSE)))
                {
                    flint_printf("FAIL: gcd_%s differs from the generic gcd\n", _gcd_algo_names[k]);
                    gr_ctx_println(cctx);
                    flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                    flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                    flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                    flint_printf("G0 = "); gr_mpoly_print_pretty(G0, ctx); flint_printf("\n");
                    flint_abort();
                }
            }
            else if (s != GR_UNABLE ||
                     (k == 0 || k == 1 || k == 4))
            {
                /* Brown, Zippel and the subresultants do not give up over
                   these rings */
                flint_printf("FAIL: gcd_%s returned %d\n", _gcd_algo_names[k], s);
                gr_ctx_println(cctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                flint_abort();
            }
        }

        /* aliasing */
        status = gr_mpoly_set(T, A, ctx);
        s = gr_mpoly_gcd_brown(T, NULL, NULL, T, B, ctx);
        if (s == GR_SUCCESS && gr_mpoly_equal(T, G0, ctx) == T_FALSE)
        {
            flint_printf("FAIL: aliasing\n");
            flint_abort();
        }

cleanup:
        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(G0, ctx); gr_mpoly_clear(Ab0, ctx); gr_mpoly_clear(Bb0, ctx);
        gr_mpoly_clear(G, ctx); gr_mpoly_clear(Ab, ctx); gr_mpoly_clear(Bb, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    for (k = 0; k < 5; k++)
    {
        if (tries[k] > 20 && 2 * ok[k] < tries[k])
        {
            flint_printf("FAIL: gcd_%s succeeded %wd times of %wd\n", _gcd_algo_names[k], ok[k], tries[k]);
            flint_abort();
        }
    }

    TEST_FUNCTION_END(state);
}

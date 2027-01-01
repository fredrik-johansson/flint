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
#include "gr_mpoly.h"

TEST_FUNCTION_START(gr_mpoly_resultant, state)
{
    slong iter;

    /* res(A B, C) = res(A, C) res(B, C); the generic algorithm agrees with
       the one over Z and Q */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, AB, R1, R2, R3;
        gr_mpoly_univar_t u, w;
        slong var;

        switch (n_randint(state, 3))
        {
            case 0: gr_ctx_init_fmpz(cctx); break;
            case 1: gr_ctx_init_fmpq(cctx); break;
            default: gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0));
        }
        gr_mpoly_ctx_init(ctx, cctx, 1 + n_randint(state, 3), mpoly_ordering_randtest(state));
        var = n_randint(state, GR_MPOLY_NVARS(ctx));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(B, ctx);
        gr_mpoly_init(C, ctx);
        gr_mpoly_init(AB, ctx);
        gr_mpoly_init(R1, ctx);
        gr_mpoly_init(R2, ctx);
        gr_mpoly_init(R3, ctx);
        gr_mpoly_univar_init(u, ctx);
        gr_mpoly_univar_init(w, ctx);

        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(A, state, n_randint(state, 6), 4, ctx));
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(B, state, n_randint(state, 6), 4, ctx));
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(C, state, n_randint(state, 6), 4, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(AB, A, B, ctx));

        GR_MUST_SUCCEED(gr_mpoly_resultant(R1, A, C, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_resultant(R2, B, C, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(R1, R1, R2, ctx));
        GR_MUST_SUCCEED(gr_mpoly_resultant(R2, AB, C, var, ctx));

        GR_MUST_SUCCEED(gr_mpoly_to_univar(u, AB, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_to_univar(w, C, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_univar_resultant(R3, u, w, ctx));

        if (gr_mpoly_equal(R1, R2, ctx) != T_TRUE || gr_mpoly_equal(R2, R3, ctx) != T_TRUE ||
            gr_mpoly_degree_si(R2, var, ctx) > 0)
        {
            flint_printf("FAIL\n");
            gr_ctx_println(ctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
            flint_printf("C = "); gr_mpoly_print_pretty(C, ctx); flint_printf("\n");
            flint_printf("R1 = "); gr_mpoly_print_pretty(R1, ctx); flint_printf("\n");
            flint_printf("R2 = "); gr_mpoly_print_pretty(R2, ctx); flint_printf("\n");
            flint_printf("R3 = "); gr_mpoly_print_pretty(R3, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_mpoly_univar_clear(u, ctx);
        gr_mpoly_univar_clear(w, ctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(AB, ctx);
        gr_mpoly_clear(R1, ctx);
        gr_mpoly_clear(R2, ctx);
        gr_mpoly_clear(R3, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

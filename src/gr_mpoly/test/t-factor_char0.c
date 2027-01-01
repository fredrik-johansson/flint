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
#include "fmpz_vec.h"
#include "gr_mpoly.h"

/* A = c prod fac[i]^exp[i], the factors canonical and not constant; the
   sum of the exponents at least nmin */
static int
_fc0_check(const gr_mpoly_t A, gr_srcptr c, const gr_mpoly_vec_t fac,
                const fmpz_vec_t exp, slong nmin, gr_mpoly_ctx_t ctx)
{
    slong i, total = 0;
    gr_mpoly_t P, T;
    int ok = 1;

    gr_mpoly_init(P, ctx);
    gr_mpoly_init(T, ctx);
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(P, c, ctx));
    for (i = 0; i < fac->length && ok; i++)
    {
        GR_MUST_SUCCEED(gr_mpoly_canonical_associate(T, NULL, fac->entries + i, ctx));
        ok = (gr_mpoly_equal(T, fac->entries + i, ctx) == T_TRUE) &&
             gr_mpoly_total_degree_si(T, ctx) > 0 && fmpz_sgn(exp->entries + i) > 0;
        GR_MUST_SUCCEED(gr_mpoly_pow_fmpz(T, fac->entries + i, exp->entries + i, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(P, P, T, ctx));
        total += fmpz_get_si(exp->entries + i);
    }
    ok = ok && (gr_mpoly_equal(P, A, ctx) == T_TRUE) && total >= nmin;
    gr_mpoly_clear(P, ctx);
    gr_mpoly_clear(T, ctx);
    return ok;
}

TEST_FUNCTION_START(gr_mpoly_factor_char0, state)
{
    slong iter;

    /* over Z and Q, through the kernel methods */
    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong i, n, nmin = 0;
        int status;

        if (n_randint(state, 2))
            gr_ctx_init_fmpz(cctx);
        else
            gr_ctx_init_fmpq(cctx);
        gr_mpoly_ctx_init(ctx, cctx, 1 + n_randint(state, 4), mpoly_ordering_randtest(state));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);

        GR_MUST_SUCCEED(gr_mpoly_set_si(A, n_randint(state, 2) ? -6 : 1, ctx));
        n = n_randint(state, 4);
        for (i = 0; i < n; i++)
        {
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(f, state, 2 + n_randint(state, 5), 4, ctx));
            if (gr_mpoly_total_degree_si(f, ctx) <= 0)
                continue;
            if (n_randint(state, 3) == 0)
            {
                GR_MUST_SUCCEED(gr_mpoly_mul(f, f, f, ctx));
                nmin++;
            }
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
            nmin++;
        }

        status = gr_mpoly_factor(c, fac, exp, A, 0, ctx);
        if (status != GR_SUCCESS || !_fc0_check(A, c, fac, exp, nmin, ctx))
        {
            flint_printf("FAIL: Z, Q, status %d\n", status);
            gr_ctx_println(ctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_heap_clear(c, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

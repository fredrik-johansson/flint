/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"
#include "tca.h"

/*
    Multivariate polynomials over the tca fields: gcds, also over nested
    polynomial rings.
*/

/* a random constant: small integer combination of 1, sqrt(2), i, pi */
static void
_tm_const(gr_ptr c, flint_rand_t state, int alg, gr_ctx_t K)
{
    gr_ptr t;
    GR_TMP_INIT(t, K);
    GR_MUST_SUCCEED(gr_set_si(c, (slong) n_randint(state, 5) - 2, K));
    switch (n_randint(state, alg ? 3 : 4))
    {
        case 0: GR_MUST_SUCCEED(gr_set_ui(t, 2, K)); GR_MUST_SUCCEED(gr_sqrt(t, t, K)); break;
        case 1: if (gr_ctx_is_algebraically_closed(K) == T_TRUE) GR_MUST_SUCCEED(gr_i(t, K)); else GR_MUST_SUCCEED(gr_one(t, K)); break;
        case 2: GR_MUST_SUCCEED(gr_zero(t, K)); break;
        default: GR_MUST_SUCCEED(gr_pi(t, K));
    }
    GR_MUST_SUCCEED(gr_mul_si(t, t, (slong) n_randint(state, 3) - 1, K));
    GR_MUST_SUCCEED(gr_add(c, c, t, K));
    GR_TMP_CLEAR(t, K);
}

static void
_tm_rand(gr_mpoly_t A, flint_rand_t state, slong len, ulong deg, int alg, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, n = GR_MPOLY_NVARS(ctx);
    ulong * e = flint_malloc(n * sizeof(ulong));
    gr_ptr c;

    GR_TMP_INIT(c, K);
    GR_MUST_SUCCEED(gr_mpoly_zero(A, ctx));
    for (i = 0; i < len; i++)
    {
        for (j = 0; j < n; j++)
            e[j] = n_randint(state, deg + 1);
        _tm_const(c, state, alg, K);
        GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(A, c, e, ctx));
    }
    GR_TMP_CLEAR(c, K);
    flint_free(e);
}

TEST_FUNCTION_START(tca_mpoly, state)
{
    slong iter;
    gr_ctx_t QQ;

    gr_ctx_init_fmpq(QQ);

    /* gcd(a g, b g), divisible by g */
    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t a, b, g, h, q;

        gr_ctx_init_tca(K, QQ, n_randint(state, 3) == 0 ? TCA_REAL : 0);
        gr_mpoly_ctx_init(ctx, K, 1 + n_randint(state, 3), mpoly_ordering_randtest(state));
        gr_mpoly_init(a, ctx);
        gr_mpoly_init(b, ctx);
        gr_mpoly_init(g, ctx);
        gr_mpoly_init(h, ctx);
        gr_mpoly_init(q, ctx);

        _tm_rand(a, state, 1 + n_randint(state, 3), 2, 0, ctx);
        _tm_rand(b, state, 1 + n_randint(state, 3), 2, 0, ctx);
        _tm_rand(g, state, 1 + n_randint(state, 3), 2, 0, ctx);
        GR_MUST_SUCCEED(gr_mpoly_mul(a, a, g, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(b, b, g, ctx));

        if (gr_mpoly_gcd(h, a, b, ctx) != GR_SUCCESS ||
            (g->length != 0 && gr_mpoly_divides(q, h, g, ctx) != GR_SUCCESS) ||
            (h->length != 0 && (gr_mpoly_divides(q, a, h, ctx) != GR_SUCCESS ||
                                gr_mpoly_divides(q, b, h, ctx) != GR_SUCCESS)))
        {
            flint_printf("FAIL: gcd\n");
            flint_printf("a = "); gr_mpoly_print_pretty(a, ctx); flint_printf("\n");
            flint_printf("b = "); gr_mpoly_print_pretty(b, ctx); flint_printf("\n");
            flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_mpoly_clear(a, ctx);
        gr_mpoly_clear(b, ctx);
        gr_mpoly_clear(g, ctx);
        gr_mpoly_clear(h, ctx);
        gr_mpoly_clear(q, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(K);
    }

    /* gcds over nested polynomial rings over tca */
    {
        gr_ctx_t K, C, R;
        gr_ptr a, b, g, h;
        const char * v[] = {"x", "y"};

        gr_ctx_init_tca(K, QQ, 0);
        gr_ctx_init_gr_poly(C, K);
        GR_MUST_SUCCEED(gr_ctx_set_gen_name(C, "z"));
        gr_ctx_init_gr_mpoly(R, C, 2, ORD_LEX);
        GR_MUST_SUCCEED(gr_ctx_set_gen_names(R, v));
        a = gr_heap_init(R);
        b = gr_heap_init(R);
        g = gr_heap_init(R);
        h = gr_heap_init(R);
        GR_MUST_SUCCEED(gr_set_str(a, "x^2 + z*y - 1", R));
        GR_MUST_SUCCEED(gr_set_str(b, "x*y + z^2 + 2", R));
        GR_MUST_SUCCEED(gr_set_str(g, "x + y*z + 3", R));
        GR_MUST_SUCCEED(gr_mul(a, a, g, R));
        GR_MUST_SUCCEED(gr_mul(b, b, g, R));
        if (gr_gcd(h, a, b, R) != GR_SUCCESS || gr_equal(h, g, R) != T_TRUE)
        {
            flint_printf("FAIL: nested gcd\n");
            flint_abort();
        }
        gr_heap_clear(a, R);
        gr_heap_clear(b, R);
        gr_heap_clear(g, R);
        gr_heap_clear(h, R);
        gr_ctx_clear(R);
        gr_ctx_clear(C);
        gr_ctx_clear(K);
    }

    gr_ctx_clear(QQ);

    TEST_FUNCTION_END(state);
}

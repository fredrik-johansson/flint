/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "gr_vec.h"
#include "gr_poly.h"

TEST_FUNCTION_START(gr_poly_compose_divconquer, state)
{
    slong iter;

    for (iter = 0; iter < 1000; iter++)
    {
        int status;
        gr_ctx_t ctx;
        gr_poly_t F, G, FG;
        gr_poly_t x, Fx, Gx, FxGx, FGx;

        /* Test F(x) + G(x) = (F + G)(x) */
        gr_ctx_init_random_commutative_ring(ctx, state);

        gr_poly_init(F, ctx);
        gr_poly_init(G, ctx);
        gr_poly_init(FG, ctx);
        gr_poly_init(x, ctx);
        gr_poly_init(Fx, ctx);
        gr_poly_init(Gx, ctx);
        gr_poly_init(FxGx, ctx);
        gr_poly_init(FGx, ctx);

        status = GR_SUCCESS;

        status |= gr_poly_randtest(F, state, 1 + n_randint(state, 12), ctx);
        status |= gr_poly_randtest(G, state, 1 + n_randint(state, 12), ctx);
        status |= gr_poly_randtest(x, state, 1 + n_randint(state, 12), ctx);
        status |= gr_poly_randtest(Fx, state, 1 + n_randint(state, 12), ctx);

        status |= gr_poly_add(FG, F, G, ctx);

        status |= gr_poly_compose_divconquer(Fx, F, x, ctx);
        status |= gr_poly_set(Gx, x, ctx); /* test aliasing */
        status |= gr_poly_compose_divconquer(Gx, G, Gx, ctx);
        status |= gr_poly_add(FxGx, Fx, Gx, ctx);
        status |= gr_poly_compose_divconquer(FGx, FG, x, ctx);

        if (status == GR_SUCCESS && gr_poly_equal(FxGx, FGx, ctx) == T_FALSE)
        {
            flint_printf("FAIL\n\n");
            flint_printf("F = "); gr_poly_print(F, ctx); flint_printf("\n");
            flint_printf("G = "); gr_poly_print(G, ctx); flint_printf("\n");
            flint_printf("x = "); gr_poly_print(x, ctx); flint_printf("\n");
            flint_printf("Fx = "); gr_poly_print(Fx, ctx); flint_printf("\n");
            flint_printf("Gx = "); gr_poly_print(Gx, ctx); flint_printf("\n");
            flint_printf("FxGx = "); gr_poly_print(FxGx, ctx); flint_printf("\n");
            flint_printf("FGx = "); gr_poly_print(FGx, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_poly_clear(F, ctx);
        gr_poly_clear(G, ctx);
        gr_poly_clear(FG, ctx);
        gr_poly_clear(x, ctx);
        gr_poly_clear(Fx, ctx);
        gr_poly_clear(Gx, ctx);
        gr_poly_clear(FxGx, ctx);
        gr_poly_clear(FGx, ctx);

        gr_ctx_clear(ctx);
    }

    /* the underscore version against Horner, on sparse inputs whose top
       coefficients may be zero */
    for (iter = 0; iter < 1000; iter++)
    {
        gr_ctx_t ctx;
        gr_ptr f, g, r1, r2;
        slong i, len1, len2, lenr, sz;

        gr_ctx_init_nmod(ctx, n_randint(state, 2) ? 17 : 2);
        sz = ctx->sizeof_elem;

        len1 = 3 + n_randint(state, 40);
        len2 = 2 + n_randint(state, 3);
        lenr = (len1 - 1) * (len2 - 1) + 1;

        f = gr_heap_init_vec(len1, ctx);
        g = gr_heap_init_vec(len2, ctx);
        r1 = gr_heap_init_vec(lenr, ctx);
        r2 = gr_heap_init_vec(lenr, ctx);

        for (i = 0; i < len1; i++)
            if (n_randint(state, 4) == 0)
                GR_MUST_SUCCEED(gr_randtest(GR_ENTRY(f, i, sz), state, ctx));
        for (i = 0; i < len2; i++)
            GR_MUST_SUCCEED(gr_randtest(GR_ENTRY(g, i, sz), state, ctx));
        GR_MUST_SUCCEED(gr_one(GR_ENTRY(g, len2 - 1, sz), ctx));

        GR_MUST_SUCCEED(_gr_poly_compose_divconquer(r1, f, len1, g, len2, ctx));
        GR_MUST_SUCCEED(_gr_poly_compose_horner(r2, f, len1, g, len2, ctx));

        if (_gr_vec_equal(r1, r2, lenr, ctx) != T_TRUE)
        {
            flint_printf("FAIL: sparse input\n\n");
            flint_printf("f = "); _gr_vec_print(f, len1, ctx); flint_printf("\n");
            flint_printf("g = "); _gr_vec_print(g, len2, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_heap_clear_vec(f, len1, ctx);
        gr_heap_clear_vec(g, len2, ctx);
        gr_heap_clear_vec(r1, lenr, ctx);
        gr_heap_clear_vec(r2, lenr, ctx);
        gr_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}

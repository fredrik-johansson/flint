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

/* The content of c * v, for v of content one, is the canonical associate
   of c; it divides every entry, and is zero exactly for the zero vector. */
TEST_FUNCTION_START(gr_vec_content, state)
{
    slong iter, tested = 0;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t ctx;
        gr_ptr vec, w, c, d, u, cu;
        slong i, len;
        int status = GR_SUCCESS;

        gr_ctx_init_random(ctx, state);
        len = n_randint(state, 6);

        /* heap storage: stack temporaries would pile up over the loop */
        vec = gr_heap_init_vec(len, ctx);
        w = gr_heap_init_vec(len, ctx);
        c = gr_heap_init(ctx);
        d = gr_heap_init(ctx);
        u = gr_heap_init(ctx);
        cu = gr_heap_init(ctx);

        if (gr_ctx_is_unique_factorization_domain(ctx) != T_TRUE)
            goto cleanup;

        status |= _gr_vec_randtest(vec, state, len, ctx);
        status |= gr_randtest_not_zero(c, state, ctx);
        status |= _gr_vec_content(d, vec, len, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;

        /* content zero exactly for the zero vector */
        if ((gr_is_zero(d, ctx) == T_TRUE) != (_gr_vec_is_zero(vec, len, ctx) == T_TRUE))
        {
            flint_printf("FAIL: zero content\n");
            gr_ctx_println(ctx);
            flint_abort();
        }

        if (gr_is_zero(d, ctx) == T_TRUE)
            goto cleanup;

        /* canonical */
        status |= gr_canonical_associate(cu, u, d, ctx);
        if (status == GR_SUCCESS && gr_equal(cu, d, ctx) == T_FALSE)
        {
            flint_printf("FAIL: not canonical\n");
            gr_ctx_println(ctx);
            _gr_vec_print(vec, len, ctx); flint_printf("\n");
            gr_println(d, ctx);
            flint_abort();
        }

        /* divides every entry, with a primitive cofactor */
        for (i = 0; i < len && status == GR_SUCCESS; i++)
            status |= gr_divexact(GR_ENTRY(w, i, ctx->sizeof_elem), GR_ENTRY(vec, i, ctx->sizeof_elem), d, ctx);
        status |= _gr_vec_content(cu, w, len, ctx);
        if (status == GR_SUCCESS && gr_is_one(cu, ctx) == T_FALSE)
        {
            flint_printf("FAIL: cofactor not primitive\n");
            gr_ctx_println(ctx);
            _gr_vec_print(vec, len, ctx); flint_printf("\n");
            gr_println(d, ctx);
            flint_abort();
        }

        /* content(c w) = canonical associate of c */
        status |= _gr_vec_mul_scalar(w, w, len, c, ctx);
        status |= _gr_vec_content(d, w, len, ctx);
        status |= gr_canonical_associate(cu, u, c, ctx);
        if (status == GR_SUCCESS && gr_equal(d, cu, ctx) == T_FALSE)
        {
            flint_printf("FAIL: content of a multiple\n");
            gr_ctx_println(ctx);
            _gr_vec_print(w, len, ctx); flint_printf("\n");
            gr_println(d, ctx);
            gr_println(cu, ctx);
            flint_abort();
        }

        tested += (status == GR_SUCCESS && len > 1);

cleanup:
        gr_heap_clear_vec(vec, len, ctx);
        gr_heap_clear_vec(w, len, ctx);
        gr_heap_clear(c, ctx);
        gr_heap_clear(d, ctx);
        gr_heap_clear(u, ctx);
        gr_heap_clear(cu, ctx);
        gr_ctx_clear(ctx);
    }

    if (tested < 10 * flint_test_multiplier())
    {
        flint_printf("FAIL: only %wd nontrivial cases\n", tested);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}

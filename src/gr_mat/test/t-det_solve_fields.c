/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq_poly.h"
#include "mpoly.h"
#include "gr_mat.h"
#include "gr_poly.h"

/* (declared in gr.h after mpoly.h and fmpq_poly.h, which the other tests
   of this module include after it) */
void gr_ctx_init_fmpz_mpoly_q(gr_ctx_t ctx, slong nvars, const ordering_t ord);
void gr_ctx_init_nf(gr_ctx_t ctx, const fmpq_poly_t poly);

/*
    The determinant and solving methods of fields with their own linear
    algebra (the rational function fields through fraction-free
    elimination over Z[t], the number fields), compared with the
    division-free determinant and checked by multiplication; also
    singular matrices (of random rank).
*/

TEST_FUNCTION_START(gr_mat_det_solve_fields, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t ctx;
        gr_mat_t A, X, B, AX;
        gr_ptr d1, d2;
        slong n, c, which;
        int status;

        which = n_randint(state, 4);
        if (which == 0)
            gr_ctx_init_fmpz_mpoly_q(ctx, 1, ORD_LEX);
        else if (which == 1)
            gr_ctx_init_fmpz_mpoly_q(ctx, 2, ORD_LEX);
        else
        {
            fmpq_poly_t m;
            fmpq_poly_init(m);
            /* x^2 - 2, x^4 + 1 */
            if (which == 2)
            {
                fmpq_poly_set_coeff_si(m, 2, 1);
                fmpq_poly_set_coeff_si(m, 0, -2);
            }
            else
            {
                fmpq_poly_set_coeff_si(m, 4, 1);
                fmpq_poly_set_coeff_si(m, 0, 1);
            }
            gr_ctx_init_nf(ctx, m);
            fmpq_poly_clear(m);
        }

        n = n_randint(state, (which <= 1) ? 7 : ((iter % 4 == 0) ? 20 : 12));
        c = n_randint(state, 3);

        gr_mat_init(A, n, n, ctx);
        gr_mat_init(B, n, c, ctx);
        gr_mat_init(X, n, c, ctx);
        gr_mat_init(AX, n, c, ctx);
        d1 = gr_heap_init(ctx);
        d2 = gr_heap_init(ctx);

        if (n_randint(state, 4) == 0)
            GR_MUST_SUCCEED(gr_mat_randrank(A, state, n_randint(state, n + 1), ctx));
        else
            GR_MUST_SUCCEED(gr_mat_randtest(A, state, ctx));
        GR_MUST_SUCCEED(gr_mat_randtest(B, state, ctx));

        status = gr_mat_det(d1, A, ctx);
        status |= gr_mat_det_berkowitz(d2, A, ctx);
        if (status == GR_SUCCESS && gr_equal(d1, d2, ctx) == T_FALSE)
        {
            flint_printf("FAIL: det\n");
            gr_ctx_println(ctx);
            flint_printf("A = "); gr_mat_print(A, ctx); flint_printf("\n");
            flint_printf("d1 = "); gr_println(d1, ctx);
            flint_printf("d2 = "); gr_println(d2, ctx);
            flint_abort();
        }

        status = gr_mat_nonsingular_solve(X, A, B, ctx);
        if (status == GR_SUCCESS)
        {
            GR_MUST_SUCCEED(gr_mat_mul(AX, A, X, ctx));
            if (gr_mat_equal(AX, B, ctx) == T_FALSE || gr_is_zero(d2, ctx) == T_TRUE)
            {
                flint_printf("FAIL: solve\n");
                gr_ctx_println(ctx);
                flint_printf("A = "); gr_mat_print(A, ctx); flint_printf("\n");
                flint_printf("B = "); gr_mat_print(B, ctx); flint_printf("\n");
                flint_printf("X = "); gr_mat_print(X, ctx); flint_printf("\n");
                flint_abort();
            }
        }
        else if (status == GR_DOMAIN)
        {
            if (gr_is_zero(d2, ctx) == T_FALSE)
            {
                flint_printf("FAIL: solve (singular)\n");
                gr_ctx_println(ctx);
                flint_printf("A = "); gr_mat_print(A, ctx); flint_printf("\n");
                flint_abort();
            }
        }
        else
        {
            flint_printf("FAIL: solve (status %d)\n", status);
            flint_abort();
        }

        gr_mat_clear(A, ctx);
        gr_mat_clear(B, ctx);
        gr_mat_clear(X, ctx);
        gr_mat_clear(AX, ctx);
        gr_heap_clear(d1, ctx);
        gr_heap_clear(d2, ctx);
        gr_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}

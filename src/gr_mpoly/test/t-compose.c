/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr_poly.h"
#include "fmpz_mat.h"
#include "mpoly.h"
#include "gr_mpoly.h"

/* A = P(x_0) */
static void
_set_poly(gr_mpoly_t A, const gr_poly_t P, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    ulong k;

    GR_MUST_SUCCEED(gr_mpoly_zero(A, ctx));
    for (k = 0; k < (ulong) P->length; k++)
        if (gr_is_zero(GR_ENTRY(P->coeffs, k, cctx->sizeof_elem), cctx) != T_TRUE)
            GR_MUST_SUCCEED(gr_mpoly_push_term_scalar_ui(A,
                        GR_ENTRY(P->coeffs, k, cctx->sizeof_elem), &k, ctx));
    gr_mpoly_sort_terms(A, ctx);
    GR_MUST_SUCCEED(gr_mpoly_combine_like_terms(A, ctx));
}

/* the Horner, geobucket and default compositions agree; composition with
   generators agrees with the renaming; univariate composition agrees with
   the composition followed by conversion when ctxAC has one variable */
TEST_FUNCTION_START(gr_mpoly_compose, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctxB, ctxAC;
        gr_mpoly_t A1, A2, A3, B;
        gr_mpoly_struct C[4], * Cp[4];
        slong c[4];
        slong i, nB, nAC;
        int s1, s2, s3;

        switch (n_randint(state, 3))
        {
            case 0: gr_ctx_init_fmpz(cctx); break;
            case 1: gr_ctx_init_fmpq(cctx); break;
            default: gr_ctx_init_random_finite_field(cctx, state); break;
        }

        nB = 1 + n_randint(state, 4);
        nAC = 1 + n_randint(state, 4);
        gr_mpoly_ctx_init(ctxB, cctx, nB, mpoly_ordering_randtest(state));
        gr_mpoly_ctx_init(ctxAC, cctx, nAC, mpoly_ordering_randtest(state));

        gr_mpoly_init(A1, ctxAC);
        gr_mpoly_init(A2, ctxAC);
        gr_mpoly_init(A3, ctxAC);
        gr_mpoly_init(B, ctxB);
        GR_MUST_SUCCEED(gr_mpoly_randtest_bits(B, state, 1 + n_randint(state, 12), 1 + n_randint(state, 4), ctxB));

        for (i = 0; i < nB; i++)
        {
            gr_mpoly_init(C + i, ctxAC);
            Cp[i] = C + i;
            GR_MUST_SUCCEED(gr_mpoly_randtest_bits(C + i, state,
                    n_randint(state, 3) ? 1 + n_randint(state, 2) : n_randint(state, 4),
                                            1 + n_randint(state, 4), ctxAC));
        }

        s1 = gr_mpoly_compose_gr_mpoly(A1, B, Cp, ctxB, ctxAC);
        s2 = gr_mpoly_compose_gr_mpoly_horner(A2, B, Cp, ctxB, ctxAC);
        s3 = gr_mpoly_compose_gr_mpoly_geobucket(A3, B, Cp, ctxB, ctxAC);

        if (s1 == GR_SUCCESS && s2 == GR_SUCCESS && s3 == GR_SUCCESS)
        {
            gr_mpoly_assert_canonical(A1, ctxAC);
            gr_mpoly_assert_canonical(A2, ctxAC);
            gr_mpoly_assert_canonical(A3, ctxAC);
            if (gr_mpoly_equal(A1, A2, ctxAC) == T_FALSE || gr_mpoly_equal(A1, A3, ctxAC) == T_FALSE)
            {
                flint_printf("FAIL: compositions differ\n");
                gr_ctx_println(cctx);
                flint_printf("B = "); gr_mpoly_print_pretty(B, ctxB); flint_printf("\n");
                fflush(stdout);
                flint_abort();
            }
        }

        /* generators */
        for (i = 0; i < nB; i++)
        {
            c[i] = n_randint(state, nAC + 1) - 1;
            if (c[i] < 0)
                GR_MUST_SUCCEED(gr_mpoly_zero(C + i, ctxAC));
            else
                GR_MUST_SUCCEED(gr_mpoly_gen(C + i, c[i], ctxAC));
        }

        s1 = gr_mpoly_compose_gr_mpoly(A1, B, Cp, ctxB, ctxAC);
        s2 = gr_mpoly_compose_gr_mpoly_gen(A2, B, c, ctxB, ctxAC);
        if (s1 == GR_SUCCESS && s2 == GR_SUCCESS)
        {
            gr_mpoly_assert_canonical(A2, ctxAC);
            if (gr_mpoly_equal(A1, A2, ctxAC) == T_FALSE)
            {
                flint_printf("FAIL: gen\n");
                gr_ctx_println(cctx);
                fflush(stdout);
                flint_abort();
            }
        }

        /* monomials by the matrix of the substitution (a random monomial
           or zero for each variable, coefficient one) */
        {
            fmpz_mat_t M;
            fmpz_mat_init(M, GR_MPOLY_MCTX(ctxAC)->nfields + 1, GR_MPOLY_MCTX(ctxB)->nfields);
            fmpz_mat_zero(M);
            for (i = 0; i < nB; i++)
            {
                if (n_randint(state, 4) == 0)
                {
                    GR_MUST_SUCCEED(gr_mpoly_zero(C + i, ctxAC));
                    mpoly_compose_mat_fill_column(M, NULL, 0, i, GR_MPOLY_MCTX(ctxB), GR_MPOLY_MCTX(ctxAC));
                }
                else
                {
                    do {
                        GR_MUST_SUCCEED(gr_mpoly_randtest_bits(C + i, state, 1, 1 + n_randint(state, 4), ctxAC));
                    } while (C[i].length != 1);
                    GR_MUST_SUCCEED(gr_one(C[i].coeffs, cctx));
                    mpoly_compose_mat_fill_column(M, C[i].exps, C[i].bits, i, GR_MPOLY_MCTX(ctxB), GR_MPOLY_MCTX(ctxAC));
                }
            }
            s1 = gr_mpoly_compose_gr_mpoly(A1, B, Cp, ctxB, ctxAC);
            s2 = _gr_mpoly_compose_mat(A2, B, M, ctxB, ctxAC);
            if (s1 == GR_SUCCESS && s2 == GR_SUCCESS)
            {
                gr_mpoly_assert_canonical(A2, ctxAC);
                if (gr_mpoly_equal(A1, A2, ctxAC) == T_FALSE)
                {
                    flint_printf("FAIL: compose_mat\n");
                    gr_ctx_println(cctx);
                    flint_abort();
                }
            }
            fmpz_mat_clear(M);
        }

        /* univariate */
        {
            gr_poly_struct P[4], * Pp[4];
            gr_poly_t R;
            gr_mpoly_ctx_t ctx1;

            gr_mpoly_ctx_init(ctx1, cctx, 1, ORD_LEX);
            for (i = 0; i < nB; i++)
            {
                gr_poly_init(P + i, cctx);
                Pp[i] = P + i;
                GR_MUST_SUCCEED(gr_poly_randtest(P + i, state, n_randint(state, 4), cctx));
                gr_mpoly_clear(C + i, ctxAC);
                gr_mpoly_init(C + i, ctx1);
                _set_poly(C + i, P + i, ctx1);
            }
            gr_poly_init(R, cctx);
            gr_mpoly_clear(A1, ctxAC);
            gr_mpoly_init(A1, ctx1);

            s1 = gr_mpoly_compose_gr_poly(R, B, Pp, ctxB);
            s2 = gr_mpoly_compose_gr_mpoly(A1, B, Cp, ctxB, ctx1);
            if (s1 == GR_SUCCESS && s2 == GR_SUCCESS)
            {
                gr_mpoly_t T;
                gr_mpoly_init(T, ctx1);
                _set_poly(T, R, ctx1);
                if (gr_mpoly_equal(T, A1, ctx1) == T_FALSE)
                {
                    flint_printf("FAIL: univariate\n");
                    gr_ctx_println(cctx);
                    fflush(stdout);
                    flint_abort();
                }
                gr_mpoly_clear(T, ctx1);
            }

            for (i = 0; i < nB; i++)
            {
                gr_poly_clear(P + i, cctx);
                gr_mpoly_clear(C + i, ctx1);
                gr_mpoly_init(C + i, ctxAC);
            }
            gr_poly_clear(R, cctx);
            gr_mpoly_clear(A1, ctx1);
            gr_mpoly_init(A1, ctxAC);
            gr_mpoly_ctx_clear(ctx1);
        }

        for (i = 0; i < nB; i++)
            gr_mpoly_clear(C + i, ctxAC);
        gr_mpoly_clear(A1, ctxAC);
        gr_mpoly_clear(A2, ctxAC);
        gr_mpoly_clear(A3, ctxAC);
        gr_mpoly_clear(B, ctxB);
        gr_mpoly_ctx_clear(ctxB);
        gr_mpoly_ctx_clear(ctxAC);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

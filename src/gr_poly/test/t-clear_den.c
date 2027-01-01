/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/
#include "test_helpers.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/* (declared in gr.h after mpoly.h, which the other tests of this module
   include after it) */
void gr_ctx_init_fmpz_mpoly_q(gr_ctx_t ctx, slong nvars, const ordering_t ord);

/* resultants and gcds through the fraction domain (Q, Q(t), Frac(Z[x])),
   against the algorithms over the field */
TEST_FUNCTION_START(gr_poly_clear_den, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K, Z;
        gr_poly_t A, B, C, G1, G2;
        gr_ptr r1, r2;
        int which = n_randint(state, 3), s1, s2;

        if (which == 0)
            gr_ctx_init_fmpq(K);
        else if (which == 1)
            gr_ctx_init_fmpz_mpoly_q(K, 1, ORD_LEX);
        else
        {
            gr_ctx_init_fmpz_poly(Z);
            gr_ctx_init_gr_fraction(K, Z, 0);
        }

        gr_poly_init(A, K);
        gr_poly_init(B, K);
        gr_poly_init(C, K);
        gr_poly_init(G1, K);
        gr_poly_init(G2, K);
        r1 = gr_heap_init(K);
        r2 = gr_heap_init(K);

        GR_MUST_SUCCEED(gr_poly_randtest(A, state, 1 + n_randint(state, 6), K));
        GR_MUST_SUCCEED(gr_poly_randtest(B, state, 1 + n_randint(state, 6), K));
        if (n_randint(state, 2))
        {
            GR_MUST_SUCCEED(gr_poly_randtest(C, state, 1 + n_randint(state, 3), K));
            GR_MUST_SUCCEED(gr_poly_mul(A, A, C, K));
            GR_MUST_SUCCEED(gr_poly_mul(B, B, C, K));
        }

        if (A->length >= B->length && B->length >= 1)
        {
            s1 = _gr_poly_resultant_clear_den(r1, A->coeffs, A->length, B->coeffs, B->length, K);
            s2 = _gr_poly_resultant_sylvester(r2, A->coeffs, A->length, B->coeffs, B->length, K);
            if (s1 == GR_SUCCESS && s2 == GR_SUCCESS && gr_equal(r1, r2, K) == T_FALSE)
            {
                flint_printf("FAIL: resultant (ring %d)\n", which);
                flint_abort();
            }

            /* xgcd: G = S A + T B with G the monic gcd */
            {
                gr_poly_t S, T, U;
                gr_poly_init(S, K);
                gr_poly_init(T, K);
                gr_poly_init(U, K);
                s1 = gr_poly_xgcd_wrapper((gr_method_poly_xgcd_op) _gr_poly_xgcd_clear_den, G1, S, T, A, B, K);
                s2 = gr_poly_gcd_wrapper((gr_method_poly_gcd_op) _gr_poly_gcd_euclidean, 1, G2, A, B, K);
                if (s1 == GR_SUCCESS && s2 == GR_SUCCESS)
                {
                    GR_MUST_SUCCEED(gr_poly_mul(U, S, A, K));
                    GR_MUST_SUCCEED(gr_poly_mul(S, T, B, K));
                    GR_MUST_SUCCEED(gr_poly_add(U, U, S, K));
                    if (gr_poly_equal(G1, G2, K) == T_FALSE || gr_poly_equal(U, G1, K) == T_FALSE)
                    {
                        flint_printf("FAIL: xgcd (ring %d)\n", which);
                        flint_abort();
                    }
                }
                gr_poly_clear(S, K);
                gr_poly_clear(T, K);
                gr_poly_clear(U, K);
            }

            s1 = gr_poly_gcd_wrapper((gr_method_poly_gcd_op) _gr_poly_gcd_clear_den, 1, G1, A, B, K);
            s2 = gr_poly_gcd_wrapper((gr_method_poly_gcd_op) _gr_poly_gcd_euclidean, 1, G2, A, B, K);
            if (s1 == GR_SUCCESS && s2 == GR_SUCCESS && gr_poly_equal(G1, G2, K) == T_FALSE)
            {
                flint_printf("FAIL: gcd (ring %d)\n", which);
                flint_abort();
            }
        }

        /* the multivariate resultant, in two variables */
        {
            gr_mpoly_ctx_t mctx;
            gr_mpoly_t P, Q, R1, R2;
            gr_mpoly_univar_t Pu, Qu;
            slong var = n_randint(state, 2);

            gr_mpoly_ctx_init(mctx, K, 2, mpoly_ordering_randtest(state));
            gr_mpoly_init(P, mctx);
            gr_mpoly_init(Q, mctx);
            gr_mpoly_init(R1, mctx);
            gr_mpoly_init(R2, mctx);
            gr_mpoly_univar_init(Pu, mctx);
            gr_mpoly_univar_init(Qu, mctx);
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(P, state, 1 + n_randint(state, 6), 4, mctx));
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(Q, state, 1 + n_randint(state, 6), 4, mctx));
            s1 = _gr_mpoly_resultant_clear_den(R1, P, Q, var, 0, mctx);
            s2 = gr_mpoly_to_univar(Pu, P, var, mctx);
            s2 |= gr_mpoly_to_univar(Qu, Q, var, mctx);
            if (s2 == GR_SUCCESS)
                s2 = gr_mpoly_univar_resultant(R2, Pu, Qu, mctx);
            if (s1 == GR_SUCCESS && s2 == GR_SUCCESS && gr_mpoly_equal(R1, R2, mctx) == T_FALSE)
            {
                flint_printf("FAIL: mpoly resultant (ring %d)\n", which);
                flint_abort();
            }
            gr_mpoly_univar_clear(Pu, mctx);
            gr_mpoly_univar_clear(Qu, mctx);
            gr_mpoly_clear(P, mctx);
            gr_mpoly_clear(Q, mctx);
            gr_mpoly_clear(R1, mctx);
            gr_mpoly_clear(R2, mctx);
            gr_mpoly_ctx_clear(mctx);
        }

        gr_heap_clear(r1, K);
        gr_heap_clear(r2, K);
        gr_poly_clear(A, K);
        gr_poly_clear(B, K);
        gr_poly_clear(C, K);
        gr_poly_clear(G1, K);
        gr_poly_clear(G2, K);
        gr_ctx_clear(K);
        if (which == 2)
            gr_ctx_clear(Z);
    }

    TEST_FUNCTION_END(state);
}

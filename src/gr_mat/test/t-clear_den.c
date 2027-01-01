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
#include "gr_mat.h"

/* (declared in gr.h after mpoly.h, which the other tests of this module
   include after it) */
void gr_ctx_init_fmpz_mpoly_q(gr_ctx_t ctx, slong nvars, const ordering_t ord);

/* linear algebra through the fraction domain (Q, Q(t), Q(t, u),
   Frac(Z[x])), against the algorithms over the field */
TEST_FUNCTION_START(gr_mat_clear_den, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K, Z;
        gr_ctx_struct * R;
        gr_mat_t A, B, X, Y, E1, E2;
        gr_poly_t p1, p2;
        gr_ptr d1, d2, num, den, t;
        slong n, m, r1, r2, i, j;
        int which = n_randint(state, 4), s1, s2;

        if (which == 0)
            gr_ctx_init_fmpq(K);
        else if (which == 1)
            gr_ctx_init_fmpz_mpoly_q(K, 1, ORD_LEX);
        else if (which == 2)
            gr_ctx_init_fmpz_mpoly_q(K, 2, mpoly_ordering_randtest(state));
        else
        {
            gr_ctx_init_fmpz_poly(Z);
            gr_ctx_init_gr_fraction(K, Z, 0);
        }

        R = gr_ctx_fraction_domain(K);
        if (R == NULL)
        {
            flint_printf("FAIL: no fraction domain\n");
            flint_abort();
        }

        n = n_randint(state, 6);
        m = 1 + n_randint(state, 3);
        gr_mat_init(A, n, n, K);
        gr_mat_init(B, n, m, K);
        gr_mat_init(X, n, m, K);
        gr_mat_init(Y, n, m, K);
        gr_mat_init(E1, n, n, K);
        gr_mat_init(E2, n, n, K);
        gr_poly_init(p1, K);
        gr_poly_init(p2, K);
        d1 = gr_heap_init(K);
        d2 = gr_heap_init(K);
        t = gr_heap_init(K);
        num = gr_heap_init(R);
        den = gr_heap_init(R);

        GR_MUST_SUCCEED(gr_mat_randtest(A, state, K));
        GR_MUST_SUCCEED(gr_mat_randtest(B, state, K));
        /* often singular */
        if (n >= 2 && n_randint(state, 3) == 0)
            for (j = 0; j < n; j++)
                GR_MUST_SUCCEED(gr_mul_si(gr_mat_entry_ptr(A, n - 1, j, K), gr_mat_entry_ptr(A, 0, j, K), -3, K));

        /* fractions round trip */
        if (n > 0)
        {
            GR_MUST_SUCCEED(gr_get_fraction(num, den, gr_mat_entry_srcptr(A, 0, 0, K), K));
            GR_MUST_SUCCEED(gr_set_fraction(t, num, den, K));
            if (gr_equal(t, gr_mat_entry_srcptr(A, 0, 0, K), K) == T_FALSE)
            {
                flint_printf("FAIL: get/set_fraction\n");
                flint_abort();
            }
        }

        s1 = gr_mat_det_clear_den(d1, A, K);
        s2 = gr_mat_det_berkowitz(d2, A, K);
        if (s1 == GR_SUCCESS && s2 == GR_SUCCESS && gr_equal(d1, d2, K) == T_FALSE)
        {
            flint_printf("FAIL: det (ring %d)\n", which);
            flint_abort();
        }

        s1 = gr_mat_nonsingular_solve_clear_den(X, A, B, K);
        s2 = gr_mat_nonsingular_solve_fflu(Y, A, B, K);
        if ((s1 == GR_SUCCESS && s2 == GR_SUCCESS && gr_mat_equal(X, Y, K) == T_FALSE) ||
            (s1 == GR_DOMAIN && s2 == GR_SUCCESS) || (s1 == GR_SUCCESS && s2 == GR_DOMAIN))
        {
            flint_printf("FAIL: solve (ring %d), %d %d\n", which, s1, s2);
            flint_abort();
        }

        s1 = gr_mat_rank_clear_den(&r1, A, K);
        s2 = gr_mat_rank_fflu(&r2, A, K);
        if (s1 == GR_SUCCESS && s2 == GR_SUCCESS && r1 != r2)
        {
            flint_printf("FAIL: rank (ring %d)\n", which);
            flint_abort();
        }

        s1 = gr_mat_rref_den_clear_den(&r1, E1, d1, A, K);
        s2 = gr_mat_rref_lu(&r2, E2, A, K);
        if (s1 == GR_SUCCESS)
        {
            /* E1 / d1 is the rref */
            for (i = 0; i < n; i++)
                for (j = 0; j < n; j++)
                    GR_MUST_SUCCEED(gr_div(gr_mat_entry_ptr(E1, i, j, K), gr_mat_entry_ptr(E1, i, j, K), d1, K));
        }
        if (s1 == GR_SUCCESS && s2 == GR_SUCCESS && (r1 != r2 || gr_mat_equal(E1, E2, K) == T_FALSE))
        {
            flint_printf("FAIL: rref (ring %d)\n", which);
            flint_abort();
        }

        s1 = gr_mat_charpoly_clear_den(p1, A, K);
        s2 = gr_mat_charpoly_berkowitz(p2, A, K);
        if (s1 == GR_SUCCESS && s2 == GR_SUCCESS && gr_poly_equal(p1, p2, K) == T_FALSE)
        {
            flint_printf("FAIL: charpoly (ring %d)\n", which);
            flint_abort();
        }

        /* the generic dispatch agrees too */
        s1 = gr_mat_det(d1, A, K);
        s2 = gr_mat_det_berkowitz(d2, A, K);
        if (s1 == GR_SUCCESS && s2 == GR_SUCCESS && gr_equal(d1, d2, K) == T_FALSE)
        {
            flint_printf("FAIL: gr_mat_det (ring %d)\n", which);
            flint_abort();
        }

        gr_heap_clear(d1, K);
        gr_heap_clear(d2, K);
        gr_heap_clear(t, K);
        gr_heap_clear(num, R);
        gr_heap_clear(den, R);
        gr_poly_clear(p1, K);
        gr_poly_clear(p2, K);
        gr_mat_clear(A, K);
        gr_mat_clear(B, K);
        gr_mat_clear(X, K);
        gr_mat_clear(Y, K);
        gr_mat_clear(E1, K);
        gr_mat_clear(E2, K);
        gr_ctx_clear(K);
        if (which == 3)
            gr_ctx_clear(Z);
    }

    TEST_FUNCTION_END(state);
}

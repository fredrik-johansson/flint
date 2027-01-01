/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr_mat.h"
#include "tca.h"

/*
    Determinants and linear systems over the towers of transcendental
    generators (computed over Q(t) by fraction-free elimination over
    Z[t]) and over number fields of one generator (the modular
    determinant of nf for large matrices), compared with the
    division-free determinant and checked by multiplication; matrices of
    random rank.
*/

TEST_FUNCTION_START(tca_mat_transcendental, state)
{
    gr_ctx_t QQ, K;
    gr_ptr gens, agens;
    slong iter, ngens = 4;

    gr_ctx_init_fmpq(QQ);
    gr_ctx_init_tca(K, QQ, 0);
    gens = gr_heap_init_vec(ngens, K);
    GR_MUST_SUCCEED(gr_pi(gens, K));
    GR_MUST_SUCCEED(gr_one(GR_ENTRY(gens, 1, K->sizeof_elem), K));
    GR_MUST_SUCCEED(gr_exp(GR_ENTRY(gens, 1, K->sizeof_elem), GR_ENTRY(gens, 1, K->sizeof_elem), K));
    GR_MUST_SUCCEED(gr_set_ui(GR_ENTRY(gens, 2, K->sizeof_elem), 2, K));
    GR_MUST_SUCCEED(gr_log(GR_ENTRY(gens, 2, K->sizeof_elem), GR_ENTRY(gens, 2, K->sizeof_elem), K));
    GR_MUST_SUCCEED(gr_add_ui(GR_ENTRY(gens, 3, K->sizeof_elem), gens, 1, K));
    GR_MUST_SUCCEED(gr_inv(GR_ENTRY(gens, 3, K->sizeof_elem), GR_ENTRY(gens, 3, K->sizeof_elem), K));
    /* 2^(1/3), 2^(2/3) */
    agens = gr_heap_init_vec(2, K);
    GR_MUST_SUCCEED(gr_set_str(agens, "2^(1/3)", K));
    GR_MUST_SUCCEED(gr_sqr(GR_ENTRY(agens, 1, K->sizeof_elem), agens, K));

    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        gr_mat_t A, B, X, AX, T;
        gr_ptr d1, d2, c, G;
        slong n, m, i, j, k, rank, used = 1 + n_randint(state, ngens);
        int status, alg = n_randint(state, 2);

        G = alg ? agens : gens;
        if (alg)
            used = 2;
        n = alg ? n_randint(state, 15) : n_randint(state, 9);
        m = n_randint(state, 3);
        gr_mat_init(A, n, n, K);
        gr_mat_init(T, n, n, K);
        gr_mat_init(B, n, m, K);
        gr_mat_init(X, n, m, K);
        gr_mat_init(AX, n, m, K);
        d1 = gr_heap_init(K);
        d2 = gr_heap_init(K);
        c = gr_heap_init(K);

        /* A = (sum of rank-one products) of random rank */
        rank = (n_randint(state, 3) == 0) ? n_randint(state, n + 1) : n;
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
            {
                GR_MUST_SUCCEED(gr_set_si(c, (slong) n_randint(state, 7) - 3, K));
                for (k = 0; k < used; k++)
                    if (n_randint(state, 2))
                        GR_MUST_SUCCEED(gr_addmul_si(c, GR_ENTRY(G, k, K->sizeof_elem), (slong) n_randint(state, 5) - 2, K));
                GR_MUST_SUCCEED(gr_set(gr_mat_entry_ptr(T, i, j, K), c, K));
            }
        if (rank < n)
        {
            /* the rows beyond the rank: combinations of the first ones */
            for (i = rank; i < n; i++)
                for (j = 0; j < n; j++)
                {
                    GR_MUST_SUCCEED(gr_zero(gr_mat_entry_ptr(T, i, j, K), K));
                    for (k = 0; k < rank; k++)
                        GR_MUST_SUCCEED(gr_addmul_si(gr_mat_entry_ptr(T, i, j, K), gr_mat_entry_srcptr(T, k, j, K), k + i, K));
                }
        }
        GR_MUST_SUCCEED(gr_mat_set(A, T, K));
        for (i = 0; i < n; i++)
            for (j = 0; j < m; j++)
                GR_MUST_SUCCEED(gr_set_si(gr_mat_entry_ptr(B, i, j, K), (slong) n_randint(state, 7) - 3, K));

        status = gr_mat_det(d1, A, K);
        status |= gr_mat_det_berkowitz(d2, A, K);
        if (status == GR_SUCCESS && gr_equal(d1, d2, K) == T_FALSE)
        {
            flint_printf("FAIL: det\n");
            flint_printf("A = "); gr_mat_print(A, K); flint_printf("\n");
            flint_printf("d1 = "); gr_println(d1, K);
            flint_printf("d2 = "); gr_println(d2, K);
            flint_abort();
        }

        status = gr_mat_nonsingular_solve(X, A, B, K);
        if (status == GR_SUCCESS)
        {
            GR_MUST_SUCCEED(gr_mat_mul(AX, A, X, K));
            if (gr_mat_equal(AX, B, K) == T_FALSE || gr_is_zero(d2, K) == T_TRUE)
            {
                flint_printf("FAIL: solve\n");
                flint_printf("A = "); gr_mat_print(A, K); flint_printf("\n");
                flint_abort();
            }
        }
        else if (status == GR_DOMAIN && gr_is_zero(d2, K) == T_FALSE)
        {
            flint_printf("FAIL: solve (singular)\n");
            flint_printf("A = "); gr_mat_print(A, K); flint_printf("\n");
            flint_abort();
        }

        gr_mat_clear(A, K);
        gr_mat_clear(T, K);
        gr_mat_clear(B, K);
        gr_mat_clear(X, K);
        gr_mat_clear(AX, K);
        gr_heap_clear(d1, K);
        gr_heap_clear(d2, K);
        gr_heap_clear(c, K);
    }

    gr_heap_clear_vec(gens, ngens, K);
    gr_heap_clear_vec(agens, 2, K);
    gr_ctx_clear(K);
    gr_ctx_clear(QQ);

    TEST_FUNCTION_END(state);
}

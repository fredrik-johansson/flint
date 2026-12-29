/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "gr.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mat.h"
#include "gr_mpoly.h"

/* The packed vector kernels against the fq_nmod ring of the same field. */
static void
_packed_check_kernels(gr_ctx_t K, gr_ctx_t F, flint_rand_t state)
{
    slong len1 = n_randint(state, 30), len2 = n_randint(state, 30);
    slong n = n_randint(state, 70), len = FLINT_MIN(len1, len2);
    gr_ptr a, b, c, ka, kb, kc, kc2;
    gr_ptr s, ks, ks2;
    int status = GR_SUCCESS;

    GR_TMP_INIT_VEC(a, len1, F);
    GR_TMP_INIT_VEC(b, len2, F);
    GR_TMP_INIT_VEC(c, n + 1, F);
    GR_TMP_INIT_VEC(ka, len1, K);
    GR_TMP_INIT_VEC(kb, len2, K);
    GR_TMP_INIT_VEC(kc, n + 1, K);
    GR_TMP_INIT_VEC(kc2, n + 1, K);
    GR_TMP_INIT(s, F);
    GR_TMP_INIT2(ks, ks2, K);

    status |= _gr_vec_randtest(a, state, len1, F);
    status |= _gr_vec_randtest(b, state, len2, F);
    status |= _gr_vec_set_other(ka, a, F, len1, K);
    status |= _gr_vec_set_other(kb, b, F, len2, K);

    /* dot products, and with an initial value subtracted */
    status |= _gr_vec_dot(s, NULL, 0, a, b, len, F);
    status |= _gr_vec_dot(ks, NULL, 0, ka, kb, len, K);
    status |= gr_set_other(ks2, s, F, K);
    if (status == GR_SUCCESS && gr_equal(ks, ks2, K) != T_TRUE)
    {
        flint_printf("FAIL: vec_dot\n");
        flint_abort();
    }

    status |= _gr_vec_dot_rev(s, len1 > 0 ? a : NULL, 1, a, b, len, F);
    status |= _gr_vec_dot_rev(ks, len1 > 0 ? ka : NULL, 1, ka, kb, len, K);
    status |= gr_set_other(ks2, s, F, K);
    if (status == GR_SUCCESS && gr_equal(ks, ks2, K) != T_TRUE)
    {
        flint_printf("FAIL: vec_dot_rev\n");
        flint_abort();
    }

    /* truncated polynomial products */
    /* _gr_poly_mullow wants 0 < n <= len1 + len2 - 1 */
    if (len1 > 0 && len2 > 0 && n > 0)
    {
        slong n0 = n;

        n = FLINT_MIN(n0, len1 + len2 - 1);
        status |= _gr_poly_mullow(c, a, len1, b, len2, n, F);
        status |= _gr_poly_mullow(kc, ka, len1, kb, len2, n, K);
        status |= _gr_vec_set_other(kc2, c, F, n, K);
        if (status == GR_SUCCESS && _gr_vec_equal(kc, kc2, n, K) != T_TRUE)
        {
            flint_printf("FAIL: poly_mullow, len1 = %wd, len2 = %wd, n = %wd\n", len1, len2, n);
            flint_abort();
        }

        n = FLINT_MIN(n0, 2 * len1 - 1);
        status |= _gr_poly_mullow(c, a, len1, a, len1, n, F);
        status |= _gr_poly_mullow(kc, ka, len1, ka, len1, n, K);
        status |= _gr_vec_set_other(kc2, c, F, n, K);
        if (status == GR_SUCCESS && _gr_vec_equal(kc, kc2, n, K) != T_TRUE)
        {
            flint_printf("FAIL: poly_mullow, squaring, len1 = %wd, n = %wd\n", len1, n);
            flint_abort();
        }

        n = n0;
    }

    /* matrix products, with aliasing */
    {
        slong r = n_randint(state, 12), m = n_randint(state, 12), c = n_randint(state, 12);
        gr_mat_t A, B, C, KA, KB, KC, KC2;

        gr_mat_init(A, r, m, F); gr_mat_init(B, m, c, F); gr_mat_init(C, r, c, F);
        gr_mat_init(KA, r, m, K); gr_mat_init(KB, m, c, K);
        gr_mat_init(KC, r, c, K); gr_mat_init(KC2, r, c, K);

        status |= gr_mat_randtest(A, state, F);
        status |= gr_mat_randtest(B, state, F);
        status |= gr_mat_set_gr_mat_other(KA, A, F, K);
        status |= gr_mat_set_gr_mat_other(KB, B, F, K);
        status |= gr_mat_mul(C, A, B, F);
        status |= gr_mat_mul(KC, KA, KB, K);
        status |= gr_mat_set_gr_mat_other(KC2, C, F, K);

        if (status == GR_SUCCESS && gr_mat_equal(KC, KC2, K) != T_TRUE)
        {
            flint_printf("FAIL: mat_mul %wd x %wd x %wd\n", r, m, c);
            flint_abort();
        }

        if (m == c)
        {
            status |= gr_mat_mul(KA, KA, KB, K);
            if (status == GR_SUCCESS && gr_mat_equal(KA, KC2, K) != T_TRUE)
            {
                flint_printf("FAIL: mat_mul aliasing\n");
                flint_abort();
            }
        }

        gr_mat_clear(A, F); gr_mat_clear(B, F); gr_mat_clear(C, F);
        gr_mat_clear(KA, K); gr_mat_clear(KB, K);
        gr_mat_clear(KC, K); gr_mat_clear(KC2, K);
    }

    if (status != GR_SUCCESS)
    {
        flint_printf("FAIL: unexpected failure\n");
        flint_abort();
    }

    GR_TMP_CLEAR_VEC(a, len1, F);
    GR_TMP_CLEAR_VEC(b, len2, F);
    GR_TMP_CLEAR_VEC(c, n + 1, F);
    GR_TMP_CLEAR_VEC(ka, len1, K);
    GR_TMP_CLEAR_VEC(kb, len2, K);
    GR_TMP_CLEAR_VEC(kc, n + 1, K);
    GR_TMP_CLEAR_VEC(kc2, n + 1, K);
    GR_TMP_CLEAR(s, F);
    GR_TMP_CLEAR2(ks, ks2, K);
}

TEST_FUNCTION_START(gr_fq_nmod_packed, state)
{
    gr_ctx_t K, F;
    ulong p;
    slong d;
    slong iter;
    int flags = GR_TEST_ALWAYS_ABLE;

    for (iter = 0; iter < 30; iter++)
    {
        p = n_randprime(state, 2 + n_randint(state, FLINT_BITS - 1), 0);
        d = 1 + n_randint(state, 5);
        gr_ctx_init_fq_nmod_packed(K, p, d, "a");
        gr_test_ring(K, 100, flags);
        gr_ctx_clear(K);
    }

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        p = n_randtest_prime(state, 0);
        d = 1 + n_randint(state, 7);
        gr_ctx_init_fq_nmod(F, p, d, "a");
        /* the same field, by reference */
        _gr_ctx_init_fq_nmod_packed_from_ref(K, GR_CTX_DATA_AS_PTR(F));
        _packed_check_kernels(K, F, state);
        gr_ctx_clear(F);
    }

    TEST_FUNCTION_END(state);
}

/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mat.h"

/*
    Linear algebra over a field K = Frac(R) through the domain R
    (gr_ctx_fraction_domain): the denominators are cleared, the
    fraction-free algorithms run over R, whose exact divisions replace the
    normalizations (by gcds) that every operation over K does, and the
    results are converted back.
*/

/* whether to go through the fraction domain for r x c matrices: from
   size 5 over Q, and from size cutoff otherwise (the crossovers measured
   over Q, Q(t), Q(t, u) and Frac(Z[x]) with random entries of degree 1:
   2 for solving, 3 for the rest) */
int
_gr_mat_clear_den_suits(slong r, slong c, slong cutoff, gr_ctx_t K)
{
    gr_ctx_struct * R = gr_ctx_fraction_domain(K);

    /* fraction-free elimination needs exact arithmetic */
    if (R == NULL || gr_ctx_is_exact(R) != T_TRUE)
        return 0;

    return FLINT_MIN(r, c) >= ((R->which_ring == GR_CTX_FMPZ) ? 5 : cutoff);
}

/* M = D A and N = D B over R, with D the diagonal matrix of the lcms L[i]
   of the denominators of the rows of [A | B] (B may be NULL) */
static int
_gr_mat_clear_den_rows(gr_mat_t M, gr_mat_t N, gr_ptr L, const gr_mat_t A,
                                        const gr_mat_t B, gr_ctx_t K)
{
    gr_ctx_struct * R = gr_ctx_fraction_domain(K);
    slong i, j, r = A->r, c = A->c, cb = (B == NULL) ? 0 : B->c;
    slong szK = K->sizeof_elem, szR = R->sizeof_elem;
    gr_ptr row, nrow;
    int status = GR_SUCCESS;

    /* (shallow copies of the entries: raw memory) */
    row = flint_malloc(FLINT_MAX(c + cb, 1) * szK);
    nrow = gr_heap_init_vec(c + cb, R);

    for (i = 0; i < r && status == GR_SUCCESS; i++)
    {
        for (j = 0; j < c; j++)
            gr_set_shallow(GR_ENTRY(row, j, szK), gr_mat_entry_srcptr(A, i, j, K), K);
        for (j = 0; j < cb; j++)
            gr_set_shallow(GR_ENTRY(row, c + j, szK), gr_mat_entry_srcptr(B, i, j, K), K);

        status |= _gr_vec_get_fraction_common(nrow, GR_ENTRY(L, i, szR), row, c + cb, K);

        for (j = 0; j < c; j++)
            gr_swap(gr_mat_entry_ptr(M, i, j, R), GR_ENTRY(nrow, j, szR), R);
        for (j = 0; j < cb; j++)
            gr_swap(gr_mat_entry_ptr(N, i, j, R), GR_ENTRY(nrow, c + j, szR), R);
    }

    flint_free(row);
    gr_heap_clear_vec(nrow, c + cb, R);
    return status;
}

int
gr_mat_det_clear_den(gr_ptr res, const gr_mat_t A, gr_ctx_t K)
{
    gr_ctx_struct * R = gr_ctx_fraction_domain(K);
    slong i, n = A->r;
    gr_mat_t M;
    gr_ptr L, d, p;
    int status;

    if (R == NULL)
        return GR_UNABLE;
    if (n != A->c)
        return GR_DOMAIN;

    gr_mat_init(M, n, n, R);
    L = gr_heap_init_vec(n, R);
    GR_TMP_INIT2(d, p, R);

    status = _gr_mat_clear_den_rows(M, NULL, L, A, NULL, K);
    if (status == GR_SUCCESS)
        status = gr_mat_det(d, M, R);
    if (status == GR_SUCCESS)
    {
        status |= gr_one(p, R);
        for (i = 0; i < n; i++)
            status |= gr_mul(p, p, GR_ENTRY(L, i, R->sizeof_elem), R);
        status |= gr_set_fraction(res, d, p, K);
    }

    GR_TMP_CLEAR2(d, p, R);
    gr_heap_clear_vec(L, n, R);
    gr_mat_clear(M, R);
    return status;
}

int
gr_mat_nonsingular_solve_clear_den(gr_mat_t X, const gr_mat_t A, const gr_mat_t B, gr_ctx_t K)
{
    gr_ctx_struct * R = gr_ctx_fraction_domain(K);
    slong i, j, n = A->r, m = B->c;
    gr_mat_t M, N, Y;
    gr_ptr L, den;
    int status;

    if (R == NULL)
        return GR_UNABLE;
    if (n != A->c || B->r != n || X->r != n || X->c != m)
        return GR_DOMAIN;
    if (n == 0)
        return GR_SUCCESS;

    gr_mat_init(M, n, n, R);
    gr_mat_init(N, n, m, R);
    gr_mat_init(Y, n, m, R);
    L = gr_heap_init_vec(n, R);
    GR_TMP_INIT(den, R);

    status = _gr_mat_clear_den_rows(M, N, L, A, B, K);
    if (status == GR_SUCCESS)
        status = gr_mat_nonsingular_solve_den_fflu(Y, den, M, N, R);
    for (i = 0; i < n && status == GR_SUCCESS; i++)
        for (j = 0; j < m && status == GR_SUCCESS; j++)
            status |= gr_set_fraction(gr_mat_entry_ptr(X, i, j, K), gr_mat_entry_srcptr(Y, i, j, R), den, K);

    GR_TMP_CLEAR(den, R);
    gr_heap_clear_vec(L, n, R);
    gr_mat_clear(M, R);
    gr_mat_clear(N, R);
    gr_mat_clear(Y, R);
    return status;
}

int
gr_mat_rank_clear_den(slong * rank, const gr_mat_t A, gr_ctx_t K)
{
    gr_ctx_struct * R = gr_ctx_fraction_domain(K);
    gr_mat_t M;
    gr_ptr L;
    int status;

    if (R == NULL)
        return GR_UNABLE;

    gr_mat_init(M, A->r, A->c, R);
    L = gr_heap_init_vec(A->r, R);
    status = _gr_mat_clear_den_rows(M, NULL, L, A, NULL, K);
    if (status == GR_SUCCESS)
        status = gr_mat_rank_fflu(rank, M, R);
    gr_heap_clear_vec(L, A->r, R);
    gr_mat_clear(M, R);
    return status;
}

/* B = the rref of A, den = 1 (the rows are scaled freely) */
int
gr_mat_rref_den_clear_den(slong * res_rank, gr_mat_t B, gr_ptr den, const gr_mat_t A, gr_ctx_t K)
{
    gr_ctx_struct * R = gr_ctx_fraction_domain(K);
    slong i, j;
    gr_mat_t M, E;
    gr_ptr L, d;
    int status;

    if (R == NULL)
        return GR_UNABLE;

    gr_mat_init(M, A->r, A->c, R);
    gr_mat_init(E, A->r, A->c, R);
    L = gr_heap_init_vec(A->r, R);
    GR_TMP_INIT(d, R);

    status = _gr_mat_clear_den_rows(M, NULL, L, A, NULL, K);
    if (status == GR_SUCCESS)
        status = gr_mat_rref_den_fflu(res_rank, E, d, M, R);
    for (i = 0; i < A->r && status == GR_SUCCESS; i++)
        for (j = 0; j < A->c && status == GR_SUCCESS; j++)
            status |= gr_set_fraction(gr_mat_entry_ptr(B, i, j, K), gr_mat_entry_srcptr(E, i, j, R), d, K);
    if (status == GR_SUCCESS)
        status |= gr_one(den, K);

    GR_TMP_CLEAR(d, R);
    gr_heap_clear_vec(L, A->r, R);
    gr_mat_clear(M, R);
    gr_mat_clear(E, R);
    return status;
}

/* the charpoly of A = M / d (d the lcm of all the denominators) is
   d^(-n) charpoly(M)(d x), charpoly(M) computed over R */
int
_gr_mat_charpoly_clear_den(gr_ptr res, const gr_mat_t A, gr_ctx_t K)
{
    gr_ctx_struct * R = gr_ctx_fraction_domain(K);
    slong i, j, n = A->r, szK = K->sizeof_elem, szR;
    gr_mat_t M;
    gr_ptr v, nv, d, cp, p;
    int status;

    if (R == NULL)
        return GR_UNABLE;
    if (n != A->c)
        return GR_DOMAIN;

    szR = R->sizeof_elem;
    gr_mat_init(M, n, n, R);
    v = flint_malloc(FLINT_MAX(n * n, 1) * szK);
    nv = gr_heap_init_vec(n * n, R);
    cp = gr_heap_init_vec(n + 1, R);
    GR_TMP_INIT2(d, p, R);

    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            gr_set_shallow(GR_ENTRY(v, i * n + j, szK), gr_mat_entry_srcptr(A, i, j, K), K);
    status = _gr_vec_get_fraction_common(nv, d, v, n * n, K);
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            gr_swap(gr_mat_entry_ptr(M, i, j, R), GR_ENTRY(nv, i * n + j, szR), R);

    if (status == GR_SUCCESS)
        status = _gr_mat_charpoly(cp, M, R);

    /* coefficient k: cp[k] / d^(n - k) */
    status |= gr_one(p, R);
    for (i = n; i >= 0 && status == GR_SUCCESS; i--)
    {
        status |= gr_set_fraction(GR_ENTRY(res, i, szK), GR_ENTRY(cp, i, szR), p, K);
        status |= gr_mul(p, p, d, R);
    }

    GR_TMP_CLEAR2(d, p, R);
    gr_heap_clear_vec(cp, n + 1, R);
    gr_heap_clear_vec(nv, n * n, R);
    flint_free(v);
    gr_mat_clear(M, R);
    return status;
}

int
gr_mat_charpoly_clear_den(gr_poly_t cp, const gr_mat_t A, gr_ctx_t K)
{
    int status;

    if (A->r != A->c)
        return GR_DOMAIN;

    gr_poly_fit_length(cp, A->r + 1, K);
    _gr_poly_set_length(cp, A->r + 1, K);
    status = _gr_mat_charpoly_clear_den(cp->coeffs, A, K);
    _gr_poly_normalise(cp, K);
    return status;
}

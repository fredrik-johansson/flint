/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Bivariate factorization over a finite field K, after
    n_bpoly_mod_factor_smprime (Daniel Schultz): A in K[y][x], separable in
    x, is evaluated at y = alpha for a few alpha, the best univariate
    factorization is lifted to K[[y - alpha]][x] by a Hensel tree, the
    combinations of lifted factors that can be true factors are found by
    lattice reduction against the CLD bounds of A (van Hoeij), and the
    true factors are recovered by Zassenhaus recombination of these.
*/

#include "longlong.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly_factor.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mat.h"
#include "gr_mpoly.h"

/* dense bivariate polynomials: coeffs[i] in K[y] is the coefficient of x^i */
typedef struct
{
    gr_poly_struct * coeffs;
    slong alloc;
    slong length;
}
_bp_struct;

typedef _bp_struct _bp_t[1];

static void
_bp_init(_bp_t A)
{
    A->coeffs = NULL;
    A->alloc = 0;
    A->length = 0;
}

static void
_bp_clear(_bp_t A, gr_ctx_t K)
{
    slong i;
    for (i = 0; i < A->alloc; i++)
        gr_poly_clear(A->coeffs + i, K);
    flint_free(A->coeffs);
}

static void
_bp_fit_length(_bp_t A, slong len, gr_ctx_t K)
{
    slong i;

    if (len <= A->alloc)
        return;

    len = FLINT_MAX(len, 2 * A->alloc);
    A->coeffs = flint_realloc(A->coeffs, len * sizeof(gr_poly_struct));
    for (i = A->alloc; i < len; i++)
        gr_poly_init(A->coeffs + i, K);
    A->alloc = len;
}

static void
_bp_swap(_bp_t A, _bp_t B)
{
    FLINT_SWAP(_bp_struct, *A, *B);
}

static void
_bp_normalise(_bp_t A)
{
    while (A->length > 0 && A->coeffs[A->length - 1].length == 0)
        A->length--;
}

/* the length in y */
static slong
_bp_ylen(const _bp_t A)
{
    slong i, n = 0;
    for (i = 0; i < A->length; i++)
        n = FLINT_MAX(n, A->coeffs[i].length);
    return n;
}

static int
_bp_set(_bp_t A, const _bp_t B, gr_ctx_t K)
{
    slong i;
    int status = GR_SUCCESS;

    if (A == B)
        return GR_SUCCESS;

    _bp_fit_length(A, B->length, K);
    for (i = 0; i < B->length; i++)
        status |= gr_poly_set(A->coeffs + i, B->coeffs + i, K);
    A->length = B->length;
    return status;
}

static int
_bp_one(_bp_t A, gr_ctx_t K)
{
    _bp_fit_length(A, 1, K);
    A->length = 1;
    return gr_poly_one(A->coeffs + 0, K);
}

/* A = the univariate polynomial B in x */
static int
_bp_set_poly_gen0(_bp_t A, const gr_poly_t B, gr_ctx_t K)
{
    slong i, sz = K->sizeof_elem;
    int status = GR_SUCCESS;

    _bp_fit_length(A, B->length, K);
    for (i = 0; i < B->length; i++)
        status |= gr_poly_set_scalar(A->coeffs + i, GR_ENTRY(B->coeffs, i, sz), K);
    A->length = B->length;
    _bp_normalise(A);
    return status;
}

/* A = the univariate polynomial B in y */
static int
_bp_set_poly_gen1(_bp_t A, const gr_poly_t B, gr_ctx_t K)
{
    _bp_fit_length(A, 1, K);
    A->length = 1;
    return gr_poly_set(A->coeffs + 0, B, K);
}

/* the coefficients in y truncated to order */
static int
_bp_truncate_y(_bp_t A, slong order, gr_ctx_t K)
{
    slong i;
    int status = GR_SUCCESS;
    for (i = 0; i < A->length; i++)
        status |= gr_poly_truncate(A->coeffs + i, A->coeffs + i, order, K);
    _bp_normalise(A);
    return status;
}

static int
_bp_add(_bp_t A, const _bp_t B, const _bp_t C, gr_ctx_t K)
{
    slong i, n = FLINT_MAX(B->length, C->length);
    int status = GR_SUCCESS;

    _bp_fit_length(A, n, K);
    for (i = 0; i < n; i++)
    {
        if (i < B->length && i < C->length)
            status |= gr_poly_add(A->coeffs + i, B->coeffs + i, C->coeffs + i, K);
        else if (i < B->length)
            status |= gr_poly_set(A->coeffs + i, B->coeffs + i, K);
        else
            status |= gr_poly_set(A->coeffs + i, C->coeffs + i, K);
    }
    A->length = n;
    _bp_normalise(A);
    return status;
}

static int
_bp_sub(_bp_t A, const _bp_t B, const _bp_t C, gr_ctx_t K)
{
    slong i, n = FLINT_MAX(B->length, C->length);
    int status = GR_SUCCESS;

    _bp_fit_length(A, n, K);
    for (i = 0; i < n; i++)
    {
        if (i < B->length && i < C->length)
            status |= gr_poly_sub(A->coeffs + i, B->coeffs + i, C->coeffs + i, K);
        else if (i < B->length)
            status |= gr_poly_set(A->coeffs + i, B->coeffs + i, K);
        else
            status |= gr_poly_neg(A->coeffs + i, C->coeffs + i, K);
    }
    A->length = n;
    _bp_normalise(A);
    return status;
}

/*
    C = A B truncated to order in y (order < 0: not truncated), by Kronecker
    substitution x = z^D into one univariate product.
*/
static int
_bp_mul_series(_bp_t C, const _bp_t A, const _bp_t B, slong order, gr_ctx_t K)
{
    slong i, D, ya, yb, ylen, lenA, lenB, lenC, sz = K->sizeof_elem;
    gr_ptr a, b, c;
    _bp_t T;
    int status = GR_SUCCESS;

    if (A->length == 0 || B->length == 0)
    {
        C->length = 0;
        return GR_SUCCESS;
    }

    ya = _bp_ylen(A);
    yb = _bp_ylen(B);
    if (order >= 0)
    {
        ya = FLINT_MIN(ya, order);
        yb = FLINT_MIN(yb, order);
    }

    if (ya == 0 || yb == 0)
    {
        C->length = 0;
        return GR_SUCCESS;
    }

    D = ya + yb - 1;
    ylen = (order >= 0) ? FLINT_MIN(D, order) : D;

    lenA = (A->length - 1) * D + ya;
    lenB = (B->length - 1) * D + yb;
    lenC = lenA + lenB - 1;

    GR_TMP_INIT_VEC(a, lenA + lenB + lenC, K);
    b = GR_ENTRY(a, lenA, sz);
    c = GR_ENTRY(b, lenB, sz);

    for (i = 0; i < A->length; i++)
        status |= _gr_vec_set(GR_ENTRY(a, i * D, sz), A->coeffs[i].coeffs,
                                    FLINT_MIN(A->coeffs[i].length, ya), K);
    for (i = 0; i < B->length; i++)
        status |= _gr_vec_set(GR_ENTRY(b, i * D, sz), B->coeffs[i].coeffs,
                                    FLINT_MIN(B->coeffs[i].length, yb), K);

    if (lenA >= lenB)
        status |= _gr_poly_mul(c, a, lenA, b, lenB, K);
    else
        status |= _gr_poly_mul(c, b, lenB, a, lenA, K);

    _bp_init(T);
    _bp_fit_length(T, A->length + B->length - 1, K);
    for (i = 0; i < A->length + B->length - 1; i++)
    {
        slong n = FLINT_MIN(ylen, lenC - i * D);
        gr_poly_fit_length(T->coeffs + i, n, K);
        status |= _gr_vec_set(T->coeffs[i].coeffs, GR_ENTRY(c, i * D, sz), n, K);
        _gr_poly_set_length(T->coeffs + i, n, K);
        _gr_poly_normalise(T->coeffs + i, K);
    }
    T->length = A->length + B->length - 1;
    _bp_normalise(T);
    _bp_swap(C, T);
    _bp_clear(T, K);

    GR_TMP_CLEAR_VEC(a, lenA + lenB + lenC, K);
    return status;
}

static int
_bp_mul(_bp_t C, const _bp_t A, const _bp_t B, gr_ctx_t K)
{
    return _bp_mul_series(C, A, B, -1, K);
}

/*
    Q, R with A = Q B + R mod y^order, deg_x R < deg_x B, for B with a
    leading coefficient invertible mod y
*/
static int
_bp_divrem_series(_bp_t Q, _bp_t R, const _bp_t A, const _bp_t B,
                                                slong order, gr_ctx_t K)
{
    slong i, j, Blen = B->length;
    gr_poly_t lcinv, q, t;
    _bp_t T;
    int monic, status = GR_SUCCESS;

    gr_poly_init(lcinv, K);
    gr_poly_init(q, K);
    gr_poly_init(t, K);
    _bp_init(T);

    monic = (gr_poly_is_one(B->coeffs + Blen - 1, K) == T_TRUE);
    if (!monic)
        status |= gr_poly_inv_series(lcinv, B->coeffs + Blen - 1, order, K);

    status |= _bp_set(T, A, K);
    status |= _bp_truncate_y(T, order, K);

    Q->length = 0;
    if (T->length >= Blen)
    {
        _bp_fit_length(Q, T->length - Blen + 1, K);
        for (i = 0; i < T->length - Blen + 1; i++)
            status |= gr_poly_zero(Q->coeffs + i, K);
        Q->length = T->length - Blen + 1;
    }

    for (i = T->length - 1; i >= Blen - 1 && status == GR_SUCCESS; i--)
    {
        if (monic)
            status |= gr_poly_set(q, T->coeffs + i, K);
        else
            status |= gr_poly_mullow(q, T->coeffs + i, lcinv, order, K);
        if (q->length == 0)
            continue;
        for (j = 0; j < Blen; j++)
        {
            status |= gr_poly_mullow(t, q, B->coeffs + j, order, K);
            status |= gr_poly_sub(T->coeffs + i - Blen + 1 + j,
                                  T->coeffs + i - Blen + 1 + j, t, K);
        }
        gr_poly_swap(Q->coeffs + i - Blen + 1, q, K);
    }

    _bp_normalise(Q);
    T->length = FLINT_MIN(T->length, Blen - 1);
    _bp_normalise(T);
    _bp_swap(R, T);

    gr_poly_clear(lcinv, K);
    gr_poly_clear(q, K);
    gr_poly_clear(t, K);
    _bp_clear(T, K);

    return status;
}

/* A = B / lc_x(B) mod y^order */
static int
_bp_make_monic_series(_bp_t A, const _bp_t B, slong order, gr_ctx_t K)
{
    slong i;
    gr_poly_t lcinv;
    int status = GR_SUCCESS;

    gr_poly_init(lcinv, K);
    status |= gr_poly_inv_series(lcinv, B->coeffs + B->length - 1, order, K);
    _bp_fit_length(A, B->length, K);
    for (i = 0; i < B->length; i++)
        status |= gr_poly_mullow(A->coeffs + i, B->coeffs + i, lcinv, order, K);
    A->length = B->length;
    _bp_normalise(A);
    gr_poly_clear(lcinv, K);
    return status;
}

/* the derivative in x */
static int
_bp_derivative_gen0(_bp_t A, const _bp_t B, gr_ctx_t K)
{
    slong i;
    int status = GR_SUCCESS;
    _bp_t T;

    _bp_init(T);
    if (B->length > 1)
    {
        _bp_fit_length(T, B->length - 1, K);
        for (i = 1; i < B->length; i++)
        {
            status |= gr_poly_set(T->coeffs + i - 1, B->coeffs + i, K);
            status |= _gr_vec_mul_scalar_ui(T->coeffs[i - 1].coeffs,
                        T->coeffs[i - 1].coeffs, T->coeffs[i - 1].length, i, K);
            _gr_poly_normalise(T->coeffs + i - 1, K);
        }
        T->length = B->length - 1;
        _bp_normalise(T);
    }
    _bp_swap(A, T);
    _bp_clear(T, K);
    return status;
}

/* A(x, y + alpha) */
static int
_bp_taylor_shift_gen1(_bp_t A, const _bp_t B, gr_srcptr alpha, gr_ctx_t K)
{
    slong i;
    int status = GR_SUCCESS;

    status |= _bp_set(A, B, K);
    for (i = 0; i < A->length; i++)
        status |= gr_poly_taylor_shift(A->coeffs + i, A->coeffs + i, alpha, K);
    return status;
}

/* E = A(x, alpha) */
static int
_bp_eval_gen1(gr_poly_t E, const _bp_t A, gr_srcptr alpha, gr_ctx_t K)
{
    slong i, sz = K->sizeof_elem;
    int status = GR_SUCCESS;

    gr_poly_fit_length(E, A->length, K);
    for (i = 0; i < A->length; i++)
        status |= gr_poly_evaluate(GR_ENTRY(E->coeffs, i, sz), A->coeffs + i, alpha, K);
    _gr_poly_set_length(E, A->length, K);
    _gr_poly_normalise(E, K);
    return status;
}

/* g = the content in y (monic), A = A / g made monic in x and y */
static int
_bp_make_primitive(gr_poly_t g, _bp_t A, gr_ctx_t K)
{
    slong i, Alen = A->length;
    gr_poly_t q;
    gr_ptr c;
    int status = GR_SUCCESS;

    gr_poly_init(q, K);
    GR_TMP_INIT(c, K);

    status |= gr_poly_zero(g, K);
    for (i = 0; i < Alen; i++)
    {
        status |= gr_poly_gcd(q, g, A->coeffs + i, K);
        gr_poly_swap(g, q, K);
    }

    if (g->length > 1)
        for (i = 0; i < Alen; i++)
            status |= gr_poly_divexact(A->coeffs + i, A->coeffs + i, g, K);

    if (Alen > 0)
    {
        gr_poly_struct * lc = A->coeffs + Alen - 1;
        status |= gr_inv(c, GR_ENTRY(lc->coeffs, lc->length - 1, K->sizeof_elem), K);
        for (i = 0; i < Alen; i++)
            status |= gr_poly_mul_scalar(A->coeffs + i, A->coeffs + i, c, K);
    }

    GR_TMP_CLEAR(c, K);
    gr_poly_clear(q, K);
    return status;
}

/* each coefficient in y shifted right by n (dropping) or left by n */
static int
_bp_shift_y(_bp_t A, slong n, int left, gr_ctx_t K)
{
    slong i;
    int status = GR_SUCCESS;
    for (i = 0; i < A->length; i++)
    {
        if (left)
            status |= gr_poly_shift_left(A->coeffs + i, A->coeffs + i, n, K);
        else
            status |= gr_poly_shift_right(A->coeffs + i, A->coeffs + i, n, K);
    }
    _bp_normalise(A);
    return status;
}

/****************** lifting **************************************************/

/*
    f = g h mod y^p0, a g + b h = 1 mod y^p0 (p1 <= p0): G, H with f = G H
    mod y^(p0 + p1)
*/
static int
_hensel_lift_fac(_bp_t G, _bp_t H, const _bp_t f, _bp_t g, _bp_t h,
            const _bp_t a, const _bp_t b, slong p0, slong p1, _bp_struct * S,
            gr_ctx_t K)
{
    _bp_struct * c = S, * t1 = S + 1, * t2 = S + 2, * q = S + 3, * r = S + 4;
    int status = GR_SUCCESS;

    status |= _bp_mul(t1, g, h, K);
    status |= _bp_sub(c, f, t1, K);
    status |= _bp_shift_y(c, p0, 0, K);
    status |= _bp_truncate_y(c, p1, K);

    status |= _bp_mul_series(t1, c, b, p1, K);
    status |= _bp_divrem_series(q, r, t1, g, p1, K);
    status |= _bp_shift_y(r, p0, 1, K);
    status |= _bp_truncate_y(g, p0, K);
    status |= _bp_add(t1, r, g, K);

    status |= _bp_mul_series(t2, c, a, p1, K);
    status |= _bp_divrem_series(q, r, t2, h, p1, K);
    status |= _bp_shift_y(r, p0, 1, K);
    status |= _bp_truncate_y(h, p0, K);
    status |= _bp_add(t2, r, h, K);

    _bp_swap(G, t1);
    _bp_swap(H, t2);

    return status;
}

/* G a + H b = 1 mod y^p0: A, B with G A + H B = 1 mod y^(p0 + p1) */
static int
_hensel_lift_inv(_bp_t A, _bp_t B, const _bp_t G, const _bp_t H,
            _bp_t a, _bp_t b, slong p0, slong p1, _bp_struct * S, gr_ctx_t K)
{
    slong i;
    _bp_struct * c = S, * t1 = S + 1, * t2 = S + 2, * q = S + 3, * r = S + 4;
    int status = GR_SUCCESS;

    status |= _bp_truncate_y(a, p0, K);
    status |= _bp_truncate_y(b, p0, K);

    status |= _bp_mul(t1, G, a, K);
    status |= _bp_mul(t2, H, b, K);
    status |= _bp_add(c, t1, t2, K);

    /* c = 1 - c */
    _bp_fit_length(c, 1, K);
    if (c->length == 0)
    {
        status |= gr_poly_zero(c->coeffs + 0, K);
        c->length = 1;
    }
    for (i = 0; i < c->length; i++)
        status |= gr_poly_neg(c->coeffs + i, c->coeffs + i, K);
    {
        gr_poly_t one;
        gr_poly_init(one, K);
        status |= gr_poly_one(one, K);
        status |= gr_poly_add(c->coeffs + 0, c->coeffs + 0, one, K);
        gr_poly_clear(one, K);
    }
    _bp_normalise(c);

    status |= _bp_shift_y(c, p0, 0, K);
    status |= _bp_truncate_y(c, p1, K);

    status |= _bp_mul_series(t1, c, b, p1, K);
    status |= _bp_divrem_series(q, r, t1, G, p1, K);
    status |= _bp_shift_y(r, p0, 1, K);
    status |= _bp_add(t1, r, b, K);

    status |= _bp_mul_series(t2, c, a, p1, K);
    status |= _bp_divrem_series(q, r, t2, H, p1, K);
    status |= _bp_shift_y(r, p0, 1, K);
    status |= _bp_add(t2, r, a, K);

    _bp_swap(t1, B);
    _bp_swap(t2, A);

    return status;
}

static int
_hensel_lift_tree(int opt, slong * link, _bp_struct * v, _bp_struct * w,
        const _bp_t f, slong j, slong p0, slong p1, _bp_struct * S, gr_ctx_t K)
{
    int status = GR_SUCCESS;

    if (j < 0)
        return GR_SUCCESS;

    if (opt >= 0)
        status |= _hensel_lift_fac(v + j, v + j + 1, f, v + j, v + j + 1,
                                            w + j, w + j + 1, p0, p1, S, K);

    if (opt <= 0)
        status |= _hensel_lift_inv(w + j, w + j + 1, v + j, v + j + 1,
                                            w + j, w + j + 1, p0, p1, S, K);

    status |= _hensel_lift_tree(opt, link, v, w, v + j, link[j], p0, p1, S, K);
    status |= _hensel_lift_tree(opt, link, v, w, v + j + 1, link[j + 1], p0, p1, S, K);

    return status;
}

typedef struct
{
    slong * link;
    _bp_struct ** lifted_fac;
    _bp_struct * tmp;
    slong tmp_alloc;
    _bp_struct S[5];    /* scratch of the lifting steps */
    slong r;
    slong fac_lift_order;
    slong inv_lift_order;
    int use_linear;
    /* linear lifting: lin = [A, Bfinal (r), U (r), B (r)], A and the B, U
       in K[x][y] (coeffs[j] the coefficient of y^j), with s (r) and the
       scratch polynomials ps (4) */
    _bp_struct * lin;
    slong lin_alloc;
    gr_poly_struct * s;
    slong s_alloc;
    gr_poly_struct ps[4];
}
_lift_struct;

typedef _lift_struct _lift_t[1];

static void
_lift_init(_lift_t L, gr_ctx_t K)
{
    slong i;
    for (i = 0; i < 4; i++)
        gr_poly_init(L->ps + i, K);

    L->link = NULL;
    L->lifted_fac = NULL;
    L->tmp = NULL;
    L->tmp_alloc = 0;
    for (i = 0; i < 5; i++)
        _bp_init(L->S + i);
    L->lin = NULL;
    L->lin_alloc = 0;
    L->s = NULL;
    L->s_alloc = 0;
    L->use_linear = 0;
    L->r = 0;
    L->fac_lift_order = 0;
    L->inv_lift_order = 0;
}

static void
_lift_clear_tmp(_lift_t L, gr_ctx_t K)
{
    slong i;
    for (i = 0; i < L->tmp_alloc; i++)
        _bp_clear(L->tmp + i, K);
    flint_free(L->tmp);
    L->tmp = NULL;
    L->tmp_alloc = 0;
}

static void
_lift_clear(_lift_t L, gr_ctx_t K)
{
    slong i;
    flint_free(L->link);
    flint_free(L->lifted_fac);
    _lift_clear_tmp(L, K);
    for (i = 0; i < 5; i++)
        _bp_clear(L->S + i, K);
    for (i = 0; i < L->lin_alloc; i++)
        _bp_clear(L->lin + i, K);
    flint_free(L->lin);
    for (i = 0; i < L->s_alloc; i++)
        gr_poly_clear(L->s + i, K);
    flint_free(L->s);
    for (i = 0; i < 4; i++)
        gr_poly_clear(L->ps + i, K);
}

/* the Hensel tree of the r > 1 factors local_facs (swapped out) of monicA
   mod y^fac_lift_order, with inverses to inv_lift_order */
static int
_lift_build_tree(_lift_t L, _bp_struct * local_facs, slong r,
                                const _bp_t monicA, gr_ctx_t K)
{
    slong i, j, s, minp, mind;
    _bp_struct * v, * w;
    slong e[FLINT_BITS + 1];
    slong * link;
    gr_poly_t d, g, h, a, b;
    gr_ptr zero, c;
    int status = GR_SUCCESS;

    gr_poly_init(d, K);
    gr_poly_init(g, K);
    gr_poly_init(h, K);
    gr_poly_init(a, K);
    gr_poly_init(b, K);
    GR_TMP_INIT2(zero, c, K);

    L->link = flint_realloc(L->link, (2 * r - 2) * sizeof(slong));
    link = L->link;

    _lift_clear_tmp(L, K);
    L->tmp_alloc = 2 * (2 * r - 2);
    L->tmp = FLINT_ARRAY_ALLOC(L->tmp_alloc, _bp_struct);
    for (i = 0; i < L->tmp_alloc; i++)
        _bp_init(L->tmp + i);
    v = L->tmp + 0;
    w = L->tmp + (2 * r - 2);

    for (i = 0; i < r; i++)
    {
        _bp_swap(v + i, local_facs + i);
        link[i] = -i - 1;
    }

    for (i = r, j = 0; j < 2 * r - 4; i++, j += 2)
    {
        minp = j;
        mind = v[j].length - 1;
        for (s = j + 1; s < i; s++)
            if (v[s].length - 1 < mind)
            {
                minp = s;
                mind = v[s].length - 1;
            }
        _bp_swap(v + j, v + minp);
        FLINT_SWAP(slong, link[j], link[minp]);

        minp = j + 1;
        mind = v[j + 1].length - 1;
        for (s = j + 2; s < i; s++)
            if (v[s].length - 1 < mind)
            {
                minp = s;
                mind = v[s].length - 1;
            }
        _bp_swap(v + j + 1, v + minp);
        FLINT_SWAP(slong, link[j + 1], link[minp]);

        status |= _bp_mul_series(v + i, v + j, v + j + 1, L->fac_lift_order, K);
        link[i] = j;
    }

    for (j = 0; j < 2 * r - 2 && status == GR_SUCCESS; j += 2)
    {
        status |= _bp_eval_gen1(g, v + j, zero, K);
        status |= _bp_eval_gen1(h, v + j + 1, zero, K);
        status |= gr_poly_xgcd(d, a, b, g, h, K);
        if (status != GR_SUCCESS || d->length != 1)
        {
            status |= GR_UNABLE;
            break;
        }
        status |= gr_inv(c, d->coeffs, K);
        status |= gr_poly_mul_scalar(a, a, c, K);
        status |= gr_poly_mul_scalar(b, b, c, K);
        status |= _bp_set_poly_gen0(w + j, a, K);
        status |= _bp_set_poly_gen0(w + j + 1, b, K);
    }

    for (i = 0; i < 2 * r - 2; i++)
        if (-L->link[i] - 1 >= 0)
            L->lifted_fac[-L->link[i] - 1] = v + i;

    for (i = 0, e[i] = L->inv_lift_order; e[i] > 1; i++)
        e[i + 1] = (e[i] + 1) / 2;
    e[i] = 1;

    for (i--; i >= 0 && status == GR_SUCCESS; i--)
        status |= _hensel_lift_tree(-1, L->link, v, w, monicA, 2 * r - 4,
                                                e[i + 1], e[i] - e[i + 1], L->S, K);

    gr_poly_clear(d, K);
    gr_poly_clear(g, K);
    gr_poly_clear(h, K);
    gr_poly_clear(a, K);
    gr_poly_clear(b, K);
    GR_TMP_CLEAR2(zero, c, K);

    return status;
}


/* linear lifting has large memory requirements in r */
static int
_use_linear_cutoff(slong r, slong degx)
{
    return r < 30 + 5 * (slong) FLINT_BIT_COUNT(degx);
}

/* a(x, y) = b(y, x) */
static int
_bp_reverse_gens(_bp_t a, const _bp_t b, gr_ctx_t K)
{
    slong i, j, n = 0, sz = K->sizeof_elem;
    int status = GR_SUCCESS;

    for (i = 0; i < b->length; i++)
        n = FLINT_MAX(n, b->coeffs[i].length);

    _bp_fit_length(a, n, K);
    for (j = 0; j < n; j++)
    {
        gr_poly_fit_length(a->coeffs + j, b->length, K);
        status |= _gr_vec_zero(a->coeffs[j].coeffs, b->length, K);
    }
    for (i = 0; i < b->length; i++)
        for (j = 0; j < b->coeffs[i].length; j++)
            status |= gr_set(GR_ENTRY(a->coeffs[j].coeffs, i, sz),
                             GR_ENTRY(b->coeffs[i].coeffs, j, sz), K);
    for (j = 0; j < n; j++)
    {
        _gr_poly_set_length(a->coeffs + j, b->length, K);
        _gr_poly_normalise(a->coeffs + j, K);
    }
    a->length = n;
    _bp_normalise(a);
    return status;
}

/* A[j], j < len, zero (fit to len, keeping the length if larger) */
static void
_bp_extend_zero(_bp_t A, slong len, gr_ctx_t K)
{
    slong i;
    _bp_fit_length(A, len, K);
    for (i = A->length; i < len; i++)
        GR_MUST_SUCCEED(gr_poly_zero(A->coeffs + i, K));
    A->length = FLINT_MAX(A->length, len);
}

static int
_mulmod(gr_poly_t res, const gr_poly_t a, const gr_poly_t b, const gr_poly_t f,
                                                gr_poly_t t, gr_ctx_t K)
{
    int status = gr_poly_mul(t, a, b, K);
    return status | gr_poly_rem(res, t, f, K);
}

/* the linear state for r factors */
static void
_lift_fit_linear(_lift_t L, slong r, gr_ctx_t K)
{
    slong i, n = 3 * r + 1;

    if (n > L->lin_alloc)
    {
        L->lin = flint_realloc(L->lin, n * sizeof(_bp_struct));
        for (i = L->lin_alloc; i < n; i++)
            _bp_init(L->lin + i);
        L->lin_alloc = n;
    }

    if (r > L->s_alloc)
    {
        L->s = flint_realloc(L->s, r * sizeof(gr_poly_struct));
        for (i = L->s_alloc; i < r; i++)
            gr_poly_init(L->s + i, K);
        L->s_alloc = r;
    }
}

/* the coefficients of y^j, j < order, of the product U[k] = B[k] ... B[r-1]
   (k = 1, ..., r - 2), from j0 on */
static int
_lift_linear_products(_lift_t L, slong j0, slong order, gr_ctx_t K)
{
    slong i, j, k, r = L->r;
    _bp_struct * U = L->lin + 1 + r, * B = U + r;
    gr_poly_struct * t = L->ps + 1;
    int status = GR_SUCCESS;

    for (k = 1; k < r - 1; k++)
        _bp_extend_zero(U + k, order, K);

    if (r <= 2)
        return GR_SUCCESS;

    for (j = j0; j < order; j++)
    {
        k = r - 2;
        status |= gr_poly_zero(U[k].coeffs + j, K);
        for (i = 0; i <= j; i++)
        {
            if (i < B[k].length && j - i < B[k + 1].length &&
                B[k].coeffs[i].length != 0 && B[k + 1].coeffs[j - i].length != 0)
            {
                status |= gr_poly_mul(t, B[k].coeffs + i, B[k + 1].coeffs + j - i, K);
                status |= gr_poly_add(U[k].coeffs + j, U[k].coeffs + j, t, K);
            }
        }
        for (k--; k > 0; k--)
        {
            status |= gr_poly_zero(U[k].coeffs + j, K);
            for (i = 0; i <= j; i++)
            {
                if (i < B[k].length && B[k].coeffs[i].length != 0 &&
                    U[k + 1].coeffs[j - i].length != 0)
                {
                    status |= gr_poly_mul(t, B[k].coeffs + i, U[k + 1].coeffs + j - i, K);
                    status |= gr_poly_add(U[k].coeffs + j, U[k].coeffs + j, t, K);
                }
            }
        }
    }

    return status;
}

/*
    Start linear lifting from the factors B (in K[x][y], of length at most
    fac_lift_order, which are in Bfinal in K[y][x]) of monicA mod
    y^fac_lift_order: A = monicA in K[x][y] truncated, the inverses
    s[k] = (A0 / B[k]0)^-1 mod B[k]0, and the products U
*/
static int
_lift_linear_setup(_lift_t L, const _bp_t monicA, gr_ctx_t K)
{
    slong k, r = L->r, order = L->fac_lift_order;
    _bp_struct * A = L->lin, * B = L->lin + 1 + 2 * r;
    gr_poly_struct * d = L->ps + 0, * t = L->ps + 1, * b = L->ps + 2;
    int status = GR_SUCCESS;

    status |= _bp_reverse_gens(A, monicA, K);
    A->length = FLINT_MIN(A->length, order);
    _bp_normalise(A);
    _bp_extend_zero(A, 1, K);

    for (k = 0; k < r && status == GR_SUCCESS; k++)
    {
        status |= gr_poly_divexact(t, A->coeffs + 0, B[k].coeffs + 0, K);
        status |= gr_poly_xgcd(d, L->s + k, b, t, B[k].coeffs + 0, K);
        if (status != GR_SUCCESS || d->length != 1)
            return status | GR_UNABLE;
        if (gr_is_one(d->coeffs, K) != T_TRUE)
        {
            gr_ptr c;
            GR_TMP_INIT(c, K);
            status |= gr_inv(c, d->coeffs, K);
            status |= gr_poly_mul_scalar(L->s + k, L->s + k, c, K);
            GR_TMP_CLEAR(c, K);
        }
        status |= gr_poly_rem(L->s + k, L->s + k, B[k].coeffs + 0, K);
        _bp_extend_zero(B + k, order, K);
    }

    status |= _lift_linear_products(L, 0, order, K);

    return status;
}

/* linear lifting to y^order */
static int
_lift_linear_continue(_lift_t L, const _bp_t monicA, slong order, gr_ctx_t K)
{
    slong i, j, k, r = L->r;
    _bp_struct * A = L->lin, * Bfinal = A + 1, * U = Bfinal + r, * B = U + r;
    gr_poly_struct * c = L->ps + 0, * t = L->ps + 1, * ce = L->ps + 2, * vk = L->ps + 3;
    gr_poly_t tt;
    int status = GR_SUCCESS;

    gr_poly_init(tt, K);

    /* the coefficients of monicA in y^j, j < order, as polynomials in x */
    _bp_extend_zero(A, order, K);
    for (i = 0; i < monicA->length; i++)
    {
        const gr_poly_struct * Ai = monicA->coeffs + i;
        for (j = L->fac_lift_order; j < FLINT_MIN(Ai->length, order); j++)
            status |= gr_poly_set_coeff_scalar(A->coeffs + j, i,
                            GR_ENTRY(Ai->coeffs, j, K->sizeof_elem), K);
    }

    for (k = 0; k < r; k++)
        _bp_extend_zero(B + k, order, K);
    for (k = 1; k < r - 1; k++)
        _bp_extend_zero(U + k, order, K);

    for (j = L->fac_lift_order; j < order && status == GR_SUCCESS; j++)
    {
        if (r > 2)
        {
            /* the products U[k] at y^j, before the corrections at j */
            k = r - 2;
            status |= gr_poly_zero(U[k].coeffs + j, K);
            for (i = 0; i <= j; i++)
            {
                if (B[k].coeffs[i].length == 0 || B[k + 1].coeffs[j - i].length == 0)
                    continue;
                status |= gr_poly_mul(t, B[k].coeffs + i, B[k + 1].coeffs + j - i, K);
                status |= gr_poly_add(U[k].coeffs + j, U[k].coeffs + j, t, K);
            }
            for (k--; k > 0; k--)
            {
                status |= gr_poly_zero(U[k].coeffs + j, K);
                for (i = 0; i <= j; i++)
                {
                    if (B[k].coeffs[i].length == 0 || U[k + 1].coeffs[j - i].length == 0)
                        continue;
                    status |= gr_poly_mul(t, B[k].coeffs + i, U[k + 1].coeffs + j - i, K);
                    status |= gr_poly_add(U[k].coeffs + j, U[k].coeffs + j, t, K);
                }
            }
        }

        /* c = the coefficient of y^j of monicA - B[0] U[1] */
        status |= gr_poly_set(c, A->coeffs + j, K);
        for (i = 0; i <= j; i++)
        {
            const gr_poly_struct * u = (r > 2 ? U[1].coeffs : B[1].coeffs) + j - i;
            if (B[0].coeffs[i].length == 0 || u->length == 0)
                continue;
            status |= gr_poly_mul(t, B[0].coeffs + i, u, K);
            status |= gr_poly_sub(c, c, t, K);
        }

        if (c->length == 0)
            continue;

        if (r > 2)
        {
            for (k = r - 1; k >= 0; k--)
            {
                status |= gr_poly_rem(t, c, B[k].coeffs + 0, K);
                status |= _mulmod(vk, L->s + k, t, B[k].coeffs + 0, tt, K);
                status |= gr_poly_add(B[k].coeffs + j, B[k].coeffs + j, vk, K);

                /* correct the U */
                if (k > r - 2)
                {
                    gr_poly_swap(ce, vk, K);
                }
                else if (k > 0)
                {
                    gr_poly_struct * q = (k == r - 2) ? B[k + 1].coeffs : U[k + 1].coeffs;
                    status |= gr_poly_mul(t, B[k].coeffs + 0, ce, K);
                    status |= gr_poly_mul(ce, q, vk, K);
                    status |= gr_poly_add(ce, ce, t, K);
                    status |= gr_poly_add(U[k].coeffs + j, U[k].coeffs + j, ce, K);
                }
            }
        }
        else
        {
            for (k = 0; k < r; k++)
            {
                status |= gr_poly_rem(t, c, B[k].coeffs + 0, K);
                status |= _mulmod(vk, L->s + k, t, B[k].coeffs + 0, tt, K);
                status |= gr_poly_add(B[k].coeffs + j, B[k].coeffs + j, vk, K);
            }
        }
    }

    L->fac_lift_order = order;

    for (k = 0; k < r; k++)
    {
        status |= _bp_reverse_gens(Bfinal + k, B + k, K);
        L->lifted_fac[k] = Bfinal + k;
    }

    gr_poly_clear(tt, K);
    return status;
}

static int
_lift_start(_lift_t L, const gr_poly_struct * local_facs, slong r,
                                const _bp_t monicA, gr_ctx_t K)
{
    slong i;
    _bp_struct * new_facs;
    int status = GR_SUCCESS;

    L->r = r;
    L->lifted_fac = flint_realloc(L->lifted_fac, r * sizeof(_bp_struct *));
    L->fac_lift_order = 1;
    L->inv_lift_order = 1;
    L->use_linear = _use_linear_cutoff(r, monicA->length - 1);

    if (L->use_linear)
    {
        _bp_struct * Bfinal, * B;
        _lift_fit_linear(L, r, K);
        Bfinal = L->lin + 1;
        B = Bfinal + 2 * r;
        for (i = 0; i < r; i++)
        {
            status |= _bp_set_poly_gen0(Bfinal + i, local_facs + i, K);
            status |= _bp_reverse_gens(B + i, Bfinal + i, K);
            L->lifted_fac[i] = Bfinal + i;
            L->lin[1 + r + i].length = 0;
        }
        return status | _lift_linear_setup(L, monicA, K);
    }

    new_facs = FLINT_ARRAY_ALLOC(r, _bp_struct);
    for (i = 0; i < r; i++)
    {
        _bp_init(new_facs + i);
        status |= _bp_set_poly_gen0(new_facs + i, local_facs + i, K);
    }

    status |= _lift_build_tree(L, new_facs, r, monicA, K);

    for (i = 0; i < r; i++)
        _bp_clear(new_facs + i, K);
    flint_free(new_facs);

    return status;
}

/* lift up to y^order */
static int
_lift_continue(_lift_t L, const _bp_t monicA, slong order, gr_ctx_t K)
{
    slong i, r = L->r;
    _bp_struct * v = L->tmp + 0;
    _bp_struct * w = L->tmp + (2 * r - 2);
    slong e[FLINT_BITS + 1];
    int status = GR_SUCCESS;

    if (order <= L->fac_lift_order)
        return GR_SUCCESS;

    if (L->use_linear)
        return _lift_linear_continue(L, monicA, order, K);

    for (i = 0, e[i] = order; e[i] > L->fac_lift_order; i++)
        e[i + 1] = (e[i] + 1) / 2;
    e[i] = L->fac_lift_order;
    e[i + 1] = L->inv_lift_order;

    if (e[i + 1] < e[i])
        status |= _hensel_lift_tree(-1, L->link, v, w, monicA, 2 * r - 4,
                                                e[i + 1], e[i] - e[i + 1], L->S, K);

    for (i--; i > 0; i--)
        status |= _hensel_lift_tree(0, L->link, v, w, monicA, 2 * r - 4,
                                                e[i + 1], e[i] - e[i + 1], L->S, K);

    status |= _hensel_lift_tree(1, L->link, v, w, monicA, 2 * r - 4,
                                                e[1], e[0] - e[1], L->S, K);

    L->fac_lift_order = e[0];
    L->inv_lift_order = e[1];

    return status;
}

/* N reduced (0-1 rows partitioning the factors): the factors combined
   according to its rows, and N replaced by the identity */
static int
_lift_combine(_lift_t L, gr_mat_t N, const _bp_t monicA, gr_ctx_t K)
{
    slong i, j, oldr = L->r, newr = gr_mat_nrows(N, K), order = L->fac_lift_order;
    _bp_struct * new_facs;
    _bp_t T;
    int status = GR_SUCCESS;

    _bp_init(T);
    new_facs = FLINT_ARRAY_ALLOC(newr, _bp_struct);
    for (i = 0; i < newr; i++)
    {
        _bp_init(new_facs + i);
        status |= _bp_one(new_facs + i, K);
        for (j = 0; j < oldr; j++)
        {
            if (gr_is_zero(gr_mat_entry_srcptr(N, i, j, K), K) == T_TRUE)
                continue;
            status |= _bp_mul_series(T, new_facs + i, L->lifted_fac[j], order, K);
            _bp_swap(new_facs + i, T);
        }
    }

    L->r = newr;
    L->use_linear = L->use_linear || _use_linear_cutoff(newr, monicA->length - 1);

    if (!L->use_linear)
    {
        status |= _lift_build_tree(L, new_facs, newr, monicA, K);
    }
    else
    {
        _bp_struct * Bfinal, * B;
        _lift_fit_linear(L, newr, K);
        Bfinal = L->lin + 1;
        B = Bfinal + 2 * newr;
        for (i = 0; i < newr; i++)
        {
            _bp_swap(Bfinal + i, new_facs + i);
            status |= _bp_reverse_gens(B + i, Bfinal + i, K);
            L->lifted_fac[i] = Bfinal + i;
            L->lin[1 + newr + i].length = 0;
        }
        status |= _lift_linear_setup(L, monicA, K);
    }

    for (i = 0; i < newr; i++)
        _bp_clear(new_facs + i, K);
    flint_free(new_facs);
    _bp_clear(T, K);

    gr_mat_clear(N, K);
    gr_mat_init(N, newr, newr, K);
    status |= gr_mat_one(N, K);

    return status;
}

/************* lattice reduction ********************************************/

static int
_mat_is_reduced(const gr_mat_t N, gr_ctx_t K)
{
    slong i, j, k = 0, r = gr_mat_ncols(N, K), d = gr_mat_nrows(N, K);

    for (i = 0; i < d; i++)
    for (j = 0; j < r; j++)
    {
        gr_srcptr e = gr_mat_entry_srcptr(N, i, j, K);
        if (gr_is_zero(e, K) == T_TRUE)
            continue;
        if (gr_is_one(e, K) != T_TRUE)
            return 0;
        k++;
    }

    return k == r;
}

/* the coefficient of x^k y^j of A (zero if absent) */
static int
_bp_get_coeff(gr_ptr c, const _bp_t A, slong k, slong j, gr_ctx_t K)
{
    if (k >= A->length || j >= A->coeffs[k].length)
        return gr_zero(c, K);
    return gr_set(c, GR_ENTRY(A->coeffs[k].coeffs, j, K->sizeof_elem), K);
}

/*
    The rows of N, if they are 0-1, give the combinations of the g that
    can be factors of A. The CLD bounds on the coefficients of A g'/g for
    the true factors g make N smaller.
*/
static int
_lattice(gr_mat_t N, _bp_struct * const * g, slong r, slong lift_order,
            const slong * CLD, slong * lattice_order, const _bp_t A, gr_ctx_t K)
{
    slong i, j, k, sz = K->sizeof_elem;
    _bp_t Q, R;
    _bp_struct * ld;
    gr_mat_t M, X, T1, T2;
    gr_ptr trow;
    slong rank, * rowof;
    int status = GR_SUCCESS;

    _bp_init(Q);
    _bp_init(R);
    GR_TMP_INIT_VEC(trow, r, K);
    rowof = FLINT_ARRAY_ALLOC(r, slong);
    ld = FLINT_ARRAY_ALLOC(r, _bp_struct);
    for (i = 0; i < r; i++)
    {
        _bp_init(ld + i);
        status |= _bp_divrem_series(Q, R, A, g[i], lift_order, K);
        status |= _bp_derivative_gen0(R, g[i], K);
        status |= _bp_mul_series(ld + i, Q, R, lift_order, K);
    }

    for (k = 0; k + 1 < A->length && status == GR_SUCCESS; k++)
    {
        slong nrows = gr_mat_nrows(N, K);
        slong lower = FLINT_MAX(CLD[k], *lattice_order);

        if (lift_order <= lower)
            continue;

        gr_mat_init(M, lift_order - lower, nrows, K);

        /* the row of N with a one in each column, if N is reduced */
        if (_mat_is_reduced(N, K))
        {
            slong t;
            for (t = 0; t < r; t++)
                for (i = 0; i < nrows; i++)
                    if (gr_is_one(gr_mat_entry_srcptr(N, i, t, K), K) == T_TRUE)
                        rowof[t] = i;
        }
        else
        {
            rowof[0] = -1;
        }

        for (j = lower; j < lift_order; j++)
        {
            for (i = 0; i < r; i++)
                status |= _bp_get_coeff(GR_ENTRY(trow, i, sz), ld + i, k, j, K);

            if (rowof[0] >= 0)
            {
                /* the dot products with 0-1 rows are sums */
                for (i = 0; i < r; i++)
                {
                    gr_ptr e = gr_mat_entry_ptr(M, j - lower, rowof[i], K);
                    status |= gr_add(e, e, GR_ENTRY(trow, i, sz), K);
                }
            }
            else
            {
                for (i = 0; i < nrows; i++)
                    status |= _gr_vec_dot(gr_mat_entry_ptr(M, j - lower, i, K), NULL, 0,
                                    trow, gr_mat_entry_srcptr(N, i, 0, K), r, K);
            }
        }

        /* M = 0 leaves N as it is */
        if (gr_mat_is_zero(M, K) == T_TRUE)
        {
            gr_mat_clear(M, K);
            continue;
        }

        /* the rows of T1 span the vectors v with M v = 0 */
        gr_mat_init(X, 0, 0, K);
        status |= gr_mat_nullspace(X, M, K);
        gr_mat_init(T1, gr_mat_ncols(X, K), gr_mat_nrows(X, K), K);
        status |= gr_mat_transpose(T1, X, K);

        gr_mat_init(T2, gr_mat_nrows(T1, K), gr_mat_ncols(N, K), K);
        status |= gr_mat_mul(T2, T1, N, K);
        gr_mat_swap(T2, N, K);
        status |= gr_mat_rref(&rank, N, N, K);

        gr_mat_clear(M, K);
        gr_mat_clear(X, K);
        gr_mat_clear(T1, K);
        gr_mat_clear(T2, K);
    }

    GR_TMP_CLEAR_VEC(trow, r, K);
    flint_free(rowof);
    _bp_clear(Q, K);
    _bp_clear(R, K);
    for (i = 0; i < r; i++)
        _bp_clear(ld + i, K);
    flint_free(ld);

    *lattice_order = lift_order;

    return status;
}

/**************** recombination **********************************************/

/* whether B divides A exactly in K[y][x], with the quotient in Q */
static int
_bp_divides(int * divides, _bp_t Q, const _bp_t A, const _bp_t B, gr_ctx_t K)
{
    slong i, j, Blen = B->length;
    gr_poly_t q, r, t;
    _bp_t T;
    int status = GR_SUCCESS;

    *divides = 0;

    if (A->length < Blen)
        return GR_SUCCESS;

    gr_poly_init(q, K);
    gr_poly_init(r, K);
    gr_poly_init(t, K);
    _bp_init(T);
    status |= _bp_set(T, A, K);

    _bp_fit_length(Q, A->length - Blen + 1, K);
    for (i = 0; i < A->length - Blen + 1; i++)
        status |= gr_poly_zero(Q->coeffs + i, K);
    Q->length = A->length - Blen + 1;

    for (i = T->length - 1; i >= Blen - 1 && status == GR_SUCCESS; i--)
    {
        if (T->coeffs[i].length == 0)
            continue;
        status |= gr_poly_divrem(q, r, T->coeffs + i, B->coeffs + Blen - 1, K);
        if (status != GR_SUCCESS || r->length != 0)
            goto cleanup;
        for (j = 0; j < Blen; j++)
        {
            status |= gr_poly_mul(t, q, B->coeffs + j, K);
            status |= gr_poly_sub(T->coeffs + i - Blen + 1 + j,
                                  T->coeffs + i - Blen + 1 + j, t, K);
        }
        gr_poly_swap(Q->coeffs + i - Blen + 1, q, K);
    }

    T->length = FLINT_MIN(T->length, Blen - 1);
    _bp_normalise(T);
    *divides = (status == GR_SUCCESS && T->length == 0);
    _bp_normalise(Q);

cleanup:
    gr_poly_clear(q, K);
    gr_poly_clear(r, K);
    gr_poly_clear(t, K);
    _bp_clear(T, K);
    return status;
}

/*
    The g[i] multiplied into the gprod[i] according to the rows of N, then
    Zassenhaus recombination of the gprod[i] as factors of A, shifting the
    factors found by malpha. *success = 0 if subsets beyond limit are
    needed (or, with limit 1 and N the identity, if one fails).
*/
static int
_zassenhaus(int * success, const zassenhaus_prune_t zas, slong limit,
        _bp_struct ** F, slong * Flen, gr_srcptr malpha, const gr_mat_t N,
        _bp_struct * const * g, slong r, slong order, const _bp_t A, gr_ctx_t K)
{
    slong i, j, k, len, total_deg, nrows = gr_mat_nrows(N, K);
    _bp_t Q, t1, t2, A_copy;
    gr_poly_t cont;
    slong * subset;
    _bp_struct * gprod;
    const _bp_struct * f;
    int is_simple_check = (limit == 1 && r == nrows);
    int status = GR_SUCCESS;

    *success = 0;

    gr_poly_init(cont, K);
    _bp_init(Q);
    _bp_init(t1);
    _bp_init(t2);
    _bp_init(A_copy);
    gprod = FLINT_ARRAY_ALLOC(nrows, _bp_struct);
    subset = FLINT_ARRAY_ALLOC(nrows, slong);
    for (i = 0; i < nrows; i++)
    {
        subset[i] = i;
        _bp_init(gprod + i);
        status |= _bp_one(gprod + i, K);
        for (j = 0; j < r; j++)
        {
            if (gr_is_zero(gr_mat_entry_srcptr(N, i, j, K), K) == T_TRUE)
                continue;
            status |= _bp_mul_series(t1, gprod + i, g[j], order, K);
            _bp_swap(gprod + i, t1);
        }
    }

    f = A;
    len = nrows;
    for (k = 1; k <= len / 2 && status == GR_SUCCESS; k++)
    {
        if (k > limit)
            goto cleanup;

        zassenhaus_subset_first(subset, len, k);
        while (status == GR_SUCCESS)
        {
            int divides;

            total_deg = 0;
            for (i = 0; i < len; i++)
                if (subset[i] >= 0)
                    total_deg += gprod[subset[i]].length - 1;

            if (!zassenhaus_prune_degree_is_possible(zas, total_deg))
            {
                if (!zassenhaus_subset_next(subset, len))
                    break;
                continue;
            }

            status |= _bp_set_poly_gen1(t1, f->coeffs + f->length - 1, K);
            for (i = 0; i < len; i++)
            {
                if (subset[i] >= 0)
                {
                    status |= _bp_mul_series(t2, t1, gprod + subset[i], order, K);
                    _bp_swap(t1, t2);
                }
            }

            status |= _bp_make_primitive(cont, t1, K);
            status |= _bp_divides(&divides, Q, f, t1, K);
            if (status != GR_SUCCESS)
                break;

            if (divides)
            {
                *F = flint_realloc(*F, (*Flen + 1) * sizeof(_bp_struct));
                _bp_init(*F + *Flen);
                status |= _bp_taylor_shift_gen1(*F + *Flen, t1, malpha, K);
                (*Flen)++;
                _bp_swap(A_copy, Q);
                f = A_copy;

                len -= k;
                if (!zassenhaus_subset_next_disjoint(subset, len + k))
                    break;
            }
            else if (is_simple_check)
            {
                goto cleanup;
            }
            else
            {
                if (!zassenhaus_subset_next(subset, len))
                    break;
            }
        }
    }

    if (status == GR_SUCCESS && f->length > 1)
    {
        *F = flint_realloc(*F, (*Flen + 1) * sizeof(_bp_struct));
        _bp_init(*F + *Flen);
        status |= _bp_taylor_shift_gen1(*F + *Flen, f, malpha, K);
        (*Flen)++;
    }

    *success = 1;

cleanup:
    for (i = 0; i < nrows; i++)
        _bp_clear(gprod + i, K);
    flint_free(gprod);
    flint_free(subset);
    gr_poly_clear(cont, K);
    _bp_clear(Q, K);
    _bp_clear(t1, K);
    _bp_clear(t2, K);
    _bp_clear(A_copy, K);

    return status;
}

/*****************************************************************************/

/* the t-th element of K, for t < q: t in base p, the digits the coordinates
   on the powers of the generator */
static int
_elem_from_index(gr_ptr alpha, ulong t, ulong p, gr_srcptr gen, gr_ctx_t K)
{
    gr_ptr pw;
    int status = GR_SUCCESS;

    if (p == 0 || t < p || gen == NULL)
        return gr_set_ui(alpha, t, K);

    GR_TMP_INIT(pw, K);
    status |= gr_zero(alpha, K);
    status |= gr_one(pw, K);
    while (t > 0)
    {
        status |= gr_addmul_ui(alpha, pw, t % p, K);
        status |= gr_mul(pw, pw, gen, K);
        t /= p;
    }
    GR_TMP_CLEAR(pw, K);
    return status;
}

static void
_fac_clear_bp(_bp_struct * F, slong n, gr_ctx_t K)
{
    slong i;
    for (i = 0; i < n; i++)
        _bp_clear(F + i, K);
    flint_free(F);
}

/*
    A in K[y][x], separable in x, of degree > 0 in x (clobbered): its
    content in y in c and the factors (monic in x and y, primitive) in
    *F, *Flen. *success = 0 when no good point y = alpha is found.
*/
static int
_bp_factor_smprime(int * success, gr_poly_t c, _bp_struct ** F, slong * Flen,
                        _bp_t A, int allow_shift, gr_ctx_t K)
{
    slong i, r, Alenx, Aleny;
    slong final_order, lift_order, lattice_order, zas_limit;
    slong * CLD;
    gr_poly_t Aeval, fc;
    gr_poly_vec_t fac_best, fac_tmp;
    fmpz_vec_t exp_best, exp_tmp;
    gr_ptr alpha_best, alpha_tmp, malpha, gen;
    ulong t, p = 0, q = 0;
    int local_fac_tries = 0, zsuccess;
    _bp_t monicA;
    gr_mat_t N;
    zassenhaus_prune_t zas;
    _lift_t L;
    fmpz_t pp, qq;
    int status = GR_SUCCESS;

    *success = 0;
    *Flen = 0;

    status |= _bp_make_primitive(c, A, K);
    if (status != GR_SUCCESS)
        return status;

    Alenx = A->length;

    gr_poly_init(Aeval, K);
    gr_poly_init(fc, K);
    gr_poly_vec_init(fac_best, 0, K);
    gr_poly_vec_init(fac_tmp, 0, K);
    fmpz_vec_init(exp_best, 0);
    fmpz_vec_init(exp_tmp, 0);
    GR_TMP_INIT4(alpha_best, alpha_tmp, malpha, gen, K);
    _bp_init(monicA);
    gr_mat_init(N, 0, 0, K);
    CLD = FLINT_ARRAY_ALLOC(Alenx, slong);
    zassenhaus_prune_init(zas);
    _lift_init(L, K);
    fmpz_init(pp);
    fmpz_init(qq);

    /* the elements to try */
    if (gr_ctx_fq_prime(pp, K) == GR_SUCCESS && fmpz_abs_fits_ui(pp))
        p = fmpz_get_ui(pp);
    if (gr_ctx_cardinality_fmpz(qq, K) == GR_SUCCESS && fmpz_abs_fits_ui(qq))
        q = fmpz_get_ui(qq);
    else
        q = UWORD_MAX;
    {
        slong d;
        if (!(gr_ctx_fq_degree(&d, K) == GR_SUCCESS && d > 1 &&
                                        gr_gen(gen, K) == GR_SUCCESS))
            p = 0;
    }

    Aleny = 0;
    for (i = 0; i < Alenx; i++)
    {
        Aleny = FLINT_MAX(Aleny, A->coeffs[i].length);
        CLD[i] = A->coeffs[i].length;
    }
    mpoly_bivar_cld_bounds(CLD, Alenx);

    zassenhaus_prune_set_degree(zas, Alenx - 1);

    for (t = 0; status == GR_SUCCESS; t++)
    {
        if (t > 0 && (!allow_shift || t >= q))
            break;

        status |= _elem_from_index(alpha_tmp, t, p, (p != 0) ? gen : NULL, K);
        status |= _bp_eval_gen1(Aeval, A, alpha_tmp, K);
        if (status != GR_SUCCESS)
            break;

        /* the leading coefficient must not vanish */
        if (Aeval->length != Alenx)
            continue;

        status |= GR_FACTOR_OP(K, POLY_FACTOR)(fc, (gr_vec_struct *) fac_tmp,
                                                    exp_tmp, Aeval, 0, K);
        if (status != GR_SUCCESS)
            break;
        r = fac_tmp->length;

        zassenhaus_prune_start_add_factors(zas);
        for (i = 0; i < r; i++)
            zassenhaus_prune_add_factor(zas, fac_tmp->entries[i].length - 1,
                                             fmpz_get_si(exp_tmp->entries + i));
        zassenhaus_prune_end_add_factors(zas);

        if ((r < 2 && fmpz_is_one(exp_tmp->entries + 0)) ||
            zassenhaus_prune_must_be_irreducible(zas))
            goto irreducible;

        /* the image must be squarefree */
        for (i = 0; i < r; i++)
            if (!fmpz_is_one(exp_tmp->entries + i))
                break;
        if (i < r)
            continue;

        for (i = 0; i < r; i++)
            status |= gr_poly_make_monic(fac_tmp->entries + i, fac_tmp->entries + i, K);

        /* constant in y */
        if (Aleny < 2)
        {
            *F = FLINT_ARRAY_ALLOC(r, _bp_struct);
            for (i = 0; i < r; i++)
            {
                _bp_init(*F + i);
                status |= _bp_set_poly_gen0(*F + i, fac_tmp->entries + i, K);
            }
            *Flen = r;
            *success = 1;
            goto cleanup;
        }

        if (fac_best->length < 1 || fac_best->length > fac_tmp->length)
        {
            status |= gr_set(alpha_best, alpha_tmp, K);
            FLINT_SWAP(gr_poly_vec_struct, *fac_best, *fac_tmp);
            FLINT_SWAP(fmpz_vec_struct, *exp_best, *exp_tmp);
        }

        if (++local_fac_tries >= 2)
            break;
    }

    if (status != GR_SUCCESS || fac_best->length < 1)
        goto cleanup;

    status |= _bp_taylor_shift_gen1(A, A, alpha_best, K);
    status |= gr_neg(malpha, alpha_best, K);

    r = fac_best->length;

    /* precision for the true factors and for the lifted ones */
    final_order = Aleny;
    lift_order = Aleny;
    for (i = 0; i < Alenx - 1; i++)
        if (CLD[i] > 0 && lift_order > CLD[i])
            lift_order = CLD[i];
    lift_order = lift_order + 4;

    status |= _bp_make_monic_series(monicA, A, lift_order, K);
    status |= _lift_start(L, fac_best->entries, r, monicA, K);
    status |= _lift_continue(L, monicA, lift_order, K);

    gr_mat_clear(N, K);
    gr_mat_init(N, r, r, K);
    status |= gr_mat_one(N, K);

    zas_limit = 1;
    lattice_order = 0;

    status |= _lattice(N, L->lifted_fac, L->r, lift_order, CLD, &lattice_order, A, K);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (gr_mat_nrows(N, K) < 2)
        goto irreducible_shift;
    if (!_mat_is_reduced(N, K))
        goto increase;
    if (gr_mat_nrows(N, K) < gr_mat_ncols(N, K) / 4 * 3)
        status |= _lift_combine(L, N, monicA, K);

try_zas:

    while (status == GR_SUCCESS && gr_mat_nrows(N, K) > 2 &&
                                    2 * L->fac_lift_order < final_order)
    {
        lift_order = 2 * L->fac_lift_order;
        status |= _bp_make_monic_series(monicA, A, lift_order, K);
        status |= _lift_continue(L, monicA, lift_order, K);
        status |= _lattice(N, L->lifted_fac, L->r, lift_order, CLD, &lattice_order, A, K);
        if (status != GR_SUCCESS)
            goto cleanup;
        if (gr_mat_nrows(N, K) < 2)
            goto irreducible_shift;
        if (!_mat_is_reduced(N, K))
            goto increase;
        if (gr_mat_nrows(N, K) < gr_mat_ncols(N, K) / 4 * 3)
            status |= _lift_combine(L, N, monicA, K);
    }

    if (status == GR_SUCCESS && L->fac_lift_order < final_order)
    {
        lift_order = final_order;
        status |= _bp_make_monic_series(monicA, A, lift_order, K);
        status |= _lift_continue(L, monicA, lift_order, K);
    }

    if (status != GR_SUCCESS)
        goto cleanup;

    /* the local factors combined by the rows of N, then by subsets */
    _fac_clear_bp(*F, *Flen, K);
    *F = NULL;
    *Flen = 0;
    status |= _zassenhaus(&zsuccess, zas, zas_limit, F, Flen, malpha, N,
                                     L->lifted_fac, L->r, final_order, A, K);
    if (status != GR_SUCCESS || zsuccess)
    {
        *success = (status == GR_SUCCESS);
        goto cleanup;
    }

    /* subsets of size 1 or 2 from now on */
    zas_limit = 2;

more:

    status |= _lattice(N, L->lifted_fac, L->r, lift_order, CLD, &lattice_order, A, K);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (gr_mat_nrows(N, K) < 2)
        goto irreducible_shift;
    if (!_mat_is_reduced(N, K))
        goto increase;
    if (gr_mat_nrows(N, K) < gr_mat_ncols(N, K) / 4 * 3)
        status |= _lift_combine(L, N, monicA, K);
    goto try_zas;

increase:

    if (lift_order < final_order)
        lift_order += 4 + lift_order / 2;
    else
        lift_order += 1 + lift_order / 8;

    status |= _bp_make_monic_series(monicA, A, lift_order, K);
    status |= _lift_continue(L, monicA, lift_order, K);
    if (status != GR_SUCCESS)
        goto cleanup;
    goto more;

irreducible_shift:

    status |= _bp_taylor_shift_gen1(A, A, malpha, K);

irreducible:

    _fac_clear_bp(*F, *Flen, K);
    *F = FLINT_ARRAY_ALLOC(1, _bp_struct);
    _bp_init(*F + 0);
    _bp_swap(*F + 0, A);
    *Flen = 1;
    *success = (status == GR_SUCCESS);

cleanup:

    _lift_clear(L, K);
    flint_free(CLD);
    gr_mat_clear(N, K);
    gr_poly_clear(Aeval, K);
    gr_poly_clear(fc, K);
    gr_poly_vec_clear(fac_best, K);
    gr_poly_vec_clear(fac_tmp, K);
    fmpz_vec_clear(exp_best);
    fmpz_vec_clear(exp_tmp);
    GR_TMP_CLEAR4(alpha_best, alpha_tmp, malpha, gen, K);
    _bp_clear(monicA, K);
    zassenhaus_prune_clear(zas);
    fmpz_clear(pp);
    fmpz_clear(qq);

    return status;
}

/* A in K[y][x] from x = gen(v0) and y = gen(v1) of A, all of whose terms
   have exponent zero in the other variables */
static int
_bp_from_mpoly(_bp_t B, const gr_mpoly_t A, slong v0, slong v1, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, N = mpoly_words_per_exp(A->bits, mctx), sz = K->sizeof_elem;
    ulong * e = FLINT_ARRAY_ALLOC(mctx->nvars, ulong);
    int status = GR_SUCCESS;

    B->length = 0;
    for (i = 0; i < A->length; i++)
    {
        mpoly_get_monomial_ui(e, A->exps + N * i, A->bits, mctx);
        if ((slong) e[v0] >= B->length)
        {
            slong j;
            _bp_fit_length(B, e[v0] + 1, K);
            for (j = B->length; j <= (slong) e[v0]; j++)
                status |= gr_poly_zero(B->coeffs + j, K);
            B->length = e[v0] + 1;
        }
        status |= gr_poly_set_coeff_scalar(B->coeffs + e[v0], e[v1],
                                       GR_ENTRY(A->coeffs, i, sz), K);
    }
    flint_free(e);
    _bp_normalise(B);
    return status;
}

static int
_bp_to_mpoly(gr_mpoly_t A, flint_bitcnt_t bits, const _bp_t B, slong v0,
                                            slong v1, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, n = 0, N = mpoly_words_per_exp(bits, mctx), sz = K->sizeof_elem;
    ulong * e = flint_calloc(mctx->nvars, sizeof(ulong));
    int status = GR_SUCCESS;

    for (i = 0; i < B->length; i++)
        for (j = 0; j < B->coeffs[i].length; j++)
            n += (gr_is_zero(GR_ENTRY(B->coeffs[i].coeffs, j, sz), K) != T_TRUE);

    gr_mpoly_fit_length_reset_bits(A, n, bits, ctx);
    n = 0;
    for (i = 0; i < B->length; i++)
        for (j = 0; j < B->coeffs[i].length; j++)
        {
            gr_srcptr c = GR_ENTRY(B->coeffs[i].coeffs, j, sz);
            if (gr_is_zero(c, K) == T_TRUE)
                continue;
            e[v0] = i;
            e[v1] = j;
            status |= gr_set(GR_ENTRY(A->coeffs, n, sz), c, K);
            mpoly_set_monomial_ui(A->exps + N * n, e, bits, mctx);
            n++;
        }
    _gr_mpoly_set_length(A, n, ctx);
    flint_free(e);
    gr_mpoly_sort_terms(A, ctx);
    return status;
}

/*
    The irreducible factors of A in two variables (as for a factorization
    core) over a finite field, by _bp_factor_smprime in K[y][x] with x a
    variable in which some exponent is not a multiple of the characteristic
    (A is separable in it). GR_UNABLE if the field has too few elements.
*/
int
_gr_mpoly_factor_irred_bivar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, v0 = 0, v1 = 1, Flen = 0, N = mpoly_words_per_exp(A->bits, mctx);
    _bp_struct * F = NULL;
    _bp_t B;
    gr_poly_t c;
    fmpz_t p;
    ulong * e;
    int success, status = GR_SUCCESS;

    if (mctx->nvars != 2 || gr_ctx_is_finite(K) != T_TRUE)
        return GR_UNABLE;

    /* x: a variable with an exponent prime to p */
    fmpz_init(p);
    if (gr_ctx_fq_prime(p, K) == GR_SUCCESS && fmpz_abs_fits_ui(p))
    {
        ulong pu = fmpz_get_ui(p);
        int found = 0;
        e = FLINT_ARRAY_ALLOC(2, ulong);
        for (i = 0; i < A->length && !found; i++)
        {
            mpoly_get_monomial_ui(e, A->exps + N * i, A->bits, mctx);
            if (e[0] % pu != 0)
                found = 1;
            else if (e[1] % pu != 0)
            {
                v0 = 1;
                v1 = 0;
                found = 1;
            }
        }
        flint_free(e);
    }
    fmpz_clear(p);

    _bp_init(B);
    gr_poly_init(c, K);

    status |= _bp_from_mpoly(B, A, v0, v1, ctx);
    status |= _bp_factor_smprime(&success, c, &F, &Flen, B, 1, K);

    if (status == GR_SUCCESS && !success)
        status = GR_UNABLE;

    if (status == GR_SUCCESS)
    {
        gr_mpoly_vec_set_length(Af, Flen, ctx);
        for (i = 0; i < Flen; i++)
        {
            status |= _bp_to_mpoly(Af->entries + i, A->bits, F + i, v0, v1, ctx);
            status |= gr_mpoly_canonical_associate(Af->entries + i, NULL,
                                                    Af->entries + i, ctx);
        }
    }

    _fac_clear_bp(F, Flen, K);
    _bp_clear(B, K);
    gr_poly_clear(c, K);

    return status;
}

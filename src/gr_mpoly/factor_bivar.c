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
    Bivariate factorization over a finite field K, after the former
    n_bpoly_mod_factor_smprime (Daniel Schultz): A in K[y][x], separable in
    x, is evaluated at y = alpha for a few alpha, the best univariate
    factorization is lifted to K[[y - alpha]][x] by a Hensel tree, the
    combinations of lifted factors that can be true factors are found by
    lattice reduction against the CLD bounds of A (van Hoeij), and the
    true factors are recovered by Zassenhaus recombination of these.
*/

#include <stdlib.h>
#include "longlong.h"
#include "ulong_extras.h"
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

    /* without fast multiplication (Zech logarithms), the padding of the
       substitution costs more than the products of the coefficients */
    if (K->which_ring == GR_CTX_FQ_ZECH)
    {
        slong j;
        gr_poly_t t;

        gr_poly_init(t, K);
        _bp_init(T);
        _bp_fit_length(T, A->length + B->length - 1, K);
        for (i = 0; i < A->length + B->length - 1; i++)
            status |= gr_poly_zero(T->coeffs + i, K);
        for (i = 0; i < A->length; i++)
        {
            if (A->coeffs[i].length == 0)
                continue;
            for (j = 0; j < B->length; j++)
            {
                if (B->coeffs[j].length == 0)
                    continue;
                status |= gr_poly_mullow(t, A->coeffs + i, B->coeffs + j, ylen, K);
                status |= gr_poly_add(T->coeffs + i + j, T->coeffs + i + j, t, K);
            }
        }
        T->length = A->length + B->length - 1;
        _bp_normalise(T);
        _bp_swap(C, T);
        _bp_clear(T, K);
        gr_poly_clear(t, K);
        return status;
    }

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
    slong final_order, lift_order, lattice_order, zas_limit, old_nrows;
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
        if (status != GR_SUCCESS)
            break;
        /* without a generator the points are the images of the integers,
           which repeat from the characteristic on (a finite field whose
           cardinality is unknown, e.g. a gr_poly_quotient) */
        if (t > 0 && p == 0 && gr_is_zero(alpha_tmp, K) == T_TRUE)
            break;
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
    old_nrows = r + 1;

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

    /* subsets of size 1 or 2 from now on, once the lattice has fewer rows
       (the same rows would fail the same way: at the precision of the
       failed attempt the lattice gives nothing new, so it is raised until
       the rows drop, as they must towards the true factors) */
    zas_limit = 2;
    old_nrows = gr_mat_nrows(N, K);

more:

    status |= _lattice(N, L->lifted_fac, L->r, lift_order, CLD, &lattice_order, A, K);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (gr_mat_nrows(N, K) < 2)
        goto irreducible_shift;
    if (!_mat_is_reduced(N, K) || gr_mat_nrows(N, K) >= old_nrows)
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

/*****************************************************************************

    Three or more variables, after the former
    nmod_mpoly_factor_irred_smprime_wang (Daniel Schultz): Wang's leading coefficient method with dense Hensel
    lifting, over a field with enough random points. A is monic in
    lexicographic order, in the variables x0, ..., xn (n >= 2), separable
    in x0; its leading coefficient in x0 is lcA.

*****************************************************************************/

static int
_mpoly_is_scalar(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    slong N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    return A->length == 0 ||
           (A->length == 1 && mpoly_monomial_is_zero(A->exps, N));
}

/* X = x_v - alpha */
static int
_mpoly_xalpha(gr_mpoly_t X, slong v, gr_srcptr alpha, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t c;
    int status;

    gr_mpoly_init(c, ctx);
    status = gr_mpoly_gen(X, v, ctx);
    status |= gr_mpoly_set_scalar(c, alpha, ctx);
    status |= gr_mpoly_sub(X, X, c, ctx);
    gr_mpoly_clear(c, ctx);
    return status;
}

/* E = the sum of the terms [start, end) of A (unpacked exponents e, nvars
   per term, equal in the variables before v) with x_u, u >= v, replaced by
   the polynomial alphas[u - 1] in y (Horner's rule in each variable) */
static int
_eval_rest_rec(gr_poly_t E, const gr_mpoly_t A, const ulong * e, slong start,
        slong end, slong v, slong nvars, const gr_poly_struct * alphas,
        gr_poly_struct * tmp, gr_ctx_t K)
{
    slong i, stop, sz = K->sizeof_elem;
    ulong cur;
    gr_poly_struct * F = tmp + 2 * v, * t = tmp + 2 * v + 1;
    const gr_poly_struct * a = alphas + v - 1;
    int status = GR_SUCCESS;

    if (v >= nvars)
    {
        gr_poly_fit_length(E, 1, K);
        status |= gr_set(E->coeffs, GR_ENTRY(A->coeffs, start, sz), K);
        for (i = start + 1; i < end; i++)
            status |= gr_add(E->coeffs, E->coeffs, GR_ENTRY(A->coeffs, i, sz), K);
        _gr_poly_set_length(E, 1, K);
        _gr_poly_normalise(E, K);
        return status;
    }

    status |= gr_poly_zero(E, K);

    /* Horner's rule in x_v */
    cur = e[nvars * start + v];
    for (i = start; i < end && status == GR_SUCCESS; i = stop)
    {
        ulong ei = e[nvars * i + v];

        for (stop = i + 1; stop < end && e[nvars * stop + v] == ei; stop++)
            ;

        if (ei != cur)
        {
            if (E->length > 0)
            {
                if (cur - ei == 1)
                {
                    status |= gr_poly_mul(F, E, a, K);
                }
                else
                {
                    status |= gr_poly_pow_ui(t, a, cur - ei, K);
                    status |= gr_poly_mul(F, E, t, K);
                }
                gr_poly_swap(E, F, K);
            }
            cur = ei;
        }

        if (v + 1 >= nvars && stop == i + 1)
        {
            status |= gr_poly_add_scalar(E, E, GR_ENTRY(A->coeffs, i, sz), K);
        }
        else
        {
            status |= _eval_rest_rec(F, A, e, i, stop, v + 1, nvars, alphas, tmp, K);
            status |= gr_poly_add(E, E, F, K);
        }
    }

    if (cur > 0 && E->length > 0)
    {
        if (cur == 1)
        {
            status |= gr_poly_mul(F, E, a, K);
        }
        else
        {
            status |= gr_poly_pow_ui(t, a, cur, K);
            status |= gr_poly_mul(F, E, t, K);
        }
        gr_poly_swap(E, F, K);
    }

    return status;
}

static gr_poly_struct *
_eval_rest_tmp_init(slong nvars, gr_ctx_t K)
{
    slong i;
    gr_poly_struct * tmp = FLINT_ARRAY_ALLOC(2 * (nvars + 1), gr_poly_struct);
    for (i = 0; i < 2 * (nvars + 1); i++)
        gr_poly_init(tmp + i, K);
    return tmp;
}

static void
_eval_rest_tmp_clear(gr_poly_struct * tmp, slong nvars, gr_ctx_t K)
{
    slong i;
    for (i = 0; i < 2 * (nvars + 1); i++)
        gr_poly_clear(tmp + i, K);
    flint_free(tmp);
}

static ulong *
_unpack_exps(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, nvars = mctx->nvars, N = mpoly_words_per_exp(A->bits, mctx);
    ulong * e = FLINT_ARRAY_ALLOC(nvars * FLINT_MAX(A->length, 1), ulong);
    for (i = 0; i < A->length; i++)
        mpoly_get_monomial_ui(e + nvars * i, A->exps + N * i, A->bits, mctx);
    return e;
}

/* E in K[y] = A with x_v -> alphas[v - 1] for v >= 1 (A free of x0) */
static int
_eval_rest_poly(gr_poly_t E, const gr_mpoly_t A, const gr_poly_struct * alphas,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong nvars = GR_MPOLY_NVARS(ctx);
    ulong * e = _unpack_exps(A, ctx);
    gr_poly_struct * tmp = _eval_rest_tmp_init(nvars, K);
    int status = GR_SUCCESS;

    if (A->length == 0)
        status |= gr_poly_zero(E, K);
    else
        status |= _eval_rest_rec(E, A, e, 0, A->length, 1, nvars, alphas, tmp, K);
    _eval_rest_tmp_clear(tmp, nvars, K);
    flint_free(e);
    return status;
}

/* B in K[y][x0] = A with x_v -> alphas[v - 1] for v >= 1 */
static int
_eval_rest_bp(_bp_t B, const gr_mpoly_t A, const gr_poly_struct * alphas,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong nvars = GR_MPOLY_NVARS(ctx), i, j, stop;
    ulong * e = _unpack_exps(A, ctx);
    gr_poly_struct * tmp = _eval_rest_tmp_init(nvars, K);
    int status = GR_SUCCESS;

    B->length = 0;
    for (i = 0; i < A->length && status == GR_SUCCESS; i = stop)
    {
        ulong d = e[nvars * i + 0];
        for (stop = i + 1; stop < A->length && e[nvars * stop + 0] == d; stop++)
            ;
        if ((slong) d >= B->length)
        {
            _bp_fit_length(B, d + 1, K);
            for (j = B->length; j <= (slong) d; j++)
                status |= gr_poly_zero(B->coeffs + j, K);
            B->length = d + 1;
        }
        status |= _eval_rest_rec(B->coeffs + d, A, e, i, stop, 1, nvars, alphas, tmp, K);
    }
    _bp_normalise(B);
    _eval_rest_tmp_clear(tmp, nvars, K);
    flint_free(e);
    return status;
}

/* A in x0 alone (with bits) = B(x0, 0) */
static int
_mpoly_set_bp_y0(gr_mpoly_t A, flint_bitcnt_t bits, const _bp_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, n = 0, N = mpoly_words_per_exp(bits, mctx), sz = K->sizeof_elem;
    ulong * e = flint_calloc(mctx->nvars, sizeof(ulong));
    int status = GR_SUCCESS;

    gr_mpoly_fit_length_reset_bits(A, B->length, bits, ctx);
    for (i = B->length - 1; i >= 0; i--)
    {
        if (B->coeffs[i].length == 0 ||
            gr_is_zero(B->coeffs[i].coeffs, K) == T_TRUE)
            continue;
        e[0] = i;
        status |= gr_set(GR_ENTRY(A->coeffs, n, sz), B->coeffs[i].coeffs, K);
        mpoly_set_monomial_ui(A->exps + N * n, e, bits, mctx);
        n++;
    }
    _gr_mpoly_set_length(A, n, ctx);
    flint_free(e);
    return status;
}

/* L = the coefficient of the highest power of x0 in A (x0 kept at 0) */
static int
_mpoly_get_lead0(gr_mpoly_t L, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t u;
    int status;

    gr_mpoly_univar_init(u, ctx);
    status = gr_mpoly_to_univar(u, A, 0, ctx);
    if (status == GR_SUCCESS && u->length > 0)
        status |= gr_mpoly_set(L, u->coeffs + 0, ctx);
    gr_mpoly_univar_clear(u, ctx);
    return status;
}

/* B = A with its leading coefficient in x0 replaced by c */
static int
_mpoly_set_lead0(gr_mpoly_t B, const gr_mpoly_t A, const gr_mpoly_t c,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t u;
    int status;

    gr_mpoly_univar_init(u, ctx);
    status = gr_mpoly_to_univar(u, A, 0, ctx);
    if (status == GR_SUCCESS && u->length > 0)
    {
        status |= gr_mpoly_set(u->coeffs + 0, c, ctx);
        status |= _gr_mpoly_from_univar(B, A->bits, u, 0, ctx);
    }
    gr_mpoly_univar_clear(u, ctx);
    return status;
}

/* the monic gcd of the coefficients of A in x0 */
static int
_mpoly_content0(gr_mpoly_t g, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t u;
    slong i;
    int status;

    gr_mpoly_univar_init(u, ctx);
    status = gr_mpoly_to_univar(u, A, 0, ctx);
    status |= gr_mpoly_zero(g, ctx);
    for (i = 0; i < u->length && status == GR_SUCCESS; i++)
    {
        status |= gr_mpoly_gcd(g, g, u->coeffs + i, ctx);
        if (g->length == 1 && gr_mpoly_is_one(g, ctx) == T_TRUE)
            break;
    }
    gr_mpoly_univar_clear(u, ctx);
    return status;
}

/* the number of times f divides g (both monic, f of positive degree),
   dividing it out */
static slong
_poly_remove(gr_poly_t g, const gr_poly_t f, gr_ctx_t K)
{
    gr_poly_t q, r;
    slong k = 0;

    gr_poly_init(q, K);
    gr_poly_init(r, K);
    while (g->length >= f->length)
    {
        if (gr_poly_divrem(q, r, g, f, K) != GR_SUCCESS || r->length != 0)
            break;
        gr_poly_swap(g, q, K);
        k++;
    }
    gr_poly_clear(q, K);
    gr_poly_clear(r, K);
    return k;
}

/*
    Wang's leading coefficient distribution: lc_divs[j] is the product of
    the factors lcAfac[i]^k with lcAfac[i](alphas)^k dividing the leading
    coefficient of Auf[j] times the content Auc. *success = 0 if the
    evaluated factors of lcA do not separate.
*/
static int
_lcc_wang(int * success, gr_mpoly_struct * lc_divs, const gr_mpoly_vec_t lcAfac,
        const gr_poly_t Auc, const _bp_struct * Auf, slong r,
        const gr_poly_struct * alphas, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, k, nf = lcAfac->length;
    gr_poly_struct * ev, * d;
    gr_poly_t Q, R;
    gr_mpoly_t t;
    int status = GR_SUCCESS;

    *success = 0;

    gr_poly_init(Q, K);
    gr_poly_init(R, K);
    gr_mpoly_init(t, ctx);
    ev = FLINT_ARRAY_ALLOC(nf, gr_poly_struct);
    d = FLINT_ARRAY_ALLOC(nf + 1, gr_poly_struct);
    for (i = 0; i < nf; i++)
        gr_poly_init(ev + i, K);
    for (i = 0; i < nf + 1; i++)
        gr_poly_init(d + i, K);

    for (j = 0; j < nf; j++)
        status |= _eval_rest_poly(ev + j, lcAfac->entries + j, alphas, ctx);

    status |= gr_poly_set(d + 0, Auc, K);
    for (i = 0; i < nf && status == GR_SUCCESS; i++)
    {
        status |= gr_poly_make_monic(Q, ev + i, K);
        if (Q->length < 2)
            goto cleanup;
        for (j = i; j >= 0; j--)
        {
            status |= gr_poly_set(R, d + j, K);
            while (status == GR_SUCCESS && R->length > 1)
            {
                status |= gr_poly_gcd(R, R, Q, K);
                if (R->length > 1)
                    status |= gr_poly_divexact(Q, Q, R, K);
                if (Q->length < 2)
                    goto cleanup;
            }
        }
        status |= gr_poly_set(d + i + 1, Q, K);
    }

    for (j = 0; j < r && status == GR_SUCCESS; j++)
    {
        status |= gr_mpoly_one(lc_divs + j, ctx);
        status |= gr_poly_mul(R, Auf[j].coeffs + Auf[j].length - 1, Auc, K);
        for (i = nf - 1; i >= 0 && status == GR_SUCCESS; i--)
        {
            status |= gr_poly_make_monic(Q, ev + i, K);
            if (Q->length < 2)
                continue;
            status |= gr_poly_make_monic(R, R, K);
            k = _poly_remove(R, Q, K);
            status |= gr_mpoly_pow_ui(t, lcAfac->entries + i, k, ctx);
            status |= gr_mpoly_mul(lc_divs + j, lc_divs + j, t, ctx);
        }
    }

    *success = (status == GR_SUCCESS);

cleanup:
    gr_poly_clear(Q, K);
    gr_poly_clear(R, K);
    gr_mpoly_clear(t, ctx);
    for (i = 0; i < nf; i++)
        gr_poly_clear(ev + i, K);
    for (i = 0; i < nf + 1; i++)
        gr_poly_clear(d + i, K);
    flint_free(ev);
    flint_free(d);
    return status;
}

/****************** multivariate partial fractions **************************/

/*
    Over the variables x0, ..., xw: for betas b_0, ..., b_{r-1} (pairwise
    prime images at x_l = alpha[l - 1] for l >= 1), the deltas with
    sum_i delta_i prod_{j != i} b_j = t, by recursion on the variables
    through the expansions in powers of (x_l - alpha[l - 1]), and in x0 by
    the univariate inverses.
*/
typedef struct
{
    slong w, r;
    gr_poly_struct * dbetas;            /* b_i at all points, in x0 */
    gr_poly_struct * inv_prod_dbetas;   /* (prod_{j != i} b_j)^-1 mod b_i */
    gr_mpoly_struct * mbetas;           /* (w + 1) r: b_i at level l */
    gr_mpoly_struct * prod_mbetas;
    gr_mpoly_vec_struct * prod_mbetas_coeffs;
    gr_mpoly_struct * deltas;           /* (w + 1) r */
    gr_mpoly_vec_struct * delta_coeffs;
    gr_mpoly_struct * xalpha;           /* w + 1 */
}
_pfrac_struct;

typedef _pfrac_struct _pfrac_t[1];

/* the coefficients of A in powers of X = x_l - alpha (A in x0, ..., x_l) */
static int
_mpoly_to_mpolyv(gr_mpoly_vec_t V, const gr_mpoly_t A, const gr_mpoly_t X,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t q, t;
    int status = GR_SUCCESS;

    gr_mpoly_init(q, ctx);
    gr_mpoly_init(t, ctx);
    status |= gr_mpoly_set(t, A, ctx);
    gr_mpoly_vec_set_length(V, 0, ctx);
    while (t->length > 0 && status == GR_SUCCESS)
    {
        gr_mpoly_vec_fit_length(V, V->length + 1, ctx);
        status |= gr_mpoly_divrem(q, V->entries + V->length, t, X, ctx);
        V->length++;
        gr_mpoly_swap(t, q, ctx);
    }
    gr_mpoly_clear(q, ctx);
    gr_mpoly_clear(t, ctx);
    return status;
}

static int
_mpoly_from_mpolyv(gr_mpoly_t A, const gr_mpoly_vec_t V, const gr_mpoly_t X,
                                                        gr_mpoly_ctx_t ctx)
{
    slong i;
    gr_mpoly_t t;
    int status = GR_SUCCESS;

    gr_mpoly_init(t, ctx);
    status |= gr_mpoly_zero(A, ctx);
    for (i = V->length - 1; i >= 0; i--)
    {
        status |= gr_mpoly_mul(t, A, X, ctx);
        status |= gr_mpoly_add(A, t, V->entries + i, ctx);
    }
    gr_mpoly_clear(t, ctx);
    return status;
}

/* the univariate polynomial in x0 of A (only x0 present) */
static int
_mpoly_get_poly0(gr_poly_t p, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, N = mpoly_words_per_exp(A->bits, mctx);
    ulong * e = FLINT_ARRAY_ALLOC(mctx->nvars, ulong);
    int status = gr_poly_zero(p, K);

    for (i = 0; i < A->length; i++)
    {
        slong v;
        mpoly_get_monomial_ui(e, A->exps + N * i, A->bits, mctx);
        for (v = 1; v < mctx->nvars; v++)
            if (e[v] != 0)
                status |= GR_UNABLE;
        status |= gr_poly_set_coeff_scalar(p, e[0], GR_ENTRY(A->coeffs, i, K->sizeof_elem), K);
    }
    flint_free(e);
    return status;
}

static int
_mpoly_set_poly0(gr_mpoly_t A, flint_bitcnt_t bits, const gr_poly_t p, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, n = 0, N = mpoly_words_per_exp(bits, mctx), sz = K->sizeof_elem;
    ulong * e = flint_calloc(mctx->nvars, sizeof(ulong));
    int status = GR_SUCCESS;

    gr_mpoly_fit_length_reset_bits(A, p->length, bits, ctx);
    for (i = p->length - 1; i >= 0; i--)
    {
        if (gr_is_zero(GR_ENTRY(p->coeffs, i, sz), K) == T_TRUE)
            continue;
        e[0] = i;
        status |= gr_set(GR_ENTRY(A->coeffs, n, sz), GR_ENTRY(p->coeffs, i, sz), K);
        mpoly_set_monomial_ui(A->exps + N * n, e, bits, mctx);
        n++;
    }
    _gr_mpoly_set_length(A, n, ctx);
    flint_free(e);
    return status;
}

static int
_pfrac_init(_pfrac_t I, slong r, slong w, const gr_mpoly_struct * betas,
                                gr_srcptr alpha, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, k, sz = K->sizeof_elem;
    gr_poly_t G, S, pq;
    int status = GR_SUCCESS;

    I->r = r;
    I->w = w;
    I->dbetas = FLINT_ARRAY_ALLOC(r, gr_poly_struct);
    I->inv_prod_dbetas = FLINT_ARRAY_ALLOC(r, gr_poly_struct);
    I->mbetas = FLINT_ARRAY_ALLOC((w + 1) * r, gr_mpoly_struct);
    I->prod_mbetas = FLINT_ARRAY_ALLOC((w + 1) * r, gr_mpoly_struct);
    I->prod_mbetas_coeffs = FLINT_ARRAY_ALLOC((w + 1) * r, gr_mpoly_vec_struct);
    I->deltas = FLINT_ARRAY_ALLOC((w + 1) * r, gr_mpoly_struct);
    I->delta_coeffs = FLINT_ARRAY_ALLOC((w + 1) * r, gr_mpoly_vec_struct);
    I->xalpha = FLINT_ARRAY_ALLOC(w + 1, gr_mpoly_struct);

    for (i = 0; i <= w; i++)
    {
        gr_mpoly_init(I->xalpha + i, ctx);
        if (i > 0)
            status |= _mpoly_xalpha(I->xalpha + i, i, GR_ENTRY(alpha, i - 1, sz), ctx);
        for (j = 0; j < r; j++)
        {
            gr_mpoly_init(I->mbetas + i * r + j, ctx);
            gr_mpoly_init(I->prod_mbetas + i * r + j, ctx);
            gr_mpoly_vec_init(I->prod_mbetas_coeffs + i * r + j, 0, ctx);
            gr_mpoly_init(I->deltas + i * r + j, ctx);
            gr_mpoly_vec_init(I->delta_coeffs + i * r + j, 0, ctx);
        }
    }

    for (j = 0; j < r; j++)
        status |= gr_mpoly_set(I->mbetas + w * r + j, betas + j, ctx);
    for (i = w - 1; i >= 0; i--)
        for (j = 0; j < r; j++)
            status |= gr_mpoly_evaluate_one(I->mbetas + i * r + j,
                    I->mbetas + (i + 1) * r + j, i + 1, GR_ENTRY(alpha, i, sz), ctx);

    for (j = 0; j < r; j++)
    {
        gr_poly_init(I->dbetas + j, K);
        gr_poly_init(I->inv_prod_dbetas + j, K);
        status |= _mpoly_get_poly0(I->dbetas + j, I->mbetas + 0 * r + j, ctx);
        if (I->dbetas[j].length - 1 != gr_mpoly_degree_si(betas + j, 0, ctx))
            status |= GR_UNABLE;
    }

    for (i = w; i >= 0; i--)
        for (j = 0; j < r; j++)
        {
            status |= gr_mpoly_one(I->prod_mbetas + i * r + j, ctx);
            for (k = 0; k < r; k++)
                if (k != j)
                    status |= gr_mpoly_mul(I->prod_mbetas + i * r + j,
                            I->prod_mbetas + i * r + j, I->mbetas + i * r + k, ctx);
            if (i > 0)
                status |= _mpoly_to_mpolyv(I->prod_mbetas_coeffs + i * r + j,
                            I->prod_mbetas + i * r + j, I->xalpha + i, ctx);
        }

    gr_poly_init(G, K);
    gr_poly_init(S, K);
    gr_poly_init(pq, K);
    for (j = 0; j < r && status == GR_SUCCESS; j++)
    {
        status |= gr_poly_one(pq, K);
        for (k = 0; k < r; k++)
            if (k != j)
                status |= gr_poly_mul(pq, pq, I->dbetas + k, K);
        status |= gr_poly_xgcd(G, S, I->inv_prod_dbetas + j, I->dbetas + j, pq, K);
        if (status != GR_SUCCESS || G->length != 1)
        {
            status |= GR_UNABLE;
            break;
        }
        if (gr_is_one(G->coeffs, K) != T_TRUE)
        {
            gr_ptr c;
            GR_TMP_INIT(c, K);
            status |= gr_inv(c, G->coeffs, K);
            status |= gr_poly_mul_scalar(I->inv_prod_dbetas + j, I->inv_prod_dbetas + j, c, K);
            GR_TMP_CLEAR(c, K);
        }
    }
    gr_poly_clear(G, K);
    gr_poly_clear(S, K);
    gr_poly_clear(pq, K);

    return status;
}

static void
_pfrac_clear(_pfrac_t I, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, r = I->r, w = I->w;

    for (i = 0; i <= w; i++)
    {
        gr_mpoly_clear(I->xalpha + i, ctx);
        for (j = 0; j < r; j++)
        {
            gr_mpoly_clear(I->mbetas + i * r + j, ctx);
            gr_mpoly_clear(I->prod_mbetas + i * r + j, ctx);
            gr_mpoly_vec_clear(I->prod_mbetas_coeffs + i * r + j, ctx);
            gr_mpoly_clear(I->deltas + i * r + j, ctx);
            gr_mpoly_vec_clear(I->delta_coeffs + i * r + j, ctx);
        }
    }
    for (j = 0; j < r; j++)
    {
        gr_poly_clear(I->dbetas + j, K);
        gr_poly_clear(I->inv_prod_dbetas + j, K);
    }
    flint_free(I->dbetas);
    flint_free(I->inv_prod_dbetas);
    flint_free(I->mbetas);
    flint_free(I->prod_mbetas);
    flint_free(I->prod_mbetas_coeffs);
    flint_free(I->deltas);
    flint_free(I->delta_coeffs);
    flint_free(I->xalpha);
}

/* the deltas at level l for t (clobbered); *ok = 0 if their degrees in x_l
   exceed degs[l] (no solution) */
static int
_pfrac(int * ok, slong l, gr_mpoly_t t, const slong * degs, _pfrac_t I,
                                        flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, k, r = I->r;
    gr_mpoly_struct * deltas = I->deltas + l * r;
    int status = GR_SUCCESS;

    *ok = 1;

    if (l < 1)
    {
        gr_poly_t p, q, s;
        gr_poly_init(p, K);
        gr_poly_init(q, K);
        gr_poly_init(s, K);
        status |= _mpoly_get_poly0(p, t, ctx);
        for (i = 0; i < r && status == GR_SUCCESS; i++)
        {
            status |= gr_poly_rem(q, p, I->dbetas + i, K);
            status |= gr_poly_mul(s, q, I->inv_prod_dbetas + i, K);
            status |= gr_poly_rem(q, s, I->dbetas + i, K);
            status |= _mpoly_set_poly0(deltas + i, bits, q, ctx);
        }
        gr_poly_clear(p, K);
        gr_poly_clear(q, K);
        gr_poly_clear(s, K);
        return status;
    }

    {
        gr_mpoly_struct * newdeltas = I->deltas + (l - 1) * r;
        gr_mpoly_vec_struct * dc = I->delta_coeffs + l * r;
        gr_mpoly_vec_struct * pc = I->prod_mbetas_coeffs + l * r;
        gr_mpoly_t q, newt, qt;

        gr_mpoly_init(q, ctx);
        gr_mpoly_init(newt, ctx);
        gr_mpoly_init(qt, ctx);

        for (i = 0; i < r; i++)
            gr_mpoly_vec_set_length(dc + i, 0, ctx);

        for (k = 0; k <= degs[l] && status == GR_SUCCESS && *ok; k++)
        {
            status |= gr_mpoly_divrem(q, newt, t, I->xalpha + l, ctx);
            gr_mpoly_swap(t, q, ctx);

            for (j = 0; j < k; j++)
                for (i = 0; i < r; i++)
                {
                    if (j >= dc[i].length || k - j >= pc[i].length)
                        continue;
                    status |= gr_mpoly_mul(qt, dc[i].entries + j, pc[i].entries + k - j, ctx);
                    status |= gr_mpoly_sub(newt, newt, qt, ctx);
                }

            if (newt->length == 0)
                continue;

            status |= _pfrac(ok, l - 1, newt, degs, I, bits, ctx);
            if (status != GR_SUCCESS || !*ok)
                break;

            for (i = 0; i < r; i++)
            {
                if (newdeltas[i].length == 0)
                    continue;
                if (k + pc[i].length - 1 > degs[l])
                {
                    *ok = 0;
                    break;
                }
                if (dc[i].length <= k)
                {
                    slong m;
                    gr_mpoly_vec_fit_length(dc + i, k + 1, ctx);
                    for (m = dc[i].length; m <= k; m++)
                        status |= gr_mpoly_zero(dc[i].entries + m, ctx);
                    dc[i].length = k + 1;
                }
                status |= gr_mpoly_set(dc[i].entries + k, newdeltas + i, ctx);
            }
        }

        for (i = 0; i < r && status == GR_SUCCESS && *ok; i++)
            status |= _mpoly_from_mpolyv(deltas + i, dc + i, I->xalpha + l, ctx);

        gr_mpoly_clear(q, ctx);
        gr_mpoly_clear(newt, ctx);
        gr_mpoly_clear(qt, ctx);
    }

    return status;
}

/*
    As _hlift below, on the coefficients B[i][j] of the factors in powers of
    X = x_m - alpha[m-1], with the partial products U[k] = B[k] ... B[r-1]
    (k = 1, ..., r - 2; for r = 2, U[1] is B[1]) kept up to date, so that
    each step needs the coefficient j of the products only.
*/
static int
_hlift_quartic(int * ok, slong m, gr_mpoly_struct * f, slong r, gr_srcptr alpha,
            const gr_mpoly_t A, const slong * degs, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, k, tdeg, D = degs[m], sz = K->sizeof_elem;
    gr_mpoly_t Aq, t, t1, t2, xalpha;
    gr_mpoly_struct * betas, * deltas;
    gr_mpoly_vec_struct * B, * U;
    slong * blen;
    _pfrac_t I;
    int status = GR_SUCCESS;

    *ok = 0;

    B = FLINT_ARRAY_ALLOC(2 * r, gr_mpoly_vec_struct);
    U = B + r;
    blen = FLINT_ARRAY_ALLOC(r, slong);
    betas = FLINT_ARRAY_ALLOC(r, gr_mpoly_struct);

    gr_mpoly_init(Aq, ctx);
    gr_mpoly_init(t, ctx);
    gr_mpoly_init(t1, ctx);
    gr_mpoly_init(t2, ctx);
    gr_mpoly_init(xalpha, ctx);

    status |= _mpoly_xalpha(xalpha, m, GR_ENTRY(alpha, m - 1, sz), ctx);

    for (k = 0; k < r; k++)
    {
        gr_mpoly_vec_init(U + k, D + 1, ctx);
        gr_mpoly_vec_init(B + k, 0, ctx);
        status |= _mpoly_to_mpolyv(B + k, f + k, xalpha, ctx);
        blen[k] = B[k].length;
        gr_mpoly_vec_fit_length(B + k, D + 1, ctx);
        for (j = B[k].length; j <= D; j++)
            status |= gr_mpoly_zero(B[k].entries + j, ctx);
        B[k].length = D + 1;
        gr_mpoly_set_shallow(betas + k, B[k].entries + 0, ctx);
    }

    status |= _pfrac_init(I, r, m - 1, betas, alpha, ctx);
    deltas = I->deltas + (m - 1) * r;
    if (status != GR_SUCCESS)
        goto cleanup;

    if (r > 2)
    {
        k = r - 2;
        status |= gr_mpoly_mul(U[k].entries + 0, B[k].entries + 0, B[k + 1].entries + 0, ctx);
        for (k--; k >= 1; k--)
            status |= gr_mpoly_mul(U[k].entries + 0, B[k].entries + 0, U[k + 1].entries + 0, ctx);
    }

    status |= gr_mpoly_divrem(t2, t, A, xalpha, ctx);
    gr_mpoly_swap(Aq, t2, ctx);

    for (j = 1; j <= D && status == GR_SUCCESS; j++)
    {
        const gr_mpoly_vec_struct * U1 = (r > 2) ? U + 1 : B + 1;
        int pok;

        if (r > 2)
        {
            k = r - 2;
            status |= gr_mpoly_zero(U[k].entries + j, ctx);
            for (i = 0; i <= j; i++)
            {
                if (B[k].entries[i].length == 0 || B[k + 1].entries[j - i].length == 0)
                    continue;
                status |= gr_mpoly_mul(t1, B[k].entries + i, B[k + 1].entries + j - i, ctx);
                status |= gr_mpoly_add(U[k].entries + j, U[k].entries + j, t1, ctx);
            }
            for (k--; k >= 1; k--)
            {
                status |= gr_mpoly_zero(U[k].entries + j, ctx);
                for (i = 0; i <= j; i++)
                {
                    if (B[k].entries[i].length == 0 || U[k + 1].entries[j - i].length == 0)
                        continue;
                    status |= gr_mpoly_mul(t1, B[k].entries + i, U[k + 1].entries + j - i, ctx);
                    status |= gr_mpoly_add(U[k].entries + j, U[k].entries + j, t1, ctx);
                }
            }
        }

        /* t = the coefficient of X^j of A - B[0] U[1] */
        status |= gr_mpoly_divrem(t2, t, Aq, xalpha, ctx);
        gr_mpoly_swap(Aq, t2, ctx);
        for (i = 0; i <= j; i++)
        {
            if (B[0].entries[i].length == 0 || U1->entries[j - i].length == 0)
                continue;
            status |= gr_mpoly_mul(t1, B[0].entries + i, U1->entries + j - i, ctx);
            status |= gr_mpoly_sub(t, t, t1, ctx);
        }

        if (t->length == 0)
            continue;

        status |= _pfrac(&pok, m - 1, t, degs, I, A->bits, ctx);
        if (status != GR_SUCCESS || !pok)
            goto cleanup;

        tdeg = 0;
        for (i = 0; i < r; i++)
        {
            status |= gr_mpoly_add(B[i].entries + j, B[i].entries + j, deltas + i, ctx);
            if (B[i].entries[j].length != 0)
                blen[i] = FLINT_MAX(blen[i], j + 1);
            tdeg += blen[i] - 1;
        }

        if (tdeg > D)
            goto cleanup;

        if (r > 2)
        {
            /* the corrections of the U[k] at X^j */
            k = r - 2;
            status |= gr_mpoly_mul(t, B[k].entries + 0, deltas + k + 1, ctx);
            status |= gr_mpoly_mul(t1, deltas + k, B[k + 1].entries + 0, ctx);
            status |= gr_mpoly_add(t, t, t1, ctx);
            status |= gr_mpoly_add(U[k].entries + j, U[k].entries + j, t, ctx);
            for (k--; k >= 1; k--)
            {
                status |= gr_mpoly_mul(t1, B[k].entries + 0, t, ctx);
                gr_mpoly_swap(t, t1, ctx);
                status |= gr_mpoly_mul(t1, deltas + k, U[k + 1].entries + 0, ctx);
                status |= gr_mpoly_add(t, t, t1, ctx);
                status |= gr_mpoly_add(U[k].entries + j, U[k].entries + j, t, ctx);
            }
        }
    }

    if (status == GR_SUCCESS)
    {
        *ok = 1;
        for (i = 0; i < r; i++)
        {
            B[i].length = blen[i];
            status |= _mpoly_from_mpolyv(f + i, B + i, xalpha, ctx);
        }
    }

cleanup:
    _pfrac_clear(I, ctx);
    for (k = 0; k < r; k++)
    {
        gr_mpoly_vec_clear(U + k, ctx);
        gr_mpoly_vec_clear(B + k, ctx);
    }
    flint_free(B);
    flint_free(blen);
    flint_free(betas);
    gr_mpoly_clear(Aq, ctx);
    gr_mpoly_clear(t, ctx);
    gr_mpoly_clear(t1, ctx);
    gr_mpoly_clear(t2, ctx);
    gr_mpoly_clear(xalpha, ctx);

    if (status == GR_UNABLE)
        status = GR_SUCCESS;

    return status;
}

/* f[0] ... f[r-1] = A mod (x_m - alpha[m-1]), in x0, ..., x_m: lifted to
   A (*ok = 0 if not possible within the degrees degs) */
static int
_hlift(int * ok, slong m, gr_mpoly_struct * f, slong r, gr_srcptr alpha,
            const gr_mpoly_t A, const slong * degs, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, sz = K->sizeof_elem;
    gr_mpoly_t e, t, pw, xalpha, q;
    gr_mpoly_struct * betas, * deltas;
    _pfrac_t I;
    int status = GR_SUCCESS;

    *ok = 0;

    gr_mpoly_init(e, ctx);
    gr_mpoly_init(t, ctx);
    gr_mpoly_init(pw, ctx);
    gr_mpoly_init(xalpha, ctx);
    gr_mpoly_init(q, ctx);

    betas = FLINT_ARRAY_ALLOC(r, gr_mpoly_struct);
    for (i = 0; i < r; i++)
    {
        gr_mpoly_init(betas + i, ctx);
        status |= gr_mpoly_evaluate_one(betas + i, f + i, m, GR_ENTRY(alpha, m - 1, sz), ctx);
    }

    status |= gr_mpoly_mul(t, f + 0, f + 1, ctx);
    for (i = 2; i < r; i++)
        status |= gr_mpoly_mul(t, t, f + i, ctx);
    status |= gr_mpoly_sub(e, A, t, ctx);

    status |= gr_mpoly_one(pw, ctx);
    status |= _mpoly_xalpha(xalpha, m, GR_ENTRY(alpha, m - 1, sz), ctx);

    status |= _pfrac_init(I, r, m - 1, betas, alpha, ctx);
    deltas = I->deltas + (m - 1) * r;

    if (status == GR_SUCCESS)
    {
        for (j = 1; j <= degs[m] && status == GR_SUCCESS; j++)
        {
            int pok;

            if (e->length == 0)
            {
                *ok = 1;
                break;
            }

            status |= gr_mpoly_mul(pw, pw, xalpha, ctx);
            status |= gr_mpoly_divides(q, e, pw, ctx);
            status |= gr_mpoly_evaluate_one(t, q, m, GR_ENTRY(alpha, m - 1, sz), ctx);

            status |= _pfrac(&pok, m - 1, t, degs, I, A->bits, ctx);
            if (status != GR_SUCCESS || !pok)
                break;

            for (i = 0; i < r; i++)
            {
                status |= gr_mpoly_mul(t, deltas + i, pw, ctx);
                status |= gr_mpoly_add(f + i, f + i, t, ctx);
            }

            status |= gr_mpoly_mul(t, f + 0, f + 1, ctx);
            for (i = 2; i < r; i++)
                status |= gr_mpoly_mul(t, t, f + i, ctx);
            status |= gr_mpoly_sub(e, A, t, ctx);
        }

        if (status == GR_SUCCESS && e->length == 0)
            *ok = 1;
    }

    _pfrac_clear(I, ctx);
    gr_mpoly_clear(e, ctx);
    gr_mpoly_clear(t, ctx);
    gr_mpoly_clear(pw, ctx);
    gr_mpoly_clear(xalpha, ctx);
    gr_mpoly_clear(q, ctx);
    for (i = 0; i < r; i++)
        gr_mpoly_clear(betas + i, ctx);
    flint_free(betas);

    /* a failed lift (no solution of the partial fractions) is not an error */
    if (status == GR_UNABLE)
        status = GR_SUCCESS;

    return status;
}

/* a uniformly random element of K (of q elements, q < 2^64; else gr_randtest) */
static int
_rand_elem(gr_ptr x, flint_rand_t state, ulong q, ulong p, gr_srcptr gen, gr_ctx_t K)
{
    if (q == 0)
        return gr_randtest(x, state, K);
    return _elem_from_index(x, n_urandint(state, q), p, gen, K);
}

typedef struct
{
    ulong q, p;     /* the size (0 if large) and characteristic (0 if large
                       or for prime fields) for _elem_from_index */
    gr_ptr gen;
}
_field_info_struct;

static void
_field_info_init(_field_info_struct * F, gr_ctx_t K)
{
    fmpz_t t;
    slong d;

    fmpz_init(t);
    F->q = F->p = 0;
    F->gen = gr_heap_init(K);
    if (gr_ctx_cardinality_fmpz(t, K) == GR_SUCCESS && fmpz_abs_fits_ui(t))
        F->q = fmpz_get_ui(t);
    if (gr_ctx_fq_degree(&d, K) == GR_SUCCESS && d > 1 &&
        gr_gen(F->gen, K) == GR_SUCCESS &&
        gr_ctx_fq_prime(t, K) == GR_SUCCESS && fmpz_abs_fits_ui(t))
        F->p = fmpz_get_ui(t);
    fmpz_clear(t);
}

static void
_field_info_clear(_field_info_struct * F, gr_ctx_t K)
{
    gr_heap_clear(F->gen, K);
}

/*
    The dense lift in y of the factors of A = sum_j A[j] y^j (A[j] in K[x]),
    with B[i][0] the factors of A[0] and B[i][j] (j > 0) the known parts of
    the leading coefficients in x; *ok = 0 if the B[i][0] are not pairwise
    prime. Linear lifting, with the partial products U[k] = B[k] ... B[r-1]
    kept up to date.
*/
static int
_ylift(int * ok, gr_poly_struct ** B, slong r, const gr_poly_struct * A,
                                                    slong Dy, gr_ctx_t K)
{
    slong i, j, k, l;
    gr_poly_struct * s, * M, ** U;
    gr_poly_t e, t, g, u, v;
    int status = GR_SUCCESS;

    *ok = 0;

    s = FLINT_ARRAY_ALLOC(2 * r, gr_poly_struct);
    M = s + r;
    U = FLINT_ARRAY_ALLOC(r, gr_poly_struct *);
    for (i = 0; i < 2 * r; i++)
        gr_poly_init(s + i, K);
    for (k = 1; k + 1 < r; k++)
    {
        U[k] = FLINT_ARRAY_ALLOC(Dy + 1, gr_poly_struct);
        for (j = 0; j <= Dy; j++)
            gr_poly_init(U[k] + j, K);
    }
    U[r - 1] = B[r - 1];
    gr_poly_init(e, K);
    gr_poly_init(t, K);
    gr_poly_init(g, K);
    gr_poly_init(u, K);
    gr_poly_init(v, K);

    /* s[i] = (A[0] / B[i][0])^-1 mod B[i][0]; for two factors only s[0],
       the correction of B[1] coming by an exact division */
    for (i = 0; i < (r == 2 ? 1 : r) && status == GR_SUCCESS; i++)
    {
        if (gr_poly_divexact(t, A + 0, B[i] + 0, K) != GR_SUCCESS)
            goto cleanup;   /* not a factorization of A[0] */
        status |= gr_poly_rem(t, t, B[i] + 0, K);
        status |= gr_poly_xgcd(g, s + i, u, t, B[i] + 0, K);
        if (status != GR_SUCCESS || g->length != 1)
            goto cleanup;
        if (gr_is_one(g->coeffs, K) != T_TRUE)
        {
            status |= gr_inv(g->coeffs, g->coeffs, K);
            status |= gr_poly_mul_scalar(s + i, s + i, g->coeffs, K);
        }
    }

    for (k = r - 2; k >= 1; k--)
        status |= gr_poly_mul(U[k] + 0, B[k] + 0, U[k + 1] + 0, K);

    for (j = 1; j <= Dy && status == GR_SUCCESS; j++)
    {
        /* [y^j] B[k] U[k+1] = B[k][0] U[k+1][j] + B[k][j] U[k+1][0] + M[k],
           M[k] the terms with 0 < l < j, which the update leaves alone */
        for (k = 0; k + 1 < r; k++)
        {
            status |= gr_poly_zero(M + k, K);
            for (l = 1; l < j; l++)
            {
                status |= gr_poly_mul(t, B[k] + l, U[k + 1] + j - l, K);
                status |= gr_poly_add(M + k, M + k, t, K);
            }
        }

        /* U[k][j] with the known parts of B[.][j] */
        for (k = r - 2; k >= 1; k--)
        {
            status |= gr_poly_mul(t, B[k] + 0, U[k + 1] + j, K);
            status |= gr_poly_add(U[k] + j, M + k, t, K);
            status |= gr_poly_mul(t, B[k] + j, U[k + 1] + 0, K);
            status |= gr_poly_add(U[k] + j, U[k] + j, t, K);
        }

        status |= gr_poly_sub(e, A + j, M + 0, K);
        status |= gr_poly_mul(t, B[0] + 0, U[1] + j, K);
        status |= gr_poly_sub(e, e, t, K);
        status |= gr_poly_mul(t, B[0] + j, U[1] + 0, K);
        status |= gr_poly_sub(e, e, t, K);

        if (e->length == 0)
            continue;

        if (r == 2)
        {
            /* e = t0 B[1][0] + t1 B[0][0]: t0 = e s[0] mod B[0][0], then
               t1 = (e - t0 B[1][0]) / B[0][0], reduced mod B[1][0] (which
               makes it e s[1] mod B[1][0]) */
            status |= gr_poly_mul(t, e, s + 0, K);
            status |= gr_poly_rem(t, t, B[0] + 0, K);
            status |= gr_poly_add(B[0] + j, B[0] + j, t, K);
            status |= gr_poly_mul(u, t, B[1] + 0, K);
            status |= gr_poly_sub(e, e, u, K);
            status |= gr_poly_divexact(t, e, B[0] + 0, K);
            if (t->length >= B[1][0].length)
                status |= gr_poly_rem(t, t, B[1] + 0, K);
            status |= gr_poly_add(B[1] + j, B[1] + j, t, K);
            continue;
        }

        for (i = 0; i < r; i++)
        {
            status |= gr_poly_rem(t, e, B[i] + 0, K);
            status |= gr_poly_mul(t, t, s + i, K);
            status |= gr_poly_rem(t, t, B[i] + 0, K);
            status |= gr_poly_add(B[i] + j, B[i] + j, t, K);
        }

        for (k = r - 2; k >= 1; k--)
        {
            status |= gr_poly_mul(t, B[k] + 0, U[k + 1] + j, K);
            status |= gr_poly_add(U[k] + j, M + k, t, K);
            status |= gr_poly_mul(t, B[k] + j, U[k + 1] + 0, K);
            status |= gr_poly_add(U[k] + j, U[k] + j, t, K);
        }
    }

    *ok = (status == GR_SUCCESS);

cleanup:

    for (i = 0; i < 2 * r; i++)
        gr_poly_clear(s + i, K);
    for (k = 1; k + 1 < r; k++)
    {
        for (j = 0; j <= Dy; j++)
            gr_poly_clear(U[k] + j, K);
        flint_free(U[k]);
    }
    flint_free(s);
    flint_free(U);
    gr_poly_clear(e, K);
    gr_poly_clear(t, K);
    gr_poly_clear(g, K);
    gr_poly_clear(u, K);
    gr_poly_clear(v, K);

    return status;
}

/*
    The Taylor shift y -> y + beta of the polynomial in y whose coefficient
    of y^c is the row c of M (as in the former n_bpoly_mod_taylor_shift_gen0:
    rows scaled by beta^c, Pascal's additions, scaled back), with pw[c] = beta^c
    and ipw[c] = beta^-c
*/
static int
_shift_rows(gr_mat_t M, gr_srcptr pw, gr_srcptr ipw, gr_ctx_t K)
{
    slong i, j, n = gr_mat_nrows(M, K), m = gr_mat_ncols(M, K), sz = K->sizeof_elem;
    int status = GR_SUCCESS;

    for (i = 1; i < n && pw != NULL; i++)
        status |= _gr_vec_mul_scalar(gr_mat_entry_ptr(M, i, 0, K),
                    gr_mat_entry_srcptr(M, i, 0, K), m, GR_ENTRY(pw, i, sz), K);
    if (M->stride == m && n > 1)
    {
        /* the rows are contiguous: rows i..n-2 += (old) rows i+1..n-1 at once */
        gr_ptr t, M0 = gr_mat_entry_ptr(M, 0, 0, K);
        GR_TMP_INIT_VEC(t, (n - 1) * m, K);
        for (i = n - 2; i >= 0; i--)
        {
            status |= _gr_vec_set(t, GR_ENTRY(M0, (i + 1) * m, sz), (n - 1 - i) * m, K);
            status |= _gr_vec_add(GR_ENTRY(M0, i * m, sz), GR_ENTRY(M0, i * m, sz), t,
                                                            (n - 1 - i) * m, K);
        }
        GR_TMP_CLEAR_VEC(t, (n - 1) * m, K);
    }
    else
    {
        for (i = n - 2; i >= 0; i--)
            for (j = i; j < n - 1; j++)
                status |= _gr_vec_add(gr_mat_entry_ptr(M, j, 0, K), gr_mat_entry_srcptr(M, j, 0, K),
                                      gr_mat_entry_srcptr(M, j + 1, 0, K), m, K);
    }
    for (i = 1; i < n && ipw != NULL; i++)
        status |= _gr_vec_mul_scalar(gr_mat_entry_ptr(M, i, 0, K),
                    gr_mat_entry_srcptr(M, i, 0, K), m, GR_ENTRY(ipw, i, sz), K);
    return status;
}

#define HLIFT_SPARE_POINTS 8

/* D (n x (Dx + 1)) with D[c][a] = the coefficient of x0^a x2^c in
   P(x0, z, x2) times alpha^c (P in K[x0, x1, x2], zpow and apow the powers
   of z and alpha) */
static int
_tri_eval_x1(gr_mat_t D, const gr_mpoly_t P, gr_srcptr zpow, gr_srcptr apow,
                                                        gr_mpoly_ctx_t ctx3)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx3);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx3);
    slong i, sz = K->sizeof_elem, N = mpoly_words_per_exp(P->bits, mctx);
    ulong e[3];
    gr_ptr t;
    int status;

    GR_TMP_INIT(t, K);
    status = gr_mat_zero(D, K);
    for (i = 0; i < P->length; i++)
    {
        mpoly_get_monomial_ui(e, P->exps + N * i, P->bits, mctx);
        status |= gr_mul(t, GR_ENTRY(zpow, e[1], sz), GR_ENTRY(apow, e[2], sz), K);
        status |= gr_addmul(gr_mat_entry_ptr(D, e[2], e[0], K),
                            GR_ENTRY(P->coeffs, i, sz), t, K);
    }
    GR_TMP_CLEAR(t, K);
    return status;
}

/* The evaluations of P (in K[x0, x1, x2], of degree at most d in x0 and
   Dy in x2) at x1 = the points of the rows of Zt (Zt[k][j] = z_k^j, j <=
   Dz), with the coefficients of x2^c scaled by alpha^c: ET[k] is the
   (Dy + 1) x (d + 1) matrix of row k, entry c (d + 1) + a the coefficient
   of x0^a x2^c. By a matrix product where P fills enough of its box,
   else term by term. */
#define TRI_EVAL_MAT_DENSITY 8

static int
_tri_eval_all(gr_mat_t ET, const gr_mpoly_t P, slong d, slong Dy,
                const gr_mat_t Zt, gr_srcptr apow, gr_mpoly_ctx_t ctx3)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx3);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx3);
    slong i, k, sz = K->sizeof_elem, N = mpoly_words_per_exp(P->bits, mctx);
    slong M = gr_mat_nrows(Zt, K), Dz1 = gr_mat_ncols(Zt, K);
    slong R = (Dy + 1) * (d + 1);
    ulong e[3];
    int status = GR_SUCCESS;

    gr_mat_init(ET, M, R, K);

    if (P->length * TRI_EVAL_MAT_DENSITY >= Dz1 * R)
    {
        gr_mat_t C;
        gr_ptr t;

        GR_TMP_INIT(t, K);
        gr_mat_init(C, Dz1, R, K);
        for (i = 0; i < P->length; i++)
        {
            mpoly_get_monomial_ui(e, P->exps + N * i, P->bits, mctx);
            status |= gr_mul(t, GR_ENTRY(P->coeffs, i, sz), GR_ENTRY(apow, e[2], sz), K);
            status |= gr_add(gr_mat_entry_ptr(C, e[1], e[2] * (d + 1) + e[0], K),
                             gr_mat_entry_ptr(C, e[1], e[2] * (d + 1) + e[0], K), t, K);
        }
        status |= gr_mat_mul(ET, Zt, C, K);
        gr_mat_clear(C, K);
        GR_TMP_CLEAR(t, K);
    }
    else
    {
        gr_ptr ca = gr_heap_init_vec(P->length, K);
        slong * pos = FLINT_ARRAY_ALLOC(2 * P->length, slong);
        slong * e1 = pos + P->length;

        status |= gr_mat_zero(ET, K);
        for (i = 0; i < P->length; i++)
        {
            mpoly_get_monomial_ui(e, P->exps + N * i, P->bits, mctx);
            status |= gr_mul(GR_ENTRY(ca, i, sz), GR_ENTRY(P->coeffs, i, sz),
                                            GR_ENTRY(apow, e[2], sz), K);
            pos[i] = e[2] * (d + 1) + e[0];
            e1[i] = e[1];
        }
        for (k = 0; k < M; k++)
            for (i = 0; i < P->length; i++)
                status |= gr_addmul(gr_mat_entry_ptr(ET, k, pos[i], K),
                                    GR_ENTRY(ca, i, sz),
                                    gr_mat_entry_srcptr(Zt, k, e1[i], K), K);
        flint_free(pos);
        gr_heap_clear_vec(ca, P->length, K);
    }

    return status;
}

/* W with W[k][j] the coefficient of x^j in the Lagrange basis polynomial
   of the distinct points z_k (k < n): an interpolation is then the values
   (as a row) times W */
static int
_lagrange_matrix(gr_mat_t W, gr_srcptr zs, slong n, gr_ctx_t K)
{
    slong j, k, sz = K->sizeof_elem;
    gr_ptr Mc, q, t, u;
    int status = GR_SUCCESS;

    Mc = gr_heap_init_vec(n + 1, K);
    q = gr_heap_init_vec(n, K);
    GR_TMP_INIT2(t, u, K);

    /* the master polynomial prod (x - z_k) */
    status |= gr_one(GR_ENTRY(Mc, 0, sz), K);
    for (k = 0; k < n; k++)
    {
        status |= gr_set(GR_ENTRY(Mc, k + 1, sz), GR_ENTRY(Mc, k, sz), K);
        for (j = k; j > 0; j--)
        {
            status |= gr_mul(t, GR_ENTRY(Mc, j, sz), GR_ENTRY(zs, k, sz), K);
            status |= gr_sub(GR_ENTRY(Mc, j, sz), GR_ENTRY(Mc, j - 1, sz), t, K);
        }
        status |= gr_mul(t, GR_ENTRY(Mc, 0, sz), GR_ENTRY(zs, k, sz), K);
        status |= gr_neg(GR_ENTRY(Mc, 0, sz), t, K);
    }

    for (k = 0; k < n && status == GR_SUCCESS; k++)
    {
        gr_srcptr z = GR_ENTRY(zs, k, sz);

        /* q = Mc / (x - z) by synthetic division, from the top */
        status |= gr_set(GR_ENTRY(q, n - 1, sz), GR_ENTRY(Mc, n, sz), K);
        for (j = n - 2; j >= 0; j--)
        {
            status |= gr_mul(t, GR_ENTRY(q, j + 1, sz), z, K);
            status |= gr_add(GR_ENTRY(q, j, sz), GR_ENTRY(Mc, j + 1, sz), t, K);
        }

        /* scaled by 1 / q(z) */
        status |= _gr_poly_evaluate(u, q, n, z, K);
        status |= gr_inv(u, u, K);
        status |= _gr_vec_mul_scalar(gr_mat_entry_ptr(W, k, 0, K), q, n, u, K);
    }

    GR_TMP_CLEAR2(t, u, K);
    gr_heap_clear_vec(Mc, n + 1, K);
    gr_heap_clear_vec(q, n, K);
    return status;
}

/* Y[k] = the row k of M, as a polynomial */
static int
_mat_rows_to_polys(gr_poly_struct * Y, const gr_mat_t M, gr_ctx_t K)
{
    slong k, n = gr_mat_nrows(M, K), m = gr_mat_ncols(M, K);
    int status = GR_SUCCESS;

    for (k = 0; k < n; k++)
    {
        gr_poly_fit_length(Y + k, m, K);
        status |= _gr_vec_set(Y[k].coeffs, gr_mat_entry_srcptr(M, k, 0, K), m, K);
        _gr_poly_set_length(Y + k, m, K);
        _gr_poly_normalise(Y + k, K);
    }
    return status;
}

/*
    The trivariate lift in x2 of the factors B[i] of A in K[x0, x1, x2]
    at x2 = alpha, the leading coefficients in x0 known: A and the B[i]
    evaluated at points x1 = z, each lifted densely, and the coefficients
    interpolated in x1. *ok = 0 if no lift (or no good points).
*/
static int
_hlift_tri(int * ok, gr_mpoly_struct * B, slong r, gr_srcptr alpha,
            const gr_mpoly_t A, gr_mpoly_ctx_t ctx3, const _field_info_struct * F)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx3);
    slong i, j, k, a, c, Dx, Dz, Dy, npts, idx, sz = K->sizeof_elem;
    slong * d, degs[3];
    gr_ptr zs, zpow, sp, * V;
    gr_mat_t Dm, Zt, ETA;
    gr_mat_struct * Dw, * ETB = NULL;
    gr_poly_struct * Ay, ** By, * yp;
    ulong e[3];
    slong ncand;
    int lok, status = GR_SUCCESS;

    *ok = 0;

    gr_mpoly_degrees_si(degs, A, ctx3);
    Dx = degs[0];
    Dz = degs[1];
    Dy = degs[2];
    npts = Dz + 1;

    d = FLINT_ARRAY_ALLOC(r, slong);
    for (i = 0; i < r; i++)
    {
        d[i] = gr_mpoly_degree_si(B + i, 0, ctx3);
        if (gr_mpoly_degree_si(B + i, 1, ctx3) > Dz ||
            gr_mpoly_degree_si(B + i, 2, ctx3) > Dy)
        {
            flint_free(d);
            return GR_SUCCESS;
        }
    }

    zs = gr_heap_init_vec(npts, K);
    zpow = gr_heap_init_vec(Dz + 1, K);
    sp = gr_heap_init_vec(4 * (Dy + 1), K);
    gr_mat_init(Dm, Dy + 1, Dx + 1, K);
    Dw = FLINT_ARRAY_ALLOC(r, gr_mat_struct);
    for (i = 0; i < r; i++)
        gr_mat_init(Dw + i, Dy + 1, d[i] + 1, K);
    V = FLINT_ARRAY_ALLOC(r, gr_ptr);
    By = FLINT_ARRAY_ALLOC(r, gr_poly_struct *);
    Ay = FLINT_ARRAY_ALLOC(Dy + 1, gr_poly_struct);
    yp = Ay;
    for (j = 0; j <= Dy; j++)
        gr_poly_init(Ay + j, K);
    for (i = 0; i < r; i++)
    {
        V[i] = gr_heap_init_vec((d[i] + 1) * (Dy + 1) * npts, K);
        By[i] = FLINT_ARRAY_ALLOC(Dy + 1, gr_poly_struct);
        for (j = 0; j <= Dy; j++)
            gr_poly_init(By[i] + j, K);
    }

    /* for the Taylor shifts by alpha and back: the powers of alpha,
       alpha^-1, -alpha and -alpha^-1 */
#define SP(t) GR_ENTRY(sp, (t) * (Dy + 1), sz)
    {
        gr_ptr t;
        GR_TMP_INIT(t, K);
        status |= gr_inv(t, alpha, K);
        status |= _gr_vec_set_powers(SP(1), t, Dy + 1, K);
        status |= gr_neg(t, t, K);
        status |= _gr_vec_set_powers(SP(3), t, Dy + 1, K);
        status |= gr_neg(t, alpha, K);
        status |= _gr_vec_set_powers(SP(2), t, Dy + 1, K);
        status |= _gr_vec_set_powers(SP(0), alpha, Dy + 1, K);
        GR_TMP_CLEAR(t, K);
        if (status != GR_SUCCESS)
            goto cleanup;   /* alpha = 0 is not used */
    }

    /* the evaluations of A and the B[i] at the first candidate points
       z = elements 1, 2, ..., ncand at once */
    ncand = npts + HLIFT_SPARE_POINTS;
    if (F->q != 0)
        ncand = FLINT_MIN(ncand, (slong) F->q - 1);
    ncand = FLINT_MAX(ncand, 0);
    gr_mat_init(Zt, ncand, Dz + 1, K);
    ETB = FLINT_ARRAY_ALLOC(r, gr_mat_struct);
    for (k = 0; k < ncand && status == GR_SUCCESS; k++)
    {
        status |= _elem_from_index(zpow, k + 1, F->p, F->gen, K);
        status |= _gr_vec_set_powers(gr_mat_entry_ptr(Zt, k, 0, K), zpow, Dz + 1, K);
    }
    status |= _tri_eval_all(ETA, A, Dx, Dy, Zt, SP(0), ctx3);
    for (i = 0; i < r; i++)
        status |= _tri_eval_all(ETB + i, B + i, d[i], Dy, Zt, SP(0), ctx3);

    /* the images at the points z = elements 1, 2, ... */
    for (k = 0, idx = 1; k < npts && status == GR_SUCCESS; idx++)
    {
        gr_ptr z = GR_ENTRY(zs, k, sz);
        slong dd;

        if (F->q != 0 && (ulong) idx >= F->q)
            goto cleanup;   /* out of points */

        status |= _elem_from_index(z, idx, F->p, F->gen, K);
        status |= _gr_vec_set_powers(zpow, z, Dz + 1, K);

        /* A(x0, z, x2) in powers of x2 - alpha, transposed to Ay[c][a] */
        /* in powers of Y = (x2 - alpha)/alpha: rows scaled by alpha^c,
           then shifted by one */
        if (idx <= ncand)
            for (c = 0; c <= Dy; c++)
                status |= _gr_vec_set(gr_mat_entry_ptr(Dm, c, 0, K),
                        gr_mat_entry_srcptr(ETA, idx - 1, c * (Dx + 1), K), Dx + 1, K);
        else
            status |= _tri_eval_x1(Dm, A, zpow, SP(0), ctx3);
        status |= _shift_rows(Dm, NULL, NULL, K);
        status |= _mat_rows_to_polys(Ay, Dm, K);
        if (Ay[0].length != Dx + 1)
            continue;   /* the degree in x0 drops */

        /* the factors */
        for (i = 0; i < r; i++)
        {
            if (idx <= ncand)
                for (c = 0; c <= Dy; c++)
                    status |= _gr_vec_set(gr_mat_entry_ptr(Dw + i, c, 0, K),
                        gr_mat_entry_srcptr(ETB + i, idx - 1, c * (d[i] + 1), K), d[i] + 1, K);
            else
                status |= _tri_eval_x1(Dw + i, B + i, zpow, SP(0), ctx3);
            status |= _shift_rows(Dw + i, NULL, NULL, K);
            status |= _mat_rows_to_polys(By[i], Dw + i, K);
        }
        if (status != GR_SUCCESS)
            break;

        /* the leading coefficients must not vanish */
        for (i = 0, dd = 0; i < r; i++)
        {
            if (By[i][0].length != d[i] + 1)
                break;
            dd += d[i];
        }
        if (i < r || dd != Dx || Ay[0].length != Dx + 1)
            continue;

        status |= _ylift(&lok, By, r, Ay, Dy, K);
        if (status != GR_SUCCESS)
            break;
        if (!lok)
            continue;   /* not pairwise prime at z: another point */

        /* back to powers of x2, recorded */
        for (i = 0; i < r; i++)
        {
            /* back: g(Y) with Y = w - 1, w = x2/alpha: g(-u) shifted by one
               is g(w - 1) at u = -w, so the rows c of x2^c come out scaled
               by (-alpha)^c (undone after the interpolation) */
            for (c = 0; c <= Dy; c++)
            {
                slong len = FLINT_MIN(By[i][c].length, d[i] + 1);
                if (c % 2 == 0)
                    status |= _gr_vec_set(gr_mat_entry_ptr(Dw + i, c, 0, K), By[i][c].coeffs, len, K);
                else
                    status |= _gr_vec_neg(gr_mat_entry_ptr(Dw + i, c, 0, K), By[i][c].coeffs, len, K);
                status |= _gr_vec_zero(gr_mat_entry_ptr(Dw + i, c, len, K), d[i] + 1 - len, K);
            }
            status |= _shift_rows(Dw + i, NULL, NULL, K);
            for (a = 0; a <= d[i]; a++)
                for (c = 0; c <= Dy; c++)
                    status |= gr_set(GR_ENTRY(V[i], (a * (Dy + 1) + c) * npts + k, sz),
                                     gr_mat_entry_srcptr(Dw + i, c, a, K), K);
        }

        k++;
    }

    if (status != GR_SUCCESS)
        goto cleanup;

    /* interpolate in x1: the values times the Lagrange matrix */
    {
        gr_mat_t W, Cf;
        gr_mat_init(W, npts, npts, K);
        status |= _lagrange_matrix(W, zs, npts, K);

        for (i = 0; i < r && status == GR_SUCCESS; i++)
        {
            slong len = 0, N3, row, nrows = (d[i] + 1) * (Dy + 1);
            gr_mat_struct Vm[1];

            Vm->entries = V[i];
            Vm->r = nrows;
            Vm->c = npts;
            Vm->stride = npts;
            gr_mat_init(Cf, nrows, npts, K);
            status |= gr_mat_mul(Cf, Vm, W, K);

            gr_mpoly_fit_length_reset_bits(B + i, 16, B[i].bits, ctx3);
            N3 = mpoly_words_per_exp(B[i].bits, GR_MPOLY_MCTX(ctx3));
            for (a = d[i]; a >= 0 && status == GR_SUCCESS; a--)
            {
                for (c = Dy; c >= 0; c--)
                {
                    row = a * (Dy + 1) + c;
                    for (j = 0; j < npts; j++)
                    {
                        gr_srcptr cf = gr_mat_entry_srcptr(Cf, row, j, K);
                        if (gr_is_zero(cf, K) == T_TRUE)
                            continue;
                        gr_mpoly_fit_length(B + i, len + 1, ctx3);
                        status |= gr_mul(GR_ENTRY(B[i].coeffs, len, sz), cf,
                                                    GR_ENTRY(SP(3), c, sz), K);
                        e[0] = a;
                        e[1] = j;
                        e[2] = c;
                        mpoly_set_monomial_ui(B[i].exps + N3 * len, e, B[i].bits, GR_MPOLY_MCTX(ctx3));
                        len++;
                    }
                }
            }
            _gr_mpoly_set_length(B + i, len, ctx3);
            gr_mpoly_sort_terms(B + i, ctx3);
            gr_mat_clear(Cf, K);
        }
        gr_mat_clear(W, K);
    }

    *ok = (status == GR_SUCCESS);

cleanup:

    gr_heap_clear_vec(zs, npts, K);
    gr_heap_clear_vec(zpow, Dz + 1, K);
#undef SP
    gr_heap_clear_vec(sp, 4 * (Dy + 1), K);
    gr_mat_clear(Dm, K);
    for (i = 0; i < r; i++)
        gr_mat_clear(Dw + i, K);
    flint_free(Dw);
    if (ETB != NULL)
    {
        gr_mat_clear(Zt, K);
        gr_mat_clear(ETA, K);
        for (i = 0; i < r; i++)
            gr_mat_clear(ETB + i, K);
        flint_free(ETB);
    }
    for (j = 0; j <= Dy; j++)
        gr_poly_clear(yp + j, K);
    flint_free(Ay);
    for (i = 0; i < r; i++)
    {
        gr_heap_clear_vec(V[i], (d[i] + 1) * (Dy + 1) * npts, K);
        for (j = 0; j <= Dy; j++)
            gr_poly_clear(By[i] + j, K);
        flint_free(By[i]);
    }
    flint_free(V);
    flint_free(By);
    flint_free(d);

    return status;
}

/*
    Zippel's sparse lifting of variable m > 2. The factors B[i] of A at
    x_m = alpha[m-1], with their leading coefficients in x0 known, have
    the support in x2, ..., x_(m-1) of each coefficient of x0^a x1^b; so
    do the true factors, in each power of x_m. The images at x_k = beta_k^t
    (k = 2, ..., m-1; t = 1, 2, ...) are lifted as trivariate polynomials
    in x0, x1, x_m, and the coefficients recovered by transposed Vandermonde
    solves. *ok = 0 if the lift fails (as for an unlucky beta).
*/

typedef struct
{
    ulong x, z, y;
    slong i;
}
_zkey_struct;

static int
_zkey_cmp(const void * a, const void * b)
{
    const _zkey_struct * A = a, * B = b;
    if (A->x != B->x)
        return A->x > B->x ? -1 : 1;
    if (A->z != B->z)
        return A->z > B->z ? -1 : 1;
    if (A->y != B->y)
        return A->y > B->y ? -1 : 1;
    return (A->i > B->i) - (A->i < B->i);
}

/* the images of a polynomial at x_k = beta_k^t: cur = coefficients
   times w^t (w the monomial evaluations), in the order of the keys */
typedef struct
{
    slong len, nkeys;
    gr_ptr cur, w;
    slong * kend;       /* the runs of equal keys */
    ulong * kexps;      /* the packed keys, in three variables */
    flint_bitcnt_t bits;
}
_zimg_struct;

static int
_zimg_init(_zimg_struct * Z, const gr_mpoly_t P, const ulong * pexps,
            gr_srcptr pw_w, slong m, flint_bitcnt_t bits3,
            gr_mpoly_ctx_t ctx3, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, n = GR_MPOLY_NVARS(ctx), N3, sz = K->sizeof_elem;
    _zkey_struct * keys;
    ulong e3[3];
    int status = GR_SUCCESS;

    Z->len = P->length;
    Z->bits = bits3;
    N3 = mpoly_words_per_exp(bits3, GR_MPOLY_MCTX(ctx3));
    keys = FLINT_ARRAY_ALLOC(FLINT_MAX(P->length, 1), _zkey_struct);
    for (i = 0; i < P->length; i++)
    {
        keys[i].x = pexps[n * i + 0];
        keys[i].z = pexps[n * i + 1];
        keys[i].y = pexps[n * i + m];
        keys[i].i = i;
    }
    qsort(keys, P->length, sizeof(_zkey_struct), _zkey_cmp);

    Z->cur = gr_heap_init_vec(FLINT_MAX(P->length, 1), K);
    Z->w = gr_heap_init_vec(FLINT_MAX(P->length, 1), K);
    Z->kend = FLINT_ARRAY_ALLOC(FLINT_MAX(P->length, 1), slong);
    Z->kexps = FLINT_ARRAY_ALLOC(N3 * FLINT_MAX(P->length, 1), ulong);
    Z->nkeys = 0;
    for (i = 0; i < P->length; i++)
    {
        status |= gr_set(GR_ENTRY(Z->cur, i, sz), GR_ENTRY(P->coeffs, keys[i].i, sz), K);
        status |= gr_set(GR_ENTRY(Z->w, i, sz), GR_ENTRY(pw_w, keys[i].i, sz), K);
        if (i > 0 && keys[i].x == keys[i - 1].x && keys[i].z == keys[i - 1].z
                  && keys[i].y == keys[i - 1].y)
        {
            Z->kend[Z->nkeys - 1] = i + 1;
            continue;
        }
        e3[0] = keys[i].x;
        e3[1] = keys[i].z;
        e3[2] = keys[i].y;
        mpoly_set_monomial_ui(Z->kexps + N3 * Z->nkeys, e3, bits3, GR_MPOLY_MCTX(ctx3));
        Z->kend[Z->nkeys] = i + 1;
        Z->nkeys++;
    }
    flint_free(keys);
    return status;
}

static void
_zimg_clear(_zimg_struct * Z, gr_ctx_t K)
{
    gr_heap_clear_vec(Z->cur, FLINT_MAX(Z->len, 1), K);
    gr_heap_clear_vec(Z->w, FLINT_MAX(Z->len, 1), K);
    flint_free(Z->kend);
    flint_free(Z->kexps);
}

/* I = the next image */
static int
_zimg_step(gr_mpoly_t I, _zimg_struct * Z, gr_mpoly_ctx_t ctx3)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx3);
    slong u, s, n, sz = K->sizeof_elem;
    slong N3 = mpoly_words_per_exp(Z->bits, GR_MPOLY_MCTX(ctx3));
    int status;

    status = _gr_vec_mul(Z->cur, Z->cur, Z->w, Z->len, K);
    gr_mpoly_fit_length_reset_bits(I, Z->nkeys, Z->bits, ctx3);
    for (u = 0, s = 0, n = 0; u < Z->nkeys; u++)
    {
        gr_ptr c = GR_ENTRY(I->coeffs, n, sz);
        status |= gr_set(c, GR_ENTRY(Z->cur, s, sz), K);
        for (s++; s < Z->kend[u]; s++)
            status |= gr_add(c, c, GR_ENTRY(Z->cur, s, sz), K);
        if (gr_is_zero(c, K) != T_TRUE)
        {
            mpoly_monomial_set(I->exps + N3 * n, Z->kexps + N3 * u, N3);
            n++;
        }
    }
    _gr_mpoly_set_length(I, n, ctx3);
    return status;
}

/* the unpacked exponents of P (nvars per term) */
static ulong *
_zip_unpack(const gr_mpoly_t P, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, n = mctx->nvars, N = mpoly_words_per_exp(P->bits, mctx);
    ulong * e = FLINT_ARRAY_ALLOC(n * FLINT_MAX(P->length, 1), ulong);
    for (i = 0; i < P->length; i++)
        mpoly_get_monomial_ui(e + n * i, P->exps + N * i, P->bits, mctx);
    return e;
}

/* w[i] = prod_(k = 2)^(m - 1) beta_k^(e_ik), from the tables of powers */
static int
_zip_monomial_evals(gr_ptr w, const ulong * e, slong len, slong m,
                        gr_ptr const * pw, slong nvars, gr_ctx_t K)
{
    slong i, k, sz = K->sizeof_elem;
    int status = GR_SUCCESS;

    for (i = 0; i < len; i++)
    {
        gr_ptr wi = GR_ENTRY(w, i, sz);
        int first = 1;
        for (k = 2; k < m; k++)
        {
            ulong ek = e[nvars * i + k];
            if (ek == 0)
                continue;
            if (first)
                status |= gr_set(wi, GR_ENTRY(pw[k], ek, sz), K);
            else
                status |= gr_mul(wi, wi, GR_ENTRY(pw[k], ek, sz), K);
            first = 0;
        }
        if (first)
            status |= gr_one(wi, K);
    }
    return status;
}

typedef struct
{
    ulong x, z, y;
    slong t, v;         /* the image and the index of the value */
}
_zrec_struct;

static int
_zrec_cmp(const void * a, const void * b)
{
    const _zrec_struct * A = a, * B = b;
    if (A->x != B->x)
        return A->x > B->x ? -1 : 1;
    if (A->z != B->z)
        return A->z > B->z ? -1 : 1;
    if (A->y != B->y)
        return A->y > B->y ? -1 : 1;
    return (A->t > B->t) - (A->t < B->t);
}

static int
_hlift_zippel(int * ok, slong m, gr_mpoly_struct * B, slong r, gr_srcptr alpha,
        const gr_mpoly_t A, const slong * degs, gr_mpoly_ctx_t ctx,
        flint_rand_t state, const _field_info_struct * F)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    const slong nvars = mctx->nvars;
    slong i, j, k, t, T, g, sz = K->sizeof_elem;
    slong * Bdeg, ** gstart, * ngroups, * nrec, * arec, * Bwlen;
    _zrec_struct ** rec;
    gr_vec_struct * vals;
    ulong ** Bexps, * Aexps, * maxe, * e;
    gr_ptr * pw, beta, Aw, * Bw, p, x, rhs;
    gr_mpoly_ctx_t ctx3;
    gr_mpoly_t A3, T1, T2;
    gr_mpoly_struct * B3, * newB;
    _zimg_struct ZA, * ZB;
    flint_bitcnt_t bits3;
    int zip_fails_remaining = 3, lok, status = GR_SUCCESS;

    *ok = 0;

    FLINT_ASSERT(m > 2 && r > 1);

    gr_mpoly_ctx_init(ctx3, K, 3, ORD_LEX);
    gr_mpoly_init(A3, ctx3);
    gr_mpoly_init(T1, ctx);
    gr_mpoly_init(T2, ctx);
    B3 = FLINT_ARRAY_ALLOC(r, gr_mpoly_struct);
    newB = FLINT_ARRAY_ALLOC(r, gr_mpoly_struct);
    ZB = FLINT_ARRAY_ALLOC(r, _zimg_struct);
    Bexps = FLINT_ARRAY_ALLOC(r, ulong *);
    Bw = FLINT_ARRAY_ALLOC(r, gr_ptr);
    Bdeg = FLINT_ARRAY_ALLOC(4 * r, slong);
    ngroups = Bdeg + r;
    nrec = Bdeg + 2 * r;
    Bwlen = Bdeg + 3 * r;
    arec = FLINT_ARRAY_ALLOC(r, slong);
    gstart = FLINT_ARRAY_ALLOC(r, slong *);
    rec = FLINT_ARRAY_ALLOC(r, _zrec_struct *);
    vals = FLINT_ARRAY_ALLOC(r, gr_vec_struct);
    pw = FLINT_ARRAY_ALLOC(nvars, gr_ptr);
    maxe = FLINT_ARRAY_ALLOC(2 * nvars, ulong);
    e = maxe + nvars;
    beta = gr_heap_init_vec(nvars, K);

    Aw = p = NULL;
    for (k = 0; k < nvars; k++)
        pw[k] = NULL;
    bits3 = A->bits;
    for (i = 0; i < r; i++)
    {
        Bexps[i] = NULL;
        gstart[i] = NULL;
        Bw[i] = NULL;
        gr_mpoly_init(B3 + i, ctx3);
        gr_mpoly_init(newB + i, ctx);
        gr_vec_init(vals + i, 0, K);
        rec[i] = NULL;
        arec[i] = 0;
        bits3 = FLINT_MAX(bits3, B[i].bits);
    }


    /* the exponents, the largest exponents, and the skeletons: the runs
       of terms of B[i] below its leading coefficient in x0 with equal
       exponents of x0 and x1 (contiguous in lex order) */
    Aexps = _zip_unpack(A, ctx);
    for (k = 0; k < nvars; k++)
        maxe[k] = 0;
    for (j = 0; j < A->length; j++)
        for (k = 0; k < nvars; k++)
            maxe[k] = FLINT_MAX(maxe[k], Aexps[nvars * j + k]);

    T = 1;
    for (i = 0; i < r; i++)
    {
        ulong * be;
        slong len = B[i].length;

        be = Bexps[i] = _zip_unpack(B + i, ctx);
        for (j = 0; j < len; j++)
            for (k = 0; k < nvars; k++)
                maxe[k] = FLINT_MAX(maxe[k], be[nvars * j + k]);

        Bdeg[i] = len > 0 ? be[0] : 0;
        gstart[i] = FLINT_ARRAY_ALLOC(len + 1, slong);
        ngroups[i] = 0;
        for (j = 0; j < len && be[nvars * j] == (ulong) Bdeg[i]; j++)
            ;
        for ( ; j < len; j++)
        {
            if (be[nvars * j + m] != 0)
                goto cleanup_all;   /* x_m outside the leading coefficient */
            if (ngroups[i] == 0 || be[nvars * j] != be[nvars * gstart[i][ngroups[i] - 1]]
                     || be[nvars * j + 1] != be[nvars * gstart[i][ngroups[i] - 1] + 1])
            {
                gstart[i][ngroups[i]] = j;
                ngroups[i]++;
            }
        }
        gstart[i][ngroups[i]] = len;
        for (g = 0; g < ngroups[i]; g++)
            T = FLINT_MAX(T, gstart[i][g + 1] - gstart[i][g]);
        /* the lengths of B change on success: Bwlen keeps them */
        Bwlen[i] = FLINT_MAX(len, 1);
        Bw[i] = gr_heap_init_vec(Bwlen[i], K);
    }

    Aw = gr_heap_init_vec(FLINT_MAX(A->length, 1), K);
    for (k = 2; k < m; k++)
        pw[k] = gr_heap_init_vec(maxe[k] + 1, K);
    p = gr_heap_init_vec(3 * T + 1, K);
    x = GR_ENTRY(p, T + 1, sz);
    rhs = GR_ENTRY(x, T, sz);

choose_betas:

    if (status != GR_SUCCESS)
        goto cleanup_all;

    for (k = 2; k < m; k++)
    {
        gr_ptr bk = GR_ENTRY(beta, k, sz);
        do {
            status |= _rand_elem(bk, state, F->q, F->p, F->gen, K);
        } while (status == GR_SUCCESS && (gr_is_zero(bk, K) == T_TRUE ||
                                          gr_is_one(bk, K) == T_TRUE));
        status |= _gr_vec_set_powers(pw[k], bk, maxe[k] + 1, K);
    }

    status |= _zip_monomial_evals(Aw, Aexps, A->length, m, pw, nvars, K);
    status |= _zimg_init(&ZA, A, Aexps, Aw, m, bits3, ctx3, ctx);
    for (i = 0; i < r; i++)
    {
        status |= _zip_monomial_evals(Bw[i], Bexps[i], B[i].length, m, pw, nvars, K);
        status |= _zimg_init(ZB + i, B + i, Bexps[i], Bw[i], m, bits3, ctx3, ctx);
        nrec[i] = 0;
        vals[i].length = 0;
    }

    lok = 1;
    for (t = 1; t <= T && status == GR_SUCCESS; t++)
    {
        status |= _zimg_step(A3, &ZA, ctx3);
        for (i = 0; i < r; i++)
            status |= _zimg_step(B3 + i, ZB + i, ctx3);
        if (status != GR_SUCCESS)
            break;

        if (A3->length == 0 || gr_mpoly_degree_si(A3, 0, ctx3) != degs[0])
        {
            lok = 0;
            break;
        }

        status |= _hlift_tri(&lok, B3, r, GR_ENTRY(alpha, m - 1, sz), A3, ctx3, F);
        if (status != GR_SUCCESS || !lok)
            break;

        /* record the coefficients below the leading coefficients */
        for (i = 0; i < r; i++)
        {
            slong N3 = mpoly_words_per_exp(B3[i].bits, GR_MPOLY_MCTX(ctx3));
            ulong e3[3];
            for (j = 0; j < B3[i].length; j++)
            {
                mpoly_get_monomial_ui(e3, B3[i].exps + N3 * j, B3[i].bits,
                                                        GR_MPOLY_MCTX(ctx3));
                if (e3[0] == (ulong) Bdeg[i])
                    continue;
                if (nrec[i] >= arec[i])
                {
                    arec[i] = FLINT_MAX(2 * arec[i], nrec[i] + 16);
                    rec[i] = flint_realloc(rec[i], arec[i] * sizeof(_zrec_struct));
                }
                rec[i][nrec[i]].x = e3[0];
                rec[i][nrec[i]].z = e3[1];
                rec[i][nrec[i]].y = e3[2];
                rec[i][nrec[i]].t = t;
                rec[i][nrec[i]].v = vals[i].length;
                nrec[i]++;
                status |= gr_vec_append(vals + i, GR_ENTRY(B3[i].coeffs, j, sz), K);
            }
        }
    }

    _zimg_clear(&ZA, K);
    for (i = 0; i < r; i++)
        _zimg_clear(ZB + i, K);

    if (status != GR_SUCCESS)
        goto cleanup_all;

    if (!lok)
    {
        if (--zip_fails_remaining >= 0)
            goto choose_betas;
        goto cleanup_all;
    }

    /* the coefficients of each power x0^a x1^b x_m^c from the skeletons */
    for (i = 0; i < r && status == GR_SUCCESS; i++)
    {
        const ulong * be = Bexps[i];
        slong s, s1, len = 0, bi;
        flint_bitcnt_t nbits = FLINT_MAX(A->bits, B[i].bits);
        slong NB = mpoly_words_per_exp(nbits, mctx);

        qsort(rec[i], nrec[i], sizeof(_zrec_struct), _zrec_cmp);

        gr_mpoly_fit_length_reset_bits(newB + i, B[i].length + nrec[i] + 1, nbits, ctx);

        /* the leading coefficient in x0 is kept */
        for (bi = 0; bi < B[i].length && be[nvars * bi] == (ulong) Bdeg[i]; bi++)
        {
            status |= gr_set(GR_ENTRY(newB[i].coeffs, len, sz), GR_ENTRY(B[i].coeffs, bi, sz), K);
            mpoly_set_monomial_ui(newB[i].exps + NB * len, be + nvars * bi, nbits, mctx);
            len++;
        }

        for (s = 0, g = 0; s < nrec[i]; s = s1)
        {
            slong n, j0;
            gr_srcptr wk;

            for (s1 = s + 1; s1 < nrec[i] && rec[i][s1].x == rec[i][s].x &&
                    rec[i][s1].z == rec[i][s].z && rec[i][s1].y == rec[i][s].y; s1++)
                ;

            /* the skeleton of x0^x x1^z (both sorted descending) */
            while (g < ngroups[i] && (be[nvars * gstart[i][g]] > rec[i][s].x ||
                   (be[nvars * gstart[i][g]] == rec[i][s].x &&
                    be[nvars * gstart[i][g] + 1] > rec[i][s].z)))
                g++;
            if (g >= ngroups[i] || be[nvars * gstart[i][g]] != rec[i][s].x ||
                                   be[nvars * gstart[i][g] + 1] != rec[i][s].z)
                goto cleanup_all;   /* not in the skeleton: fail */

            j0 = gstart[i][g];
            n = gstart[i][g + 1] - j0;
            wk = GR_ENTRY(Bw[i], j0, sz);

            status |= _gr_vec_zero(rhs, n, K);
            for (j = s; j < s1; j++)
                if (rec[i][j].t <= n)
                    status |= gr_set(GR_ENTRY(rhs, rec[i][j].t - 1, sz),
                                GR_ENTRY(vals[i].entries, rec[i][j].v, sz), K);

            status |= _gr_mpoly_zip_master_poly(p, wk, n, K);
            status |= _gr_mpoly_zip_tvand_solve(x, wk, rhs, p, n, K);
            if (status != GR_SUCCESS)
            {
                /* repeated monomial evaluations */
                status = GR_SUCCESS;
                goto cleanup_all;
            }

            for (j = 0; j < n; j++)
            {
                if (gr_is_zero(GR_ENTRY(x, j, sz), K) == T_TRUE)
                    continue;
                for (k = 0; k < nvars; k++)
                    e[k] = be[nvars * (j0 + j) + k];
                e[m] = rec[i][s].y;
                gr_mpoly_fit_length(newB + i, len + 1, ctx);
                status |= gr_set(GR_ENTRY(newB[i].coeffs, len, sz), GR_ENTRY(x, j, sz), K);
                mpoly_set_monomial_ui(newB[i].exps + NB * len, e, nbits, mctx);
                len++;
            }
        }

        _gr_mpoly_set_length(newB + i, len, ctx);
        gr_mpoly_sort_terms(newB + i, ctx);
    }

    if (status != GR_SUCCESS)
        goto cleanup_all;

    /* check */
    status |= gr_mpoly_mul(T1, newB + 0, newB + 1, ctx);
    for (i = 2; i < r; i++)
    {
        status |= gr_mpoly_mul(T2, T1, newB + i, ctx);
        gr_mpoly_swap(T1, T2, ctx);
    }
    if (status == GR_SUCCESS && gr_mpoly_equal(T1, A, ctx) == T_TRUE)
    {
        for (i = 0; i < r; i++)
            gr_mpoly_swap(B + i, newB + i, ctx);
        *ok = 1;
    }

cleanup_all:

    if (p != NULL)
        gr_heap_clear_vec(p, 3 * T + 1, K);
    if (Aw != NULL)
        gr_heap_clear_vec(Aw, FLINT_MAX(A->length, 1), K);
    for (k = 2; k < m; k++)
        if (pw[k] != NULL)
            gr_heap_clear_vec(pw[k], maxe[k] + 1, K);
    flint_free(Aexps);
    for (i = 0; i < r; i++)
    {
        if (Bw[i] != NULL)
            gr_heap_clear_vec(Bw[i], Bwlen[i], K);
        flint_free(Bexps[i]);
        flint_free(gstart[i]);
        gr_mpoly_clear(B3 + i, ctx3);
        gr_mpoly_clear(newB + i, ctx);
        gr_vec_clear(vals + i, K);
        flint_free(rec[i]);
    }
    gr_mpoly_clear(A3, ctx3);
    gr_mpoly_clear(T1, ctx);
    gr_mpoly_clear(T2, ctx);
    gr_mpoly_ctx_clear(ctx3);
    gr_heap_clear_vec(beta, nvars, K);
    flint_free(B3);
    flint_free(newB);
    flint_free(ZB);
    flint_free(Bw);
    flint_free(Bexps);
    flint_free(gstart);
    flint_free(Bdeg);
    flint_free(arec);
    flint_free(rec);
    flint_free(vals);
    flint_free(pw);
    flint_free(maxe);

    return status;
}

/*
    Wang's algorithm: random points alpha for x1, ..., xn keeping the
    degrees and a squarefree univariate image; the bivariate image along
    curves x_i = alpha_i + beta_i y + ... factored at y = 0; the leading
    coefficients distributed by lcAfac; the univariate factors lifted one
    variable at a time. *success = 0 when the tries run out.
*/
static int
_factor_wang(int * success, gr_mpoly_vec_t fac, const gr_mpoly_t A,
        const gr_mpoly_vec_t lcAfac, const gr_mpoly_t lcA, int zippel,
        gr_mpoly_ctx_t ctx, flint_rand_t state)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    const slong n = GR_MPOLY_NVARS(ctx) - 1;
    slong i, j, k, r = 0, sz = K->sizeof_elem;
    int alphas_tries_remaining, alphabetas_tries_remaining, alphabetas_length;
    gr_ptr alpha, c;
    gr_poly_struct * alphabetas;
    gr_mpoly_struct * Aevals;
    slong * degs, * degeval;
    gr_mpoly_vec_t tfac, new_lcs, lc_divs;
    gr_mpoly_t t, Acopy, m, mpow;
    const gr_mpoly_struct * newA;
    gr_poly_t Abfc;
    _bp_t Ab;
    _bp_struct * Abfp = NULL;
    slong Abfp_len = 0;
    _field_info_struct F;
    int bsuccess, ok, status = GR_SUCCESS;

    *success = 0;

    _field_info_init(&F, K);
    gr_mpoly_init(Acopy, ctx);
    gr_mpoly_init(m, ctx);
    gr_mpoly_init(mpow, ctx);
    gr_mpoly_init(t, ctx);
    gr_mpoly_vec_init(new_lcs, 0, ctx);
    gr_mpoly_vec_init(lc_divs, 0, ctx);
    gr_mpoly_vec_init(tfac, 0, ctx);
    gr_poly_init(Abfc, K);
    _bp_init(Ab);
    GR_TMP_INIT(c, K);

    degs = FLINT_ARRAY_ALLOC(2 * (n + 1), slong);
    degeval = degs + n + 1;
    alpha = gr_heap_init_vec(n, K);
    alphabetas = FLINT_ARRAY_ALLOC(n, gr_poly_struct);
    Aevals = FLINT_ARRAY_ALLOC(n, gr_mpoly_struct);
    for (i = 0; i < n; i++)
    {
        gr_poly_init(alphabetas + i, K);
        gr_mpoly_init(Aevals + i, ctx);
    }

    alphabetas_length = 2;
    alphas_tries_remaining = 10;
    gr_mpoly_degrees_si(degs, A, ctx);

next_alpha:

    if (--alphas_tries_remaining < 0 || status != GR_SUCCESS)
        goto cleanup;

    for (i = 0; i < n; i++)
    {
        gr_ptr ai = GR_ENTRY(alpha, i, sz);
        do {
            status |= _rand_elem(ai, state, F.q, F.p, F.gen, K);
        } while (status == GR_SUCCESS && gr_is_zero(ai, K) == T_TRUE);
    }

    /* the degrees must not drop */
    for (i = n - 1; i >= 0; i--)
    {
        status |= gr_mpoly_evaluate_one(Aevals + i, i == n - 1 ? A : Aevals + i + 1,
                                            i + 1, GR_ENTRY(alpha, i, sz), ctx);
        gr_mpoly_degrees_si(degeval, Aevals + i, ctx);
        for (j = 0; j <= i; j++)
            if (degeval[j] != degs[j])
                goto next_alpha;
    }

    /* the univariate image must be squarefree */
    status |= gr_mpoly_derivative(t, Aevals + 0, 0, ctx);
    status |= gr_mpoly_gcd(t, t, Aevals + 0, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (gr_mpoly_is_one(t, ctx) != T_TRUE)
        goto next_alpha;

    alphabetas_tries_remaining = 2 + alphabetas_length;

next_alphabetas:

    if (status != GR_SUCCESS)
        goto cleanup;

    if (--alphabetas_tries_remaining < 0)
    {
        if (++alphabetas_length > 10)
            goto cleanup;
        goto next_alpha;
    }

    for (i = 0; i < n; i++)
    {
        gr_poly_fit_length(alphabetas + i, alphabetas_length, K);
        status |= gr_set(alphabetas[i].coeffs, GR_ENTRY(alpha, i, sz), K);
        /* nonzero, so that each variable stays in the curve */
        for (j = 1; j < alphabetas_length; j++)
            do {
                status |= _rand_elem(GR_ENTRY(alphabetas[i].coeffs, j, sz), state,
                                                        F.q, F.p, F.gen, K);
            } while (status == GR_SUCCESS &&
                     gr_is_zero(GR_ENTRY(alphabetas[i].coeffs, j, sz), K) == T_TRUE);
        _gr_poly_set_length(alphabetas + i, alphabetas_length, K);
        _gr_poly_normalise(alphabetas + i, K);
    }

    status |= _eval_rest_bp(Ab, A, alphabetas, ctx);
    _fac_clear_bp(Abfp, Abfp_len, K);
    Abfp = NULL;
    Abfp_len = 0;
    status |= _bp_factor_smprime(&bsuccess, Abfc, &Abfp, &Abfp_len, Ab, 0, K);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (!bsuccess)
        goto next_alpha;

    r = Abfp_len;

    if (r < 2)
    {
        gr_mpoly_vec_set_length(fac, 1, ctx);
        status |= gr_mpoly_set(fac->entries + 0, A, ctx);
        *success = 1;
        goto cleanup;
    }

    gr_mpoly_vec_set_length(lc_divs, r, ctx);
    if (lcAfac->length > 0)
    {
        int lsuccess;
        status |= _lcc_wang(&lsuccess, lc_divs->entries, lcAfac, Abfc, Abfp, r,
                                                            alphabetas, ctx);
        if (!lsuccess)
            goto next_alphabetas;
    }
    else
    {
        for (i = 0; i < r; i++)
            status |= gr_mpoly_one(lc_divs->entries + i, ctx);
    }

    /* unlucky evaluations can give incompatible divisors */
    if (gr_mpoly_divides(m, lcA, lc_divs->entries + 0, ctx) != GR_SUCCESS)
        goto next_alphabetas;
    for (i = 1; i < r; i++)
        if (gr_mpoly_divides(m, m, lc_divs->entries + i, ctx) != GR_SUCCESS)
            goto next_alphabetas;

    status |= gr_mpoly_pow_ui(mpow, m, r - 1, ctx);
    if (gr_mpoly_is_one(mpow, ctx) == T_TRUE)
    {
        newA = A;
    }
    else
    {
        status |= gr_mpoly_mul(Acopy, A, mpow, ctx);
        newA = Acopy;
    }

    gr_mpoly_degrees_si(degs, newA, ctx);

    status |= gr_mpoly_set(t, mpow, ctx);
    for (i = n - 1; i >= 0; i--)
    {
        status |= gr_mpoly_evaluate_one(t, mpow, i + 1, GR_ENTRY(alpha, i, sz), ctx);
        gr_mpoly_swap(t, mpow, ctx);
        status |= gr_mpoly_mul(Aevals + i, Aevals + i, mpow, ctx);
    }

    gr_mpoly_vec_set_length(new_lcs, (n + 1) * r, ctx);
    for (j = 0; j < r; j++)
        status |= gr_mpoly_mul(new_lcs->entries + n * r + j, lc_divs->entries + j, m, ctx);
    for (i = n - 1; i >= 0; i--)
        for (j = 0; j < r; j++)
            status |= gr_mpoly_evaluate_one(new_lcs->entries + i * r + j,
                    new_lcs->entries + (i + 1) * r + j, i + 1, GR_ENTRY(alpha, i, sz), ctx);

    gr_mpoly_vec_set_length(fac, r, ctx);
    for (i = 0; i < r && status == GR_SUCCESS; i++)
    {
        /* the factor in x0 scaled to its leading coefficient */
        status |= _mpoly_set_bp_y0(fac->entries + i, newA->bits, Abfp + i, ctx);
        status |= gr_inv(c, fac->entries[i].coeffs, K);
        status |= gr_mul(c, c, new_lcs->entries[i].coeffs, K);
        status |= gr_mpoly_mul_scalar(fac->entries + i, fac->entries + i, c, ctx);
    }

    gr_mpoly_vec_set_length(tfac, r, ctx);
    for (k = 1; k <= n && status == GR_SUCCESS; k++)
    {
        for (i = 0; i < r; i++)
            status |= _mpoly_set_lead0(tfac->entries + i, fac->entries + i,
                                            new_lcs->entries + k * r + i, ctx);

        if (zippel && k > 2)
            status |= _hlift_zippel(&ok, k, tfac->entries, r, alpha,
                            k < n ? Aevals + k : newA, degs, ctx, state, &F);
        else if (r < 20)
            status |= _hlift_quartic(&ok, k, tfac->entries, r, alpha,
                                    k < n ? Aevals + k : newA, degs, ctx);
        else
            status |= _hlift(&ok, k, tfac->entries, r, alpha,
                                    k < n ? Aevals + k : newA, degs, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;
        if (!ok)
            goto next_alphabetas;

        FLINT_SWAP(gr_mpoly_vec_struct, *tfac, *fac);
    }

    if (!_mpoly_is_scalar(m, ctx))
    {
        for (i = 0; i < r && status == GR_SUCCESS; i++)
        {
            status |= _mpoly_content0(t, fac->entries + i, ctx);
            status |= gr_mpoly_divides(fac->entries + i, fac->entries + i, t, ctx);
        }
    }

    for (i = 0; i < r; i++)
        status |= gr_mpoly_canonical_associate(fac->entries + i, NULL, fac->entries + i, ctx);

    *success = (status == GR_SUCCESS);

cleanup:

    _field_info_clear(&F, K);
    gr_mpoly_clear(Acopy, ctx);
    gr_mpoly_clear(m, ctx);
    gr_mpoly_clear(mpow, ctx);
    gr_mpoly_clear(t, ctx);
    gr_mpoly_vec_clear(new_lcs, ctx);
    gr_mpoly_vec_clear(lc_divs, ctx);
    gr_mpoly_vec_clear(tfac, ctx);
    gr_poly_clear(Abfc, K);
    _bp_clear(Ab, K);
    _fac_clear_bp(Abfp, Abfp_len, K);
    GR_TMP_CLEAR(c, K);
    gr_heap_clear_vec(alpha, n, K);
    for (i = 0; i < n; i++)
    {
        gr_poly_clear(alphabetas + i, K);
        gr_mpoly_clear(Aevals + i, ctx);
    }
    flint_free(alphabetas);
    flint_free(Aevals);
    flint_free(degs);

    return status;
}

/*
    One lift for _factor_zassenhaus: q in x0, ..., x_m, whose image at
    x_m = alpha[m-1] (made primitive in x0 and monic) is the product of the
    pfac. The leading coefficient in x0 of q is imposed on every factor (q
    multiplied by its power r - 1), the factors lifted, and their contents
    in x0 removed. *res = 1 with the factors of q in qfac, 0 if there is no
    such lift, -1 if the point is unusable.
*/
static int
_zas_try_lift(int * res, gr_mpoly_vec_t qfac, const gr_mpoly_t q,
        const gr_mpoly_vec_t pfac, slong m, gr_srcptr alpha, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, r = pfac->length, sz = K->sizeof_elem;
    slong * degs = FLINT_ARRAY_ALLOC(GR_MPOLY_NVARS(ctx), slong);
    gr_mpoly_t lcq, lcp, t, newq;
    int ok, status = GR_SUCCESS;

    *res = -1;

    gr_mpoly_init(lcq, ctx);
    gr_mpoly_init(lcp, ctx);
    gr_mpoly_init(t, ctx);
    gr_mpoly_init(newq, ctx);

    status |= _mpoly_get_lead0(lcq, q, ctx);
    status |= gr_mpoly_evaluate_one(lcp, lcq, m, GR_ENTRY(alpha, m - 1, sz), ctx);
    status |= gr_mpoly_pow_ui(t, lcq, r - 1, ctx);
    status |= gr_mpoly_mul(newq, q, t, ctx);
    if (status != GR_SUCCESS || lcp->length == 0)
        goto cleanup;

    gr_mpoly_degrees_si(degs, newq, ctx);

    gr_mpoly_vec_set_length(qfac, r, ctx);
    for (i = 0; i < r; i++)
    {
        status |= _mpoly_get_lead0(t, pfac->entries + i, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;
        if (gr_mpoly_divides(t, lcp, t, ctx) != GR_SUCCESS)
            goto cleanup;
        status |= gr_mpoly_mul(qfac->entries + i, pfac->entries + i, t, ctx);
        status |= _mpoly_set_lead0(qfac->entries + i, qfac->entries + i, lcq, ctx);
    }
    if (status != GR_SUCCESS)
        goto cleanup;

    if (r < 20)
        status |= _hlift_quartic(&ok, m, qfac->entries, r, alpha, newq, degs, ctx);
    else
        status |= _hlift(&ok, m, qfac->entries, r, alpha, newq, degs, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    if (!ok)
    {
        *res = 0;
        goto cleanup;
    }

    for (i = 0; i < r; i++)
    {
        status |= _mpoly_content0(t, qfac->entries + i, ctx);
        if (status == GR_SUCCESS &&
            gr_mpoly_divides(qfac->entries + i, qfac->entries + i, t, ctx) != GR_SUCCESS)
            goto cleanup;
        status |= gr_mpoly_canonical_associate(qfac->entries + i, NULL,
                                                    qfac->entries + i, ctx);
    }

    if (status == GR_SUCCESS)
        *res = 1;

cleanup:
    gr_mpoly_clear(lcq, ctx);
    gr_mpoly_clear(lcp, ctx);
    gr_mpoly_clear(t, ctx);
    gr_mpoly_clear(newq, ctx);
    flint_free(degs);

    /* a lift with no solution of the partial fractions is not an error */
    if (status == GR_UNABLE)
    {
        *res = 0;
        status = GR_SUCCESS;
    }

    return status;
}

/*
    The multivariate Zassenhaus algorithm (as the former
    nmod_mpoly_factor_irred_smprime_zassenhaus): A in x0, ..., xn at a random
    point alpha for x1, ..., xn keeping the degrees and a squarefree
    univariate image; the bivariate image in x0, x1 factored; the factors
    lifted one variable at a time with the leading coefficient of the
    target imposed on each, and where a lift fails, combined by trying the
    subsets of the factors (the target factor by factor). No factorization
    of the leading coefficient is needed. *success = 0 when the tries run
    out.
*/
static int
_factor_zassenhaus(int * success, gr_mpoly_vec_t fac, const gr_mpoly_t A,
                            gr_mpoly_ctx_t ctx, flint_rand_t state)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    const slong n = GR_MPOLY_NVARS(ctx) - 1;
    slong i, j, k, m, len, sz = K->sizeof_elem;
    slong * subset = NULL, * degs, * degeval;
    int tries_remaining = 10, res, bsuccess, status = GR_SUCCESS;
    gr_ptr alpha;
    gr_mpoly_struct * Aevals;
    gr_mpoly_vec_t qfac, pfac, tfac, dfac;
    gr_mpoly_t t, p, q, Am;
    gr_poly_t c;
    _bp_t B;
    _bp_struct * Bf = NULL;
    slong Bflen = 0;
    _field_info_struct F;

    *success = 0;

    _field_info_init(&F, K);
    alpha = gr_heap_init_vec(n, K);
    Aevals = FLINT_ARRAY_ALLOC(n, gr_mpoly_struct);
    degs = FLINT_ARRAY_ALLOC(2 * (n + 1), slong);
    degeval = degs + n + 1;
    for (i = 0; i < n; i++)
        gr_mpoly_init(Aevals + i, ctx);
    gr_mpoly_vec_init(pfac, 0, ctx);
    gr_mpoly_vec_init(qfac, 0, ctx);
    gr_mpoly_vec_init(tfac, 0, ctx);
    gr_mpoly_vec_init(dfac, 0, ctx);
    gr_mpoly_init(t, ctx);
    gr_mpoly_init(p, ctx);
    gr_mpoly_init(q, ctx);
    gr_mpoly_init(Am, ctx);
    gr_poly_init(c, K);
    _bp_init(B);

    status |= gr_mpoly_canonical_associate(Am, NULL, A, ctx);
    gr_mpoly_degrees_si(degs, Am, ctx);

next_alpha:

    if (--tries_remaining < 0 || status != GR_SUCCESS)
        goto cleanup;

    for (i = 0; i < n; i++)
    {
        gr_ptr ai = GR_ENTRY(alpha, i, sz);
        do {
            status |= _rand_elem(ai, state, F.q, F.p, F.gen, K);
        } while (status == GR_SUCCESS && gr_is_zero(ai, K) == T_TRUE);
    }

    /* the degrees must not drop */
    for (i = n - 1; i >= 0; i--)
    {
        status |= gr_mpoly_evaluate_one(Aevals + i, i == n - 1 ? Am : Aevals + i + 1,
                                            i + 1, GR_ENTRY(alpha, i, sz), ctx);
        gr_mpoly_degrees_si(degeval, Aevals + i, ctx);
        for (j = 0; j <= i; j++)
            if (degeval[j] != degs[j])
                goto next_alpha;
    }

    /* the univariate image must be squarefree */
    status |= gr_mpoly_derivative(t, Aevals + 0, 0, ctx);
    status |= gr_mpoly_gcd(t, t, Aevals + 0, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (gr_mpoly_is_one(t, ctx) != T_TRUE)
        goto next_alpha;

    /* the images primitive in x0 and monic */
    for (i = n - 1; i > 0 && status == GR_SUCCESS; i--)
    {
        status |= _mpoly_content0(t, Aevals + i, ctx);
        if (status == GR_SUCCESS &&
            gr_mpoly_divides(Aevals + i, Aevals + i, t, ctx) != GR_SUCCESS)
            status = GR_UNABLE;
        status |= gr_mpoly_canonical_associate(Aevals + i, NULL, Aevals + i, ctx);
    }
    if (status != GR_SUCCESS)
        goto cleanup;

    status |= _bp_from_mpoly(B, Aevals + 1, 0, 1, ctx);
    _fac_clear_bp(Bf, Bflen, K);
    Bf = NULL;
    Bflen = 0;
    status |= _bp_factor_smprime(&bsuccess, c, &Bf, &Bflen, B, 1, K);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (!bsuccess)
        goto next_alpha;

    gr_mpoly_vec_set_length(pfac, Bflen, ctx);
    for (i = 0; i < Bflen; i++)
    {
        status |= _bp_to_mpoly(pfac->entries + i, Am->bits, Bf + i, 0, 1, ctx);
        status |= gr_mpoly_canonical_associate(pfac->entries + i, NULL,
                                                    pfac->entries + i, ctx);
    }
    if (status != GR_SUCCESS)
        goto cleanup;

    /* the number of local factors can only decrease from here on */
    subset = flint_realloc(subset, FLINT_MAX(pfac->length, 1) * sizeof(slong));

    for (m = 2; m <= n; m++)
    {
        status |= gr_mpoly_set(q, m < n ? Aevals + m : Am, ctx);
        status |= gr_mpoly_set(p, Aevals + m - 1, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;

        /* one local factor: A is irreducible */
        if (pfac->length < 2)
            goto irreducible;

        status |= _zas_try_lift(&res, qfac, q, pfac, m, alpha, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;
        if (res > 0)
        {
            FLINT_SWAP(gr_mpoly_vec_struct, *qfac, *pfac);
            continue;
        }
        if (res < 0)
            goto next_alpha;

        /* two local factors that do not lift: A is irreducible */
        if (pfac->length == 2)
            goto irreducible;

        gr_mpoly_vec_set_length(qfac, 0, ctx);

        len = pfac->length;
        for (k = 0; k < len; k++)
            subset[k] = k;

        for (k = 1; k <= len / 2; k++)
        {
            zassenhaus_subset_first(subset, len, k);

            while (1)
            {
                gr_mpoly_vec_set_length(dfac, 2, ctx);
                status |= gr_mpoly_one(dfac->entries + 0, ctx);
                status |= gr_mpoly_one(dfac->entries + 1, ctx);
                for (i = 0; i < len; i++)
                {
                    int in = subset[i] >= 0;
                    status |= gr_mpoly_mul(dfac->entries + in, dfac->entries + in,
                                pfac->entries + (in ? subset[i] : -1 - subset[i]), ctx);
                }

                status |= _zas_try_lift(&res, tfac, q, dfac, m, alpha, ctx);
                if (status != GR_SUCCESS)
                    goto cleanup;

                if (res > 0)
                {
                    gr_mpoly_vec_fit_length(qfac, qfac->length + 1, ctx);
                    gr_mpoly_vec_set_length(qfac, qfac->length + 1, ctx);
                    gr_mpoly_swap(qfac->entries + qfac->length - 1,
                                                        tfac->entries + 1, ctx);
                    gr_mpoly_swap(q, tfac->entries + 0, ctx);
                    gr_mpoly_swap(p, dfac->entries + 0, ctx);
                    len -= k;
                    if (!zassenhaus_subset_next_disjoint(subset, len + k))
                        break;
                }
                else if (res < 0)
                {
                    goto next_alpha;
                }
                else
                {
                    if (!zassenhaus_subset_next(subset, len))
                        break;
                }
            }
        }

        /* the remnant is irreducible */
        if (!_mpoly_is_scalar(q, ctx))
        {
            gr_mpoly_vec_set_length(qfac, qfac->length + 1, ctx);
            gr_mpoly_swap(qfac->entries + qfac->length - 1, q, ctx);
        }

        FLINT_SWAP(gr_mpoly_vec_struct, *qfac, *pfac);
    }

    gr_mpoly_vec_set_length(fac, pfac->length, ctx);
    for (i = 0; i < pfac->length; i++)
        gr_mpoly_swap(fac->entries + i, pfac->entries + i, ctx);
    *success = 1;
    goto cleanup;

irreducible:
    gr_mpoly_vec_set_length(fac, 1, ctx);
    status |= gr_mpoly_set(fac->entries + 0, A, ctx);
    *success = (status == GR_SUCCESS);

cleanup:
    _field_info_clear(&F, K);
    flint_free(subset);
    gr_heap_clear_vec(alpha, n, K);
    for (i = 0; i < n; i++)
        gr_mpoly_clear(Aevals + i, ctx);
    flint_free(Aevals);
    flint_free(degs);
    gr_mpoly_vec_clear(pfac, ctx);
    gr_mpoly_vec_clear(qfac, ctx);
    gr_mpoly_vec_clear(tfac, ctx);
    gr_mpoly_vec_clear(dfac, ctx);
    gr_mpoly_clear(t, ctx);
    gr_mpoly_clear(p, ctx);
    gr_mpoly_clear(q, ctx);
    gr_mpoly_clear(Am, ctx);
    gr_poly_clear(c, K);
    _bp_clear(B, K);
    _fac_clear_bp(Bf, Bflen, K);

    return status;
}

#define EXT_TRIES 4

/* the methods of _factor_attempt */
#define _METHOD_WANG 0
#define _METHOD_ZIPPEL 1
#define _METHOD_ZASSENHAUS 2

/*
    One try of a method: _factor_wang with Wang's lifting or Zippel's, or
    _factor_zassenhaus (which ignores lcAfac and lcA); over K itself
    (k = 1), or over GF(q^k), the factors over K being the products of the
    Frobenius orbits of the factors there. *success = 0 if it fails.
*/
static int
_factor_method(int * success, gr_mpoly_vec_t Af, const gr_mpoly_t A,
        const gr_mpoly_vec_t lcAfac, const gr_mpoly_t lcA, int method,
        gr_mpoly_ctx_t ctx, flint_rand_t state)
{
    if (method == _METHOD_ZASSENHAUS)
        return _factor_zassenhaus(success, Af, A, ctx, state);
    return _factor_wang(success, Af, A, lcAfac, lcA,
                                method == _METHOD_ZIPPEL, ctx, state);
}

static int
_factor_attempt(int * success, gr_mpoly_vec_t Af, const gr_mpoly_t A,
        const gr_mpoly_vec_t lcAfac, const gr_mpoly_t lcA, int method, slong k,
        gr_mpoly_ctx_t ctx, flint_rand_t state)
{
    gr_ctx_struct * F = GR_MPOLY_CCTX(ctx);
    gr_mpoly_ext_struct ext;
    gr_mpoly_ctx_t Ectx;
    gr_mpoly_t AE, lcAE;
    gr_mpoly_vec_t lcAfacE, AfE;
    slong i;
    int status;

    *success = 0;

    if (k == 1)
        return _factor_method(success, Af, A, lcAfac, lcA, method, ctx, state);

    if (_gr_mpoly_ext_init(&ext, F, k) != GR_SUCCESS)
        return GR_SUCCESS;

    _gr_mpoly_ctx_init_same_monomials(Ectx, ext.E, ctx);
    gr_mpoly_init(AE, Ectx);
    gr_mpoly_init(lcAE, Ectx);
    gr_mpoly_vec_init(lcAfacE, lcAfac->length, Ectx);
    gr_mpoly_vec_init(AfE, 0, Ectx);

    status = _gr_mpoly_ext_map(AE, Ectx, A, ctx, &ext, 0);
    status |= _gr_mpoly_ext_map(lcAE, Ectx, lcA, ctx, &ext, 0);
    for (i = 0; i < lcAfac->length; i++)
        status |= _gr_mpoly_ext_map(lcAfacE->entries + i, Ectx,
                                        lcAfac->entries + i, ctx, &ext, 0);

    if (status == GR_SUCCESS)
        status = _factor_method(success, AfE, AE, lcAfacE, lcAE, method, Ectx, state);

    if (status == GR_SUCCESS && *success)
    {
        status = _gr_mpoly_ext_frobenius_combine(Af, ctx, AfE, Ectx, &ext);
        if (status == GR_UNABLE)
        {
            *success = 0;
            status = GR_SUCCESS;
        }
    }

    gr_mpoly_vec_clear(AfE, Ectx);
    gr_mpoly_vec_clear(lcAfacE, Ectx);
    gr_mpoly_clear(AE, Ectx);
    gr_mpoly_clear(lcAE, Ectx);
    gr_mpoly_ctx_clear(Ectx);
    _gr_mpoly_ext_clear(&ext, F);

    return status;
}

/* B in Bctx = A in Actx, same number of variables (another ordering) */
static int
_mpoly_change_ordering(gr_mpoly_t B, gr_mpoly_ctx_t Bctx, const gr_mpoly_t A,
                                                        gr_mpoly_ctx_t Actx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(Actx);
    slong i, NA = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(Actx));
    slong NB = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(Bctx));
    ulong * e = FLINT_ARRAY_ALLOC(GR_MPOLY_NVARS(Actx), ulong);
    int status = GR_SUCCESS;

    gr_mpoly_fit_length_reset_bits(B, A->length, A->bits, Bctx);
    for (i = 0; i < A->length; i++)
    {
        status |= gr_set(GR_ENTRY(B->coeffs, i, K->sizeof_elem),
                         GR_ENTRY(A->coeffs, i, K->sizeof_elem), K);
        mpoly_get_monomial_ui(e, A->exps + NA * i, A->bits, GR_MPOLY_MCTX(Actx));
        mpoly_set_monomial_ui(B->exps + NB * i, e, A->bits, GR_MPOLY_MCTX(Bctx));
    }
    _gr_mpoly_set_length(B, A->length, Bctx);
    flint_free(e);
    gr_mpoly_sort_terms(B, Bctx);
    return status | gr_mpoly_canonical_associate(B, NULL, B, Bctx);
}

/* A = A with the exponents divided by the strides and permuted (or back) */
static int
_mpoly_deflate_perm(gr_mpoly_t A, flint_bitcnt_t bits, const ulong * strides,
                    const slong * perm, int inflate, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, nvars = mctx->nvars, N;
    ulong * t, * s;
    int status = GR_SUCCESS;

    for (j = 0; j < nvars; j++)
        if (strides[j] != 1 || perm[j] != j)
            break;
    if (j == nvars)
        return GR_SUCCESS;

    t = FLINT_ARRAY_ALLOC(2 * nvars, ulong);
    s = t + nvars;

    if (inflate && A->bits != bits)
    {
        /* back to the bits of the input (which held these exponents) */
        ulong * exps;
        slong NB = mpoly_words_per_exp(bits, mctx);
        exps = flint_malloc(NB * FLINT_MAX(A->length, 1) * sizeof(ulong));
        if (!mpoly_repack_monomials(exps, bits, A->exps, A->bits, A->length, mctx))
        {
            flint_free(exps);
            flint_free(t);
            return GR_UNABLE;
        }
        flint_free(A->exps);
        A->exps = exps;
        A->exps_alloc = NB * FLINT_MAX(A->length, 1);
        A->bits = bits;
    }

    N = mpoly_words_per_exp(A->bits, mctx);
    for (i = 0; i < A->length; i++)
    {
        mpoly_get_monomial_ui(t, A->exps + N * i, A->bits, mctx);
        if (!inflate)
        {
            for (j = 0; j < nvars; j++)
                s[j] = t[perm[j]] / strides[perm[j]];
        }
        else
        {
            for (j = 0; j < nvars; j++)
                s[perm[j]] = t[j] * strides[perm[j]];
        }
        mpoly_set_monomial_ui(A->exps + N * i, s, A->bits, mctx);
    }

    flint_free(t);
    gr_mpoly_sort_terms(A, ctx);
    return status | gr_mpoly_canonical_associate(A, NULL, A, ctx);
}

/* B, primitive in each variable, of degree 2 in x = x_v: B = a x^2 + b x +
   c factors if and only if the discriminant D = b^2 - 4 a c is a square
   s^2, as the primitive parts of 2 a x + b +- s. With done, Af is set to
   the irreducible factors of B; without, the characteristic is 2 or the
   square root could not be decided. */
static int
_factor_quadratic(int * done, gr_mpoly_vec_t Af, const gr_mpoly_t B, slong v,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t Bu;
    gr_mpoly_t a, b, c, D, s, x, t, g;
    slong i, k;
    int status = GR_SUCCESS, sq;

    *done = 0;

    /* odd characteristic only */
    {
        gr_ptr two;
        truth_t z;
        GR_TMP_INIT(two, GR_MPOLY_CCTX(ctx));
        status = gr_set_ui(two, 2, GR_MPOLY_CCTX(ctx));
        z = gr_is_zero(two, GR_MPOLY_CCTX(ctx));
        GR_TMP_CLEAR(two, GR_MPOLY_CCTX(ctx));
        if (status != GR_SUCCESS || z != T_FALSE)
            return GR_SUCCESS;
    }

    gr_mpoly_univar_init(Bu, ctx);
    gr_mpoly_init(a, ctx);
    gr_mpoly_init(b, ctx);
    gr_mpoly_init(c, ctx);
    gr_mpoly_init(D, ctx);
    gr_mpoly_init(s, ctx);
    gr_mpoly_init(x, ctx);
    gr_mpoly_init(t, ctx);
    gr_mpoly_init(g, ctx);

    status |= gr_mpoly_to_univar(Bu, B, v, ctx);
    for (i = 0; i < Bu->length && status == GR_SUCCESS; i++)
    {
        k = fmpz_get_si(Bu->exps + i);
        status |= gr_mpoly_set((k == 2) ? a : (k == 1) ? b : c,
                                                    Bu->coeffs + i, ctx);
    }

    /* D = b^2 - 4 a c */
    status |= gr_mpoly_sqr(D, b, ctx);
    status |= gr_mpoly_mul(t, a, c, ctx);
    status |= gr_mpoly_mul_ui(t, t, 4, ctx);
    status |= gr_mpoly_sub(D, D, t, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    sq = gr_mpoly_sqrt(s, D, ctx);
    if (sq == GR_UNABLE)
        goto cleanup;

    if (sq == GR_DOMAIN)
    {
        gr_mpoly_vec_set_length(Af, 1, ctx);
        status |= gr_mpoly_set(Af->entries + 0, B, ctx);
        *done = (status == GR_SUCCESS);
        goto cleanup;
    }

    status |= sq;
    gr_mpoly_vec_set_length(Af, 2, ctx);

    /* the first factor, the primitive part of 2 a x + b + s, and the other
       by division */
    status |= gr_mpoly_gen(x, v, ctx);
    status |= gr_mpoly_mul_ui(a, a, 2, ctx);
    status |= gr_mpoly_add(t, b, s, ctx);
    status |= gr_mpoly_gcd(g, a, t, ctx);
    status |= gr_mpoly_divexact(Af->entries + 0, a, g, ctx);
    status |= gr_mpoly_mul(Af->entries + 0, Af->entries + 0, x, ctx);
    status |= gr_mpoly_divexact(t, t, g, ctx);
    status |= gr_mpoly_add(Af->entries + 0, Af->entries + 0, t, ctx);
    status |= gr_mpoly_divexact(Af->entries + 1, B, Af->entries + 0, ctx);
    for (i = 0; i < 2; i++)
        status |= gr_mpoly_canonical_associate(Af->entries + i, NULL,
                                                    Af->entries + i, ctx);

    *done = (status == GR_SUCCESS);

cleanup:
    gr_mpoly_univar_clear(Bu, ctx);
    gr_mpoly_clear(a, ctx);
    gr_mpoly_clear(b, ctx);
    gr_mpoly_clear(c, ctx);
    gr_mpoly_clear(D, ctx);
    gr_mpoly_clear(s, ctx);
    gr_mpoly_clear(x, ctx);
    gr_mpoly_clear(t, ctx);
    gr_mpoly_clear(g, ctx);

    return status;
}

/*
    The irreducible factors of A in three or more variables (as for a
    factorization core) over a finite field, by the methods of algo (the
    bits MPOLY_FACTOR_USE_WANG, _ZIP and _ZAS): Wang's algorithm with dense
    lifting or Zippel's sparse lifting (the sparser first), then the
    multivariate Zassenhaus algorithm, each over F and over extensions.
    GR_UNABLE if they fail (as when the field is too small).
*/
int
_gr_mpoly_factor_irred_multivar_algo(gr_mpoly_vec_t Af, gr_mpoly_t A,
                                    unsigned int algo, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, nvars = mctx->nvars, N;
    ulong * strides, * e;
    slong * perm;
    flint_bitcnt_t Abits;
    fmpz_t p;
    gr_mpoly_t lcA, B;
    gr_mpoly_vec_t lcAfac;
    fmpz_vec_t lcAexp;
    gr_ptr lcc;
    flint_rand_t state;
    int success, status = GR_SUCCESS;

    if (nvars < 3 || gr_ctx_is_finite(K) != T_TRUE)
        return GR_UNABLE;

    /* the algorithm works in lexicographic order */
    if (mctx->ord != ORD_LEX)
    {
        gr_mpoly_ctx_t Lctx;
        gr_mpoly_t L;
        gr_mpoly_vec_t Lf;

        gr_mpoly_ctx_init(Lctx, K, nvars, ORD_LEX);
        gr_mpoly_init(L, Lctx);
        gr_mpoly_vec_init(Lf, 0, Lctx);
        status |= _mpoly_change_ordering(L, Lctx, A, ctx);
        if (status == GR_SUCCESS)
            status = _gr_mpoly_factor_irred_multivar_algo(Lf, L, algo, Lctx);
        if (status == GR_SUCCESS)
        {
            gr_mpoly_vec_set_length(Af, Lf->length, ctx);
            for (i = 0; i < Lf->length; i++)
                status |= _mpoly_change_ordering(Af->entries + i, ctx, Lf->entries + i, Lctx);
        }
        gr_mpoly_vec_clear(Lf, Lctx);
        gr_mpoly_clear(L, Lctx);
        gr_mpoly_ctx_clear(Lctx);
        return status;
    }

    Abits = A->bits;
    N = mpoly_words_per_exp(Abits, mctx);

    strides = FLINT_ARRAY_ALLOC(2 * nvars, ulong);
    e = strides + nvars;
    perm = FLINT_ARRAY_ALLOC(nvars, slong);

    /* the strides: the largest power of p dividing all exponents of each
       variable; x0 a variable of stride 1 */
    fmpz_init(p);
    {
        ulong ppow = 1, pt;
        if (gr_ctx_fq_prime(p, K) == GR_SUCCESS && fmpz_abs_fits_ui(p))
        {
            ppow = fmpz_get_ui(p);
            while (!n_mul_checked(&pt, ppow, fmpz_get_ui(p)))
                ppow = pt;
        }
        for (j = 0; j < nvars; j++)
        {
            strides[j] = ppow;
            perm[j] = j;
        }
        for (i = 0; i < A->length; i++)
        {
            mpoly_get_monomial_ui(e, A->exps + N * i, Abits, mctx);
            for (j = 0; j < nvars; j++)
                strides[j] = n_gcd(strides[j], e[j]);
        }
        for (j = 0; j < nvars; j++)
            if (strides[j] == 1)
            {
                FLINT_SWAP(slong, perm[0], perm[j]);
                break;
            }
    }
    fmpz_clear(p);

    gr_mpoly_init(B, ctx);
    gr_mpoly_init(lcA, ctx);
    gr_mpoly_vec_init(lcAfac, 0, ctx);
    fmpz_vec_init(lcAexp, 0);
    lcc = gr_heap_init(K);
    flint_rand_init(state);

    status |= gr_mpoly_set(B, A, ctx);
    status |= _mpoly_deflate_perm(B, Abits, strides, perm, 0, ctx);

    if (status != GR_SUCCESS)
        goto cleanup;

    /* B is primitive in each variable: with one of degree 1 it is
       irreducible, with one of degree 2 (in odd characteristic) it factors
       by its discriminant */
    {
        slong v1 = -1, v2 = -1;
        slong * dg = FLINT_ARRAY_ALLOC(nvars, slong);
        int done = 0;

        gr_mpoly_degrees_si(dg, B, ctx);
        for (j = 0; j < nvars; j++)
        {
            if (dg[j] == 1 && v1 < 0)
                v1 = j;
            if (dg[j] == 2 && v2 < 0)
                v2 = j;
        }
        flint_free(dg);

        if (v1 >= 0)
        {
            gr_mpoly_vec_set_length(Af, 1, ctx);
            status |= gr_mpoly_set(Af->entries + 0, A, ctx);
            goto cleanup;
        }

        /* (not for a single method, which runs alone) */
        if (v2 >= 0 && (algo & MPOLY_FACTOR_USE_ALL) == MPOLY_FACTOR_USE_ALL)
        {
            status |= _factor_quadratic(&done, Af, B, v2, ctx);
            if (status != GR_SUCCESS)
                goto cleanup;
            if (done)
            {
                success = 1;
                goto inflate;
            }
        }
    }

    /* the factors of the leading coefficient, for Wang's algorithm */
    if (algo & (MPOLY_FACTOR_USE_WANG | MPOLY_FACTOR_USE_ZIP))
    {
        status |= _mpoly_get_lead0(lcA, B, ctx);
        status |= gr_mpoly_factor(lcc, lcAfac, lcAexp, lcA, 0, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;
    }

    /* as in the former typed nmod_mpoly_factor: Wang's dense lifting first for dense inputs
       and Zippel's sparse lifting first for sparse ones, each over F and
       then over extensions GF(q^k) */
    {
        slong * degs = FLINT_ARRAY_ALLOC(nvars, slong);
        double tdensity;
        ulong sdeg = 0;
        int alg, nmethods = 0, methods[3];
        fmpz_t t, q;

        fmpz_init(t);
        fmpz_init(q);
        if (gr_ctx_cardinality_fmpz(q, K) != GR_SUCCESS)
            fmpz_zero(q);

        /* the density among the monomials of at most the total degree */
        gr_mpoly_total_degree_fmpz(t, B, ctx);
        fmpz_add_ui(t, t, nvars);
        fmpz_bin_uiui(t, fmpz_get_ui(t), nvars);
        tdensity = B->length / fmpz_get_d(t);

        gr_mpoly_degrees_si(degs, B, ctx);
        for (j = 0; j < nvars; j++)
            sdeg += degs[j];
        flint_free(degs);

        /* Zippel's sparse lifting first for sparse inputs, then Wang's, then
           Zassenhaus's */
        if ((algo & MPOLY_FACTOR_USE_ZIP) && tdensity <= 0.005)
            methods[nmethods++] = _METHOD_ZIPPEL;
        if (algo & MPOLY_FACTOR_USE_WANG)
            methods[nmethods++] = _METHOD_WANG;
        if ((algo & MPOLY_FACTOR_USE_ZIP) && tdensity > 0.005)
            methods[nmethods++] = _METHOD_ZIPPEL;
        if (algo & MPOLY_FACTOR_USE_ZAS)
            methods[nmethods++] = _METHOD_ZASSENHAUS;

        success = 0;
        for (alg = 0; alg < nmethods && !success && status == GR_SUCCESS; alg++)
        {
            int zippel = (methods[alg] == _METHOD_ZIPPEL);
            slong k, k0, try;

            /* over F, then over the extensions of degree k0, k0 + 1, ... */
            fmpz_set_ui(t, B->length + 1);
            if (fmpz_is_zero(q) || fmpz_cmp_ui(q, 1) <= 0)
                k0 = 2;
            else if (zippel)
                k0 = 1 + fmpz_clog(t, q);
            else
                k0 = 1 + fmpz_clog(t, q) / 2;
            k0 = FLINT_MAX(k0, 2);

            for (try = 0; try <= EXT_TRIES && !success && status == GR_SUCCESS; try++)
            {
                k = (try == 0) ? 1 : k0 + try - 1;

                if (zippel)
                {
                    /* at least 7 elements, more than the sum of degrees */
                    if (!fmpz_is_zero(q))
                    {
                        fmpz_pow_ui(t, q, k);
                        if (fmpz_cmp_ui(t, 7) < 0 || fmpz_cmp_ui(t, sdeg) < 0)
                            continue;
                    }
                }

                if (k > 1 && fmpz_is_zero(q))
                    break;

                status |= _factor_attempt(&success, Af, B, lcAfac, lcA,
                                                methods[alg], k, ctx, state);
            }
        }

        fmpz_clear(t);
        fmpz_clear(q);
    }
inflate:
    if (status == GR_SUCCESS && !success)
        status = GR_UNABLE;

    for (i = 0; i < Af->length && status == GR_SUCCESS; i++)
        status |= _mpoly_deflate_perm(Af->entries + i, Abits, strides, perm, 1, ctx);

cleanup:
    flint_rand_clear(state);
    gr_heap_clear(lcc, K);
    gr_mpoly_clear(B, ctx);
    gr_mpoly_clear(lcA, ctx);
    gr_mpoly_vec_clear(lcAfac, ctx);
    fmpz_vec_clear(lcAexp);
    flint_free(strides);
    flint_free(perm);
    return status;
}

int
_gr_mpoly_factor_irred_multivar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_factor_irred_multivar_algo(Af, A, MPOLY_FACTOR_USE_ALL, ctx);
}

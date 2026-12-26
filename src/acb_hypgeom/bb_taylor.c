/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_mat.h"
#include "acb_poly.h"
#include "acb_hypgeom/impl.h"

/*
    Steps of the bit-burst algorithm: the sums of the first N terms of a
    Taylor series y_n = a_n h^n whose terms satisfy a linear recurrence

        den(n) y_(n+d) = sum_(i<d) c_i(n) y_(n+d-1-i)

    with exact (dyadic) complex c_i(n) and exact positive den(n), from the
    state X = (y_(d-1), ..., y_0): the state after N terms and the sums
    S0 = sum_(n<N) y_n and S1 = sum_(n<N) n y_n.  Binary splitting with
    exact products of the companion matrices (a node maps (X, S) to
    (T X, q S + r X)), up to about half the working precision in bits,
    which are then applied to the state in ball arithmetic.
*/

void
_acb_hypgeom_bb_trunc(acb_t y, const acb_t z, slong r)
{
    int i;
    for (i = 0; i < 2; i++)
    {
        arb_srcptr x = i ? acb_imagref(z) : acb_realref(z);
        arb_ptr t = i ? acb_imagref(y) : acb_realref(y);
        arf_mul_2exp_si(arb_midref(t), arb_midref(x), r);
        if (arf_sgn(arb_midref(t)) >= 0)
            arf_floor(arb_midref(t), arb_midref(t));
        else
            arf_ceil(arb_midref(t), arb_midref(t));
        arf_mul_2exp_si(arb_midref(t), arb_midref(t), -r);
        mag_zero(arb_radref(t));
    }
}

typedef struct
{
    acb_mat_t T;     /* d x d */
    acb_mat_t r;     /* 2 x d: the rows for S0 and S1 */
    arb_t q;
}
bbt_node;

static void
bbt_node_init(bbt_node * N, slong d)
{
    acb_mat_init(N->T, d, d);
    acb_mat_init(N->r, 2, d);
    arb_init(N->q);
}

static void
bbt_node_clear(bbt_node * N)
{
    acb_mat_clear(N->T);
    acb_mat_clear(N->r);
    arb_clear(N->q);
}

static void
bbt_leaf(bbt_node * N, slong n, const _acb_hypgeom_bbt_rec * R)
{
    slong i, j, d = R->d;
    acb_ptr c = _acb_vec_init(d);
    arb_t den;

    arb_init(den);
    R->leaf(c, den, n, R->param);

    acb_mat_zero(N->T);
    for (j = 0; j < d; j++)
        acb_set(acb_mat_entry(N->T, 0, j), c + j);
    for (i = 1; i < d; i++)
        acb_set_arb(acb_mat_entry(N->T, i, i - 1), den);
    acb_mat_zero(N->r);
    acb_set_arb(acb_mat_entry(N->r, 0, d - 1), den);
    acb_set_arb(acb_mat_entry(N->r, 1, d - 1), den);
    acb_mul_si(acb_mat_entry(N->r, 1, d - 1), acb_mat_entry(N->r, 1, d - 1), n, ARF_PREC_EXACT);
    arb_swap(N->q, den);

    _acb_vec_clear(c, d);
    arb_clear(den);
}

/* N1 = N2 after N1: T = T2 T1, r = q2 r1 + r2 T1, q = q1 q2 */
static void
bbt_combine(bbt_node * N1, const bbt_node * N2, slong d)
{
    acb_mat_t P, R;

    acb_mat_init(P, d, d);
    acb_mat_init(R, 2, d);
    acb_mat_mul(P, N2->T, N1->T, ARF_PREC_EXACT);
    acb_mat_mul(R, N2->r, N1->T, ARF_PREC_EXACT);
    acb_mat_scalar_mul_arb(N1->r, N1->r, N2->q, ARF_PREC_EXACT);
    acb_mat_add(N1->r, N1->r, R, ARF_PREC_EXACT);
    acb_mat_swap(N1->T, P);
    arb_mul(N1->q, N1->q, N2->q, ARF_PREC_EXACT);
    acb_mat_clear(P);
    acb_mat_clear(R);
}

static void
bbt_bsplit(bbt_node * R, const _acb_hypgeom_bbt_rec * rec, slong a, slong b)
{
    if (b - a == 1)
    {
        bbt_leaf(R, a, rec);
    }
    else
    {
        bbt_node N2;
        slong m = a + (b - a) / 2;
        bbt_node_init(&N2, rec->d);
        bbt_bsplit(R, rec, a, m);
        bbt_bsplit(&N2, rec, m, b);
        bbt_combine(R, &N2, rec->d);
        bbt_node_clear(&N2);
    }
}

static slong
bbt_node_bits(const bbt_node * N)
{
    slong b = arb_bits(N->q), i, j;

    for (i = 0; i < acb_mat_nrows(N->T); i++)
        for (j = 0; j < acb_mat_ncols(N->T); j++)
            b = FLINT_MAX(b, acb_bits(acb_mat_entry(N->T, i, j)));
    return b;
}

void
_acb_hypgeom_bbt_sum(acb_ptr X, acb_t S0, acb_t S1, const _acb_hypgeom_bbt_rec * R,
    slong N, slong prec)
{
    slong d = R->d, l, len, i, lb;
    acb_ptr Y;
    acb_t s0, s1;
    arb_t Q;
    bbt_node C;

    Y = _acb_vec_init(d);
    acb_init(s0); acb_init(s1);
    arb_init(Q);
    bbt_node_init(&C, d);

    acb_zero(S0);
    acb_zero(S1);
    arb_one(Q);

    if (N > 0)
    {
        bbt_leaf(&C, N / 2, R);
        lb = FLINT_MAX(bbt_node_bits(&C), 1);
    }
    else
        lb = 1;

    for (l = 0; l < N; l += len)
    {
        len = FLINT_MAX((prec / 2 + 64) / lb, 8);
        len = FLINT_MIN(len, N - l);
        bbt_bsplit(&C, R, l, l + len);

        /* (X, S) = (T X, q S + r X) */
        acb_mul_arb(s0, S0, C.q, prec);
        acb_dot(s0, s0, 0, acb_mat_entry(C.r, 0, 0), 1, X, 1, d, prec);
        acb_mul_arb(s1, S1, C.q, prec);
        acb_dot(s1, s1, 0, acb_mat_entry(C.r, 1, 0), 1, X, 1, d, prec);
        for (i = 0; i < d; i++)
            acb_dot(Y + i, NULL, 0, acb_mat_entry(C.T, i, 0), 1, X, 1, d, prec);
        acb_swap(S0, s0);
        acb_swap(S1, s1);
        _acb_vec_swap(X, Y, d);
        arb_mul(Q, Q, C.q, prec);
    }

    acb_div_arb(S0, S0, Q, prec);
    acb_div_arb(S1, S1, Q, prec);
    for (i = 0; i < d; i++)
        acb_div_arb(X + i, X + i, Q, prec);

    _acb_vec_clear(Y, d);
    acb_clear(s0); acb_clear(s1);
    arb_clear(Q);
    bbt_node_clear(&C);
}

/*
    The same with the parameters of the recurrence as series in e:
    c_i(n) and den(n) of length m, the state of d series of length m,
    X[i m + k] the coefficient of e^k of the i-th entry.  The products of
    the nodes are products of matrices of polynomials in e, truncated at
    e^m (exact), and the final division by the product of the den(n) is
    a division of series (den(n) with nonzero constant term).
*/

typedef struct
{
    acb_ptr T;       /* d x d x m */
    acb_ptr r;       /* 2 x d x m */
    acb_ptr q;       /* m */
}
bbtj_node;

static void
bbtj_node_init(bbtj_node * N, slong d, slong m)
{
    N->T = _acb_vec_init(d * d * m);
    N->r = _acb_vec_init(2 * d * m);
    N->q = _acb_vec_init(m);
}

static void
bbtj_node_clear(bbtj_node * N, slong d, slong m)
{
    _acb_vec_clear(N->T, d * d * m);
    _acb_vec_clear(N->r, 2 * d * m);
    _acb_vec_clear(N->q, m);
}

/* res += a b mod e^m, exact */
static void
bbtj_addmul(acb_ptr res, acb_srcptr a, acb_srcptr b, slong m)
{
    slong i, j;
    for (i = 0; i < m; i++)
    {
        if (acb_is_zero(a + i))
            continue;
        for (j = 0; i + j < m; j++)
            if (!acb_is_zero(b + j))
                acb_addmul(res + i + j, a + i, b + j, ARF_PREC_EXACT);
    }
}

static void
bbtj_leaf(bbtj_node * N, slong n, const _acb_hypgeom_bbt_rec_jet * R)
{
    slong i, j, d = R->d, m = R->m;
    acb_ptr c = _acb_vec_init(d * m);
    acb_ptr den = _acb_vec_init(m);

    R->leaf(c, den, n, R->param);

    _acb_vec_zero(N->T, d * d * m);
    for (j = 0; j < d; j++)
        _acb_vec_set(N->T + j * m, c + j * m, m);
    for (i = 1; i < d; i++)
        _acb_vec_set(N->T + (i * d + i - 1) * m, den, m);
    _acb_vec_zero(N->r, 2 * d * m);
    _acb_vec_set(N->r + (d - 1) * m, den, m);
    _acb_vec_scalar_mul_si(N->r + (d + d - 1) * m, den, m, n, ARF_PREC_EXACT);
    _acb_vec_swap(N->q, den, m);

    _acb_vec_clear(c, d * m);
    _acb_vec_clear(den, m);
}

/* N1 = N2 after N1: T = T2 T1, r = q2 r1 + r2 T1, q = q1 q2 */
static void
bbtj_combine(bbtj_node * N1, const bbtj_node * N2, slong d, slong m)
{
    acb_ptr P, R, Q;
    slong i, j, l;

    P = _acb_vec_init(d * d * m);
    R = _acb_vec_init(2 * d * m);
    Q = _acb_vec_init(m);

    for (i = 0; i < d; i++)
        for (j = 0; j < d; j++)
            for (l = 0; l < d; l++)
                bbtj_addmul(P + (i * d + j) * m, N2->T + (i * d + l) * m, N1->T + (l * d + j) * m, m);
    for (i = 0; i < 2; i++)
        for (j = 0; j < d; j++)
        {
            acb_ptr s = R + (i * d + j) * m;
            bbtj_addmul(s, N2->q, N1->r + (i * d + j) * m, m);
            for (l = 0; l < d; l++)
                bbtj_addmul(s, N2->r + (i * d + l) * m, N1->T + (l * d + j) * m, m);
        }
    bbtj_addmul(Q, N1->q, N2->q, m);

    _acb_vec_swap(N1->T, P, d * d * m);
    _acb_vec_swap(N1->r, R, 2 * d * m);
    _acb_vec_swap(N1->q, Q, m);

    _acb_vec_clear(P, d * d * m);
    _acb_vec_clear(R, 2 * d * m);
    _acb_vec_clear(Q, m);
}

static void
bbtj_bsplit(bbtj_node * R, const _acb_hypgeom_bbt_rec_jet * rec, slong a, slong b)
{
    if (b - a == 1)
    {
        bbtj_leaf(R, a, rec);
    }
    else
    {
        bbtj_node N2;
        slong mid = a + (b - a) / 2;
        bbtj_node_init(&N2, rec->d, rec->m);
        bbtj_bsplit(R, rec, a, mid);
        bbtj_bsplit(&N2, rec, mid, b);
        bbtj_combine(R, &N2, rec->d, rec->m);
        bbtj_node_clear(&N2, rec->d, rec->m);
    }
}

void
_acb_hypgeom_bbt_sum_jet(acb_ptr X, acb_ptr S0, acb_ptr S1,
    const _acb_hypgeom_bbt_rec_jet * R, slong N, slong prec)
{
    slong d = R->d, m = R->m, l, len, i, j, lb;
    acb_ptr Y, s0, s1, u, Q;
    bbtj_node C;

    Y = _acb_vec_init(d * m);
    s0 = _acb_vec_init(m);
    s1 = _acb_vec_init(m);
    u = _acb_vec_init(m);
    Q = _acb_vec_init(m);
    bbtj_node_init(&C, d, m);

    _acb_vec_zero(S0, m);
    _acb_vec_zero(S1, m);
    acb_one(Q);

    if (N > 0)
    {
        bbtj_leaf(&C, N / 2, R);
        lb = 1;
        for (i = 0; i < m; i++)
            lb = FLINT_MAX(lb, acb_bits(C.q + i));
        for (i = 0; i < d * d * m; i++)
            lb = FLINT_MAX(lb, acb_bits(C.T + i));
    }
    else
        lb = 1;

    for (l = 0; l < N; l += len)
    {
        len = FLINT_MAX((prec / 2 + 64) / lb, 8);
        len = FLINT_MIN(len, N - l);
        bbtj_bsplit(&C, R, l, l + len);

        /* (X, S) = (T X, q S + r X) */
        _acb_poly_mullow(s0, C.q, m, S0, m, m, prec);
        _acb_poly_mullow(s1, C.q, m, S1, m, m, prec);
        for (j = 0; j < d; j++)
        {
            _acb_poly_mullow(u, C.r + j * m, m, X + j * m, m, m, prec);
            _acb_vec_add(s0, s0, u, m, prec);
            _acb_poly_mullow(u, C.r + (d + j) * m, m, X + j * m, m, m, prec);
            _acb_vec_add(s1, s1, u, m, prec);
        }
        _acb_vec_zero(Y, d * m);
        for (i = 0; i < d; i++)
            for (j = 0; j < d; j++)
            {
                _acb_poly_mullow(u, C.T + (i * d + j) * m, m, X + j * m, m, m, prec);
                _acb_vec_add(Y + i * m, Y + i * m, u, m, prec);
            }
        _acb_vec_swap(S0, s0, m);
        _acb_vec_swap(S1, s1, m);
        _acb_vec_swap(X, Y, d * m);
        _acb_poly_mullow(u, Q, m, C.q, m, m, prec);
        _acb_vec_swap(Q, u, m);
    }

    /* divide by Q */
    _acb_poly_inv_series(u, Q, m, m, prec);
    _acb_poly_mullow(s0, S0, m, u, m, m, prec);
    _acb_vec_swap(S0, s0, m);
    _acb_poly_mullow(s0, S1, m, u, m, m, prec);
    _acb_vec_swap(S1, s0, m);
    for (i = 0; i < d; i++)
    {
        _acb_poly_mullow(s0, X + i * m, m, u, m, m, prec);
        _acb_vec_swap(X + i * m, s0, m);
    }

    _acb_vec_clear(Y, d * m);
    _acb_vec_clear(s0, m);
    _acb_vec_clear(s1, m);
    _acb_vec_clear(u, m);
    _acb_vec_clear(Q, m);
    bbtj_node_clear(&C, d, m);
}

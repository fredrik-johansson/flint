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

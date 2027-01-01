/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpz.h"
#include "fmpq.h"
#include "fmpzi.h"
#include "acb.h"
#include "acb_poly.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb_hypgeom/impl.h"

/*
    Gamma(s + e) as a power series in e, for a Gaussian rational
    s = (a + bi) / q of small height, by the incomplete gamma split of
    _acb_hypgeom_gamma_bsgs_mid (see there for the error bounds),

        Gamma(z) = N^z e^-N [ 1F1(1; 1+z; N) / z + 2F0(1, 1-z; ; -1/N) / N ],

    at z = s - k + e with Re(s - k) in [1, 2), with both series summed by
    binary splitting over Z[i][e] (exact leaves, products in ball
    arithmetic at the working precision, truncated to the length of the
    jet): quasi-linear in the precision, where the Stirling series costs
    about p^2 and the baby-step giant-step algorithm p^1.5 for general z.
    The coefficients of the jets: the truncation bounds of the two series
    hold for |e| <= 1/2 (Re(z) >= 1/2), and divided by 2^-j for the j-th
    coefficient (Cauchy).
*/

/* p_j / r_j with p_j = p0 + p1 j + pe e, r_j = r0 + r1 j + re e (Gaussian
   integers p0, r0; integers p1, r1, pe, re); the series
   sum_(k<n) prod_(j<k) p_j / r_j by binary splitting: for [a, b),
   P = prod p_j, Q = prod r_j, T / Q = sum_(a<=k<b) prod_(a<=j<=k) p_j / r_j,
   with T(a, b) = T(a, m) Q(m, b) + P(a, m) T(m, b) */
typedef struct
{
    const fmpzi_struct * p0;
    const fmpzi_struct * r0;
    const fmpz * p1;
    const fmpz * r1;
    const fmpz * pe;
    const fmpz * re;
    slong len;
    slong leaves;
}
gq_rec_struct;

static void
gq_linear(acb_ptr v, const fmpzi_t c0, const fmpz_t c1, const fmpz_t ce, slong j, slong len)
{
    fmpz_t t;
    fmpz_init(t);
    _acb_vec_zero(v, len);
    fmpz_mul_si(t, c1, j);
    fmpz_add(t, t, fmpzi_realref(c0));
    arb_set_fmpz(acb_realref(v), t);
    arb_set_fmpz(acb_imagref(v), fmpzi_imagref(c0));
    if (len > 1)
        acb_set_fmpz(v + 1, ce);
    fmpz_clear(t);
}

/* exact binary splitting over Z[i][e] / (e^len) below the ball levels */

static void
gq_ex_linear(fmpzi_struct * v, const fmpzi_t c0, const fmpz_t c1, const fmpz_t ce, slong j, slong len)
{
    slong i;
    for (i = 0; i < len; i++)
        fmpzi_zero(v + i);
    fmpz_mul_si(fmpzi_realref(v), c1, j);
    fmpz_add(fmpzi_realref(v), fmpzi_realref(v), fmpzi_realref(c0));
    fmpz_set(fmpzi_imagref(v), fmpzi_imagref(c0));
    if (len > 1)
        fmpz_set(fmpzi_realref(v + 1), ce);
}

static slong
gq_ex_length(const fmpzi_struct * A, slong len)
{
    while (len > 0 && fmpzi_is_zero(A + len - 1))
        len--;
    return len;
}

/* res = A B mod e^len (res not aliased with A, B) */
static void
gq_ex_mullow(fmpzi_struct * res, const fmpzi_struct * A, const fmpzi_struct * B, slong len)
{
    slong i, la, lb, n;

    if (len == 1)
    {
        fmpzi_mul(res, A, B);
        return;
    }

    la = gq_ex_length(A, len);
    lb = gq_ex_length(B, len);

    if (la == 0 || lb == 0)
    {
        for (i = 0; i < len; i++)
            fmpzi_zero(res + i);
        return;
    }

    n = FLINT_MIN(len, la + lb - 1);
    _fmpzi_poly_mulmid(res, A, la, B, lb, 0, n);
    for (i = n; i < len; i++)
        fmpzi_zero(res + i);
}

static int
gq_ex_is_const(const fmpz_t c1, const fmpz_t ce)
{
    return fmpz_is_zero(c1) && fmpz_is_zero(ce);
}

/* for [a, b): P (unless constant numerators: then implicit, p0^(b-a)),
   Q (unless constant denominators), T, as in gq_bsplit */
static void
gq_ex_bsplit(fmpzi_struct * P, fmpzi_struct * Q, fmpzi_struct * T,
    const gq_rec_struct * R, slong a, slong b, int needP)
{
    slong len = R->len, i;
    int pc = gq_ex_is_const(R->p1, R->pe), rc = gq_ex_is_const(R->r1, R->re);

    if (b - a == 1)
    {
        gq_ex_linear(T, R->p0, R->p1, R->pe, a, len);
        if (!pc)
            for (i = 0; i < len; i++)
                fmpzi_set(P + i, T + i);
        if (!rc)
            gq_ex_linear(Q, R->r0, R->r1, R->re, a, len);
    }
    else
    {
        fmpzi_struct * P2, * Q2, * T2, * U;
        slong m = a + (b - a) / 2;
        fmpzi_t c;

        P2 = flint_malloc(4 * len * sizeof(fmpzi_struct));
        Q2 = P2 + len;
        T2 = Q2 + len;
        U = T2 + len;
        for (i = 0; i < 4 * len; i++)
            fmpzi_init(P2 + i);
        fmpzi_init(c);

        gq_ex_bsplit(P, Q, T, R, a, m, 1);
        gq_ex_bsplit(P2, Q2, T2, R, m, b, needP);

        /* T = T Q2 + P T2 */
        if (rc)
        {
            fmpzi_pow_ui(c, R->r0, b - m);
            for (i = 0; i < len; i++)
                fmpzi_mul(T + i, T + i, c);
        }
        else
        {
            gq_ex_mullow(U, T, Q2, len);
            for (i = 0; i < len; i++)
                fmpzi_swap(T + i, U + i);
        }

        if (pc)
        {
            fmpzi_pow_ui(c, R->p0, m - a);
            for (i = 0; i < len; i++)
            {
                fmpzi_mul(U + i, T2 + i, c);
                fmpzi_add(T + i, T + i, U + i);
            }
        }
        else
        {
            gq_ex_mullow(U, P, T2, len);
            for (i = 0; i < len; i++)
                fmpzi_add(T + i, T + i, U + i);
        }

        if (!rc)
        {
            gq_ex_mullow(U, Q, Q2, len);
            for (i = 0; i < len; i++)
                fmpzi_swap(Q + i, U + i);
        }

        if (needP && !pc)
        {
            gq_ex_mullow(U, P, P2, len);
            for (i = 0; i < len; i++)
                fmpzi_swap(P + i, U + i);
        }

        for (i = 0; i < 4 * len; i++)
            fmpzi_clear(P2 + i);
        flint_free(P2);
        fmpzi_clear(c);
    }
}

static void
gq_ex_set_acb(acb_ptr res, const fmpzi_struct * v, slong len)
{
    slong i;
    for (i = 0; i < len; i++)
    {
        arb_set_fmpz(acb_realref(res + i), fmpzi_realref(v + i));
        arb_set_fmpz(acb_imagref(res + i), fmpzi_imagref(v + i));
    }
}

/* the number of terms below which the exact products have at most about
   the working precision in bits */
static slong
gq_ex_leaves(const gq_rec_struct * R, slong n, slong prec)
{
    slong bpt;
    bpt = FLINT_MAX(fmpzi_bits(R->p0), fmpzi_bits(R->r0))
        + FLINT_MAX(fmpz_bits(R->p1), fmpz_bits(R->r1)) + FLINT_BIT_COUNT(n) + 2;
    return FLINT_MAX(1, prec / (2 * bpt));
}

static void
gq_bsplit(acb_ptr P, acb_ptr Q, acb_ptr T, const gq_rec_struct * R,
    slong a, slong b, int needP, slong prec)
{
    slong len = R->len;

    if (b - a <= R->leaves)
    {
        /* exact below */
        fmpzi_struct * V;
        slong i;
        int pc = gq_ex_is_const(R->p1, R->pe), rc = gq_ex_is_const(R->r1, R->re);

        V = flint_malloc(3 * len * sizeof(fmpzi_struct));
        for (i = 0; i < 3 * len; i++)
            fmpzi_init(V + i);

        gq_ex_bsplit(V, V + len, V + 2 * len, R, a, b, needP);

        gq_ex_set_acb(T, V + 2 * len, len);
        if (pc)
        {
            fmpzi_pow_ui(V, R->p0, b - a);
            for (i = 1; i < len; i++)
                fmpzi_zero(V + i);
        }
        if (rc)
        {
            fmpzi_pow_ui(V + len, R->r0, b - a);
            for (i = 1; i < len; i++)
                fmpzi_zero(V + len + i);
        }
        gq_ex_set_acb(Q, V + len, len);
        if (needP || pc)
            gq_ex_set_acb(P, V, len);

        for (i = 0; i < 3 * len; i++)
            fmpzi_clear(V + i);
        flint_free(V);
    }
    else
    {
        acb_ptr P2, Q2, T2, U;
        slong m = a + (b - a) / 2;

        P2 = _acb_vec_init(len);
        Q2 = _acb_vec_init(len);
        T2 = _acb_vec_init(len);
        U = _acb_vec_init(len);

        gq_bsplit(P, Q, T, R, a, m, 1, prec);
        gq_bsplit(P2, Q2, T2, R, m, b, needP, prec);

        /* T = T Q2 + P T2 */
        _acb_poly_mullow(U, T, len, Q2, len, len, prec);
        _acb_poly_mullow(T, P, len, T2, len, len, prec);
        _acb_vec_add(T, T, U, len, prec);

        _acb_poly_mullow(U, Q, len, Q2, len, len, prec);
        _acb_vec_swap(Q, U, len);

        if (needP)
        {
            _acb_poly_mullow(U, P, len, P2, len, len, prec);
            _acb_vec_swap(P, U, len);
        }

        _acb_vec_clear(P2, len);
        _acb_vec_clear(Q2, len);
        _acb_vec_clear(T2, len);
        _acb_vec_clear(U, len);
    }
}

/* res = sum_(k<n) prod_(j<k) p_j / r_j (n >= 1) */
static void
gq_sum(acb_ptr res, const gq_rec_struct * R, slong n, slong prec)
{
    slong len = R->len;

    if (n <= 1)
    {
        _acb_vec_zero(res, len);
        acb_one(res);
    }
    else
    {
        acb_ptr P, Q, T;

        gq_rec_struct R2 = *R;

        P = _acb_vec_init(len);
        Q = _acb_vec_init(len);
        T = _acb_vec_init(len);

        R2.leaves = gq_ex_leaves(R, n, prec);
        gq_bsplit(P, Q, T, &R2, 0, n - 1, 0, prec);
        _acb_poly_div_series(res, T, len, Q, len, len, prec);
        acb_add_ui(res, res, 1, prec);

        _acb_vec_clear(P, len);
        _acb_vec_clear(Q, len);
        _acb_vec_clear(T, len);
    }
}

/* the rising factorial (c0 + c1 j + ce e)_{j<m} = prod_(j<m) (c0 + c1 j + ce e)
   by binary splitting */
static void
gq_prod(acb_ptr res, const fmpzi_t c0, const fmpz_t c1, const fmpz_t ce,
    slong a, slong b, slong len, slong prec)
{
    if (b - a == 1)
    {
        gq_linear(res, c0, c1, ce, a, len);
    }
    else
    {
        acb_ptr L, U;
        slong m = a + (b - a) / 2;
        L = _acb_vec_init(len);
        U = _acb_vec_init(len);
        gq_prod(L, c0, c1, ce, a, m, len, prec);
        gq_prod(U, c0, c1, ce, m, b, len, prec);
        _acb_poly_mullow(res, L, len, U, len, len, prec);
        _acb_vec_clear(L, len);
        _acb_vec_clear(U, len);
    }
}

/* largest supported |Re(s)|, |Im(s)| for precision prec */
#define GQ_MAX_SIZE(prec) ((double) (prec) * 4.0 + 10.0)

int
_acb_hypgeom_gamma_fmpqi_jet(acb_ptr res, const fmpqi_t s, slong len, slong prec)
{
    const fmpzi_struct * a = fmpqi_numref(s);
    const fmpz * q = fmpqi_denref(s);
    slong wp, wp2, Nl, n, n2, g1, w1, g2, w2, k, j;
    double alpha, sr, si;
    fmpz_t N, x, t, c1, ce, m1;
    fmpzi_t A, c0;
    gq_rec_struct R;
    acb_ptr S1, S2, Z, U, E;
    acb_t z, lN;
    mag_t err, err2, b2, tm;
    int ok = 1;

    if (len < 1)
        return 1;

    if (fmpz_sgn(q) <= 0)
        return 0;

    sr = fmpz_get_d(fmpzi_realref(a)) / fmpz_get_d(q);
    si = fmpz_get_d(fmpzi_imagref(a)) / fmpz_get_d(q);
    if (!(fabs(sr) <= GQ_MAX_SIZE(prec) && fabs(si) <= GQ_MAX_SIZE(prec)))
        return 0;

    /* the poles: s a nonpositive integer */
    if (fmpz_is_zero(fmpzi_imagref(a)) && fmpz_divisible(fmpzi_realref(a), q)
        && fmpz_sgn(fmpzi_realref(a)) <= 0)
        return 0;

    fmpz_init(N); fmpz_init(x); fmpz_init(t); fmpz_init(c1); fmpz_init(ce); fmpz_init(m1);
    fmpzi_init(A); fmpzi_init(c0);
    acb_init(z); acb_init(lN);
    mag_init(err); mag_init(err2); mag_init(b2); mag_init(tm);

    S1 = _acb_vec_init(len);
    S2 = _acb_vec_init(len);
    Z = _acb_vec_init(len);
    U = _acb_vec_init(len);
    E = _acb_vec_init(len);

    /* s = z + k with Re(z) in [1, 2): A = q z = a - k q */
    fmpz_fdiv_q(t, fmpzi_realref(a), q);
    k = fmpz_get_si(t) - 1;
    fmpz_mul_si(t, q, k);
    fmpz_sub(fmpzi_realref(A), fmpzi_realref(a), t);
    fmpz_set(fmpzi_imagref(A), fmpzi_imagref(a));

    /* the cancellation e^(pi |Im(z)|) of the split, the jet coefficients
       (up to 2^j larger bounds), the rising factorial */
    wp = prec + 30 + (slong) (4.54 * fabs(si)) + len + 2 * FLINT_BIT_COUNT(FLINT_ABS(k));

    _arb_hypgeom_gamma_bsgs_params(&Nl, &g1, &w1, &g2, &w2, wp);
    alpha = Nl / (0.69314718055994530942 * wp);
    n = g1 * w1;
    wp2 = FLINT_MAX(wp * (1 - alpha), 30) + len;
    n2 = 2 + g2 * w2;
    fmpz_set_si(N, Nl);

    /* 1F1(1; 1+z; N) = sum_k N^k / (1+z)_k = sum_k prod_(j<k) q N / (A + q (1 + j) + q e) */
    fmpz_mul(x, q, N);
    fmpzi_zero(c0);
    fmpz_add(fmpzi_realref(c0), fmpzi_realref(A), q);
    fmpz_set(fmpzi_imagref(c0), fmpzi_imagref(A));
    {
        fmpzi_t px;
        fmpz_t zero;
        fmpzi_init(px);
        fmpz_init(zero);
        fmpz_set(fmpzi_realref(px), x);
        R.p0 = px; R.p1 = zero; R.pe = zero;
        R.r0 = c0; R.r1 = q; R.re = q;
        R.len = len;
        gq_sum(S1, &R, n, wp);
        fmpzi_clear(px);
        fmpz_clear(zero);
    }

    /* error: N^n / n! (1 + N/n + ...), for all |e| <= 1/2 */
    mag_set_fmpz(err, N);
    mag_pow_ui(err, err, n);
    mag_rfac_ui(err2, n);
    mag_mul(err, err, err2);
    mag_set_fmpz(err2, N);
    mag_div_ui(err2, err2, n);
    mag_geom_series(err2, err2, 0);
    mag_mul(err, err, err2);
    for (j = 0; j < len; j++)
    {
        acb_add_error_mag(S1 + j, err);
        mag_mul_2exp_si(err, err, 1);
    }

    /* z + e = (A + q e) / q; S1 / (z + e) */
    _acb_vec_zero(Z, len);
    arb_set_fmpz(acb_realref(Z), fmpzi_realref(A));
    arb_set_fmpz(acb_imagref(Z), fmpzi_imagref(A));
    acb_div_fmpz(Z, Z, q, wp);
    acb_set(z, Z);
    if (len > 1)
        acb_one(Z + 1);
    _acb_poly_div_series(U, S1, len, Z, FLINT_MIN(len, 2), len, wp);
    _acb_vec_swap(S1, U, len);

    /* 2F0(1, 1-z; ; -1/N) = sum_k prod_(j<k) (q (1 + j) - A - q e) / (-q N) */
    fmpz_neg(fmpzi_realref(c0), fmpzi_realref(A));
    fmpz_add(fmpzi_realref(c0), fmpzi_realref(c0), q);
    fmpz_neg(fmpzi_imagref(c0), fmpzi_imagref(A));
    fmpz_neg(ce, q);
    {
        fmpzi_t rx;
        fmpz_t zero;
        fmpzi_init(rx);
        fmpz_init(zero);
        fmpz_neg(fmpzi_realref(rx), x);
        R.p0 = c0; R.p1 = q; R.pe = ce;
        R.r0 = rx; R.r1 = zero; R.re = zero;
        R.len = len;
        gq_sum(S2, &R, n2, wp2);
        fmpzi_clear(rx);
        fmpz_clear(zero);
    }

    /* error: prod_(j<n2) |1 - z - e + j| / N^n2 <= prod (|1 - z + j| + 1/2)
       / N^n2, where |1 - z + j| <= sqrt(j^2 + Im(z)^2) for j >= 1 (as
       1 <= Re(z) < 2) and <= sqrt(1 + Im(z)^2) for j = 0 */
    arb_get_mag(b2, acb_imagref(z));
    mag_mul(b2, b2, b2);
    mag_one(err);
    for (j = 0; j < n2; j++)
    {
        mag_set_ui(tm, FLINT_MAX(j, 1));
        mag_mul(tm, tm, tm);
        mag_add(tm, tm, b2);
        mag_sqrt(tm, tm);
        if (len > 1)
        {
            mag_one(err2);
            mag_mul_2exp_si(err2, err2, -1);
            mag_add(tm, tm, err2);
        }
        mag_mul(err, err, tm);
    }
    mag_set_fmpz_lower(err2, N);
    mag_pow_ui_lower(err2, err2, n2);
    mag_div(err, err, err2);
    for (j = 0; j < len; j++)
    {
        acb_add_error_mag(S2 + j, err);
        mag_mul_2exp_si(err, err, 1);
    }
    _acb_vec_scalar_div_fmpz(S2, S2, len, N, wp2);

    /* N^(z + e) e^-N (S1 + S2) */
    _acb_vec_add(S1, S1, S2, len, wp);
    arb_log_ui(acb_realref(lN), Nl, wp);
    acb_mul(E, lN, z, wp);
    acb_sub_fmpz(E, E, N, wp);
    acb_exp(E, E, wp);
    for (j = 1; j < len; j++)
    {
        acb_mul(E + j, E + j - 1, lN, wp);
        acb_div_ui(E + j, E + j, j, wp);
    }
    _acb_poly_mullow(U, S1, len, E, len, len, wp);

    /* Gamma(s + e) = Gamma(z + e) (z + e)_k, or Gamma(z + e) / (s + e)_(-k) */
    if (k > 0)
    {
        gq_prod(E, A, q, q, 0, k, len, wp);
        fmpz_pow_ui(t, q, k);
        _acb_vec_scalar_div_fmpz(E, E, len, t, wp);
        _acb_poly_mullow(res, U, len, E, len, len, prec);
    }
    else if (k < 0)
    {
        gq_prod(E, a, q, q, 0, -k, len, wp);
        fmpz_pow_ui(t, q, -k);
        _acb_vec_scalar_div_fmpz(E, E, len, t, wp);
        if (acb_contains_zero(E))
            ok = 0;
        else
            _acb_poly_div_series(res, U, len, E, len, len, prec);
    }
    else
    {
        _acb_vec_set_round(res, U, len, prec);
    }

    if (ok)
        ok = _acb_vec_is_finite(res, len);

    _acb_vec_clear(S1, len);
    _acb_vec_clear(S2, len);
    _acb_vec_clear(Z, len);
    _acb_vec_clear(U, len);
    _acb_vec_clear(E, len);
    fmpz_clear(N); fmpz_clear(x); fmpz_clear(t); fmpz_clear(c1); fmpz_clear(ce); fmpz_clear(m1);
    fmpzi_clear(A); fmpzi_clear(c0);
    acb_clear(z); acb_clear(lN);
    mag_clear(err); mag_clear(err2); mag_clear(b2); mag_clear(tm);

    return ok;
}

/* Where the binary splitting is used by the public functions and by the
   dispatch for exact input: from 6000 bits for values and 8000 for jets,
   for |Re(s)| <= 2 prec and |Im(s)| <= prec / 5 (it costs 4.54 |Im(s)|
   more bits), and heights up to prec / 32 bits.  Measured against the
   Stirling series with the Bernoulli numbers cached (Gamma(2/7 + i/7)):
   0.15x at 1000 bits, 1.3x at 6000, 1.9x at 10^4, 4x at 30000, 8x at 10^5;
   jets of length 3: 1.0x at 6000, 1.5x at 10^4, 3x at 30000;
   Gamma(1/7 + 8000i) at 30000 bits 1.0x; Gamma(10^5 + i/7) 0.66x at 30000
   bits, 3.7x at 10^5.  For long jets the Stirling series wins (its cost
   grows more slowly with the length): measured break-even lengths about
   250 at 10^4 bits and 1000 at 30000 bits; 3.7x at length 512 at 10^5
   bits.  The jets are used up to length prec / 32. */
#define ACB_GAMMA_FMPQI_PREC 6000
#define ACB_GAMMA_FMPQI_JET_PREC 8000

/* The saddle-point series (gamma_fmpqi_saddle.c) for |Re(s)| >= 20 prec,
   |Im(s)| <= |Re(s)| / 2 (|Re(s)| from 600000 bits), heights up to
   prec / 2400 bits (as in the real case), from 250000 bits for values;
   measured against the Stirling series with the Bernoulli numbers and
   constants cached (s ~ n prec + 3i): at 2 10^5 bits 0.81x (n = 20),
   0.92x (30), 1.0x (50); at 3 10^5 bits 1.17x (20), 1.30x (30), 1.45x
   (50), and 1.26x, 1.18x, 0.65x for |Im(s)| = Re(s)/5, Re(s)/2, Re(s)
   (n = 50); at 6 10^5 bits 1.7x - 2.7x (n = 20 - 50), 1.48x for n = 20
   and |Im(s)| = Re(s)/2, 1.15x for n = 50 and |Im(s)| = Re(s).
   Its jets cost about 3, 7 and 40 times the value for lengths 2, 4 and 16
   (polynomial entries), against 2, 4 and 21 times for the Stirling series
   at 3 10^5 bits: 1.03x, 0.82x, 0.77x there (n = 50); at 6 10^5 bits
   1.95x and 1.6x for lengths 2 and 4. So jets of length 2 from 4 10^5
   bits, up to 4 from 6 10^5 bits. */
#define ACB_GAMMA_FMPQI_SADDLE_PREC 250000
#define ACB_GAMMA_FMPQI_SADDLE_JET2_PREC 400000
#define ACB_GAMMA_FMPQI_SADDLE_JET4_PREC 600000

static int
gq_saddle_use(const fmpqi_t s, slong len, slong prec)
{
    double sr, si;

    if (prec < ACB_GAMMA_FMPQI_SADDLE_PREC)
        return 0;
    if (len > 4 || (len > 2 && prec < ACB_GAMMA_FMPQI_SADDLE_JET4_PREC)
            || (len == 2 && prec < ACB_GAMMA_FMPQI_SADDLE_JET2_PREC))
        return 0;
    if ((slong) fmpzi_bits(fmpqi_numref(s)) > prec / 2400)
        return 0;
    sr = fmpz_get_d(fmpzi_realref(fmpqi_numref(s))) / fmpz_get_d(fmpqi_denref(s));
    si = fmpz_get_d(fmpzi_imagref(fmpqi_numref(s))) / fmpz_get_d(fmpqi_denref(s));
    return fabs(sr) >= 20.0 * prec
        && fabs(si) <= ((prec >= ACB_GAMMA_FMPQI_SADDLE_JET4_PREC) ? 1.0 : 0.5) * fabs(sr);
}

static int
gq_use(const fmpqi_t s, slong len, slong prec)
{
    const fmpzi_struct * a = fmpqi_numref(s);
    const fmpz * q = fmpqi_denref(s);
    slong h;
    double sr, si;

    if (prec < ((len == 1) ? ACB_GAMMA_FMPQI_PREC : ACB_GAMMA_FMPQI_JET_PREC))
        return 0;
    if (len > 1 && len > prec / 32)
        return 0;
    h = FLINT_MAX(fmpz_bits(q), fmpzi_bits(a));
    if (h > prec / 32)
        return 0;
    sr = fmpz_get_d(fmpzi_realref(a)) / fmpz_get_d(q);
    si = fmpz_get_d(fmpzi_imagref(a)) / fmpz_get_d(q);
    return fabs(sr) <= 2.0 * prec && fabs(si) <= 0.2 * prec;
}

/* the saddle-point series or the incomplete gamma split, where they apply
   (s with positive denominator) */
static int
gq_dispatch(acb_ptr res, const fmpqi_t s, slong len, slong prec)
{
    if (gq_saddle_use(s, len, prec) && _acb_hypgeom_gamma_fmpqi_saddle_jet(res, s, len, prec))
        return 1;
    if (gq_use(s, len, prec) && _acb_hypgeom_gamma_fmpqi_jet(res, s, len, prec))
        return 1;
    return 0;
}

int
_acb_hypgeom_gamma_exact_jet(acb_ptr res, const acb_t s, slong len, slong prec)
{
    fmpqi_t t;
    fmpz_t m;
    fmpz * a1, * a2, * q;
    slong e1, e2, e;
    int ok = 0;

    if (!acb_is_exact(s) || !acb_is_finite(s) || prec < ACB_GAMMA_FMPQI_PREC
        || arb_is_zero(acb_imagref(s)))
        return 0;

    /* (quick exclusion by the bits of the parts, and by their size, which
       also bounds the shifts below: numerator and denominator have at most
       about prec / 16 bits) */
    if (arb_bits(acb_realref(s)) > prec / 32 || arb_bits(acb_imagref(s)) > prec / 32)
        return 0;
    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(s)), prec / 32) >= 0 ||
        arf_cmpabs_2exp_si(arb_midref(acb_imagref(s)), prec / 32) >= 0)
        return 0;
    if ((!arb_is_zero(acb_realref(s)) && arf_cmpabs_2exp_si(arb_midref(acb_realref(s)), -prec / 32) < 0) ||
        arf_cmpabs_2exp_si(arb_midref(acb_imagref(s)), -prec / 32) < 0)
        return 0;

    fmpqi_init(t);
    fmpz_init(m);
    a1 = fmpzi_realref(fmpqi_numref(t));
    a2 = fmpzi_imagref(fmpqi_numref(t));
    q = fmpqi_denref(t);

    /* s = (a + bi) / 2^e */
    arf_get_fmpz_2exp(a1, m, arb_midref(acb_realref(s)));
    e1 = fmpz_get_si(m);
    arf_get_fmpz_2exp(a2, m, arb_midref(acb_imagref(s)));
    e2 = fmpz_get_si(m);
    if (arf_is_zero(arb_midref(acb_realref(s))))
        e1 = e2;
    e = FLINT_MIN(e1, e2);
    fmpz_mul_2exp(a1, a1, e1 - e);
    fmpz_mul_2exp(a2, a2, e2 - e);
    if (e >= 0)
    {
        fmpz_mul_2exp(a1, a1, e);
        fmpz_mul_2exp(a2, a2, e);
        fmpz_one(q);
    }
    else
    {
        fmpz_one(q);
        fmpz_mul_2exp(q, q, -e);
    }

    /* (a + bi) / 2^-e with a or b odd: canonical */
    ok = gq_dispatch(res, t, len, prec);

    fmpqi_clear(t);
    fmpz_clear(m);
    return ok;
}

void
acb_hypgeom_gamma_fmpqi_jet(acb_ptr res, const fmpqi_t s, slong len, slong prec)
{
    fmpqi_t t;

    if (len < 1)
        return;

    fmpqi_init(t);
    fmpqi_set(t, s);
    fmpqi_canonicalise(t);

    /* real s with denominator 1 or 2 (or 4, len <= 4), not a pole: the
       coefficients of log Gamma in closed form (_arb_hypgeom_gamma_fmpq_jet;
       Gamma(1/2 + e), len 3, at 16384 bits: 0.06 against 20 ms) */
    if (len >= 2 && fmpqi_is_real(t)
        && (fmpz_cmp_ui(fmpqi_denref(t), 2) <= 0 || (fmpz_equal_ui(fmpqi_denref(t), 4) && len <= 4))
        && !(fmpz_is_one(fmpqi_denref(t)) && fmpz_sgn(fmpzi_realref(fmpqi_numref(t))) <= 0))
    {
        fmpq_t x;
        arb_ptr r;
        slong k;

        fmpq_init(x);
        r = _arb_vec_init(len);
        fmpq_set_fmpz_frac(x, fmpzi_realref(fmpqi_numref(t)), fmpqi_denref(t));
        _arb_hypgeom_gamma_fmpq_jet(r, x, len, prec);
        for (k = 0; k < len; k++)
            acb_set_arb(res + k, r + k);
        _arb_vec_clear(r, len);
        fmpq_clear(x);
        fmpqi_clear(t);
        return;
    }

    if (!gq_dispatch(res, t, len, prec))
    {
        acb_struct h[2];
        slong wp = prec + 30 + FLINT_MAX(fmpz_bits(fmpqi_denref(t)), fmpzi_bits(fmpqi_numref(t)));

        acb_init(h);
        acb_init(h + 1);
        arb_set_fmpz(acb_realref(h), fmpzi_realref(fmpqi_numref(t)));
        arb_set_fmpz(acb_imagref(h), fmpzi_imagref(fmpqi_numref(t)));
        acb_div_fmpz(h, h, fmpqi_denref(t), wp);
        acb_one(h + 1);
        if (len == 1)
            acb_hypgeom_gamma(res, h, prec);
        else
            _acb_poly_gamma_series(res, h, 2, len, prec);
        acb_clear(h);
        acb_clear(h + 1);
    }

    fmpqi_clear(t);
}

void
acb_hypgeom_gamma_fmpqi(acb_t res, const fmpqi_t s, slong prec)
{
    if (fmpqi_is_real(s))
    {
        fmpq_t x;
        fmpq_init(x);
        fmpq_set_fmpz_frac(x, fmpzi_realref(fmpqi_numref(s)), fmpqi_denref(s));
        arb_hypgeom_gamma_fmpq(acb_realref(res), x, prec);
        arb_zero(acb_imagref(res));
        fmpq_clear(x);
        return;
    }

    acb_hypgeom_gamma_fmpqi_jet(res, s, 1, prec);
}

/* the incomplete gamma functions at s in Q(i): for real s and real z > 0,
   arb_hypgeom_gamma_upper_fmpq_jet / arb_hypgeom_gamma_lower_fmpq_jet
   (the real kernels with s as a rational); otherwise the general methods
   with s as a ball (exact where s is dyadic) */
static void
gamma_incomplete_fmpqi_jet(acb_ptr res, const fmpqi_t s, const acb_t z,
    slong s_len, slong z_len, int regularized, int upper, slong prec)
{
    slong k, n = s_len * z_len;

    if (s_len <= 0 || z_len <= 0)
        return;

    /* complex s, real z > 0: the pipeline with complex coefficients at the
       midpoint of z (gamma_upper_bb_cz.c), with the error from the
       radius of z bounded by sup |t^(a-1) e^(-t)| = sup t^(Re(a)-1) e^(-t);
       where the dispatch of gamma_incomplete.c would take it for exact s */
    if (upper && n == 1 && regularized == 0 && !fmpqi_is_real(s)
        && arb_is_zero(acb_imagref(z)) && arb_is_positive(acb_realref(z))
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 50) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), -50) > 0
        && mag_cmp_2exp_si(arb_radref(acb_realref(z)), arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(z))) - 2) <= 0
        && fmpzi_bits(fmpqi_numref(s)) <= ACB_HYPGEOM_GAMMA_BB_CBITS(prec)
        && fmpz_bits(fmpqi_denref(s)) <= ACB_HYPGEOM_GAMMA_BB_CBITS(prec))
    {
        double zd = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        double sd = hypot(fmpz_get_d(fmpzi_realref(fmpqi_numref(s))), fmpz_get_d(fmpzi_imagref(fmpqi_numref(s))))
            / fmpz_get_d(fmpqi_denref(s));

        slong zb = arf_bits(arb_midref(acb_realref(z)));

        if (_acb_hypgeom_gamma_upper_bb_fmpqi_pays(sd, zd, zb, prec))
        {
            fmpqi_t sc;
            arb_t zm, t, u;
            mag_t D;
            int ok;

            fmpqi_init(sc);
            arb_init(zm); arb_init(t); arb_init(u);
            mag_init(D);
            fmpqi_set(sc, s);
            fmpqi_canonicalise(sc);
            arb_get_mid_arb(zm, acb_realref(z));
            ok = _acb_hypgeom_gamma_upper_bb_fmpqi(res, sc, zm, prec);
            if (ok && !mag_is_zero(arb_radref(acb_realref(z))))
            {
                arb_set_fmpz(u, fmpzi_realref(fmpqi_numref(sc)));
                arb_div_fmpz(u, u, fmpqi_denref(sc), MAG_BITS + 30);
                arb_sub_ui(u, u, 1, MAG_BITS + 30);
                arb_pow(t, acb_realref(z), u, MAG_BITS + 30);
                arb_neg(u, acb_realref(z));
                arb_exp(u, u, MAG_BITS + 30);
                arb_mul(t, t, u, MAG_BITS + 30);
                arb_get_mag(D, t);
                mag_mul(D, D, arb_radref(acb_realref(z)));
                acb_add_error_mag(res, D);
            }
            fmpqi_clear(sc);
            arb_clear(zm); arb_clear(t); arb_clear(u);
            mag_clear(D);
            if (ok)
                return;
        }
    }

    if (fmpqi_is_real(s) && arb_is_zero(acb_imagref(z)) && arb_is_positive(acb_realref(z)) && n != 1)
    {
        fmpq_t x;
        arb_ptr r;

        fmpq_init(x);
        r = _arb_vec_init(n);
        fmpq_set_fmpz_frac(x, fmpzi_realref(fmpqi_numref(s)), fmpqi_denref(s));
        if (upper)
            arb_hypgeom_gamma_upper_fmpq_jet(r, x, acb_realref(z), s_len, z_len, regularized, prec);
        else
            arb_hypgeom_gamma_lower_fmpq_jet(r, x, acb_realref(z), s_len, z_len, regularized, prec);
        for (k = 0; k < n; k++)
            acb_set_arb(res + k, r + k);
        _arb_vec_clear(r, n);
        fmpq_clear(x);
    }
    else if (n == 1)
    {
        /* (the general methods with s as a ball, the bit-burst kernels with
           s as the rational, through the context) */
        acb_hypgeom_gamma_ctx_t ctx;
        acb_hypgeom_gamma_ctx_init_fmpqi(ctx, s);
        if (upper)
            acb_hypgeom_gamma_upper_ctx(res, ctx, z, regularized, prec);
        else
            acb_hypgeom_gamma_lower_ctx(res, ctx, z, regularized, prec);
        acb_hypgeom_gamma_ctx_clear(ctx);
    }
    else
    {
        acb_t sb;
        acb_init(sb);
        arb_set_fmpz(acb_realref(sb), fmpzi_realref(fmpqi_numref(s)));
        arb_set_fmpz(acb_imagref(sb), fmpzi_imagref(fmpqi_numref(s)));
        acb_div_fmpz(sb, sb, fmpqi_denref(s), prec + 64);
        if (upper)
            acb_hypgeom_gamma_upper_jet(res, sb, z, s_len, z_len, regularized, prec);
        else
            acb_hypgeom_gamma_lower_jet(res, sb, z, s_len, z_len, regularized, prec);
        acb_clear(sb);
    }
}

void
acb_hypgeom_gamma_upper_fmpqi_jet(acb_ptr res, const fmpqi_t s, const acb_t z,
    slong s_len, slong z_len, int regularized, slong prec)
{
    gamma_incomplete_fmpqi_jet(res, s, z, s_len, z_len, regularized, 1, prec);
}

void
acb_hypgeom_gamma_upper_fmpqi(acb_t res, const fmpqi_t s, const acb_t z, int regularized, slong prec)
{
    gamma_incomplete_fmpqi_jet(res, s, z, 1, 1, regularized, 1, prec);
}

void
acb_hypgeom_gamma_lower_fmpqi_jet(acb_ptr res, const fmpqi_t s, const acb_t z,
    slong s_len, slong z_len, int regularized, slong prec)
{
    gamma_incomplete_fmpqi_jet(res, s, z, s_len, z_len, regularized, 0, prec);
}

void
acb_hypgeom_gamma_lower_fmpqi(acb_t res, const fmpqi_t s, const acb_t z, int regularized, slong prec)
{
    gamma_incomplete_fmpqi_jet(res, s, z, 1, 1, regularized, 0, prec);
}

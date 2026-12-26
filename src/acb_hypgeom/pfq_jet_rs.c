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
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    The hypergeometric series

        S(e) = sum_(k>=0) t_k(e),  t_0 = 1,
        t_(k+1) = t_k w prod_i (a_i + k + alpha_i e) / prod_j (b_j + k + beta_j e),

    as a series in e truncated at e^m, for exact parameters of few bits
    (a_i, alpha_i, b_j, beta_j; the k! is one of the b_j) and w of any
    precision, by rectangular splitting: in a block of r terms from k_0,
    t_(k_0 + j) = t_(k_0) w^j e_j / D with the exact polynomials
    D = prod_(l<r) V(k_0 + l), e_j = prod_(l<j) U(k_0 + l)
    prod_(j<=l<r) V(k_0 + l) (U, V the products of the upper and the lower
    parameters), so that the inner sums sum_j e_j w^j cost products of
    short and long numbers only; the blocks are combined from the last,
    acc = (B + w^r E acc) / D, E = e_r, with the division by the short D
    by back substitution.

    The tail from k = n on is bounded in the norm |f| = sum_(k<m) |f_k| rho^k,
    which is submultiplicative on series truncated at e^m, with rho = 2^-e
    within half the distance to the poles in e of the factors
    1 / (b_j + k + beta_j e): |t_n| from the recurrence in ball arithmetic
    at low precision, and the ratios by |a_i + k + alpha_i e| <= A_i + k,
    A_i = |a_i| + |alpha_i| rho, and |1 / (b_j + k + beta_j e)| <=
    1 / (k + B_j), B_j = Re(b_j) - |beta_j| rho (k + B_j > 0), so that for
    k >= n (q > p, the i-th upper parameter with the i-th lower one) the
    ratio is at most
    R = |w| prod_(i<p) max(1, (A_i + n) / (n + B_i)) prod_(p<=j<q) 1 / (n + B_j),
    and the tail at most |t_n| / (1 - R) for R < 1, which bounds the
    coefficient of e^k by that divided by rho^k.
*/

/* res = prod_i (c_i + k + gamma_i e) mod e^m (exact) */
static void
pjr_param_poly(acb_ptr res, acb_srcptr c, acb_srcptr gam, slong np, slong k, slong m)
{
    acb_ptr t;
    acb_t x;
    slong i, j;

    _acb_vec_zero(res, m);
    acb_one(res);
    if (np == 0)
        return;

    t = _acb_vec_init(m);
    acb_init(x);
    for (i = 0; i < np; i++)
    {
        acb_add_si(x, c + i, k, ARF_PREC_EXACT);
        /* res = res (x + gamma_i e) */
        for (j = m - 1; j >= 0; j--)
        {
            acb_mul(t + j, res + j, x, ARF_PREC_EXACT);
            if (j > 0 && !acb_is_zero(gam + i))
                acb_addmul(t + j, res + j - 1, gam + i, ARF_PREC_EXACT);
        }
        _acb_vec_swap(res, t, m);
    }
    _acb_vec_clear(t, m);
    acb_clear(x);
}

/* res = a b mod e^m (exact; res not aliased) */
static void
pjr_mullow_exact(acb_ptr res, acb_srcptr a, acb_srcptr b, slong m)
{
    slong i, j;
    _acb_vec_zero(res, m);
    for (i = 0; i < m; i++)
    {
        if (acb_is_zero(a + i))
            continue;
        for (j = 0; i + j < m; j++)
            if (!acb_is_zero(b + j))
                acb_addmul(res + i + j, a + i, b + j, ARF_PREC_EXACT);
    }
}

/* q = N / D mod e^m, D exact (short), by back substitution */
static void
pjr_div_short(acb_ptr q, acb_srcptr N, acb_srcptr D, slong m, slong prec)
{
    acb_t s;
    slong k, j;
    acb_init(s);
    for (k = 0; k < m; k++)
    {
        acb_set(s, N + k);
        for (j = 1; j <= k; j++)
            if (!acb_is_zero(D + j))
                acb_submul(s, D + j, q + k - j, prec);
        acb_div(q + k, s, D, prec);
    }
    acb_clear(s);
}

/* the number of terms (in doubles, for the norms of the terms): until
   they fall 2^-(prec + 10) below the largest and the ratio below 1/2;
   0 if not found */
static slong
pjr_terms(acb_srcptr a, acb_srcptr alpha, slong p, acb_srcptr b, slong q, const acb_t w,
    double rho, slong prec)
{
    double lw, lt, lmax, ratio;
    slong k, i;
    mag_t t;

    mag_init(t);
    acb_get_mag(t, w);
    lw = mag_is_zero(t) ? -1e300 : mag_get_d_log2_approx(t) * 0.6931471805599453;
    mag_clear(t);

    lt = lmax = 0.0;
    for (k = 0; k < 100 * prec + 100000; k++)
    {
        double num = 0.0, den = 0.0;
        /* (|a_i + k| + |alpha_i|, the norm of the factor: where a_i + k
           vanishes, the coefficients of e^j, j >= 1, go on) */
        for (i = 0; i < p; i++)
            num += log(fmax(hypot(arf_get_d(arb_midref(acb_realref(a + i)), ARF_RND_NEAR) + k,
                arf_get_d(arb_midref(acb_imagref(a + i)), ARF_RND_NEAR))
                + rho * hypot(arf_get_d(arb_midref(acb_realref(alpha + i)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(alpha + i)), ARF_RND_NEAR)), 1e-300));
        for (i = 0; i < q; i++)
            den += log(fmax(hypot(arf_get_d(arb_midref(acb_realref(b + i)), ARF_RND_NEAR) + k,
                arf_get_d(arb_midref(acb_imagref(b + i)), ARF_RND_NEAR)), 1e-300));
        ratio = lw + num - den;
        if (k >= 2 && ratio < -0.6931471805599453 && lt < lmax - (prec + 10) * 0.6931471805599453)
            return k;
        lt += ratio;
        lmax = fmax(lmax, lt);
    }
    return 0;
}

/* the sum of the first n terms (any p, q), at the working precision
   prec; returns 0 if a block denominator vanishes */
int
_acb_hypgeom_pfq_jet_rs_sum(acb_ptr res, acb_srcptr a, acb_srcptr alpha, slong p,
    acb_srcptr b, acb_srcptr beta, slong q, const acb_t w, slong n, slong m, slong prec)
{
    acb_ptr W, U, V, Suf, Pre, ej, acc, B, Nm, tmp, t;
    slong r, nb, i, j, k, k0, len, wp = prec;
    int ok = 0;

    if (n <= 0)
    {
        _acb_vec_zero(res, m);
        return 1;
    }

    /* (r ~ 0.15 sqrt(n m): the products of the short e_j and the long
       powers of w dominate, and grow with r; measured, 0.125 to 0.25 near
       the best from 4000 to 10^5 bits) */
    r = (slong) (0.15 * sqrt((double) n * m)) + 2;
    r = FLINT_MAX(r, 2);
    r = FLINT_MIN(r, n);
    nb = (n + r - 1) / r;

    W = _acb_vec_init(r + 1);
    U = _acb_vec_init(m);
    V = _acb_vec_init(m);
    Suf = _acb_vec_init((r + 1) * m);
    Pre = _acb_vec_init(m);
    ej = _acb_vec_init(m);
    acc = _acb_vec_init(m);
    B = _acb_vec_init(m);
    Nm = _acb_vec_init(m);
    tmp = _acb_vec_init(m);
    t = _acb_vec_init(r * m);

    _acb_vec_set_powers(W, w, r + 1, wp);
    _acb_vec_zero(acc, m);

    for (i = nb - 1; i >= 0; i--)
    {
        k0 = i * r;
        len = FLINT_MIN(r, n - k0);

        /* Suf[l] = prod_(l<=j<len) V(k0 + j) (Suf[len] = 1) */
        _acb_vec_zero(Suf + len * m, m);
        acb_one(Suf + len * m);
        for (j = len - 1; j >= 0; j--)
        {
            pjr_param_poly(V, b, beta, q, k0 + j, m);
            pjr_mullow_exact(Suf + j * m, Suf + (j + 1) * m, V, m);
        }

        /* e_j = Pre_j Suf_j, Pre_j = prod_(l<j) U(k0 + l); t[j m + c] */
        _acb_vec_zero(Pre, m);
        acb_one(Pre);
        for (j = 0; j <= len; j++)
        {
            if (j < len)
                pjr_mullow_exact(t + j * m, Pre, Suf + j * m, m);
            else
                _acb_vec_set(ej, Pre, m);    /* E = e_len */
            if (j < len)
            {
                pjr_param_poly(U, a, alpha, p, k0 + j, m);
                pjr_mullow_exact(tmp, Pre, U, m);
                _acb_vec_swap(Pre, tmp, m);
            }
        }

        /* B_c = sum_j e_j[c] w^j */
        for (k = 0; k < m; k++)
            acb_dot(B + k, NULL, 0, t + k, m, W, 1, len, wp);

        /* acc = (B + w^len E acc) / D, D = Suf[0] */
        if (i != nb - 1)
        {
            _acb_poly_mullow(tmp, ej, m, acc, m, m, wp);
            _acb_vec_scalar_mul(tmp, tmp, m, W + len, wp);
            _acb_vec_add(Nm, B, tmp, m, wp);
        }
        else
            _acb_vec_swap(Nm, B, m);
        if (acb_contains_zero(Suf))
            goto cleanup;
        pjr_div_short(acc, Nm, Suf, m, wp);
    }

    for (j = 0; j < m; j++)
        acb_set(res + j, acc + j);
    ok = _acb_vec_is_finite(res, m);

cleanup:
    _acb_vec_clear(W, r + 1);
    _acb_vec_clear(U, m);
    _acb_vec_clear(V, m);
    _acb_vec_clear(Suf, (r + 1) * m);
    _acb_vec_clear(Pre, m);
    _acb_vec_clear(ej, m);
    _acb_vec_clear(acc, m);
    _acb_vec_clear(B, m);
    _acb_vec_clear(Nm, m);
    _acb_vec_clear(tmp, m);
    _acb_vec_clear(t, r * m);
    return ok;
}

int
_acb_hypgeom_pfq_jet_rs(acb_ptr res, acb_srcptr a, acb_srcptr alpha, slong p,
    acb_srcptr b, acb_srcptr beta, slong q, const acb_t w, slong m, slong prec)
{
    acb_t x;
    mag_t R, tn, u, v;
    slong n, i, j, k, wp, e;
    int ok = 0;

    if (m < 1 || q <= p || !acb_is_finite(w))
        return 0;
    for (i = 0; i < p; i++)
        if (!acb_is_exact(a + i) || !acb_is_exact(alpha + i)
            || acb_bits(a + i) > 64 || acb_bits(alpha + i) > 64)
            return 0;
    for (i = 0; i < q; i++)
        if (!acb_is_exact(b + i) || !acb_is_exact(beta + i)
            || acb_bits(b + i) > 64 || acb_bits(beta + i) > 64)
            return 0;

    /* rho = 2^-e: within half the distance to the poles in e of the
       factors 1 / (b_j + k + beta_j e), k >= 0 */
    e = 0;
    for (j = 0; j < q; j++)
    {
        double br, bi, bt, dist, rj;
        slong kk;
        if (acb_is_zero(beta + j))
            continue;
        br = arf_get_d(arb_midref(acb_realref(b + j)), ARF_RND_NEAR);
        bi = arf_get_d(arb_midref(acb_imagref(b + j)), ARF_RND_NEAR);
        bt = hypot(arf_get_d(arb_midref(acb_realref(beta + j)), ARF_RND_NEAR),
                   arf_get_d(arb_midref(acb_imagref(beta + j)), ARF_RND_NEAR));
        kk = (br >= 0.0) ? 0 : (slong) floor(-br);
        dist = hypot(br + kk, bi);
        dist = fmin(dist, hypot(br + kk + 1, bi));
        if (!(dist > 0.0))
            return 0;
        rj = dist / (2.0 * bt);
        if (rj < 1.0)
            e = FLINT_MAX(e, (slong) ceil(-log2(rj)));
    }
    if (e > prec)
        return 0;

    n = pjr_terms(a, alpha, p, b, q, w, ldexp(1.0, -e), prec);
    if (n == 0)
        return 0;

    mag_init(R); mag_init(tn); mag_init(u); mag_init(v);
    acb_init(x);

    /* R = |w| prod max(1, (A_i + n) / (n + B_i)) prod 1 / (n + B_j) */
    acb_get_mag(R, w);
    for (j = 0; j < q; j++)
    {
        arb_t Bj;
        arb_init(Bj);
        acb_get_mag(u, beta + j);
        mag_mul_2exp_si(u, u, -e);
        arb_set_arf(Bj, arb_midref(acb_realref(b + j)));
        arb_add_si(Bj, Bj, n, MAG_BITS);
        arf_set_mag(arb_midref(acb_realref(x)), u);
        arb_sub_arf(Bj, Bj, arb_midref(acb_realref(x)), MAG_BITS);   /* n + B_j */
        if (!arb_is_positive(Bj))
        {
            arb_clear(Bj);
            goto cleanup0;
        }
        arb_get_mag_lower(v, Bj);   /* n + B_j */
        if (j < p)
        {
            acb_get_mag(u, a + j);
            acb_get_mag(tn, alpha + j);
            mag_mul_2exp_si(tn, tn, -e);
            mag_add(u, u, tn);
            mag_add_ui(u, u, n);    /* A_j + n */
            mag_div(u, u, v);
            if (mag_cmp_2exp_si(u, 0) > 0)
                mag_mul(R, R, u);
        }
        else
            mag_div(R, R, v);
        arb_clear(Bj);
    }
    if (mag_cmp_2exp_si(R, -1) > 0)
        goto cleanup0;

    /* |t_n| from the recurrence at low precision */
    {
        acb_ptr T = _acb_vec_init(m), P1 = _acb_vec_init(m), T2 = _acb_vec_init(m);
        acb_one(T);
        for (k = 0; k < n; k++)
        {
            pjr_param_poly(P1, a, alpha, p, k, m);
            _acb_poly_mullow(T2, T, m, P1, m, m, 64);
            pjr_param_poly(P1, b, beta, q, k, m);
            if (acb_contains_zero(P1))
                break;
            _acb_poly_div_series(T, T2, m, P1, m, m, 64);
            _acb_vec_scalar_mul(T, T, m, w, 64);
        }
        if (k == n)
        {
            mag_zero(tn);
            for (j = 0; j < m; j++)
            {
                acb_get_mag(u, T + j);
                mag_mul_2exp_si(u, u, -e * j);
                mag_add(tn, tn, u);
            }
            mag_geom_series(u, R, 0);
            mag_mul(tn, tn, u);
            ok = mag_is_finite(tn);
        }
        _acb_vec_clear(T, m);
        _acb_vec_clear(P1, m);
        _acb_vec_clear(T2, m);
    }
    if (!ok)
        goto cleanup0;
    ok = 0;

    wp = prec + 2 * m + 10 + (m - 1) * e;
    if (_acb_hypgeom_pfq_jet_rs_sum(res, a, alpha, p, b, beta, q, w, n, m, wp))
    {
        for (j = 0; j < m; j++)
        {
            acb_set_round(res + j, res + j, prec);
            acb_add_error_mag(res + j, tn);
            mag_mul_2exp_si(tn, tn, e);
        }
        ok = _acb_vec_is_finite(res, m);
    }

cleanup0:
    mag_clear(R); mag_clear(tn); mag_clear(u); mag_clear(v);
    acb_clear(x);
    return ok;
}

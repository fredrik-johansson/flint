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

/* upper bounds for the absolute values of the coefficients of
   prod_i (c_i + k + gamma_i e) mod e^m, and if lo is not NULL a lower
   bound for that of the constant term (zero if a factor may vanish) */
static void
pjr_param_mag(mag_ptr res, acb_srcptr c, acb_srcptr gam, slong np, slong k, slong m, mag_ptr lo)
{
    acb_t x;
    mag_t u, g, l;
    slong i, j;

    for (j = 0; j < m; j++)
        mag_zero(res + j);
    mag_one(res);
    if (lo != NULL)
        mag_one(lo);
    if (np == 0)
        return;

    acb_init(x);
    mag_init(u); mag_init(g); mag_init(l);
    for (i = 0; i < np; i++)
    {
        acb_add_si(x, c + i, k, MAG_BITS);
        acb_get_mag(u, x);
        acb_get_mag(g, gam + i);
        if (lo != NULL)
        {
            acb_get_mag_lower(l, x);
            mag_mul_lower(lo, lo, l);
        }
        for (j = m - 1; j >= 0; j--)
        {
            mag_mul(res + j, res + j, u);
            if (j > 0)
                mag_addmul(res + j, res + j - 1, g);
        }
    }
    acb_clear(x);
    mag_clear(u); mag_clear(g); mag_clear(l);
}

static int
pjr_complex_params(acb_srcptr a, acb_srcptr alpha, slong p, acb_srcptr b, acb_srcptr beta, slong q)
{
    slong i;
    for (i = 0; i < p; i++)
        if (!acb_is_real(a + i) || !acb_is_real(alpha + i))
            return 1;
    for (i = 0; i < q; i++)
        if (!acb_is_real(b + i) || !acb_is_real(beta + i))
            return 1;
    return 0;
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
   they fall 2^-(prec + 13) below the largest and the ratio below 7/8
   (the tail is then at most 8 times the first term left out; with 1/2,
   ratios |w| / |b + k| between 1/2 and 1 for all k up to 100 prec, as for
   Gamma(s, z) with |s| ~ 1.6 10^12 and z ~ 0.41 s, never ended the loop);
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
    if (mag_is_zero(t))
        lw = -1e300;
    else if (mag_cmp_2exp_si(t, 1000) < 0 && mag_cmp_2exp_si(t, -1000) > 0)
        lw = log(mag_get_d(t));
    else
        lw = mag_get_d_log2_approx(t) * 0.6931471805599453;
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
        if (k >= 2 && ratio < -0.1335313926 && lt < lmax - (prec + 13) * 0.6931471805599453)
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
    mag_ptr aerr, en;
    mag_t wl, dl, u;
    slong r, nb, i, j, k, k0, len, wp = prec;
    int ok = 0;

    if (n <= 0)
    {
        _acb_vec_zero(res, m);
        return 1;
    }

    /* (r ~ 0.15 sqrt(n m): the products of the short e_j and the long
       powers of w dominate, and grow with r; measured, 0.125 to 0.25 near
       the best from 4000 to 10^5 bits; smaller for parameters of more
       bits, whose exact products grow by their bits per term: 0.05 for
       s ~ 2^40 (11/8 + 3i/8), 44 bits, 0.31 -> 0.22 s for Gamma(s, z) at
       8192 bits, 27000 terms) */
    {
        slong hb = 16;
        for (i = 0; i < p; i++)
            hb = FLINT_MAX(hb, acb_bits(a + i));
        for (i = 0; i < q; i++)
            hb = FLINT_MAX(hb, acb_bits(b + i));
        r = (slong) (0.15 * sqrt((double) n * m * 16.0 / hb)) + 2;
    }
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
    aerr = _mag_vec_init(m);
    en = _mag_vec_init(m);
    mag_init(wl); mag_init(dl); mag_init(u);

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

        /* acc = (B + w^len E acc) / D, D = Suf[0], with acc an exact
           midpoint and its error bounded separately in aerr (coefficient
           by coefficient, by absolute values): in ball arithmetic, the
           products by complex w^len and the divisions by complex D of
           the nb blocks inflate the boxes by up to a factor sqrt(2) each
           (the wrapping effect), which lost up to some 1000 bits for
           |z| ~ 1000 against the direct sum */
        if (i != nb - 1)
        {
            _acb_poly_mullow(tmp, ej, m, acc, m, m, wp);
            _acb_vec_scalar_mul(tmp, tmp, m, W + len, wp);
            _acb_vec_add(Nm, B, tmp, m, wp);
            /* the error of E acc, times |w^len| */
            acb_get_mag(wl, W + len);
            for (k = 0; k < m; k++)
            {
                mag_zero(en + k);
                for (j = 0; j <= k; j++)
                {
                    acb_get_mag(u, ej + j);
                    mag_addmul(en + k, u, aerr + k - j);
                }
                mag_mul(en + k, en + k, wl);
            }
        }
        else
        {
            _acb_vec_swap(Nm, B, m);
            for (k = 0; k < m; k++)
                mag_zero(en + k);
        }
        if (acb_contains_zero(Suf))
            goto cleanup;
        for (k = 0; k < m; k++)
        {
            mag_hypot(u, arb_radref(acb_realref(Nm + k)), arb_radref(acb_imagref(Nm + k)));
            mag_add(en + k, en + k, u);
            acb_get_mid(Nm + k, Nm + k);
        }
        pjr_div_short(acc, Nm, Suf, m, wp);
        /* the error of the quotient: e_k = (en_k + sum_j |D_j| e_(k-j)) / |D_0|,
           plus the rounding of the division of the midpoints */
        acb_get_mag_lower(dl, Suf);
        for (k = 0; k < m; k++)
        {
            mag_set(aerr + k, en + k);
            for (j = 1; j <= k; j++)
            {
                acb_get_mag(u, Suf + j);
                mag_addmul(aerr + k, u, aerr + k - j);
            }
            mag_div(aerr + k, aerr + k, dl);
            mag_hypot(u, arb_radref(acb_realref(acc + k)), arb_radref(acb_imagref(acc + k)));
            mag_add(aerr + k, aerr + k, u);
            acb_get_mid(acc + k, acc + k);
        }
    }

    for (j = 0; j < m; j++)
        acb_add_error_mag(acc + j, aerr + j);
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
    _mag_vec_clear(aerr, m);
    _mag_vec_clear(en, m);
    mag_clear(wl); mag_clear(dl); mag_clear(u);
    return ok;
}

int
_acb_hypgeom_pfq_jet_rs(acb_ptr res, acb_srcptr a, acb_srcptr alpha, slong p,
    acb_srcptr b, acb_srcptr beta, slong q, const acb_t w, slong m, slong prec)
{
    acb_t x;
    mag_t R, tn, u, v;
    slong n, i, j, k, wp, e, hmax;
    int ok = 0, walk = 0;

    /* (exact parameters of up to 64 bits, or prec / 8 for large ones such
       as 2^300 (11/8) + 1/4: the block size shrinks with their bits) */
    hmax = FLINT_MAX(64, prec / 8);
    if (m < 1 || q <= p || !acb_is_finite(w))
        return 0;
    for (i = 0; i < p; i++)
        if (!acb_is_exact(a + i) || !acb_is_exact(alpha + i)
            || acb_bits(a + i) > hmax || acb_bits(alpha + i) > hmax)
            return 0;
    for (i = 0; i < q; i++)
        if (!acb_is_exact(b + i) || !acb_is_exact(beta + i)
            || acb_bits(b + i) > hmax || acb_bits(beta + i) > hmax)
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

    /* R = |w| prod max(1, (A_i + n) / (n + B_i)) prod 1 / (n + B_j),
       or 1 / (|Im b_j| - |beta_j| rho) for those j >= p with n + B_j <= 0 */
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
            /* (for a denominator alone, |b_j + k + beta_j e| >= |Im b_j|
               - |beta_j| rho for all k: b_j far left of the origin with
               a large imaginary part, 0F1 at nu ~ -2^20 (11/8 + 3i/8)
               for Y and K) */
            if (j >= p)
            {
                arb_set_arf(Bj, arb_midref(acb_imagref(b + j)));
                arb_abs(Bj, Bj);
                arb_sub_arf(Bj, Bj, arb_midref(acb_realref(x)), MAG_BITS);
            }
            if (j < p || !arb_is_positive(Bj))
            {
                arb_clear(Bj);
                /* (with denominators only: the tail by the walk below) */
                if (p == 0)
                {
                    walk = 1;
                    break;
                }
                goto cleanup0;
            }
        }
        arb_get_mag_lower(v, Bj);   /* n + B_j, or the bound by Im b_j */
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
    /* (R <= 15/16, with room for the rounding of the doubles above) */
    mag_set_ui(u, 15);
    mag_mul_2exp_si(u, u, -4);
    if (!walk && mag_cmp(R, u) > 0)
    {
        if (p == 0)
            walk = 1;
        else
            goto cleanup0;
    }

    /* |t_n| by majorants of the coefficients through the recurrence:
       |T P1|_k <= sum_j |T_j| |P1_(k-j)|, and for the quotient by P2,
       |q_k| <= (|N_k| + sum_(j>=1) |P2_j| |q_(k-j)|) / |P2_0| (in ball
       arithmetic at low precision the boxes grow by up to sqrt(2) a step
       for complex w, the wrapping effect: 2^(n/2) after n terms, which
       lost some 1000 bits for 0F1 at |z| ~ 1000 against the direct sum) */
    {
        /* (the majorants of the factors directly in magnitudes: the
           exact products of pjr_param_poly took a fifth of the time of the
           jet of Gamma(1 + 200i + e, 30 pi e^(2.5i)) at 256 bits) */
        mag_ptr T = _mag_vec_init(m), T2 = _mag_vec_init(m), P1 = _mag_vec_init(m);
        mag_t wm;

        mag_init(wm);
        acb_get_mag(wm, w);
        mag_one(T);
        for (k = 0; k < n; k++)
        {
            pjr_param_mag(P1, a, alpha, p, k, m, NULL);
            for (j = 0; j < m; j++)
            {
                mag_zero(T2 + j);
                for (i = 0; i <= j; i++)
                    mag_addmul(T2 + j, P1 + i, T + j - i);
            }
            pjr_param_mag(P1, b, beta, q, k, m, v);
            if (mag_is_zero(v))
                break;
            /* (the quotient by back substitution, then times |w|) */
            for (j = 0; j < m; j++)
            {
                mag_set(T + j, T2 + j);
                for (i = 1; i <= j; i++)
                    mag_addmul(T + j, P1 + i, T + j - i);
                mag_div(T + j, T + j, v);
            }
            for (j = 0; j < m; j++)
                mag_mul(T + j, T + j, wm);
        }
        if (k == n && !walk)
        {
            mag_zero(tn);
            for (j = 0; j < m; j++)
            {
                mag_mul_2exp_si(u, T + j, -e * j);
                mag_add(tn, tn, u);
            }
            mag_geom_series(u, R, 0);
            mag_mul(tn, tn, u);
            ok = mag_is_finite(tn);
        }
        else if (k == n)
        {
            /* The tail for denominators only (p = 0) where the ratio bound
               does not hold from n on: b_j far left of the origin (0F1 at
               -nu for Y and K with real nu ~ 1.44 10^6, z ~ nu / 20), the
               terms pass the poles of 1 / (b_j + k) before they decrease
               for good, but are tiny there.  The norm sum_i |c_i| rho^i of
               the terms, submultiplicative, by the factors |w| / prod_j
               (|b_j + k| - |beta_j| rho) from k = n on, summed, until all
               b_j + k are positive and the factor is at most 1/2 (then
               decreasing in k): the rest is at most twice the last term. */
            mag_t nk, fk, sum, wl;
            slong kk, kmax = n + 16 * (slong) 1000000;

            mag_init(nk); mag_init(fk); mag_init(sum); mag_init(wl);
            acb_get_mag(wl, w);
            mag_zero(nk);
            for (j = 0; j < m; j++)
            {
                mag_mul_2exp_si(u, T + j, -e * j);
                mag_add(nk, nk, u);
            }
            mag_zero(sum);
            ok = 0;
            for (kk = n; kk < kmax && mag_is_finite(nk); kk++)
            {
                int past = 1;
                mag_add(sum, sum, nk);
                mag_set(fk, wl);
                for (j = 0; j < q; j++)
                {
                    arb_t B;
                    arb_init(B);
                    /* |b_j + kk| - |beta_j| rho, from below */
                    acb_add_si(x, b + j, kk, MAG_BITS);
                    acb_get_mag_lower(v, x);
                    acb_get_mag(u, beta + j);
                    mag_mul_2exp_si(u, u, -e);
                    mag_sub_lower(v, v, u);
                    if (mag_is_zero(v))
                        mag_inf(fk);
                    else
                        mag_div(fk, fk, v);
                    if (!(arf_cmp_si(arb_midref(acb_realref(b + j)), -kk) > 0))
                        past = 0;
                    arb_clear(B);
                }
                mag_mul(nk, nk, fk);
                if (past && mag_cmp_2exp_si(fk, -1) <= 0)
                {
                    /* the rest: nk (1 + 1/2 + ...) */
                    mag_mul_2exp_si(nk, nk, 1);
                    mag_add(sum, sum, nk);
                    ok = mag_is_finite(sum);
                    break;
                }
            }
            mag_set(tn, sum);
            mag_clear(nk); mag_clear(fk); mag_clear(sum); mag_clear(wl);
        }
        _mag_vec_clear(T, m);
        _mag_vec_clear(T2, m);
        _mag_vec_clear(P1, m);
        mag_clear(wm);
    }
    if (!ok)
        goto cleanup0;
    ok = 0;

    wp = prec + 2 * m + 10 + (m - 1) * e;
    /* (sums of w^k / (b + e)_k, as for the jets of the incomplete gamma
       function, by baby-step giant-step: 0.53 to 0.76 of the time of the
       rectangular splitting below for m = 2 from 128 to 2048 bits, about
       1.0 to 1.14 at 4096; 0.6 to 0.82 for m = 3, 4, but 0.77 to 1.03
       for m = 8 with a few bits less; with two or three parameters, some
       complex, such as 1F1(s + e, s + 1 + e, w) and 0F1(s + 1 + e, w),
       0.8 to 0.93 from 400 terms up to 512 bits, 0.64 to 0.98 with 1000
       terms up to 1024 bits, 1.05 to 1.3 with 250 terms; rectangular
       splitting loses more to the wrapping effect there) */
    if ((p == 0 && q == 1 && m <= 4 && wp <= 2100 && acb_is_exact(w)
            && _acb_hypgeom_pfq_jet_bgs_sum(res, b, beta, w, n, m, wp))
        || (p + q <= 3 && q >= 2 && m <= 4 && n >= ((wp <= 600) ? 400 : 1000) && wp <= 1100 && acb_is_exact(w)
            && pjr_complex_params(a, alpha, p, b, beta, q)
            && _acb_hypgeom_pfq_jet_bgs_sum_pq(res, a, alpha, p, b, beta, q, w, n, m, wp))
        || _acb_hypgeom_pfq_jet_rs_sum(res, a, alpha, p, b, beta, q, w, n, m, wp))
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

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
#include "fmpzi.h"
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "acb_hypgeom/sd.h"

/*
    The Bessel functions J, Y, I, K of exact order nu of few bits at an
    exact z of many bits, by the bit-burst algorithm: f(z_0) and f'(z_0)
    at a point z_0 of few bits close to z (by the methods for such
    points), then the Taylor steps of kummer_bb.c for

        G(z) = f(z) z^(-nu) e^(lambda z),

    lambda = i for J and Y and 1 for I and K, which is a solution of
    Kummer's equation in c z with a = nu + 1/2, b = 2 nu + 1 and
    c = 2 lambda (J_nu(z) = (z/2)^nu e^(-i z) M(nu + 1/2, 2 nu + 1, 2 i z)
    / Gamma(nu + 1), and similarly for the other solutions), so that

        z G'' + (b - c z) G' - a c G = 0,

    with G' = (f' - (nu / z - lambda) f) z^(-nu) e^(lambda z).  (The
    recurrence of the Taylor coefficients of f itself has order four
    instead of two.)
*/

/*
    The band of a turning point at high precision.  For real nu > 0 and
    z_0 > 0, the integration evaluates J and Y by the Gaussian series
    along the real line where |A| = sqrt(|nu^2 - z_0^2|) >= 0.9 (2.2 +
    1.9 q + 0.95 q^2) (p + 12), q = nu / |A| (sdl_series_line_real in
    sd_series.c), and near the turning point z_0 = nu by the series with
    the cubic kernel; in between, where the other saddle limits the
    Gaussian series (its bound grows like e^(|nu| r^3)) and the cubic
    one loses e^(Re phi(w_s) - Re phi(0)), only the quadrature remains,
    whose Gauss-Legendre nodes at such precisions cost minutes (J_nu,
    nu ~ 5 10^6, at z ~ 0.93 nu at 2 10^5 bits: over 15 minutes).  At
    such a z_0 the start values come instead from an order nu + m or
    nu - m outside the band, and the three-term recurrence
    F_(mu-1) + F_(mu+1) = (2 mu / z_0) F_mu in the direction in which it
    is stable: J below the turning point (z_0 < nu) backward from
    nu + m, further below; otherwise (J above it, Y anywhere) forward
    from nu - m, further above the turning point (Y grows with the
    order, and J and Y oscillate alike above the turning point).
*/

static int
bbb_line_ok(double n, double x, double wp, double margin)
{
    double A = sqrt(fabs(n * n - x * x)), q;
    if (!(A > 0.0))
        return 0;
    q = n / A;
    return A >= margin * 0.9 * (2.2 + 1.9 * q + 0.95 * q * q) * (wp + 12.0);
}

/* |A| = |sqrt(mu^2 - z^2)| for complex mu = nr + ni i, z = zr + zi i
   (the differences first: mu and z of few bits, close to each other) */
static double
bbb_absA_c(double nr, double ni, double zr, double zi)
{
    double ar = (nr - zr) * (nr + zr) - (ni - zi) * (ni + zi);
    double ai = 2.0 * (nr * ni - zr * zi);
    return sqrt(hypot(ar, ai));
}

/* the criterion of bbb_line_ok for complex data, with |A| and q =
   |mu| / |A| (where the integration has the Gaussian series at the
   saddle points) */
static int
bbb_line_ok_c(double nr, double ni, double zr, double zi, double wp, double margin)
{
    double A = bbb_absA_c(nr, ni, zr, zi), q;
    if (!(A > 0.0))
        return 0;
    q = hypot(nr, ni) / A;
    return A >= margin * 0.9 * (2.2 + 1.9 * q + 0.95 * q * q) * (wp + 12.0);
}

/* (complex data: the same band, with the shift m along the real axis;
   the recurrence backward for J, its minimal solution, also above the
   turning point (forward, as for real data, J_nu(z), nu ~ 2^17 (11 +
   3i) / 8, z ~ nu + 700 lost 15700 of 33250 bits over 68691 steps: the
   Hankel components of J grow apart for complex data); the accuracy is
   checked.  Not for Y by itself, whose recurrence forward loses as much
   and whose start values above the turning point cost more than the
   other methods (Y_nu(z), nu ~ 2^16 (11 + 3i) / 8, z ~ nu + 350 at 20000
   bits: 82 s against 38 s; at the start nu - m, the expansion at 4 wp
   bits); forward = 1 gives the shift for the Hankel function that grows
   forward, see bbb_y_band_c) */
static slong
bbb_band_shift_c(int * back, int kind, const acb_t nu, const acb_t z, slong wp, int forward, int base)
{
    double nr, ni, zr, zi, n, x, A, margin;
    slong lo, hi, mid, mmax;

    nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    n = hypot(nr, ni);
    x = hypot(zr, zi);
    if (!(nr > 0.0 && zr > 0.0 && n < 1e15 && x < 1e15))
        return 0;

    if (bbb_line_ok_c(nr, ni, zr, zi, wp, 1.0))
        return 0;
    /* (called by the dispatcher, not where the integration with the
       cubic kernel costs less; for the start values of the bit-burst
       algorithm (base = 1) the estimate does not decide: there the
       dispatcher took the series, J_nu(z), nu ~ 2^20 (11 + 3i) / 8, z ~
       nu + 4800 of 10^5 bits at 10^5 bits took 353 s against 31 s this
       way, and 17.5 against 2.6 s at 33220 bits) */
    A = bbb_absA_c(nr, ni, zr, zi);
    if (!base && _acb_hypgeom_sd_cubic_cost_est(A, n, wp) < _acb_hypgeom_sd_quad_cost(wp + 17.0))
        return 0;

    *back = (kind == ACB_HYPGEOM_KIND_BESSEL_J) && !forward;
    margin = *back ? 2.0 : 1.1;
    mmax = 8 * wp + 10000;
    if (!*back)
        mmax = FLINT_MIN(mmax, (slong) (nr - 1.0));
    if (mmax < 1 || !bbb_line_ok_c(*back ? nr + mmax : nr - mmax, ni, zr, zi, wp, margin))
        return 0;
    lo = 0;
    hi = mmax;
    while (hi - lo > 1)
    {
        mid = lo + (hi - lo) / 2;
        if (bbb_line_ok_c(*back ? nr + mid : nr - mid, ni, zr, zi, wp, margin))
            hi = mid;
        else
            lo = mid;
    }
    return hi;
}

/* the shift m of the order (0 if not in the band or too far), and the
   direction (*back = 1: from nu + m backward) */
static slong
bbb_band_shift(int * back, int kind, const acb_t nu, const acb_t z, slong wp, int base)
{
    double n, x, A, margin;
    slong lo, hi, mid, mmax;

    *back = 0;
    if (kind != ACB_HYPGEOM_KIND_BESSEL_J && kind != ACB_HYPGEOM_KIND_BESSEL_Y)
        return 0;
    if (wp >= 20000 && !(acb_is_real(nu) && acb_is_real(z)))
        return (kind == ACB_HYPGEOM_KIND_BESSEL_J) ? bbb_band_shift_c(back, kind, nu, z, wp, 0, base) : 0;
    if (wp < 20000 || !acb_is_real(nu) || !acb_is_real(z)
        || !arb_is_positive(acb_realref(z)) || !arb_is_positive(acb_realref(nu)))
        return 0;

    n = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    x = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    if (!(n > 0.0 && n < 1e15 && x > 0.0 && x < 1e15))
        return 0;

    if (bbb_line_ok(n, x, wp, 1.0))
        return 0;
    /* (the cubic kernel, if expected to cost less than the quadrature) */
    A = sqrt(fabs(n * n - x * x));
    if (_acb_hypgeom_sd_cubic_cost_est(A, n, wp) < _acb_hypgeom_sd_quad_cost(wp + 17.0))
        return 0;

    *back = (kind == ACB_HYPGEOM_KIND_BESSEL_J && x < n);

    /* the least m with the criterion at nu +- m, with a margin in |A|
       (monotone in m); not beyond 8 wp + 10^4 steps, nor through zero.
       (The start values cost less further from the band, the steps of
       the recurrence little: J_nu(z), nu ~ 5 10^6, z ~ 0.93 nu at
       2 10^5 bits took 25, 22 and 19 s with the margins 1.1, 1.5 and 2
       backward, m = 1.7, 3.6 and 6.0 10^5; Y forward 59, 69 and 69 s.) */
    margin = *back ? 2.0 : 1.1;
    mmax = 8 * wp + 10000;
    if (!*back)
        mmax = FLINT_MIN(mmax, (slong) (n - 1.0));
    if (mmax < 1 || !bbb_line_ok(*back ? n + mmax : n - mmax, x, wp, margin))
        return 0;
    lo = 0;
    hi = mmax;
    while (hi - lo > 1)
    {
        mid = lo + (hi - lo) / 2;
        if (bbb_line_ok(*back ? n + mid : n - mid, x, wp, margin))
            hi = mid;
        else
            lo = mid;
    }
    return hi;
}

/* The product of the matrices of the recurrence, scaled by z_0 (exact
   dyadic entries), M = C_lo C_(lo+1) ... C_(hi-1): back, C_k = [[2 mu_k,
   -z_0], [z_0, 0]] with mu_k = nu + k; forward, C_k = [[0, z_0], [-z_0,
   2 mu_k]] with mu_k = nu - k.  By binary splitting: the rounding errors
   stay relative to the entries of the products, where the steps one by
   one in ball arithmetic bound the error by the recurrence with |2 mu /
   z_0| and +1, whose growth per step, mu/z_0 + sqrt((mu/z_0)^2 + 1)
   instead of mu/z_0 + sqrt((mu/z_0)^2 - 1), lost 130000 of 200000 bits
   over 175000 steps. */
static void
bbb_mat(arb_ptr M, const arb_t nu, const arb_t z, slong lo, slong hi, int back, slong wp)
{
    if (hi - lo == 1)
    {
        arb_t mu;
        arb_init(mu);
        if (back)
            arb_add_si(mu, nu, lo, ARF_PREC_EXACT);
        else
            arb_sub_si(mu, nu, lo, ARF_PREC_EXACT);
        arb_mul_2exp_si(mu, mu, 1);
        if (back)
        {
            arb_set(M + 0, mu);
            arb_neg(M + 1, z);
            arb_set(M + 2, z);
            arb_zero(M + 3);
        }
        else
        {
            arb_zero(M + 0);
            arb_set(M + 1, z);
            arb_neg(M + 2, z);
            arb_set(M + 3, mu);
        }
        arb_clear(mu);
    }
    else
    {
        arb_ptr L, R;
        slong mid = lo + (hi - lo) / 2;
        L = _arb_vec_init(4);
        R = _arb_vec_init(4);
        bbb_mat(L, nu, z, lo, mid, back, wp);
        bbb_mat(R, nu, z, mid, hi, back, wp);
        /* M = L R */
        arb_mul(M + 0, L + 0, R + 0, wp);
        arb_addmul(M + 0, L + 1, R + 2, wp);
        arb_mul(M + 1, L + 0, R + 1, wp);
        arb_addmul(M + 1, L + 1, R + 3, wp);
        arb_mul(M + 2, L + 2, R + 0, wp);
        arb_addmul(M + 2, L + 3, R + 2, wp);
        arb_mul(M + 3, L + 2, R + 1, wp);
        arb_addmul(M + 3, L + 3, R + 3, wp);
        _arb_vec_clear(L, 4);
        _arb_vec_clear(R, 4);
    }
}

/* bbb_mat for complex nu, z */
static void
bbb_mat_c(acb_ptr M, const acb_t nu, const acb_t z, slong lo, slong hi, int back, slong wp)
{
    if (hi - lo == 1)
    {
        acb_t mu;
        acb_init(mu);
        if (back)
            acb_add_si(mu, nu, lo, ARF_PREC_EXACT);
        else
            acb_sub_si(mu, nu, lo, ARF_PREC_EXACT);
        acb_mul_2exp_si(mu, mu, 1);
        if (back)
        {
            acb_set(M + 0, mu);
            acb_neg(M + 1, z);
            acb_set(M + 2, z);
            acb_zero(M + 3);
        }
        else
        {
            acb_zero(M + 0);
            acb_set(M + 1, z);
            acb_neg(M + 2, z);
            acb_set(M + 3, mu);
        }
        acb_clear(mu);
    }
    else
    {
        acb_ptr L, R;
        slong mid = lo + (hi - lo) / 2;
        L = _acb_vec_init(4);
        R = _acb_vec_init(4);
        bbb_mat_c(L, nu, z, lo, mid, back, wp);
        bbb_mat_c(R, nu, z, mid, hi, back, wp);
        acb_mul(M + 0, L + 0, R + 0, wp);
        acb_addmul(M + 0, L + 1, R + 2, wp);
        acb_mul(M + 1, L + 0, R + 1, wp);
        acb_addmul(M + 1, L + 1, R + 3, wp);
        acb_mul(M + 2, L + 2, R + 0, wp);
        acb_addmul(M + 2, L + 3, R + 2, wp);
        acb_mul(M + 3, L + 2, R + 1, wp);
        acb_addmul(M + 3, L + 3, R + 3, wp);
        _acb_vec_clear(L, 4);
        _acb_vec_clear(R, 4);
    }
}

#define BBB_SRC_J 0
#define BBB_SRC_Y 1
#define BBB_SRC_H1 2
#define BBB_SRC_H2 3

static void
bbb_src_eval(acb_t r, int src, const acb_t mu, const acb_t z, slong wp)
{
    if (src == BBB_SRC_J)
        acb_hypgeom_bessel_j(r, mu, z, wp);
    else if (src == BBB_SRC_Y)
        acb_hypgeom_bessel_y(r, mu, z, wp);
    else
    {
        /* the Hankel functions: by their asymptotic expansion where it
           converges with a moderate loss, |mu|^2 / (2 |z|) / log 2 bits
           for the growth of its terms (Re z > 0), else by the integration */
        double am = ACB_HYPGEOM_ABS_D(mu);
        double az = ACB_HYPGEOM_ABS_D(z);
        double loss = 1.45 * am * am / (2.0 * az) + 64.0;

        if (arb_is_positive(acb_realref(z)) && loss <= (double) wp
            && 2.885 * az >= (double) wp + 2.0 * loss)
        {
            if (src == BBB_SRC_H1)
                acb_hypgeom_bessel_h1_asymp(r, mu, z, wp + (slong) loss);
            else
                acb_hypgeom_bessel_h2_asymp(r, mu, z, wp + (slong) loss);
            if (acb_rel_accuracy_bits(r) >= wp - 30)
            {
                acb_set_round(r, r, wp);
                return;
            }
        }

        if (src == BBB_SRC_H1)
            acb_hypgeom_bessel_h1_integration(r, mu, z, wp);
        else
            acb_hypgeom_bessel_h2_integration(r, mu, z, wp);
    }
}

/* bbb_base_band for complex nu, z_0: the same with complex entries, for
   J, Y or a Hankel function (src).  The
   accuracy is checked, and the recurrence repeated once with the start
   values and the products at the precision raised by the bits lost
   (Y_nu(z), nu ~ 2^17 (11 + 3i) / 8, z ~ nu + 700, forward over 68691
   steps: 15700 of 33250 bits; the loss does not depend on the precision) */
static int
bbb_base_band_c(acb_t f, acb_t g, int src, const acb_t nu, const acb_t z,
    slong m, int back, slong wp)
{
    acb_ptr M;
    acb_t mu, mu1, a, b, u, v, w;
    slong wq = wp + 2 * FLINT_BIT_COUNT(m) + 20, acc;
    int ok = 0, attempt;

    M = _acb_vec_init(4);
    acb_init(mu); acb_init(mu1); acb_init(a); acb_init(b);
    acb_init(u); acb_init(v); acb_init(w);

    if (back)
        acb_add_si(mu, nu, m, ARF_PREC_EXACT);
    else
        acb_sub_si(mu, nu, m, ARF_PREC_EXACT);
    acb_add_ui(mu1, mu, 1, ARF_PREC_EXACT);

    for (attempt = 0; attempt < 2; attempt++)
    {
        bbb_src_eval(a, src, mu, z, wq);
        bbb_src_eval(b, src, mu1, z, wq);
        if (!acb_is_finite(a) || !acb_is_finite(b)
            || acb_rel_accuracy_bits(a) < wq - 30 || acb_rel_accuracy_bits(b) < wq - 30)
            break;

        if (back)
        {
            acb_add_ui(w, nu, 1, ARF_PREC_EXACT);
            bbb_mat_c(M, w, z, 0, m, 1, wq);
        }
        else
            bbb_mat_c(M, nu, z, 0, m, 0, wq);
        acb_pow_ui(w, z, m, wq);
        acb_mul(u, M + 0, a, wq);
        acb_addmul(u, M + 1, b, wq);
        acb_mul(v, M + 2, a, wq);
        acb_addmul(v, M + 3, b, wq);
        acb_div(f, u, w, wp);
        acb_div(g, v, w, wp);

        acc = FLINT_MIN(acb_rel_accuracy_bits(f), acb_rel_accuracy_bits(g));
        if (acc >= wp - 40)
        {
            ok = 1;
            break;
        }
        /* (at most one retry, for a loss below 2 wp) */
        if (acc <= -wp)
            break;
        wq += (wp - 40 - acc) + 30;
    }

    _acb_vec_clear(M, 4);
    acb_clear(mu); acb_clear(mu1); acb_clear(a); acb_clear(b);
    acb_clear(u); acb_clear(v); acb_clear(w);
    return ok;
}

/* F_nu(z_0) and F_(nu+1)(z_0) from the start values at nu + m, nu + m + 1
   (back: (F_(mu-1), F_mu) = (A_mu / z_0) (F_mu, F_(mu+1)) for mu = nu + m
   down to nu + 1, A_mu = [[2 mu, -z_0], [z_0, 0]]) or at nu - m,
   nu - m + 1 (forward: (F_(mu+1), F_(mu+2)) = (B_mu / z_0) (F_mu,
   F_(mu+1)) for mu = nu - m up to nu - 1, B_mu = [[0, z_0], [-z_0,
   2 (mu + 1)]]): the products A_(nu+1) ... A_(nu+m) and B_(nu-1) ...
   B_(nu-m) by bbb_mat */
static int
bbb_base_band(acb_t f, acb_t g, int kind, const acb_t nu, const acb_t z,
    slong m, int back, slong wp)
{
    acb_t mu, mu1, a, b;
    arb_ptr M;
    arb_t t, s, zm;
    slong wp2 = wp + 2 * FLINT_BIT_COUNT(m) + 20;
    int ok;

    if (!(acb_is_real(nu) && acb_is_real(z)))
        return bbb_base_band_c(f, g, (kind == ACB_HYPGEOM_KIND_BESSEL_J) ? BBB_SRC_J : BBB_SRC_Y,
            nu, z, m, back, wp);

    acb_init(mu); acb_init(mu1); acb_init(a); acb_init(b);
    arb_init(t); arb_init(s); arb_init(zm);
    M = _arb_vec_init(4);

    /* the start values F_mu, F_(mu+1) */
    if (back)
        acb_add_si(mu, nu, m, ARF_PREC_EXACT);
    else
        acb_sub_si(mu, nu, m, ARF_PREC_EXACT);
    acb_add_ui(mu1, mu, 1, ARF_PREC_EXACT);
    if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
    {
        acb_hypgeom_bessel_j(a, mu, z, wp2);
        acb_hypgeom_bessel_j(b, mu1, z, wp2);
    }
    else
    {
        acb_hypgeom_bessel_y(a, mu, z, wp2);
        acb_hypgeom_bessel_y(b, mu1, z, wp2);
    }

    ok = acb_is_finite(a) && acb_is_finite(b) && acb_is_real(a) && acb_is_real(b);


    if (ok)
    {
        if (back)
        {
            arb_add_ui(t, acb_realref(nu), 1, ARF_PREC_EXACT);
            bbb_mat(M, t, acb_realref(z), 0, m, 1, wp2);
        }
        else
            bbb_mat(M, acb_realref(nu), acb_realref(z), 0, m, 0, wp2);

        /* (F_nu, F_(nu+1)) = M (F_mu, F_(mu+1)) / z^m */
        arb_pow_ui(zm, acb_realref(z), m, wp2);
        arb_mul(t, M + 0, acb_realref(a), wp2);
        arb_addmul(t, M + 1, acb_realref(b), wp2);
        arb_mul(s, M + 2, acb_realref(a), wp2);
        arb_addmul(s, M + 3, acb_realref(b), wp2);
        arb_div(t, t, zm, wp);
        arb_div(s, s, zm, wp);
        acb_set_arb(f, t);
        acb_set_arb(g, s);
        ok = arb_is_finite(t) && arb_is_finite(s);
    }

    acb_clear(mu); acb_clear(mu1); acb_clear(a); acb_clear(b);
    arb_clear(t); arb_clear(s); arb_clear(zm);
    _arb_vec_clear(M, 4);
    return ok;
}

/* Im arccos(w) for complex w = (wr, wi), principal branch: -log |w + i
   sqrt(1 - w^2)| */
static double
bbb_im_acos(double wr, double wi)
{
    double sr = 1.0 - (wr * wr - wi * wi), si = -2.0 * wr * wi, ar, ai, r;

    /* principal square root of s */
    r = hypot(sr, si);
    ar = sqrt(0.5 * (r + sr));
    ai = (si >= 0.0 ? 1.0 : -1.0) * sqrt(0.5 * (r - sr));
    /* w + i sqrt(1 - w^2) */
    return -log(hypot(wr - ai, wi + ar));
}

/* Y_nu(z_0), Y_(nu+1)(z_0) for complex data in the band of a turning
   point: Y = -i (H1 - J) or i (H2 - J), with J by the recurrence backward
   from nu + m (bbb_band_shift_c), and the Hankel function by the
   recurrence forward from nu - m' that is stable that way: H1 and H2 are
   multiplied by about e^(-+i arccos(mu / z_0)) per step, so that H2 grows
   with the order where Im arccos(mu / z_0) < 0 along the path, H1 where
   it is > 0, while J, Y and the other Hankel function lose that much (Y
   forward lost 15700 of 33250 bits over 68691 steps at nu ~ 2^17 (11 + 3i)
   / 8, z ~ nu + 700; at nu ~ 2^12 (11 + 3i) / 8 over 2000 steps J, Y, H1
   lost 450 bits, H2 14).  The start values of the Hankel function, which
   is small there, by the integration on its thimble: the dispatcher took
   31 s against 1.0 s at 33250 bits. */
static int
bbb_y_band_c(acb_t f, acb_t g, const acb_t nu, const acb_t z, slong wp, int base)
{
    acb_t jf, jg, hf, hg;
    slong m1, m2, i;
    int back, ok = 0, h2;
    double nr, ni, zr, zi, zz, sum = 0.0;

    /* (only close to the turning point, |A| < |nu| / 4: further away
       the other methods cost less, Y_nu(13 nu / 16), nu ~ 2^18 (11 + 3i) /
       8, at 33220 bits 1.5 against 4.3 s this way; at nu + 2 nu^(1/3),
       22 against 4.7 s) */
    {
        double nr0 = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
        double ni0 = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
        if (!(bbb_absA_c(nr0, ni0, arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR)) < 0.25 * hypot(nr0, ni0)))
            return 0;
    }

    m1 = bbb_band_shift_c(&back, ACB_HYPGEOM_KIND_BESSEL_J, nu, z, wp, 0, base);
    if (m1 <= 0 || !back)
        return 0;
    m2 = bbb_band_shift_c(&back, ACB_HYPGEOM_KIND_BESSEL_Y, nu, z, wp, 1, base);
    if (m2 <= 0 || back)
        return 0;

    /* (the start of the Hankel function as far as Re(mu) ~ 1, where its
       expansion converges best if |Im(nu)| is moderate: at nu ~ 2^18 (11 +
       3i) / 8, z ~ nu + 142, 10^5 bits, 0.8 s against 14-24 s by the
       integration at nu - m' of the shift above; the recurrence forward
       from there loses as little: 15 bits over 5631 steps at nu ~ 2^12
       (11 + 3i) / 8) */
    {
        double r0 = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_FLOOR) - 1.0;
        double ii = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
        double fr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR) - r0;
        double az = ACB_HYPGEOM_ABS_D(z);
        double loss = 1.45 * (fr * fr + ii * ii) / (2.0 * az) + 64.0;
        if (r0 > (double) m2 && r0 < 1e15 && loss <= (double) wp
            && 2.885 * az >= (double) wp + 2.0 * loss && arb_is_positive(acb_realref(z)))
            m2 = (slong) r0;
    }

    /* the direction of growth of H1 along the path nu - m2 ... nu */
    nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    zz = zr * zr + zi * zi;
    for (i = 0; i < 16; i++)
    {
        double mr = nr - m2 * (i + 0.5) / 16.0;
        sum += bbb_im_acos((mr * zr + ni * zi) / zz, (ni * zr - mr * zi) / zz);
    }
    if (!(sum == sum))
        return 0;
    h2 = (sum < 0.0);

    acb_init(jf); acb_init(jg); acb_init(hf); acb_init(hg);

    if (bbb_base_band_c(jf, jg, BBB_SRC_J, nu, z, m1, 1, wp)
        && bbb_base_band_c(hf, hg, h2 ? BBB_SRC_H2 : BBB_SRC_H1, nu, z, m2, 0, wp))
    {
        acb_sub(f, hf, jf, wp);
        acb_sub(g, hg, jg, wp);
        if (h2)
        {
            acb_mul_onei(f, f);
            acb_mul_onei(g, g);
        }
        else
        {
            acb_div_onei(f, f);
            acb_div_onei(g, g);
        }
        ok = acb_rel_accuracy_bits(f) >= wp - 40 && acb_rel_accuracy_bits(g) >= wp - 40;
    }

    acb_clear(jf); acb_clear(jg); acb_clear(hf); acb_clear(hg);
    return ok;
}

/* the products of the matrices of the recurrence of K, K_(mu+1) =
   K_(mu-1) + (2 mu / z) K_mu, as bbb_mat forward: z [[0, 1], [1, 2 mu / z]] */
static void
bbb_mat_k(arb_ptr M, const arb_t nu, const arb_t z, slong lo, slong hi, slong wp)
{
    if (hi - lo == 1)
    {
        arb_zero(M + 0);
        arb_set(M + 1, z);
        arb_set(M + 2, z);
        arb_sub_si(M + 3, nu, lo, ARF_PREC_EXACT);
        arb_mul_2exp_si(M + 3, M + 3, 1);
    }
    else
    {
        arb_ptr L, R;
        slong mid = lo + (hi - lo) / 2;
        L = _arb_vec_init(4);
        R = _arb_vec_init(4);
        bbb_mat_k(L, nu, z, lo, mid, wp);
        bbb_mat_k(R, nu, z, mid, hi, wp);
        arb_mul(M + 0, L + 0, R + 0, wp);
        arb_addmul(M + 0, L + 1, R + 2, wp);
        arb_mul(M + 1, L + 0, R + 1, wp);
        arb_addmul(M + 1, L + 1, R + 3, wp);
        arb_mul(M + 2, L + 2, R + 0, wp);
        arb_addmul(M + 2, L + 3, R + 2, wp);
        arb_mul(M + 3, L + 2, R + 1, wp);
        arb_addmul(M + 3, L + 3, R + 3, wp);
        _arb_vec_clear(L, 4);
        _arb_vec_clear(R, 4);
    }
}

/* the same for complex z: z [[0, 1], [-+1, 2 mu / z]] (- for J, Y, H,
   + for K) */
static void
bbb_mat_s(acb_ptr M, const acb_t nu, const acb_t z, slong lo, slong hi, int k, slong wp)
{
    if (hi - lo == 1)
    {
        acb_zero(M + 0);
        acb_set(M + 1, z);
        if (k)
            acb_set(M + 2, z);
        else
            acb_neg(M + 2, z);
        acb_sub_si(M + 3, nu, lo, ARF_PREC_EXACT);
        acb_mul_2exp_si(M + 3, M + 3, 1);
    }
    else
    {
        acb_ptr L, R;
        slong mid = lo + (hi - lo) / 2;
        L = _acb_vec_init(4);
        R = _acb_vec_init(4);
        bbb_mat_s(L, nu, z, lo, mid, k, wp);
        bbb_mat_s(R, nu, z, mid, hi, k, wp);
        acb_mul(M + 0, L + 0, R + 0, wp);
        acb_addmul(M + 0, L + 1, R + 2, wp);
        acb_mul(M + 1, L + 0, R + 1, wp);
        acb_addmul(M + 1, L + 1, R + 3, wp);
        acb_mul(M + 2, L + 2, R + 0, wp);
        acb_addmul(M + 2, L + 3, R + 2, wp);
        acb_mul(M + 3, L + 2, R + 1, wp);
        acb_addmul(M + 3, L + 3, R + 3, wp);
        _acb_vec_clear(L, 4);
        _acb_vec_clear(R, 4);
    }
}

/* the same for complex z, Re(z) > 0: K forward (it dominates I for
   all orders); Y = i (H2 - J) for Im(z) < 0, -i (H1 - J) for Im(z) > 0,
   with the Hankel function forward, which grows with the order there
   along the whole path (Im arccos(mu / z) has the sign of -Im(z) /
   Im(mu / z)), and J by the other methods (no limit formula at integer
   orders) */
static int
bbb_yk_int_rec_c(acb_t res, int kind, const acb_t nu, const acb_t z, slong prec)
{
    acb_t f, a, b, n, zm, j;
    acb_ptr M;
    slong wp, m;
    int ok = 0, neg, h2;

    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 40) >= 0)
        return 0;
    m = arf_get_si(arb_midref(acb_realref(nu)), ARF_RND_DOWN);
    neg = (m < 0);
    m = FLINT_ABS(m);
    if (m < 2)
        return 0;
    h2 = arf_sgn(arb_midref(acb_imagref(z))) < 0;

    wp = prec + 30 + 2 * FLINT_BIT_COUNT(m);
    acb_init(f); acb_init(a); acb_init(b); acb_init(n); acb_init(zm); acb_init(j);
    M = _acb_vec_init(4);

    acb_zero(n);
    if (kind == ACB_HYPGEOM_KIND_BESSEL_K)
    {
        acb_hypgeom_bessel_k(a, n, z, wp);
        acb_one(n);
        acb_hypgeom_bessel_k(b, n, z, wp);
    }
    else if (h2)
    {
        acb_hypgeom_bessel_h2(a, n, z, wp);
        acb_one(n);
        acb_hypgeom_bessel_h2(b, n, z, wp);
    }
    else
    {
        acb_hypgeom_bessel_h1(a, n, z, wp);
        acb_one(n);
        acb_hypgeom_bessel_h1(b, n, z, wp);
    }

    if (acb_is_finite(a) && acb_is_finite(b))
    {
        acb_set_si(n, m);
        bbb_mat_s(M, n, z, 0, m, kind == ACB_HYPGEOM_KIND_BESSEL_K, wp);
        acb_pow_ui(zm, z, m, wp);
        acb_mul(f, M + 0, a, wp);
        acb_addmul(f, M + 1, b, wp);
        acb_div(f, f, zm, wp);

        if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
        {
            acb_hypgeom_bessel_j(j, n, z, wp);
            acb_sub(f, f, j, wp);
            if (h2)
                acb_mul_onei(f, f);
            else
                acb_div_onei(f, f);
        }

        if (acb_rel_accuracy_bits(f) >= prec)
        {
            if (neg && (m & 1) && kind == ACB_HYPGEOM_KIND_BESSEL_Y)
                acb_neg(f, f);
            acb_set_round(res, f, prec);
            ok = 1;
        }
    }

    acb_clear(f); acb_clear(a); acb_clear(b); acb_clear(n); acb_clear(zm); acb_clear(j);
    _acb_vec_clear(M, 4);
    return ok;
}

/* Y_n(z) or K_n(z) of a large integer order n at exact z > 0 by the
   recurrence forward from the orders 0 and 1, stable for both at all
   orders (Y oscillates with J for orders below z and dominates it above;
   K dominates I): the products of the 2 x 2 matrices by binary splitting;
   0 if not applicable or short of the precision.  For the integer orders,
   where the series of the limit formulas (with the order as a series)
   cost much: Y_n(0.8 n), n = 180224, at 33220 bits took 22 s that way,
   0.15 s this way; n = 400000 at 10^5 bits 137 against 0.45 s. */
int
_acb_hypgeom_bessel_yk_int_rec(acb_t res, int kind, const acb_t nu, const acb_t z, slong prec)
{
    acb_t f, a, b, n;
    arb_ptr M;
    arb_t t, zm;
    slong wp, m;
    int ok = 0, neg;

    if ((kind != ACB_HYPGEOM_KIND_BESSEL_Y && kind != ACB_HYPGEOM_KIND_BESSEL_K)
        || !acb_is_exact(nu) || !acb_is_exact(z) || !acb_is_real(nu)
        || !acb_is_int(nu) || !arb_is_positive(acb_realref(z)))
        return 0;
    if (!acb_is_real(z))
        return bbb_yk_int_rec_c(res, kind, nu, z, prec);
    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 40) >= 0)
        return 0;
    m = arf_get_si(arb_midref(acb_realref(nu)), ARF_RND_DOWN);
    neg = (m < 0);
    m = FLINT_ABS(m);
    if (m < 2)
        return 0;

    wp = prec + 30 + 2 * FLINT_BIT_COUNT(m);
    acb_init(f); acb_init(a); acb_init(b); acb_init(n);
    arb_init(t); arb_init(zm);
    M = _arb_vec_init(4);

    acb_zero(n);
    if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
    {
        acb_hypgeom_bessel_y(a, n, z, wp);
        acb_one(n);
        acb_hypgeom_bessel_y(b, n, z, wp);
    }
    else
    {
        acb_hypgeom_bessel_k(a, n, z, wp);
        acb_one(n);
        acb_hypgeom_bessel_k(b, n, z, wp);
    }

    if (acb_is_finite(a) && acb_is_finite(b) && acb_is_real(a) && acb_is_real(b))
    {
        /* (F_m, F_(m+1)) = M (F_0, F_1) / z^m, the first row */
        arb_set_si(t, m);
        if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
            bbb_mat(M, t, acb_realref(z), 0, m, 0, wp);
        else
            bbb_mat_k(M, t, acb_realref(z), 0, m, wp);
        arb_pow_ui(zm, acb_realref(z), m, wp);
        arb_mul(t, M + 0, acb_realref(a), wp);
        arb_addmul(t, M + 1, acb_realref(b), wp);
        arb_div(t, t, zm, wp);
        acb_set_arb(f, t);

        if (acb_rel_accuracy_bits(f) >= prec)
        {
            /* Y_(-n) = (-1)^n Y_n, K_(-n) = K_n */
            if (neg && (m & 1) && kind == ACB_HYPGEOM_KIND_BESSEL_Y)
                acb_neg(f, f);
            acb_set_round(res, f, prec);
            ok = 1;
        }
    }

    acb_clear(f); acb_clear(a); acb_clear(b); acb_clear(n);
    arb_clear(t); arb_clear(zm);
    _arb_vec_clear(M, 4);
    return ok;
}

/* bbb_mat_s with the order nu + e as a series in e (length len): the
   entries of M as M + i len, i < 4 */
static void
bbb_mat_s_jet(acb_ptr M, const acb_t nu, const acb_t z, slong lo, slong hi, int k,
    slong len, slong wp)
{
    if (hi - lo == 1)
    {
        _acb_vec_zero(M, 4 * len);
        acb_set(M + len, z);
        if (k)
            acb_set(M + 2 * len, z);
        else
            acb_neg(M + 2 * len, z);
        acb_sub_si(M + 3 * len, nu, lo, ARF_PREC_EXACT);
        acb_mul_2exp_si(M + 3 * len, M + 3 * len, 1);
        if (len > 1)
            acb_set_si(M + 3 * len + 1, 2);
    }
    else
    {
        acb_ptr L, R, T;
        slong mid = lo + (hi - lo) / 2, i, j;
        L = _acb_vec_init(4 * len);
        R = _acb_vec_init(4 * len);
        T = _acb_vec_init(len);
        bbb_mat_s_jet(L, nu, z, lo, mid, k, len, wp);
        bbb_mat_s_jet(R, nu, z, mid, hi, k, len, wp);
        /* M_ij = L_i0 R_0j + L_i1 R_1j */
        for (i = 0; i < 2; i++)
            for (j = 0; j < 2; j++)
            {
                _acb_poly_mullow(M + (2 * i + j) * len, L + (2 * i) * len, len, R + j * len, len, len, wp);
                _acb_poly_mullow(T, L + (2 * i + 1) * len, len, R + (2 + j) * len, len, len, wp);
                _acb_vec_add(M + (2 * i + j) * len, M + (2 * i + j) * len, T, len, wp);
            }
        _acb_vec_clear(L, 4 * len);
        _acb_vec_clear(R, 4 * len);
        _acb_vec_clear(T, len);
    }
}

/* The jets in the order of Y_(n+e)(z), K_(n+e)(z) at a large integer n
   (length len), as _acb_hypgeom_bessel_yk_int_rec with the order as a
   series: from the jets at the orders 1 + e and 2 + e by the recurrence
   forward, whose matrices are polynomials in e.  Returns 0 if not
   applicable or short of the precision for some coefficient. */
int
_acb_hypgeom_bessel_yk_int_rec_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z,
    slong len, slong prec)
{
    acb_ptr M, a, b, f, t, j;
    acb_t n, zm;
    slong wp, m, i;
    int ok = 0, neg, h2, real;

    if ((kind != ACB_HYPGEOM_KIND_BESSEL_Y && kind != ACB_HYPGEOM_KIND_BESSEL_K)
        || !acb_is_exact(nu) || !acb_is_exact(z) || !acb_is_real(nu)
        || !acb_is_int(nu) || !arb_is_positive(acb_realref(z)) || len < 1)
        return 0;
    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 40) >= 0)
        return 0;
    m = arf_get_si(arb_midref(acb_realref(nu)), ARF_RND_DOWN);
    neg = (m < 0);
    m = FLINT_ABS(m);
    /* (for negative orders, Y_(-n-e) and K_(-n-e) are not the reflections
       of the jets at n: not here) */
    if (m < 3 || neg)
        return 0;
    real = acb_is_real(z);
    h2 = arf_sgn(arb_midref(acb_imagref(z))) < 0;

    wp = prec + 30 + 2 * FLINT_BIT_COUNT(m) + 4 * len;
    M = _acb_vec_init(4 * len);
    a = _acb_vec_init(len);
    b = _acb_vec_init(len);
    f = _acb_vec_init(len);
    t = _acb_vec_init(len);
    j = _acb_vec_init(len);
    acb_init(n); acb_init(zm);

    /* the start jets at the orders 1 and 2 (for complex z of the Hankel
       function that grows forward, Y = i (H2 - J) or -i (H1 - J); not at
       the order 0, where the jet of K by the series of the limit formula
       costs much: K_e(11264), len 3, 33300 bits 31 s, K_(1+e) 0.8 s) */
    for (i = 0; i < 2; i++)
    {
        acb_set_si(n, i + 1);
        if (kind == ACB_HYPGEOM_KIND_BESSEL_K)
            acb_hypgeom_bessel_k_jet(i ? b : a, n, z, len, 1, wp);
        else if (real)
            acb_hypgeom_bessel_y_jet(i ? b : a, n, z, len, 1, wp);
        else if (h2)
            acb_hypgeom_bessel_h2_jet(i ? b : a, n, z, len, 1, wp);
        else
            acb_hypgeom_bessel_h1_jet(i ? b : a, n, z, len, 1, wp);
    }

    if (_acb_vec_is_finite(a, len) && _acb_vec_is_finite(b, len))
    {
        acb_set_si(n, m);
        bbb_mat_s_jet(M, n, z, 0, m - 1, kind == ACB_HYPGEOM_KIND_BESSEL_K, len, wp);
        _acb_poly_mullow(f, M, len, a, len, len, wp);
        _acb_poly_mullow(t, M + len, len, b, len, len, wp);
        _acb_vec_add(f, f, t, len, wp);
        acb_pow_ui(zm, z, m - 1, wp);
        acb_inv(zm, zm, wp);
        _acb_vec_scalar_mul(f, f, len, zm, wp);

        if (kind == ACB_HYPGEOM_KIND_BESSEL_Y && !real)
        {
            acb_hypgeom_bessel_j_jet(j, n, z, len, 1, wp);
            _acb_vec_sub(f, f, j, len, wp);
            for (i = 0; i < len; i++)
            {
                if (h2)
                    acb_mul_onei(f + i, f + i);
                else
                    acb_div_onei(f + i, f + i);
            }
        }

        ok = 1;
        for (i = 0; i < len && ok; i++)
            ok = acb_rel_accuracy_bits(f + i) >= prec;
        if (ok)
        {
            if (real)
                for (i = 0; i < len; i++)
                    arb_zero(acb_imagref(f + i));
            for (i = 0; i < len; i++)
                acb_set_round(res + i, f + i, prec);
        }
    }

    _acb_vec_clear(M, 4 * len);
    _acb_vec_clear(a, len);
    _acb_vec_clear(b, len);
    _acb_vec_clear(f, len);
    _acb_vec_clear(t, len);
    _acb_vec_clear(j, len);
    acb_clear(n); acb_clear(zm);
    return ok;
}

/* J or Y at an exact z in the band of a turning point at high
   precision, by the recurrence in the order; 0 if not applicable.  For
   real z of few bits, only for nu >= 20 prec (below, the series by binary
   splitting does as well, see bbb_base); for complex data of few bits
   also below, where the series cancels by about |z| bits and takes
   1/Gamma(nu + 1) at a complex order to that precision (J_nu(z), nu ~
   2^20 (11 + 3i) / 8, z ~ nu + 2 nu^(1/3), at 332193 bits: 347 s and 3.9
   GB that way, the Stirling series at 1.6 10^6 bits, 126 s and 47 MB by
   the recurrence; nu ~ 2^18 at 10^5 bits 21 -> 3.3 s); for z of many bits at any nu
   (the caller leaves nu of few bits to the bit-burst algorithm, whose
   start values come from here): J_nu(z), nu ~ 386488, z ~ 419374 (z ~
   1.085 nu), both of 33220 bits, at 33220 bits took 16.6 s, against
   over 5 minutes by the series (cancelling some 10^6 bits) and 7
   minutes by the quadrature */
int
_acb_hypgeom_bessel_jy_band(acb_t res, int kind, const acb_t nu, const acb_t z, slong prec)
{
    acb_t f, g;
    slong m, wp = prec + 30;
    int back, ok = 0;

    if (!acb_is_exact(nu) || !acb_is_exact(z)
        || (acb_bits(z) < 256 && arf_cmpabs_ui(arb_midref(acb_realref(nu)), 20 * wp) < 0
            && (acb_is_real(nu) && acb_is_real(z))))
        return 0;

    acb_init(f);
    acb_init(g);

    if (kind == ACB_HYPGEOM_KIND_BESSEL_Y && wp >= 20000 && !(acb_is_real(nu) && acb_is_real(z)))
    {
        if (bbb_y_band_c(f, g, nu, z, wp, 0) && acb_rel_accuracy_bits(f) >= prec - 10)
        {
            acb_set_round(res, f, prec);
            ok = 1;
        }
        acb_clear(f);
        acb_clear(g);
        return ok;
    }

    m = bbb_band_shift(&back, kind, nu, z, wp, 0);
    if (m <= 0)
    {
        acb_clear(f);
        acb_clear(g);
        return 0;
    }

    if (bbb_base_band(f, g, kind, nu, z, m, back, wp)
        && acb_rel_accuracy_bits(f) >= prec - 10)
    {
        acb_set_round(res, f, prec);
        ok = 1;
    }
    acb_clear(f);
    acb_clear(g);
    return ok;
}

/* f and f' = (nu/z) f - s f_(nu+1) (s = -1 for I, else 1), unscaled */
static void
bbb_base(acb_t f, acb_t f1, int kind, const acb_t nu, const acb_t z, slong wp)
{
    acb_t nu1, g;
    slong m;
    int back;

    acb_init(nu1);
    acb_init(g);
    acb_add_ui(nu1, nu, 1, wp);

    m = bbb_band_shift(&back, kind, nu, z, wp, 1);

    /* (complex Y: by the Hankel function and J, see bbb_y_band_c) */
    if (kind == ACB_HYPGEOM_KIND_BESSEL_Y && wp >= 20000 && !(acb_is_real(nu) && acb_is_real(z))
        && bbb_y_band_c(f, g, nu, z, wp, 1))
        m = -1;

    /* (in the band of a turning point at high precision: for nu < 20 wp
       the other methods first if they do without the quadrature (the
       series), as measured: J_nu, Y_nu, nu ~ 10^6, at z ~ 0.8 nu to
       1.05 nu took 2.7 to 4.2 s, 6.3 to 16 s at 10^5 bits that way,
       2.4 to 11 and 1.7 to 2.1 times longer by the recurrence; at 33220
       bits 2.8 and 16 s against 0.8 and 2.0 s by the recurrence, and nu
       ~ 5 10^6 at 2 10^5 bits 15 and 73 s by the recurrence, the series
       failing after 12 and 54 s; for complex data the recurrence first:
       J_nu(z), nu ~ 2^17 (11 + 3i) / 8, z ~ nu + 700 of few bits, at 33220
       bits 30 s by the series, 0.5 s by the recurrence backward) */
    if (m > 0 && arf_cmpabs_ui(arb_midref(acb_realref(nu)), 20 * wp) < 0
        && acb_is_real(nu) && acb_is_real(z))
    {
        /* (without the quadrature, see impl.h) */
        _acb_hypgeom_bessel_flags(f, kind, 0, nu, z, wp, ACB_HYPGEOM_BESSEL_NOQUAD);
        _acb_hypgeom_bessel_flags(g, kind, 0, nu1, z, wp, ACB_HYPGEOM_BESSEL_NOQUAD);
        if (acb_rel_accuracy_bits(f) >= wp - 40 && acb_rel_accuracy_bits(g) >= wp - 40)
            m = -1;
    }
    if (m == 0 || (m > 0 && !bbb_base_band(f, g, kind, nu, z, m, back, wp)))
    {
        switch (kind)
        {
            case ACB_HYPGEOM_KIND_BESSEL_J:
                acb_hypgeom_bessel_j(f, nu, z, wp);
                acb_hypgeom_bessel_j(g, nu1, z, wp);
                break;
            case ACB_HYPGEOM_KIND_BESSEL_Y:
                acb_hypgeom_bessel_y(f, nu, z, wp);
                acb_hypgeom_bessel_y(g, nu1, z, wp);
                break;
            case ACB_HYPGEOM_KIND_BESSEL_I:
                acb_hypgeom_bessel_i(f, nu, z, wp);
                acb_hypgeom_bessel_i(g, nu1, z, wp);
                acb_neg(g, g);
                break;
            default:  /* K */
                acb_hypgeom_bessel_k(f, nu, z, wp);
                acb_hypgeom_bessel_k(g, nu1, z, wp);
                break;
        }
    }

    acb_div(f1, nu, z, wp);
    acb_mul(f1, f1, f, wp);
    acb_sub(f1, f1, g, wp);

    acb_clear(nu1);
    acb_clear(g);
}

/* P = z^(-nu) e^(lambda z) = exp(lambda z - nu log z), with the
   argument to wp bits after the binary point */
/* the bits of the exponent of bbb_factor beyond wp; nubits the bits of
   nu (those of the numerator and denominator of a rational order) */
static slong
bbb_factor_extra(slong nubits, const acb_t nu, const acb_t z, slong wp)
{
    slong xp = 8 + FLINT_MAX(nubits, 0)
        + FLINT_MAX(FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(nu))),
                              arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(nu)))), 0)
        + FLINT_MAX(FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(z))),
                              arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(z)))), 0);
    return FLINT_MIN(xp, 4 * wp);
}

static void
bbb_factor_bits(acb_t P, slong nubits, const acb_t nu, const acb_t z, int osc, slong wp)
{
    acb_t t;
    slong xp;

    xp = wp + bbb_factor_extra(nubits, nu, z, wp);

    acb_init(t);
    acb_log(t, z, xp);
    acb_mul(t, t, nu, xp);
    if (osc)
        acb_mul_onei(P, z);
    else
        acb_set(P, z);
    acb_sub(t, P, t, xp);
    acb_exp(P, t, wp);
    acb_clear(t);
}

static void
bbb_factor(acb_t P, const acb_t nu, const acb_t z, int osc, slong wp)
{
    acb_t t;
    slong xp;

    xp = 8 + FLINT_MAX(acb_bits(nu), 0)
        + FLINT_MAX(FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(nu))),
                              arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(nu)))), 0)
        + FLINT_MAX(FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(z))),
                              arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(z)))), 0);
    xp = wp + FLINT_MIN(xp, 4 * wp);

    acb_init(t);
    acb_log(t, z, xp);
    acb_mul(t, t, nu, xp);
    if (osc)
        acb_mul_onei(P, z);
    else
        acb_set(P, z);
    acb_sub(t, P, t, xp);
    acb_exp(P, t, wp);
    acb_clear(t);
}

/* f and f' at z for the rational order q by contexts for q and q + 1
   (z of few bits: these take the series or the expansion) */
static void
bbb_base_q(acb_t f, acb_t f1, int kind, const fmpqi_t q, const acb_t nu, const acb_t z, slong wp)
{
    acb_hypgeom_bessel_ctx_t c0, c1;
    fmpqi_t q1;
    acb_t g;

    acb_init(g);
    fmpqi_init(q1);
    fmpqi_set(q1, q);
    fmpz_add(fmpzi_realref(fmpqi_numref(q1)), fmpzi_realref(fmpqi_numref(q1)), fmpqi_denref(q1));
    acb_hypgeom_bessel_ctx_init_fmpqi(c0, q);
    acb_hypgeom_bessel_ctx_init_fmpqi(c1, q1);

    switch (kind)
    {
        case ACB_HYPGEOM_KIND_BESSEL_J:
            acb_hypgeom_bessel_j_ctx(f, c0, z, wp);
            acb_hypgeom_bessel_j_ctx(g, c1, z, wp);
            break;
        case ACB_HYPGEOM_KIND_BESSEL_Y:
            acb_hypgeom_bessel_y_ctx(f, c0, z, wp);
            acb_hypgeom_bessel_y_ctx(g, c1, z, wp);
            break;
        case ACB_HYPGEOM_KIND_BESSEL_I:
            acb_hypgeom_bessel_i_ctx(f, c0, z, wp);
            acb_hypgeom_bessel_i_ctx(g, c1, z, wp);
            acb_neg(g, g);
            break;
        default:  /* K */
            acb_hypgeom_bessel_k_ctx(f, c0, z, wp);
            acb_hypgeom_bessel_k_ctx(g, c1, z, wp);
            break;
    }

    acb_div(f1, nu, z, wp);
    acb_mul(f1, f1, f, wp);
    acb_sub(f1, f1, g, wp);

    acb_hypgeom_bessel_ctx_clear(c0);
    acb_hypgeom_bessel_ctx_clear(c1);
    fmpqi_clear(q1);
    acb_clear(g);
}

/* f = F_nu(z) and, if res1 is not NULL, f' = F_nu'(z) = G' / P + (nu / z
   - lambda) f, from the same steps (the Airy functions take both); with
   kind ACB_HYPGEOM_KIND_BESSEL_JY (unscaled), F = J + i Y (the Hankel
   function of the first kind), whose real and imaginary parts at real
   nu and z > 0 are J and Y.  For
   the rational order of a context (nu one of its orders), Kummer's
   parameters nu + 1/2 = A / (2 d) and 2 nu + 1 = 2 A / (2 d) with
   A = 2 p + d for nu = p / d: the steps with _acb_hypgeom_kummer_bb_q,
   the order elsewhere as a ball of guard bits beyond those of the
   factor P. */
int
_acb_hypgeom_bessel_bb2_ctx(acb_t res, acb_t res1, int kind, int scaled, const acb_t nu0,
    const acb_t z, slong prec, acb_hypgeom_bessel_ctx_struct * ctx)
{
    acb_t z0, f, f1, P, t, a, b, c, nuq;
    fmpqi_t q;
    slong wp, r, nubits = -1;
    ulong d = 1;
    int ok = 0, osc, cut, rational;
    acb_srcptr nu = nu0;

    if (kind != ACB_HYPGEOM_KIND_BESSEL_J && kind != ACB_HYPGEOM_KIND_BESSEL_Y
        && kind != ACB_HYPGEOM_KIND_BESSEL_I && kind != ACB_HYPGEOM_KIND_BESSEL_K
        && !(kind == ACB_HYPGEOM_KIND_BESSEL_JY && !scaled))
        return 0;

    if (!acb_is_exact(z))
        return 0;

    fmpqi_init(q);
    acb_init(nuq);
    rational = !acb_is_exact(nu0) && _acb_hypgeom_bessel_ctx_fmpqi(q, ctx, nu0) != 0
        && fmpz_cmp_ui(fmpqi_denref(q), UWORD(1) << (FLINT_BITS / 2 - 2)) < 0;

    if (!acb_is_exact(nu0) && !rational)
    {
        fmpqi_clear(q);
        acb_clear(nuq);
        return 0;
    }

    wp = prec + 30;

    if (rational)
    {
        /* (the order as a ball to the bits of the factor P and 64 more;
           the bits of the order those of q) */
        slong xp;
        nubits = FLINT_MAX(fmpzi_bits(fmpqi_numref(q)), fmpz_bits(fmpqi_denref(q)));
        xp = wp + 64 + bbb_factor_extra(nubits, nu0, z, wp);
        d = fmpz_get_ui(fmpqi_denref(q));
        arb_set_fmpz(acb_realref(nuq), fmpzi_realref(fmpqi_numref(q)));
        arb_set_fmpz(acb_imagref(nuq), fmpzi_imagref(fmpqi_numref(q)));
        acb_div_ui(nuq, nuq, d, xp);
        nu = nuq;
    }

    osc = (kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_Y
        || kind == ACB_HYPGEOM_KIND_BESSEL_JY);
    cut = !((kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_I)
        && !rational && acb_is_int(nu));

    acb_init(z0);
    r = _acb_hypgeom_bb_start(z0, z, cut, 3.0 * ACB_HYPGEOM_ABS_D(nu));
    if (r == 0)
    {
        acb_clear(z0);
        fmpqi_clear(q);
        acb_clear(nuq);
        return 0;
    }

    acb_init(f); acb_init(f1); acb_init(P); acb_init(t);
    acb_init(a); acb_init(b); acb_init(c);

    /* G(z_0) = P f, G'(z_0) = P (f' - (nu / z_0 - lambda) f) */
    if (kind == ACB_HYPGEOM_KIND_BESSEL_JY)
    {
        /* H = J + i Y: one solution, the steps transport both */
        if (rational)
        {
            bbb_base_q(f, f1, ACB_HYPGEOM_KIND_BESSEL_J, q, nu, z0, wp);
            bbb_base_q(a, b, ACB_HYPGEOM_KIND_BESSEL_Y, q, nu, z0, wp);
        }
        else
        {
            bbb_base(f, f1, ACB_HYPGEOM_KIND_BESSEL_J, nu, z0, wp);
            bbb_base(a, b, ACB_HYPGEOM_KIND_BESSEL_Y, nu, z0, wp);
        }
        acb_mul_onei(a, a);
        acb_mul_onei(b, b);
        acb_add(f, f, a, wp);
        acb_add(f1, f1, b, wp);
    }
    else if (rational)
        bbb_base_q(f, f1, kind, q, nu, z0, wp);
    else
        bbb_base(f, f1, kind, nu, z0, wp);
    if (rational)
        bbb_factor_bits(P, nubits, nu, z0, osc, wp);
    else
        bbb_factor(P, nu, z0, osc, wp);
    acb_div(t, nu, z0, wp);
    if (osc)
        arb_sub_ui(acb_imagref(t), acb_imagref(t), 1, wp);
    else
        acb_sub_ui(t, t, 1, wp);
    acb_submul(f1, t, f, wp);
    acb_mul(f, f, P, wp);
    acb_mul(f1, f1, P, wp);

    /* a = nu + 1/2, b = 2 nu + 1, c = 2 lambda (for the rational order
       the numerators over 2 d) */
    if (rational)
    {
        arb_set_fmpz(acb_realref(a), fmpzi_realref(fmpqi_numref(q)));
        arb_set_fmpz(acb_imagref(a), fmpzi_imagref(fmpqi_numref(q)));
        acb_mul_2exp_si(a, a, 1);
        acb_add_ui(a, a, d, ARF_PREC_EXACT);
        d = 2 * d;
    }
    else
    {
        acb_one(t);
        acb_mul_2exp_si(t, t, -1);
        acb_add(a, nu, t, ARF_PREC_EXACT);
    }
    acb_mul_2exp_si(b, a, 1);
    acb_zero(c);
    if (osc)
        arb_set_si(acb_imagref(c), 2);
    else
        arb_set_si(acb_realref(c), 2);

    if (acb_is_finite(f) && acb_is_finite(f1)
        && _acb_hypgeom_kummer_bb_q(f, f1, a, b, d, c, z0, r, z, wp))
    {
        /* f = G / P(z), with the scaling */
        if (rational)
            bbb_factor_bits(P, nubits, nu, z, osc, wp);
        else
            bbb_factor(P, nu, z, osc, wp);
        acb_div(f, f, P, wp);
        if (res1 != NULL)
        {
            /* f' = G' / P + (nu / z - lambda) f */
            acb_div(f1, f1, P, wp);
            acb_div(t, nu, z, wp);
            if (osc)
                arb_sub_ui(acb_imagref(t), acb_imagref(t), 1, wp);
            else
                acb_sub_ui(t, t, 1, wp);
            acb_addmul(f1, t, f, wp);
        }

        if (scaled)
        {
            if (kind == ACB_HYPGEOM_KIND_BESSEL_I)
                acb_neg(t, z);
            else
                acb_set(t, z);
            acb_exp(t, t, wp);
            acb_mul(f, f, t, wp);
            if (res1 != NULL)
                acb_mul(f1, f1, t, wp);
        }

        ok = (acb_rel_accuracy_bits(f) >= prec - 10);
        if (ok && res1 != NULL)
            ok = acb_is_finite(f1);
        if (ok)
        {
            acb_set_round(res, f, prec);
            if (res1 != NULL)
                acb_set_round(res1, f1, prec);
        }
    }

    acb_clear(z0); acb_clear(f); acb_clear(f1); acb_clear(P); acb_clear(t);
    acb_clear(a); acb_clear(b); acb_clear(c);
    fmpqi_clear(q);
    acb_clear(nuq);
    return ok;
}

int
_acb_hypgeom_bessel_bb2(acb_t res, acb_t res1, int kind, int scaled, const acb_t nu,
    const acb_t z, slong prec)
{
    return _acb_hypgeom_bessel_bb2_ctx(res, res1, kind, scaled, nu, z, prec, NULL);
}

int
_acb_hypgeom_bessel_bb(acb_t res, int kind, int scaled, const acb_t nu,
    const acb_t z, slong prec)
{
    return _acb_hypgeom_bessel_bb2_ctx(res, NULL, kind, scaled, nu, z, prec, NULL);
}

/*
    The jets in the order: nu = nu_0 + e as a series, by the same Taylor
    steps with a = nu_0 + 1/2 + e, b = 2 nu_0 + 1 + 2e
    (_acb_hypgeom_kummer_bb_jet).  The jets of f and f' at the starting
    point by the other methods (acb_hypgeom_bessel_*_jet with z as a
    series of length 2), P(e) = z^(-nu_0) e^(lambda z) exp(-e log z).
*/
int
_acb_hypgeom_bessel_bb_jet(acb_ptr res, int kind, const acb_t nu,
    const acb_t z, slong len, slong prec)
{
    acb_t z0, P, t, c, L;
    acb_ptr F, f, f1, E, u, a, b;
    slong wp, r, k;
    int ok = 0, osc;

    if (kind != ACB_HYPGEOM_KIND_BESSEL_J && kind != ACB_HYPGEOM_KIND_BESSEL_Y
        && kind != ACB_HYPGEOM_KIND_BESSEL_I && kind != ACB_HYPGEOM_KIND_BESSEL_K)
        return 0;
    if (len < 1 || !acb_is_exact(nu) || !acb_is_exact(z))
        return 0;

    osc = (kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_Y);

    acb_init(z0);
    r = _acb_hypgeom_bb_start(z0, z, 1, 3.0 * ACB_HYPGEOM_ABS_D(nu));
    if (r == 0)
    {
        acb_clear(z0);
        return 0;
    }

    acb_init(P); acb_init(t); acb_init(c); acb_init(L);
    F = _acb_vec_init(2 * len);
    f = _acb_vec_init(len);
    f1 = _acb_vec_init(len);
    E = _acb_vec_init(len);
    u = _acb_vec_init(len);
    a = _acb_vec_init(2);
    b = _acb_vec_init(2);
    wp = prec + 2 * len + 30;

    /* f, f' at z_0 (F[2 j + k]: e^j, (z - z_0)^k) */
    switch (kind)
    {
        case ACB_HYPGEOM_KIND_BESSEL_J:
            acb_hypgeom_bessel_j_jet(F, nu, z0, len, 2, wp); break;
        case ACB_HYPGEOM_KIND_BESSEL_Y:
            acb_hypgeom_bessel_y_jet(F, nu, z0, len, 2, wp); break;
        case ACB_HYPGEOM_KIND_BESSEL_I:
            acb_hypgeom_bessel_i_jet(F, nu, z0, len, 2, wp); break;
        default:
            acb_hypgeom_bessel_k_jet(F, nu, z0, len, 2, wp); break;
    }
    for (k = 0; k < len; k++)
    {
        acb_swap(f + k, F + 2 * k);
        acb_swap(f1 + k, F + 2 * k + 1);
    }
    if (!_acb_vec_is_finite(f, len) || !_acb_vec_is_finite(f1, len))
        goto cleanup;

    /* G = P f, G' = P (f' - ((nu_0 + e) / z_0 - lambda) f) */
    acb_div(t, nu, z0, wp);
    if (osc)
        arb_sub_ui(acb_imagref(t), acb_imagref(t), 1, wp);
    else
        acb_sub_ui(t, t, 1, wp);
    _acb_vec_scalar_mul(u, f, len, t, wp);
    _acb_vec_sub(f1, f1, u, len, wp);
    if (len > 1)
    {
        acb_inv(t, z0, wp);
        _acb_vec_scalar_mul(u, f, len - 1, t, wp);
        _acb_vec_sub(f1 + 1, f1 + 1, u, len - 1, wp);
    }

    bbb_factor(P, nu, z0, osc, wp);
    acb_log(L, z0, wp);
    acb_neg(L, L);
    acb_set(E, P);
    for (k = 1; k < len; k++)
    {
        acb_mul(E + k, E + k - 1, L, wp);
        acb_div_ui(E + k, E + k, k, wp);
    }
    _acb_poly_mullow(u, E, len, f, len, len, wp);
    _acb_vec_swap(f, u, len);
    _acb_poly_mullow(u, E, len, f1, len, len, wp);
    _acb_vec_swap(f1, u, len);

    /* a = nu + 1/2 + e, b = 2 nu + 1 + 2 e, c = 2 lambda */
    acb_one(t);
    acb_mul_2exp_si(t, t, -1);
    acb_add(a, nu, t, ARF_PREC_EXACT);
    acb_one(a + 1);
    acb_mul_2exp_si(b, a, 1);
    acb_set_si(b + 1, 2);
    if (osc)
        acb_onei(c);
    else
        acb_one(c);
    acb_mul_2exp_si(c, c, 1);

    if (_acb_hypgeom_kummer_bb_jet(f, f1, a, b, c, z0, r, z, len, wp))
    {
        /* f = G / P(z) = G z^(nu_0) e^(-lambda z) exp(e log z) */
        bbb_factor(P, nu, z, osc, wp);
        acb_inv(P, P, wp);
        acb_log(L, z, wp);
        acb_set(E, P);
        for (k = 1; k < len; k++)
        {
            acb_mul(E + k, E + k - 1, L, wp);
            acb_div_ui(E + k, E + k, k, wp);
        }
        _acb_poly_mullow(res, E, len, f, len, len, wp);

        if (acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
            for (k = 0; k < len; k++)
                arb_zero(acb_imagref(res + k));

        ok = 1;
        for (k = 0; k < len && ok; k++)
        {
            ok = (acb_rel_accuracy_bits(res + k) >= prec - 10);
            acb_set_round(res + k, res + k, prec);
        }
    }

cleanup:
    acb_clear(z0); acb_clear(P); acb_clear(t); acb_clear(c); acb_clear(L);
    _acb_vec_clear(F, 2 * len);
    _acb_vec_clear(f, len);
    _acb_vec_clear(f1, len);
    _acb_vec_clear(E, len);
    _acb_vec_clear(u, len);
    _acb_vec_clear(a, 2);
    _acb_vec_clear(b, 2);
    return ok;
}

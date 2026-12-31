/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5.2

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The Euler integrals of the confluent and Gauss hypergeometric
   functions for complex parameters and argument, along paths of
   steepest descent (exp_log_integration.c). */

#include <math.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "acb_poly.h"

int
_acb_hypgeom_1f1_integral(acb_t res, const acb_t a1, const acb_t ba1, const acb_t z, slong prec)
{
    acb_struct mu[2];
    acb_t al[2], be[2], dir;
    int ok;

    acb_init(al[0]); acb_init(al[1]); acb_init(be[0]); acb_init(be[1]); acb_init(dir);

    /* t^a1 (1 - t)^ba1 */
    acb_one(be[0]);
    acb_one(al[1]);
    acb_set_si(be[1], -1);
    mu[0] = *a1;
    mu[1] = *ba1;

    {
        acb_struct alv[2], bev[2];
        alv[0] = *al[0]; alv[1] = *al[1];
        bev[0] = *be[0]; bev[1] = *be[1];
        ok = _acb_hypgeom_integrate_exp_log(res, dir, z, mu, alv, bev, 2, 0, 1, 0, -INFINITY, prec);
    }

    acb_clear(al[0]); acb_clear(al[1]); acb_clear(be[0]); acb_clear(be[1]); acb_clear(dir);
    return ok;
}

/* the bits of the largest parameter beyond 2^16: extra precision for
   the gamma functions */
static slong
euler_extra_bits(const acb_t a, const acb_t b)
{
    mag_t m, t;
    slong e;

    mag_init(m);
    mag_init(t);
    acb_get_mag(m, a);
    acb_get_mag(t, b);
    mag_max(m, m, t);
    e = (mag_is_zero(m) || mag_is_inf(m)) ? 0 : MAG_EXP(m);
    mag_clear(m);
    mag_clear(t);
    return FLINT_MIN(FLINT_MAX(e - 16, 0), 2000);
}

/* the bits of the logarithm of a product of gamma functions and powers
   with the parameters a, b, c (of the order of x log(x) for the largest
   one): extra precision for its exponential, and for an argument which
   is computed and is raised to such a power */
static slong
euler_log_bits(const acb_t a, const acb_t b, const acb_t c)
{
    mag_t m, t;
    slong e;

    mag_init(m);
    mag_init(t);
    acb_get_mag(m, a);
    acb_get_mag(t, b);
    mag_max(m, m, t);
    acb_get_mag(t, c);
    mag_max(m, m, t);
    e = (mag_is_zero(m) || mag_is_inf(m)) ? 0 : MAG_EXP(m);
    mag_clear(m);
    mag_clear(t);
    return FLINT_MIN(FLINT_MAX(e, 0), 2000) + 6;
}

/* For -pi < theta < pi and |theta + arg(z)| < pi / 2,

       Gamma(a) U(a, b, z) = int_0^(inf e^(i theta)) e^(-z t) t^(a-1) (1 + t)^(b-a-1) dt

   (the rotation of the contour from the positive real axis does not
   cross the singular point -1), where arg(z) is not restricted to the
   principal range: this computes Gamma(a) U(a, b, z e^(rot pi i)) for
   rot = 0, 1, -1.  The direction is chosen among Gaussian integers,
   closest to the direction of the steepest decay.  On the cut of U,
   z is taken to have the argument pi. */
static int
u_integral(acb_t res, const acb_t a1, const acb_t ba1, const acb_t z, int rot, slong prec)
{
    static const int dirs[15][2] = { { 1, 0 }, { 1, 1 }, { 0, 1 }, { -1, 1 }, { 1, -1 }, { 0, -1 }, { -1, -1 },
        { 2, 1 }, { 1, 2 }, { -1, 2 }, { -2, 1 }, { 2, -1 }, { 1, -2 }, { -1, -2 }, { -2, -1 } };
    const double pi = 3.14159265358979323846;
    acb_struct mu[2], alv[2], bev[2];
    acb_t al[2], be[2], dir, mz;
    arb_t t, u;
    double zr, zi, az, best = 0.3;
    int ok, i, bi = -1;

    if (!acb_is_finite(z))
        return 0;

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    az = atan2(zi, zr) + rot * pi;
    for (i = 0; i < (rot == 0 ? 7 : 15); i++)
    {
        double s = az + atan2(dirs[i][1], dirs[i][0]);
        if (fabs(s) < 0.5 * pi && cos(s) > best + 1e-9)
        {
            best = cos(s);
            bi = i;
        }
    }
    if (bi < 0)
        return 0;

    acb_init(al[0]); acb_init(al[1]); acb_init(be[0]); acb_init(be[1]); acb_init(dir); acb_init(mz);
    arb_init(t); arb_init(u);

    acb_set_si_si(dir, dirs[bi][0], dirs[bi][1]);

    /* |theta + arg(z) + rot pi| < pi / 2 */
    acb_arg(t, z, 64);
    acb_arg(u, dir, 64);
    arb_add(t, t, u, 64);
    arb_const_pi(u, 64);
    arb_mul_si(u, u, rot, 64);
    arb_add(t, t, u, 64);
    arb_abs(t, t);
    arb_const_pi(u, 64);
    arb_mul_2exp_si(u, u, -1);
    ok = arb_lt(t, u);

    if (ok)
    {
        acb_one(be[0]);
        acb_one(al[1]);
        acb_one(be[1]);
        mu[0] = *a1;
        mu[1] = *ba1;
        alv[0] = *al[0]; alv[1] = *al[1];
        bev[0] = *be[0]; bev[1] = *be[1];
        /* exp(-z e^(rot pi i) t) */
        if (rot == 0)
            acb_neg(mz, z);
        else
            acb_set(mz, z);
        ok = _acb_hypgeom_integrate_exp_log(res, dir, mz, mu, alv, bev, 2, 0, -1, 1, -INFINITY, prec);
    }

    acb_clear(al[0]); acb_clear(al[1]); acb_clear(be[0]); acb_clear(be[1]); acb_clear(dir); acb_clear(mz);
    arb_clear(t); arb_clear(u);
    return ok;
}

int
_acb_hypgeom_u_integral(acb_t res, const acb_t a1, const acb_t ba1, const acb_t z, slong prec)
{
    return u_integral(res, a1, ba1, z, 0, prec);
}

/* The functions with Re(b - a) >= 1 and z in the right half-plane, for
   any a, from two integrals: with

       I(+-) = Gamma(b - a) U(b - a, b, z e^(+-pi i))
             = int e^(z t) t^(b-a-1) (1 + t)^(a-1) dt

   over rays from 0 to infinity passing below and above -1,

       M(a, b, z) / Gamma(b) = e^z Gamma(1 - a) / (2 pi i Gamma(b - a))
                                 (e^(pi i b) I(+) - e^(-pi i b) I(-)),

       U(a, b, z) = e^z Gamma(1 - a) / (2 pi i)
                        (e^(pi i (b - a)) I(+) - e^(-pi i (b - a)) I(-))

   (the connection formulas [DLMF 13.2.41] with both signs, without the
   term U(a, b, z) and without the left-hand side respectively).  The
   integral of the first kind does not exist for Re(a) <= 0.  The two
   terms are of the size of the function where it oscillates (they are
   conjugates for real a, b and z > 0); they cancel where the function
   is recessive, for U with z > 0 beyond the turning point. */
static int
_acb_hypgeom_2u_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    int which, int regularized, slong prec)
{
    acb_t t, u, a1, ba1, Ip, Im;
    slong wp = prec + 10 + euler_extra_bits(a, b);
    int ok, real;

    acb_init(t);
    acb_init(u);
    acb_init(a1);
    acb_init(ba1);
    acb_init(Ip);
    acb_init(Im);

    /* the exponents of t and of 1 + t */
    acb_sub(a1, b, a, wp);
    acb_sub_ui(a1, a1, 1, wp);
    acb_sub_ui(ba1, a, 1, wp);

    real = acb_is_real(a) && acb_is_real(b) && acb_is_real(z);

    ok = acb_is_finite(z) && acb_is_finite(a1) && acb_is_finite(ba1)
        && arb_is_nonnegative(acb_realref(a1)) && arb_is_positive(acb_realref(z));
    ok = ok && u_integral(Ip, a1, ba1, z, 1, prec);

    if (ok)
    {
        if (real)
            acb_conj(Im, Ip);
        else
            ok = u_integral(Im, a1, ba1, z, -1, prec);
    }

    if (ok)
    {
        /* e^(pi i s) I(+) - e^(-pi i s) I(-), s = b or b - a */
        if (which == 0)
            acb_set(u, b);
        else
            acb_sub(u, b, a, wp);

        acb_exp_pi_i(t, u, wp);
        acb_mul(Ip, Ip, t, wp);
        acb_neg(u, u);
        acb_exp_pi_i(t, u, wp);
        acb_mul(Im, Im, t, wp);
        acb_sub(Ip, Ip, Im, wp);

        /* e^z Gamma(1 - a) / (2 pi i) */
        acb_exp(t, z, wp);
        acb_mul(Ip, Ip, t, wp);
        acb_sub_ui(t, a, 1, wp);
        acb_neg(t, t);
        acb_gamma(t, t, wp);
        acb_mul(Ip, Ip, t, wp);
        acb_const_pi(t, wp);
        acb_mul_onei(t, t);
        acb_mul_2exp_si(t, t, 1);
        acb_div(Ip, Ip, t, wp);

        if (which == 0)
        {
            acb_sub(t, b, a, wp);
            acb_rgamma(t, t, wp);
            acb_mul(Ip, Ip, t, wp);

            if (!regularized)
            {
                acb_gamma(t, b, wp);
                acb_mul(Ip, Ip, t, wp);
            }
        }

        /* (real on the real line) */
        if (real)
            arb_zero(acb_imagref(Ip));

        ok = acb_is_finite(Ip);
        if (ok)
            acb_set(res, Ip);
    }

    acb_clear(t);
    acb_clear(u);
    acb_clear(a1);
    acb_clear(ba1);
    acb_clear(Ip);
    acb_clear(Im);
    return ok;
}

int
_acb_hypgeom_2f1_integral(acb_t res, const acb_t b1, const acb_t cb1, const acb_t nega,
    const acb_t z, slong prec)
{
    acb_struct mu[3], alv[3], bev[3];
    acb_t al[3], be[3], dir, zero;
    int ok, j;

    acb_init(zero);
    for (j = 0; j < 3; j++)
    {
        acb_init(al[j]);
        acb_init(be[j]);
    }
    acb_init(dir);

    /* t^b1 (1 - t)^cb1 (1 - z t)^nega */
    acb_one(be[0]);
    acb_one(al[1]);
    acb_set_si(be[1], -1);
    acb_one(al[2]);
    acb_neg(be[2], z);
    mu[0] = *b1;
    mu[1] = *cb1;
    mu[2] = *nega;
    for (j = 0; j < 3; j++)
    {
        alv[j] = *al[j];
        bev[j] = *be[j];
    }

    ok = _acb_hypgeom_integrate_exp_log(res, dir, zero, mu, alv, bev, 3, 0, 1, 0, -INFINITY, prec);
    acb_clear(zero);

    for (j = 0; j < 3; j++)
    {
        acb_clear(al[j]);
        acb_clear(be[j]);
    }
    acb_clear(dir);
    return ok;
}

/* (in doubles) whether the segment [p, q] meets the ray (-inf, 0] */
static int
loop_seg_meets_cut(double pr, double pi, double qr, double qi)
{
    double x;

    if ((pi > 0.0 && qi > 0.0) || (pi < 0.0 && qi < 0.0))
        return 0;
    if (pi == qi)
        return (pr <= 0.0 || qr <= 0.0);
    x = pr + (qr - pr) * (pi / (pi - qi));
    return x <= 0.0;
}

/* the Gaussian integer c (of the eight directions, not 1) for which the
   cut of Log(c (t - 1)), the ray from 1 in the direction -1/c, is
   closest to the direction (dr, di) */
static void
loop_rotation(acb_t c, double dr, double di)
{
    static const int dirs[8][2] = { { 1, 1 }, { 0, 1 }, { -1, 1 }, { -1, 0 },
        { -1, -1 }, { 0, -1 }, { 1, -1 }, { 1, 0 } };
    double best = -2.0, s, d = hypot(dr, di);
    int i, bi = 0;

    for (i = 0; i < 7; i++)
    {
        /* the direction of -conj(c) */
        double cr = -dirs[i][0], ci = dirs[i][1];
        s = (cr * dr + ci * di) / (hypot(cr, ci) * d);
        if (s > best)
        {
            best = s;
            bi = i;
        }
    }

    acb_set_si_si(c, dirs[bi][0], dirs[bi][1]);
}

/* upper bound for G(x) = -log(1 - x) - x = sum_(k>=2) x^k / k, 0 <= x < 1:
   G(x) <= x^2 / (2 (1 - x)) */
static void
loop_G(mag_t res, const mag_t x)
{
    mag_t t, u;
    mag_init(t);
    mag_init(u);
    mag_one(t);
    mag_sub_lower(u, t, x);
    if (mag_is_zero(u))
        mag_inf(res);
    else
    {
        mag_mul(t, x, x);
        mag_div(t, t, u);
        mag_mul_2exp_si(res, t, -1);
    }
    mag_clear(t);
    mag_clear(u);
}

/* The integral of the integrand of the loop integral over the segment
   [s - d, s + d] through the saddle point s, relative to its value at s:
   with t = s + tau,

       psi(tau) = D tau + a1 g(tau / s) + m1 g(tau / (s - 1)),
       g(x) = log(1 + x) - x = sum_(k>=2) (-1)^(k+1) x^k / k,
       D = phi'(s) = z + a1 / s + m1 / (s - 1)

   (D is small: s is an exact number close to the saddle point), the
   power series of exp(psi) to N terms, integrated termwise:
   int_(-d)^d tau^k dtau = 2 d^(k+1) / (k + 1) for even k.  The tail
   is bounded with the Cauchy estimates on the circle |tau| = R (R < r,
   r = min(|s|, |s - 1|)), on which |psi| <= |D| R + |a1| G(R / |s|) +
   |m1| G(R / |s - 1|), G(x) = -log(1 - x) - x: the coefficients are at
   most M = exp of that over R^k, and the tail of the integral at most
   2 |d| M (|d| / R)^N / (1 - |d| / R).  (|d| is at most r / 4; R is
   taken about sqrt(N) |d|, where the bound for M grows like a Gaussian
   of the width of |d|.) */
static int
loop_mid(acb_t res, const acb_t s, const acb_t d, const acb_t a1, const acb_t m1,
    const acb_t D, slong prec)
{
    acb_ptr c, e;
    acb_t s1, si, s1i, p, q, t, dp, d2;
    mag_t r, R, M, x, y, md, tail, tol;
    slong N, k;
    int ok = 0;

    acb_init(s1); acb_init(si); acb_init(s1i); acb_init(p); acb_init(q);
    acb_init(t); acb_init(dp); acb_init(d2);
    mag_init(r); mag_init(R); mag_init(M); mag_init(x); mag_init(y);
    mag_init(md); mag_init(tail); mag_init(tol);

    acb_sub_ui(s1, s, 1, prec);
    acb_get_mag_lower(r, s);
    acb_get_mag_lower(x, s1);
    mag_min(r, r, x);
    acb_get_mag(md, d);

    /* the tolerance: 2^-prec |d| */
    mag_mul_2exp_si(tol, md, -prec - 8);

    for (N = 32; N <= 8192; N *= 2)
    {
        double sq = sqrt((double) N);

        /* R = min(sqrt(N) |d|, r / 2) */
        mag_mul_ui(R, md, (ulong) sq + 1);
        mag_mul_2exp_si(x, r, -1);
        mag_min(R, R, x);

        /* |d| / R (< 1) */
        mag_div(x, md, R);
        if (mag_cmp_2exp_si(x, -1) > 0)
            break;

        /* log M <= |D| R + min(|a1| G(R / |s|) + |m1| G(R / |s - 1|),
                                |a1| H(R) + |a1 + m1| G(R / |s - 1|)),
           where g(tau / s) - g(tau / (s - 1)) = log(1 + x) - x + tau^2 /
           (s (s - 1)(s - 1 + tau)), x = -tau / (s (s - 1 + tau)), is at
           most H(R) = G(X) + R^2 / (|s| |s - 1| (|s - 1| - R)),
           X = R / (|s| (|s - 1| - R)) (for a1 close to -m1, with large
           |s|, the terms of the first form cancel) */
        {
            mag_t A, B, s0, s1m, w;
            mag_init(A); mag_init(B); mag_init(s0); mag_init(s1m); mag_init(w);

            acb_get_mag_lower(s0, s);
            acb_get_mag_lower(s1m, s1);

            mag_div(y, R, s0);
            loop_G(y, y);
            acb_get_mag(x, a1);
            mag_mul(A, y, x);
            mag_div(y, R, s1m);
            loop_G(y, y);
            acb_get_mag(x, m1);
            mag_mul(y, y, x);
            mag_add(A, A, y);

            /* H(R) */
            mag_sub_lower(w, s1m, R);
            if (mag_is_zero(w))
                mag_inf(B);
            else
            {
                mag_mul_lower(x, s0, w);
                mag_div(y, R, x);
                loop_G(y, y);
                mag_mul(x, R, R);
                mag_mul_lower(B, s0, s1m);
                mag_mul_lower(B, B, w);
                mag_div(x, x, B);
                mag_add(B, y, x);
                acb_get_mag(x, a1);
                mag_mul(B, B, x);
                acb_add(t, a1, m1, prec);
                acb_get_mag(x, t);
                mag_div(y, R, s1m);
                loop_G(y, y);
                mag_mul(y, y, x);
                mag_add(B, B, y);
            }
            mag_min(A, A, B);

            acb_get_mag(M, D);
            mag_mul(M, M, R);
            mag_add(M, M, A);
            mag_exp(M, M);

            mag_clear(A); mag_clear(B); mag_clear(s0); mag_clear(s1m); mag_clear(w);
        }

        /* 2 |d| M (|d|/R)^N / (1 - |d|/R) <= 4 |d| M (|d|/R)^N */
        mag_div(x, md, R);
        mag_pow_ui(x, x, N);
        mag_mul(tail, M, x);
        mag_mul(tail, tail, md);
        mag_mul_2exp_si(tail, tail, 2);

        if (mag_cmp(tail, tol) <= 0)
        {
            ok = 1;
            break;
        }
    }

    if (ok)
    {
        c = _acb_vec_init(N);
        e = _acb_vec_init(N);

        acb_inv(si, s, prec);
        acb_inv(s1i, s1, prec);
        acb_set(c + 1, D);
        acb_set(p, si);
        acb_set(q, s1i);
        acb_add(dp, a1, m1, prec);
        for (k = 2; k < N; k++)
        {
            /* a1 (s^-k - (s-1)^-k) + (a1 + m1) (s-1)^-k */
            acb_mul(p, p, si, prec);
            acb_mul(q, q, s1i, prec);
            acb_sub(t, p, q, prec);
            acb_mul(t, t, a1, prec);
            acb_addmul(t, q, dp, prec);
            acb_div_si(c + k, t, (k % 2) ? k : -k, prec);
        }
        _acb_poly_exp_series(e, c, N, N, prec);

        /* sum over even k of 2 e_k d^(k+1) / (k + 1) */
        acb_zero(res);
        acb_set(dp, d);
        acb_sqr(d2, d, prec);
        for (k = 0; k < N; k += 2)
        {
            acb_mul(t, e + k, dp, prec);
            acb_div_ui(t, t, k + 1, prec);
            acb_add(res, res, t, prec);
            acb_mul(dp, dp, d2, prec);
        }
        acb_mul_2exp_si(res, res, 1);
        acb_add_error_mag(res, tail);

        _acb_vec_clear(c, N);
        _acb_vec_clear(e, N);
    }

    acb_clear(s1); acb_clear(si); acb_clear(s1i); acb_clear(p); acb_clear(q);
    acb_clear(t); acb_clear(dp); acb_clear(d2);
    mag_clear(r); mag_clear(R); mag_clear(M); mag_clear(x); mag_clear(y);
    mag_clear(md); mag_clear(tail); mag_clear(tol);
    return ok;
}

/* L = log(q - p0), continued from L0 = log(p - p0) along the segment
   [p, q] (by steps on which 1 + x, x the relative change of q - p0, stays
   in the right half-plane); returns 0 if the segment comes too close to
   p0 */
static int
loop_cont_log(acb_t L, const acb_t L0, const acb_t p, const acb_t q, const acb_t p0, slong prec)
{
    acb_t h, t, x, w;
    double pr, pi, qr, qi, cr, ci, dx, dy, len, tt, dmin;
    slong n, i;
    int ok = 1;

    pr = arf_get_d(arb_midref(acb_realref(p)), ARF_RND_NEAR) - arf_get_d(arb_midref(acb_realref(p0)), ARF_RND_NEAR);
    pi = arf_get_d(arb_midref(acb_imagref(p)), ARF_RND_NEAR) - arf_get_d(arb_midref(acb_imagref(p0)), ARF_RND_NEAR);
    qr = arf_get_d(arb_midref(acb_realref(q)), ARF_RND_NEAR) - arf_get_d(arb_midref(acb_realref(p0)), ARF_RND_NEAR);
    qi = arf_get_d(arb_midref(acb_imagref(q)), ARF_RND_NEAR) - arf_get_d(arb_midref(acb_imagref(p0)), ARF_RND_NEAR);
    dx = qr - pr; dy = qi - pi;
    len = hypot(dx, dy);
    if (len == 0.0)
    {
        acb_set(L, L0);
        return 1;
    }
    tt = -(pr * dx + pi * dy) / (len * len);
    tt = FLINT_MAX(0.0, FLINT_MIN(1.0, tt));
    cr = pr + tt * dx; ci = pi + tt * dy;
    dmin = hypot(cr, ci);
    if (!(dmin > 1e-6 * len) || !(len / dmin < 1e5))
        return 0;
    n = (slong) ceil(4.0 * len / dmin);
    n = FLINT_MAX(n, 1);

    acb_init(h); acb_init(t); acb_init(x); acb_init(w);
    acb_sub(h, q, p, prec);
    acb_div_si(h, h, n, prec);
    acb_set(L, L0);
    acb_sub(w, p, p0, prec);
    for (i = 0; i < n && ok; i++)
    {
        mag_t m;
        acb_div(x, h, w, prec);
        mag_init(m);
        acb_get_mag(m, x);
        ok = (mag_cmp_2exp_si(m, -1) <= 0);
        mag_clear(m);
        acb_log1p(t, x, prec);
        acb_add(L, L, t, prec);
        acb_add(w, w, h, prec);
    }
    acb_clear(h); acb_clear(t); acb_clear(x); acb_clear(w);
    return ok;
}

/* L Gamma(1 + a - b) / (2 pi i Gamma(a)) (times Gamma(b)), m1 = b - a - 1 */
static void
loop_finish(acb_t L, const acb_t a, const acb_t b, const acb_t m1, int regularized, slong wp)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    acb_neg(t, m1);
    acb_lgamma(t, t, wp);
    acb_lgamma(u, a, wp);
    acb_sub(t, t, u, wp);
    if (!regularized)
    {
        acb_lgamma(u, b, wp);
        acb_add(t, t, u, wp);
    }
    acb_exp(t, t, wp);
    acb_mul(L, L, t, wp);
    acb_const_pi(u, wp);
    acb_mul_2exp_si(u, u, 1);
    acb_div(L, L, u, wp);
    acb_div_onei(L, L);
    acb_clear(t);
    acb_clear(u);
}

/* The general loop: the kernel phi(t) = lam t + sum_j mu_j log(al_j + be_j t)
   with the terms t, t - 1 and an optional third one (nt = 2 or 3 terms in
   the arrays; terms with mu_j = 0 are left out). */

/* N = phi' Q and Q = prod_j (al_j + be_j t), as polynomials (length at
   most nt + 2) */
static void
loop_kernel_polys(acb_ptr N, slong * Nlen, acb_ptr Q, slong * Qlen, const acb_t lam,
    acb_srcptr mu, acb_srcptr al, acb_srcptr be, int nt, slong prec)
{
    acb_ptr f;
    slong len, flen, i;
    int j, k;

    f = _acb_vec_init(nt + 2);

    /* Q */
    acb_one(Q);
    len = 1;
    for (j = 0; j < nt; j++)
    {
        if (acb_is_zero(mu + j))
            continue;
        acb_zero(Q + len);
        for (i = len; i >= 1; i--)
        {
            acb_mul(Q + i, Q + i, al + j, prec);
            acb_addmul(Q + i, Q + i - 1, be + j, prec);
        }
        acb_mul(Q + 0, Q + 0, al + j, prec);
        len++;
    }
    *Qlen = len;

    /* N = lam Q + sum_j mu_j be_j prod_(k != j) (al_k + be_k t) */
    _acb_vec_scalar_mul(N, Q, len, lam, prec);
    *Nlen = len;
    for (j = 0; j < nt; j++)
    {
        if (acb_is_zero(mu + j))
            continue;
        acb_mul(f + 0, mu + j, be + j, prec);
        flen = 1;
        for (k = 0; k < nt; k++)
        {
            if (k == j || acb_is_zero(mu + k))
                continue;
            acb_zero(f + flen);
            for (i = flen; i >= 1; i--)
            {
                acb_mul(f + i, f + i, al + k, prec);
                acb_addmul(f + i, f + i - 1, be + k, prec);
            }
            acb_mul(f + 0, f + 0, al + k, prec);
            flen++;
        }
        for (i = 0; i < flen; i++)
            acb_add(N + i, N + i, f + i, prec);
    }

    /* (without lam, the leading coefficient is zero) */
    while (*Nlen > 0 && acb_is_zero(N + *Nlen - 1))
        (*Nlen)--;

    _acb_vec_clear(f, nt + 2);
}

/* The integral of exp(phi(t) - phi(s)) over the segment [s - d, s + d]
   through the saddle point s, for the general kernel: with t = s + tau,
   psi(tau) = phi(s + tau) - phi(s), whose derivative is the quotient
   N(s + tau) / Q(s + tau) of the polynomials of loop_kernel_polys, the
   power series of exp(psi) to n terms (the series of psi' by the
   division of the shifted polynomials, which keeps the cancellation
   between the terms out of the coefficients), integrated termwise:
   int_(-d)^d tau^k dtau = 2 d^(k+1) / (k + 1) for even k.  The tail is
   bounded with the Cauchy estimates on the circle |tau| = R (R at most
   half the distance r to the nearest singular point): there
   |psi| <= int_0^R |N(s + x)| / |Q(s + x)| dx
         <= (sum_i |n_i| R^(i+1) / (i + 1)) / prod_j (|w_j| - |be_j| R),
   with n_i the coefficients of N(s + tau) and w_j = al_j + be_j s, so
   that the coefficients of exp(psi) are at most M = exp of that over
   R^k, and the tail of the integral is at most
   2 |d| M (|d| / R)^n / (1 - |d| / R).  (|d| is at most r / 4; R is taken
   about sqrt(n) |d|, where the bound for M grows like a Gaussian of the
   width of |d|.) */
static int
loop_mid_general(acb_t res, const acb_t s, const acb_t d, const acb_t lam,
    acb_srcptr mu, acb_srcptr al, acb_srcptr be, int nt, slong prec)
{
    acb_ptr Np, Qp, e;
    acb_t t, dp, d2;
    mag_t r, R, M, x, y, md, tail, tol, wj, bj;
    slong Nlen, Qlen, n, k, i;
    int ok = 0, j;

    Np = _acb_vec_init(nt + 2);
    Qp = _acb_vec_init(nt + 2);
    acb_init(t); acb_init(dp); acb_init(d2);
    mag_init(r); mag_init(R); mag_init(M); mag_init(x); mag_init(y);
    mag_init(md); mag_init(tail); mag_init(tol); mag_init(wj); mag_init(bj);

    loop_kernel_polys(Np, &Nlen, Qp, &Qlen, lam, mu, al, be, nt, prec);
    _acb_poly_taylor_shift(Np, s, Nlen, prec);
    _acb_poly_taylor_shift(Qp, s, Qlen, prec);

    /* r = min |w_j| / |be_j| */
    mag_inf(r);
    for (j = 0; j < nt; j++)
    {
        if (acb_is_zero(mu + j) || acb_is_zero(be + j))
            continue;
        acb_mul(t, be + j, s, prec);
        acb_add(t, t, al + j, prec);
        acb_get_mag_lower(wj, t);
        acb_get_mag(bj, be + j);
        mag_div_lower(x, wj, bj);
        mag_min(r, r, x);
    }

    acb_get_mag(md, d);
    mag_mul_2exp_si(tol, md, -prec - 8);

    if (Nlen == 0 || mag_is_zero(r) || mag_is_inf(r) || acb_contains_zero(Qp + 0))
        goto cleanup;

    for (n = 32; n <= 8192; n *= 2)
    {
        double sq = sqrt((double) n);

        /* R = min(sqrt(n) |d|, r / 2) */
        mag_mul_ui(R, md, (ulong) sq + 1);
        mag_mul_2exp_si(x, r, -1);
        mag_min(R, R, x);

        mag_div(x, md, R);
        if (mag_cmp_2exp_si(x, -1) > 0)
            break;

        /* the bound for |psi| */
        mag_zero(M);
        mag_set(y, R);
        for (i = 0; i < Nlen; i++)
        {
            acb_get_mag(x, Np + i);
            mag_mul(x, x, y);
            mag_div_ui(x, x, i + 1);
            mag_add(M, M, x);
            mag_mul(y, y, R);
        }
        for (j = 0; j < nt; j++)
        {
            if (acb_is_zero(mu + j))
                continue;
            acb_mul(t, be + j, s, prec);
            acb_add(t, t, al + j, prec);
            acb_get_mag_lower(wj, t);
            acb_get_mag(bj, be + j);
            mag_mul(bj, bj, R);
            mag_sub_lower(wj, wj, bj);
            if (mag_is_zero(wj))
                mag_inf(M);
            else
                mag_div(M, M, wj);
        }
        mag_exp(M, M);

        /* 2 |d| M (|d|/R)^n / (1 - |d|/R) <= 4 |d| M (|d|/R)^n */
        mag_div(x, md, R);
        mag_pow_ui(x, x, n);
        mag_mul(tail, M, x);
        mag_mul(tail, tail, md);
        mag_mul_2exp_si(tail, tail, 2);

        if (mag_cmp(tail, tol) <= 0)
        {
            ok = 1;
            break;
        }
    }

    if (ok)
    {
        acb_t u;

        e = _acb_vec_init(n);
        acb_init(u);

        /* e = exp(psi) from Q e' = N e (the shifted polynomials):
           q_0 (k + 1) e_(k+1) = sum_j n_j e_(k-j) - sum_(j>=1) q_j (k + 1 - j) e_(k+1-j) */
        acb_one(e + 0);
        for (k = 0; k + 1 < n; k++)
        {
            acb_zero(t);
            for (i = 0; i < Nlen && i <= k; i++)
                acb_addmul(t, Np + i, e + k - i, prec);
            for (i = 1; i < Qlen && i <= k + 1; i++)
            {
                acb_mul_ui(u, e + k + 1 - i, k + 1 - i, prec);
                acb_submul(t, Qp + i, u, prec);
            }
            acb_mul_ui(u, Qp + 0, k + 1, prec);
            acb_div(e + k + 1, t, u, prec);
        }
        acb_clear(u);

        /* sum over even k of 2 e_k d^(k+1) / (k + 1) */
        acb_zero(res);
        acb_set(dp, d);
        acb_sqr(d2, d, prec);
        for (k = 0; k < n; k += 2)
        {
            acb_mul(t, e + k, dp, prec);
            acb_div_ui(t, t, k + 1, prec);
            acb_add(res, res, t, prec);
            acb_mul(dp, dp, d2, prec);
        }
        acb_mul_2exp_si(res, res, 1);
        acb_add_error_mag(res, tail);

        _acb_vec_clear(e, n);
    }

cleanup:
    _acb_vec_clear(Np, nt + 2);
    _acb_vec_clear(Qp, nt + 2);
    acb_clear(t); acb_clear(dp); acb_clear(d2);
    mag_clear(r); mag_clear(R); mag_clear(M); mag_clear(x); mag_clear(y);
    mag_clear(md); mag_clear(tail); mag_clear(tol); mag_clear(wj); mag_clear(bj);
    return ok;
}

/* (in doubles) whether the segment [p, q] meets the ray o + r e, r >= 0 */
static int
loop_seg_meets_ray(double pr, double pi, double qr, double qi,
    double or_, double oi, double er, double ei)
{
    /* w -> -(w - o) conj(e) / |e|: the ray becomes (-inf, 0] */
    double n = hypot(er, ei), cr, ci, xr, xi, yr, yi;

    if (!(n > 0.0))
        return 1;
    cr = er / n; ci = -ei / n;
    xr = -((pr - or_) * cr - (pi - oi) * ci);
    xi = -((pr - or_) * ci + (pi - oi) * cr);
    yr = -((qr - or_) * cr - (qi - oi) * ci);
    yi = -((qr - or_) * ci + (qi - oi) * cr);
    return loop_seg_meets_cut(xr, xi, yr, yi);
}

/* Whether the logarithms L (of t, t - 1 and the third term), continued
   from the end Xa of the first path along the segment to the end Xb of
   the second one, agree there with the branch Lb of the second path (the
   loop has the topology of the contour). */
static int
loop_same_branch(acb_srcptr La, const acb_t Xa, const acb_t Xb, acb_srcptr Lb,
    acb_srcptr p0, int nt, slong prec)
{
    acb_t L, D;
    arb_t pi;
    int j, ok = 1;

    acb_init(L); acb_init(D);
    arb_init(pi);
    arb_const_pi(pi, prec);

    for (j = 0; j < nt && ok; j++)
    {
        ok = loop_cont_log(L, La + j, Xa, Xb, p0 + j, prec);
        if (ok)
        {
            acb_sub(D, L, Lb + j, prec);
            arb_abs(acb_imagref(D), acb_imagref(D));
            ok = arb_lt(acb_imagref(D), pi);
        }
    }

    acb_clear(L); acb_clear(D);
    arb_clear(pi);
    return ok;
}

/* A bound for |f| on the circle |t - 1| = r (0 < r < 1, not around the
   third singular point), f = exp(lam t) t^a1 (t - 1)^m1 (al2 + be2 t)^mu2
   with arg(t - 1) from -pi to pi, by K arcs: on each, the exponent in
   ball arithmetic term by term (the logarithm of the third term up to
   2 pi i k, |k| <= 1, for the continuation on the circle). */
static void
loop_circle_bound(mag_t B, const acb_t lam, const acb_t a1, const acb_t m1,
    const acb_t mu2, const acb_t al2, const acb_t be2, int third, const arb_t r, slong K)
{
    acb_t t, L, w, e;
    arb_t th, lr, x;
    mag_t rad, m;
    slong k, prec = 64;

    acb_init(t); acb_init(L); acb_init(w); acb_init(e);
    arb_init(th); arb_init(lr); arb_init(x);
    mag_init(rad); mag_init(m);

    mag_zero(B);
    arb_log(lr, r, prec);

    for (k = 0; k < K; k++)
    {
        /* theta in [-pi + 2 pi k / K, -pi + 2 pi (k + 1) / K] */
        arb_set_si(th, 2 * k + 1);
        arb_div_si(th, th, K, prec);
        arb_sub_ui(th, th, 1, prec);
        arb_const_pi(x, prec);
        arb_mul(th, th, x, prec);
        mag_set_ui(rad, 1);
        mag_div_ui(rad, rad, K);
        arb_get_mag(m, x);
        mag_mul(rad, rad, m);
        mag_add(arb_radref(th), arb_radref(th), rad);

        /* t = 1 + r e^(i theta) */
        arb_sin_cos(acb_imagref(t), acb_realref(t), th, prec);
        acb_mul_arb(t, t, r, prec);
        acb_add_ui(t, t, 1, prec);

        /* lam t */
        acb_mul(e, lam, t, prec);

        /* a1 Log(t) */
        acb_log(L, t, prec);
        acb_addmul(e, L, a1, prec);

        /* m1 (log r + i theta) */
        arb_set(acb_realref(L), lr);
        arb_set(acb_imagref(L), th);
        acb_addmul(e, L, m1, prec);

        if (third)
        {
            acb_mul(w, be2, t, prec);
            acb_add(w, w, al2, prec);
            acb_log(L, w, prec);
            acb_mul(L, L, mu2, prec);
            arb_add(acb_realref(e), acb_realref(e), acb_realref(L), prec);
            /* 2 pi |Im(mu2)| */
            arb_abs(x, acb_imagref(mu2));
            arb_mul_2exp_si(x, x, 1);
            {
                arb_t p;
                arb_init(p);
                arb_const_pi(p, prec);
                arb_mul(x, x, p, prec);
                arb_clear(p);
            }
            arb_add(acb_realref(e), acb_realref(e), x, prec);
        }

        arb_exp(x, acb_realref(e), prec);
        arb_get_mag(m, x);
        if (!arb_is_finite(acb_realref(e)))
            mag_inf(m);
        mag_max(B, B, m);
    }

    acb_clear(t); acb_clear(L); acb_clear(w); acb_clear(e);
    arb_clear(th); arb_clear(lr); arb_clear(x);
    mag_clear(rad); mag_clear(m);
}

/* (in doubles) the maximum of Re(phi) over the segment [0, q] (from
   samples and the saddle points on it) */
static double
loop_peak_d(const acb_t lam, const acb_t a1, const acb_t m1, const acb_t mu2,
    const acb_t al2, const acb_t be2, int third, double q, acb_srcptr sad, int ns)
{
    acb_t t, u, e;
    double best = -1e300, x;
    int i;

    acb_init(t); acb_init(u); acb_init(e);
    for (i = 1; i <= 64 + ns; i++)
    {
        if (i <= 64)
            acb_set_d(t, q * i / 64.0);
        else
        {
            x = arf_get_d(arb_midref(acb_realref(sad + i - 65)), ARF_RND_NEAR);
            if (!(x > 0.0 && x < q))
                continue;
            acb_set_d(t, x);
        }
        acb_mul(e, lam, t, 53);
        acb_log(u, t, 53);
        acb_addmul(e, u, a1, 53);
        acb_sub_ui(u, t, 1, 53);
        acb_neg(u, u);
        acb_log(u, u, 53);
        acb_addmul(e, u, m1, 53);
        if (third)
        {
            acb_mul(u, be2, t, 53);
            acb_add(u, u, al2, 53);
            acb_log(u, u, 53);
            acb_addmul(e, u, mu2, 53);
        }
        x = arf_get_d(arb_midref(acb_realref(e)), ARF_RND_NEAR);
        if (x == x && x > best)
            best = x;
    }
    acb_clear(t); acb_clear(u); acb_clear(e);
    return best;
}

/* The loop integral where the integrand is negligible on a circle
   around 1: for 0 < q < 1 (|p2 - 1| > 1 - q for the third singular
   point), the loop is the segment [0, q] with the branch of
   arg(t - 1) = -pi, the circle |t - 1| = 1 - q from q around 1, and the
   segment back with the branch of arg(t - 1) = pi, on which the
   integrand is e^(2 pi i m1) times that of the first one:

       L = (1 - e^(2 pi i m1)) e^(-pi i m1) q int_0^1 f(q u) du + C,

   with the principal logarithms of q u, 1 - q u and al2 + be2 q u, and
   |C| <= 2 pi (1 - q) max |f| on the circle (loop_circle_bound).  The
   candidates for q are tried in the order 1/2, 3/4, 1/4, 15/16 and the
   saddle points on (0, 1), each if the bound for the circle is
   estimated to be negligible compared with the largest value on the
   segment (with the integral, up to three). */
static int
loop_cutoff(acb_t res, const acb_t lam, const acb_t a1, const acb_t m1,
    const acb_t mu2, const acb_t al2, const acb_t be2, int third, acb_srcptr sad, int ns,
    slong prec, slong wp)
{
    acb_struct mu[4], al[4], be[4];
    acb_t q, J, t, dir, ulam;
    arb_t r;
    mag_t B, tol;
    double cq[8], p2d = 1e300, peak;
    int nq = 0, i, j, m = third ? 4 : 3, endt = third ? 3 : 2, ok = 0, tries = 0;
    slong K;

    if (!arb_is_nonnegative(acb_realref(a1)) || acb_is_zero(a1))
        return 0;

    acb_init(q); acb_init(J); acb_init(t); acb_init(dir); acb_init(ulam);
    arb_init(r);
    mag_init(B); mag_init(tol);
    for (j = 0; j < 4; j++)
    {
        acb_init(mu + j); acb_init(al + j); acb_init(be + j);
    }

    if (third)
    {
        /* |p2 - 1| = |al2 + be2| / |be2| */
        acb_add(t, al2, be2, 53);
        acb_div(t, t, be2, 53);
        p2d = hypot(arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR),
            arf_get_d(arb_midref(acb_imagref(t)), ARF_RND_NEAR));
    }

    /* the candidates */
    cq[nq++] = 0.5; cq[nq++] = 0.75; cq[nq++] = 0.25; cq[nq++] = 0.9375;
    for (i = 0; i < ns; i++)
    {
        double sr = arf_get_d(arb_midref(acb_realref(sad + i)), ARF_RND_NEAR);
        if (sr > 0.0 && sr < 1.0)
            cq[nq++] = ldexp(floor(ldexp(sr, 30)), -30);
    }

    for (i = 0; i < nq && !ok && tries < 3; i++)
    {
        double qd = cq[i];

        if (!(qd > 0.0 && qd < 1.0) || !(1.0 - qd < 0.99 * p2d))
            continue;

        arb_set_d(r, 1.0 - qd);
        loop_circle_bound(B, lam, a1, m1, mu2, al2, be2, third, r, 64);
        peak = loop_peak_d(lam, a1, m1, mu2, al2, be2, third, qd, sad, ns);
        if (!mag_is_finite(B) || !(peak > -1e299)
            || !(mag_get_d_log2_approx(B) + 3.0 < peak * 1.4426950408889634 - prec - 20))
            continue;

        tries++;
        acb_set_d(q, qd);

        acb_set(mu + 0, a1); acb_zero(al + 0); acb_set(be + 0, q);
        acb_set(mu + 1, m1); acb_one(al + 1); acb_neg(be + 1, q);
        if (third)
        {
            acb_set(mu + 2, mu2); acb_set(al + 2, al2); acb_mul(be + 2, be2, q, ARF_PREC_EXACT);
        }
        acb_zero(mu + endt); acb_one(al + endt); acb_set_si(be + endt, -1);
        acb_mul(ulam, lam, q, ARF_PREC_EXACT);

        ok = _acb_hypgeom_integrate_exp_log(J, dir, ulam, mu, al, be, m, 0, endt, 0,
            -INFINITY, prec);

        if (ok)
        {
            /* (1 - e^(2 pi i m1)) e^(-pi i m1) = -2 i sin(pi m1) */
            acb_sin_pi(t, m1, wp);
            acb_mul_onei(t, t);
            acb_mul_2exp_si(t, t, 1);
            acb_neg(t, t);
            acb_mul(J, J, t, wp);
            acb_mul(J, J, q, wp);

            /* the bound for the circle (2 pi r B <= 8 B), with more arcs
               if needed */
            acb_get_mag_lower(tol, J);
            mag_mul_2exp_si(tol, tol, -prec - 10);
            for (K = 64; K <= 4096; K *= 4)
            {
                if (K > 64)
                    loop_circle_bound(B, lam, a1, m1, mu2, al2, be2, third, r, K);
                mag_mul_2exp_si(B, B, 3);
                if (mag_cmp(B, tol) <= 0)
                    break;
            }
            acb_add_error_mag(J, B);
            ok = acb_is_finite(J) && mag_cmp(B, tol) <= 0;
            if (ok)
                acb_set(res, J);
        }
    }

    acb_clear(q); acb_clear(J); acb_clear(t); acb_clear(dir); acb_clear(ulam);
    arb_clear(r);
    mag_clear(B); mag_clear(tol);
    for (j = 0; j < 4; j++)
    {
        acb_clear(mu + j); acb_clear(al + j); acb_clear(be + j);
    }
    return ok;
}

/* The loop integral

       L = int_0^(1+) exp(lam t) t^a1 (t - 1)^m1 (al2 + be2 t)^mu2 dt

   (the third factor if third; with lam = 0 if third), where the loop
   starts at 0 with arg(t - 1) = -pi, goes around 1 in the positive sense
   and not around the singular point p2 = -al2 / be2, with the principal
   branches of t^a1 and of the third factor (Re(a1) >= 0).  First cut
   off at a circle around 1 where the integrand is negligible
   (loop_cutoff); otherwise, as in the loop integral for 1F1 below,
   split at the points s -+ d around a
   saddle point s (or at the ends of the segment of the saddle-point
   series), the paths from 0 to those points along polygons by way of a
   point, which avoid the cuts of Log(t) and Log(al2 + be2 t), and
   Log(c (t - 1)) for Gaussian integers c whose cuts run to the other
   path; the middle segment by the power series (loop_mid_general) or the
   saddle-point series.  The logarithms are continued along the middle
   segment from the end of the first path and must agree with the
   branch of the second path at its end.  The saddle points are the roots of
   N = phi' Q (at most two: lam and three terms are not supported).
   Sets res to the most accurate value found and returns 1 if any. */
static int
loop_integral_general(acb_t res, const acb_t lam, const acb_t a1, const acb_t m1,
    const acb_t mu2, const acb_t al2, const acb_t be2, int third, slong prec, slong wp, slong sp)
{
    acb_struct mu[4], al[4], be[4], tmu[3], tal[3], tbe[3], La[3], Lb[3], p0[3];
    acb_t X, S, d, cand[2], via, ulam, c, t, u, I[2], L, Mid, E, p2;
    acb_ptr Np, Qp, Wseg;
    slong Nlen, Qlen, bestacc = -WORD_MAX;
    int ok = 0, found = 0, nc = 0, k, side, j, ser, nt = third ? 3 : 2, m, endt;
    double phis[2], p2r = 0.0, p2i = 0.0, e2r = 0.0, e2i = 0.0;

    m = nt + 1;
    endt = nt;

    if (third && !acb_is_zero(lam))
        return 0;
    if (!acb_is_finite(lam) || !acb_is_finite(a1) || !acb_is_finite(m1)
        || (third && (!acb_is_finite(mu2) || !acb_is_finite(al2) || !acb_is_finite(be2) || acb_is_zero(be2))))
        return 0;
    if (!arb_is_nonnegative(acb_realref(a1)))
        return 0;

    acb_init(X); acb_init(S); acb_init(d); acb_init(cand[0]); acb_init(cand[1]);
    acb_init(via); acb_init(ulam); acb_init(c); acb_init(t); acb_init(u);
    acb_init(I[0]); acb_init(I[1]); acb_init(L); acb_init(Mid); acb_init(E); acb_init(p2);
    Np = _acb_vec_init(5);
    Qp = _acb_vec_init(5);
    Wseg = _acb_vec_init(2);
    for (j = 0; j < 4; j++)
    {
        acb_init(mu + j); acb_init(al + j); acb_init(be + j);
    }
    for (j = 0; j < 3; j++)
    {
        acb_init(tmu + j); acb_init(tal + j); acb_init(tbe + j);
        acb_init(La + j); acb_init(Lb + j); acb_init(p0 + j);
    }

    /* the kernel in t */
    acb_set(tmu + 0, a1); acb_zero(tal + 0); acb_one(tbe + 0);
    acb_set(tmu + 1, m1); acb_set_si(tal + 1, -1); acb_one(tbe + 1);
    acb_zero(p0 + 0);
    acb_one(p0 + 1);
    if (third)
    {
        acb_set(tmu + 2, mu2); acb_set(tal + 2, al2); acb_set(tbe + 2, be2);
        acb_div(p2, al2, be2, wp);
        acb_neg(p2, p2);
        acb_set(p0 + 2, p2);
        p2r = arf_get_d(arb_midref(acb_realref(p2)), ARF_RND_NEAR);
        p2i = arf_get_d(arb_midref(acb_imagref(p2)), ARF_RND_NEAR);
        /* the direction of the cut from p2: -1 / be2 */
        acb_inv(t, be2, 53);
        acb_neg(t, t);
        e2r = arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR);
        e2i = arf_get_d(arb_midref(acb_imagref(t)), ARF_RND_NEAR);
        if (!acb_is_finite(p2) || acb_contains_zero(p2))
            goto cleanup;
    }

    /* the saddle points: the roots of N */
    loop_kernel_polys(Np, &Nlen, Qp, &Qlen, lam, tmu, tal, tbe, nt, sp);
    if (Nlen == 3 && !acb_contains_zero(Np + 2))
    {
        /* q = -(n1 + sgn sqrt(n1^2 - 4 n2 n0)) / 2, roots q / n2, n0 / q */
        acb_sqr(t, Np + 1, sp);
        acb_mul(u, Np + 2, Np + 0, sp);
        acb_mul_2exp_si(u, u, 2);
        acb_sub(t, t, u, sp);
        acb_sqrt(t, t, sp);
        acb_conj(u, Np + 1);
        acb_mul(u, u, t, sp);
        if (arf_sgn(arb_midref(acb_realref(u))) < 0)
            acb_neg(t, t);
        acb_add(t, t, Np + 1, sp);
        acb_mul_2exp_si(t, t, -1);
        acb_neg(t, t);
        acb_div(cand[0], t, Np + 2, sp);
        acb_div(cand[1], Np + 0, t, sp);
        nc = 2;
    }
    else if (Nlen >= 2 && (Nlen == 2 || acb_is_zero(Np + 2)) && !acb_contains_zero(Np + 1))
    {
        acb_div(cand[0], Np + 0, Np + 1, sp);
        acb_neg(cand[0], cand[0]);
        nc = 1;
    }

    /* (the higher one first: Re of the exponent with principal logs) */
    for (k = 0; k < nc; k++)
    {
        acb_mul(t, lam, cand[k], 64);
        for (j = 0; j < nt; j++)
        {
            acb_mul(u, tbe + j, cand[k], 64);
            acb_add(u, u, tal + j, 64);
            acb_log(u, u, 64);
            acb_addmul(t, u, tmu + j, 64);
        }
        phis[k] = arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR);
        if (!acb_is_finite(t))
            phis[k] = -1e300;
    }
    if (nc == 2 && phis[1] > phis[0])
        acb_swap(cand[0], cand[1]);

    /* first: cut off where the integrand is negligible around 1 */
    if (loop_cutoff(L, lam, a1, m1, mu2, al2, be2, third, (acb_srcptr) cand, nc, prec, wp))
    {
        acb_set(res, L);
        bestacc = acb_rel_accuracy_bits(L);
        found = 1;
    }

    for (k = 0; k < nc && bestacc < prec - 16; k++)
    {
        double vr[2], vi[2], dr[2], di[2], Y, sr, si;

        /* s (exact), with parts not below 2^-sp |s|; at high precision
           (from 4096 bits, where the integration has chords by binary
           splitting for short exact data) to about half the bits of the
           parameters, within the width of the saddle point */
        acb_set_round(S, cand[k], (prec >= 4096) ? FLINT_MIN(sp, 12 + (sp - 64) / 2) : sp);
        mag_zero(arb_radref(acb_realref(S)));
        mag_zero(arb_radref(acb_imagref(S)));
        if (!acb_is_finite(S) || acb_is_zero(S) || acb_is_one(S))
            continue;
        {
            mag_t ms, mx;
            int skip;
            mag_init(ms); mag_init(mx);
            acb_get_mag(ms, S);
            skip = (mag_cmp_2exp_si(ms, 1000) > 0 || mag_cmp_2exp_si(ms, -1000) < 0);
            mag_mul_2exp_si(mx, ms, -sp);
            if (arf_cmpabs_mag(arb_midref(acb_realref(S)), mx) < 0)
                arb_zero(acb_realref(S));
            if (arf_cmpabs_mag(arb_midref(acb_imagref(S)), mx) < 0)
                arb_zero(acb_imagref(S));
            mag_clear(ms); mag_clear(mx);
            if (skip || acb_is_zero(S) || acb_is_one(S))
                continue;
        }

        /* d = sqrt(-1 / phi''(s)), -phi'' = sum_j mu_j be_j^2 / w_j^2 */
        acb_zero(u);
        for (j = 0; j < nt; j++)
        {
            acb_mul(t, tbe + j, S, sp);
            acb_add(t, t, tal + j, sp);
            acb_div(t, tbe + j, t, sp);
            acb_sqr(t, t, sp);
            acb_addmul(u, t, tmu + j, sp);
        }
        acb_inv(t, u, sp);
        acb_sqrt(d, t, sp);
        /* (at most a quarter of the distances to the singular points) */
        {
            mag_t m1m, m2m;
            mag_init(m1m); mag_init(m2m);
            acb_get_mag_lower(m1m, S);
            for (j = 1; j < nt; j++)
            {
                acb_sub(u, S, p0 + j, sp);
                acb_get_mag_lower(m2m, u);
                mag_min(m1m, m1m, m2m);
            }
            mag_mul_2exp_si(m1m, m1m, -2);
            acb_get_mag(m2m, d);
            if (mag_is_zero(m1m) || !mag_is_finite(m2m))
                acb_indeterminate(d);
            else
            {
                slong sh = 0;
                while (mag_cmp(m2m, m1m) > 0 && sh < 100)
                {
                    mag_mul_2exp_si(m2m, m2m, -1);
                    sh++;
                }
                acb_mul_2exp_si(d, d, -sh);
            }
            mag_clear(m1m); mag_clear(m2m);
        }
        acb_set_round(d, d, (prec >= 4096) ? 10 : 30);
        mag_zero(arb_radref(acb_realref(d)));
        mag_zero(arb_radref(acb_imagref(d)));
        if (!acb_is_finite(d) || acb_is_zero(d))
            continue;
        {
            mag_t ms, md, mx;
            int skip;
            mag_init(ms); mag_init(md); mag_init(mx);
            acb_get_mag(ms, S);
            acb_get_mag(md, d);
            mag_mul_2exp_si(mx, ms, -(sp - 40));
            skip = (mag_cmp(md, mx) < 0);
            mag_mul_2exp_si(mx, md, -40);
            if (arf_cmpabs_mag(arb_midref(acb_realref(d)), mx) < 0)
                arb_zero(acb_realref(d));
            if (arf_cmpabs_mag(arb_midref(acb_imagref(d)), mx) < 0)
                arb_zero(acb_imagref(d));
            mag_clear(ms); mag_clear(md); mag_clear(mx);
            if (skip || acb_is_zero(d))
                continue;
        }
        /* Im(d conj(s - 1)) > 0 */
        acb_sub_ui(u, S, 1, sp);
        acb_conj(u, u);
        acb_mul(u, u, d, sp);
        if (arf_sgn(arb_midref(acb_imagref(u))) < 0)
            acb_neg(d, d);

        sr = arf_get_d(arb_midref(acb_realref(S)), ARF_RND_NEAR);
        si = arf_get_d(arb_midref(acb_imagref(S)), ARF_RND_NEAR);

        /* the polygons for P_a (side 0) and P_b (side 1), from s */
        if (fabs(si) <= 0.1 * FLINT_MAX(1.0, fabs(sr)) || fabs(si) < sr - 1.0)
        {
            if (!(sr > 1.0))
                continue;
            Y = FLINT_MAX(0.5, sr - 1.0) + 2.0 * fabs(si);
            vr[0] = vr[1] = 1.0;
            vi[0] = -Y;
            vi[1] = Y;
            dr[0] = 0.0; di[0] = 1.0;
            dr[1] = 0.0; di[1] = -1.0;
        }
        else
        {
            int q = (si > 0.0) ? 0 : 1;
            vr[q] = 2.0 - 0.5 * sr; vi[q] = -0.5 * si;
            vr[1 - q] = 0.5 * sr; vi[1 - q] = 0.5 * si;
            dr[q] = 0.5 * sr - 1.0; di[q] = 0.5 * si;
            dr[1 - q] = 1.0 - 0.5 * sr; di[1 - q] = -0.5 * si;
        }

        /* the polygons avoid the cut of t^a1 (and of the third term) */
        if ((vi[0] == 0.0 && vr[0] <= 0.0) || (vi[1] == 0.0 && vr[1] <= 0.0)
            || loop_seg_meets_cut(vr[0], vi[0], sr, si) || loop_seg_meets_cut(vr[1], vi[1], sr, si))
            continue;
        if (third)
        {
            double ddr = arf_get_d(arb_midref(acb_realref(d)), ARF_RND_NEAR);
            double ddi = arf_get_d(arb_midref(acb_imagref(d)), ARF_RND_NEAR);
            if (loop_seg_meets_ray(0.0, 0.0, vr[0], vi[0], p2r, p2i, e2r, e2i)
                || loop_seg_meets_ray(0.0, 0.0, vr[1], vi[1], p2r, p2i, e2r, e2i)
                || loop_seg_meets_ray(vr[0], vi[0], sr, si, p2r, p2i, e2r, e2i)
                || loop_seg_meets_ray(vr[1], vi[1], sr, si, p2r, p2i, e2r, e2i)
                || loop_seg_meets_ray(sr - ddr, si - ddi, sr + ddr, si + ddi, p2r, p2i, e2r, e2i))
                continue;
        }

        /* at high precision: the middle segment by the saddle-point
           series, with the logarithms rotated so that their cuts are
           far from s */
        ser = 0;
        {
            acb_struct smu[3], sal[3], sbe[3];
            acb_t sk, sc, cj;
            int jj;

            for (jj = 0; jj < 3; jj++)
            {
                acb_init(smu + jj); acb_init(sal + jj); acb_init(sbe + jj);
            }
            acb_init(sk); acb_init(sc); acb_init(cj);

            acb_mul(sc, lam, S, wp);
            for (jj = 0; jj < nt; jj++)
            {
                double wr, wi;
                /* c = the unit closest to conj(w) / |w|, w = al + be s */
                acb_mul(t, tbe + jj, S, 53);
                acb_add(t, t, tal + jj, 53);
                wr = arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR);
                wi = arf_get_d(arb_midref(acb_imagref(t)), ARF_RND_NEAR);
                if (fabs(wr) >= fabs(wi))
                    acb_set_si(cj, (wr >= 0.0) ? 1 : -1);
                else
                    acb_set_si_si(cj, 0, (wi >= 0.0) ? -1 : 1);
                acb_set(smu + jj, tmu + jj);
                acb_mul(sal + jj, cj, tal + jj, wp);
                acb_mul(sbe + jj, cj, tbe + jj, wp);

                acb_mul(t, sbe + jj, S, wp);
                acb_add(t, t, sal + jj, wp);
                acb_log(t, t, wp);
                acb_addmul(sc, t, smu + jj, wp);
            }

            if (_acb_hypgeom_exp_log_series_segment(Mid, Wseg, Wseg + 1, lam, smu, sal, sbe,
                    sk, S, nt, d, 1e300, sc, -(prec + 10) * 0.6931471805599453, prec))
                ser = 1;

            for (jj = 0; jj < 3; jj++)
            {
                acb_clear(smu + jj); acb_clear(sal + jj); acb_clear(sbe + jj);
            }
            acb_clear(sk); acb_clear(sc); acb_clear(cj);
        }

        ok = 1;
        for (side = 0; side < 2 && ok; side++)
        {
            double xr, xi;

            /* X = s -+ d, or the ends of the series segment */
            if (ser)
                acb_set(X, Wseg + side);
            else if (side == 0)
                acb_sub(X, S, d, ARF_PREC_EXACT);
            else
                acb_add(X, S, d, ARF_PREC_EXACT);
            xr = arf_get_d(arb_midref(acb_realref(X)), ARF_RND_NEAR);
            xi = arf_get_d(arb_midref(acb_imagref(X)), ARF_RND_NEAR);
            if (acb_is_zero(X) || (xi == 0.0 && xr <= 0.0))
            {
                ok = 0;
                break;
            }

            /* t^a1: Log(X u) */
            acb_set(mu + 0, a1);
            acb_zero(al + 0);
            acb_set(be + 0, X);
            /* (t - 1)^m1: Log(c (X u - 1)) */
            loop_rotation(c, dr[side], di[side]);
            acb_set(mu + 1, m1);
            acb_neg(al + 1, c);
            acb_mul(be + 1, c, X, ARF_PREC_EXACT);
            if (third)
            {
                /* Log(al2 + be2 X u) */
                acb_set(mu + 2, mu2);
                acb_set(al + 2, al2);
                acb_mul(be + 2, be2, X, ARF_PREC_EXACT);
            }
            /* the end point u = 1 */
            acb_zero(mu + endt);
            acb_one(al + endt);
            acb_set_si(be + endt, -1);

            acb_mul(ulam, lam, X, wp);

            acb_set_d_d(t, vr[side], vi[side]);
            acb_div(via, t, X, 53);
            acb_set_round(via, via, 53);
            mag_zero(arb_radref(acb_realref(via)));
            mag_zero(arb_radref(acb_imagref(via)));

            ok = _acb_hypgeom_integrate_exp_log_via(I[side], via, ulam, mu, al, be, m, 0, endt,
                -INFINITY, 0, prec);

            if (ok)
            {
                acb_ptr Lx = (side == 0) ? La : Lb;

                /* log(t - 1) = Log(c (t - 1)) + g, g = -+pi i - Log(-c) */
                acb_neg(t, c);
                acb_log(t, t, wp);
                acb_neg(t, t);
                acb_const_pi(u, wp);
                if (side == 0)
                    arb_sub(acb_imagref(t), acb_imagref(t), acb_realref(u), wp);
                else
                    arb_add(acb_imagref(t), acb_imagref(t), acb_realref(u), wp);

                /* the branches at X */
                acb_log(Lx + 0, X, wp);
                acb_sub_ui(u, X, 1, wp);
                acb_mul(u, u, c, wp);
                acb_log(Lx + 1, u, wp);
                acb_add(Lx + 1, Lx + 1, t, wp);
                if (third)
                {
                    acb_mul(u, be2, X, wp);
                    acb_add(u, u, al2, wp);
                    acb_log(Lx + 2, u, wp);
                }

                acb_mul(t, t, m1, wp);
                acb_exp(t, t, wp);
                acb_mul(I[side], I[side], t, wp);
                acb_mul(I[side], I[side], X, wp);
            }
        }

        if (ok)
        {
            /* the logarithms of P_a continued to s, and to the end of
               P_b, where they must agree with those of P_b */
            acb_struct Ls[3];
            acb_t Xat, Xbt;
            slong ep = wp + euler_log_bits(a1, m1, third ? mu2 : m1);

            acb_init(Xat); acb_init(Xbt);
            for (j = 0; j < 3; j++)
                acb_init(Ls + j);

            if (ser)
            {
                acb_set(Xat, Wseg + 0);
                acb_set(Xbt, Wseg + 1);
            }
            else
            {
                acb_sub(Xat, S, d, ARF_PREC_EXACT);
                acb_add(Xbt, S, d, ARF_PREC_EXACT);
            }

            ok = loop_same_branch(La, Xat, Xbt, Lb, p0, nt, wp);

            for (j = 0; j < nt && ok; j++)
                ok = loop_cont_log(Ls + j, La + j, Xat, S, p0 + j, ep);

            if (ok)
            {
                acb_mul(E, lam, S, ep);
                for (j = 0; j < nt; j++)
                    acb_addmul(E, Ls + j, tmu + j, ep);
                acb_exp(E, E, wp);

                if (ser)
                    acb_mul(Mid, Mid, E, wp);
                else if (loop_mid_general(Mid, S, d, lam, tmu, tal, tbe, nt, ep))
                    acb_mul(Mid, Mid, E, wp);
                else
                    acb_indeterminate(Mid);

                acb_add(L, I[0], Mid, wp);
                acb_sub(L, L, I[1], wp);

                if (acb_is_finite(L) && acb_rel_accuracy_bits(L) > bestacc)
                {
                    acb_set(res, L);
                    bestacc = acb_rel_accuracy_bits(L);
                    found = 1;
                }
            }

            acb_clear(Xat); acb_clear(Xbt);
            for (j = 0; j < 3; j++)
                acb_clear(Ls + j);
        }
    }

cleanup:
    acb_clear(X); acb_clear(S); acb_clear(d); acb_clear(cand[0]); acb_clear(cand[1]);
    acb_clear(via); acb_clear(ulam); acb_clear(c); acb_clear(t); acb_clear(u);
    acb_clear(I[0]); acb_clear(I[1]); acb_clear(L); acb_clear(Mid); acb_clear(E); acb_clear(p2);
    _acb_vec_clear(Np, 5);
    _acb_vec_clear(Qp, 5);
    _acb_vec_clear(Wseg, 2);
    for (j = 0; j < 4; j++)
    {
        acb_clear(mu + j); acb_clear(al + j); acb_clear(be + j);
    }
    for (j = 0; j < 3; j++)
    {
        acb_clear(tmu + j); acb_clear(tal + j); acb_clear(tbe + j);
        acb_clear(La + j); acb_clear(Lb + j); acb_clear(p0 + j);
    }
    return found;
}

/* The loop integral [DLMF 13.4.9]

       M(a, b, z) / Gamma(b) = Gamma(1 + a - b) / (2 pi i Gamma(a))
                                 int_0^(1+) e^(z t) t^(a-1) (t - 1)^(b-a-1) dt

   for Re(a) >= 1 and any b (1 + a - b not a nonpositive integer), where
   the loop starts at 0 with arg(t - 1) = -pi and goes around 1 in the
   positive sense.  It continues the Euler integral to Re(b - a) < 1.

   The loop of steepest descent leaves the valley at 0, passes a saddle
   point s of the integrand and returns to the valley at 0 on the other
   side of 1.  It is split at the points X_a = s - d and X_b = s + d, one
   width d = sqrt(-1 / phi''(s)) (oriented in the positive sense around
   1) away from s on the line of descent, which are exact numbers: the
   loop is the path P_a from 0 to X_a, plus the segment from X_a to X_b
   through s, minus the path P_b from 0 to X_b.  The paths are planned
   from polygons by way of a point (exp_log_integration.c), with
   log(t - 1) continued along them from -pi i and pi i at 0: for s in the
   sector |arg(s - 1)| < pi / 4 or close to the real axis beyond 1, by
   way of 1 -+ i Y; otherwise the polygon by way of 2 - p (the
   reflection at 1 of a point p of the segment [0, s], s/2 for small s)
   and the polygon by way of p, between which is 1.  On each, the logarithm of t - 1 is taken as Log(c (t - 1)) +
   const with a Gaussian integer c for which the cut runs to the other
   path.  With t = X u, the integrals are over u from 0 to 1 (with a
   term of exponent zero that vanishes at u = 1, for the end point).  The
   short segment is integrated by a power series (loop_mid).  The higher one of
   the two saddle points is taken first, and the other one if the
   result cancels (the loop of steepest descent then does not pass the
   first one). */
int
_acb_hypgeom_1f1_loop_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    int regularized, slong prec)
{
    acb_struct mu[3], al[3], be[3];
    acb_t a1, m1, X, S, d, cand[2], via, lam, c, ca, ga, t, u, I[2], L, Mid, Escal;
    acb_ptr Wseg;
    slong wp, sp, bestacc = -WORD_MAX;
    int ok = 0, found = 0, nc, k, side, j, ser;
    double phis[2];

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(z))
        return 0;

    wp = prec + 10 + euler_log_bits(a, b, z);
    sp = 64 + euler_log_bits(a, b, z);

    acb_init(a1); acb_init(m1); acb_init(X); acb_init(S); acb_init(d);
    acb_init(cand[0]); acb_init(cand[1]);
    acb_init(via); acb_init(lam); acb_init(c); acb_init(ca); acb_init(ga);
    acb_init(t); acb_init(u);
    acb_init(I[0]); acb_init(I[1]); acb_init(L); acb_init(Mid); acb_init(Escal);
    Wseg = _acb_vec_init(2);
    for (j = 0; j < 3; j++)
    {
        acb_init(mu + j); acb_init(al + j); acb_init(be + j);
    }

    acb_sub_ui(a1, a, 1, wp);
    acb_sub(m1, b, a, wp);
    acb_sub_ui(m1, m1, 1, wp);

    /* Gamma(1 + a - b) = Gamma(-m1) */
    acb_neg(t, m1);
    if (!arb_is_nonnegative(acb_realref(a1))
        || (acb_contains_int(t) && !arb_is_positive(acb_realref(t))))
        goto cleanup;

    /* the saddle points: z t^2 + (a1 + m1 - z) t - a1 = 0 */
    nc = 0;
    if (acb_is_zero(z))
    {
        acb_add(t, a1, m1, sp);
        acb_div(cand[0], a1, t, sp);
        nc = 1;
    }
    else
    {
        acb_add(t, a1, m1, sp);
        acb_sub(t, t, z, sp);        /* B */
        acb_sqr(u, t, sp);
        acb_mul(c, z, a1, sp);
        acb_addmul_ui(u, c, 4, sp);
        acb_sqrt(u, u, sp);          /* sqrt(B^2 + 4 z a1) */
        acb_sub(cand[0], u, t, sp);
        acb_neg(cand[1], u);
        acb_sub(cand[1], cand[1], t, sp);
        acb_mul_2exp_si(c, z, 1);
        acb_div(cand[0], cand[0], c, sp);
        acb_div(cand[1], cand[1], c, sp);
        nc = 2;
    }

    /* (the higher one first: Re of the exponent with principal logs) */
    for (k = 0; k < nc; k++)
    {
        acb_log(t, cand[k], 64);
        acb_mul(t, t, a1, 64);
        acb_sub_ui(u, cand[k], 1, 64);
        acb_log(u, u, 64);
        acb_addmul(t, u, m1, 64);
        acb_addmul(t, z, cand[k], 64);
        phis[k] = arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR);
        if (!acb_is_finite(t))
            phis[k] = -1e300;
    }
    if (nc == 2 && phis[1] > phis[0])
        acb_swap(cand[0], cand[1]);

    for (k = 0; k < nc && bestacc < prec - 16; k++)
    {
        double xr, xi, vr[2], vi[2], dr[2], di[2], Y, sr, si;

        /* s (exact) and d = sqrt(-1 / phi''(s)), phi'' = -a1/s^2 - m1/(s-1)^2,
           oriented in the positive sense around 1 */
        acb_set_round(S, cand[k], sp);
        mag_zero(arb_radref(acb_realref(S)));
        mag_zero(arb_radref(acb_imagref(S)));
        if (!acb_is_finite(S) || acb_is_zero(S) || acb_is_one(S))
            continue;
        /* (a saddle point of moderate size, with parts not below 2^-sp |s|) */
        {
            mag_t ms, mx;
            int skip;
            mag_init(ms); mag_init(mx);
            acb_get_mag(ms, S);
            skip = (mag_cmp_2exp_si(ms, 1000) > 0 || mag_cmp_2exp_si(ms, -1000) < 0);
            mag_mul_2exp_si(mx, ms, -sp);
            if (arf_cmpabs_mag(arb_midref(acb_realref(S)), mx) < 0)
                arb_zero(acb_realref(S));
            if (arf_cmpabs_mag(arb_midref(acb_imagref(S)), mx) < 0)
                arb_zero(acb_imagref(S));
            mag_clear(ms); mag_clear(mx);
            if (skip || acb_is_zero(S) || acb_is_one(S))
                continue;
        }

        acb_sqr(t, S, sp);
        acb_div(t, a1, t, sp);
        acb_sub_ui(u, S, 1, sp);
        acb_sqr(u, u, sp);
        acb_div(u, m1, u, sp);
        acb_add(t, t, u, sp);
        acb_inv(t, t, sp);
        acb_sqrt(d, t, sp);
        /* (at most a quarter of the distances to 0 and 1, which keeps
           the expansions at s analytic on the segment) */
        {
            mag_t m1m, m2m;
            mag_init(m1m); mag_init(m2m);
            acb_get_mag_lower(m1m, S);
            acb_sub_ui(u, S, 1, sp);
            acb_get_mag_lower(m2m, u);
            mag_min(m1m, m1m, m2m);
            mag_mul_2exp_si(m1m, m1m, -2);
            acb_get_mag(m2m, d);
            if (mag_is_zero(m1m) || !mag_is_finite(m2m))
                acb_indeterminate(d);
            else
            {
                slong sh = 0;
                while (mag_cmp(m2m, m1m) > 0 && sh < 100)
                {
                    mag_mul_2exp_si(m2m, m2m, -1);
                    sh++;
                }
                acb_mul_2exp_si(d, d, -sh);
            }
            mag_clear(m1m); mag_clear(m2m);
        }
        acb_set_round(d, d, 30);
        mag_zero(arb_radref(acb_realref(d)));
        mag_zero(arb_radref(acb_imagref(d)));
        if (!acb_is_finite(d) || acb_is_zero(d))
            continue;

        /* (the exact numbers s -+ d of at most sp + 100 bits: d not below
           2^-(sp-40) |s|, and its parts not below 2^-40 |d|) */
        {
            mag_t ms, md, mx;
            int skip;
            mag_init(ms); mag_init(md); mag_init(mx);
            acb_get_mag(ms, S);
            acb_get_mag(md, d);
            mag_mul_2exp_si(mx, ms, -(sp - 40));
            skip = (mag_cmp(md, mx) < 0);
            mag_mul_2exp_si(mx, md, -40);
            if (arf_cmpabs_mag(arb_midref(acb_realref(d)), mx) < 0)
                arb_zero(acb_realref(d));
            if (arf_cmpabs_mag(arb_midref(acb_imagref(d)), mx) < 0)
                arb_zero(acb_imagref(d));
            mag_clear(ms); mag_clear(md); mag_clear(mx);
            if (skip || acb_is_zero(d))
                continue;
        }
        /* Im(d conj(s - 1)) > 0 */
        acb_sub_ui(u, S, 1, sp);
        acb_conj(u, u);
        acb_mul(u, u, d, sp);
        if (arf_sgn(arb_midref(acb_imagref(u))) < 0)
            acb_neg(d, d);

        sr = arf_get_d(arb_midref(acb_realref(S)), ARF_RND_NEAR);
        si = arf_get_d(arb_midref(acb_imagref(S)), ARF_RND_NEAR);

        /* the polygons for P_a (side 0) and P_b (side 1), from s */
        if (fabs(si) <= 0.1 * FLINT_MAX(1.0, fabs(sr)) || fabs(si) < sr - 1.0)
        {
            /* close to the real axis, or in the sector |arg(s - 1)| <
               pi / 4: beyond 1, by way of 1 -+ i Y */
            if (!(sr > 1.0))
                continue;
            Y = FLINT_MAX(0.5, sr - 1.0) + 2.0 * fabs(si);
            vr[0] = vr[1] = 1.0;
            vi[0] = -Y;
            vi[1] = Y;
            dr[0] = 0.0; di[0] = 1.0;
            dr[1] = 0.0; di[1] = -1.0;
        }
        else
        {
            /* the polygon by way of 2 - p (below 1 if Im(s) > 0) and
               the polygon by way of p = tau s, the point of the segment
               [0, s] on the bisector of the angle at 1 between 0 and s,
               tau = 1 / (1 + |s - 1|) (about 1/2 for small s; for large
               s, the directions from 1 to 0 and to s are close to
               opposite, and the cuts are at angles of about pi / 4 or
               more from them, which their rounding to the eight
               directions keeps) */
            int q = (si > 0.0) ? 0 : 1;
            double tau = 1.0 / (1.0 + hypot(sr - 1.0, si));
            vr[q] = 2.0 - tau * sr; vi[q] = -tau * si;
            vr[1 - q] = tau * sr; vi[1 - q] = tau * si;
            /* the cut of the polygon runs to the other one, and conversely */
            dr[q] = tau * sr - 1.0; di[q] = tau * si;
            dr[1 - q] = 1.0 - tau * sr; di[1 - q] = -tau * si;
        }

        /* the polygons avoid the cut of t^(a-1) */
        if ((vi[0] == 0.0 && vr[0] <= 0.0) || (vi[1] == 0.0 && vr[1] <= 0.0)
            || loop_seg_meets_cut(vr[0], vi[0], sr, si) || loop_seg_meets_cut(vr[1], vi[1], sr, si))
            continue;

        /* At high precision with a sharp saddle point: the segment
           through s by the saddle-point series (exp_log_series.c), out to
           where the integrand is negligible, between the ends Wm and Wp
           of P_a and P_b; with the logarithms of t and c_j (t - 1)
           rotated so that their cuts are far from s (and the branch of
           P_a restored afterwards) */
        ser = 0;
        {
            acb_struct smu[2], sal[2], sbe[2];
            acb_t sk, sc, cj;
            int jj;

            for (jj = 0; jj < 2; jj++)
            {
                acb_init(smu + jj); acb_init(sal + jj); acb_init(sbe + jj);
            }
            acb_init(sk); acb_init(sc); acb_init(cj);

            acb_set(smu + 0, a1);
            acb_set(smu + 1, m1);
            for (jj = 0; jj < 2; jj++)
            {
                /* c = the unit closest to conj(w) / |w|, w = s or s - 1 */
                double wr = sr - jj, wi = si;
                if (fabs(wr) >= fabs(wi))
                    acb_set_si(cj, (wr >= 0.0) ? 1 : -1);
                else
                    acb_set_si_si(cj, 0, (wi >= 0.0) ? -1 : 1);
                acb_set(sbe + jj, cj);
                if (jj == 1)
                    acb_neg(sal + jj, cj);
                else
                    acb_zero(sal + jj);
            }

            /* the scale: phi at s with these logarithms (konst = 0) */
            acb_mul(sc, z, S, wp);
            for (jj = 0; jj < 2; jj++)
            {
                acb_mul(t, sbe + jj, S, wp);
                acb_add(t, t, sal + jj, wp);
                acb_log(t, t, wp);
                acb_addmul(sc, t, smu + jj, wp);
            }

            if (_acb_hypgeom_exp_log_series_segment(Mid, Wseg, Wseg + 1, z, smu, sal, sbe,
                    sk, S, 2, d, 1e300, sc, -(prec + 10) * 0.6931471805599453, prec))
            {
                ser = 1;
                acb_set(Escal, sc);
            }

            for (jj = 0; jj < 2; jj++)
            {
                acb_clear(smu + jj); acb_clear(sal + jj); acb_clear(sbe + jj);
            }
            acb_clear(sk); acb_clear(sc); acb_clear(cj);
        }

        ok = 1;
        for (side = 0; side < 2 && ok; side++)
        {
            /* X = s -+ d, or the ends of the series segment */
            if (ser)
                acb_set(X, Wseg + side);
            else if (side == 0)
                acb_sub(X, S, d, ARF_PREC_EXACT);
            else
                acb_add(X, S, d, ARF_PREC_EXACT);
            xr = arf_get_d(arb_midref(acb_realref(X)), ARF_RND_NEAR);
            xi = arf_get_d(arb_midref(acb_imagref(X)), ARF_RND_NEAR);
            if (acb_is_zero(X) || (xi == 0.0 && xr <= 0.0))
            {
                ok = 0;
                break;
            }

            /* t^(a-1): Log(X u) */
            acb_set(mu + 0, a1);
            acb_zero(al + 0);
            acb_set(be + 0, X);
            /* (t - 1)^(b-a-1): Log(c (X u - 1)) */
            loop_rotation(c, dr[side], di[side]);
            acb_set(mu + 1, m1);
            acb_neg(al + 1, c);
            acb_mul(be + 1, c, X, ARF_PREC_EXACT);
            /* the end point u = 1 */
            acb_zero(mu + 2);
            acb_one(al + 2);
            acb_set_si(be + 2, -1);

            acb_mul(lam, z, X, wp);

            /* the point of the polygon, as u */
            acb_set_d_d(t, vr[side], vi[side]);
            acb_div(via, t, X, 53);
            acb_set_round(via, via, 53);
            mag_zero(arb_radref(acb_realref(via)));
            mag_zero(arb_radref(acb_imagref(via)));

            ok = _acb_hypgeom_integrate_exp_log_via(I[side], via, lam, mu, al, be, 3, 0, 2,
                -INFINITY, 0, prec);

            if (ok)
            {
                /* log(t - 1) = Log(c (t - 1)) + g, g = -+pi i - Log(-c) */
                acb_neg(t, c);
                acb_log(t, t, wp);
                acb_neg(t, t);
                acb_const_pi(u, wp);
                if (side == 0)
                    arb_sub(acb_imagref(t), acb_imagref(t), acb_realref(u), wp);
                else
                    arb_add(acb_imagref(t), acb_imagref(t), acb_realref(u), wp);
                if (side == 0)
                {
                    acb_set(ca, c);
                    acb_set(ga, t);
                }
                acb_mul(t, t, m1, wp);
                acb_exp(t, t, wp);
                acb_mul(I[side], I[side], t, wp);
                acb_mul(I[side], I[side], X, wp);
            }
        }

        if (ok)
        {
            /* the segment from s - d to s + d, with the branch of P_a:
               exp(phi(s)) int_{-d}^{d} exp(psi(tau)) dtau */
            acb_t s1, D, E;
            slong ep = wp + euler_log_bits(a, b, z);

            acb_init(s1); acb_init(D); acb_init(E);

            acb_sub_ui(s1, S, 1, ep);
            /* D = z + a1 / s + m1 / (s - 1) */
            acb_div(D, a1, S, ep);
            acb_div(t, m1, s1, ep);
            acb_add(D, D, t, ep);
            acb_add(D, D, z, ep);
            /* phi(s) = z s + a1 log(s) + m1 log(s - 1), with the
               logarithms continued from the end X_a = s - d of P_a:
               log(X_a) + log(1 + d / X_a), Log(c_a (X_a - 1)) + g_a +
               log(1 + d / (X_a - 1)) */
            acb_sub(X, S, d, ARF_PREC_EXACT);
            acb_log(E, X, ep);
            acb_div(t, d, X, ep);
            acb_log1p(t, t, ep);
            acb_add(E, E, t, ep);
            acb_mul(E, E, a1, ep);
            acb_sub_ui(u, X, 1, ep);
            acb_div(t, d, u, ep);
            acb_log1p(t, t, ep);
            acb_mul(u, u, ca, ep);
            acb_log(u, u, ep);
            acb_add(t, t, u, ep);
            acb_add(t, t, ga, ep);
            acb_addmul(E, t, m1, ep);
            acb_addmul(E, z, S, ep);
            acb_exp(E, E, wp);

            if (ser)
            {
                /* the branch of P_a at Wm, continued to s:
                   log t from Log(Wm), log(t - 1) from Log(c_a (Wm - 1)) + g_a */
                acb_t L0, Lt, Lt1, zero1;
                acb_init(L0); acb_init(Lt); acb_init(Lt1); acb_init(zero1);

                acb_log(L0, Wseg + 0, ep);
                acb_zero(zero1);
                ser = loop_cont_log(Lt, L0, Wseg + 0, S, zero1, ep);
                acb_sub_ui(u, Wseg + 0, 1, ep);
                acb_mul(u, u, ca, ep);
                acb_log(L0, u, ep);
                acb_add(L0, L0, ga, ep);
                acb_one(zero1);
                ser = ser && loop_cont_log(Lt1, L0, Wseg + 0, S, zero1, ep);

                acb_mul(E, Lt, a1, ep);
                acb_addmul(E, Lt1, m1, ep);
                acb_addmul(E, z, S, ep);
                acb_exp(E, E, wp);

                if (ser)
                    acb_mul(Mid, Mid, E, wp);
                else
                    acb_indeterminate(Mid);

                acb_clear(L0); acb_clear(Lt); acb_clear(Lt1); acb_clear(zero1);
            }
            else if (loop_mid(Mid, S, d, a1, m1, D, ep))
                acb_mul(Mid, Mid, E, wp);
            else
                acb_indeterminate(Mid);

            acb_clear(s1); acb_clear(D); acb_clear(E);

            /* L = I_a + Mid - I_b */
            acb_add(L, I[0], Mid, wp);
            acb_sub(L, L, I[1], wp);
            loop_finish(L, a, b, m1, regularized, wp);

            if (acb_is_real(a) && acb_is_real(b) && acb_is_real(z))
                arb_zero(acb_imagref(L));

            if (acb_is_finite(L) && acb_rel_accuracy_bits(L) > bestacc)
            {
                acb_set_round(res, L, prec);
                bestacc = acb_rel_accuracy_bits(L);
                found = 1;
            }
        }
    }

    /* For Re(z) < 0, also (and if no saddle point gives the loop) the
       split at infinity: the loop is the integral over a ray from 0 in a
       direction of decay of exp(z t) below 1 minus that over a ray above 1
       (the loop of steepest descent can pass the valley at infinity on
       the right) */
    if (bestacc < prec - 16 && arb_is_negative(acb_realref(z)))
    {
        static const int rdirs[3][2] = { { 1, 1 }, { 2, 1 }, { 1, 2 } };
        double zr, zi, best;
        int bi, i;

        zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);

        ok = 1;
        for (side = 0; side < 2 && ok; side++)
        {
            /* the direction (Im < 0 for P_a), of the strongest decay */
            best = 0.25;
            bi = -1;
            for (i = 0; i < 3; i++)
            {
                double dr = rdirs[i][0], di = (side == 0) ? -rdirs[i][1] : rdirs[i][1];
                double dec = -(zr * dr - zi * di) / (hypot(zr, zi) * hypot(dr, di));
                if (dec > best)
                {
                    best = dec;
                    bi = i;
                }
            }
            if (bi < 0)
            {
                ok = 0;
                break;
            }
            acb_set_si_si(via, rdirs[bi][0], (side == 0) ? -rdirs[bi][1] : rdirs[bi][1]);

            acb_set(mu + 0, a1);
            acb_zero(al + 0);
            acb_one(be + 0);
            acb_onei(c);
            if (side == 1)
                acb_neg(c, c);
            acb_set(mu + 1, m1);
            acb_neg(al + 1, c);
            acb_set(be + 1, c);

            ok = _acb_hypgeom_integrate_exp_log(I[side], via, z, mu, al, be, 2, 0, -1, 1,
                -INFINITY, prec);

            if (ok)
            {
                /* log(t - 1) = Log(c (t - 1)) + g, g = -+pi i - Log(-c) */
                acb_neg(t, c);
                acb_log(t, t, wp);
                acb_neg(t, t);
                acb_const_pi(u, wp);
                if (side == 0)
                    arb_sub(acb_imagref(t), acb_imagref(t), acb_realref(u), wp);
                else
                    arb_add(acb_imagref(t), acb_imagref(t), acb_realref(u), wp);
                acb_mul(t, t, m1, wp);
                acb_exp(t, t, wp);
                acb_mul(I[side], I[side], t, wp);
            }
        }

        if (ok)
        {
            acb_sub(L, I[0], I[1], wp);
            loop_finish(L, a, b, m1, regularized, wp);

            if (acb_is_finite(L) && acb_rel_accuracy_bits(L) > bestacc)
            {
                acb_set_round(res, L, prec);
                bestacc = acb_rel_accuracy_bits(L);
                found = 1;
            }
        }
    }

    ok = found;

cleanup:
    acb_clear(a1); acb_clear(m1); acb_clear(X); acb_clear(S); acb_clear(d);
    acb_clear(cand[0]); acb_clear(cand[1]);
    acb_clear(via); acb_clear(lam); acb_clear(c); acb_clear(ca); acb_clear(ga);
    acb_clear(t); acb_clear(u);
    acb_clear(I[0]); acb_clear(I[1]); acb_clear(L); acb_clear(Mid); acb_clear(Escal);
    _acb_vec_clear(Wseg, 2);
    for (j = 0; j < 3; j++)
    {
        acb_clear(mu + j); acb_clear(al + j); acb_clear(be + j);
    }
    return ok;
}


void
_acb_hypgeom_1f1_integration_paths(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    int regularized, slong prec)
{
    acb_t t, a1, ba1, I;
    slong wp = prec + 10 + euler_extra_bits(a, b);
    int ok;

    acb_init(t);
    acb_init(a1);
    acb_init(ba1);
    acb_init(I);

    acb_sub_ui(a1, a, 1, wp);
    acb_sub(ba1, b, a, wp);
    acb_sub_ui(ba1, ba1, 1, wp);

    ok = acb_is_finite(z) && acb_is_finite(a1) && acb_is_finite(ba1);

    if (ok && !(arb_is_nonnegative(acb_realref(a1)) && arb_is_nonnegative(acb_realref(ba1))))
    {
        /* Outside of the domain of the Euler integral: from two
           integrals for U, also for exp(z) 1F1(b - a, b, -z) (where the
           function oscillates), otherwise from the loop integral (also
           for exp(z) 1F1(b - a, b, -z)). */
        if (arb_is_nonnegative(acb_realref(ba1)))
        {
            ok = _acb_hypgeom_2u_integration(I, a, b, z, 0, regularized, prec);
        }
        else if (arb_is_nonnegative(acb_realref(a1)))
        {
            acb_sub(ba1, b, a, wp);
            acb_neg(a1, z);
            ok = _acb_hypgeom_2u_integration(I, ba1, b, a1, 0, regularized, prec);
            if (ok)
            {
                acb_exp(t, z, wp);
                acb_mul(I, I, t, wp);
            }
            acb_sub_ui(a1, a, 1, wp);
            acb_sub(ba1, b, a, wp);
            acb_sub_ui(ba1, ba1, 1, wp);
        }
        else
            ok = 0;

        /* (also where the two integrals cancel by more than half of
           the bits: where the function is recessive, which the loop
           of steepest descent gives without the cancellation; the
           more accurate one) */
        if ((!ok || acb_rel_accuracy_bits(I) < prec / 2) && arb_is_nonnegative(acb_realref(a1)))
        {
            if (_acb_hypgeom_1f1_loop_integration(t, a, b, z, regularized, prec)
                && (!ok || acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(I)))
            {
                acb_swap(I, t);
                ok = 1;
            }
        }

        if ((!ok || acb_rel_accuracy_bits(I) < prec / 2) && arb_is_nonnegative(acb_realref(ba1)))
        {
            acb_t L;
            acb_init(L);
            acb_sub(ba1, b, a, wp);
            acb_neg(a1, z);
            if (_acb_hypgeom_1f1_loop_integration(L, ba1, b, a1, regularized, prec))
            {
                acb_exp(t, z, wp + euler_log_bits(z, z, z));
                acb_mul(L, L, t, wp);
                if (!ok || acb_rel_accuracy_bits(L) > acb_rel_accuracy_bits(I))
                {
                    acb_swap(I, L);
                    ok = 1;
                }
            }
            acb_clear(L);
        }

        if (ok)
        {
            /* (real for real parameters and argument: the bounds for
               inexact input in the pieces above are complex) */
            if (acb_is_real(a) && acb_is_real(b) && acb_is_real(z))
                arb_zero(acb_imagref(I));
            acb_set_round(res, I, prec);
        }
        else
            acb_indeterminate(res);

        acb_clear(t);
        acb_clear(a1);
        acb_clear(ba1);
        acb_clear(I);
        return;
    }

    ok = ok && _acb_hypgeom_1f1_integral(I, a1, ba1, z, prec);

    if (ok)
    {
        /* Gamma(b) / (Gamma(a) Gamma(b - a)) */
        if (!regularized)
        {
            acb_gamma(t, b, wp);
            acb_mul(I, I, t, wp);
        }
        acb_rgamma(t, a, wp);
        acb_mul(I, I, t, wp);
        acb_sub(t, b, a, wp);
        acb_rgamma(t, t, wp);
        acb_mul(I, I, t, wp);
        acb_set_round(res, I, prec);
    }
    else
        acb_indeterminate(res);

    acb_clear(t);
    acb_clear(a1);
    acb_clear(ba1);
    acb_clear(I);
}

static int
_acb_hypgeom_u_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z, slong prec)
{
    acb_t t, a1, ba1, I;
    slong wp = prec + 10 + euler_extra_bits(a, b);
    int ok;

    acb_init(t);
    acb_init(a1);
    acb_init(ba1);
    acb_init(I);

    acb_sub_ui(a1, a, 1, wp);
    acb_sub(ba1, b, a, wp);
    acb_sub_ui(ba1, ba1, 1, wp);

    ok = acb_is_finite(z) && acb_is_finite(a1) && acb_is_finite(ba1)
        && arb_is_nonnegative(acb_realref(a1));
    ok = ok && _acb_hypgeom_u_integral(I, a1, ba1, z, prec);

    if (ok)
    {
        acb_rgamma(t, a, wp);
        acb_mul(res, I, t, wp);
    }

    acb_clear(t);
    acb_clear(a1);
    acb_clear(ba1);
    acb_clear(I);
    return ok;
}

/* U(a, b, z) for Re(z) <= 0 (and Re(b - a) >= 1) by the connection
   formula [DLMF 13.2.41],

       U(a, b, z) = Gamma(b - a) e^(s pi i a) M(a, b, z) / Gamma(b)
                      - e^(s pi i b) e^z Gamma(b - a) U(b - a, b, z e^(s pi i)) / Gamma(a),

   with s = -1 for Im(z) >= 0 and 1 otherwise (z e^(s pi i) in the right
   half-plane): M(a, b, z) = e^z M(b - a, b, -z) from the loop integral
   (or the Euler integral), and the second term from the integral of
   the first kind. */
static int
_acb_hypgeom_u_left(acb_t res, const acb_t a, const acb_t b, const acb_t z, slong prec)
{
    acb_t m1, a1, ba, t, u, Mr, J;
    slong wp;
    int ok = 0, sgn;

    if (arb_is_nonnegative(acb_imagref(z)))
        sgn = -1;
    else if (arb_is_negative(acb_imagref(z)))
        sgn = 1;
    else
        return 0;

    wp = prec + 10 + euler_log_bits(a, b, z);

    acb_init(m1); acb_init(a1); acb_init(ba); acb_init(t); acb_init(u);
    acb_init(Mr); acb_init(J);

    acb_sub(ba, b, a, wp);
    acb_sub_ui(m1, ba, 1, wp);
    acb_sub_ui(a1, a, 1, wp);

    if (!arb_is_nonnegative(acb_realref(m1)))
        goto cleanup;

    /* M(a, b, z) / Gamma(b) = e^z M(b - a, b, -z) / Gamma(b) */
    acb_neg(t, z);
    if (arb_is_nonnegative(acb_realref(a1)))
    {
        /* (the Euler integral) */
        ok = _acb_hypgeom_1f1_integral(Mr, m1, a1, t, prec);
        if (ok)
        {
            acb_rgamma(u, ba, wp);
            acb_mul(Mr, Mr, u, wp);
            acb_rgamma(u, a, wp);
            acb_mul(Mr, Mr, u, wp);
        }
    }
    else
        ok = _acb_hypgeom_1f1_loop_integration(Mr, ba, b, t, 1, prec);

    /* Gamma(b - a) U(b - a, b, z e^(s pi i)) */
    ok = ok && u_integral(J, m1, a1, z, sgn, prec);

    if (ok)
    {
        acb_exp(t, z, wp + euler_log_bits(z, z, z));
        acb_mul(Mr, Mr, t, wp);
        acb_mul(J, J, t, wp);

        /* Gamma(b - a) e^(s pi i a) M_reg */
        acb_gamma(t, ba, wp);
        acb_mul(Mr, Mr, t, wp);
        acb_set(t, a);
        if (sgn < 0)
            acb_neg(t, t);
        acb_exp_pi_i(t, t, wp);
        acb_mul(Mr, Mr, t, wp);

        /* e^(s pi i b) J / Gamma(a) */
        acb_set(t, b);
        if (sgn < 0)
            acb_neg(t, t);
        acb_exp_pi_i(t, t, wp);
        acb_mul(J, J, t, wp);
        acb_rgamma(t, a, wp);
        acb_mul(J, J, t, wp);

        acb_sub(t, Mr, J, wp);

        ok = acb_is_finite(t);
        if (ok)
            acb_set_round(res, t, prec);
    }

cleanup:
    acb_clear(m1); acb_clear(a1); acb_clear(ba); acb_clear(t); acb_clear(u);
    acb_clear(Mr); acb_clear(J);
    return ok;
}

/* The integrals over the two paths of the Hankel loop for U (below):
   I[0] over P_a, I[1] over P_b, from the points Sa and Sb instead of -1
   if not NULL (in the left half-plane, where the branches of log(t) of
   the two paths agree); oks[side] whether it was found, as for the paths
   from -1.  With Sa = Sb = NULL, as from -1. */
static void
u_loop_paths(acb_ptr I, int * oks, const acb_t a1, const acb_t m1, const acb_t z,
    const acb_t Sa, const acb_t Sb, slong wp, slong prec)
{
    acb_struct mu[3], al[3], be[3];
    acb_t dir, lam, rho, t;
    double zr, zi;
    int side, j;

    acb_init(dir); acb_init(lam); acb_init(rho); acb_init(t);
    for (j = 0; j < 3; j++)
    {
        acb_init(mu + j); acb_init(al + j); acb_init(be + j);
    }

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);

    for (side = 0; side < 2; side++)
    {
        /* the direction rho of the ray (side 0 = P_a: below 0) in the
           middle of the sector of decay of exp(-z t) on its side of the
           direction 0: (-pi/2 - arg z, 0) or (0, pi/2 - arg z); as an
           exact number of a few bits, with t = -1 + rho v (or S + rho v),
           v >= 0 */
        acb_srcptr S = (side == 0) ? Sa : Sb;
        double th, az = atan2(zi, zr);
        th = (side == 0) ? 0.5 * (-1.5707963267948966 - az) : 0.5 * (1.5707963267948966 - az);
        oks[side] = 0;
        if (fabs(th) < 0.02)
            continue;
        acb_set_d_d(rho, ldexp(floor(ldexp(cos(th), 12) + 0.5), -12),
            ldexp(floor(ldexp(sin(th), 12) + 0.5), -12));

        if (S != NULL)
        {
            /* (exactly) The ray from S passes below 0 (side 0) or above
               (side 1): Re(S) < 0 and Im(S conj(rho)) < 0 or > 0 (Re(rho)
               > 0).  And S is in the disk |t + 1| < 1 in the sector
               between the directions rho0, rho1 of the two rays from -1:
               Im((S + 1) conj(rho0)) > 0 and Im((S + 1) conj(rho1)) < 0,
               where the paths from -1 to S, by way of either ray, give
               the same branches (no singular point between them), as do
               the paths from -1 along the rays and from -1 by way of S
               (the half-strip between them avoids 0). */
            acb_t s1, r0, r1, x;
            arb_t y;
            int good;
            double th0 = 0.5 * (-1.5707963267948966 - az), th1 = 0.5 * (1.5707963267948966 - az);

            acb_init(s1); acb_init(r0); acb_init(r1); acb_init(x); arb_init(y);
            acb_set_d_d(r0, ldexp(floor(ldexp(cos(th0), 12) + 0.5), -12),
                -ldexp(floor(ldexp(sin(th0), 12) + 0.5), -12));
            acb_set_d_d(r1, ldexp(floor(ldexp(cos(th1), 12) + 0.5), -12),
                -ldexp(floor(ldexp(sin(th1), 12) + 0.5), -12));
            acb_conj(x, rho);
            acb_mul(x, S, x, ARF_PREC_EXACT);
            good = arb_is_negative(acb_realref(S)) && arb_is_positive(acb_realref(rho))
                && ((side == 0) ? arb_is_negative(acb_imagref(x)) : arb_is_positive(acb_imagref(x)));
            acb_add_ui(s1, S, 1, ARF_PREC_EXACT);
            acb_mul(x, s1, r0, ARF_PREC_EXACT);
            good = good && arb_is_positive(acb_imagref(x));
            acb_mul(x, s1, r1, ARF_PREC_EXACT);
            good = good && arb_is_negative(acb_imagref(x));
            acb_abs(y, s1, 4 * wp);
            arb_sub_ui(y, y, 1, 4 * wp);
            good = good && arb_is_negative(y);
            acb_clear(s1); acb_clear(r0); acb_clear(r1); acb_clear(x); arb_clear(y);
            if (!good)
                continue;
        }

        /* (1 + t)^(b-a-1) = (rho v)^m1, or (1 + S + rho v)^m1 */
        acb_set(mu + 0, m1);
        if (S == NULL)
            acb_zero(al + 0);
        else
            acb_add_ui(al + 0, S, 1, ARF_PREC_EXACT);
        acb_set(be + 0, rho);
        /* t^(a-1): Log(c (rho v - 1)), c = i on P_a, -i on P_b (or
           Log(c (S + rho v))) */
        acb_set(mu + 1, a1);
        acb_onei(t);
        if (side == 1)
            acb_neg(t, t);
        if (S == NULL)
            acb_neg(al + 1, t);
        else
            acb_mul(al + 1, t, S, ARF_PREC_EXACT);
        acb_mul(be + 1, t, rho, ARF_PREC_EXACT);
        acb_mul(lam, z, rho, wp);
        acb_neg(lam, lam);
        acb_one(dir);

        /* (from S, where the integrand does not vanish: a term v^0
           for the start) */
        acb_zero(mu + 2);
        acb_zero(al + 2);
        acb_one(be + 2);
        oks[side] = _acb_hypgeom_integrate_exp_log(I + side, dir, lam, mu, al, be,
            (S == NULL) ? 2 : 3, (S == NULL) ? 0 : 2, -1, 1, -INFINITY, prec);

        if (oks[side])
        {
            /* rho exp((a - 1) pi i / 2) exp(z) (the principal branch,
               arg t in (-pi, pi)); exp(-z S) from S */
            acb_mul_2exp_si(t, a1, -1);
            if (side == 0)
                acb_neg(t, t);
            acb_exp_pi_i(t, t, wp);
            acb_mul(t, t, rho, wp);
            acb_mul(I + side, I + side, t, wp);
            if (S == NULL)
                acb_set(t, z);
            else
            {
                acb_mul(t, z, S, wp);
                acb_neg(t, t);
            }
            acb_exp(t, t, wp + euler_log_bits(z, z, z));
            acb_mul(I + side, I + side, t, wp);
        }
    }

    acb_clear(dir); acb_clear(lam); acb_clear(rho); acb_clear(t);
    for (j = 0; j < 3; j++)
    {
        acb_clear(mu + j); acb_clear(al + j); acb_clear(be + j);
    }
}

/* The Hankel loop integral [DLMF 13.4.14] for Re(z) > 0,

       U(a, b, z) = e^(-pi i a) Gamma(1 - a) / (2 pi i)
                       int_inf^(0+) e^(-z t) t^(a-1) (1 + t)^(b-a-1) dt,

   over a loop from infinity (in a direction of decay of exp(-z t)) around
   0 in the positive sense back to infinity, not around -1, with arg(t)
   = 0 at the start (and 2 pi at the end), for a not a positive integer.
   For Re(b - a) >= 1 the integrand vanishes at -1, and the loop is the
   path from -1 to infinity passing above 0 (P_b) traversed backwards,
   followed by the path from -1 to infinity passing below 0 (P_a): it
   continues the integral of the first kind to Re(a) < 1, and has its
   saddle points (for a large negative a) on the two paths, which meet
   in the valley at -1.  On P_b, log(t) = Log(-i t) + pi i / 2 (the
   principal one), on P_a log(t) = Log(i t) + 3 pi i / 2 (arg t in
   (pi, 2 pi)).  With t = -1 + w, the integrals are over rays from w = 0
   in Gaussian-integer directions of decay with positive and negative
   imaginary parts (which pass above and below t = 0), planned along
   paths of steepest descent. */
int
_acb_hypgeom_u_loop_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    slong prec)
{
    acb_struct mu[2], al[2], be[2];
    acb_t m1, a1, dir, lam, rho, t, u, I[2], L, ra, Mr, best;
    slong wp, bestacc = -WORD_MAX;
    double zr, zi, za;
    int ok = 0, side, j, oks[2];

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(z))
        return 0;

    if (!arb_is_positive(acb_realref(z)))
        return _acb_hypgeom_u_left(res, a, b, z, prec);

    wp = prec + 10 + euler_log_bits(a, b, z);

    acb_init(m1); acb_init(a1); acb_init(dir); acb_init(lam); acb_init(rho); acb_init(t); acb_init(u);
    acb_init(I[0]); acb_init(I[1]); acb_init(L); acb_init(ra); acb_init(Mr); acb_init(best);
    for (j = 0; j < 2; j++)
    {
        acb_init(mu + j); acb_init(al + j); acb_init(be + j);
    }

    acb_sub(m1, b, a, wp);
    acb_sub_ui(m1, m1, 1, wp);
    acb_sub_ui(a1, a, 1, wp);

    /* Gamma(1 - a) finite */
    acb_neg(t, a1);
    if (!arb_is_nonnegative(acb_realref(m1))
        || (acb_contains_int(t) && !arb_is_positive(acb_realref(t))))
        goto cleanup;

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    za = hypot(zr, zi);
    if (!(za > 0.0 && za < 1e300))
        goto cleanup;

    u_loop_paths((acb_ptr) I, oks, a1, m1, z, NULL, NULL, wp, prec);

    /* 1 / Gamma(a) */
    acb_rgamma(ra, a, wp);

    if (oks[0] && oks[1])
    {
        /* L = e^(2 pi i (a - 1)) I_a - I_b (I_a, I_b with the principal
           branch); U = e^(-pi i a) Gamma(1 - a) / (2 pi i) L
                      = (e^(pi i a) I_a - e^(-pi i a) I_b) / (2 i sin(pi a) Gamma(a))
                      = (e^(pi i a) I_a - e^(-pi i a) I_b) Gamma(1 - a) / (2 pi i) */
        acb_exp_pi_i(t, a, wp);
        acb_mul(L, I[0], t, wp);
        acb_neg(u, a);
        acb_exp_pi_i(t, u, wp);
        acb_submul(L, I[1], t, wp);
        acb_add_ui(u, u, 1, wp);
        acb_gamma(t, u, wp);
        acb_mul(L, L, t, wp);
        acb_const_pi(u, wp);
        acb_mul_2exp_si(u, u, 1);
        acb_div(L, L, u, wp);
        acb_div_onei(L, L);

        if (acb_is_finite(L))
        {
            acb_set(best, L);
            bestacc = acb_rel_accuracy_bits(L);
        }
    }

    /* Otherwise (or if that cancels): with the loop of steepest descent
       around 0 from -1 (a loop integral of M), from one of the rays,

           U(a, b, z) = e^(+-pi i a) Gamma(b - a) M(a, b, z) / Gamma(b)
                          + I_-+ / Gamma(a)

       (the loop from -1 below 0 to infinity is the loop around 0 from -1
       in the positive sense followed by the path above 0, and the
       converse), with M(a, b, z) = e^z M(b - a, b, -z) from the loop
       integral (Re(b - a) >= 1). */
    if (bestacc < prec - 16 && (oks[0] || oks[1]))
    {
        acb_sub(u, b, a, wp);
        acb_neg(t, z);
        if (_acb_hypgeom_1f1_loop_integration(Mr, u, b, t, 1, prec))
        {
            acb_exp(t, z, wp + euler_log_bits(z, z, z));
            acb_mul(Mr, Mr, t, wp);
            acb_sub(u, b, a, wp);
            acb_gamma(t, u, wp);
            acb_mul(Mr, Mr, t, wp);

            for (side = 0; side < 2; side++)
            {
                if (!oks[side])
                    continue;
                /* side 1 (I_b): e^(pi i a); side 0 (I_a): e^(-pi i a) */
                if (side == 1)
                    acb_exp_pi_i(t, a, wp);
                else
                {
                    acb_neg(u, a);
                    acb_exp_pi_i(t, u, wp);
                }
                acb_mul(L, Mr, t, wp);
                acb_addmul(L, I[side], ra, wp);

                if (acb_is_finite(L) && acb_rel_accuracy_bits(L) > bestacc)
                {
                    acb_set(best, L);
                    bestacc = acb_rel_accuracy_bits(L);
                }
            }
        }
    }

    /* (or if those cancel: the two paths from the points s - d, s + d
       close to a saddle point s in the left half-plane instead of -1,
       where the loop of steepest descent around 0 can cross the real
       line, with d along that loop: the paths share the segment from
       -1 to s - d, on which their branches of log(t) agree, and the
       other one goes on to s + d, so that the loop is
       J_a - Mid - J_b with J_a, J_b from s -+ d and Mid the integral
       from s - d to s + d (by the power series at s, see loop_mid_general);
       as for U(-3072.3125, 2^20 + 9/16, 1.25 2^20), whose paths from -1
       cross a saddle point between -1 and s which is higher by 15000
       nats, whose contributions cancel) */
    if (bestacc < prec - 16)
    {
        _acb_hypgeom_cd A, B, C, r, s2, sd[2];
        double ph[2];
        int k, order[2];

        A.re = zr; A.im = zi;
        /* z t^2 + (z - (a - 1) - m1) t - (a - 1) = 0 */
        B.re = zr - arf_get_d(arb_midref(acb_realref(a1)), ARF_RND_NEAR)
                  - arf_get_d(arb_midref(acb_realref(m1)), ARF_RND_NEAR);
        B.im = zi - arf_get_d(arb_midref(acb_imagref(a1)), ARF_RND_NEAR)
                  - arf_get_d(arb_midref(acb_imagref(m1)), ARF_RND_NEAR);
        C.re = -arf_get_d(arb_midref(acb_realref(a1)), ARF_RND_NEAR);
        C.im = -arf_get_d(arb_midref(acb_imagref(a1)), ARF_RND_NEAR);
        /* (the smaller root from the product of the roots) */
        r = _acb_hypgeom_cd_mul(B, B);
        s2 = _acb_hypgeom_cd_mul(A, C);
        r.re -= 4.0 * s2.re; r.im -= 4.0 * s2.im;
        r = _acb_hypgeom_cd_sqrt(r);
        if (B.re * r.re + B.im * r.im < 0.0)
        {
            r.re = -r.re;
            r.im = -r.im;
        }
        s2.re = -0.5 * (B.re + r.re); s2.im = -0.5 * (B.im + r.im);
        sd[0] = _acb_hypgeom_cd_div(s2, A);
        sd[1] = _acb_hypgeom_cd_div(C, s2);

        /* the lower one first (the real part of the exponent) */
        for (k = 0; k < 2; k++)
        {
            double lt = log(hypot(sd[k].re, sd[k].im) + 1e-300), at = atan2(sd[k].im, sd[k].re);
            double l1 = 0.5 * log((1.0 + sd[k].re) * (1.0 + sd[k].re) + sd[k].im * sd[k].im + 1e-300);
            double at1 = atan2(sd[k].im, 1.0 + sd[k].re);
            ph[k] = -(zr * sd[k].re - zi * sd[k].im)
                + arf_get_d(arb_midref(acb_realref(a1)), ARF_RND_NEAR) * lt
                - arf_get_d(arb_midref(acb_imagref(a1)), ARF_RND_NEAR) * at
                + arf_get_d(arb_midref(acb_realref(m1)), ARF_RND_NEAR) * l1
                - arf_get_d(arb_midref(acb_imagref(m1)), ARF_RND_NEAR) * at1;
        }
        order[0] = (ph[1] < ph[0]); order[1] = 1 - order[0];

        for (k = 0; k < 2 && bestacc < prec - 16; k++)
        {
            _acb_hypgeom_cd q = sd[order[k]], d2, u1, u2, one_s, dd;
            acb_struct tmu[2], tal[2], tbe[2], Ls[2];
            acb_t S, D, Sa, Sb, Mid, E, nz;
            double w;
            slong e, ep;

            if (!(q.re < 0.0 && q.re > -1e300 && hypot(q.re, q.im) > 1e-300 && ph[order[k]] == ph[order[k]]))
                continue;

            /* d = w dd, at the distance w = |phi''(s)|^(-1/2) (about the
               width of the saddle point) in the direction of descent
               dd (dd^2 phi''(s) < 0) with Im(dd) >= 0 */
            u1 = _acb_hypgeom_cd_mul(q, q);
            one_s.re = 1.0 + q.re; one_s.im = q.im;
            u2 = _acb_hypgeom_cd_mul(one_s, one_s);
            dd.re = arf_get_d(arb_midref(acb_realref(a1)), ARF_RND_NEAR);
            dd.im = arf_get_d(arb_midref(acb_imagref(a1)), ARF_RND_NEAR);
            d2 = _acb_hypgeom_cd_div(dd, u1);
            dd.re = arf_get_d(arb_midref(acb_realref(m1)), ARF_RND_NEAR);
            dd.im = arf_get_d(arb_midref(acb_imagref(m1)), ARF_RND_NEAR);
            u1 = _acb_hypgeom_cd_div(dd, u2);
            d2.re = -d2.re - u1.re; d2.im = -d2.im - u1.im;
            w = 1.0 / sqrt(hypot(d2.re, d2.im) + 1e-300);
            dd.re = -1.0; dd.im = 0.0;
            dd = _acb_hypgeom_cd_div(dd, d2);
            dd = _acb_hypgeom_cd_sqrt(dd);
            u1.re = hypot(dd.re, dd.im);
            if (!(u1.re > 0.0) || !(w < 0.2 * fmin(hypot(q.re, q.im), hypot(1.0 + q.re, q.im))))
                continue;
            dd.re /= u1.re; dd.im /= u1.re;
            if (dd.im < 0.0)
            {
                dd.re = -dd.re;
                dd.im = -dd.im;
            }

            acb_init(S); acb_init(D); acb_init(Sa); acb_init(Sb); acb_init(Mid); acb_init(E); acb_init(nz);
            for (j = 0; j < 2; j++)
            {
                acb_init(tmu + j); acb_init(tal + j); acb_init(tbe + j); acb_init(Ls + j);
            }

            /* (exact, of about 40 bits) */
            e = 40 - (slong) ceil(log2(hypot(q.re, q.im)));
            acb_set_d_d(S, ldexp(floor(ldexp(q.re, e) + 0.5), -e), ldexp(floor(ldexp(q.im, e) + 0.5), -e));
            e = 40 - (slong) ceil(log2(w));
            acb_set_d_d(D, ldexp(floor(ldexp(w * dd.re, e) + 0.5), -e), ldexp(floor(ldexp(w * dd.im, e) + 0.5), -e));
            acb_sub(Sa, S, D, ARF_PREC_EXACT);
            acb_add(Sb, S, D, ARF_PREC_EXACT);

            u_loop_paths((acb_ptr) I, oks, a1, m1, z, Sa, Sb, wp, prec);

            if (oks[0] && oks[1] && arb_is_negative(acb_realref(Sa)) && arb_is_negative(acb_realref(Sb)))
            {
                /* Mid: e^(-z t) (1 + t)^m1 t^(a-1), with log(t) =
                   Log(-i t) + pi i / 2 (as on P_b, in the left half-plane) */
                ep = wp + euler_log_bits(a1, m1, z);
                acb_neg(nz, z);
                acb_set(tmu + 0, m1); acb_one(tal + 0); acb_one(tbe + 0);
                acb_set(tmu + 1, a1); acb_zero(tal + 1); acb_one(tbe + 1);
                acb_add_ui(Ls + 0, S, 1, ep);
                acb_log(Ls + 0, Ls + 0, ep);
                acb_div_onei(Ls + 1, S);
                acb_log(Ls + 1, Ls + 1, ep);
                acb_const_pi(t, ep);
                acb_mul_2exp_si(t, t, -1);
                acb_mul_onei(t, t);
                acb_add(Ls + 1, Ls + 1, t, ep);
                acb_mul(E, nz, S, ep);
                acb_addmul(E, Ls + 0, m1, ep);
                acb_addmul(E, Ls + 1, a1, ep);
                acb_exp(E, E, wp);

                if (loop_mid_general(Mid, S, D, nz, tmu, tal, tbe, 2, ep))
                {
                    acb_mul(Mid, Mid, E, wp);

                    /* L = e^(pi i a) J_a - e^(-pi i a) (J_b + Mid),
                       times Gamma(1 - a) / (2 pi i) */
                    acb_exp_pi_i(t, a, wp);
                    acb_mul(L, I[0], t, wp);
                    acb_add(Mid, Mid, I[1], wp);
                    acb_neg(u, a);
                    acb_exp_pi_i(t, u, wp);
                    acb_submul(L, Mid, t, wp);
                    acb_add_ui(u, u, 1, wp);
                    acb_gamma(t, u, wp);
                    acb_mul(L, L, t, wp);
                    acb_const_pi(u, wp);
                    acb_mul_2exp_si(u, u, 1);
                    acb_div(L, L, u, wp);
                    acb_div_onei(L, L);

                    if (acb_is_finite(L) && acb_rel_accuracy_bits(L) > bestacc)
                    {
                        acb_set(best, L);
                        bestacc = acb_rel_accuracy_bits(L);
                    }
                }
            }

            acb_clear(S); acb_clear(D); acb_clear(Sa); acb_clear(Sb); acb_clear(Mid); acb_clear(E); acb_clear(nz);
            for (j = 0; j < 2; j++)
            {
                acb_clear(tmu + j); acb_clear(tal + j); acb_clear(tbe + j); acb_clear(Ls + j);
            }
        }
    }

    ok = (bestacc > -WORD_MAX);
    if (ok)
    {
        if (acb_is_real(a) && acb_is_real(b) && acb_is_real(z))
            arb_zero(acb_imagref(best));
        acb_set_round(res, best, prec);
    }

cleanup:
    acb_clear(m1); acb_clear(a1); acb_clear(dir); acb_clear(lam); acb_clear(rho); acb_clear(t); acb_clear(u);
    acb_clear(I[0]); acb_clear(I[1]); acb_clear(L); acb_clear(ra); acb_clear(Mr); acb_clear(best);
    for (j = 0; j < 2; j++)
    {
        acb_clear(mu + j); acb_clear(al + j); acb_clear(be + j);
    }
    return ok;
}

void
_acb_hypgeom_u_integration_paths(acb_t res, const acb_t a, const acb_t b, const acb_t z, slong prec)
{
    acb_t res2;
    acb_init(res2);

    if (!_acb_hypgeom_u_integration(res2, a, b, z, prec))
    {
        /* U(a, b, z) = z^(1 - b) U(a - b + 1, 2 - b, z) */
        acb_t c, d;
        acb_init(c);
        acb_init(d);
        acb_sub(c, a, b, prec + 20);
        acb_add_ui(c, c, 1, prec + 20);
        acb_sub_ui(d, b, 2, prec + 20);
        acb_neg(d, d);

        if (_acb_hypgeom_u_integration(res2, c, d, z, prec))
        {
            acb_sub_ui(c, b, 1, prec + 20);
            acb_neg(c, c);
            acb_pow(c, z, c, prec + 10 + euler_log_bits(b, z, z));
            acb_mul(res2, res2, c, prec + 10);
        }
        else if (_acb_hypgeom_2u_integration(res2, a, b, z, 1, 0, prec))
        {
            /* (Re(a) < 1 and Re(b - a) >= 1: from two integrals) */
        }
        else if (_acb_hypgeom_2u_integration(res2, c, d, z, 1, 0, prec))
        {
            acb_sub_ui(c, b, 1, prec + 20);
            acb_neg(c, c);
            acb_pow(c, z, c, prec + 10 + euler_log_bits(b, z, z));
            acb_mul(res2, res2, c, prec + 10);
        }
        else
            acb_indeterminate(res2);

        /* (Re(a) < 1 and Re(b - a) >= 1: the Hankel loop, also where the
           two integrals cancel by more than half of the bits, where the
           function is recessive; the more accurate result) */
        if (acb_rel_accuracy_bits(res2) < prec / 2)
        {
            acb_t L;
            acb_init(L);
            if (_acb_hypgeom_u_loop_integration(L, a, b, z, prec)
                && acb_rel_accuracy_bits(L) > acb_rel_accuracy_bits(res2))
                acb_swap(res2, L);
            /* (c = a - b + 1 again: it was overwritten by z^(1 - b)
               above, which gave a wrong result, sharp, for inexact a) */
            acb_sub(c, a, b, prec + 20);
            acb_add_ui(c, c, 1, prec + 20);
            if (acb_rel_accuracy_bits(res2) < prec / 2
                && _acb_hypgeom_u_loop_integration(L, c, d, z, prec))
            {
                acb_sub_ui(c, b, 1, prec + 20);
                acb_neg(c, c);
                acb_pow(c, z, c, prec + 10 + euler_log_bits(b, z, z));
                acb_mul(L, L, c, prec + 10);
                if (acb_rel_accuracy_bits(L) > acb_rel_accuracy_bits(res2))
                    acb_swap(res2, L);
            }
            acb_clear(L);
        }

        acb_clear(c);
        acb_clear(d);
    }

    acb_set_round(res, res2, prec);
    acb_clear(res2);
}

static int
_acb_hypgeom_2f1_integration(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
{
    acb_t t, b1, cb1, nega, I;
    slong wp = prec + 10 + euler_extra_bits(b, c);
    int ok;

    acb_init(t);
    acb_init(b1);
    acb_init(cb1);
    acb_init(nega);
    acb_init(I);

    acb_sub_ui(b1, b, 1, wp);
    acb_sub(cb1, c, b, wp);
    acb_sub_ui(cb1, cb1, 1, wp);
    acb_neg(nega, a);

    ok = acb_is_finite(z) && acb_is_finite(a) && acb_is_finite(b1) && acb_is_finite(cb1)
        && arb_is_nonnegative(acb_realref(b1)) && arb_is_nonnegative(acb_realref(cb1));
    ok = ok && _acb_hypgeom_2f1_integral(I, b1, cb1, nega, z, prec);

    if (ok)
    {
        /* Gamma(c) / (Gamma(b) Gamma(c - b)) */
        if (!(regularized & ACB_HYPGEOM_2F1_REGULARIZED))
        {
            acb_gamma(t, c, wp);
            acb_mul(I, I, t, wp);
        }
        acb_rgamma(t, b, wp);
        acb_mul(I, I, t, wp);
        acb_sub(t, c, b, wp);
        acb_rgamma(t, t, wp);
        acb_mul(res, I, t, wp);
    }

    acb_clear(t);
    acb_clear(b1);
    acb_clear(cb1);
    acb_clear(nega);
    acb_clear(I);
    return ok;
}

/* 2F1(a, b; c; z) for Re(z) < 0 where the Euler integral does not exist
   at 1 (Re(c - b) < 1), if Re(b) >= 1 and Re(a - c) >= 0.  With
   x = 1 - z, and

       J = int_0^1 t^(b-1) (1 - t)^(a-c) (1 - x t)^(-a) dt

   taken from 0 to 1 past the point 1 / x on the lower side (J_-) and
   on the upper side (J_+),

       F(a, b; c; z) = Gamma(c) Gamma(b - c + 1) / (2 pi i Gamma(b))
                         (e^(pi i c) J_- - e^(-pi i c) J_+).

   For z < 0, J_-+ are the Euler integrals of F(a, b; a + b - c + 1; x -+ i0),
   the values on the two sides of its branch cut; for other z, one of
   them is the integral over [0, 1] and the other its continuation
   across the cut.  (The integrals of t^(b-1) (1 - t)^(c-b-1) (1 - z t)^(-a)
   from 0 to infinity above and below the point 1 are e^(+-pi i b) J_-+
   by t -> t / (t - 1); a combination of them does not depend on the
   part beyond 1, and continues the Euler integral of F(a, b; c; z) in
   c.)  The two integrals are of the size of the function where it
   oscillates (z < 0 for real parameters) and around it.

   The contours are the polygons through 1/2 -+ i Y, with the term
   1 - x t given as -+i (1 - x t), whose principal logarithm is
   continuous along them; this is undone by the factors
   e^(-+ pi i a / 2).  For real parameters and z, J_+ is the conjugate
   of J_-.

   This computes (e^(pi i theta) J_- - e^(-pi i theta) J_+) / (2 pi i)
   for a given theta (c for the formula above). */
static int
_acb_hypgeom_2f1_two_integrals(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, const acb_t theta, const acb_t xinv, slong prec)
{
    acb_struct mu[3], al[3], be[3];
    acb_t x, via, zero, t, u, J[2];
    arb_t sc;
    slong wp = prec + 10 + euler_log_bits(a, b, c);
    double sr, si, Y;
    int j, side, real, ok;

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(c) || !acb_is_finite(z)
        || !acb_is_finite(theta) || !arb_is_negative(acb_realref(z)))
        return 0;

    acb_init(x); acb_init(via); acb_init(zero); acb_init(t); acb_init(u);
    acb_init(J[0]); acb_init(J[1]);
    arb_init(sc);
    for (j = 0; j < 3; j++)
    {
        acb_init(mu + j);
        acb_init(al + j);
        acb_init(be + j);
    }

    /* (with x = 1 / xinv for exact xinv, the term s (1 - x t) with
       s = |xinv|^2 > 0 has the exact coefficients s and conj(xinv), for
       the chords by binary splitting, and the factor s^(a) remains:
       Log(s u) = log(s) + Log(u)) */
    if (xinv != NULL && !acb_is_exact(xinv))
        xinv = NULL;
    if (xinv != NULL)
    {
        arb_sqr(sc, acb_realref(xinv), ARF_PREC_EXACT);
        arb_addmul(sc, acb_imagref(xinv), acb_imagref(xinv), ARF_PREC_EXACT);
        if (!arb_is_positive(sc))
            xinv = NULL;
    }

    /* t^(b-1) (1 - t)^(a-c) */
    acb_sub_ui(mu, b, 1, wp);
    acb_sub(mu + 1, a, c, wp);
    acb_neg(mu + 2, a);
    acb_one(be);
    acb_one(al + 1);
    acb_set_si(be + 1, -1);

    acb_sub_ui(x, z, 1, wp);
    acb_neg(x, x);

    ok = arb_is_nonnegative(acb_realref(mu)) && arb_is_nonnegative(acb_realref(mu + 1));

    /* The height of the polygons: the point 1 / x = sr + i si, which is
       inside of the circle through 0 and 1, well inside of the
       triangle (0, 1/2 + i Y sgn(si), 1). */
    acb_inv(u, x, 64);
    sr = arf_get_d(arb_midref(acb_realref(u)), ARF_RND_NEAR);
    si = fabs(arf_get_d(arb_midref(acb_imagref(u)), ARF_RND_NEAR));
    Y = 1.0;
    if (!(sr > 0.0 && sr < 1.0))
        ok = 0;
    else
    {
        while (Y < 1048576.0 && (Y * sr < 2.0 * si || Y * (1.0 - sr) < 2.0 * si))
            Y *= 2.0;
        if (Y >= 1048576.0)
            ok = 0;
    }

    real = acb_is_real(a) && acb_is_real(b) && acb_is_real(c) && acb_is_real(z)
        && acb_is_real(theta);

    for (side = 0; side < 2 && ok; side++)
    {
        if (side == 1 && real)
        {
            acb_conj(J[1], J[0]);
            break;
        }

        /* -+i (1 - x t), by way of 1/2 -+ i Y */
        acb_onei(al + 2);
        if (side == 0)
            acb_neg(al + 2, al + 2);
        if (xinv != NULL)
        {
            /* -+i s, +-i conj(xinv) */
            acb_conj(be + 2, xinv);
            acb_mul(be + 2, be + 2, al + 2, ARF_PREC_EXACT);
            acb_neg(be + 2, be + 2);
            acb_mul_arb(al + 2, al + 2, sc, ARF_PREC_EXACT);
        }
        else
        {
            acb_mul(be + 2, al + 2, x, wp);
            acb_neg(be + 2, be + 2);
        }
        acb_set_d_d(via, 0.5, (side == 0) ? -Y : Y);

        ok = _acb_hypgeom_integrate_exp_log_via(J[side], via, zero, mu, al, be, 3, 0, 1,
                -INFINITY, 0, prec);

        if (ok && xinv != NULL)
        {
            /* s^(-mu_2) = s^a */
            arb_log(acb_realref(u), sc, wp);
            arb_zero(acb_imagref(u));
            acb_mul(u, u, a, wp);
            acb_exp(u, u, wp);
            acb_mul(J[side], J[side], u, wp);
        }

        /* e^(-+ pi i a / 2) e^(+- pi i theta) */
        acb_mul_2exp_si(t, a, -1);
        acb_sub(t, theta, t, wp);
        if (side == 1)
            acb_neg(t, t);
        acb_exp_pi_i(t, t, wp);
        acb_mul(J[side], J[side], t, wp);
    }

    if (ok)
    {
        if (real)
        {
            /* (J_- - conj(J_-)) / (2 i) */
            arb_set(acb_realref(t), acb_imagref(J[0]));
            arb_zero(acb_imagref(t));
        }
        else
        {
            acb_sub(t, J[0], J[1], wp);
            acb_div_onei(t, t);
            acb_mul_2exp_si(t, t, -1);
        }

        acb_const_pi(u, wp);
        acb_div(t, t, u, wp);

        ok = acb_is_finite(t);
        if (ok)
            acb_set(res, t);
    }

    acb_clear(x); acb_clear(via); acb_clear(zero); acb_clear(t); acb_clear(u);
    acb_clear(J[0]); acb_clear(J[1]);
    arb_clear(sc);
    for (j = 0; j < 3; j++)
    {
        acb_clear(mu + j);
        acb_clear(al + j);
        acb_clear(be + j);
    }

    return ok;
}

static int
_acb_hypgeom_2f1_integration_left(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
{
    acb_t t, u, x;
    slong wp;
    int ok, real;

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(c) || !acb_is_finite(z))
        return 0;

    wp = prec + 10 + euler_log_bits(a, b, c);

    acb_init(t); acb_init(u); acb_init(x);

    /* Gamma(b - c + 1) */
    acb_sub(t, b, c, wp);
    acb_add_ui(t, t, 1, wp);
    ok = !(acb_contains_int(t) && !arb_is_positive(acb_realref(t)));

    ok = ok && _acb_hypgeom_2f1_two_integrals(t, a, b, c, z, c, NULL, prec);

    if (ok)
    {
        real = acb_is_real(a) && acb_is_real(b) && acb_is_real(c) && acb_is_real(z);

        /* Gamma(c) Gamma(b - c + 1) / Gamma(b) */
        acb_sub(u, b, c, wp);
        acb_add_ui(u, u, 1, wp);
        acb_lgamma(u, u, wp);
        acb_lgamma(x, b, wp);
        acb_sub(u, u, x, wp);
        if (!(regularized & ACB_HYPGEOM_2F1_REGULARIZED))
        {
            acb_lgamma(x, c, wp);
            acb_add(u, u, x, wp);
        }
        acb_exp(u, u, wp);
        acb_mul(t, t, u, wp);

        if (real)
            arb_zero(acb_imagref(t));

        ok = acb_is_finite(t);
        if (ok)
            acb_set(res, t);
    }

    acb_clear(t); acb_clear(u); acb_clear(x);
    return ok;
}

/* 2F1(a, b; c; z) for Re(a) <= 0 and Re(b) >= 1 inside of the circle
   |z - 1/2| = 1/2 (Re(1/z) > 1), where the Euler integral does not
   exist at 1 for c < b + 1 (the functions of the type of the Jacobi
   polynomials, a < 0 < c < b).  The integral over the loop from 0
   around 1 in the positive sense [DLMF 15.6.3],

       F(a, b; c; z) = Gamma(c) Gamma(1 + b - c) / (2 pi i Gamma(b))
                         int_0^(1+) t^(b-1) (t - 1)^(c-b-1) (1 - z t)^(-a) dt,

   has an integrand which vanishes at 1 / z for Re(a) < 0: the loop is
   the path from 0 to 1 / z below the point 1 minus the path above it,
   with (t - 1)^(c-b-1) = e^(-+ pi i (c-b-1)) (1 - t)^(c-b-1) on them.
   With t = s / z these are z^(-b) times the integrals J_-+ above for
   the parameters A = b - c + 1, B = b, C = a + b - c + 1 at 1 - 1/z:

       F(a, b; c; z) = Gamma(c) Gamma(A) / (2 pi i Gamma(b)) z^(-b)
                         (e^(pi i A) J_- - e^(-pi i A) J_+),

   which differs from the formula for F(A, B; C; 1 - 1/z) in the phases
   (A in place of C) and in the factors.  The two integrals are of the
   size of the function where it oscillates (0 < z < 1 for real
   parameters, between the turning points). */
static int
_acb_hypgeom_2f1_integration_loop(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
{
    acb_t A, C, Z, t, u;
    slong wp;
    int ok, real;

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(c) || !acb_is_finite(z)
        || acb_contains_zero(z))
        return 0;

    /* (1 - 1/z is raised to the power -a in the integrals) */
    wp = prec + 10 + euler_log_bits(a, b, c);

    acb_init(A); acb_init(C); acb_init(Z); acb_init(t); acb_init(u);

    /* A = b - c + 1 (and Gamma(A)), C = a + A, Z = 1 - 1/z */
    acb_sub(A, b, c, wp);
    acb_add_ui(A, A, 1, wp);
    acb_add(C, A, a, wp);
    acb_inv(Z, z, wp);
    acb_sub_ui(Z, Z, 1, wp);
    acb_neg(Z, Z);

    ok = !(acb_contains_int(A) && !arb_is_positive(acb_realref(A)))
        && arb_is_nonpositive(acb_realref(a));

    ok = ok && _acb_hypgeom_2f1_two_integrals(t, A, b, C, Z, A, z, prec);

    if (ok)
    {
        real = acb_is_real(a) && acb_is_real(b) && acb_is_real(c) && acb_is_real(z);

        /* Gamma(c) Gamma(A) / Gamma(b) z^(-b) */
        acb_lgamma(u, A, wp);
        acb_lgamma(C, b, wp);
        acb_sub(u, u, C, wp);
        if (!(regularized & ACB_HYPGEOM_2F1_REGULARIZED))
        {
            acb_lgamma(C, c, wp);
            acb_add(u, u, C, wp);
        }
        acb_log(C, z, wp);
        acb_submul(u, C, b, wp);
        acb_exp(u, u, wp);
        acb_mul(t, t, u, wp);

        if (real)
            arb_zero(acb_imagref(t));

        ok = acb_is_finite(t);
        if (ok)
            acb_set(res, t);
    }

    acb_clear(A); acb_clear(C); acb_clear(Z); acb_clear(t); acb_clear(u);
    return ok;
}

/* The Euler integral for Re(z) > 1, where the singular point 1 / z of
   (1 - z t)^(-a) is on the segment [0, 1] or close to it: over the
   polygon from 0 to 1 by way of 1/2 - i Y for Im(z) <= 0, which passes
   below the point 1 / z (for z on the cut (1, inf) this is the
   principal value, the limit from the lower half-plane), and by way of
   1/2 + i Y for Im(z) > 0.  The term 1 - z t is given as -+i (1 - z t),
   whose principal logarithm is continuous along the polygon.  (For
   large real parameters the saddle points can both be real, with the
   line of descent of the first running into the second: the path is
   then planned with the singular point moved off the real axis.) */
static int
_acb_hypgeom_2f1_integration_cut(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
{
    acb_struct mu[3], al[3], be[3];
    acb_t via, zero, t, u, J;
    slong wp;
    double sr, si, Y;
    int j, ok, lower;

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(c) || !acb_is_finite(z))
        return 0;

    wp = prec + 10 + euler_log_bits(a, b, c);

    /* (the side: z on the real line exactly, or off it) */
    if (arb_is_zero(acb_imagref(z)) || arb_is_negative(acb_imagref(z)))
        lower = 1;
    else if (arb_is_positive(acb_imagref(z)))
        lower = 0;
    else
        return 0;

    acb_init(via); acb_init(zero); acb_init(t); acb_init(u); acb_init(J);
    for (j = 0; j < 3; j++)
    {
        acb_init(mu + j);
        acb_init(al + j);
        acb_init(be + j);
    }

    /* t^(b-1) (1 - t)^(c-b-1) */
    acb_sub_ui(mu, b, 1, wp);
    acb_sub(mu + 1, c, b, wp);
    acb_sub_ui(mu + 1, mu + 1, 1, wp);
    acb_neg(mu + 2, a);
    acb_one(be);
    acb_one(al + 1);
    acb_set_si(be + 1, -1);

    ok = arb_is_nonnegative(acb_realref(mu)) && arb_is_nonnegative(acb_realref(mu + 1));

    /* the point 1 / z = sr + i si, with 0 < sr < 1, and the height of
       the polygon as above */
    acb_inv(u, z, 64);
    sr = arf_get_d(arb_midref(acb_realref(u)), ARF_RND_NEAR);
    si = fabs(arf_get_d(arb_midref(acb_imagref(u)), ARF_RND_NEAR));
    Y = 1.0;
    acb_sub_ui(t, z, 1, wp);
    if (!arb_is_positive(acb_realref(t)) || !(sr > 0.0 && sr < 1.0))
        ok = 0;
    else
    {
        while (Y < 1048576.0 && (Y * sr < 2.0 * si || Y * (1.0 - sr) < 2.0 * si))
            Y *= 2.0;
        if (Y >= 1048576.0)
            ok = 0;
    }

    if (ok)
    {
        /* -+i (1 - z t), by way of 1/2 -+ i Y */
        acb_onei(al + 2);
        if (lower)
            acb_neg(al + 2, al + 2);
        acb_mul(be + 2, al + 2, z, wp);
        acb_neg(be + 2, be + 2);
        acb_set_d_d(via, 0.5, lower ? -Y : Y);

        /* (the tilted plan first if 1 / z is on the segment or close
           to it) */
        ok = _acb_hypgeom_integrate_exp_log_via(J, via, zero, mu, al, be, 3, 0, 1, -INFINITY,
                si <= 1e-6 * FLINT_MIN(sr, 1.0 - sr), prec);
    }

    if (ok)
    {
        /* e^(-+ pi i a / 2) */
        acb_mul_2exp_si(t, a, -1);
        if (lower)
            acb_neg(t, t);
        acb_exp_pi_i(t, t, wp);
        acb_mul(J, J, t, wp);

        /* Gamma(c) / (Gamma(b) Gamma(c - b)) */
        acb_lgamma(u, b, wp);
        acb_neg(u, u);
        acb_sub(t, c, b, wp);
        acb_lgamma(t, t, wp);
        acb_sub(u, u, t, wp);
        if (!(regularized & ACB_HYPGEOM_2F1_REGULARIZED))
        {
            acb_lgamma(t, c, wp);
            acb_add(u, u, t, wp);
        }
        acb_exp(u, u, wp);
        acb_mul(J, J, u, wp);

        ok = acb_is_finite(J);
        if (ok)
            acb_set(res, J);
    }

    acb_clear(via); acb_clear(zero); acb_clear(t); acb_clear(u); acb_clear(J);
    for (j = 0; j < 3; j++)
    {
        acb_clear(mu + j);
        acb_clear(al + j);
        acb_clear(be + j);
    }

    return ok;
}

/* The loop integral of 2F1 (below) split at the zero 1 / z of
   (1 - z t)^(-a), for Re(a) <= 0 and 0 < Re(z) < 1: with t = u / z, the
   loop is the difference of two paths from 0 to 1 / z, the first one
   passing 1 on the right (as seen from 0) and the second one on the
   left, and

       L = (1 / z) (e^(a1 g0a + m1 g1a) J_a - e^(a1 g0b + m1 g1b) J_b),
       J = int_0^1 u^a1 (c (u - z))^m1 (1 - u)^(-a) du

   along polygons by way of Re(z) + i (Im(z) -+ h), with the principal
   logarithms of u, 1 - u and c (u - z) (c a Gaussian integer for which
   the cut runs to the other path), and the constants g0 = Log(v / z) -
   Log(v) at the vertex v (log t on the first segment) and g1 = -+pi i -
   Log(-c z) (log(t - 1) = -+pi i at 0).  The logarithms of t and t - 1 of
   the two paths must agree at 1 / z (the loop goes around 1 once and
   not around 0). */
/* For the chords by binary splitting (exp_log_chord.c), which need
   exact data: where z = zn / zd (both exact, zd != 0) is not exact
   itself (a transformation of the argument), a term c (x + y z t) is
   integrated as Log(s c (x + y z t)) = log(s) + Log(c (x + y z t)),
   s = |zd|^2 > 0, whose coefficients are exact (s z = zn conj(zd)),
   and the result is multiplied by s^(-mu). */
static int
euler_pair_ok(const acb_t zn, const acb_t zd)
{
    return zn != NULL && zd != NULL && acb_is_exact(zn) && acb_is_exact(zd)
        && acb_is_finite(zn) && acb_is_finite(zd) && !acb_is_zero(zd);
}

/* s = |x|^2, exactly */
static void
euler_abs2(arb_t s, const acb_t x)
{
    arb_sqr(s, acb_realref(x), ARF_PREC_EXACT);
    arb_addmul(s, acb_imagref(x), acb_imagref(x), ARF_PREC_EXACT);
}

/* res = res s^(-mu), s > 0 */
static void
euler_mul_pow(acb_t res, const arb_t s, const acb_t mu, slong wp)
{
    acb_t u;
    acb_init(u);
    arb_log(acb_realref(u), s, wp);
    acb_mul(u, u, mu, wp);
    acb_neg(u, u);
    acb_exp(u, u, wp);
    acb_mul(res, res, u, wp);
    acb_clear(u);
}

static int
loop_2f1_split(acb_t res, const acb_t a1, const acb_t m1, const acb_t nega, const acb_t z,
    const acb_t zn, const acb_t zd, slong prec, slong wp)
{
    acb_struct mu[3], al[3], be[3];
    acb_t via, c, t, u, J[2], g0[2], L1[2], lam, pi;
    arb_t sc;
    double zr, zi, h;
    int side, j, ok = 1, pair = euler_pair_ok(zn, zd);

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    if (!(zr > 0.0 && zr < 1.0) || !arb_is_nonnegative(acb_realref(nega))
        || !arb_is_positive(acb_realref(z)))
        return 0;

    for (j = 0; j < 3; j++)
    {
        acb_init(mu + j); acb_init(al + j); acb_init(be + j);
    }
    acb_init(via); acb_init(c); acb_init(t); acb_init(u); acb_init(lam); acb_init(pi);
    arb_init(sc);
    for (j = 0; j < 2; j++)
    {
        acb_init(J[j]); acb_init(g0[j]); acb_init(L1[j]);
    }
    acb_const_pi(pi, wp);
    if (pair)
        euler_abs2(sc, zd);

    h = fabs(zi) + 0.5;

    for (side = 0; side < 2 && ok; side++)
    {
        acb_set_d_d(via, zr, (side == 0) ? zi - h : zi + h);
        acb_set_round(via, via, 53);
        mag_zero(arb_radref(acb_realref(via)));
        mag_zero(arb_radref(acb_imagref(via)));

        /* Log(c (u - z)), the cut towards the other path */
        loop_rotation(c, 0.0, (side == 0) ? 1.0 : -1.0);

        acb_set(mu + 0, a1); acb_zero(al + 0); acb_one(be + 0);
        acb_set(mu + 1, m1); acb_mul(al + 1, c, z, wp); acb_neg(al + 1, al + 1); acb_set(be + 1, c);
        acb_set(mu + 2, nega); acb_one(al + 2); acb_set_si(be + 2, -1);
        if (pair)
        {
            /* s c (u - z) = c (s u - zn conj(zd)) */
            acb_conj(t, zd);
            acb_mul(t, t, zn, ARF_PREC_EXACT);
            acb_mul(al + 1, t, c, ARF_PREC_EXACT);
            acb_neg(al + 1, al + 1);
            acb_mul_arb(be + 1, c, sc, ARF_PREC_EXACT);
        }

        ok = _acb_hypgeom_integrate_exp_log_via(J[side], via, lam, mu, al, be, 3, 0, 2,
            -INFINITY, 0, prec);
        if (ok && pair)
            euler_mul_pow(J[side], sc, m1, wp);

        if (ok)
        {
            /* g0 = Log(v / z) - Log(v) */
            acb_div(t, via, z, wp);
            acb_log(t, t, wp);
            acb_log(u, via, wp);
            acb_sub(g0[side], t, u, wp);

            /* g1 = -+pi i - Log(-c z) */
            acb_mul(t, c, z, wp);
            acb_neg(t, t);
            acb_log(t, t, wp);
            acb_neg(t, t);
            if (side == 0)
                arb_sub(acb_imagref(t), acb_imagref(t), acb_realref(pi), wp);
            else
                arb_add(acb_imagref(t), acb_imagref(t), acb_realref(pi), wp);

            /* log(t - 1) at u = 1: Log(c (1 - z)) + g1 */
            acb_sub_ui(u, z, 1, wp);
            acb_neg(u, u);
            acb_mul(u, u, c, wp);
            acb_log(u, u, wp);
            acb_add(L1[side], u, t, wp);

            acb_mul(u, g0[side], a1, wp);
            acb_addmul(u, t, m1, wp);
            acb_exp(u, u, wp);
            acb_mul(J[side], J[side], u, wp);
        }
    }

    if (ok)
    {
        /* the logarithms agree at 1 / z */
        acb_sub(t, g0[0], g0[1], wp);
        arb_abs(acb_realref(u), acb_imagref(t));
        ok = arb_lt(acb_realref(u), acb_realref(pi));
        acb_sub(t, L1[0], L1[1], wp);
        arb_abs(acb_realref(u), acb_imagref(t));
        ok = ok && arb_lt(acb_realref(u), acb_realref(pi));
    }

    if (ok)
    {
        acb_sub(res, J[0], J[1], wp);
        acb_div(res, res, z, wp);
        ok = acb_is_finite(res);
    }

    for (j = 0; j < 3; j++)
    {
        acb_clear(mu + j); acb_clear(al + j); acb_clear(be + j);
    }
    acb_clear(via); acb_clear(c); acb_clear(t); acb_clear(u); acb_clear(lam); acb_clear(pi);
    arb_clear(sc);
    for (j = 0; j < 2; j++)
    {
        acb_clear(J[j]); acb_clear(g0[j]); acb_clear(L1[j]);
    }
    return ok;
}

/* (in doubles) the winding number of the closed polygon p_0, ..., p_(n-1)
   around w */
static int
loop_winding(const double * pr, const double * pi, int n, double wr, double wi)
{
    double s = 0.0;
    int k;

    for (k = 0; k < n; k++)
    {
        double ar = pr[k] - wr, ai = pi[k] - wi;
        double br = pr[(k + 1) % n] - wr, bi = pi[(k + 1) % n] - wi;
        s += atan2(ar * bi - ai * br, ar * br + ai * bi);
    }
    return (int) floor(s / (2 * 3.141592653589793) + 0.5);
}

/* The loop integral (lam = 0, with the third term) split at infinity,
   where the integrand has a zero there (Re(a1 + m1 + mu2) <= -2): the
   difference of two paths from 0 to infinity which pass 1 below (the
   first one, starting with arg(t - 1) = -pi) and above, with the third
   singular point p2 outside of the region between them.  With
   t = u / (u - 1), which maps 0, infinity, 1 to 0, 1, infinity (and
   p2 to u2 = al2 / (al2 + be2)),

       f(t) dt = -u^a1 (-al2 + (al2 + be2) u)^mu2 (u - 1)^e du,
       e = -a1 - m1 - mu2 - 2,

   which has three terms; the paths are polygons from 0 to 1 by way of
   points V on either side of u2 (between them is u2, and not the image
   infinity of 1), the first one starting into the upper half-plane
   (where t ~ -u is in the lower one).  The integral over u is with the
   principal logarithms of u, 1 - u and c (-al2 + (al2 + be2) u), c a
   Gaussian integer for which the cut leads away from the path, and the
   factor relating it to the integrand in t (with the logarithms of t,
   t - 1 and al2 + be2 t continued from their principal values at the
   start along the segment [0, V]) is taken at V. */
static int
loop_split_inf(acb_t res, const acb_t a1, const acb_t m1, const acb_t mu2,
    const acb_t al2, const acb_t be2, slong prec, slong wp)
{
    acb_struct mu[3], al[3], be[3];
    acb_t t, e, via, c, lam, I[2], tv, u, L, x, w, s;
    int sok[2];
    double u2r, u2i, vr[2], vi[2], qr[4], qi[4], cr[2], cim[2];
    int k, side, ok = 0, K;

    acb_init(t); acb_init(e);

    acb_add(e, a1, m1, wp);
    acb_add(e, e, mu2, wp);
    acb_add_ui(e, e, 2, wp);
    acb_neg(e, e);
    if (!arb_is_nonnegative(acb_realref(e)))
    {
        acb_clear(t); acb_clear(e);
        return 0;
    }

    /* u2 = al2 / (al2 + be2) */
    acb_add(t, al2, be2, 53);
    acb_div(t, al2, t, 53);
    u2r = arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR);
    u2i = arf_get_d(arb_midref(acb_imagref(t)), ARF_RND_NEAR);

    /* The points by way of which: on either side of u2 (on the vertical
       line through it, or on the line through it and 1/2), such that u2 is inside of the quadrilateral
       0, V_0, 1, V_1, which goes around it in the negative sense (the
       loop in t around 1 is in the positive sense) and does not come
       close to it.  The polygons in the order of that winding. */
    {
        double cand[2][4], br, bi, nr, ni, h, dd;
        int ci, found = 0;

        if (!(fabs(u2r) < 1e6 && fabs(u2i) < 1e6))
        {
            acb_clear(t); acb_clear(e);
            return 0;
        }

        /* vertical */
        h = 0.25 + 0.25 * fabs(u2i);
        cand[0][0] = cand[0][2] = u2r;
        cand[0][1] = FLINT_MAX(u2i, 0.0) + h;
        cand[0][3] = FLINT_MIN(u2i, 0.0) - h;
        /* radial: beyond u2 as seen from 1/2, and halfway to it */
        nr = u2r - 0.5; ni = u2i;
        dd = hypot(nr, ni);
        h = 0.5 * FLINT_MAX(dd, 0.5);
        cand[1][0] = u2r + h * nr / dd; cand[1][1] = u2i + h * ni / dd;
        cand[1][2] = 0.5 + 0.5 * nr; cand[1][3] = 0.5 * ni;

        for (ci = 0; ci < 2 && !found; ci++)
        {
            int wn;
            vr[0] = cand[ci][0]; vi[0] = cand[ci][1];
            vr[1] = cand[ci][2]; vi[1] = cand[ci][3];
            qr[0] = 0.0; qi[0] = 0.0; qr[1] = vr[0]; qi[1] = vi[0];
            qr[2] = 1.0; qi[2] = 0.0; qr[3] = vr[1]; qi[3] = vi[1];
            /* (the radial one not for u2 = 1/2) */
            if (ci == 1 && !(dd > 0.0))
                continue;
            wn = loop_winding(qr, qi, 4, u2r, u2i);
            if (wn == 1)
            {
                double tr = vr[0], ti = vi[0];
                vr[0] = vr[1]; vi[0] = vi[1];
                vr[1] = tr; vi[1] = ti;
                wn = -1;
            }
            /* (the polygons not too close to u2 and not through 0 or 1 to
               the left of 0) */
            if (wn == -1 && !(vi[0] == 0.0 && vr[0] <= 0.0) && !(vi[1] == 0.0 && vr[1] <= 0.0))
            {
                double dmin = 1e300;
                int k2;
                for (k2 = 0; k2 < 2; k2++)
                {
                    double ax = 0.0, ay = 0.0, bx = vr[k2], by = vi[k2];
                    int sg;
                    for (sg = 0; sg < 2; sg++)
                    {
                        double ex = bx - ax, ey = by - ay, l2 = ex * ex + ey * ey, tt;
                        tt = ((u2r - ax) * ex + (u2i - ay) * ey) / l2;
                        tt = FLINT_MAX(0.0, FLINT_MIN(1.0, tt));
                        dmin = FLINT_MIN(dmin, hypot(ax + tt * ex - u2r, ay + tt * ey - u2i));
                        ax = vr[k2]; ay = vi[k2]; bx = 1.0; by = 0.0;
                    }
                }
                found = (dmin > 0.05 * FLINT_MIN(1.0, hypot(u2r, u2i)));
            }
        }

        if (!found)
        {
            acb_clear(t); acb_clear(e);
            return 0;
        }

        /* B = al2 + be2, for the directions of the cuts of the third term */
        acb_add(t, al2, be2, 53);
        br = arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR);
        bi = arf_get_d(arb_midref(acb_imagref(t)), ARF_RND_NEAR);
        /* (the cut of side k: from u2 towards V of the other side, times B) */
        for (k = 0; k < 2; k++)
        {
            double xr = vr[1 - k] - u2r, xi = vi[1 - k] - u2i;
            cr[k] = xr * br - xi * bi;
            cim[k] = xr * bi + xi * br;
        }
    }

    acb_init(via); acb_init(c); acb_init(lam); acb_init(I[0]); acb_init(I[1]);
    acb_init(tv); acb_init(u); acb_init(L); acb_init(x); acb_init(w); acb_init(s);
    for (k = 0; k < 3; k++)
    {
        acb_init(mu + k); acb_init(al + k); acb_init(be + k);
    }

    for (side = 0; side < 2; side++)
    {
        acb_set_d_d(via, vr[side], vi[side]);
        acb_set_round(via, via, 53);
        mag_zero(arb_radref(acb_realref(via)));
        mag_zero(arb_radref(acb_imagref(via)));

        /* the cut of the third term from u2 towards the other path */
        loop_rotation(c, cr[side], cim[side]);
        acb_set(mu + 0, a1); acb_zero(al + 0); acb_one(be + 0);
        acb_set(mu + 1, mu2);
        acb_add(be + 1, al2, be2, wp);
        acb_mul(be + 1, be + 1, c, wp);
        acb_mul(al + 1, al2, c, wp);
        acb_neg(al + 1, al + 1);
        acb_set(mu + 2, e); acb_one(al + 2); acb_set_si(be + 2, -1);

        ok = _acb_hypgeom_integrate_exp_log_via(I[side], via, lam, mu, al, be, 3, 0, 2,
            -INFINITY, 0, prec);

        if (ok)
        {
            /* the logarithms in t at V, continued along [0, V] from their
               principal values at V / K: s = sum_j mu_j log(w_j), with
               t, t - 1, al2 + be2 t */
            acb_ptr Lt;
            acb_t tp, tq, d;

            Lt = _acb_vec_init(3);
            acb_init(tp); acb_init(tq); acb_init(d);

            /* (at the points V r, r = 2^-30 q^k (q = 1 + 1/K), on which the
               relative changes of the w_j are at most 1/2) */
            for (K = 4; K <= 512; K *= 4)
            {
                double r = ldexp(1.0, -30), rn;
                int okc = 1, j;

                /* The first point: principal logarithms, except where the
                   path starts on the other side.  The loop starts at 0
                   just below the positive axis (arg(t - 1) = -pi), and
                   ends there from above; the first path is its start
                   turned in the negative sense to the direction of the
                   path (between them is the side of 1), the second its
                   end turned in the positive sense: with arg(t) in
                   (-2 pi, 0] for the first path and [0, 2 pi) for the
                   second, and arg(t - 1) close to -pi and pi, both
                   less (more) by 2 pi where the first (second) path
                   starts into the upper (lower) half-plane. */
                acb_mul_2exp_si(u, via, -30);
                acb_sub_ui(x, u, 1, wp);
                acb_div(tp, u, x, wp);
                acb_log(Lt + 0, tp, wp);
                acb_sub_ui(x, tp, 1, wp);
                acb_log(Lt + 1, x, wp);
                acb_mul(x, be2, tp, wp);
                acb_add(x, x, al2, wp);
                acb_log(Lt + 2, x, wp);
                if (arb_contains_zero(acb_imagref(tp)))
                    okc = 0;
                else if ((side == 0 && arb_is_positive(acb_imagref(tp)))
                    || (side == 1 && arb_is_negative(acb_imagref(tp))))
                {
                    arb_const_pi(acb_realref(x), wp);
                    arb_mul_2exp_si(acb_realref(x), acb_realref(x), 1);
                    if (side == 0)
                        arb_neg(acb_realref(x), acb_realref(x));
                    arb_add(acb_imagref(Lt + 0), acb_imagref(Lt + 0), acb_realref(x), wp);
                    arb_add(acb_imagref(Lt + 1), acb_imagref(Lt + 1), acb_realref(x), wp);
                }

                while (r < 1.0 && okc)
                {
                    mag_t m;

                    rn = FLINT_MIN(1.0, r * (1.0 + 1.0 / K));
                    if (rn == 1.0)
                        acb_set(u, via);
                    else
                    {
                        acb_set_d(x, rn);
                        acb_mul(u, via, x, wp);
                    }
                    acb_sub_ui(x, u, 1, wp);
                    acb_div(tq, u, x, wp);
                    acb_sub(d, tq, tp, wp);

                    mag_init(m);
                    for (j = 0; j < 3 && okc; j++)
                    {
                        /* w_j = t, t - 1, al2 + be2 t; dw = d, d, be2 d */
                        if (j == 0)
                            acb_set(w, tp);
                        else if (j == 1)
                            acb_sub_ui(w, tp, 1, wp);
                        else
                        {
                            acb_mul(w, be2, tp, wp);
                            acb_add(w, w, al2, wp);
                        }
                        if (j == 2)
                            acb_mul(x, be2, d, wp);
                        else
                            acb_set(x, d);
                        acb_div(x, x, w, wp);
                        acb_get_mag(m, x);
                        okc = (mag_cmp_2exp_si(m, -1) <= 0);
                        acb_log1p(x, x, wp);
                        acb_add(Lt + j, Lt + j, x, wp);
                    }
                    mag_clear(m);
                    acb_swap(tp, tq);
                    r = rn;
                }

                if (okc)
                    break;
            }

            ok = (K <= 512);

            if (ok)
            {
                /* e^G = exp(sum mu_j L_j - [a1 Log(V) + mu2 Log(c (-al2 +
                   (al2 + be2) V)) + e Log(1 - V)]) (-1 / (V - 1)^2) */
                acb_mul(s, Lt + 0, a1, wp);
                acb_addmul(s, Lt + 1, m1, wp);
                acb_addmul(s, Lt + 2, mu2, wp);
                acb_log(x, via, wp);
                acb_submul(s, x, a1, wp);
                acb_mul(x, be + 1, via, wp);
                acb_add(x, x, al + 1, wp);
                acb_log(x, x, wp);
                acb_submul(s, x, mu2, wp);
                acb_sub_ui(x, via, 1, wp);
                acb_neg(x, x);
                acb_log(x, x, wp);
                acb_submul(s, x, e, wp);
                acb_exp(s, s, wp);
                acb_sub_ui(x, via, 1, wp);
                acb_sqr(x, x, wp);
                acb_div(s, s, x, wp);
                acb_neg(s, s);
                acb_mul(I[side], I[side], s, wp);
                ok = acb_is_finite(I[side]);
            }

            _acb_vec_clear(Lt, 3);
            acb_clear(tp); acb_clear(tq); acb_clear(d);
        }
        sok[side] = ok;
    }

    ok = 0;
    if (sok[0] && sok[1])
    {
        acb_sub(res, I[0], I[1], wp);
        ok = acb_is_finite(res);
    }


    acb_clear(t); acb_clear(e); acb_clear(via); acb_clear(c); acb_clear(lam);
    acb_clear(I[0]); acb_clear(I[1]);
    acb_clear(tv); acb_clear(u); acb_clear(L); acb_clear(x); acb_clear(w); acb_clear(s);
    for (k = 0; k < 3; k++)
    {
        acb_clear(mu + k); acb_clear(al + k); acb_clear(be + k);
    }
    return ok;
}

static int loop_2f1_L(acb_t L, const acb_t a1, const acb_t m1, const acb_t mu2,
    const acb_t z, const acb_t zn, const acb_t zd, slong prec, slong wp, slong sp, int depth);
static void conn_comp(acb_t res, const acb_t a, const acb_t b, const acb_t c, const acb_t x,
    int regularized, slong prec, int ints, int depth);

/* The loop integral of 2F1 (below), for Re(z) > 1, split at the zero
   p = 1 / z of (1 - z t)^nu, nu = -a, Re(nu) >= 0, which lies between 0
   and 1 (0 < Re(p) < 1), not on the segment: the loop, which does not go
   around p, is pinched there, into the segment [0, p] out, the loop
   from p around 1, and the segment back, where the integrand is
   e^(2 pi i m1) times that on the way out.  With t = p s on the
   segment and t = p + (1 - p) u on the loop (where t - 1 = (1 - p)(u - 1),
   1 - z t = (1 - z) u and t = p (1 - (1 - z) u)),

       L = -2 i sin(pi m1) p^(a1+1) J + (1 - p)^(m1+1) p^a1 (1 - z)^nu L',
       J = int_0^1 s^a1 (1 - p s)^m1 (1 - s)^nu ds,

   L' the loop integral with u^nu (u - 1)^m1 (1 - (1 - z) u)^a1: on the
   way out arg(t - 1) = Arg(1 - p s) - pi, starting from -pi, and at p,
   arg(t - 1) = Arg(1 - p) + arg(u - 1), arg(u - 1) = -pi, as in L', and
   arg(1 - z t) turns from 0 by Arg((1 - p) / (-p)) = Arg(1 - z) (the
   loop passes p on the side of the segment [0, 1]); the powers of p,
   1 - p and 1 - z are principal.  On the cut (z > 1 with an imaginary
   part which is zero exactly): the limit from below, with 1 / z + i0 and
   arg(1 - z) = pi.  There is no division (by
   sin(pi s), as in the connection formulas, which are degenerate where
   s is an integer). */
static int
loop_2f1_split_right(acb_t res, const acb_t a1, const acb_t m1, const acb_t nega,
    const acb_t z, const acb_t zn, const acb_t zd, slong prec, slong wp, slong sp)
{
    acb_struct mu[3], al[3], be[3];
    acb_t p, J, Lp, t, u, w, zero, one;
    double zr;
    int j, ok = 1;

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    if (!(zr > 1.0) || (arb_contains_zero(acb_imagref(z)) && !arb_is_zero(acb_imagref(z)))
        || !arb_is_nonnegative(acb_realref(nega)) || !arb_is_nonnegative(acb_realref(a1)))
        return 0;
    if (arb_is_zero(acb_imagref(z)))
    {
        /* (z on the cut: the limit from below, with p = 1 / z + i0) */
        arb_t one_r;
        arb_init(one_r);
        arb_one(one_r);
        ok = arb_gt(acb_realref(z), one_r);
        arb_clear(one_r);
        if (!ok)
            return 0;
    }

    for (j = 0; j < 3; j++)
    {
        acb_init(mu + j); acb_init(al + j); acb_init(be + j);
    }
    acb_init(p); acb_init(J); acb_init(Lp); acb_init(t); acb_init(u); acb_init(w);
    acb_init(zero); acb_init(one);
    acb_one(one);

    acb_inv(p, z, wp);

    /* J: s^a1 (1 - s)^nu (1 - p s)^m1 */
    acb_set(mu + 0, a1); acb_zero(al + 0); acb_one(be + 0);
    acb_set(mu + 1, nega); acb_one(al + 1); acb_set_si(be + 1, -1);
    acb_set(mu + 2, m1); acb_one(al + 2); acb_neg(be + 2, p);
    if (!euler_pair_ok(zn, zd) && acb_is_exact(z))
    {
        zn = z;
        zd = one;
    }
    if (euler_pair_ok(zn, zd) && !acb_is_zero(zn))
    {
        /* p = zd / zn: |zn|^2 (1 - p s) = |zn|^2 - zd conj(zn) s */
        arb_t sc;
        arb_init(sc);
        euler_abs2(sc, zn);
        arb_set(acb_realref(al + 2), sc);
        arb_zero(acb_imagref(al + 2));
        acb_conj(t, zn);
        acb_mul(be + 2, t, zd, ARF_PREC_EXACT);
        acb_neg(be + 2, be + 2);
        ok = _acb_hypgeom_integrate_exp_log(J, one, zero, mu, al, be, 3, 0, 1, 0, -INFINITY, prec);
        if (ok)
            euler_mul_pow(J, sc, m1, wp);
        arb_clear(sc);
    }
    else
        ok = _acb_hypgeom_integrate_exp_log(J, one, zero, mu, al, be, 3, 0, 1, 0, -INFINITY, prec);

    /* (or as the Euler integral J = B(a1 + 1, nu + 1)
       F(-m1, a1 + 1; a1 + nu + 2; p), by the series) */
    if (!ok || acb_rel_accuracy_bits(J) < prec - 16)
    {
        acb_t A, B, C;
        acb_init(A); acb_init(B); acb_init(C);
        acb_neg(A, m1);
        acb_add_ui(B, a1, 1, wp);
        acb_add(C, B, nega, wp);
        acb_add_ui(C, C, 1, wp);
        conn_comp(t, A, B, C, p, ACB_HYPGEOM_2F1_REGULARIZED, prec + 10, 0, 1);
        /* Gamma(a1 + 1) Gamma(nu + 1) F / Gamma(a1 + nu + 2), regularized F */
        acb_gamma(u, B, wp);
        acb_mul(t, t, u, wp);
        acb_add_ui(u, nega, 1, wp);
        acb_gamma(u, u, wp);
        acb_mul(t, t, u, wp);
        if (acb_is_finite(t) && (!ok || acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(J)))
        {
            acb_swap(J, t);
            ok = 1;
        }
        acb_clear(A); acb_clear(B); acb_clear(C);
    }

    if (ok)
    {
        int ok2;

        acb_sub_ui(w, z, 1, wp);
        acb_neg(w, w);           /* 1 - z */
        if (euler_pair_ok(zn, zd))
        {
            /* 1 - z = (zd - zn) / zd */
            acb_sub(t, zd, zn, ARF_PREC_EXACT);
            ok2 = loop_2f1_L(Lp, nega, m1, a1, w, t, zd, prec, wp, sp, 1);
        }
        else
            ok2 = loop_2f1_L(Lp, nega, m1, a1, w, NULL, NULL, prec, wp, sp, 1);

        /* (or L' = 2 pi i Gamma(nu + 1) / Gamma(-m1) F(-a1, nu + 1; m1 + nu + 2; 1 - z),
           regularized F, by the series) */
        if (!ok2 || acb_rel_accuracy_bits(Lp) < prec - 16)
        {
            acb_t A, B, C;
            acb_init(A); acb_init(B); acb_init(C);
            acb_neg(A, a1);
            acb_add_ui(B, nega, 1, wp);
            acb_add(C, B, m1, wp);
            acb_add_ui(C, C, 1, wp);
            conn_comp(t, A, B, C, w, ACB_HYPGEOM_2F1_REGULARIZED, prec + 10, 0, 1);
            acb_gamma(u, B, wp);
            acb_mul(t, t, u, wp);
            acb_neg(u, m1);
            acb_rgamma(u, u, wp);
            acb_mul(t, t, u, wp);
            acb_const_pi(u, wp);
            acb_mul_onei(u, u);
            acb_mul_2exp_si(u, u, 1);
            acb_mul(t, t, u, wp);
            if (acb_is_finite(t) && (!ok2 || acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(Lp)))
            {
                acb_swap(Lp, t);
                ok2 = 1;
            }
            acb_clear(A); acb_clear(B); acb_clear(C);
        }
        ok = ok2;
    }

    if (ok)
    {
        /* -2 i sin(pi m1) p^(a1 + 1) J */
        acb_sin_pi(t, m1, wp);
        acb_mul_onei(t, t);
        acb_mul_2exp_si(t, t, 1);
        acb_neg(t, t);
        acb_mul(J, J, t, wp);
        acb_add_ui(t, a1, 1, wp);
        acb_pow(t, p, t, wp);
        acb_mul(J, J, t, wp);

        /* (1 - p)^(m1 + 1) p^a1 (1 - z)^nu L' */
        acb_sub_ui(u, p, 1, wp);
        acb_neg(u, u);
        acb_add_ui(t, m1, 1, wp);
        acb_pow(u, u, t, wp);
        acb_mul(Lp, Lp, u, wp);
        acb_pow(u, p, a1, wp);
        acb_mul(Lp, Lp, u, wp);
        acb_pow(u, w, nega, wp);
        acb_mul(Lp, Lp, u, wp);

        acb_add(res, J, Lp, wp);
        ok = acb_is_finite(res);
    }

    for (j = 0; j < 3; j++)
    {
        acb_clear(mu + j); acb_clear(al + j); acb_clear(be + j);
    }
    acb_clear(p); acb_clear(J); acb_clear(Lp); acb_clear(t); acb_clear(u); acb_clear(w);
    acb_clear(zero); acb_clear(one);
    return ok;
}

/* L = int_0^(1+) t^a1 (t - 1)^m1 (1 - z t)^mu2 dt (as below): split at
   1 / z (loop_2f1_split), at infinity, in general, or (at the first
   level, for Re(z) > 1) split at 1 / z by loop_2f1_split_right; the
   most accurate one. */
static int
loop_2f1_L(acb_t L, const acb_t a1, const acb_t m1, const acb_t mu2,
    const acb_t z, const acb_t zn, const acb_t zd, slong prec, slong wp, slong sp, int depth)
{
    acb_t L2, al2, be2, lam;
    arb_t sc;
    int ok1, ok2 = 0, pair = euler_pair_ok(zn, zd);

    acb_init(L2); acb_init(al2); acb_init(be2); acb_init(lam);
    arb_init(sc);
    acb_one(al2);
    acb_neg(be2, z);
    if (pair)
    {
        /* s (1 - z t) = s - zn conj(zd) t */
        euler_abs2(sc, zd);
        arb_set(acb_realref(al2), sc);
        acb_conj(be2, zd);
        acb_mul(be2, be2, zn, ARF_PREC_EXACT);
        acb_neg(be2, be2);
    }

    ok1 = loop_2f1_split(L, a1, m1, mu2, z, zn, zd, prec, wp);
    if (!ok1 || acb_rel_accuracy_bits(L) < prec - 16)
    {
        ok2 = loop_split_inf(L2, a1, m1, mu2, al2, be2, prec, wp);
        if (ok2 && pair)
            euler_mul_pow(L2, sc, mu2, wp);
        if (ok2 && (!ok1 || acb_rel_accuracy_bits(L2) > acb_rel_accuracy_bits(L)))
        {
            acb_swap(L, L2);
            ok1 = 1;
        }
        ok2 = 0;
    }
    if (!ok1 || acb_rel_accuracy_bits(L) < prec - 16)
    {
        ok2 = loop_integral_general(L2, lam, a1, m1, mu2, al2, be2, 1, prec, wp, sp);
        if (ok2 && pair)
            euler_mul_pow(L2, sc, mu2, wp);
        if (ok2 && (!ok1 || acb_rel_accuracy_bits(L2) > acb_rel_accuracy_bits(L)))
        {
            acb_swap(L, L2);
            ok1 = 1;
        }
        ok2 = 0;
    }
    if (depth == 0 && (!ok1 || acb_rel_accuracy_bits(L) < prec - 16))
    {
        ok2 = loop_2f1_split_right(L2, a1, m1, mu2, z, zn, zd, prec, wp, sp);
        if (ok2 && (!ok1 || acb_rel_accuracy_bits(L2) > acb_rel_accuracy_bits(L)))
            acb_swap(L, L2);
    }

    acb_clear(L2); acb_clear(al2); acb_clear(be2); acb_clear(lam);
    arb_clear(sc);
    return ok1 || ok2;
}

/* The loop integral [DLMF 15.6.2]

       F(a, b; c; z) / Gamma(c) = Gamma(1 + b - c) / (2 pi i Gamma(b))
           int_0^(1+) t^(b-1) (t - 1)^(c-b-1) (1 - z t)^(-a) dt

   for Re(b) >= 1, c - b not a positive integer and z not in [1, inf),
   where the loop starts at 0 with arg(t - 1) = -pi, goes around 1 in
   the positive sense but not around 1 / z, and t^(b-1) and
   (1 - z t)^(-a) have their principal values.  It continues the Euler
   integral to Re(c - b) < 1.  The loop is split at the zero 1 / z of the
   integrand (Re(a) <= 0, loop_2f1_split), at infinity where the
   integrand vanishes there (loop_split_inf), or else cut off at a
   circle around 1 or split through a saddle point
   (loop_integral_general); the most accurate result is kept. */
static int
_acb_hypgeom_2f1_loop1_integration(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, const acb_t zn, const acb_t zd, int regularized, slong prec)
{
    acb_t a1, m1, mu2, t, L;
    slong wp, sp;
    int ok = 0, oncut = 0;

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(c) || !acb_is_finite(z)
        || acb_contains_zero(z))
        return 0;

    /* (z not on the cut [1, inf), except as the limit from below, which
       only the split at 1 / z gives) */
    if (arb_contains_zero(acb_imagref(z)))
    {
        arb_t one;
        arb_init(one);
        arb_one(one);
        ok = arb_lt(acb_realref(z), one);
        oncut = !ok && arb_is_zero(acb_imagref(z)) && arb_gt(acb_realref(z), one);
        arb_clear(one);
        if (!ok && !oncut)
            return 0;
    }

    wp = prec + 10 + euler_log_bits(a, b, c) + euler_log_bits(z, z, z);
    sp = 64 + euler_log_bits(a, b, c) + euler_log_bits(z, z, z);

    acb_init(a1); acb_init(m1); acb_init(mu2); acb_init(t); acb_init(L);

    acb_sub_ui(a1, b, 1, wp);
    acb_sub(m1, c, b, wp);
    acb_sub_ui(m1, m1, 1, wp);
    acb_neg(mu2, a);

    /* Gamma(1 + b - c) = Gamma(-m1) */
    acb_neg(t, m1);
    ok = arb_is_nonnegative(acb_realref(a1))
        && !(acb_contains_int(t) && !arb_is_positive(acb_realref(t)));

    if (ok && oncut)
        ok = loop_2f1_split_right(L, a1, m1, mu2, z, zn, zd, prec, wp, sp);
    else if (ok)
        ok = loop_2f1_L(L, a1, m1, mu2, z, zn, zd, prec, wp, sp, 0);

    if (ok)
    {
        loop_finish(L, b, c, m1, regularized & ACB_HYPGEOM_2F1_REGULARIZED, wp);
        ok = acb_is_finite(L);
        if (ok)
            acb_set_round(res, L, prec);
    }

    acb_clear(a1); acb_clear(m1); acb_clear(mu2); acb_clear(t); acb_clear(L);
    return ok;
}

/* Whether the loop integrals and the connection formulas are worth
   trying for 2F1 with large parameters: parameters of at most 2^60, with
   radii of at most 2^-16, and z with a radius of at most
   2^-16 min(|z|, |1 - z|) / N, N the size of the parameters (with
   inexact input beyond that, the function has few or no accurate
   bits). */
static int
loop_2f1_input_ok(const acb_t a, const acb_t b, const acb_t c, const acb_t z)
{
    mag_t m, r, N;
    int i, bad = 0;
    const acb_struct * ps[3];

    ps[0] = a; ps[1] = b; ps[2] = c;
    mag_init(m); mag_init(r); mag_init(N);
    mag_one(N);
    for (i = 0; i < 3 && !bad; i++)
    {
        mag_hypot(r, arb_radref(acb_realref(ps[i])), arb_radref(acb_imagref(ps[i])));
        bad = (mag_cmp_2exp_si(r, -16) > 0);
        acb_get_mag(m, ps[i]);
        bad = bad || (mag_cmp_2exp_si(m, 60) > 0);
        mag_add(N, N, m);
    }
    mag_hypot(r, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));
    mag_mul(r, r, N);
    acb_get_mag_lower(m, z);
    mag_mul_2exp_si(m, m, -16);
    bad = bad || (mag_cmp(r, m) > 0);
    {
        acb_t zz;
        acb_init(zz);
        acb_sub_ui(zz, z, 1, MAG_BITS);
        acb_get_mag_lower(m, zz);
        acb_clear(zz);
    }
    mag_mul_2exp_si(m, m, -16);
    bad = bad || (mag_cmp(r, m) > 0);
    mag_clear(m); mag_clear(r); mag_clear(N);
    return !bad;
}

/* The loop integral for the forms of the function under the Pfaff and
   Euler transformations

       F(a, b; c; z) = (1 - z)^(-a) F(a, c - b; c; z / (z - 1))
                     = (1 - z)^(-b) F(c - a, b; c; z / (z - 1))
                     = (1 - z)^(c-a-b) F(c - a, c - b; c; z),

   with the parameter of t^(b-1) any of a, b, c - a, c - b whose real
   part is at least 1: for |1 - z| < 1 (where 1 / z is close to the
   point 1 which the loop goes around) those for z / (z - 1) first.  The
   most accurate one is kept; the others are tried until one is accurate
   to the precision.  Returns 0 if none applies. */
int
_acb_hypgeom_2f1_loop_integration(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
{
    acb_t ca, cb, w, lz, t, u, best, zm1;
    const acb_struct * xs[8], * ys[8];
    int typ[8], n = 0, i, k, order[3], found = 0;
    slong wp, bestacc = -WORD_MAX, acc;
    double zr, zi;

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(c) || !acb_is_finite(z)
        || acb_contains_zero(z))
        return 0;

    if (!loop_2f1_input_ok(a, b, c, z))
        return 0;

    wp = prec + 10 + euler_log_bits(a, b, c) + euler_log_bits(z, z, z);

    acb_init(ca); acb_init(cb); acb_init(w); acb_init(lz); acb_init(t); acb_init(u);
    acb_init(best); acb_init(zm1);

    /* (z - 1, exactly for exact z: w = z / (z - 1) as a pair) */
    if (acb_is_exact(z))
        acb_sub_ui(zm1, z, 1, ARF_PREC_EXACT);
    else
        acb_indeterminate(zm1);

    acb_sub(ca, c, a, wp + 200);
    acb_sub(cb, c, b, wp + 200);

    /* log(1 - z), and w = z / (z - 1) */
    acb_sub_ui(t, z, 1, wp);
    acb_neg(t, t);
    acb_log(lz, t, wp);
    acb_neg(t, t);
    acb_div(w, z, t, wp);

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    if (hypot(1.0 - zr, zi) < 1.0)
    {
        order[0] = 1; order[1] = 0; order[2] = 2;
    }
    else
    {
        order[0] = 0; order[1] = 2; order[2] = 1;
    }

    /* (x: the parameter of t^(b-1), y: that of (1 - z t)^(-a));
       type 0: z, 1: z / (z - 1) with (1 - z)^(-y), 2: z with (1 - z)^(c-a-b) */
    for (k = 0; k < 3; k++)
    {
        if (order[k] == 0)
        {
            xs[n] = b; ys[n] = a; typ[n++] = 0;
            xs[n] = a; ys[n] = b; typ[n++] = 0;
        }
        else if (order[k] == 1)
        {
            xs[n] = cb; ys[n] = a; typ[n++] = 1;
            xs[n] = ca; ys[n] = b; typ[n++] = 1;
            xs[n] = a; ys[n] = cb; typ[n++] = 1;
            xs[n] = b; ys[n] = ca; typ[n++] = 1;
        }
        else
        {
            xs[n] = cb; ys[n] = ca; typ[n++] = 2;
            xs[n] = ca; ys[n] = cb; typ[n++] = 2;
        }
    }

    /* At more than 96 bits, first all of them at 64 bits (cheap, and
       most of the failures and the losses show there): then in the order
       of that accuracy, those with at least 24 bits. */
    {
        slong pacc[8];
        int ord[8], no = 0, pass, jj;

        for (pass = (prec > 96) ? 0 : 1; pass < 2; pass++)
        {
            slong p2 = (pass == 0) ? 64 : prec;

            if (pass == 1)
            {
                no = 0;
                for (i = 0; i < n; i++)
                {
                    if (prec > 96 && pacc[i] < 24)
                        continue;
                    ord[no++] = i;
                }
                /* (insertion sort, by the accuracy at 64 bits) */
                if (prec > 96)
                {
                    for (i = 1; i < no; i++)
                        for (jj = i; jj > 0 && pacc[ord[jj]] > pacc[ord[jj - 1]]; jj--)
                        {
                            int tmp = ord[jj];
                            ord[jj] = ord[jj - 1];
                            ord[jj - 1] = tmp;
                        }
                }
            }
            else
            {
                no = n;
                for (i = 0; i < n; i++)
                    ord[i] = i;
            }

            for (jj = 0; jj < no && (pass == 0 || bestacc < prec - 16); jj++)
            {
                i = ord[jj];

                /* (not if it is not expected to be more accurate, from the
                   loss at 64 bits, than the result so far) */
                if (pass == 1 && prec > 96 && found && prec - (64 - pacc[i]) < bestacc + 8)
                    break;
                if (pass == 0)
                    pacc[i] = -1;

                acb_sub_ui(t, xs[i], 1, wp);
                if (!arb_is_nonnegative(acb_realref(t)))
                    continue;

                /* (on the cut, z / (z - 1) > 1 is the limit from above) */
                if (typ[i] == 1 && arb_is_zero(acb_imagref(z)) && zr > 1.0)
                    continue;

                if (!_acb_hypgeom_2f1_loop1_integration(t, ys[i], xs[i], c,
                        (typ[i] == 1) ? w : z, (typ[i] == 1) ? z : NULL, (typ[i] == 1) ? zm1 : NULL,
                        regularized, p2))
                    continue;

                if (typ[i] != 0)
                {
                    /* (1 - z)^(-y) for the Pfaff transformation (y = a
                       for x = c - b, b for x = c - a, and conversely),
                       (1 - z)^(c-a-b) for the Euler transformation */
                    if (typ[i] == 1)
                        acb_neg(u, (xs[i] == cb || ys[i] == cb) ? a : b);
                    else
                        acb_sub(u, ca, b, wp);
                    acb_mul(u, u, lz, wp + euler_log_bits(u, u, u));
                    acb_exp(u, u, wp);
                    acb_mul(t, t, u, wp);
                }

                acc = acb_rel_accuracy_bits(t);
                if (pass == 0)
                {
                    pacc[i] = acb_is_finite(t) ? acc : -1;
                    continue;
                }
                if (acb_is_finite(t) && acc > bestacc)
                {
                    acb_set(best, t);
                    bestacc = acc;
                    found = 1;
                }
            }
        }
    }

    if (found)
        acb_set_round(res, best, prec);

    acb_clear(ca); acb_clear(cb); acb_clear(w); acb_clear(lz); acb_clear(t); acb_clear(u);
    acb_clear(best); acb_clear(zm1);
    return found;
}

static void euler_2f1_paths(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec, int conn);

/* The connection formulas [DLMF 15.10.21, 15.8.2] in the regularized form

       F(z) = pi / sin(pi s) (F(a, b; 1 - s; 1 - z) / (Gamma(c - a) Gamma(c - b))
                - (1 - z)^s F(c - a, c - b; 1 + s; 1 - z) / (Gamma(a) Gamma(b))),
       s = c - a - b, for z not in [1, inf);

       F(z) = pi / sin(pi s) ((-z)^(-a) F(a, a - c + 1; 1 - s; 1 / z) / (Gamma(b) Gamma(c - a))
                - (-z)^(-b) F(b, b - c + 1; 1 + s; 1 / z) / (Gamma(a) Gamma(c - b))),
       s = b - a, for z not in [0, 1] or [1, inf)

   (which = 0, 1; F the regularized function, times Gamma(c) for the
   function itself), with the two functions by the series or the
   integrals (conn_comp), where s is not an integer.  For real z < 0 in
   the first one and 0 < z < 1 in the second, those at z + i0: then
   1 - z > 1 and 1 / z > 1 are on the cut of the two functions, which are
   evaluated there as the limits from below, as they should be, and
   arg(-z) = -pi.  The same for the function (Pfaff)

       F(a, b; c; z) = (1 - z)^(-b) F(c - a, b; c; z / (z - 1))

   (which = 2, 3): the formulas in 1 / (1 - z), with s = a - b, and in
   1 - 1 / z, with s = a + b - c, not for z on the cut. */
/* Whether the series of F(a, b; c; x), |x| < 1, gives prec bits within
   nmax terms: the terms (in double arithmetic, roughly) decrease by
   prec + 10 bits from the largest, at a ratio below 1. */
static int
conn_series_terms_ok(double * maxterm, const acb_t a, const acb_t b, const acb_t c, const acb_t x,
    slong prec, slong nmax)
{
    double ar, ai, br, bi, cr, ci, lx, L = 0.0, M = 0.0, num, den, r;
    slong k;

    ar = arf_get_d(arb_midref(acb_realref(a)), ARF_RND_NEAR);
    ai = arf_get_d(arb_midref(acb_imagref(a)), ARF_RND_NEAR);
    br = arf_get_d(arb_midref(acb_realref(b)), ARF_RND_NEAR);
    bi = arf_get_d(arb_midref(acb_imagref(b)), ARF_RND_NEAR);
    cr = arf_get_d(arb_midref(acb_realref(c)), ARF_RND_NEAR);
    ci = arf_get_d(arb_midref(acb_imagref(c)), ARF_RND_NEAR);
    lx = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
    r = arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR);
    lx = sqrt(lx * lx + r * r);

    if (!(lx < 0.9375) || !(fabs(ar) + fabs(ai) + fabs(br) + fabs(bi)
            + fabs(cr) + fabs(ci) < 1e300))
        return 0;
    *maxterm = 0.0;
    if (lx == 0.0)
        return 1;

    lx = log2(lx);

    /* (not if the terms still increase at the last one) */
    k = nmax - 1;
    num = ((ar + k) * (ar + k) + ai * ai) * ((br + k) * (br + k) + bi * bi);
    den = ((cr + k) * (cr + k) + ci * ci) * (k + 1.0) * (k + 1.0);
    if (num != 0.0 && !(lx + 0.5 * log2(num / fmax(den, 1e-300)) < -0.1))
        return 0;

    for (k = 0; k < nmax; k++)
    {
        num = ((ar + k) * (ar + k) + ai * ai) * ((br + k) * (br + k) + bi * bi);
        den = ((cr + k) * (cr + k) + ci * ci) * (k + 1.0) * (k + 1.0);
        r = lx + 0.5 * log2(fmax(num, 1e-300) / fmax(den, 1e-300));

        if ((L < M - prec - 10.0 && r < -0.1) || num == 0.0)
        {
            *maxterm = M;
            return 1;
        }

        L += r;
        M = fmax(M, L);
    }

    return 0;
}

/* F(a, b; c; x) for the connection formulas: by the series of the four
   forms (the function, Euler's transformation for |x| < 1, Pfaff's two
   for Re(x) < 1/2) where they converge within some terms, and (if ints)
   by the integrals (without connection formulas) if these are not
   accurate enough; the most accurate one. */
static int conn_one(acb_t res, int which, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec, int ints, int depth);

static void
conn_comp(acb_t res, const acb_t a, const acb_t b, const acb_t c, const acb_t x,
    int regularized, slong prec, int ints, int depth)
{
    acb_t t, u, v, y, ca, cb;
    slong acc, bestacc = -WORD_MAX, wp = prec + 10, nmax = 10 * prec + 1000;
    double lF = 1e300, lx1, ax1, lpre[4];
    int form, have = 0;

    acb_init(t); acb_init(u); acb_init(v); acb_init(y); acb_init(ca); acb_init(cb);

    acb_sub(ca, c, a, wp + 64);
    acb_sub(cb, c, b, wp + 64);
    acb_sub_ui(y, x, 1, wp);
    acb_div(y, x, y, wp);          /* x / (x - 1) */

    /* (the size of the function, for the guard bits against the
       cancellation in the series: an estimate in natural logarithms) */
    {
        _acb_hypgeom_cd A, B, Cc, X;
        double l2;
        A.re = arf_get_d(arb_midref(acb_realref(a)), ARF_RND_NEAR);
        A.im = arf_get_d(arb_midref(acb_imagref(a)), ARF_RND_NEAR);
        B.re = arf_get_d(arb_midref(acb_realref(b)), ARF_RND_NEAR);
        B.im = arf_get_d(arb_midref(acb_imagref(b)), ARF_RND_NEAR);
        Cc.re = arf_get_d(arb_midref(acb_realref(c)), ARF_RND_NEAR);
        Cc.im = arf_get_d(arb_midref(acb_imagref(c)), ARF_RND_NEAR);
        X.re = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
        X.im = arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR);
        if (fabs(A.re) + fabs(A.im) + fabs(B.re) + fabs(B.im) + fabs(Cc.re) + fabs(Cc.im)
                + fabs(X.re) + fabs(X.im) < 1e100)
            _acb_hypgeom_est_2f1_logabs(&lF, &l2, A, B, Cc, X, 1e300);
        lF *= 1.4426950408889634;      /* (log2) */
        lx1 = 0.5 * log2((1.0 - X.re) * (1.0 - X.re) + X.im * X.im);
        ax1 = atan2(-X.im, 1.0 - X.re);
        for (form = 0; form < 4; form++)
        {
            /* log2 |prefactor| of the form: (1 - x)^p, p = c - a - b, -a, -b */
            double pr, pi;
            if (form == 0)
                pr = pi = 0.0;
            else if (form == 1)
            {
                pr = Cc.re - A.re - B.re; pi = Cc.im - A.im - B.im;
            }
            else if (form == 2)
            {
                pr = -A.re; pi = -A.im;
            }
            else
            {
                pr = -B.re; pi = -B.im;
            }
            lpre[form] = (form == 0) ? 0.0 : pr * lx1 - pi * ax1 * 1.4426950408889634;
        }
    }

    for (form = 0; form < 4; form++)
    {
        double M = 0.0;
        slong wf;

        if (form == 0 && conn_series_terms_ok(&M, a, b, c, x, prec, nmax))
            ;
        else if (form == 1 && conn_series_terms_ok(&M, ca, cb, c, x, prec, nmax))
            ;
        else if (form >= 2 && conn_series_terms_ok(&M, (form == 2) ? a : ca,
                (form == 2) ? cb : b, c, y, prec, nmax))
            ;
        else
            continue;

        /* the guard bits: the largest term over the estimated sum
           (planned; at most 4 prec + 2000) */
        wf = wp;
        if (lF > -1e300 && lF < 1e300)
        {
            double cancel = M - (lF - lpre[form]);
            if (cancel > 0.0)
                wf += (slong) FLINT_MIN(cancel, 2.0 * prec + 100.0);
        }

        if (form == 0)
            acb_hypgeom_2f1_direct(t, a, b, c, x, regularized, wf);
        else if (form == 1)
        {
            acb_hypgeom_2f1_direct(t, ca, cb, c, x, regularized, wf);
            acb_sub(u, ca, b, wf);
            acb_sub_ui(v, x, 1, wf);
            acb_neg(v, v);
            acb_pow(v, v, u, wf);
            acb_mul(t, t, v, wf);
        }
        else
        {
            acb_hypgeom_2f1_direct(t, (form == 2) ? a : ca, (form == 2) ? cb : b,
                c, y, regularized, wf);
            acb_sub_ui(v, x, 1, wf);
            acb_neg(v, v);
            acb_neg(u, (form == 2) ? a : b);
            acb_pow(v, v, u, wf);
            acb_mul(t, t, v, wf);
        }
        acb_set_round(t, t, wp);

        acc = acb_rel_accuracy_bits(t);
        if (!have || acc > bestacc)
        {
            acb_swap(res, t);
            bestacc = acc;
            have = 1;
        }
    }

    /* (no series: once more the connection formulas, with the series) */
    if (depth == 0 && (!have || bestacc < prec - 16))
    {
        for (form = 0; form < 4; form++)
        {
            if (conn_one(t, form, a, b, c, x, regularized, prec, 0, 1))
            {
                acc = acb_rel_accuracy_bits(t);
                if (!have || acc > bestacc)
                {
                    acb_swap(res, t);
                    bestacc = acc;
                    have = 1;
                }
            }
        }
    }

    if (!have)
        acb_indeterminate(res);

    if (ints && (!have || bestacc < prec - 16))
    {
        euler_2f1_paths(t, a, b, c, x, regularized, prec, 0);
        acc = acb_rel_accuracy_bits(t);
        if (!have || acc > bestacc)
            acb_swap(res, t);
    }

    acb_clear(t); acb_clear(u); acb_clear(v); acb_clear(y); acb_clear(ca); acb_clear(cb);
}

/* log(-z) at -z with the argument -pi for -z < 0 (z + i0 with 0 < z < 1),
   pi on the cut (z - i0 with z > 1) */
static void
conn_log(acb_t res, const acb_t mz, slong prec)
{
    if (arb_is_zero(acb_imagref(mz)) && arb_is_negative(acb_realref(mz)))
    {
        int lower = arf_cmp_si(arb_midref(acb_realref(mz)), -1) > 0;
        acb_neg(res, mz);
        acb_log(res, res, prec);
        arb_const_pi(acb_imagref(res), prec);
        if (lower)
            arb_neg(acb_imagref(res), acb_imagref(res));
    }
    else
        acb_log(res, mz, prec);
}

static int
conn_one(acb_t res, int which, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec, int ints, int depth)
{
    acb_t s, s1, p, q, w, T1, T2, t, u;
    slong wp;
    int ok = 0;
    double zr;

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    wp = prec + 20 + euler_log_bits(a, b, c) + euler_log_bits(z, z, z);

    /* On the cut [1, inf) (with an imaginary part which is zero exactly),
       the limit from below: 1 - z and -z are negative, with the argument
       pi, and the functions are evaluated at 1 - z < 0 and 1 / z < 1.
       Real z < 0 for 1 - z, and 0 < z < 1 for 1 / z: at z + i0. */
    if (arb_contains_zero(acb_imagref(z)) && !arb_is_zero(acb_imagref(z)))
        return 0;
    if (arb_is_zero(acb_imagref(z)) && (arb_contains_zero(acb_realref(z))
            || arb_contains_si(acb_realref(z), 1)))
        return 0;

    if (which >= 2)
    {
        /* (1 - z)^(-b) F(c - a, b; c; z / (z - 1)) */
        if (arb_is_zero(acb_imagref(z)) && zr > 1.0)
            return 0;

        acb_init(s); acb_init(w); acb_init(t);
        acb_sub_ui(t, z, 1, wp);
        acb_div(w, z, t, wp);
        acb_sub(s, c, a, wp);
        ok = conn_one(res, which - 2, s, b, c, w, regularized, prec + 5, ints, depth);
        if (ok)
        {
            acb_neg(t, t);
            acb_neg(s, b);
            acb_pow(t, t, s, wp);
            acb_mul(res, res, t, wp);
            ok = acb_is_finite(res);
            if (ok)
                acb_set_round(res, res, prec);
        }
        acb_clear(s); acb_clear(w); acb_clear(t);
        return ok;
    }

    acb_init(s); acb_init(s1); acb_init(p); acb_init(q); acb_init(w);
    acb_init(T1); acb_init(T2); acb_init(t); acb_init(u);

    if (which == 0)
    {
        acb_sub(s, c, a, wp);
        acb_sub(s, s, b, wp);
        acb_sub_ui(w, z, 1, wp);
        acb_neg(w, w);
    }
    else
    {
        acb_sub(s, b, a, wp);
        acb_inv(w, z, wp);
    }

    if (!acb_contains_int(s))
    {
        acb_sub_ui(s1, s, 1, wp);
        acb_neg(s1, s1);               /* 1 - s */

        /* the first term */
        if (which == 0)
        {
            conn_comp(T1, a, b, s1, w, ACB_HYPGEOM_2F1_REGULARIZED, prec + 10, ints, depth);
            acb_sub(t, c, a, wp); acb_rgamma(t, t, wp); acb_mul(T1, T1, t, wp);
            acb_sub(t, c, b, wp); acb_rgamma(t, t, wp); acb_mul(T1, T1, t, wp);
        }
        else
        {
            acb_sub(p, a, c, wp); acb_add_ui(p, p, 1, wp);
            conn_comp(T1, a, p, s1, w, ACB_HYPGEOM_2F1_REGULARIZED, prec + 10, ints, depth);
            acb_rgamma(t, b, wp); acb_mul(T1, T1, t, wp);
            acb_sub(t, c, a, wp); acb_rgamma(t, t, wp); acb_mul(T1, T1, t, wp);
            /* (-z)^(-a) */
            acb_neg(t, z); conn_log(t, t, wp); acb_mul(t, t, a, wp); acb_neg(t, t);
            acb_exp(t, t, wp); acb_mul(T1, T1, t, wp);
        }
        ok = acb_is_finite(T1);

        /* the second term */
        if (ok)
        {
            acb_add_ui(s1, s, 1, wp);  /* 1 + s */
            if (which == 0)
            {
                acb_sub(p, c, a, wp); acb_sub(q, c, b, wp);
                conn_comp(T2, p, q, s1, w, ACB_HYPGEOM_2F1_REGULARIZED, prec + 10, ints, depth);
                acb_rgamma(t, a, wp); acb_mul(T2, T2, t, wp);
                acb_rgamma(t, b, wp); acb_mul(T2, T2, t, wp);
                /* (1 - z)^s */
                acb_log(t, w, wp); acb_mul(t, t, s, wp); acb_exp(t, t, wp); acb_mul(T2, T2, t, wp);
            }
            else
            {
                acb_sub(q, b, c, wp); acb_add_ui(q, q, 1, wp);
                conn_comp(T2, b, q, s1, w, ACB_HYPGEOM_2F1_REGULARIZED, prec + 10, ints, depth);
                acb_rgamma(t, a, wp); acb_mul(T2, T2, t, wp);
                acb_sub(t, c, b, wp); acb_rgamma(t, t, wp); acb_mul(T2, T2, t, wp);
                /* (-z)^(-b) */
                acb_neg(t, z); conn_log(t, t, wp); acb_mul(t, t, b, wp); acb_neg(t, t);
                acb_exp(t, t, wp); acb_mul(T2, T2, t, wp);
            }
            ok = acb_is_finite(T2);
        }

        if (ok)
        {
            acb_sub(t, T1, T2, wp);
            acb_sin_pi(u, s, wp);
            acb_div(t, t, u, wp);
            acb_const_pi(u, wp);
            acb_mul(t, t, u, wp);
            if (!(regularized & ACB_HYPGEOM_2F1_REGULARIZED))
            {
                acb_gamma(u, c, wp);
                acb_mul(t, t, u, wp);
            }
            ok = acb_is_finite(t);
            if (ok)
                acb_set_round(res, t, prec);
        }
    }

    acb_clear(s); acb_clear(s1); acb_clear(p); acb_clear(q); acb_clear(w);
    acb_clear(T1); acb_clear(T2); acb_clear(t); acb_clear(u);
    return ok;
}

/* The connection formulas (conn_one): the most accurate of the four, first
   with the functions by their series alone, then the first two with the
   integrals as well (with these, the other two find little more, at
   about twice the cost).  At more than 96 bits, each one first at 64
   bits, and only if that is accurate to 24 bits. */
static int
_acb_hypgeom_2f1_connection_integration(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
{
    acb_t t, best;
    slong bestacc = -WORD_MAX, acc;
    int which, pass, found = 0;

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(c) || !acb_is_finite(z)
        || acb_contains_zero(z))
        return 0;

    acb_init(t); acb_init(best);

    /* (on to the next ones while 8 bits or more are missing: the two
       terms of one can cancel, which its guard bits do not cover) */
    for (pass = 0; pass < 2 && bestacc < prec - 8; pass++)
    {
        for (which = 0; which < 4 && bestacc < prec - 8; which++)
        {
            if (pass == 1 && which >= 2)
                continue;

            if (prec > 96 && !(conn_one(t, which, a, b, c, z, regularized, 64, pass, 0)
                    && acb_rel_accuracy_bits(t) >= 24))
                continue;

            if (conn_one(t, which, a, b, c, z, regularized, prec, pass, 0))
            {
                acc = acb_rel_accuracy_bits(t);
                if (acc > bestacc)
                {
                    acb_set(best, t);
                    bestacc = acc;
                    found = 1;
                }
            }
        }
    }

    if (found)
        acb_set_round(res, best, prec);

    acb_clear(t); acb_clear(best);
    return found;
}

static void
euler_2f1_paths(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec, int conn)
{
    acb_t res2;
    acb_init(res2);

    /* The Euler integral for the larger one of a and b, or for the
       other; over a polygon past the point 1 / z for Re(z) > 1 (first
       if z is on the cut or close to it, where the segment [0, 1] meets
       that point or the plan of the path depends on rounding errors).
       For Re(z) > 1 also the integrals of

           F(a, b; c; z) = (1 - z)^(c-a-b) F(c - a, c - b; c; z),

       which exist for the same parameters, and those first whose
       integrand has a zero at 1 / z, not a pole: with large a > c and
       two real saddle points outside of [0, 1] the path of the first
       integral leads around the pole by way of both, while the other
       one is the sum of two integrals over real segments.  Then the
       two integrals for Re(z) < 0, and the loop. */
    {
        acb_struct par[4][2];
        acb_t ca, cb, t, u;
        int tr[4], zero[4], n = 0, i, j, ok = 0, near_cut, right, large;
        double zr, zi;
        const acb_struct * p, * q;
        slong wp = prec + 10 + euler_log_bits(a, b, c);

        acb_init(ca); acb_init(cb); acb_init(t); acb_init(u);

        if (arf_cmp(arb_midref(acb_realref(a)), arb_midref(acb_realref(b))) < 0)
        {
            p = a; q = b;
        }
        else
        {
            p = b; q = a;
        }

        zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
        right = (zr > 1.0);
        near_cut = right && (fabs(zi) <= 1e-6 * (zr - 1.0));

        /* (the pairs: the parameter of the term 1 - z t, and the one of
           the integral) */
        par[n][0] = *p; par[n][1] = *q; tr[n++] = 0;
        par[n][0] = *q; par[n][1] = *p; tr[n++] = 0;

        if (right && acb_is_finite(a) && acb_is_finite(b) && acb_is_finite(c))
        {
            acb_sub(ca, c, a, wp + 200);
            acb_sub(cb, c, b, wp + 200);

            if (arf_cmp(arb_midref(acb_realref(ca)), arb_midref(acb_realref(cb))) < 0)
            {
                par[n][0] = *ca; par[n][1] = *cb; tr[n++] = 1;
                par[n][0] = *cb; par[n][1] = *ca; tr[n++] = 1;
            }
            else
            {
                par[n][0] = *cb; par[n][1] = *ca; tr[n++] = 1;
                par[n][0] = *ca; par[n][1] = *cb; tr[n++] = 1;
            }
        }

        for (i = 0; i < n; i++)
            zero[i] = right && arb_is_nonpositive(acb_realref(par[i]));

        for (j = 1; j >= 0 && !ok; j--)
        {
            for (i = 0; i < n && !ok; i++)
            {
                if (zero[i] != j)
                    continue;

                if (near_cut)
                    ok = _acb_hypgeom_2f1_integration_cut(res2, par[i], par[i] + 1, c, z, regularized, prec)
                        || _acb_hypgeom_2f1_integration(res2, par[i], par[i] + 1, c, z, regularized, prec);
                else
                    ok = _acb_hypgeom_2f1_integration(res2, par[i], par[i] + 1, c, z, regularized, prec)
                        || _acb_hypgeom_2f1_integration_cut(res2, par[i], par[i] + 1, c, z, regularized, prec);

                if (ok && tr[i])
                {
                    /* (1 - z)^(c-a-b); on the cut, 1 - z is negative
                       with the argument pi, the limit from below */
                    acb_sub(t, ca, b, wp);
                    acb_sub_ui(u, z, 1, wp);
                    acb_neg(u, u);
                    acb_pow(u, u, t, wp);
                    acb_mul(res2, res2, u, wp);
                    ok = acb_is_finite(res2);
                }
            }
        }

        /* (with large parameters, only where they can apply: Re(z) < 0
           for the two integrals, Re(1 / z) > 1 for the loop) */
        large = (euler_log_bits(a, b, c) >= 6 + 6);
        for (i = 0; i < 4 && !ok; i++)
        {
            const acb_struct * pp = (i % 2) ? q : p;
            const acb_struct * qq = (i % 2) ? p : q;
            int dom = 1;

            if (large)
            {
                if (i < 2)
                    dom = arb_is_negative(acb_realref(z));
                else
                {
                    dom = !acb_contains_zero(z);
                    if (dom)
                    {
                        acb_inv(t, z, wp);
                        acb_sub_ui(t, t, 1, wp);
                        dom = arb_is_positive(acb_realref(t));
                    }
                }
            }

            if (dom)
                ok = (i < 2) ? _acb_hypgeom_2f1_integration_left(res2, pp, qq, c, z, regularized, prec)
                    : _acb_hypgeom_2f1_integration_loop(res2, pp, qq, c, z, regularized, prec);
        }

        /* with large parameters: the loop integral, also for the
           transformed functions */

        if (large && (!ok || acb_rel_accuracy_bits(res2) < prec / 2))
        {
            if (_acb_hypgeom_2f1_loop_integration(t, a, b, c, z, regularized, prec)
                && (!ok || acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(res2)))
            {
                acb_swap(res2, t);
                ok = 1;
            }
        }

        /* the connection formulas */
        if (large && conn && loop_2f1_input_ok(a, b, c, z) && (!ok || acb_rel_accuracy_bits(res2) < prec / 2))
        {
            if (_acb_hypgeom_2f1_connection_integration(t, a, b, c, z, regularized, prec)
                && (!ok || acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(res2)))
            {
                acb_swap(res2, t);
                ok = 1;
            }
        }

        if (!ok)
            acb_indeterminate(res2);

        /* (the function is real for real parameters and z < 1) */
        if (ok && acb_is_real(a) && acb_is_real(b) && acb_is_real(c) && acb_is_real(z))
        {
            arb_set_ui(acb_imagref(t), 1);
            if (arb_lt(acb_realref(z), acb_imagref(t)))
                arb_zero(acb_imagref(res2));
        }

        acb_clear(ca); acb_clear(cb); acb_clear(t); acb_clear(u);
    }

    acb_set_round(res, res2, prec);
    acb_clear(res2);
}

void
_acb_hypgeom_2f1_integration_paths(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
{
    euler_2f1_paths(res, a, b, c, z, regularized, prec, 1);
}

/* The public functions: for real input first the integral on the real
   line (arb_hypgeom), which is faster at low precision and loses no bits
   to the complex arithmetic of the paths, and the paths if that does not
   apply or falls short of what the input allows. */

static slong
euler_enough(const acb_t a, const acb_t b, const acb_t c, const acb_t z, slong prec)
{
    slong acc = prec, t;

    t = acb_rel_accuracy_bits(a);
    acc = FLINT_MIN(acc, t);
    t = acb_rel_accuracy_bits(b);
    acc = FLINT_MIN(acc, t);
    if (c != NULL)
    {
        t = acb_rel_accuracy_bits(c);
        acc = FLINT_MIN(acc, t);
    }
    t = acb_rel_accuracy_bits(z);
    acc = FLINT_MIN(acc, t);
    return acc - 16;
}

/* See impl.h.  The real integral where it applies (u: z > 0), then the
   paths if the real one did not reach enough bits; best replaced by a
   more accurate (or the first finite) result.  (The public functions
   and the dispatchers of 1F1, U and 2F1 had a copy each.) */
void
_acb_hypgeom_euler_integrate(acb_t best, slong * bestacc, int which,
    const acb_t a, const acb_t b, const acb_t c, const acb_t z, int flags,
    slong prec, slong enough)
{
    acb_t t;
    slong acc, racc = -WORD_MAX;
    int real, paths_done = 0;

    acb_init(t);

    real = acb_is_real(a) && acb_is_real(b) && acb_is_real(z)
        && (which != ACB_HYPGEOM_EULER_2F1 || acb_is_real(c))
        && (which != ACB_HYPGEOM_EULER_U || arb_is_positive(acb_realref(z)));

    /* (1F1 from 4096 bits: the paths first, which have chords by binary
       splitting; the real integral cost 2 to 8.8 times as much for a, b
       up to 2000 (review of 31 Dec), 0.6 to 2.4 at 1536 to 3072 bits) */
    if (real && which == ACB_HYPGEOM_EULER_1F1 && prec >= 4096)
    {
        _acb_hypgeom_1f1_integration_paths(t, a, b, z, flags, prec);
        paths_done = 1;
        acc = acb_rel_accuracy_bits(t);
        if (acc > *bestacc || (acb_is_finite(t) && !acb_is_finite(best)))
        {
            acb_swap(best, t);
            *bestacc = acc;
        }
        if (acc >= enough)
        {
            acb_clear(t);
            return;
        }
    }

    if (real)
    {
        if (which == ACB_HYPGEOM_EULER_1F1)
            arb_hypgeom_1f1_integration(acb_realref(t), acb_realref(a),
                acb_realref(b), acb_realref(z), flags, prec);
        else if (which == ACB_HYPGEOM_EULER_U)
            arb_hypgeom_u_integration(acb_realref(t), acb_realref(a),
                acb_realref(b), acb_realref(z), prec);
        else
            arb_hypgeom_2f1_integration(acb_realref(t), acb_realref(a),
                acb_realref(b), acb_realref(c), acb_realref(z), flags, prec);
        arb_zero(acb_imagref(t));
        acc = racc = acb_rel_accuracy_bits(t);

        if (acc > *bestacc || (acb_is_finite(t) && !acb_is_finite(best)))
        {
            acb_swap(best, t);
            *bestacc = acc;
        }
    }

    if (racc < enough && !paths_done)
    {
        if (which == ACB_HYPGEOM_EULER_1F1)
            _acb_hypgeom_1f1_integration_paths(t, a, b, z, flags, prec);
        else if (which == ACB_HYPGEOM_EULER_U)
            _acb_hypgeom_u_integration_paths(t, a, b, z, prec);
        else
            _acb_hypgeom_2f1_integration_paths(t, a, b, c, z, flags, prec);
        acc = acb_rel_accuracy_bits(t);

        if (acc > *bestacc || (acb_is_finite(t) && !acb_is_finite(best)))
        {
            acb_swap(best, t);
            *bestacc = acc;
        }
    }

    acb_clear(t);
}

static void
euler_public(acb_t res, int which, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int flags, slong prec)
{
    slong acc = -WORD_MAX;

    acb_indeterminate(res);
    _acb_hypgeom_euler_integrate(res, &acc, which, a, b, c, z, flags, prec,
        euler_enough(a, b, c, z, prec));
    if (!acb_is_finite(res))
        acb_indeterminate(res);
}

void
acb_hypgeom_1f1_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    int regularized, slong prec)
{
    euler_public(res, ACB_HYPGEOM_EULER_1F1, a, b, NULL, z, regularized, prec);
}

void
acb_hypgeom_u_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z, slong prec)
{
    euler_public(res, ACB_HYPGEOM_EULER_U, a, b, NULL, z, 0, prec);
}

void
acb_hypgeom_2f1_integration(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
{
    euler_public(res, ACB_HYPGEOM_EULER_2F1, a, b, c, z, regularized, prec);
}

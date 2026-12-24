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
   way of 1 -+ i Y; otherwise the polygon by way of 2 - s/2 (the
   reflection of s/2 at 1) and the polygon by way of s/2, between which
   is 1.  On each, the logarithm of t - 1 is taken as Log(c (t - 1)) +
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
            /* the polygon by way of 2 - s/2 (below 1 if Im(s) > 0) and
               the polygon by way of s/2 */
            int q = (si > 0.0) ? 0 : 1;
            vr[q] = 2.0 - 0.5 * sr; vi[q] = -0.5 * si;
            vr[1 - q] = 0.5 * sr; vi[1 - q] = 0.5 * si;
            /* the cut of the polygon runs to the other one, and conversely */
            dr[q] = 0.5 * sr - 1.0; di[q] = 0.5 * si;
            dr[1 - q] = 1.0 - 0.5 * sr; di[1 - q] = -0.5 * si;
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

        if (!ok && arb_is_nonnegative(acb_realref(a1)))
            ok = _acb_hypgeom_1f1_loop_integration(I, a, b, z, regularized, prec);

        if (!ok && arb_is_nonnegative(acb_realref(ba1)))
        {
            acb_sub(ba1, b, a, wp);
            acb_neg(a1, z);
            ok = _acb_hypgeom_1f1_loop_integration(I, ba1, b, a1, regularized, prec);
            if (ok)
            {
                acb_exp(t, z, wp + euler_log_bits(z, z, z));
                acb_mul(I, I, t, wp);
            }
        }

        if (ok)
            acb_set_round(res, I, prec);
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

    for (side = 0; side < 2; side++)
    {
        /* the direction rho of the ray (side 0 = P_a: below 0) in the
           middle of the sector of decay of exp(-z t) on its side of the
           direction 0: (-pi/2 - arg z, 0) or (0, pi/2 - arg z); as an
           exact number of a few bits, with t = -1 + rho v, v >= 0 */
        double th, az = atan2(zi, zr);
        th = (side == 0) ? 0.5 * (-1.5707963267948966 - az) : 0.5 * (1.5707963267948966 - az);
        oks[side] = 0;
        if (fabs(th) < 0.02)
            continue;
        acb_set_d_d(rho, ldexp(floor(ldexp(cos(th), 12) + 0.5), -12),
            ldexp(floor(ldexp(sin(th), 12) + 0.5), -12));

        /* (1 + t)^(b-a-1) = (rho v)^m1 */
        acb_set(mu + 0, m1);
        acb_zero(al + 0);
        acb_set(be + 0, rho);
        /* t^(a-1): Log(c (rho v - 1)), c = i on P_a, -i on P_b */
        acb_set(mu + 1, a1);
        acb_onei(t);
        if (side == 1)
            acb_neg(t, t);
        acb_neg(al + 1, t);
        acb_mul(be + 1, t, rho, ARF_PREC_EXACT);
        acb_mul(lam, z, rho, wp);
        acb_neg(lam, lam);
        acb_one(dir);

        oks[side] = _acb_hypgeom_integrate_exp_log(I[side], dir, lam, mu, al, be, 2, 0, -1, 1,
            -INFINITY, prec);

        if (oks[side])
        {
            /* rho exp((a - 1) pi i / 2) exp(z) (the principal branch,
               arg t in (-pi, pi)) */
            acb_mul_2exp_si(t, a1, -1);
            if (side == 0)
                acb_neg(t, t);
            acb_exp_pi_i(t, t, wp);
            acb_mul(t, t, rho, wp);
            acb_mul(I[side], I[side], t, wp);
            acb_exp(t, z, wp + euler_log_bits(z, z, z));
            acb_mul(I[side], I[side], t, wp);
        }
    }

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
        else if (_acb_hypgeom_u_loop_integration(res2, a, b, z, prec))
        {
            /* (Re(a) < 1 and Re(b - a) >= 1: the Hankel loop) */
        }
        else if (_acb_hypgeom_u_loop_integration(res2, c, d, z, prec))
        {
            acb_sub_ui(c, b, 1, prec + 20);
            acb_neg(c, c);
            acb_pow(c, z, c, prec + 10 + euler_log_bits(b, z, z));
            acb_mul(res2, res2, c, prec + 10);
        }
        else
            acb_indeterminate(res2);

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
    const acb_t z, const acb_t theta, slong prec)
{
    acb_struct mu[3], al[3], be[3];
    acb_t x, via, zero, t, u, J[2];
    slong wp = prec + 10 + euler_log_bits(a, b, c);
    double sr, si, Y;
    int j, side, real, ok;

    if (!acb_is_finite(a) || !acb_is_finite(b) || !acb_is_finite(c) || !acb_is_finite(z)
        || !acb_is_finite(theta) || !arb_is_negative(acb_realref(z)))
        return 0;

    acb_init(x); acb_init(via); acb_init(zero); acb_init(t); acb_init(u);
    acb_init(J[0]); acb_init(J[1]);
    for (j = 0; j < 3; j++)
    {
        acb_init(mu + j);
        acb_init(al + j);
        acb_init(be + j);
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
        acb_mul(be + 2, al + 2, x, wp);
        acb_neg(be + 2, be + 2);
        acb_set_d_d(via, 0.5, (side == 0) ? -Y : Y);

        ok = _acb_hypgeom_integrate_exp_log_via(J[side], via, zero, mu, al, be, 3, 0, 1,
                -INFINITY, 0, prec);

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

    ok = ok && _acb_hypgeom_2f1_two_integrals(t, a, b, c, z, c, prec);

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

    ok = ok && _acb_hypgeom_2f1_two_integrals(t, A, b, C, Z, A, prec);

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

void
_acb_hypgeom_2f1_integration_paths(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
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
        int tr[4], zero[4], n = 0, i, j, ok = 0, near_cut, right;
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

        ok = ok || _acb_hypgeom_2f1_integration_left(res2, p, q, c, z, regularized, prec)
            || _acb_hypgeom_2f1_integration_left(res2, q, p, c, z, regularized, prec)
            || _acb_hypgeom_2f1_integration_loop(res2, p, q, c, z, regularized, prec)
            || _acb_hypgeom_2f1_integration_loop(res2, q, p, c, z, regularized, prec);

        if (!ok)
            acb_indeterminate(res2);

        acb_clear(ca); acb_clear(cb); acb_clear(t); acb_clear(u);
    }

    acb_set_round(res, res2, prec);
    acb_clear(res2);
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

/* keeps the more accurate of res (the real result, in its real part)
   and the result along the paths */
static void
euler_keep(acb_t res, const acb_t t)
{
    if (acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(res)
        || (acb_is_finite(t) && !acb_is_finite(res)))
        acb_set(res, t);
}

void
acb_hypgeom_1f1_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    int regularized, slong prec)
{
    acb_t t;

    if (!(acb_is_real(a) && acb_is_real(b) && acb_is_real(z)))
    {
        _acb_hypgeom_1f1_integration_paths(res, a, b, z, regularized, prec);
        return;
    }

    acb_init(t);
    arb_hypgeom_1f1_integration(acb_realref(t), acb_realref(a), acb_realref(b),
        acb_realref(z), regularized, prec);
    arb_zero(acb_imagref(t));
    if (!arb_is_finite(acb_realref(t)))
        acb_indeterminate(t);

    if (acb_rel_accuracy_bits(t) < euler_enough(a, b, NULL, z, prec))
    {
        acb_t u;
        acb_init(u);
        _acb_hypgeom_1f1_integration_paths(u, a, b, z, regularized, prec);
        euler_keep(t, u);
        acb_clear(u);
    }

    acb_swap(res, t);
    acb_clear(t);
}

void
acb_hypgeom_u_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z, slong prec)
{
    acb_t t;

    if (!(acb_is_real(a) && acb_is_real(b) && acb_is_real(z)))
    {
        _acb_hypgeom_u_integration_paths(res, a, b, z, prec);
        return;
    }

    acb_init(t);
    arb_hypgeom_u_integration(acb_realref(t), acb_realref(a), acb_realref(b),
        acb_realref(z), prec);
    arb_zero(acb_imagref(t));
    if (!arb_is_finite(acb_realref(t)))
        acb_indeterminate(t);

    if (acb_rel_accuracy_bits(t) < euler_enough(a, b, NULL, z, prec))
    {
        acb_t u;
        acb_init(u);
        _acb_hypgeom_u_integration_paths(u, a, b, z, prec);
        euler_keep(t, u);
        acb_clear(u);
    }

    acb_swap(res, t);
    acb_clear(t);
}

void
acb_hypgeom_2f1_integration(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec)
{
    acb_t t;

    if (!(acb_is_real(a) && acb_is_real(b) && acb_is_real(c) && acb_is_real(z)))
    {
        _acb_hypgeom_2f1_integration_paths(res, a, b, c, z, regularized, prec);
        return;
    }

    acb_init(t);
    arb_hypgeom_2f1_integration(acb_realref(t), acb_realref(a), acb_realref(b),
        acb_realref(c), acb_realref(z), regularized, prec);
    arb_zero(acb_imagref(t));
    if (!arb_is_finite(acb_realref(t)))
        acb_indeterminate(t);

    if (acb_rel_accuracy_bits(t) < euler_enough(a, b, c, z, prec))
    {
        acb_t u;
        acb_init(u);
        _acb_hypgeom_2f1_integration_paths(u, a, b, c, z, regularized, prec);
        euler_keep(t, u);
        acb_clear(u);
    }

    acb_swap(res, t);
    acb_clear(t);
}

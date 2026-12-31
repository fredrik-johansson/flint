/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Cartesian jets of the Bessel functions in the order and the argument,

        res[j z_len + k] = (d/dnu)^j (d/dz)^k F(nu, z) / (j! k!),

    for j < nu_len, k < z_len.

    In the order: the Taylor coefficients of F(nu0 + e, z0) and of the
    contiguous function F(nu0 + 1 + e, z0) by the DFT on a circle
    (_acb_hypgeom_jet_dft), with the aliasing bounded by the bounds of
    the integral representations on a disk in the order
    (_acb_hypgeom_bessel_integration_bounds), at the midpoints of the
    input, plus a bound for the variation over the input balls.  Where
    the planned contour consists of saddle pieces (Gaussian, rational
    points, cubic), the coefficients come instead from the saddle-point
    series run in series arithmetic in the order
    (_acb_hypgeom_bessel_integration_jet, sd_series.c), at about
    (1 + len / 2) times the cost of a value; after the Hankel expansion
    and the 0F1 series, also with the other pieces by the quadrature in
    series arithmetic (sd_integrate.c), before the DFT.  The
    radius of the circle follows the scale of F in the order (large
    for large |nu|, |nu|^(1/3) in the Airy layer).  This is the generic
    method, with 2 nu_len evaluations (4 nu_len with z_len > 1) at about
    1.5 times the precision; the expansions with series arithmetic in
    the order are to replace it.

    In the argument: with a_k(e) the coefficients of h^k in F(nu, z0 + h),
    nu = nu0 + e, Bessel's equation z^2 F'' + z F' + (s z^2 - nu^2) F = 0
    (s = 1 for J and Y, s = -1 for I and K) gives

        z0^2 (k+1)(k+2) a_(k+2) = -(z0 (k+1)(2k+1) a_(k+1)
                                   + (k^2 + s z0^2 - nu^2) a_k
                                   + 2 s z0 a_(k-1) + s a_(k-2)),

    in series arithmetic in e (mod e^nu_len), from a_0 = F and
    a_1 = dF/dz = (nu / z0) F - t F(nu + 1), t = 1 for J, Y and K and
    t = -1 for I.  The constant s z0^2 - nu0^2 is formed as a product
    (z0 - sqrt(s) nu0)(z0 + sqrt(s) nu0), and the cancellation in a_1
    near the turning point (about log2 |nu| / 3 bits there) is planned
    for from the scales.
*/

#include <math.h>
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* (see _acb_hypgeom_jet_accepted) */
#define bessel_jet_accepted _acb_hypgeom_jet_accepted

typedef struct
{
    int kind;
    acb_srcptr z;
}
bessel_jet_param;

static int
bessel_jet_eval(acb_t res, const acb_t nu, void * param, slong prec)
{
    const bessel_jet_param * p = param;

    if (p->kind == ACB_HYPGEOM_KIND_BESSEL_J)
        acb_hypgeom_bessel_j(res, nu, p->z, prec);
    else if (p->kind == ACB_HYPGEOM_KIND_BESSEL_Y)
        acb_hypgeom_bessel_y(res, nu, p->z, prec);
    else if (p->kind == ACB_HYPGEOM_KIND_BESSEL_I)
        acb_hypgeom_bessel_i(res, nu, p->z, prec);
    else
        acb_hypgeom_bessel_k(res, nu, p->z, prec);

    return acb_is_finite(res);
}

static int
bessel_jet_bound(mag_t M, const acb_t nu, void * param)
{
    const bessel_jet_param * p = param;
    mag_t Dz, Dnu;
    int ok;

    mag_init(Dz);
    mag_init(Dnu);
    ok = _acb_hypgeom_bessel_integration_bounds(M, Dz, Dnu, p->kind, nu, p->z);
    mag_clear(Dz);
    mag_clear(Dnu);
    return ok;
}

/*
    The scale of F(nu + e, z) in e: with c0 = s z^2 - nu^2, d/dnu log F is
    about asinh(|c0|^(1/2) / |z|) (the angle arccos(nu / z) in the
    oscillatory region, arccosh(nu / z) in the monotone one), and about
    |nu|^(-1/3) within the Airy layer.  Returns a power of two R0 >= 1
    approximating min(1 / asinh(...), |nu|^(1/3)), or 1.  (A heuristic: it
    only chooses the radius of the circle.)
*/
static void
bessel_jet_scale(mag_t R0, int s, const acb_t nu, const acb_t z)
{
    acb_t c, w;
    mag_t m;
    double lnu, q, r;
    slong xp;

    mag_one(R0);
    acb_init(c); acb_init(w); mag_init(m);

    acb_get_mag(m, nu);
    lnu = mag_is_zero(m) ? 0.0 : mag_get_d_log2_approx(m);
    if (lnu > 6 && lnu < 1e15)
    {
        xp = 64 + (slong) lnu;
        acb_get_mag(m, z);
        if (!mag_is_zero(m) && mag_get_d_log2_approx(m) > lnu)
            xp = 64 + (slong) mag_get_d_log2_approx(m);
        xp = FLINT_MIN(xp, 1000000);

        if (s > 0)
            acb_set(w, nu);
        else
            acb_mul_onei(w, nu);
        acb_sub(c, z, w, xp);
        acb_add(w, z, w, xp);
        acb_mul(c, c, w, 64);
        acb_get_mag(m, c);
        q = mag_is_zero(m) ? -1e300 : 0.5 * mag_get_d_log2_approx(m);
        acb_get_mag_lower(m, z);
        if (!mag_is_zero(m))
        {
            q -= mag_get_d_log2_approx(m);      /* log2 (|c0|^(1/2) / |z|) */
            r = (q < -30) ? -q : -log2(asinh(exp2(FLINT_MIN(q, 30.0))));
            r = FLINT_MIN(r, lnu / 3.0);
            if (r >= 1)
                mag_set_ui_2exp_si(R0, 1, (slong) r);
        }
    }

    acb_clear(c); acb_clear(w); mag_clear(m);
}

/*
    The Hankel expansion with the order as a series (the regime of large
    |z| of acb_hypgeom_bessel_j_asymp).  With a = nu + 1/2, b = 2 nu + 1,
    J = C (A1 U*(a, b, -2iz) + A2 U*(a, b, 2iz)), C = (2 pi z)^(-1/2),
    A1,2 = exp(+-i(z - (2 nu + 1) pi / 4)) for Re(z) > 0, and

        U*(a, b, zz) = sum_k (a)_k (a - b + 1)_k / k! (-1/zz)^k + error.

    For nu = nu_0 + e: a = a_0 + e, a - b + 1 = c_0 - e, A1,2 gain
    exp(-+i pi e / 2).  The n terms by binary splitting over series in e
    (the ratio (a+k)(c+k) / ((k+1)(-zz)) with -zz exact, as in
    acb_hypgeom_pfq_sum_bs_invz, so that short data stay short); the error
    by the bound of the expansion (_acb_hypgeom_u_asymp_error) for the
    parameters in the disk |e| <= r with the n-th term bounded on it, and
    Cauchy.
*/

#define BESSEL_ASYMP_JET_R 0.5

/* P, T (series, length len), Q on [lo, hi): P = prod A(k), Q = prod C(k),
   T = sum_k prod_(j<k) A(j) prod_(j>=k) C(j) */
static void
bessel_2f0_bs(acb_ptr P, acb_ptr T, acb_t Q, const acb_t a0, const acb_t c0, const acb_t winv,
    slong lo, slong hi, slong len, slong prec)
{
    if (hi - lo == 1)
    {
        acb_t u;
        acb_init(u);
        _acb_vec_zero(P, len);
        _acb_vec_zero(T, len);
        /* (a0 + k + e)(c0 + k - e) */
        acb_add_si(P, a0, lo, prec);
        acb_add_si(u, c0, lo, prec);
        if (len > 1)
            acb_sub(P + 1, u, P, prec);
        acb_mul(P, P, u, prec);
        if (len > 2)
            acb_set_si(P + 2, -1);
        acb_mul_ui(Q, winv, lo + 1, prec);
        acb_set(T, Q);
        acb_clear(u);
    }
    else
    {
        acb_ptr P2, T2, U;
        acb_t Q2;
        slong mid = lo + (hi - lo) / 2;

        P2 = _acb_vec_init(len);
        T2 = _acb_vec_init(len);
        U = _acb_vec_init(len);
        acb_init(Q2);

        bessel_2f0_bs(P, T, Q, a0, c0, winv, lo, mid, len, prec);
        bessel_2f0_bs(P2, T2, Q2, a0, c0, winv, mid, hi, len, prec);

        /* T = T1 Q2 + P1 T2, P = P1 P2, Q = Q1 Q2 */
        _acb_vec_scalar_mul(T, T, len, Q2, prec);
        _acb_poly_mullow(U, P, len, T2, len, len, prec);
        _acb_vec_add(T, T, U, len, prec);
        _acb_poly_mullow(U, P, len, P2, len, len, prec);
        _acb_vec_swap(P, U, len);
        acb_mul(Q, Q, Q2, prec);

        _acb_vec_clear(P2, len);
        _acb_vec_clear(T2, len);
        _acb_vec_clear(U, len);
        acb_clear(Q2);
    }
}

/* the series in e of U*(nu + 1/2 + e, 2 nu + 1 + 2e, zz), exact nu, zz;
   lsize: an estimate of log2 |U*| (to which the truncation error is
   relative), or -HUGE_VAL if none (then that of the smallest result
   the largest term allows: all of it cancelled) */
static int
bessel_u_asymp_jet(acb_ptr res, const acb_t nu, const acb_t zz, slong len, slong prec, double lsize)
{
    acb_struct aa[3];
    acb_t w, winv, ab, bb, t, u, Q;
    acb_ptr P, T;
    mag_t err, tn, rk;
    slong n, k, moreprec, xp;
    int ok = 0;

    acb_init(aa); acb_init(aa + 1); acb_init(aa + 2);
    acb_init(w); acb_init(winv); acb_init(ab); acb_init(bb); acb_init(t); acb_init(u); acb_init(Q);
    mag_init(err); mag_init(tn); mag_init(rk);
    P = _acb_vec_init(len);
    T = _acb_vec_init(len);

    /* a = nu + 1/2, c = 1/2 - nu, b = 2 nu + 1 (exactly) */
    acb_get_mag(rk, nu);
    xp = prec + 16 + ((mag_cmp_2exp_si(rk, 0) > 0) ? FLINT_MIN(MAG_EXP(rk), 4 * prec + 4096) : 0);
    acb_one(t);
    acb_mul_2exp_si(t, t, -1);
    acb_add(aa, nu, t, xp);
    acb_sub(aa + 1, t, nu, xp);
    acb_one(aa + 2);
    acb_mul_2exp_si(bb, nu, 1);
    acb_add_ui(bb, bb, 1, xp);
    acb_neg(winv, zz);
    acb_inv(w, winv, prec);

    /* the number of terms, as in acb_hypgeom_u_asymp (with the bound at
       the midpoint) */
    if (!_acb_hypgeom_u_asymp_error(err, aa, NULL, zz, 1))
        goto cleanup;
    if (mag_cmp_2exp_si(err, 10 * prec) > 0)
        goto cleanup;
    moreprec = (mag_cmp_2exp_si(err, 0) < 0) ? 0 : MAG_EXP(err);
    /* The terms in double precision: log2 |t_k| = sum_(j<k) log2(|a+j||c+j|
       / ((j+1)|zz|)).  They can grow first (|nu|^2 > |zz|) and the sum then
       cancels: the largest term goes into the working precision, and n
       is the first index where the terms (once decreasing) fall below
       2^-(prec + moreprec + log2 max + 2 len + 40 + extra) (the bits lost
       to the Cauchy bounds, log2(1/r) per order, and a margin).  The
       coefficients of e^j are smaller than U* by about |zz|^(-ceil(j/2))
       (the term k of the sum is a polynomial of degree 2k in e, divided
       by zz^k), so for each to be accurate relative to its own size the
       error must be smaller by extra = ceil((len - 1) / 2) log2 |zz|
       bits, which also goes into the working precision. */
    {
        double ar, ai, cr, ci, az, sl, smax, target, r, extra;
        slong j, jmax = 10 * prec + 1000;
        int dec = 0;

        ar = arf_get_d(arb_midref(acb_realref(aa)), ARF_RND_NEAR);
        ai = arf_get_d(arb_midref(acb_imagref(aa)), ARF_RND_NEAR);
        cr = arf_get_d(arb_midref(acb_realref(aa + 1)), ARF_RND_NEAR);
        ci = arf_get_d(arb_midref(acb_imagref(aa + 1)), ARF_RND_NEAR);
        az = hypot(arf_get_d(arb_midref(acb_realref(zz)), ARF_RND_NEAR),
                   arf_get_d(arb_midref(acb_imagref(zz)), ARF_RND_NEAR));
        extra = (az > 2.0) ? ((len - 1 + 1) / 2) * log2(az) : 0.0;
        sl = smax = 0.0;
        n = -1;
        for (j = 0; j < jmax; j++)
        {
            /* (on the disk |e| <= R, where the bound is taken: near a
               terminating series, nu ~ 1/2, the terms on the disk) */
            r = log2((hypot(ar + j, ai) + BESSEL_ASYMP_JET_R)
                    * (hypot(cr + j, ci) + BESSEL_ASYMP_JET_R) / ((j + 1) * az));
            if (r < 0.0)
                dec = 1;
            else if (dec)
                break;
            sl += r;
            smax = FLINT_MAX(smax, sl);
            target = -(double) (prec + moreprec + 2 * len + 40) - extra
                + ((lsize > -HUGE_VAL) ? FLINT_MIN(lsize, smax) : -smax);
            if (sl < target)
            {
                n = j + 1;
                break;
            }
        }
        if (n < 0)
            goto cleanup;
        /* (the sum cancels by smax - log2 |U*|; unknown |U*|: smax) */
        if (lsize > -HUGE_VAL)
            prec += (slong) (smax - FLINT_MIN(lsize, smax) + extra) + 10;
        else
            prec += (slong) (smax + extra) + 10;
    }

    /* the bound on the disk: a +- r, b +- 2r; |t_n| = |(a)_n (c)_n w^n / n!| */
    acb_set(ab, aa);
    mag_set_d(rk, BESSEL_ASYMP_JET_R);
    mag_add(arb_radref(acb_realref(ab)), arb_radref(acb_realref(ab)), rk);
    mag_add(arb_radref(acb_imagref(ab)), arb_radref(acb_imagref(ab)), rk);
    mag_mul_2exp_si(rk, rk, 1);
    mag_add(arb_radref(acb_realref(bb)), arb_radref(acb_realref(bb)), rk);
    mag_add(arb_radref(acb_imagref(bb)), arb_radref(acb_imagref(bb)), rk);
    if (!_acb_hypgeom_u_asymp_error(err, ab, NULL, zz, n))
        goto cleanup;
    acb_sub(u, ab, bb, 64);
    acb_add_ui(u, u, 1, 64);       /* c on the disk */
    /* (as a product of magnitudes: in complex ball arithmetic the boxes
       grow by up to sqrt(2) a step, 2^(n/2) after n terms, the wrapping
       effect, which lost some 120 bits for K_nu(z) at nu ~ 1408 + 528 i,
       z ~ 10^15 (1 + 3i/8), len 2, 8192 bits) */
    {
        mag_t mw, mv;
        mag_init(mw); mag_init(mv);
        acb_get_mag(mw, w);
        mag_one(tn);
        for (k = 0; k < n && mag_is_finite(tn); k++)
        {
            acb_add_ui(t, ab, k, 64);
            acb_get_mag(mv, t);
            mag_mul(tn, tn, mv);
            acb_add_ui(t, u, k, 64);
            acb_get_mag(mv, t);
            mag_mul(tn, tn, mv);
            mag_mul(tn, tn, mw);
            mag_div_ui(tn, tn, k + 1);
        }
        mag_clear(mw); mag_clear(mv);
    }
    mag_mul(err, err, tn);
    if (!mag_is_finite(err))
        goto cleanup;

    /* the n terms */
    bessel_2f0_bs(P, T, Q, aa, aa + 1, winv, 0, n, len, prec);
    acb_inv(Q, Q, prec);
    _acb_vec_scalar_mul(res, T, len, Q, prec);

    /* the errors by Cauchy on |e| <= r */
    mag_one(rk);
    for (k = 0; k < len; k++)
    {
        mag_div(tn, err, rk);
        acb_add_error_mag(res + k, tn);
        mag_set_d(tn, BESSEL_ASYMP_JET_R);
        mag_mul_lower(rk, rk, tn);
    }

    ok = _acb_vec_is_finite(res, len);

cleanup:
    acb_clear(aa); acb_clear(aa + 1); acb_clear(aa + 2);
    acb_clear(w); acb_clear(winv); acb_clear(ab); acb_clear(bb); acb_clear(t); acb_clear(u); acb_clear(Q);
    mag_clear(err); mag_clear(tn); mag_clear(rk);
    _acb_vec_clear(P, len);
    _acb_vec_clear(T, len);
    return ok;
}

/* an estimate of log2 |U*(nu + 1/2, 2 nu + 1, 2 sz)| (sz = sign * z) for
   bessel_u_asymp_jet, from the functions at 64 bits, or -HUGE_VAL:
   U*(2z) = K_nu(z) (2z/pi)^(1/2) e^z, and U*(-2z) ~ I_nu(z) (2 pi z)^(1/2)
   e^(-z) where the other term of I (with e^(-z)) is negligible, Re z
   >> 0; a high estimate only gives fewer terms and a wider ball */
static double
bessel_u_lsize(const acb_t nu, const acb_t z, int sign)
{
    acb_t f;
    mag_t m;
    double zr, az, ls = -HUGE_VAL;

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    az = hypot(zr, arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    if (!(az > 0.0 && az < 1e300) || (sign < 0 && !(zr > 32.0)))
        return ls;
    /* (only where the terms grow first, |a c| ~ |nu|^2 > 2 |z|, by more
       than a few bits: else the default costs nothing more, and the
       functions at 64 bits cost some 10 percent of a jet at 128 bits) */
    {
        double an = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                          arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));
        if (!(an * an > 16.0 * az))
            return ls;
    }

    acb_init(f);
    mag_init(m);
    if (sign > 0)
        acb_hypgeom_bessel_k(f, nu, z, 64);
    else
        acb_hypgeom_bessel_i(f, nu, z, 64);
    if (acb_is_finite(f) && !acb_contains_zero(f))
    {
        acb_get_mag_lower(m, f);
        if (sign > 0)
            ls = mag_get_d_log2_approx(m) + 0.5 * log2(2.0 * az / 3.14159265358979)
                + zr * 1.4426950408889634 - 2.0;
        else
            ls = mag_get_d_log2_approx(m) + 0.5 * log2(2.0 * 3.14159265358979 * az)
                - zr * 1.4426950408889634 - 2.0;
    }
    acb_clear(f);
    mag_clear(m);
    return ls;
}

/* J, Y by the Hankel expansion with nu as a series (Y = -i C (A1 U1 - A2 U2)),
   K = (pi / (2z))^(1/2) e^(-z) U*(nu + 1/2, 2 nu + 1, 2z) (no factor
   depending on nu), and, from K_nu(z e^(-+pi i)) = e^(+-nu pi i) K_nu(z)
   +- pi i I_nu(z) (DLMF 10.34.2) with the sign of Im z (DLMF 10.40.5),
   I = (2 pi z)^(-1/2) (e^z U*(.., -2z) +- i e^(+-nu pi i) e^(-z) U*(.., 2z)),
   Re(z) > 0, exact data */
static int
bessel_asymp_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec)
{
    acb_ptr U1, U2, E;
    acb_t A1, A2, C, t, u;
    mag_t m;
    slong wp, k, ez, en, prec0;
    int ok = 0;

    if (!arb_is_positive(acb_realref(z)) || !acb_is_exact(nu) || !acb_is_exact(z))
        return 0;
    if (kind != ACB_HYPGEOM_KIND_BESSEL_J && kind != ACB_HYPGEOM_KIND_BESSEL_Y
            && kind != ACB_HYPGEOM_KIND_BESSEL_K && kind != ACB_HYPGEOM_KIND_BESSEL_I)
        return 0;

    U1 = _acb_vec_init(len);
    U2 = _acb_vec_init(len);
    E = _acb_vec_init(len);
    acb_init(A1); acb_init(A2); acb_init(C); acb_init(t); acb_init(u);
    mag_init(m);

    prec0 = prec;
    prec += len + 10;

    if (kind == ACB_HYPGEOM_KIND_BESSEL_K)
    {
        /* (for large orders the terms grow first, and U* is about the
           largest: K_nu(1.05 nu), nu = 5632.25, len 2, at 4096 bits was
           refused, 0.18 s by the DFT) */
        double ls = bessel_u_lsize(nu, z, 1);
        acb_mul_2exp_si(t, z, 1);
        if (!bessel_u_asymp_jet(res, nu, t, len, prec, ls))
            goto cleanup;
        /* (pi / (2z))^(1/2) e^(-z) */
        acb_const_pi(C, prec);
        acb_div(C, C, t, prec);
        acb_sqrt(C, C, prec);
        acb_neg(u, z);
        acb_exp(u, u, prec);
        acb_mul(C, C, u, prec);
        _acb_vec_scalar_mul(res, res, len, C, prec);
        if (acb_is_real(nu) && acb_is_real(z))
            for (k = 0; k < len; k++)
                arb_zero(acb_imagref(res + k));
        ok = _acb_vec_is_finite(res, len);
        goto cleanup;
    }

    if (kind == ACB_HYPGEOM_KIND_BESSEL_I)
    {
        int up = arb_is_nonnegative(acb_imagref(z));   /* m = -1, else m = 1 */

        /* U1 = U*(.., -2z), U2 = U*(.., 2z) */
        acb_mul_2exp_si(t, z, 1);
        if (!bessel_u_asymp_jet(U2, nu, t, len, prec, bessel_u_lsize(nu, z, 1)))
            goto cleanup;
        acb_neg(t, t);
        if (!bessel_u_asymp_jet(U1, nu, t, len, prec, bessel_u_lsize(nu, z, -1)))
            goto cleanup;

        /* +- i e^(+-nu pi i) e^(-2z) as a series: the constant c and the
           ratio +- pi i per order */
        acb_get_mag(m, nu);
        en = (mag_cmp_2exp_si(m, 0) > 0) ? MAG_EXP(m) : 0;
        acb_get_mag(m, z);
        ez = (mag_cmp_2exp_si(m, 0) > 0) ? MAG_EXP(m) : 0;
        if (en > 16 * prec + 4096 || ez > 16 * prec + 4096)
            goto cleanup;
        acb_const_pi(u, prec + en + 16);
        acb_mul(t, nu, u, prec + en + 16);
        acb_mul_onei(t, t);
        if (!up)
            acb_neg(t, t);                  /* +- nu pi i */
        acb_mul_2exp_si(A1, z, 1);
        /* (to prec bits after the point, for the exponential) */
        acb_sub(t, t, A1, prec + FLINT_MAX(en, ez) + 16);    /* +- nu pi i - 2z */
        acb_exp(E, t, prec);
        acb_mul_onei(E, E);
        if (!up)
            acb_neg(E, E);
        acb_const_pi(u, prec);
        acb_mul_onei(u, u);
        if (!up)
            acb_neg(u, u);
        for (k = 1; k < len; k++)
        {
            acb_mul(E + k, E + k - 1, u, prec);
            acb_div_ui(E + k, E + k, k, prec);
        }
        _acb_poly_mullow(res, E, len, U2, len, len, prec);
        _acb_vec_add(res, res, U1, len, prec);

        /* (2 pi z)^(-1/2) e^z */
        acb_const_pi(C, prec);
        acb_mul_2exp_si(C, C, 1);
        acb_mul(C, C, z, prec);
        acb_rsqrt(C, C, prec);
        acb_exp(u, z, prec);
        acb_mul(C, C, u, prec);
        _acb_vec_scalar_mul(res, res, len, C, prec);
        if (acb_is_real(nu) && acb_is_real(z))
            for (k = 0; k < len; k++)
                arb_zero(acb_imagref(res + k));
        ok = _acb_vec_is_finite(res, len);
        goto cleanup;
    }

    /* A1, A2 = exp(+-i(z - (2 nu + 1) pi / 4)), with the bits of |z|, |nu| */
    acb_get_mag(m, z);
    ez = (mag_cmp_2exp_si(m, 0) > 0) ? MAG_EXP(m) : 0;
    acb_get_mag(m, nu);
    en = (mag_cmp_2exp_si(m, 0) > 0) ? MAG_EXP(m) : 0;
    if (ez > 16 * prec + 4096 || en > 16 * prec + 4096)
        goto cleanup;
    wp = prec + 16 + ez + en;
    acb_mul_2exp_si(t, nu, 1);
    acb_add_ui(t, t, 1, wp);
    acb_mul_2exp_si(t, t, -2);
    acb_neg(t, t);
    acb_const_pi(u, wp);
    acb_mul(t, t, u, wp);
    acb_add(t, t, z, wp);
    acb_mul_onei(t, t);
    acb_exp_invexp(A1, A2, t, prec);
    acb_const_pi(C, prec);
    acb_mul_2exp_si(C, C, 1);
    acb_mul(C, C, z, prec);
    acb_rsqrt(C, C, prec);

    /* U1 = U*(.., -2iz), U2 = U*(.., 2iz) */
    acb_mul_onei(t, z);
    acb_mul_2exp_si(t, t, 1);
    if (!bessel_u_asymp_jet(U2, nu, t, len, prec, -HUGE_VAL))
        goto cleanup;
    acb_neg(t, t);
    if (!bessel_u_asymp_jet(U1, nu, t, len, prec, -HUGE_VAL))
        goto cleanup;

    /* A1 exp(-i pi e / 2) U1 + A2 exp(i pi e / 2) U2 */
    acb_const_pi(t, prec);
    acb_mul_2exp_si(t, t, -1);
    acb_div_onei(t, t);                 /* -i pi / 2 */
    acb_set(E, A1);
    for (k = 1; k < len; k++)
    {
        acb_mul(E + k, E + k - 1, t, prec);
        acb_div_ui(E + k, E + k, k, prec);
    }
    _acb_poly_mullow(res, E, len, U1, len, len, prec);
    acb_neg(t, t);
    acb_set(E, A2);
    for (k = 1; k < len; k++)
    {
        acb_mul(E + k, E + k - 1, t, prec);
        acb_div_ui(E + k, E + k, k, prec);
    }
    _acb_poly_mullow(U1, E, len, U2, len, len, prec);
    if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
        _acb_vec_add(res, res, U1, len, prec);
    else
    {
        /* Y = -i C (A1 U1 - A2 U2) */
        _acb_vec_sub(res, res, U1, len, prec);
        acb_div_onei(C, C);
    }
    _acb_vec_scalar_mul(res, res, len, C, prec);

    if (acb_is_real(nu) && acb_is_real(z))
        for (k = 0; k < len; k++)
            arb_zero(acb_imagref(res + k));

    ok = _acb_vec_is_finite(res, len);

cleanup:
    if (ok)
        _acb_vec_set_round(res, res, len, prec0);
    _acb_vec_clear(U1, len);
    _acb_vec_clear(U2, len);
    _acb_vec_clear(E, len);
    acb_clear(A1); acb_clear(A2); acb_clear(C); acb_clear(t); acb_clear(u);
    mag_clear(m);
    return ok;
}

/* Whether the bit-burst algorithm pays for the jets (see bessel_jet_nu):
   |z| >= |nu| / 4 and |z| >= (prec / 2) min(1, (30000 / prec)^0.6) */
static int
bessel_bb_jet_pays(const acb_t nu, const acb_t z, slong prec)
{
    double az, an;
    az = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    an = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));
    return az >= 0.25 * an
        && az >= 0.5 * prec * fmin(1.0, pow(30000.0 / prec, 0.6));
}

/* An estimate of the bits lost to cancellation in the series
   0F1~(nu + 1; -+z^2/4) for J (-) and I (+): (|z| - |Im z|) / log 2 for J
   and (|z| - |Re z|) / log 2 for I for small orders; for a real order and
   J of a real argument (or I of an imaginary one) the ratio of the sum of
   the absolute values of the terms to the sum, I_nu(x) / |J_nu(x)| with
   x = |z| up to the factors outside, about
   nu (eta_I(t) - eta_J(t)) / log 2, t = x / nu, by the Debye forms
   eta_I(t) = sqrt(1 + t^2) + log(t / (1 + sqrt(1 + t^2))) and, for t < 1,
   eta_J(t) = sqrt(1 - t^2) + log(t / (1 + sqrt(1 - t^2))) (for t >= 1, J
   oscillates with amplitude about 1: eta_J = 0); small when nu is large
   against |z| (no cancellation: the terms decrease from the first). */
static double
bessel_0f1_loss(int kind, const acb_t nu, const acb_t z)
{
    double zr, zi, nr, ni, az, loss, other, t, eI, eJ;
    int J = (kind == ACB_HYPGEOM_KIND_BESSEL_J);

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    az = hypot(zr, zi);
    loss = (az - (J ? fabs(zi) : fabs(zr))) * 1.4426950408889634;

    if (nr >= 1.0 && fabs(ni) <= 1e-3 * nr && az > 0.0
        && (J ? fabs(zi) : fabs(zr)) <= 1e-3 * az)
    {
        t = az / nr;
        if (t < 0.5)
        {
            /* (eI - eJ without the cancellation of the two logarithms,
               about t^2 for small t: nu ~ 2^100, z ~ 2^60) */
            double a = sqrt(1.0 - t * t), b = sqrt(1.0 + t * t);
            other = 2.0 * t * t / (a + b) + log1p(-2.0 * t * t / ((a + b) * (1.0 + b)));
        }
        else
        {
            eI = sqrt(1.0 + t * t) + log(t / (1.0 + sqrt(1.0 + t * t)));
            eJ = (t < 1.0) ? sqrt(1.0 - t * t) + log(t / (1.0 + sqrt(1.0 - t * t))) : 0.0;
            other = eI - eJ;
        }
        other = nr * other * 1.4426950408889634 + 0.5 * log(nr + 2.0) + 4.0;
        if (other < loss)
            loss = FLINT_MAX(other, 0.0);
    }
    return loss;
}

/* (the jet by the integration with the pieces without a series by the
   quadrature in series arithmetic at once, before the 0F1 series and the
   other methods: for J and Y at low precision, where the quadrature in
   dfloat costs little, and for K at moderate precision.  Measured on
   the grid nu in {10.25, 1000.25, 1000.25 + 300i}, z / |nu| in {0.5,
   1.2, 10} (0.97 + 0.05i), len 2-8, geomeans of jet / value: J at 128
   bits 4.9 -> 3.6 (len 2), 17 -> 10.7 (len 8), Y 6.3 -> 4.4 and 30 ->
   9 (J_1000.25(1.2 nu) 13 -> 5.5, Y_1000.25(0.5 nu) 7.5 -> 2.8); at 192
   bits J, Y 10-20 percent (len 8: Y 22 -> 11); from 256 bits J worse
   for len 2, at 1024 bits twice the cost; K 5-10 percent worse at 64
   and 128 bits, from 192 bits better (429 bits: 6.0 -> 5.2, len 8 22
   -> 15; 1024 bits len 8 19 -> 15, len 2 the same, some cells 1.6 times
   slower); I the same throughout.  Not for K at an integer order from
   384 bits, where the 0F1 jet by the limit costs less: K_n for n in {0,
   ..., 5} at z = 300 and n in {16, ..., 1000} at z / n in {0.1, ..., 10},
   len 2-8, geomean 0.92 at 384 and 429 bits, 0.89 at 700, 0.79 at 1024
   bits, K_1(300) at 1086 bits len 3 14 -> 3.3 ms (the recurrence for
   K_600(300) starts there); at 192 bits 1.03, K_1000(100) len 8 3.9
   times slower) */
static int
bessel_jet_quad_first(int kind, const acb_t nu, slong prec)
{
    if (kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_Y)
        return prec <= 200;
    if (kind == ACB_HYPGEOM_KIND_BESSEL_K)
        return prec >= 192 && prec <= 1200 && (prec < 384 || !acb_is_int(nu));
    return 0;
}

/* whether the expansion is worth a last try for the jet: where it
   converges by the estimate for J, or where the values take it */
static int
bessel_jet_asymp_last(int kind, const acb_t m, const acb_t mz, slong prec)
{
    double cf, ci;
    int af = 0;

    if (_acb_hypgeom_bessel_asymp_converges(m, mz, prec))
        return 1;
    return _acb_hypgeom_bessel_costs(&cf, &af, &ci, kind, m, mz, prec) && af;
}

/* (the reflection for the jets of J and I also at a real negative
   non-integer order, see bessel_jet_nu: below the turning point for
   |nu| >= 64, where the direct methods cost much more, near the integers
   and elsewhere: len 3 at 128 bits, J_nu(n/2), nu = -n - f, n = 10^4, f =
   2^-100 to 2^-200, 104 to 176 ms against 1.0 to 2.2 ms (the DFT), I
   for n = 1000, 7 to 11 against 1.3 to 3.4 ms, J for n = 100 1.6
   against 0.8 ms; at and above the turning point 2 to 3 times slower) */
static int
bessel_jet_reflect_noninteger(const acb_t m, const acb_t z)
{
    double x, az;
    x = fabs(arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR));
    az = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    return acb_is_exact(m) && x >= 64.0 && x < 1e300 && az <= 0.75 * x;
}

/* (Y of real order nu and argument 0 < z < 2 nu, where the jet by the
   integration needs the quadrature for a piece without a series (in
   series arithmetic, up to 1200 bits): before the 0F1 series, whose
   J_-nu cancels by about z / log 2 bits.  Where that exceeds 4 prec, the
   quadrature costs less, measured from 128 to 1024 bits, len 2:
   Y_6400.5(0.82 nu) at 429 bits 5.9 against 60 ms, Y_2000.5(1.2 nu) 5.4
   against 11 ms, Y_6400.5(1.2 nu) at 1024 bits 17 against 70 ms; near
   the turning point, since the long panels of the pair of saddles are
   halved (sd_integrate.c), Y_10000.5(0.95 nu) at 429 bits 6.2 against
   119 ms, at 1024 bits 23 against 59 ms; and more where it is less
   (Y_400.5(1.2 nu) at 1024 bits, 3.4 prec: 20 against 4 ms) and for K) */
static int
bessel_y_quad_first(int kind, const acb_t nu, const acb_t z, slong prec)
{
    double nr, ni, zr, zi, az;

    if (kind != ACB_HYPGEOM_KIND_BESSEL_Y || prec > 1200)
        return 0;
    nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    az = hypot(zr, zi);
    /* (also complex data, the cancellation of J_-nu (|z| - |Im z|) / log 2
       bits: Y_nu(3300), nu = 3000.5 + 30i, len 3, at 256 bits 95 against
       11 ms) */
    if (!(nr > 0.0 && fabs(ni) <= nr && zr > 0.0 && az < 2.0 * hypot(nr, ni)))
        return 0;
    return 1.4426950408889634 * (az - fabs(zi)) > 4.0 * (double) prec;
}

/* The same, evaluated: the largest term of 0F1(nu + 1; -+z^2/4) (in
   doubles, from the ratios of its terms) against the sum, whose size is
   that of F (J or I at 64 bits) times |Gamma(nu + 1) / (z/2)^nu|; for
   complex orders, where the estimates above are not validated: J at nu ~
   1408.25 + 528i, z ~ 0.81 nu cancels by some 2350 bits, against 1144
   by (|z| - |Im z|) / log 2 (at 8192 bits the jet then fell 1200 bits
   short, and the DFT took 1.3 s).  Returns fallback where F is not
   bounded away from 0 at 64 bits. */
static double
bessel_0f1_loss_eval(int kind, const acb_t nu, const acb_t z, double fallback)
{
    acb_t f, g, l;
    double lF, w, lt, lmax, nr, ni, an;
    slong k, kmax;
    mag_t m;

    acb_init(f); acb_init(g); acb_init(l);
    mag_init(m);

    if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
        acb_hypgeom_bessel_j(f, nu, z, 64);
    else
        acb_hypgeom_bessel_i(f, nu, z, 64);

    lF = -HUGE_VAL;
    if (acb_is_finite(f) && !acb_contains_zero(f))
    {
        /* log |0F1| = log |F| + Re lgamma(nu + 1) - Re(nu log(z/2)), in
           ball arithmetic with the bits of the sizes of these, which are
           large for large |nu| (log |F| to absolute accuracy from its
           relative accuracy) */
        slong xp = 64 + _acb_hypgeom_exp_bits(nu, z);
        acb_log(f, f, xp);
        acb_add_ui(g, nu, 1, xp);
        acb_lgamma(g, g, xp);
        acb_add(f, f, g, xp);
        acb_mul_2exp_si(l, z, -1);
        acb_log(l, l, xp);
        acb_mul(l, l, nu, xp);
        acb_sub(f, f, l, xp);
        if (arb_is_finite(acb_realref(f)) && mag_cmp_2exp_si(arb_radref(acb_realref(f)), 4) < 0)
            lF = arf_get_d(arb_midref(acb_realref(f)), ARF_RND_NEAR);
    }

    acb_clear(f); acb_clear(g); acb_clear(l);
    mag_clear(m);

    if (!(lF > -1e300 && lF < 1e300))
        return fallback;

    /* the largest term |w|^k / (k! |nu + 1|_k), from the ratios up to
       beyond -Re nu (not for very large negative orders: Y and K of order
       2^40 (11/8 + 3i/8) at z ~ 1 through J and I at -nu; up to some 10^7
       steps in doubles, a few milliseconds: Y, K of order ~ 1.44 10^6 at
       z ~ nu / 20 through J, I at -nu, where the fallback, about |z| /
       log 2 bits for J, is far too many) */
    nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    if (nr < -1e7)
        return fallback;
    an = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    w = 0.25 * an * an;
    lmax = 0.0;
    kmax = (slong) fmin(1e8, 4.0 * an + 2.0 * hypot(nr, ni) + 100.0);
    /* (the squares of the ratios multiplied in doubles, with the exponent
       kept apart, and the logarithm only at the local maxima, where a
       ratio below 1 follows one above: with a logarithm per step, Y and K
       of order 2^20 (11 + 3i) / 8 at z ~ 2^-40 nu took 3 ms here) */
    {
        double P = 1.0, w2 = w * w, q, qprev = 0.0, dmin;
        slong E = 0;
        int ex;

        /* (a lower bound for |nu + j| over the integers j: once k dmin
           >= w, the ratios w / (j |nu + j|) stay below 1 for j >= k) */
        dmin = fmax(fabs(ni), (fabs(nr) < 1e15) ? fabs(nr - floor(nr + 0.5)) : 0.0);

        for (k = 1; k <= kmax; k++)
        {
            double d2 = (nr + k) * (nr + k) + ni * ni;
            q = w2 / ((double) k * (double) k * fmax(d2, 1e-300));
            if (q < 1.0 && qprev >= 1.0)
            {
                /* the local maximum at k - 1 */
                lt = 0.5 * (log(P) + E * 0.6931471805599453);
                if (lt > lmax)
                    lmax = lt;
            }
            P *= q;
            if (P > 1e200 || P < 1e-200)
            {
                P = frexp(P, &ex);
                E += ex;
            }
            qprev = q;
            /* (beyond -Re nu the ratios decrease: past the largest term) */
            if (q < 1.0 && (k >= -nr || k * dmin >= w))
                break;
        }
        if (k > kmax && qprev >= 1.0)
        {
            lt = 0.5 * (log(P) + E * 0.6931471805599453);
            if (lt > lmax)
                lmax = lt;
        }
    }

    return fmax((lmax - lF) * 1.4426950408889634, 0.0) + 4.0;
}

/*
    J and I by the series: F = (z/2)^nu 0F1~(nu + 1; -+z^2/4), with the
    order as a series (acb_hypgeom_pfq_series_direct, with its bound for
    the tail), (z/2)^(nu_0 + e) = (z/2)^nu_0 exp(e log(z/2)).  The working
    precision has the cancellation of the series on top: about
    (|z| - |Im z|) / log 2 bits for J, (|z| - |Re z|) / log 2 for I.
    Returns 0 where that exceeds 4 prec.  G, if not NULL, is the jet of
    1/Gamma(nu + 1 + e) to len terms (nu + 1 not a pole), which the sum
    then takes in place of its own.
*/
static int
_bessel_ji_0f1_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z, acb_srcptr G0, slong len, slong prec)
{
    acb_poly_struct b[2];
    acb_poly_t w, F;
    acb_ptr E;
    acb_t t, u;
    double loss;
    slong wp, k;
    int ok = 0, pass, rs = 0;
    acb_ptr Gloc = NULL;

    if (kind != ACB_HYPGEOM_KIND_BESSEL_J && kind != ACB_HYPGEOM_KIND_BESSEL_I)
        return 0;
    if (!acb_is_finite(nu) || !acb_is_finite(z) || acb_contains_zero(z))
        return 0;

    /* (up to 32 prec bits of cancellation for data of few bits, where
       the series is summed by binary splitting, as for the values:
       J_786432(786478) at 10^5 bits cancels by about 6 prec, and the jet
       took over 10 minutes by the DFT, 41 s this way; Y_6400.5(5248.1),
       len 2, at 429 bits, where the integration jet falls short, J at
       -nu cancels by 16.2 prec: 0.15 s by the DFT, 0.05 s this way) */
    loss = bessel_0f1_loss(kind, nu, z);
    /* (complex or negative orders, at precision where the evaluation at 64
       bits costs little) */
    if (prec >= 512 && (arf_sgn(arb_midref(acb_realref(nu))) < 0
            || arf_cmpabs(arb_midref(acb_imagref(nu)), arb_midref(acb_realref(nu))) > 0
            || 1000.0 * fabs(arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR))
                > fabs(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR))))
        loss = bessel_0f1_loss_eval(kind, nu, z, loss);
    if (!(loss <= ((acb_bits(nu) <= 64 && acb_bits(z) <= 64) ? 32.0 : 4.0) * (double) prec))
        return 0;
    wp = prec + (slong) loss + 2 * len + 20;
    /* (and the bits of the size of the exponents nu log(z/2) of the power
       and nu log nu of 1/Gamma(nu + 1 + e), which are needed to wp bits
       after the point: J_nu(1.1), nu ~ 1.5 10^12, len 3, fell 15 bits
       short at 128 to 8192 bits) */
    {
        double an = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                          arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));
        double az = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
                          arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
        double x = an * (fabs(log(fmax(az, 1e-300) * 0.5)) + log(an + 1.0) + 4.0);
        if (x > 1.0 && x < 1e300)
            wp += (slong) log2(x);
    }

    acb_poly_init(b); acb_poly_init(b + 1); acb_poly_init(w); acb_poly_init(F);
    E = _acb_vec_init(len);
    acb_init(t); acb_init(u);

    /* 1/Gamma(nu + 1 + e) at the precision without the cancellation of
       the sum, which concerns only the sum (unless nu + 1 is at a pole:
       there the regularized sum), where that is large: J_nu(1.5 nu), nu =
       3 2^18, len 2, at 170000 bits, 1/Gamma at 1.5 10^6 bits took most
       of 260 s, now 5.3 s (the value 5.4 s) */
    if (G0 == NULL && loss > 0.25 * prec && acb_is_exact(nu) && (arf_sgn(arb_midref(acb_realref(nu))) >= 0
            || !arb_is_zero(acb_imagref(nu))))
    {
        acb_struct bb[2];
        Gloc = _acb_vec_init(len);
        acb_init(bb); acb_init(bb + 1);
        acb_add_ui(bb, nu, 1, ARF_PREC_EXACT);
        acb_one(bb + 1);
        _acb_poly_rgamma_series(Gloc, bb, 2, len, wp - (slong) loss + 10 * len);
        acb_clear(bb); acb_clear(bb + 1);
        G0 = Gloc;
    }

    /* b = (nu + 1 + e, 1) (the second for the k! of pFq), w = -+z^2/4 */
    acb_poly_one(b + 1);
    acb_add_ui(t, nu, 1, wp);
    acb_poly_set_coeff_acb(b, 0, t);
    acb_poly_set_coeff_si(b, 1, 1);
    acb_sqr(t, z, wp);
    acb_mul_2exp_si(t, t, -2);
    if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
        acb_neg(t, t);
    acb_poly_set_acb(w, t);

    /* (z of many bits and short nu: rectangular splitting with exact
       short block numerators, 3-6 times faster from 4000 bits; J_101.25(120
       (1 + pi 2^-10)) at 10^5 bits, len 3: 1.7 -> 0.3 s; and where the
       regularized direct sum fails, for orders far left of the origin,
       Re(nu + 1) << 0, as for Y and K of order nu ~ 2^20 (11/8 + 3i/8)
       at z ~ 1.6 through J and I at -nu, whose tail bound needs k beyond
       -Re nu: the bound of the rectangular splitting holds for any exact
       nu) */
    rs = prec >= 1000 && acb_bits(z) > 256 && acb_bits(nu) <= FLINT_MAX(64, prec / 8);
    for (pass = 0; pass < 2; pass++)
    {
        if (pass == 1)
        {
            if (rs || !acb_is_exact(nu)
                || (F->length > 0 && _acb_vec_is_finite(F->coeffs, F->length)))
                break;
            rs = 1;
        }

        acb_poly_zero(F);
        if (rs)
        {
            acb_ptr bb = _acb_vec_init(4), G = _acb_vec_init(len);
            acb_add_ui(bb, nu, 1, ARF_PREC_EXACT);
            acb_one(bb + 1);
            acb_one(bb + 2);
            if (_acb_hypgeom_pfq_jet_rs(E, NULL, NULL, 0, bb, bb + 2, 2, t, len, wp))
            {
                acb_set(bb + 2, bb);
                acb_one(bb + 3);
                if (G0 != NULL)
                    _acb_vec_set(G, G0, len);
                else
                    _acb_poly_rgamma_series(G, bb + 2, 2, len, wp);
                acb_poly_fit_length(F, len);
                _acb_poly_mullow(F->coeffs, E, len, G, len, len, wp);
                _acb_poly_set_length(F, len);
                _acb_poly_normalise(F);
            }
            _acb_vec_clear(bb, 4);
            _acb_vec_clear(G, len);
        }
        if (acb_poly_is_zero(F))
        {
            if (pass == 1)
            {
                /* (neither: not finite) */
                acb_poly_fit_length(F, 1);
                acb_indeterminate(F->coeffs);
                _acb_poly_set_length(F, 1);
            }
            else if (G0 != NULL)
            {
                acb_poly_t U;
                acb_poly_init(U);
                acb_hypgeom_pfq_series_direct(U, NULL, 0, b, 2, w, 0, -1, len, wp);
                acb_poly_fit_length(F, len);
                acb_poly_fit_length(U, len);
                _acb_vec_zero(U->coeffs + U->length, len - U->length);
                _acb_poly_mullow(F->coeffs, U->coeffs, len, G0, len, len, wp);
                _acb_poly_set_length(F, len);
                _acb_poly_normalise(F);
                acb_poly_clear(U);
            }
            else
                acb_hypgeom_pfq_series_direct(F, NULL, 0, b, 2, w, 1, -1, len, wp);
        }
    }

    /* (z/2)^nu_0 exp(e log(z/2)) */
    acb_mul_2exp_si(t, z, -1);
    acb_pow(E, t, nu, wp);
    acb_log(u, t, wp);
    for (k = 1; k < len; k++)
    {
        acb_mul(E + k, E + k - 1, u, wp);
        acb_div_ui(E + k, E + k, k, wp);
    }

    acb_poly_fit_length(F, len);
    for (k = F->length; k < len; k++)
        acb_zero(F->coeffs + k);
    _acb_poly_mullow(res, E, len, F->coeffs, len, len, wp);

    if (acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
        for (k = 0; k < len; k++)
            arb_zero(acb_imagref(res + k));
    for (k = 0; k < len; k++)
        acb_set_round(res + k, res + k, prec);

    ok = _acb_vec_is_finite(res, len);

    acb_poly_clear(b); acb_poly_clear(b + 1); acb_poly_clear(w); acb_poly_clear(F);
    _acb_vec_clear(E, len);
    acb_clear(t); acb_clear(u);
    if (Gloc != NULL)
        _acb_vec_clear(Gloc, len);
    return ok;
}

static int
bessel_ji_0f1_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec)
{
    return _bessel_ji_0f1_jet(res, kind, nu, z, NULL, len, prec);
}

/*
    Y and K from J and I with the order as a series:
    Y_nu = (J_nu cos(nu pi) - J_(-nu)) / sin(nu pi),
    K_nu = (pi / 2) (I_(-nu) - I_nu) / sin(nu pi),
    the jets of F_(-nu_0 - e) from those at -nu_0 with (-1)^k.  At an
    integer nu_0, sin((nu_0 + e) pi) = (-1)^nu_0 sin(e pi) vanishes at
    e = 0, as does the numerator: one more coefficient of both, and the
    quotient of the shifted series.  For K, the precision has the
    cancellation 2 |Re z| / log 2 on top.
*/
/* The cancellation of K = (pi / 2) (I_(-nu) - I_nu) / sin(nu pi): about
   2 |Re z| / log 2 bits for |z| >~ |nu| (the default), evaluated at 64
   bits for large orders, where it is far less: K_nu(z), nu ~ 1.44 10^6,
   z ~ nu / 20, none against 2 10^5 bits by the default. */
static double
bessel_k_0f1_cancel(const acb_t nu, const acb_t z, slong prec)
{
    double zr = fabs(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR)), c = 2.8853900817779268 * zr;
    double an = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                      arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));

    /* (also from |nu| >= 1000 where the default exceeds 4 prec, the limit
       of the caller: K_nu(1.05 nu), nu = 5632.25 + 1536i, len 3, at 4096
       bits, 17000 bits by the default against some 5300, went to the DFT;
       then with I_nu too, of the size of I_(-nu) there) */
    if (prec >= 1024 && c > 64.0 && ((an >= 1e4 && an > 4.0 * zr) || (an >= 1000.0 && c > 4.0 * prec)))
    {
        acb_t a, k, t;
        mag_t ma, mk;
        acb_init(a); acb_init(k); acb_init(t);
        mag_init(ma); mag_init(mk);
        acb_hypgeom_bessel_i(a, nu, z, 64);
        acb_get_mag(mk, a);
        acb_neg(t, nu);
        acb_hypgeom_bessel_i(a, t, z, 64);
        acb_hypgeom_bessel_k(k, nu, z, 64);
        acb_sin_pi(t, nu, 64);
        acb_mul(k, k, t, 64);
        acb_get_mag(ma, a);
        mag_max(ma, ma, mk);
        acb_get_mag_lower(mk, k);
        if (mag_is_finite(ma) && !mag_is_zero(mk))
        {
            double d = mag_get_d_log2_approx(ma) - mag_get_d_log2_approx(mk);
            if (d < c)
                c = fmax(d, 0.0) + 8.0;
        }
        acb_clear(a); acb_clear(k); acb_clear(t);
        mag_clear(ma); mag_clear(mk);
    }
    return c;
}

static int
bessel_yk_0f1_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec)
{
    acb_ptr A, B, S, C;
    acb_t t, mnu;
    slong L, k, wp;
    int ok = 0, integer, kj;

    if (kind != ACB_HYPGEOM_KIND_BESSEL_Y && kind != ACB_HYPGEOM_KIND_BESSEL_K)
        return 0;
    kj = (kind == ACB_HYPGEOM_KIND_BESSEL_Y) ? ACB_HYPGEOM_KIND_BESSEL_J : ACB_HYPGEOM_KIND_BESSEL_I;
    integer = acb_is_int(nu);
    L = len + integer;
    wp = prec + 2 * len + 20;
    /* (and the bits of nu pi, the argument of sin and cos: Y of order nu ~
       2^40 (11/8 + 3i/8) at z ~ 1.2 fell 17 bits short at 33220 bits) */
    {
        double an = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                          arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));
        if (an > 1.0 && an < 1e300)
            wp += (slong) log2(an * 3.2);
    }
    /* (near an integer order n, at a distance d: the divisions by the
       series sin(pi (nu + e)) and pi (nu - e), whose constant terms are
       about pi d, lose about log2(1/d) bits per coefficient, and the
       numerators cancel as much: K_(2^-40 + e)(3), len 3, at 4096 bits
       fell short and went to the DFT, 125 ms against 1.3 ms at the order
       0) */
    if (!integer)
    {
        double nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
        double ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
        double d = hypot(nr - floor(nr + 0.5), ni);

        if (d < 0.25)
        {
            double e = (L + 1) * log2(0.25 / fmax(d, 1e-300)) + 10.0;
            if (!(e <= 4.0 * (double) prec))
                return 0;
            wp += (slong) e;
        }
    }
    /* (for K, the cancellation between I_(-+nu) ~ e^|Re z| and
       K ~ e^(-Re z): about 2 |Re z| / log 2 bits) */
    if (kind == ACB_HYPGEOM_KIND_BESSEL_K)
    {
        double c = bessel_k_0f1_cancel(nu, z, prec);
        if (!(c <= 4.0 * (double) prec))
            return 0;
        wp += (slong) c;
    }

    A = _acb_vec_init(L);
    B = _acb_vec_init(L);
    S = _acb_vec_init(L);
    C = _acb_vec_init(L);
    acb_init(t);
    acb_init(mnu);

    acb_neg(mnu, nu);

    /* At a noninteger order, the jets of 1/Gamma(1 + nu + e) and of
       1/Gamma(1 - nu + e) (for the series at -nu) from one by the
       reflection 1/Gamma(1 - x) = Gamma(1 + x) sin(pi x) / (pi x),
       x = nu - e: the second Gamma series costs as much as the first
       (at 10^5 bits, length 3, 0.16 to 0.27 s each, by the trigamma
       function, against 0.2 ms for the value; Y_22.25(22.25 / 16) 0.51
       -> 0.29 s) */
    if (!acb_contains_int(nu) && L >= 2)
    {
        acb_ptr Gp = _acb_vec_init(2 * L), Gm = Gp + L, U, V;
        slong gwp = wp + 20;

        U = _acb_vec_init(2 * L);
        V = U + L;
        {
            double an = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                              arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));
            if (an > 1.0 && an < 1e300)
                gwp += (slong) log2(an * (log(an) + 4.0));
        }

        /* Gp = 1/Gamma(1 + nu + e) */
        acb_add_ui(U, nu, 1, gwp);
        acb_one(U + 1);
        _acb_poly_rgamma_series(Gp, U, 2, L, gwp);

        /* Gamma(1 + nu - e) = 1 / Gp(-e) */
        for (k = 0; k < L; k++)
            if (k % 2) acb_neg(U + k, Gp + k); else acb_set(U + k, Gp + k);
        _acb_poly_inv_series(V, U, L, L, gwp);

        /* sin(pi (nu - e)) / (pi (nu - e)) */
        acb_sin_cos_pi(S, C, nu, gwp);
        acb_const_pi(t, gwp);
        for (k = 1; k < L; k++)
        {
            /* d/de: S' = -pi C, C' = pi S */
            acb_mul(S + k, C + k - 1, t, gwp);
            acb_neg(S + k, S + k);
            acb_div_ui(S + k, S + k, k, gwp);
            acb_mul(C + k, S + k - 1, t, gwp);
            acb_div_ui(C + k, C + k, k, gwp);
        }
        _acb_poly_mullow(Gm, V, L, S, L, L, gwp);
        acb_mul(U, nu, t, gwp);
        acb_neg(U + 1, t);
        _acb_vec_zero(U + 2, L - 2);
        _acb_poly_div_series(V, Gm, L, U, 2, L, gwp);
        _acb_vec_set(Gm, V, L);

        ok = _acb_vec_is_finite(Gp, 2 * L)
            && _bessel_ji_0f1_jet(A, kj, nu, z, Gp, L, wp)
            && _bessel_ji_0f1_jet(B, kj, mnu, z, Gm, L, wp);

        _acb_vec_clear(Gp, 2 * L);
        _acb_vec_clear(U, 2 * L);
        if (!ok)
            goto cleanup;
        ok = 0;
    }
    else if (!bessel_ji_0f1_jet(A, kj, nu, z, L, wp) || !bessel_ji_0f1_jet(B, kj, mnu, z, L, wp))
        goto cleanup;
    for (k = 1; k < L; k += 2)
        acb_neg(B + k, B + k);

    /* S = sin((nu + e) pi), C = cos((nu + e) pi) */
    acb_sin_cos_pi(S, C, nu, wp);
    if (integer)
        acb_zero(S);
    acb_const_pi(t, wp);
    for (k = 1; k < L; k++)
    {
        /* d/de: S' = pi C, C' = -pi S */
        acb_mul(S + k, C + k - 1, t, wp);
        acb_div_ui(S + k, S + k, k, wp);
        acb_mul(C + k, S + k - 1, t, wp);
        acb_neg(C + k, C + k);
        acb_div_ui(C + k, C + k, k, wp);
    }

    if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
    {
        acb_ptr T = _acb_vec_init(L);
        _acb_poly_mullow(T, A, L, C, L, L, wp);
        _acb_vec_sub(A, T, B, L, wp);
        _acb_vec_clear(T, L);
    }
    else
    {
        _acb_vec_sub(A, B, A, L, wp);
        acb_const_pi(t, wp);
        acb_mul_2exp_si(t, t, -1);
        _acb_vec_scalar_mul(A, A, L, t, wp);
    }

    /* (the numerator vanishes at e = 0 for an integer order) */
    if (integer && !acb_contains_zero(A))
        goto cleanup;
    _acb_poly_div_series(res, A + integer, len, S + integer, len, len, wp);

    if (acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
        for (k = 0; k < len; k++)
            arb_zero(acb_imagref(res + k));
    for (k = 0; k < len; k++)
        acb_set_round(res + k, res + k, prec);
    ok = _acb_vec_is_finite(res, len);

cleanup:
    _acb_vec_clear(A, L);
    _acb_vec_clear(B, L);
    _acb_vec_clear(S, L);
    _acb_vec_clear(C, L);
    acb_clear(t);
    acb_clear(mnu);
    return ok;
}

/*
    Y and K for an order large against the argument, |z|^2 / 4 <= (n - 1) / 16
    with n the integer nearest to Re(nu): by the reflection formula
    1 / Gamma(1 - nu + k) = (-1)^k Gamma(nu - k) sin(pi nu) / pi for k < n,
    J_(-nu) / sin(nu pi) and I_(-nu) / sin(nu pi) are

        (z/2)^(-nu) / pi sum_(k<n) (+-z^2/4)^k Gamma(nu - k) / k!

    plus (z/2)^(-nu) T / sin(nu pi), T = sum_(k>=n) w^k / (k! Gamma(1 - nu + k))
    (w = -+z^2/4), so that

        Y_nu = -(z/2)^(-nu) / pi P + N_Y,   N_Y = J_nu cot(nu pi) - (z/2)^(-nu) T / sin(nu pi),
        K_nu = (z/2)^(-nu) / 2 P + N_K,     N_K = (pi / 2) ((z/2)^(-nu) T - I_nu) / sin(nu pi),

    with P = sum_(k<n) x^k Gamma(nu - k) / k!, x = +-z^2/4: the classical
    finite sums, which no longer pass the poles of 1 / Gamma(1 - nu + k)
    that the series of J_(-nu) with the order as a series sums through
    (about nu terms).  P is summed with nu = nu_0 + e as a series (Gamma(nu - k)
    by division by nu_0 - k - 1 + e) while its terms are not negligible,
    the rest bounded on the disk |e| <= rho by the ratio of the terms
    |x| / ((k + 1) |nu - k - 1|), at most q < 1 from K on.  N_Y and N_K
    are analytic (as Y, K and the P part are) and of the size of J_nu,
    I_nu: they are bounded on the circle |e| = rho (covered by balls
    which avoid the integers, where sin(nu pi) vanishes) by
    |J_nu|, |I_nu| <= |(z/2)^nu / Gamma(nu + 1)| e^(|w| / Re(nu + 1)) and
    |T| <= |w|^n / n! |1 / Gamma(c)| (1 + |w| e^|w| / Re(c)), c = 1 - nu + n,
    Re(c) >= 1/8 (|c + i| >= Re(c) + i, (n + j)! >= n! j!).  The bound D on
    the circle of the omitted parts gives D / rho^k for the coefficient k.
    That is where N is negligible, estimated by
    log2 |(z/2)^(2 nu) / (Gamma(nu) Gamma(nu + 1))| < -prec; elsewhere N
    is computed (J_nu, I_nu by the 0F1 series, T by the regularized series
    with the lower parameters n + 1 and 1 - nu + n, both in the order),
    and only the tail of P is bounded.
*/
/* the terms of P / Gamma(nu + e) = sum_(k<n) x^k / (k! (nu - 1 + e) ... (nu - k + e))
   by binary splitting over polynomials in e (short data, mode B): y_(k+1)
   (k + 1)(N - (k + 1) 2^sh + 2^sh e) = 2^sh x y_k for nu = N 2^-sh */
typedef struct
{
    slong m;
    slong sh;
    const fmpz * N;
    acb_t x2;       /* 2^sh x */
}
ykb_param;

static void
ykb_leaf(acb_ptr c, acb_ptr den, slong k, const void * param)
{
    const ykb_param * P = param;
    slong m = P->m;
    fmpz_t t;

    fmpz_init(t);
    _acb_vec_zero(c, m);
    _acb_vec_zero(den, m);
    acb_set(c, P->x2);
    fmpz_set_ui(t, k + 1);
    fmpz_mul_2exp(t, t, P->sh);
    fmpz_sub(t, P->N, t);
    fmpz_mul_ui(t, t, k + 1);
    acb_set_fmpz(den, t);
    if (m > 1)
    {
        fmpz_set_ui(t, k + 1);
        fmpz_mul_2exp(t, t, P->sh);
        acb_set_fmpz(den + 1, t);
    }
    fmpz_clear(t);
}

static int
bessel_yk_large_order_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec)
{
    double nr, ni, zr, zi, az, xa, lr, d, rho_d = 0.0, dmin = 0.0;
    slong n, K, k, j, wp, M, sh, pk;
    fmpz_t Nk;
    acb_ptr G0;
    acb_ptr g, S, E, T, h;
    acb_t x, xp, t, u, nb, half_z;
    arb_t pi, a, b;
    mag_t D, Dt, m1, m2, m3, wabs, rhom;
    int ok = 0, isY, exactN, modeB = 0;
    double lossB = 0.0, * sufmax = NULL, Lmax = 0.0;
    static const double rhos[5] = { 0.375, 0.3125, 0.25, 0.1875, 0.125 };

    if (kind != ACB_HYPGEOM_KIND_BESSEL_Y && kind != ACB_HYPGEOM_KIND_BESSEL_K)
        return 0;
    if (!acb_is_exact(nu) || !acb_is_exact(z) || acb_is_zero(z))
        return 0;
    isY = (kind == ACB_HYPGEOM_KIND_BESSEL_Y);

    nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    az = hypot(zr, zi);
    if (!(nr >= 16.0 && nr < 1e15) || !(fabs(ni) <= 0.25 * nr) || !(az > 1e-100))
        return 0;
    /* (Y on the principal branch: not on the cut) */
    if (zi == 0.0 && zr < 0.0)
        return 0;
    xa = 0.25 * az * az;
    n = (slong) floor(nr + 0.5);
    if (!(xa <= (n - 1) / 16.0))
    {
        /* (or, for real data and z < 0.9 nu, all the n terms of P: those
           of Y are positive, those of K alternate with a cancellation of
           about 2 x / nu / log 2 bits; and N computed, J_nu or I_nu small
           against the result, by the Debye form
           |J / Y| ~ exp(2 nu eta_J(z / nu))) */
        double tt = az / nr, eJ;
        if (!(n <= 4 * prec + 100) || ni != 0.0 || zi != 0.0 || !(zr > 0.0) || !(tt < 0.9))
            return 0;
        eJ = sqrt(1.0 - tt * tt) + log(tt / (1.0 + sqrt(1.0 - tt * tt)));
        if (!(2.0 * nr * eJ / log(2.0) < -10.0))
            return 0;
        lossB = isY ? 0.0 : 2.885 * xa / nr + 10.0;
        if (!(lossB <= 0.5 * prec))
            return 0;
        modeB = 1;
    }
    lr = (2.0 * nr * log(0.5 * az) - lgamma(nr) - lgamma(nr + 1.0) + xa / nr + 4.0 * fabs(ni)) / log(2.0);
    /* (where N is not negligible, it is computed: exactN) */
    exactN = modeB || !(lr < -(double) prec - 20.0);

    /* rho: the circle at a distance >= 1/16 from n - 1, n, n + 1 (only
       for the bound of N; with exactN, the radius of the disk for the
       tail of P) */
    d = hypot(nr - n, ni);
    for (j = 0; j < 5 && !exactN; j++)
    {
        double e0 = fabs(d - rhos[j]), e1 = fabs(hypot(nr - n + 1, ni) - rhos[j]), e2 = fabs(hypot(nr - n - 1, ni) - rhos[j]);
        if (FLINT_MIN(e0, FLINT_MIN(e1, e2)) >= 0.0625)
        {
            rho_d = rhos[j];
            dmin = FLINT_MIN(e0, FLINT_MIN(e1, e2));
            break;
        }
    }
    if (exactN)
    {
        rho_d = 0.375;
        dmin = 1.0;
    }
    if (rho_d == 0.0)
        return 0;
    /* M balls of radius 6.3 rho / M <= dmin / 8 cover the circle (with
       dmin / 2, the balls for sin(nu pi) at an integer nu_0 contained 0) */
    M = (slong) ceil(50.4 * rho_d / dmin) + 1;
    M = FLINT_MAX(M, 8);

    wp = prec + 2 * len + 30 + (slong) lossB;

    /* (mode B: the logarithms of the terms of P, in doubles, and their
       suffix maxima, for the precision of each term: the terms can grow
       again towards k = n) */
    if (modeB)
    {
        sufmax = flint_malloc(sizeof(double) * (n + 1));
        sufmax[n] = -1e300;
        for (k = n - 1; k >= 0; k--)
        {
            double lt = k * log(xa) + lgamma(nr - k) - lgamma(k + 1.0);
            sufmax[k] = FLINT_MAX(sufmax[k + 1], lt);
        }
        Lmax = sufmax[0];

        /* (the cancellation of P evaluated, for K: the largest term against
           |P| = 2 |K| |z/2|^nu (N negligible), with K at 64 bits; the
           estimate 2 x / nu / log 2 was some 330 bits low for K_1408.25(1144)
           at 33220 bits, and the jet went to the DFT, 4.8 s) */
        /* (and for Y, whose terms are positive but where the P part
           and N cancel: Y_11264.25(9152) at 33220 bits by some 190 bits,
           the jet fell short and went to the DFT, 14 s) */
        {
            acb_t f, l;
            slong xq = 64 + _acb_hypgeom_exp_bits(nu, z);
            acb_init(f); acb_init(l);
            if (isY)
                acb_hypgeom_bessel_y(f, nu, z, 64);
            else
                acb_hypgeom_bessel_k(f, nu, z, 64);
            if (acb_is_finite(f) && !acb_contains_zero(f))
            {
                acb_log(f, f, xq);
                acb_mul_2exp_si(l, z, -1);
                acb_log(l, l, xq);
                acb_mul(l, l, nu, xq);
                acb_add(f, f, l, xq);
                if (arb_is_finite(acb_realref(f)) && mag_cmp_2exp_si(arb_radref(acb_realref(f)), 4) < 0)
                {
                    double lP = arf_get_d(arb_midref(acb_realref(f)), ARF_RND_NEAR)
                        + (isY ? 1.1447298858494002 : 0.6931471805599453);
                    lossB = fmax(0.0, (Lmax - lP) / 0.6931471805599453) + 10.0;
                }
            }
            acb_clear(f); acb_clear(l);
            if (!(lossB <= 2.0 * prec))
            {
                flint_free(sufmax);
                return 0;
            }
            wp = prec + 2 * len + 30 + (slong) lossB;
        }
    }

    /* (outside mode B, the same for the binary splitting of P below where
       the terms of its second half matter: all its n terms are summed,
       and term by term, with products at full length, the sum took 50 ms
       of the 100 for Y_1000(1) at 33220 bits, len 3) */
    if (!modeB && n >= 512 && prec >= 4096)
    {
        sufmax = flint_malloc(sizeof(double) * (n + 1));
        sufmax[n] = -1e300;
        for (k = n - 1; k >= 0; k--)
        {
            double lt = k * log(xa) + lgamma(nr - k) - lgamma(k + 1.0);
            sufmax[k] = FLINT_MAX(sufmax[k + 1], lt);
        }
        Lmax = sufmax[0];
    }

    g = _acb_vec_init(len); S = _acb_vec_init(len); E = _acb_vec_init(len);
    T = _acb_vec_init(len); h = _acb_vec_init(2);
    fmpz_init(Nk);
    G0 = _acb_vec_init(len + 1);
    acb_init(x); acb_init(xp); acb_init(t); acb_init(u); acb_init(nb); acb_init(half_z);
    arb_init(pi); arb_init(a); arb_init(b);
    mag_init(D); mag_init(Dt); mag_init(m1); mag_init(m2); mag_init(m3); mag_init(wabs); mag_init(rhom);

    mag_set_d(rhom, rho_d);
    arb_const_pi(pi, wp);
    acb_mul_2exp_si(half_z, z, -1);
    acb_sqr(x, half_z, wp);
    acb_get_mag(wabs, x);
    if (!isY)
        acb_neg(x, x);

    /* (nu_0 = N 2^-sh with N of at most 50 bits, sh <= 30, for the
       divisions below; sh = -1 otherwise) */
    sh = -1;
    if (acb_is_real(nu) && arf_is_int_2exp_si(arb_midref(acb_realref(nu)), -30))
    {
        slong e;
        for (e = 0; e <= 30; e++)
            if (arf_is_int_2exp_si(arb_midref(acb_realref(nu)), -e))
                break;
        arf_get_fmpz_fixed_si(Nk, arb_midref(acb_realref(nu)), -e);
        if (fmpz_bits(Nk) <= 50)
            sh = e;
    }

    /* P: g = Gamma(nu - k) as a series, xp = x^k / k! */
    acb_set(h, nu);
    acb_one(h + 1);
    /* (to len + 1 terms: also for 1 / Gamma(nu + 1 + e) in N, below) */
    _acb_poly_gamma_series(G0, h, 2, len + 1, wp);
    _acb_vec_set(g, G0, len);
    acb_one(xp);
    /* (mode B with short data: by binary splitting, exact up to the
       final division, so that the cancellation of K costs nothing in the
       sum itself; Y_1408.25(1144) at 33220 bits, len 2: 0.34 -> 0.24 s;
       from 4096 bits: at 1024 bits, len 3, 1.8 -> 2.9 ms; and where the
       terms of the second half matter (else the steps at precisions
       lowered with the terms cost less: Y_5632.25(286) at 4096 bits).
       (Not for more terms than 4 prec: the cost grows with the terms,
       Y_nu(0.81 nu), nu ~ 1.44 10^6, took 17 s at 33220 bits that way
       against 0.8 s by the integration.)) */
    if (sufmax != NULL && sh >= 0 && n >= 512 && prec >= 4096 && acb_is_exact(x) && acb_bits(x) <= 256
        && Lmax - sufmax[n / 2] < 0.6931471805599453 * wp)
    {
        ykb_param YP;
        _acb_hypgeom_bbt_rec_jet RJ;
        acb_ptr X = _acb_vec_init(len), S0 = _acb_vec_init(len), S1 = _acb_vec_init(len);

        YP.m = len;
        YP.sh = sh;
        YP.N = Nk;
        acb_init(YP.x2);
        acb_mul_2exp_si(YP.x2, x, sh);
        RJ.d = 1;
        RJ.m = len;
        RJ.leaf = ykb_leaf;
        RJ.param = &YP;
        acb_one(X);
        /* (n - 1 steps and the term n - 1 itself, which X holds then: the
           step from n - 1 to n divides by nu_0 - n + e, whose constant
           term vanishes at the integer order nu_0 = n, and the sum was
           not finite; Y_1000(100) at 33220 bits, len 3, then went to the
           series of J_(-nu), 0.32 s) */
        _acb_hypgeom_bbt_sum_jet(X, S0, S1, &RJ, n - 1, wp);
        _acb_vec_add(S0, S0, X, len, wp);
        _acb_poly_mullow(S, G0, len, S0, len, len, wp);
        acb_clear(YP.x2);
        _acb_vec_clear(X, len);
        _acb_vec_clear(S0, len);
        _acb_vec_clear(S1, len);
        K = n;
    }
    else
    for (k = 0; ; k++)
    {
        _acb_vec_scalar_addmul(S, g, len, xp, wp);
        if (k + 1 >= n)
        {
            K = n;          /* complete: no tail */
            break;
        }
        /* |t_k| <= |xp| |g_0| against |S_0|: the end of the sum, and the
           precision for the next terms, lowered by their size relative
           to the sum (they decrease from the first) */
        acb_get_mag(m1, xp);
        acb_get_mag(m3, g);
        mag_mul(m1, m1, m3);
        pk = wp;
        if (modeB)
        {
            double dec = (Lmax - sufmax[k + 1]) * 1.4426950408889634;
            if (dec > 0)
                pk = FLINT_MAX(wp - (slong) dec + 2 * len + 16, 64);
            pk = FLINT_MIN(pk, wp);
            acb_set_round(xp, xp, pk);
            _acb_vec_set_round(g, g, len, pk);
        }
        else if (acb_is_finite(S) && !acb_contains_zero(S))
        {
            double dec;
            acb_get_mag_lower(m2, S);
            dec = mag_get_d_log2_approx(m2) - mag_get_d_log2_approx(m1);
            if (k >= 2 && dec > wp + 4)
            {
                K = k + 1;
                break;
            }
            if (dec > 0)
                pk = FLINT_MAX(wp - (slong) dec + 2 * len + 16, 64);
            pk = FLINT_MIN(pk, wp);
            acb_set_round(xp, xp, pk);
            _acb_vec_set_round(g, g, len, pk);
        }
        if (k > 4 * wp + 100)
            goto cleanup;
        /* g / (nu_0 - k - 1 + e); for a real nu_0 = N 2^-sh with an
           integer N of few bits, by divisions by the integer
           N - (k + 1) 2^sh (much cheaper than products at high precision) */
        if (sh >= 0)
        {
            fmpz_sub_ui(Nk, Nk, UWORD(1) << sh);
            for (j = 0; j < len; j++)
            {
                if (j > 0)
                    acb_sub(g + j, g + j, g + j - 1, pk);
                acb_div_fmpz(g + j, g + j, Nk, pk);
                acb_mul_2exp_si(g + j, g + j, sh);
            }
        }
        else
        {
            acb_sub_ui(t, nu, k + 1, pk);
            acb_inv(u, t, pk);
            acb_mul(g, g, u, pk);
            for (j = 1; j < len; j++)
            {
                acb_sub(g + j, g + j, g + j - 1, pk);
                acb_mul(g + j, g + j, u, pk);
            }
        }
        acb_mul(xp, xp, x, pk);
        acb_div_ui(xp, xp, k + 1, pk);
    }

    /* the tail sum_(K <= k < n) on the disk: |t_K| / (1 - q) */
    if (K < n)
    {
        /* q = |x| / min((K + 1)(Re nu - K - 1 - rho), (n - 1)(Re nu - n + 1 - rho)) */
        arb_set(a, acb_realref(nu));
        arb_sub_ui(a, a, K + 1, wp);
        arf_set_d(arb_midref(b), rho_d);
        mag_zero(arb_radref(b));
        arb_sub(a, a, b, wp);
        arb_mul_ui(a, a, K + 1, wp);
        arb_set(b, acb_realref(nu));
        arb_sub_ui(b, b, n - 1, wp);
        {
            arb_t r;
            arb_init(r);
            arf_set_d(arb_midref(r), rho_d);
            arb_sub(b, b, r, wp);
            arb_clear(r);
        }
        arb_mul_ui(b, b, n - 1, wp);
        arb_min(a, a, b, wp);
        if (!arb_is_positive(a))
            goto cleanup;
        arb_get_mag_lower(m1, a);
        mag_div(m1, wabs, m1);          /* q */
        if (mag_cmp_2exp_si(m1, -1) > 0)
            goto cleanup;
        /* |x|^K / K! sup |Gamma(nu - K)| on the disk */
        acb_set(nb, nu);
        mag_set(arb_radref(acb_realref(nb)), rhom);
        mag_set(arb_radref(acb_imagref(nb)), rhom);
        acb_sub_ui(t, nb, K, wp);
        acb_gamma(t, t, 64);
        acb_get_mag(m2, t);
        mag_pow_ui(m3, wabs, K);
        mag_mul(m2, m2, m3);
        mag_rfac_ui(m3, K);
        mag_mul(m2, m2, m3);
        mag_one(m3);
        mag_sub_lower(m3, m3, m1);
        mag_div(Dt, m2, m3);            /* the tail on the disk */
    }

    /* E = (z/2)^(-nu_0 - e), times -1/pi (Y) or 1/2 (K) */
    acb_neg(t, nu);
    acb_pow(E, half_z, t, wp);
    acb_log(u, half_z, wp);
    acb_neg(u, u);
    for (k = 1; k < len; k++)
    {
        acb_mul(E + k, E + k - 1, u, wp);
        acb_div_ui(E + k, E + k, k, wp);
    }
    if (isY)
    {
        _acb_vec_scalar_div_arb(E, E, len, pi, wp);
        _acb_vec_neg(E, E, len);
    }
    else
        _acb_vec_scalar_mul_2exp_si(E, E, len, -1);
    _acb_poly_mullow(res, E, len, S, len, len, wp);

    /* The omitted parts on the circle |e| = rho.  The entire factors are
       bounded on the whole disk (one ball), 1 / sin(nu pi) and cot(nu pi)
       on M balls which cover the circle and avoid the integers. */
    {
        mag_t Eb, Jb, Tb, Nb;
        mag_init(Eb); mag_init(Jb); mag_init(Tb); mag_init(Nb);

        acb_set(nb, nu);
        mag_set(arb_radref(acb_realref(nb)), rhom);
        mag_set(arb_radref(acb_imagref(nb)), rhom);

        /* |(z/2)^(-nu)| */
        acb_neg(t, nb);
        acb_pow(t, half_z, t, 64);
        acb_get_mag(Eb, t);

        mag_zero(D);
        if (!exactN)
        {
        /* |J_nu| or |I_nu| <= |(z/2)^nu / Gamma(nu + 1)| e^(|w| / Re(nu + 1)) */
        acb_pow(t, half_z, nb, 64);
        acb_add_ui(u, nb, 1, 64);
        arb_get_lbound_arf(arb_midref(a), acb_realref(u), 64);
        acb_rgamma(u, u, 64);
        acb_mul(t, t, u, 64);
        acb_get_mag(Jb, t);
        if (arf_sgn(arb_midref(a)) <= 0)
            mag_inf(Jb);
        else
        {
            arf_get_mag_lower(m1, arb_midref(a));
            mag_div(m1, wabs, m1);
            mag_exp(m1, m1);
            mag_mul(Jb, Jb, m1);
        }

        /* |T| <= |w|^n / n! |1 / Gamma(c)| (1 + |w| e^|w| / Re(c)) */
        acb_neg(u, nb);
        acb_add_ui(u, u, n + 1, 64);        /* c */
        arb_get_lbound_arf(arb_midref(a), acb_realref(u), 64);
        acb_rgamma(u, u, 64);
        acb_get_mag(Tb, u);
        if (arf_sgn(arb_midref(a)) <= 0)
            mag_inf(Tb);
        else
        {
            arf_get_mag_lower(m1, arb_midref(a));
            mag_exp(m2, wabs);
            mag_mul(m2, m2, wabs);
            mag_div(m2, m2, m1);
            mag_one(m1);
            mag_add(m2, m2, m1);
            mag_mul(Tb, Tb, m2);
            mag_pow_ui(m2, wabs, n);
            mag_mul(Tb, Tb, m2);
            mag_rfac_ui(m2, n);
            mag_mul(Tb, Tb, m2);
        }
        mag_mul(Tb, Tb, Eb);                /* |(z/2)^(-nu) T| */

        for (j = 0; j < M && mag_is_finite(D); j++)
        {
            /* nb = nu + rho e^(2 pi i j / M), radius rho 2 pi / M */
            arb_set_si(a, 2 * j);
            arb_div_si(a, a, M, 64);
            arb_sin_cos_pi(acb_imagref(t), acb_realref(t), a, 64);
            arf_set_d(arb_midref(b), rho_d);
            mag_zero(arb_radref(b));
            acb_mul_arb(t, t, b, 64);
            acb_add(nb, nu, t, 64);
            mag_set_d(m1, rho_d * 6.3 / M);
            acb_add_error_mag(nb, m1);

            /* 1 / |sin(nu pi)|, and |cot(nu pi)| for Y */
            acb_sin_cos_pi(t, u, nb, 64);
            acb_get_mag_lower(m1, t);
            if (mag_is_zero(m1))
                mag_inf(Nb);
            else if (isY)
            {
                /* |J cos| / |sin| + |(z/2)^(-nu) T| / |sin| */
                acb_get_mag(m2, u);
                mag_mul(Nb, Jb, m2);
                mag_add(Nb, Nb, Tb);
                mag_div(Nb, Nb, m1);
            }
            else
            {
                /* (pi / 2) (|(z/2)^(-nu) T| + |I|) / |sin| */
                mag_add(Nb, Tb, Jb);
                mag_div(Nb, Nb, m1);
                mag_mul_ui(Nb, Nb, 2);      /* >= pi / 2 */
            }
            mag_max(D, D, Nb);
        }
        }

        /* the tail of P: |E| |Dt| (|-1/pi| <= 1, 1/2 <= 1) */
        mag_mul(m2, Eb, Dt);
        mag_add(D, D, m2);

        mag_clear(Eb); mag_clear(Jb); mag_clear(Tb); mag_clear(Nb);
    }

    /* N computed: Y: (J_nu cos(nu pi) - (z/2)^(-nu) T) / sin(nu pi),
       K: (pi / 2) ((z/2)^(-nu) T - I_nu) / sin(nu pi), with
       T = w^n sum_j w^j / ((n + j)! Gamma(1 - nu + n + j)) by the
       regularized series with the lower parameters n + 1 and
       1 - nu + n (as a series); at an integer order one more
       coefficient of both and the quotient of the shifted series, as in
       bessel_yk_0f1_jet; near one, the bits of 1 / sin(nu_0 pi) more */
    if (exactN)
    {
        acb_ptr Jv, Tv, Ev, Sv, Cv, Nv;
        acb_poly_struct bb[2];
        acb_poly_t ww, F;
        slong L, wp2;
        int integer = acb_is_int(nu);
        double sd = fabs(sin(3.141592653589793 * (nr - n)));

        L = len + integer;
        wp2 = wp + ((integer || !(sd > 0.0)) ? 0 : (slong) FLINT_MAX(0.0, -log2(sd)));
        /* (and the cancellation of (z/2)^(-nu) T against J_nu, I_nu, whose
           difference N is of the size of the P part (where P and N cancel,
           as for K below the turning point): log2 |J_nu| - log2 |P part|,
           with J_nu or I_nu at 64 bits; K_1408.25(1144) at 33220 bits lost
           some 330 bits there, and the jet went to the DFT, 4.8 s) */
        {
            acb_t f;
            mag_t mf, mr;
            acb_init(f);
            mag_init(mf); mag_init(mr);
            if (isY)
                acb_hypgeom_bessel_j(f, nu, z, 64);
            else
                acb_hypgeom_bessel_i(f, nu, z, 64);
            acb_get_mag(mf, f);
            acb_get_mag_lower(mr, res);
            if (mag_is_finite(mf) && !mag_is_zero(mr) && mag_cmp(mf, mr) > 0)
            {
                double ex = mag_get_d_log2_approx(mf) - mag_get_d_log2_approx(mr);
                if (ex < 4.0 * prec)
                    wp2 += (slong) ex + 4;
            }
            acb_clear(f);
            mag_clear(mf); mag_clear(mr);
        }
        Jv = _acb_vec_init(L); Tv = _acb_vec_init(L); Ev = _acb_vec_init(L);
        Sv = _acb_vec_init(L); Cv = _acb_vec_init(L); Nv = _acb_vec_init(L);
        acb_poly_init(bb); acb_poly_init(bb + 1); acb_poly_init(ww); acb_poly_init(F);

        /* J_nu or I_nu = (z/2)^(nu + e) / Gamma(nu + 1 + e) sum_k (-+z^2/4)^k
           / ((nu + 1 + e)_k k!), with 1 / Gamma(nu + 1 + e) = 1 / ((nu + e)
           Gamma(nu + e)) from the series above (each series of Gamma costs
           some 50 ms at 33220 bits); the cancellation of the sum, from
           bessel_0f1_loss, on top of the precision */
        {
            acb_ptr R, Q;
            slong wj = wp2 + (slong) bessel_0f1_loss(isY ? ACB_HYPGEOM_KIND_BESSEL_J
                : ACB_HYPGEOM_KIND_BESSEL_I, nu, z);
            R = _acb_vec_init(L);
            Q = _acb_vec_init(L);
            acb_poly_one(bb + 1);
            acb_add_ui(t, nu, 1, wj);
            acb_poly_set_coeff_acb(bb, 0, t);
            acb_poly_set_coeff_si(bb, 1, 1);
            acb_sqr(t, half_z, wj);
            if (isY)
                acb_neg(t, t);
            acb_poly_set_acb(ww, t);
            acb_hypgeom_pfq_series_direct(F, NULL, 0, bb, 2, ww, 0, -1, L, wj);
            acb_poly_fit_length(F, L);
            for (k = F->length; k < L; k++)
                acb_zero(F->coeffs + k);
            /* 1 / ((nu + e) Gamma(nu + e)) (with the series of Gamma again
               where wj exceeds the precision wp of G0: the cancellation
               of the difference N, see wp2) */
            if (wj > wp + 16)
            {
                acb_ptr hh = _acb_vec_init(2);
                acb_set(hh, nu);
                acb_one(hh + 1);
                _acb_poly_gamma_series(G0, hh, 2, len + 1, wj);
                _acb_vec_clear(hh, 2);
            }
            acb_mul(Q, G0, nu, wj);
            for (k = 1; k < L; k++)
            {
                acb_mul(Q + k, G0 + k, nu, wj);
                acb_add(Q + k, Q + k, G0 + k - 1, wj);
            }
            _acb_poly_inv_series(R, Q, L, L, wj);
            _acb_poly_mullow(Q, F->coeffs, L, R, L, L, wj);
            /* (z/2)^(nu + e) */
            acb_pow(R, half_z, nu, wj);
            acb_log(u, half_z, wj);
            for (k = 1; k < L; k++)
            {
                acb_mul(R + k, R + k - 1, u, wj);
                acb_div_ui(R + k, R + k, k, wj);
            }
            _acb_poly_mullow(Jv, Q, L, R, L, L, wj);
            ok = _acb_vec_is_finite(Jv, L);
            acb_poly_zero(bb); acb_poly_zero(bb + 1);
            _acb_vec_clear(R, L);
            _acb_vec_clear(Q, L);
        }
        if (ok)
        {
            /* T */
            acb_set_ui(t, n + 1);
            acb_poly_set_acb(bb, t);
            acb_neg(t, nu);
            acb_add_ui(t, t, n + 1, wp2);
            acb_poly_set_coeff_acb(bb + 1, 0, t);
            acb_poly_set_coeff_si(bb + 1, 1, -1);
            acb_sqr(t, half_z, wp2);
            if (isY)
                acb_neg(t, t);
            acb_poly_set_acb(ww, t);
            /* (by rectangular splitting with exact short block numerators
               where it applies, times 1 / (n! Gamma(1 - nu + n - e)): the
               generic series in the order lost some 340 bits of T in its
               bounds for K_1408.25(1144) at 33220 bits, where P and N then
               cancel by some 700 bits; the jet went to the DFT, 4.8 s) */
            {
                acb_ptr pb = _acb_vec_init(4), Ts = _acb_vec_init(L), Rg = _acb_vec_init(L);
                int have = 0;
                acb_set_ui(pb, n + 1);
                acb_neg(pb + 1, nu);
                acb_add_ui(pb + 1, pb + 1, n + 1, ARF_PREC_EXACT);
                acb_zero(pb + 2);
                acb_set_si(pb + 3, -1);
                have = _acb_hypgeom_pfq_jet_rs(Ts, NULL, NULL, 0, pb, pb + 2, 2, t, L, wp2);
                /* (for Y the terms alternate, and T cancels by about as
                   many bits as the 0F1 series of an argument of the size of
                   z: Y_1408.25(1144) at 33220 bits, some 307; the bits it
                   falls short of wp2 are those, and T is summed once more
                   with them; the precision of the other parts suffices) */
                if (have && acb_rel_accuracy_bits(Ts) < wp2 - 16)
                {
                    slong extra = wp2 - acb_rel_accuracy_bits(Ts) + 16;
                    if (extra <= 4 * prec)
                    {
                        acb_sqr(t, half_z, wp2 + extra);
                        if (isY)
                            acb_neg(t, t);
                        have = _acb_hypgeom_pfq_jet_rs(Ts, NULL, NULL, 0, pb, pb + 2, 2, t, L, wp2 + extra);
                    }
                }
                if (have)
                {
                    /* 1 / (n! Gamma(1 - nu + n - e)) */
                    acb_ptr hh = _acb_vec_init(2);
                    acb_set(hh, pb + 1);
                    acb_set_si(hh + 1, -1);
                    _acb_poly_rgamma_series(Rg, hh, 2, L, wp2);
                    acb_set_ui(u, n + 1);
                    acb_rgamma(u, u, wp2);
                    _acb_vec_scalar_mul(Rg, Rg, L, u, wp2);
                    acb_poly_fit_length(F, L);
                    _acb_poly_mullow(F->coeffs, Ts, L, Rg, L, L, wp2);
                    _acb_poly_set_length(F, L);
                    _acb_vec_clear(hh, 2);
                }
                _acb_vec_clear(pb, 4); _acb_vec_clear(Ts, L); _acb_vec_clear(Rg, L);
                if (!have)
                    acb_hypgeom_pfq_series_direct(F, NULL, 0, bb, 2, ww, 1, -1, L, wp2);
            }
            acb_poly_fit_length(F, L);
            for (k = F->length; k < L; k++)
                acb_zero(F->coeffs + k);
            acb_pow_ui(u, t, n, wp2);
            _acb_vec_scalar_mul(Tv, F->coeffs, L, u, wp2);

            /* (z/2)^(-nu - e) T */
            acb_neg(t, nu);
            acb_pow(Ev, half_z, t, wp2);
            acb_log(u, half_z, wp2);
            acb_neg(u, u);
            for (k = 1; k < L; k++)
            {
                acb_mul(Ev + k, Ev + k - 1, u, wp2);
                acb_div_ui(Ev + k, Ev + k, k, wp2);
            }
            _acb_poly_mullow(Nv, Ev, L, Tv, L, L, wp2);

            /* sin, cos of (nu + e) pi */
            acb_sin_cos_pi(Sv, Cv, nu, wp2);
            if (integer)
                acb_zero(Sv);
            acb_const_pi(u, wp2);
            for (k = 1; k < L; k++)
            {
                acb_mul(Sv + k, Cv + k - 1, u, wp2);
                acb_div_ui(Sv + k, Sv + k, k, wp2);
                acb_mul(Cv + k, Sv + k - 1, u, wp2);
                acb_neg(Cv + k, Cv + k);
                acb_div_ui(Cv + k, Cv + k, k, wp2);
            }

            if (isY)
            {
                _acb_poly_mullow(Tv, Jv, L, Cv, L, L, wp2);
                _acb_vec_sub(Nv, Tv, Nv, L, wp2);
            }
            else
            {
                _acb_vec_sub(Nv, Nv, Jv, L, wp2);
                acb_const_pi(u, wp2);
                acb_mul_2exp_si(u, u, -1);
                _acb_vec_scalar_mul(Nv, Nv, L, u, wp2);
            }

            if (integer && !acb_contains_zero(Nv))
                ok = 0;
            else
            {
                _acb_poly_div_series(Tv, Nv + integer, len, Sv + integer, len, len, wp2);
                _acb_vec_add(res, res, Tv, len, wp);
            }
        }

        _acb_vec_clear(Jv, L); _acb_vec_clear(Tv, L); _acb_vec_clear(Ev, L);
        _acb_vec_clear(Sv, L); _acb_vec_clear(Cv, L); _acb_vec_clear(Nv, L);
        acb_poly_clear(bb); acb_poly_clear(bb + 1); acb_poly_clear(ww); acb_poly_clear(F);
        if (!ok)
            goto cleanup;
        ok = 0;
    }

    if (!mag_is_finite(D))
        goto cleanup;
    for (k = 0; k < len; k++)
    {
        acb_add_error_mag(res + k, D);
        mag_div(D, D, rhom);
    }

    if (acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
        for (k = 0; k < len; k++)
            arb_zero(acb_imagref(res + k));
    for (k = 0; k < len; k++)
        acb_set_round(res + k, res + k, prec);
    ok = _acb_vec_is_finite(res, len);

cleanup:
    _acb_vec_clear(g, len); _acb_vec_clear(S, len); _acb_vec_clear(E, len);
    _acb_vec_clear(T, len); _acb_vec_clear(h, 2);
    fmpz_clear(Nk);
    _acb_vec_clear(G0, len + 1);
    flint_free(sufmax);
    acb_clear(x); acb_clear(xp); acb_clear(t); acb_clear(u); acb_clear(nb); acb_clear(half_z);
    arb_clear(pi); arb_clear(a); arb_clear(b);
    mag_clear(D); mag_clear(Dt); mag_clear(m1); mag_clear(m2); mag_clear(m3); mag_clear(wabs); mag_clear(rhom);
    return ok;
}

/* whether the terms of the Hankel expansion of J_nu(z), |t_k| =
   prod_(j<k) |nu^2 - (j + 1/2)^2| / ((j + 1) |2z|), fall below
   2^-(prec + 30) before they grow again (an estimate in double precision; the
   error bound is computed afterwards), for Re(z) > 0, and |nu|^2 / |z| is
   small against the precision */
static int
bessel_j_asymp_regime(const acb_t nu, const acb_t z, slong prec)
{
    double nr, ni, zr, zi, az, s, target, x, ur, ui, r;
    slong j, jmax = 10 * prec + 1000;
    int dec = 0;

    if (!arb_is_positive(acb_realref(z)) || !acb_is_finite(nu) || !acb_is_finite(z))
        return 0;
    nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    az = 2.0 * hypot(zr, zi);
    if (!(az < 1e300) || !(fabs(nr) + fabs(ni) < 1e150))
        return 0;
    if (az > 1e100)
        return 1;

    /* (the error bound of the expansion has the factor exp(2 |a (1 - a)|
       / |2z|) ~ exp(|nu|^2 / |z|), a = nu + 1/2: not where that costs
       more than a quarter of the precision) */
    if ((nr * nr + ni * ni) / (0.5 * az) > 0.25 * (double) prec * 0.6931471805599453)
        return 0;

    /* (the terms must also beat the factor of the bound, exp(|nu|^2 / |z|)) */
    target = -(double) (prec + 30) * 0.6931471805599453 - (nr * nr + ni * ni) / (0.5 * az);
    s = 0.0;
    for (j = 0; j < jmax; j++)
    {
        /* |nu^2 - x^2|, x = j + 1/2 */
        x = j + 0.5;
        ur = nr * nr - ni * ni - x * x;
        ui = 2.0 * nr * ni;
        r = hypot(ur, ui) / ((j + 1) * az);
        if (r == 0.0)
            return 1;     /* (terminating) */
        /* (the terms may grow first, for |nu|^2 > |2z|; once they
           decrease, growing again means the expansion stops there) */
        if (r < 1.0)
            dec = 1;
        else if (dec)
            return 0;
        s += log(r);
        if (s < target)
            return 1;
    }
    return 0;
}

/*
    The Taylor coefficients of F(nu + e, z) in e, len >= 1.  By the DFT at
    the midpoints m, m_z of nu and z; for inexact nu (radius d) and z
    (radius rho), with M >= |F| and D >= |dF/dz| on the balls nu +- (R + d)
    and z, for every nu' in nu and z' in z

        |c_k(nu', z') - c_k(m, m_z)| <= M (R + d)^-k ((1 - d / (R + d))^-(k+1) - 1)
                                        + rho D (R + d)^-k

    (Cauchy on the disk of radius R + d around m for the shift to nu',
    and on the disk of radius R + d around nu' for d/dz c_k).
*/
#define FEWTERMS_PREC 60000

static int
bessel_jet_nu(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec)
{
    bessel_jet_param p;
    acb_t m, mz, b;
    mag_t R, d, rho, M, Dz, Dnu, t, u, Rd;
    int ok, i, small_z, vroute, intrec;
    slong k;

    if (len == 1)
    {
        p.kind = kind;
        p.z = z;
        return bessel_jet_eval(res, nu, &p, prec);
    }

    acb_init(m); acb_init(mz); acb_init(b);
    mag_init(R); mag_init(d); mag_init(rho); mag_init(M); mag_init(Dz); mag_init(Dnu);
    mag_init(t); mag_init(u); mag_init(Rd);

    acb_get_mid(m, nu);
    acb_get_mid(mz, z);
    p.kind = kind;
    p.z = mz;

    /* by the saddle-point series in series arithmetic where it applies,
       else (or for the coefficients it gives less accurately) by the
       DFT; the radius in the order: the scale of F where that is large
       (large |nu|), else 1, or smaller where the bounds fail on the
       larger disk */
    bessel_jet_scale(R, (kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_Y) ? 1 : -1, m, mz);
    ok = 0;
    /* (small |z|: the 0F1 series first, which costs much less than even
       the planning of a contour; J_30.5(10), len 4, 128 bits: 0.08
       against 0.48 ms) */
    {
        double zr = arf_get_d(arb_midref(acb_realref(mz)), ARF_RND_NEAR);
        double zi = arf_get_d(arb_midref(acb_imagref(mz)), ARF_RND_NEAR);
        double az = hypot(zr, zi);
        int hp, fewterms;
        small_z = az <= FLINT_MIN(0.125 * prec, 64.0) + 2.0;
        /* (or a series of moderate length without much cancellation, as
           for J_32(32) or J_32768(327) at 128 bits) */
        /* (at high precision, short nu and |z| <= 2 |nu|, up to 2 prec
           bits of cancellation and 8 prec terms: the series is summed by
           binary or rectangular splitting there, and the contour may need
           cubic pieces step by step: J_100000.5(60000), len 3, 30000
           bits: 66 -> 0.24 s; for |z| >> |nu| the expansion or the
           integration is cheaper, J_10.25(10^5) at 10^5 bits 0.17 against
           1.55 s, and at low precision the integration, I_1024(2048) at
           128 bits 0.7 against 2.4 ms) */
        hp = prec >= 4096 && acb_bits(m) <= 64
            && az <= 2.0 * hypot(arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR),
                                 arf_get_d(arb_midref(acb_imagref(m)), ARF_RND_NEAR));
        if (!small_z && (kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_I)
            && bessel_0f1_loss(kind, m, mz) <= (hp ? 2.0 : 0.5) * prec)
        {
            /* the number of terms: until |w|^k / (k! |nu + 1|_k) falls
               2^-prec below the largest term (in doubles) */
            double w = 0.25 * az * az, an = hypot(arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(m)), ARF_RND_NEAR));
            double lt = 0.0, lmax = 0.0;
            slong kk, kmax = hp ? 8 * prec + 64 : prec + 64;
            for (kk = 1; kk <= kmax; kk++)
            {
                lt += log(w / (kk * fmax(fabs(an - 1.0) + kk, 1.0)));
                lmax = fmax(lmax, lt);
                if (lt < lmax - (prec + 10) * 0.6931471805599453)
                    break;
            }
            small_z = (kk <= kmax);
        }
        /* (Y and K from J and I of orders +-nu: for |z| up to prec / 2
           where the series of the order -nu cancels by at most prec / 2;
           Y_32.25(32) at 128 bits: 0.85 -> 0.42 ms) */
        /* (or with the number of terms bounded as above, z << nu, from
           FEWTERMS_PREC bits: Y, K of order ~ 1.44 10^6 at z ~ nu / 20 and
           10^5 bits, a few thousand terms, 2.8 -> 1.4 s against the
           integration; at 33220 bits 0.30 -> 0.52 s, where the bound of
           the tail through the poles of the series at -nu costs) */
        fewterms = 0;
        if (!small_z && (kind == ACB_HYPGEOM_KIND_BESSEL_Y || kind == ACB_HYPGEOM_KIND_BESSEL_K)
            && az > 0.5 * prec && prec >= FEWTERMS_PREC && acb_is_exact(m) && acb_is_exact(mz))
        {
            double w = 0.25 * az * az, an = hypot(arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(m)), ARF_RND_NEAR));
            double lt = 0.0, lmax = 0.0;
            slong kk, kmax = 2 * prec + 64;
            for (kk = 1; kk <= kmax; kk++)
            {
                lt += log(w / (kk * fmax(fabs(an - 1.0) - kk, 1.0)));
                lmax = fmax(lmax, lt);
                if (lt < lmax - (prec + 10) * 0.6931471805599453)
                    break;
            }
            fewterms = (kk <= kmax) && an > 4.0 * kmax;
        }
        if (!small_z && (kind == ACB_HYPGEOM_KIND_BESSEL_Y || kind == ACB_HYPGEOM_KIND_BESSEL_K)
            && (az <= 0.5 * prec || fewterms))
        {
            acb_t mn;
            acb_init(mn);
            acb_neg(mn, m);
            {
                int kj = (kind == ACB_HYPGEOM_KIND_BESSEL_Y) ? ACB_HYPGEOM_KIND_BESSEL_J : ACB_HYPGEOM_KIND_BESSEL_I;
                double l0 = bessel_0f1_loss(kj, mn, mz);
                if (fewterms)
                    l0 = bessel_0f1_loss_eval(kj, mn, mz, l0);
                small_z = l0 + ((kind == ACB_HYPGEOM_KIND_BESSEL_K) ?
                    (fewterms ? bessel_k_0f1_cancel(m, mz, prec) : 2.885 * fabs(zr)) : 0.0) <= 0.5 * prec;
            }
            acb_clear(mn);
        }
    }
    /* (high precision, exact data of few bits: the route of the values
       where their estimates (bessel.c) prefer the series or the
       expansion to the integration, whose jets cost about as much more
       than their values; the rules above missed the series where it
       cancels by more than 2 prec: J_nu(13 nu / 16), nu ~ 180224, len
       3, at 33220 bits took 45 s by the integration (cubic pieces at 2.4
       prec), 0.7 s by the series; and the expansion where its terms grow
       first: J_nu(1.5 nu), nu = 3 2^18, len 2, at 170000 bits 96 s by
       the integration, the value 5.4 s by the expansion) */
    vroute = 0;
    if (prec >= 8192 && acb_bits(m) <= 64 && acb_bits(mz) <= 64 && !small_z)
    {
        double cf, ci;
        int af;
        if (_acb_hypgeom_bessel_costs(&cf, &af, &ci, kind, m, mz, prec) && 4.0 * cf < ci)
        {
            /* (the expansion where the dispatch or the methods without
               the integration take it, as in bessel_j.c; only for J and
               Y: the jets of I and K by the expansion fell short for
               complex orders, where the terms with e^(+-nu pi i) cancel,
               and were left to the DFT: I_nu(13 nu), nu ~ 2^17 (11 + 3i) /
               8, len 3, at 33220 bits 48 s against 1.3 s by the
               integration) */
            acb_get_mag(t, mz);
            if (af || ((mag_cmp_2exp_si(t, 64) >= 0 || 2 * mag_get_d(t) >= prec)
                    && _acb_hypgeom_bessel_asymp_converges(m, mz, prec)))
                vroute = (kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_Y) ? 2 : 0;
            else
                small_z = 1;
        }
    }

    /* (high precision, z of many bits, short nu: the bit-burst algorithm.
       Its Taylor steps cost the same for all nu and z (0.65 s at 33220
       bits, len 3, against 0.155 s for the value), and it adds the jets
       of f, f' at the short z_0 ~ z by the other methods; it pays where
       those for z of many bits cost much more than for z of few bits.
       Measured (len 3, J): from 20000 bits for |z| >= prec / 2, at 10^5
       bits from about prec / 4 (the other methods for z of many bits grow
       faster with prec), and for |z| >= |nu| / 4: J_10.25(~p) at 20000,
       30000, 10^5 bits 0.45, 0.89, 4.0 s against 0.74, 2.2, 26 s;
       J_10.25(~p/4) at 10^5 bits 4.6 against 7.8 s, but J_10.25(~p/3) at
       30000 bits 1.0 against 0.66 s; J_10^6(~4 10^5) at 33220 bits 4.4
       against 6.6 s, but J_10^7(~10^5) 1.7 against 0.5 s (the series);
       J_10.25(~p/2) at 10000 bits 0.17 against 0.10 s.  From 50000 bits,
       also where the estimates of the value dispatch (bessel.c) favour it,
       with the costs of the other methods weighted by 1.5 (their jets lose
       more against it than the values): at 10^6 bits, len 2, J_10.25(~10^4)
       31 s against 98 s by the series, but J_10.25(~100) 30 s against 21 s.) */
    /* (Y and K at a large integer order from about the turning point
       down: the recurrence forward from the orders 0 and 1 with the order
       as a series, as for the values (bessel.c): Y_n(0.8 n), n = 180224,
       len 2, 33220 bits, over 120 s against 0.5 s) */
    {
        double an = fabs(arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR));
        double az = hypot(arf_get_d(arb_midref(acb_realref(mz)), ARF_RND_NEAR),
                          arf_get_d(arb_midref(acb_imagref(mz)), ARF_RND_NEAR));
        intrec = (kind == ACB_HYPGEOM_KIND_BESSEL_Y || kind == ACB_HYPGEOM_KIND_BESSEL_K)
            && prec >= 256 && acb_is_real(m) && acb_is_int(m) && acb_bits(mz) <= 256
            && an >= FLINT_MIN(0.5 * prec, (kind == ACB_HYPGEOM_KIND_BESSEL_Y) ? 4000.0 : 2000.0)
            && an <= ((kind == ACB_HYPGEOM_KIND_BESSEL_Y) ? 8.0 : 3.0) * prec
            && az <= 2.0 * an
            && az >= ((kind == ACB_HYPGEOM_KIND_BESSEL_Y) ? 0.25 : 0.0) * an;
    }

    /* (J and I at a negative integer order -n: by the reflection to n,
       J_(-n-d) = (-1)^n (cos(d pi) J_(n+d) - sin(d pi) Y_(n+d)), I_(-n-d) =
       I_(n+d) + (2/pi) (-1)^n sin(d pi) K_(n+d), d = -e; the value J_(-n)
       = (-1)^n J_n is far below the other coefficients and the terms of
       the series for large n, which then fell short by that (some 4 10^6
       bits for J_(-113664)(0.32)) and went to the DFT at that precision,
       which did not finish) */
    if ((kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_I)
        && acb_is_real(m) && arf_cmp_si(arb_midref(acb_realref(m)), -1) <= 0
        && (acb_is_int(m) || bessel_jet_reflect_noninteger(m, mz)))
    {
        acb_ptr A = _acb_vec_init(len), B = _acb_vec_init(len), C = _acb_vec_init(len),
            S = _acb_vec_init(len), T = _acb_vec_init(len);
        acb_t n1, pi, ca, sa;
        slong wp = prec + 10, j2;
        int ok2, odd, integer = acb_is_int(m);

        acb_init(n1); acb_init(pi); acb_init(ca); acb_init(sa);
        acb_neg(n1, m);
        /* (any size: J_(-n), n = 1.4 10^58 (a double), at z = 9.2 10^57
           came out as 0 +- 10^(1.5 10^57), the scale of Y_n) */
        odd = integer && !arf_is_int_2exp_si(arb_midref(acb_realref(n1)), 1);
        /* (otherwise cos(pi a), sin(pi a), the exact argument reduced
           exactly) */
        if (!integer)
            arb_sin_cos_pi(acb_realref(sa), acb_realref(ca), acb_realref(n1), wp);
        ok2 = bessel_jet_nu(A, kind, n1, mz, len, wp)
            && bessel_jet_nu(B, (kind == ACB_HYPGEOM_KIND_BESSEL_J) ? ACB_HYPGEOM_KIND_BESSEL_Y
                : ACB_HYPGEOM_KIND_BESSEL_K, n1, mz, len, wp);
        if (ok2)
        {
            /* cos(d pi), sin(d pi) as series in d */
            acb_const_pi(pi, wp);
            acb_one(C);
            acb_zero(S);
            acb_one(T);
            for (j2 = 1; j2 < len; j2++)
            {
                /* T = pi^j / j! */
                acb_mul(T, T, pi, wp);
                acb_div_ui(T, T, j2, wp);
                if (j2 % 2 == 0)
                {
                    acb_set(C + j2, T);
                    if (j2 % 4 == 2)
                        acb_neg(C + j2, C + j2);
                    acb_zero(S + j2);
                }
                else
                {
                    acb_set(S + j2, T);
                    if (j2 % 4 == 3)
                        acb_neg(S + j2, S + j2);
                    acb_zero(C + j2);
                }
            }
            /* cos(pi (a + d)) = ca C - sa S, sin(pi (a + d)) = sa C + ca S */
            if (!integer)
            {
                acb_ptr C2 = _acb_vec_init(len), S2 = _acb_vec_init(len);
                _acb_vec_scalar_mul(C2, C, len, ca, wp);
                _acb_vec_scalar_submul(C2, S, len, sa, wp);
                _acb_vec_scalar_mul(S2, C, len, sa, wp);
                _acb_vec_scalar_addmul(S2, S, len, ca, wp);
                _acb_vec_swap(C, C2, len);
                _acb_vec_swap(S, S2, len);
                _acb_vec_clear(C2, len);
                _acb_vec_clear(S2, len);
            }
            if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
            {
                _acb_poly_mullow(T, C, len, A, len, len, wp);
                _acb_poly_mullow(C, S, len, B, len, len, wp);
                _acb_vec_sub(T, T, C, len, wp);
                if (odd)
                    _acb_vec_neg(T, T, len);
            }
            else
            {
                _acb_poly_mullow(T, S, len, B, len, len, wp);
                _acb_vec_scalar_mul_2exp_si(T, T, len, 1);
                _acb_vec_scalar_div(T, T, len, pi, wp);
                if (odd)
                    _acb_vec_neg(T, T, len);
                _acb_vec_add(T, T, A, len, wp);
            }
            /* d = -e */
            for (j2 = 1; j2 < len; j2 += 2)
                acb_neg(T + j2, T + j2);
            ok2 = bessel_jet_accepted(T, len, prec);
            if (ok2)
            {
                _acb_vec_set_round(res, T, len, prec);
                ok = 1;
            }
        }
        _acb_vec_clear(A, len); _acb_vec_clear(B, len); _acb_vec_clear(C, len);
        _acb_vec_clear(S, len); _acb_vec_clear(T, len);
        acb_clear(n1); acb_clear(pi); acb_clear(ca); acb_clear(sa);
    }

    if (!ok && ((intrec && _acb_hypgeom_bessel_yk_int_rec_jet(res, kind, m, mz, len, prec))
        || (prec >= 20000 && acb_bits(m) <= FLINT_MAX(64, prec / 256) && acb_bits(mz) >= 256
            && (bessel_bb_jet_pays(m, mz, prec)
                || _acb_hypgeom_bessel_bb_better(kind, m, mz, prec, 1.5))
            && _acb_hypgeom_bessel_bb_jet(res, kind, m, mz, len, prec))
        || (vroute == 2 && bessel_asymp_jet(res, kind, m, mz, len, prec))
        || bessel_yk_large_order_jet(res, kind, m, mz, len, prec)
        || (small_z && (bessel_ji_0f1_jet(res, kind, m, mz, len, prec)
                    || bessel_yk_0f1_jet(res, kind, m, mz, len, prec)))
        || (bessel_j_asymp_regime(m, mz, prec)
            && bessel_asymp_jet(res, kind, m, mz, len, prec))
        || _acb_hypgeom_bessel_integration_jet_quad(res, kind, m, mz, len, prec, bessel_jet_quad_first(kind, m, prec))
        || (!bessel_jet_quad_first(kind, m, prec) && bessel_y_quad_first(kind, m, mz, prec)
            && _acb_hypgeom_bessel_integration_jet_quad(res, kind, m, mz, len, prec, 1))
        || bessel_ji_0f1_jet(res, kind, m, mz, len, prec)
        || bessel_yk_0f1_jet(res, kind, m, mz, len, prec)
        || (!bessel_jet_quad_first(kind, m, prec) && !bessel_y_quad_first(kind, m, mz, prec)
            && _acb_hypgeom_bessel_integration_jet_quad(res, kind, m, mz, len, prec, 1))
        /* (last, before the DFT: the expansion where it converges, also
           for I and K, whose jets by it can fall short for complex
           orders (above), which the check below then sees; K_nu(1.05
           nu), nu = 5632.25, len 2, at 4096 bits, where the value takes
           the expansion and the integration does not apply, 0.18 s by
           the DFT) */
        || (vroute != 2 && bessel_jet_asymp_last(kind, m, mz, prec)
            && bessel_asymp_jet(res, kind, m, mz, len, prec))))
    {
        slong k2;
        /* (K is even in the order: at the order 0 the odd coefficients
           vanish, and a ball around zero would fail the accuracy check
           and leave the jet to the DFT: K_e(1000), len 3, at 33300 bits
           11.7 s, against 0.3 s for K_(1+e)) */
        if (kind == ACB_HYPGEOM_KIND_BESSEL_K && acb_is_zero(m))
            for (k2 = 1; k2 < len; k2 += 2)
                acb_zero(res + k2);
        ok = bessel_jet_accepted(res, len, prec);
        /* (where the route taken fell short, the 0F1 series of the
           orders +-nu next if they were not tried, before the DFT: Y of
           order ~ 1.44 10^6 at 0.81 nu, 10^5 bits, len 2, where the
           integration has a piece left to the quadrature, timed out by
           the DFT of values at complex orders, now 26 s; not for |z| >
           2 |nu|, where the series cancel more than the DFT costs:
           I_nu(13 2^8 nu / 16), nu ~ 2^20 (11 + 3i) / 8, at 4096 bits
           0.08 by the DFT against 0.53 s) */
        if (!ok && !small_z
            && hypot(arf_get_d(arb_midref(acb_realref(mz)), ARF_RND_NEAR),
                     arf_get_d(arb_midref(acb_imagref(mz)), ARF_RND_NEAR))
                <= 2.0 * hypot(arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR),
                               arf_get_d(arb_midref(acb_imagref(m)), ARF_RND_NEAR)))
        {
            acb_ptr r2 = _acb_vec_init(len);
            if (bessel_ji_0f1_jet(r2, kind, m, mz, len, prec)
                || bessel_yk_0f1_jet(r2, kind, m, mz, len, prec))
            {
                for (k2 = 0; k2 < len; k2++)
                    if (acb_rel_accuracy_bits(r2 + k2) > acb_rel_accuracy_bits(res + k2))
                        acb_swap(res + k2, r2 + k2);
                ok = bessel_jet_accepted(res, len, prec);
            }
            _acb_vec_clear(r2, len);
        }
        if (!ok)
        {
            /* (both, the narrower ball for each coefficient) */
            acb_ptr r2 = _acb_vec_init(len);
            if (_acb_hypgeom_jet_dft(r2, bessel_jet_eval, bessel_jet_bound, &p, m, R, len, prec))
                for (k2 = 0; k2 < len; k2++)
                    if (acb_rel_accuracy_bits(r2 + k2) > acb_rel_accuracy_bits(res + k2))
                        acb_swap(res + k2, r2 + k2);
            _acb_vec_clear(r2, len);
            ok = 1;
        }
    }
    if (!ok && mag_cmp_2exp_si(R, 0) > 0)
    {
        ok = _acb_hypgeom_jet_dft(res, bessel_jet_eval, bessel_jet_bound, &p, m, R, len, prec);
        if (!ok)
            mag_one(R);
    }
    for (i = 0; i < 3 && !ok; i++)
    {
        ok = _acb_hypgeom_jet_dft(res, bessel_jet_eval, bessel_jet_bound, &p, m, R, len, prec);
        if (!ok)
            mag_mul_2exp_si(R, R, -3);
    }

    /* the variation over the balls, by the Cauchy radius S = R and, where
       F varies faster than on the scale R, S ~ |F / F'| (whichever gives
       the smaller bound for each coefficient) */
    if (ok && !(acb_is_exact(nu) && acb_is_exact(z)))
    {
        mag_ptr err = _mag_vec_init(len);
        mag_t S;
        int pass, any = 0;

        mag_init(S);
        mag_hypot(d, arb_radref(acb_realref(nu)), arb_radref(acb_imagref(nu)));
        mag_hypot(rho, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));

        for (pass = 0; pass < 2; pass++)
        {
            if (pass == 0)
                mag_set(S, R);
            else
            {
                acb_get_mag(t, res + 1);
                acb_get_mag_lower(u, res);
                mag_mul_2exp_si(t, t, 1);
                mag_div(S, u, t);
                mag_mul_2exp_si(u, R, -2);
                if (!mag_is_finite(S) || mag_cmp(S, u) > 0
                        || mag_cmp_2exp_si(S, -20) < 0 || mag_cmp(S, d) <= 0)
                    break;
            }

            mag_add(Rd, S, d);
            /* the box nu +- (S + d) contains the disks */
            acb_set(b, nu);
            mag_add(arb_radref(acb_realref(b)), arb_radref(acb_realref(b)), Rd);
            mag_add(arb_radref(acb_imagref(b)), arb_radref(acb_imagref(b)), Rd);
            if (!_acb_hypgeom_bessel_integration_bounds(M, Dz, Dnu, kind, b, z)
                    || !mag_is_finite(M) || !mag_is_finite(Dz))
                continue;

            for (k = 0; k < len; k++)
            {
                /* (1 - d / (S + d))^-(k+1) - 1 = (1 + d / S)^(k+1) - 1
                   <= (k+1) (d / S) (1 + d / S)^k */
                mag_div(u, d, S);
                mag_one(t);
                mag_add(t, t, u);
                mag_pow_ui(t, t, k);
                mag_mul(t, t, u);
                mag_mul_ui(t, t, k + 1);
                mag_mul(t, t, M);
                mag_addmul(t, rho, Dz);
                mag_pow_ui_lower(u, Rd, k);
                mag_div(t, t, u);
                if (!any || mag_cmp(t, err + k) < 0)
                    mag_swap(err + k, t);
            }
            any = 1;
        }

        ok = any;
        for (k = 0; ok && k < len; k++)
            acb_add_error_mag(res + k, err + k);
        ok = ok && _acb_vec_is_finite(res, len);

        _mag_vec_clear(err, len);
        mag_clear(S);
    }

    acb_clear(m); acb_clear(mz); acb_clear(b);
    mag_clear(R); mag_clear(d); mag_clear(rho); mag_clear(M); mag_clear(Dz); mag_clear(Dnu);
    mag_clear(t); mag_clear(u); mag_clear(Rd);
    return ok;
}

/* (exact order within 2^-L of an integer n, L > 8, real or complex:
   with L more bits, the methods lose about that many where they take nu
   at the working precision (Y and K by the limit formulas, J and I at
   negative orders); beyond L = 4 prec, from the jet at n of length len +
   2, moved by d = nu - n: c_k(nu) = c_k(n) + (k + 1) c_(k+1)(n) d + at
   most 2 binom(k + 2, 2) M R^-k (|d| / R)^2, M >= sup |F| on |nu - n| <=
   R = 1/4 (|d| / R < 2^-(4 prec + 8)).  K_d(1.55), d = 2^-518, len 3, at
   117 bits: the coefficient of e was 2.7 10^155 +- 8 10^267) */
static int
bessel_jet_nu_ni(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec)
{
    fmpz_t f;
    acb_t d;
    slong L;
    int ok;

    if (len < 2 || !acb_is_exact(nu) || acb_is_int(nu)
        || arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), FLINT_MIN(prec, 1000)) >= 0)
        return bessel_jet_nu(res, kind, nu, z, len, prec);

    fmpz_init(f);
    acb_init(d);
    arf_get_fmpz(f, arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    acb_sub_fmpz(d, nu, f, ARF_PREC_EXACT);
    {
        slong er = arf_is_zero(arb_midref(acb_realref(d))) ? -WORD_MAX : arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(d)));
        slong ei = arf_is_zero(arb_midref(acb_imagref(d))) ? -WORD_MAX : arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(d)));
        L = -FLINT_MAX(er, ei);
    }

    if (L <= 8)
        ok = bessel_jet_nu(res, kind, nu, z, len, prec);
    else if (L <= 4 * prec + 10)
    {
        ok = bessel_jet_nu(res, kind, nu, z, len, prec + L + 10);
        _acb_vec_set_round(res, res, len, prec);
    }
    else
    {
        acb_ptr c = _acb_vec_init(len + 2);
        acb_t n, b;
        mag_t R, M, Dz, Dnu, t, u, dm;
        slong k;

        acb_init(n); acb_init(b);
        mag_init(R); mag_init(M); mag_init(Dz); mag_init(Dnu); mag_init(t); mag_init(u); mag_init(dm);
        acb_set_fmpz(n, f);
        mag_set_ui_2exp_si(R, 1, -2);

        ok = bessel_jet_nu(c, kind, n, z, len + 2, prec + 10);
        if (ok)
        {
            acb_set(b, n);
            mag_set(arb_radref(acb_realref(b)), R);
            mag_set(arb_radref(acb_imagref(b)), R);
            ok = _acb_hypgeom_bessel_integration_bounds(M, Dz, Dnu, kind, b, z) && mag_is_finite(M);
        }
        acb_get_mag(dm, d);
        for (k = 0; ok && k < len; k++)
        {
            acb_mul(res + k, c + k + 1, d, prec + 10);
            acb_mul_ui(res + k, res + k, k + 1, prec + 10);
            acb_add(res + k, res + k, c + k, prec + 10);
            mag_div(t, dm, R);
            mag_mul(t, t, t);
            mag_mul(t, t, M);
            mag_mul_ui(t, t, (k + 2) * (k + 1));
            mag_pow_ui_lower(u, R, k);
            mag_div(t, t, u);
            acb_add_error_mag(res + k, t);
            acb_set_round(res + k, res + k, prec);
        }
        ok = ok && _acb_vec_is_finite(res, len);
        /* (real for real nu and z > 0) */
        if (ok && acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
            for (k = 0; k < len; k++)
                arb_zero(acb_imagref(res + k));
        /* (else as given) */
        if (!ok)
            ok = bessel_jet_nu(res, kind, nu, z, len, prec);

        _acb_vec_clear(c, len + 2);
        acb_clear(n); acb_clear(b);
        mag_clear(R); mag_clear(M); mag_clear(Dz); mag_clear(Dnu); mag_clear(t); mag_clear(u); mag_clear(dm);
    }

    fmpz_clear(f);
    acb_clear(d);
    return ok;
}

static void
bessel_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong nu_len, slong z_len, slong prec)
{
    acb_ptr a, F1, t, u, nus;
    acb_t zinv, z2, c0, w;
    mag_t numag;
    slong j, k, wp, xp, m = nu_len;
    int s = (kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_Y) ? 1 : -1;
    int ok;

    if (nu_len <= 0 || z_len <= 0)
        return;

    if (z_len == 1)
    {
        if (!bessel_jet_nu_ni(res, kind, nu, z, nu_len, prec))
            _acb_vec_indeterminate(res, nu_len);
        return;
    }

    if (acb_contains_zero(z))
    {
        _acb_vec_indeterminate(res, nu_len * z_len);
        return;
    }

    /* (a few bits for the recurrence in z) */
    wp = prec + 2 * FLINT_BIT_COUNT(z_len) + 10;

    /* xp: the bits of the magnitudes of nu and z on top of wp, for nu + 1
       and for c0 = s z^2 - nu^2 = (z - sqrt(s) nu)(z + sqrt(s) nu) */
    acb_init(c0);
    acb_init(w);
    mag_init(numag);
    {
        mag_t zm;
        mag_init(zm);
        acb_get_mag(numag, nu);
        acb_get_mag(zm, z);
        if (mag_cmp(zm, numag) > 0)
            mag_swap(zm, numag);
        xp = wp + 10;
        if (mag_cmp_2exp_si(numag, 0) > 0)
            xp += FLINT_MIN(MAG_EXP(numag), 1000000);
        mag_clear(zm);
    }
    if (s > 0)
        acb_set(w, nu);
    else
        acb_mul_onei(w, nu);
    acb_sub(c0, z, w, xp);
    acb_add(w, z, w, xp);
    acb_mul(c0, c0, w, wp);
    if (s < 0)
        acb_neg(c0, c0);

    /* the cancellation in a_1 = (nu / z) F -+ F(nu + 1): with
       |F' / F| ~ |c0|^(1/2) / |z| away from the turning point and
       ~ |nu|^(-1/3) near it, about log2 |nu| - max(log2 |c0| / 2,
       (2/3) log2 |nu|) bits (planned, from the scales) */
    if (z_len >= 2)
    {
        mag_t cm;
        double lnu, lc;
        mag_init(cm);
        acb_get_mag(numag, nu);
        acb_get_mag(cm, c0);
        lnu = mag_get_d_log2_approx(numag);
        lc = mag_is_zero(cm) ? -1e300 : mag_get_d_log2_approx(cm);
        if (lnu > 2 && lnu < 1e15)
        {
            double g = lnu - FLINT_MAX(0.5 * lc, (2.0 / 3.0) * lnu);
            if (g > 0)
                wp += (slong) g + 4;
        }
        mag_clear(cm);
    }

    a = _acb_vec_init(m * (z_len + 2));      /* a[k m + j]: a_k, coefficient e^j */
    F1 = _acb_vec_init(m);
    t = _acb_vec_init(m);
    u = _acb_vec_init(m);
    nus = _acb_vec_init(m);
    acb_init(zinv);
    acb_init(z2);

    ok = bessel_jet_nu_ni(a, kind, nu, z, m, wp);
    if (ok)
    {
        acb_add_ui(t, nu, 1, xp + wp - prec);
        ok = bessel_jet_nu_ni(F1, kind, t, z, m, wp);
    }

    if (!ok)
    {
        _acb_vec_indeterminate(res, nu_len * z_len);
        goto cleanup;
    }

    /* nu as a series: nu0 + e */
    acb_set(nus, nu);
    if (m > 1)
        acb_one(nus + 1);

    acb_inv(zinv, z, wp);
    acb_mul(z2, z, z, wp);

    /* a_1 = (nu / z) F - t F(nu + 1); t = 1 (J, Y, K) or -1 (I) */
    if (m == 1)
        acb_mul(t, nus, a, wp);
    else
        _acb_poly_mullow(t, a, m, nus, 2, m, wp);
    _acb_vec_scalar_mul(t, t, m, zinv, wp);
    if (kind == ACB_HYPGEOM_KIND_BESSEL_I)
        _acb_vec_add(a + m, t, F1, m, wp);
    else
        _acb_vec_sub(a + m, t, F1, m, wp);

    /* the recurrence; u = nu^2 = nu0^2 + 2 nu0 e + e^2 */
    acb_sqr(u, nu, wp);
    if (m > 1)
        acb_mul_2exp_si(u + 1, nu, 1);
    if (m > 2)
        acb_one(u + 2);

    for (k = 0; k + 2 < z_len; k++)
    {
        acb_ptr r = a + (k + 2) * m;

        /* z (k+1)(2k+1) a_(k+1) */
        _acb_vec_scalar_mul(r, a + (k + 1) * m, m, z, wp);
        _acb_vec_scalar_mul_ui(r, r, m, (k + 1) * (2 * k + 1), wp);

        /* (k^2 + s z^2 - nu^2) a_k = (k^2 + c0 - 2 nu e - e^2) a_k */
        _acb_vec_neg(t, u, m);
        acb_add_ui(t, c0, (ulong) k * k, wp);
        _acb_poly_mullow(F1, t, m, a + k * m, m, m, wp);
        _acb_vec_add(r, r, F1, m, wp);

        /* 2 s z a_(k-1) + s a_(k-2) */
        if (k >= 1)
        {
            _acb_vec_scalar_mul(t, a + (k - 1) * m, m, z, wp);
            _acb_vec_scalar_mul_2exp_si(t, t, m, 1);
            if (s > 0)
                _acb_vec_add(r, r, t, m, wp);
            else
                _acb_vec_sub(r, r, t, m, wp);
        }
        if (k >= 2)
        {
            if (s > 0)
                _acb_vec_add(r, r, a + (k - 2) * m, m, wp);
            else
                _acb_vec_sub(r, r, a + (k - 2) * m, m, wp);
        }

        /* / (-z^2 (k+1)(k+2)) */
        acb_mul_ui(t, z2, (k + 1) * (k + 2), wp);
        acb_neg(t, t);
        _acb_vec_scalar_div(r, r, m, t, wp);
    }

    for (j = 0; j < nu_len; j++)
        for (k = 0; k < z_len; k++)
            acb_set_round(res + j * z_len + k, a + k * m + j, prec);

cleanup:
    _acb_vec_clear(a, m * (z_len + 2));
    _acb_vec_clear(F1, m);
    _acb_vec_clear(t, m);
    _acb_vec_clear(u, m);
    _acb_vec_clear(nus, m);
    acb_clear(zinv);
    acb_clear(z2);
    acb_clear(c0);
    acb_clear(w);
    mag_clear(numag);
}

void
acb_hypgeom_bessel_j_jet(acb_ptr res, const acb_t nu, const acb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, ACB_HYPGEOM_KIND_BESSEL_J, nu, z, nu_len, z_len, prec);
}

void
acb_hypgeom_bessel_y_jet(acb_ptr res, const acb_t nu, const acb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, ACB_HYPGEOM_KIND_BESSEL_Y, nu, z, nu_len, z_len, prec);
}

void
acb_hypgeom_bessel_i_jet(acb_ptr res, const acb_t nu, const acb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, ACB_HYPGEOM_KIND_BESSEL_I, nu, z, nu_len, z_len, prec);
}

void
acb_hypgeom_bessel_k_jet(acb_ptr res, const acb_t nu, const acb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, ACB_HYPGEOM_KIND_BESSEL_K, nu, z, nu_len, z_len, prec);
}

/* The jets of e^(-z) I and e^z K: those of I and K times e^(-+z) and,
   in z, the series e^(-+t); the coefficients of the jet of I or K have
   their relative accuracy, which the product keeps (for |z| below the
   cap on the bits of the exponentials, see ACB_HYPGEOM_EXTREME_MAGLIM) */
static void
bessel_scaled_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z,
    slong nu_len, slong z_len, slong prec)
{
    acb_ptr E, T;
    acb_t e;
    slong j, k, wp = prec + 10;
    int sign = (kind == ACB_HYPGEOM_KIND_BESSEL_I) ? -1 : 1;

    if (nu_len <= 0 || z_len <= 0)
        return;

    bessel_jet(res, kind, nu, z, nu_len, z_len, wp);

    acb_init(e);
    E = _acb_vec_init(z_len);
    T = _acb_vec_init(z_len);

    if (sign < 0)
        acb_neg(e, z);
    else
        acb_set(e, z);
    acb_exp(e, e, _acb_hypgeom_exp_prec(acb_realref(e), wp));

    /* E = e^(-+z) e^(-+t) */
    acb_set(E, e);
    for (k = 1; k < z_len; k++)
    {
        acb_div_ui(E + k, E + k - 1, k, wp);
        if (sign < 0)
            acb_neg(E + k, E + k);
    }

    for (j = 0; j < nu_len; j++)
    {
        _acb_poly_mullow(T, res + j * z_len, z_len, E, z_len, z_len, wp);
        _acb_vec_set_round(res + j * z_len, T, z_len, prec);
    }

    acb_clear(e);
    _acb_vec_clear(E, z_len);
    _acb_vec_clear(T, z_len);
}

void
acb_hypgeom_bessel_i_scaled_jet(acb_ptr res, const acb_t nu, const acb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_scaled_jet(res, ACB_HYPGEOM_KIND_BESSEL_I, nu, z, nu_len, z_len, prec);
}

void
acb_hypgeom_bessel_k_scaled_jet(acb_ptr res, const acb_t nu, const acb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_scaled_jet(res, ACB_HYPGEOM_KIND_BESSEL_K, nu, z, nu_len, z_len, prec);
}

/*
    F(nu(x), z(x)) mod x^len for power series nu and z: the Cartesian jet
    at (nu(0), z(0)) composed with dnu = nu - nu(0) and dz = z - z(0),

        F = sum_j dnu^j g_j,   g_j = sum_k c_(j,k) dz^k mod x^(len - j),

    by Horner's rule in dnu.  The jet has len terms in each direction
    that varies (with a constant nu, the jet in z alone, and so on).
*/
void
_acb_hypgeom_bessel_series(acb_ptr res, int kind, acb_srcptr nu, slong nulen,
    acb_srcptr z, slong zlen, slong len, slong prec)
{
    acb_ptr c;
    acb_t nu0, z0;
    acb_poly_t dnu, dz, g, acc, t;
    slong nl, zl, j, k;

    if (len <= 0)
        return;

    acb_init(nu0);
    acb_init(z0);
    if (nulen > 0)
        acb_set(nu0, nu);
    if (zlen > 0)
        acb_set(z0, z);

    nl = (nulen >= 2 && len >= 2) ? len : 1;
    zl = (zlen >= 2 && len >= 2) ? len : 1;

    acb_poly_init(dnu); acb_poly_init(dz); acb_poly_init(g);
    acb_poly_init(acc); acb_poly_init(t);

    /* (copies first: res may alias nu or z) */
    for (k = 1; k < FLINT_MIN(nulen, len); k++)
        acb_poly_set_coeff_acb(dnu, k, nu + k);
    for (k = 1; k < FLINT_MIN(zlen, len); k++)
        acb_poly_set_coeff_acb(dz, k, z + k);

    c = _acb_vec_init(nl * zl);
    bessel_jet(c, kind, nu0, z0, nl, zl, prec);

    for (j = nl - 1; j >= 0; j--)
    {
        /* g_j mod x^(len - j) */
        acb_poly_fit_length(g, zl);
        _acb_vec_set(g->coeffs, c + j * zl, zl);
        _acb_poly_set_length(g, zl);
        _acb_poly_normalise(g);
        if (zl > 1)
            acb_poly_compose_series(g, g, dz, len - j, prec);

        if (j == nl - 1)
            acb_poly_swap(acc, g);
        else
        {
            acb_poly_mullow(t, acc, dnu, len - j, prec);
            acb_poly_add(acc, t, g, prec);
        }
    }

    acb_poly_truncate(acc, len);
    for (k = 0; k < len; k++)
        acb_poly_get_coeff_acb(res + k, acc, k);

    _acb_vec_clear(c, nl * zl);
    acb_clear(nu0);
    acb_clear(z0);
    acb_poly_clear(dnu); acb_poly_clear(dz); acb_poly_clear(g);
    acb_poly_clear(acc); acb_poly_clear(t);
}

/* nu constant: z-series only */
static void
bessel_series_z(acb_ptr res, int kind, const acb_t nu, acb_srcptr z, slong zlen,
    slong len, slong prec)
{
    if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
        _acb_hypgeom_bessel_j_series(res, nu, z, zlen, len, prec);
    else
        _acb_hypgeom_bessel_series(res, kind, nu, 1, z, zlen, len, prec);
}

static void
bessel_series_z_poly(acb_poly_t res, int kind, const acb_t nu, const acb_poly_t z,
    slong len, slong prec)
{
    if (len <= 0)
    {
        acb_poly_zero(res);
        return;
    }

    if (z->length < 2)
        len = 1;

    acb_poly_fit_length(res, len);
    bessel_series_z(res->coeffs, kind, nu, z->coeffs, z->length, len, prec);
    _acb_poly_set_length(res, len);
    _acb_poly_normalise(res);
}

/* nu and z series */
static void
bessel_series2(acb_ptr res, int kind, acb_srcptr nu, slong nulen, acb_srcptr z,
    slong zlen, slong len, slong prec)
{
    if (len <= 0)
        return;

    if (nulen >= 2 && len >= 2)
        _acb_hypgeom_bessel_series(res, kind, nu, nulen, z, zlen, len, prec);
    else
    {
        acb_t nu0;
        acb_init(nu0);
        if (nulen > 0)
            acb_set(nu0, nu);
        bessel_series_z(res, kind, nu0, z, zlen, len, prec);
        acb_clear(nu0);
    }
}

static void
bessel_series2_poly(acb_poly_t res, int kind, const acb_poly_t nu, const acb_poly_t z,
    slong len, slong prec)
{
    if (len <= 0)
    {
        acb_poly_zero(res);
        return;
    }

    if (nu->length < 2 && z->length < 2)
        len = 1;

    acb_poly_fit_length(res, len);
    bessel_series2(res->coeffs, kind, nu->coeffs, nu->length,
        z->coeffs, z->length, len, prec);
    _acb_poly_set_length(res, len);
    _acb_poly_normalise(res);
}

#define DEF_SERIES(name, KIND) \
void \
_acb_hypgeom_bessel_ ## name ## _series2(acb_ptr res, acb_srcptr nu, slong nulen, \
    acb_srcptr z, slong zlen, slong len, slong prec) \
{ \
    bessel_series2(res, KIND, nu, nulen, z, zlen, len, prec); \
} \
\
void \
acb_hypgeom_bessel_ ## name ## _series2(acb_poly_t res, const acb_poly_t nu, \
    const acb_poly_t z, slong len, slong prec) \
{ \
    bessel_series2_poly(res, KIND, nu, z, len, prec); \
}

#define DEF_SERIES_Z(name, KIND) \
void \
_acb_hypgeom_bessel_ ## name ## _series(acb_ptr res, const acb_t nu, \
    acb_srcptr z, slong zlen, slong len, slong prec) \
{ \
    bessel_series_z(res, KIND, nu, z, zlen, len, prec); \
} \
\
void \
acb_hypgeom_bessel_ ## name ## _series(acb_poly_t res, const acb_t nu, \
    const acb_poly_t z, slong len, slong prec) \
{ \
    bessel_series_z_poly(res, KIND, nu, z, len, prec); \
}

DEF_SERIES(j, ACB_HYPGEOM_KIND_BESSEL_J)
DEF_SERIES(y, ACB_HYPGEOM_KIND_BESSEL_Y)
DEF_SERIES(i, ACB_HYPGEOM_KIND_BESSEL_I)
DEF_SERIES(k, ACB_HYPGEOM_KIND_BESSEL_K)

DEF_SERIES_Z(y, ACB_HYPGEOM_KIND_BESSEL_Y)
DEF_SERIES_Z(i, ACB_HYPGEOM_KIND_BESSEL_I)
DEF_SERIES_Z(k, ACB_HYPGEOM_KIND_BESSEL_K)

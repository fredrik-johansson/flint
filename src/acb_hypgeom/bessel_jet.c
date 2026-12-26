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
    the planned contour consists of Gaussian saddle pieces, the
    coefficients come instead from the saddle-point series run in
    series arithmetic in the order (_acb_hypgeom_bessel_integration_jet,
    sd_series.c), at about (1 + len / 2) times the cost of a value.  The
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
    The Taylor coefficients of F(nu + e, z) in e, len >= 1.  By the DFT at
    the midpoints m, m_z of nu and z; for inexact nu (radius d) and z
    (radius rho), with M >= |F| and D >= |dF/dz| on the balls nu +- (R + d)
    and z, for every nu' in nu and z' in z

        |c_k(nu', z') - c_k(m, m_z)| <= M (R + d)^-k ((1 - d / (R + d))^-(k+1) - 1)
                                        + rho D (R + d)^-k

    (Cauchy on the disk of radius R + d around m for the shift to nu',
    and on the disk of radius R + d around nu' for d/dz c_k).
*/
static int
bessel_jet_nu(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec)
{
    bessel_jet_param p;
    acb_t m, mz, b;
    mag_t R, d, rho, M, Dz, Dnu, t, u, Rd;
    int ok, i;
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
    if (_acb_hypgeom_bessel_integration_jet(res, kind, m, mz, len, prec))
    {
        slong k2;
        ok = 1;
        for (k2 = 0; k2 < len && ok; k2++)
            ok = acb_rel_accuracy_bits(res + k2) >= prec - 20;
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
        if (!bessel_jet_nu(res, kind, nu, z, nu_len, prec))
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

    ok = bessel_jet_nu(a, kind, nu, z, m, wp);
    if (ok)
    {
        acb_add_ui(t, nu, 1, xp + wp - prec);
        ok = bessel_jet_nu(F1, kind, t, z, m, wp);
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

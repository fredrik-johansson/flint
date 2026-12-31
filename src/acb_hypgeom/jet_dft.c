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
    Taylor coefficients of an analytic function from its values on a
    circle (the generic reference for parameter jets).

    With c_n = F^(n)(x0) / n!, the DFT of F at the N points x0 + r w^j,
    w = e^(2 pi i / N), gives

        (1 / (N r^k)) sum_j F(x0 + r w^j) w^(-jk) = sum_(l >= 0) c_(k + lN) r^(lN),

    so the computed coefficient is c_k plus the aliasing sum over l >= 1,
    which by Cauchy on the circle |x - x0| = R > r, with M >= sup |F| there,
    is at most M R^(-k) q^N / (1 - q^N), q = r / R.  M comes from one
    evaluation of F on the ball x0 +- R (a box containing the disk), or a
    bound for sup |F| there from the caller (ball evaluations of special
    functions in their parameters can be poor where bounds from an
    integral representation are not).

    The parameters: r = R 2^(-e) with N e >= prec + log2(M / |F(x0)|) + 10
    and N = 2 len, so that the aliasing is below 2^-prec relative to
    the scale M R^(-k) of the coefficients (and to |F(x0)|); the samples at
    the precision raised by the cancellation in the DFT, about len e bits
    (the k-th coefficient is smaller than the samples by (r / R)^k), so
    about 1.5 prec.  This costs 2 len evaluations at 1.5 prec bits.  The
    result is rigorous whatever F is, given that f returns enclosures and
    F is analytic on the disk of radius R (the ball evaluation must then
    be finite).

    The errors of the samples enter the coefficients multiplied by about
    (R / r)^k, so an inexact x0 (or other inexact data of f) is best
    handled by the caller: the DFT at the midpoints, and a separate bound
    for the variation of the coefficients over the balls (as in
    bessel_jet.c).  The sample points are formed with the bits of x0 on
    top of wp, so that the offsets r w^j survive for large |x0|.
*/

#include <math.h>
#include "acb.h"
#include "acb_dft.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

int
_acb_hypgeom_jet_dft(acb_ptr res, _acb_hypgeom_jet_func f, _acb_hypgeom_jet_bound bound,
    void * param, const acb_t x0, const mag_t R, slong len, slong prec)
{
    acb_ptr v, w;
    acb_t x, t;
    arb_t u;
    mag_t M, F0, err, q;
    double lr;
    slong N, e, wp, xp, j, k;
    int ok = 0;

    if (len <= 0)
        return 1;
    if (!mag_is_finite(R) || mag_is_zero(R))
        return 0;

    N = FLINT_MAX(2 * len, 4);

    acb_init(x); acb_init(t);
    arb_init(u);
    mag_init(M); mag_init(F0); mag_init(err); mag_init(q);
    v = _acb_vec_init(N);
    w = _acb_vec_init(N);

    /* M >= sup |F| on the disk of radius R around x0 (all of the ball
       x0), by the bound function if given, else by f on the ball */
    acb_set(x, x0);
    mag_add(arb_radref(acb_realref(x)), arb_radref(acb_realref(x)), R);
    mag_add(arb_radref(acb_imagref(x)), arb_radref(acb_imagref(x)), R);
    if (bound != NULL)
    {
        if (!bound(M, x, param) || !mag_is_finite(M))
            goto cleanup;
    }
    else
    {
        if (!f(t, x, param, 64) || !acb_is_finite(t))
            goto cleanup;
        acb_get_mag(M, t);
    }
    if (mag_is_zero(M))
    {
        _acb_vec_zero(res, len);
        ok = 1;
        goto cleanup;
    }

    /* |F(x0)| (a lower bound of its midpoint, only for the parameters) */
    acb_get_mid(x, x0);
    if (f(t, x, param, 64) && acb_is_finite(t))
        acb_get_mag_lower(F0, t);
    /* log2 (M / |F(x0)|), as a ratio (both can be far outside the
       range of doubles) */
    if (mag_is_zero(F0))
        lr = 0.0;
    else
    {
        mag_div(err, M, F0);
        lr = mag_get_d_log2_approx(err);
    }
    lr = FLINT_MAX(lr, 0.0);
    if (!(lr < 1e15))
        goto cleanup;

    e = (slong) ceil((prec + lr + 10.0) / N);
    e = FLINT_MAX(e, 1);
    wp = prec + len * e + (slong) lr + 30;

    /* the precision of the sample points */
    {
        mag_t xm;
        mag_init(xm);
        acb_get_mag(xm, x0);
        xp = wp + e + 10;
        if (mag_cmp_2exp_si(xm, 0) > 0)
            xp += FLINT_MIN(MAG_EXP(xm), 1000000);
        if (MAG_EXP(R) < 0)
            xp += FLINT_MIN(-MAG_EXP(R), 1000000);
        mag_clear(xm);
    }

    /* the samples at x0 + r w^j, r = R 2^-e */
    for (j = 0; j < N; j++)
    {
        acb_set_si(t, 2 * j);
        acb_div_si(t, t, N, wp);
        acb_exp_pi_i(t, t, wp);
        arf_set_mag(arb_midref(u), R);
        mag_zero(arb_radref(u));
        arb_mul_2exp_si(u, u, -e);
        acb_mul_arb(t, t, u, wp);
        acb_add(x, x0, t, xp);
        if (!f(v + j, x, param, wp) || !acb_is_finite(v + j))
            goto cleanup;
    }

    acb_dft(w, v, N, wp);

    /* c_k = w_k / (N r^k), plus the aliasing M R^-k q^N / (1 - q^N) */
    mag_one(q);
    mag_mul_2exp_si(q, q, -e * N);          /* q^N */
    {
        mag_t one;
        mag_init(one);
        mag_one(one);
        mag_sub_lower(one, one, q);
        mag_div(q, q, one);                 /* q^N / (1 - q^N) */
        mag_clear(one);
    }

    for (k = 0; k < len; k++)
    {
        acb_div_si(res + k, w + k, N, prec);
        if (k > 0)
        {
            arf_set_mag(arb_midref(u), R);
            mag_zero(arb_radref(u));
            arb_mul_2exp_si(u, u, -e);
            arb_pow_ui(u, u, k, wp);
            acb_div_arb(res + k, res + k, u, prec);
        }
        /* M R^-k q^N / (1 - q^N) */
        mag_set(err, M);
        if (k > 0)
        {
            mag_t Rk;
            mag_init(Rk);
            mag_set(Rk, R);
            mag_pow_ui_lower(Rk, Rk, k);
            mag_div(err, err, Rk);
            mag_clear(Rk);
        }
        mag_mul(err, err, q);
        acb_add_error_mag(res + k, err);
    }

    ok = _acb_vec_is_finite(res, len);

cleanup:
    acb_clear(x); acb_clear(t);
    arb_clear(u);
    mag_clear(M); mag_clear(F0); mag_clear(err); mag_clear(q);
    _acb_vec_clear(v, N);
    _acb_vec_clear(w, N);
    return ok;
}

/* See impl.h. */
int
_acb_hypgeom_jet_accepted(acb_srcptr res, slong len, slong prec)
{
    mag_t scale, t;
    slong k, need;
    int ok = 1;

    if (len <= 0)
        return 1;
    if (!_acb_vec_is_finite(res, len) || acb_rel_accuracy_bits(res) < prec - 20)
        return 0;

    mag_init(scale); mag_init(t);
    for (k = 0; k < len; k++)
    {
        acb_get_mag_lower(t, res + k);
        mag_max(scale, scale, t);
    }
    need = FLINT_MIN(prec - 20, prec / 2);
    mag_mul_2exp_si(scale, scale, -need);

    for (k = 1; k < len && ok; k++)
    {
        if (acb_rel_accuracy_bits(res + k) >= need)
            continue;
        mag_hypot(t, arb_radref(acb_realref(res + k)), arb_radref(acb_imagref(res + k)));
        ok = (mag_cmp(t, scale) <= 0);
    }

    mag_clear(scale); mag_clear(t);
    return ok;
}

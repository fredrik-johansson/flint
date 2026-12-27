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

/* f and f' = (nu/z) f - s f_(nu+1) (s = -1 for I, else 1), unscaled */
static void
bbb_base(acb_t f, acb_t f1, int kind, const acb_t nu, const acb_t z, slong wp)
{
    acb_t nu1, g;
    acb_init(nu1);
    acb_init(g);
    acb_add_ui(nu1, nu, 1, wp);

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

    acb_div(f1, nu, z, wp);
    acb_mul(f1, f1, f, wp);
    acb_sub(f1, f1, g, wp);

    acb_clear(nu1);
    acb_clear(g);
}

/* P = z^(-nu) e^(lambda z) = exp(lambda z - nu log z), with the
   argument to wp bits after the binary point */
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

int
_acb_hypgeom_bessel_bb(acb_t res, int kind, int scaled, const acb_t nu,
    const acb_t z, slong prec)
{
    acb_t z0, f, f1, P, t, a, b, c;
    slong wp, r;
    int ok = 0, osc, cut;

    if (kind != ACB_HYPGEOM_KIND_BESSEL_J && kind != ACB_HYPGEOM_KIND_BESSEL_Y
        && kind != ACB_HYPGEOM_KIND_BESSEL_I && kind != ACB_HYPGEOM_KIND_BESSEL_K)
        return 0;

    if (!acb_is_exact(nu) || !acb_is_exact(z))
        return 0;

    osc = (kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_Y);
    cut = !((kind == ACB_HYPGEOM_KIND_BESSEL_J || kind == ACB_HYPGEOM_KIND_BESSEL_I)
        && acb_is_int(nu));

    acb_init(z0);
    r = _acb_hypgeom_bb_start(z0, z, cut, 3.0 * hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
        arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR)));
    if (r == 0)
    {
        acb_clear(z0);
        return 0;
    }

    acb_init(f); acb_init(f1); acb_init(P); acb_init(t);
    acb_init(a); acb_init(b); acb_init(c);
    wp = prec + 30;

    /* G(z_0) = P f, G'(z_0) = P (f' - (nu / z_0 - lambda) f) */
    bbb_base(f, f1, kind, nu, z0, wp);
    bbb_factor(P, nu, z0, osc, wp);
    acb_div(t, nu, z0, wp);
    if (osc)
        arb_sub_ui(acb_imagref(t), acb_imagref(t), 1, wp);
    else
        acb_sub_ui(t, t, 1, wp);
    acb_submul(f1, t, f, wp);
    acb_mul(f, f, P, wp);
    acb_mul(f1, f1, P, wp);

    /* a = nu + 1/2, b = 2 nu + 1, c = 2 lambda */
    acb_one(t);
    acb_mul_2exp_si(t, t, -1);
    acb_add(a, nu, t, ARF_PREC_EXACT);
    acb_mul_2exp_si(b, a, 1);
    acb_zero(c);
    if (osc)
        arb_set_si(acb_imagref(c), 2);
    else
        arb_set_si(acb_realref(c), 2);

    if (acb_is_finite(f) && acb_is_finite(f1)
        && _acb_hypgeom_kummer_bb(f, f1, a, b, c, z0, r, z, wp))
    {
        /* f = G / P(z), with the scaling */
        bbb_factor(P, nu, z, osc, wp);
        acb_div(f, f, P, wp);

        if (scaled)
        {
            if (kind == ACB_HYPGEOM_KIND_BESSEL_I)
                acb_neg(t, z);
            else
                acb_set(t, z);
            acb_exp(t, t, wp);
            acb_mul(f, f, t, wp);
        }

        ok = (acb_rel_accuracy_bits(f) >= prec - 10);
        if (ok)
            acb_set_round(res, f, prec);
    }

    acb_clear(z0); acb_clear(f); acb_clear(f1); acb_clear(P); acb_clear(t);
    acb_clear(a); acb_clear(b); acb_clear(c);
    return ok;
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
    r = _acb_hypgeom_bb_start(z0, z, 1, 3.0 * hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
        arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR)));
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

/*
    Copyright (C) 2016 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpq.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* erfi(x) = sgn(x) h(x^2) / sqrt(pi), h(w) = int_0^w t^(-1/2) e^t dt (the
   lower gamma function of a = 1/2 on the negative real axis), by the
   bit-burst algorithm (_acb_hypgeom_gamma_lower_negaxis_bb) from 16384
   bits where it costs less than the series of erfi and the expansion at
   infinity does not yet converge: the ratio of the costs (min of two
   runs, x^2 = c (1 + pi 2^-10)) is close to g log(prec / x^2), g ~ 0.095
   (prec / 262144)^-0.53 up to 262144 bits and 0.095 (prec /
   262144)^-0.48 above (0.27, 0.21, 0.095, 0.05 at 16384, 65536, 262144,
   10^6 bits), so that it pays for log(prec / x^2) < 1 / g: x^2 from about
   340 at 65536 bits, 7 at 262144, 2 10^-3 at 10^6 (at 10^6 bits 0.69 and
   0.23 of the time for c = 1, 1000; at 262144 bits 1.24 for c = 1, 0.88
   for 30), and up to x^2 ~ 0.66 prec */
static int
erfi_bb_pays(const arb_t z, slong prec)
{
    double x, p = (double) prec, g;

    if (prec < 16384 || arb_contains_zero(z)
        || arf_cmpabs_2exp_si(arb_midref(z), -30) <= 0
        || arf_cmpabs_2exp_si(arb_midref(z), 30) >= 0)
        return 0;

    x = arf_get_d(arb_midref(z), ARF_RND_NEAR);
    x = x * x;
    g = 0.095 * pow(p / 262144.0, (prec <= 262144) ? -0.53 : -0.48);
    return x > p * exp(-1.0 / g) && x < 0.66 * p;
}

/* at the midpoint, with the exact square, and the propagated error:
   |erfi'(t)| = 2 e^(t^2) / sqrt(pi) <= 2 e^(t^2) on the ball */
static int
erfi_bb_ball(arb_t res, const arb_t z, slong prec)
{
    arb_t m, w, t;
    fmpq_t h;
    mag_t err;
    int ok;

    arb_init(m);
    arb_init(w);
    arb_init(t);
    fmpq_init(h);
    mag_init(err);

    arb_get_mid_arb(m, z);
    arb_sqr(w, m, ARF_PREC_EXACT);
    fmpq_set_si(h, 1, 2);
    ok = _acb_hypgeom_gamma_lower_negaxis_bb(w, h, w, prec + 4);
    if (ok)
    {
        arb_const_sqrt_pi(t, prec + 4);
        arb_div(w, w, t, prec + 4);
        if (arf_sgn(arb_midref(m)) < 0)
            arb_neg(w, w);
        if (!mag_is_zero(arb_radref(z)))
        {
            arb_sqr(t, z, 30);
            arb_exp(t, t, 30);
            arb_mul_2exp_si(t, t, 1);
            arb_get_mag(err, t);
            mag_mul(err, err, arb_radref(z));
            arb_add_error_mag(w, err);
        }
        arb_set_round(res, w, prec);
    }

    arb_clear(m);
    arb_clear(w);
    arb_clear(t);
    fmpq_clear(h);
    mag_clear(err);
    return ok;
}

void
arb_hypgeom_erfi(arb_t res, const arb_t z, slong prec)
{
    slong wp;

    if (!arb_is_finite(z))
    {
        arb_indeterminate(res);
        return;
    }

    /* (the precision a ball supports: the relative condition number of
       erfi is about 2 x^2 for large x) */
    wp = prec;
    if (!arb_is_exact(z))
        wp = FLINT_MIN(prec, FLINT_MAX(arb_rel_accuracy_bits(z), 0) + 32
            + 2 * FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(z)), 0));

    if (erfi_bb_pays(z, wp) && erfi_bb_ball(res, z, wp))
    {
        return;
    }
    else
    {
        acb_t t;
        acb_init(t);
        arb_set(acb_realref(t), z);
        acb_hypgeom_erfi(t, t, wp);
        arb_swap(res, acb_realref(t));
        acb_clear(t);
    }
}

void
arb_hypgeom_fresnel(arb_t res1, arb_t res2, const arb_t z, int normalized, slong prec)
{
    if (!arb_is_finite(z))
    {
        if (res1 != NULL) arb_indeterminate(res1);
        if (res2 != NULL) arb_indeterminate(res2);
    }
    else
    {
        acb_t t, u;
        acb_init(t);
        acb_init(u);
        arb_set(acb_realref(t), z);
        acb_hypgeom_fresnel(res1 ? t : NULL, res2 ? u : NULL, t, normalized, prec);
        if (res1 != NULL) arb_swap(res1, acb_realref(t));
        if (res2 != NULL) arb_swap(res2, acb_realref(u));
        acb_clear(t);
        acb_clear(u);
    }
}

/* Ei(-x) = -E_1(x) = -Gamma(0, x) for x > 0, where the incomplete gamma
   function costs less than the series of Ei (min of three runs, x = c (1
   + pi 2^-10): 0.99 to 1.02 of the time from 4096 bits for c = 0.01 to 100,
   0.42 to 0.79 for c = 1000; 0.43 at 10^6 bits for c = 1, where it takes
   the bit-burst algorithm), and below 4096 bits where it takes Legendre's
   continued fraction (see gamma_core_u_kernels: 0.22 to 0.27 at 64 and 256
   bits for c = 30 and 100; otherwise 1.04 to 1.5, the overhead of the
   general code) */
static int
ei_by_gamma(const arb_t z, slong prec)
{
    double x;
    slong N;

    if (!arb_is_negative(z) || arf_cmpabs_2exp_si(arb_midref(z), 50) > 0
        || arf_cmpabs_2exp_si(arb_midref(z), -50) < 0)
        return 0;
    if (prec >= 4096)
        return 1;

    x = -arf_get_d(arb_midref(z), ARF_RND_NEAR);
    if (!(1.4426950408889634 * x < 1.15 * ((double) prec + 8.0)))
        return 0;
    N = _acb_hypgeom_gamma_upper_cf_steps(x, prec + 10);
    return N > 0 && (double) N <= FLINT_MIN(1.0, 512.0 / (double) prec) * (double) prec;
}

/* Ei(x) for x > 0 by the bit-burst algorithm along the negative real
   axis (_acb_hypgeom_ei_bb) from 16384 bits, where it costs less than the
   series (whose terms decrease by log(N / x) each) and the expansion at
   infinity does not yet converge: the ratio of the costs (min of two
   runs, x = c (1 + pi 2^-10)) is close to g log(prec / x), with g ~ 0.086
   (prec / 262144)^-0.55 up to 262144 bits and 0.086 (prec / 262144)^-0.75
   above (0.25, 0.185, 0.086, 0.05, 0.031 at 16384, 65536, 262144, 524288,
   10^6 bits), so that it pays for log(prec / x) < 1 / g: x from about
   1300 at 16384 bits, 270 at 65536, 2.4 at 262144, 2 10^-3 at 524288,
   2 10^-8 at 10^6 (at 10^6 bits 0.58, 0.46, 0.20 of the time for c =
   10^-3, 1, 1000; at 65536 bits 1.17 for c = 100, 0.78 for 1000), and up
   to x ~ 0.66 prec (at 16384 bits 0.64 for c = 9000, 5.8 for 12000) */
static int
ei_bb_pays(const arb_t z, slong prec)
{
    double x, p = (double) prec, g;

    if (prec < 16384 || !arb_is_positive(z)
        || arf_cmpabs_2exp_si(arb_midref(z), -60) <= 0
        || arf_cmp_si(arb_midref(z), prec) >= 0)
        return 0;

    x = arf_get_d(arb_midref(z), ARF_RND_NEAR);
    g = 0.086 * pow(p / 262144.0, (prec <= 262144) ? -0.55 : -0.75);
    return x > p * exp(-1.0 / g) && x < 0.66 * p;
}

/* (the precision that a ball x supports: Ei(x) has the relative
   condition number x e^x / |Ei(x)| ~ 1 + 1/x, whence the bits of x) */
static slong
ei_bb_prec(const arb_t z, slong prec)
{
    slong acc;

    if (arb_is_exact(z))
        return prec;
    acc = FLINT_MAX(arb_rel_accuracy_bits(z), 0);
    return FLINT_MIN(prec, acc + 32 + FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(z)), 0));
}

/* Ei at the midpoint of x > 0 by the bit-burst algorithm, with the
   propagated error: |Ei'(t)| = e^t / t on the ball */
static int
ei_bb_ball(arb_t res, const arb_t z, slong prec)
{
    arb_t m, t;
    mag_t err;
    int ok;

    arb_init(m);
    arb_init(t);
    mag_init(err);

    arb_get_mid_arb(m, z);
    ok = _acb_hypgeom_ei_bb(m, m, prec);
    if (ok && !mag_is_zero(arb_radref(z)))
    {
        arb_exp(t, z, 30);
        arb_div(t, t, z, 30);
        arb_get_mag(err, t);
        mag_mul(err, err, arb_radref(z));
        arb_add_error_mag(m, err);
    }
    if (ok)
        arb_set_round(res, m, prec);

    arb_clear(m);
    arb_clear(t);
    mag_clear(err);
    return ok;
}

void
arb_hypgeom_ei(arb_t res, const arb_t z, slong prec)
{
    if (!arb_is_finite(z))
    {
        arb_indeterminate(res);
    }
    else if (ei_bb_pays(z, ei_bb_prec(z, prec)) && ei_bb_ball(res, z, ei_bb_prec(z, prec)))
    {
        return;
    }
    else if (ei_by_gamma(z, prec))
    {
        arb_t s, t;
        arb_init(s);
        arb_init(t);
        arb_neg(t, z);
        arb_hypgeom_gamma_upper(t, s, t, 0, prec);
        arb_neg(res, t);
        arb_clear(s);
        arb_clear(t);
    }
    else
    {
        acb_t t;
        acb_init(t);
        arb_set(acb_realref(t), z);
        acb_hypgeom_ei(t, t, prec);
        arb_swap(res, acb_realref(t));
        acb_clear(t);
    }
}

void
arb_hypgeom_shi(arb_t res, const arb_t z, slong prec)
{
    if (!arb_is_finite(z))
    {
        arb_indeterminate(res);
    }
    else
    {
        acb_t t;
        acb_init(t);
        arb_set(acb_realref(t), z);
        acb_hypgeom_shi(t, t, prec);
        arb_swap(res, acb_realref(t));
        acb_clear(t);
    }
}

void
arb_hypgeom_chi(arb_t res, const arb_t z, slong prec)
{
    if (!arb_is_finite(z) || !arb_is_positive(z))
    {
        arb_indeterminate(res);
    }
    else
    {
        acb_t t;
        acb_init(t);
        arb_set(acb_realref(t), z);
        acb_hypgeom_chi(t, t, prec);
        arb_swap(res, acb_realref(t));
        acb_clear(t);
    }
}

void
arb_hypgeom_li(arb_t res, const arb_t z, int offset, slong prec)
{
    if (!arb_is_finite(z) || !arb_is_nonnegative(z))
    {
        arb_indeterminate(res);
    }
    else
    {
        acb_t t;
        acb_init(t);
        arb_set(acb_realref(t), z);
        acb_hypgeom_li(t, t, offset, prec);
        arb_swap(res, acb_realref(t));
        acb_clear(t);
    }
}

void
arb_hypgeom_0f1(arb_t res, const arb_t a, const arb_t z, int regularized, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), a);
    arb_set(acb_realref(u), z);
    acb_hypgeom_0f1(t, t, u, regularized, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_m(arb_t res, const arb_t a, const arb_t b, const arb_t z, int regularized, slong prec)
{
    acb_t t, u, v;
    acb_init(t);
    acb_init(u);
    acb_init(v);
    arb_set(acb_realref(t), a);
    arb_set(acb_realref(u), b);
    arb_set(acb_realref(v), z);
    acb_hypgeom_m(t, t, u, v, regularized, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

void
arb_hypgeom_1f1(arb_t res, const arb_t a, const arb_t b, const arb_t z, int regularized, slong prec)
{
    arb_hypgeom_m(res, a, b, z, regularized, prec);
}

void
arb_hypgeom_u(arb_t res, const arb_t a, const arb_t b, const arb_t z, slong prec)
{
    acb_t t, u, v;
    acb_init(t);
    acb_init(u);
    acb_init(v);
    arb_set(acb_realref(t), a);
    arb_set(acb_realref(u), b);
    arb_set(acb_realref(v), z);
    acb_hypgeom_u(t, t, u, v, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

void
arb_hypgeom_2f1(arb_t res, const arb_t a, const arb_t b, const arb_t c, const arb_t z, int regularized, slong prec)
{
    acb_t t, u, v, w;
    acb_init(t);
    acb_init(u);
    acb_init(v);
    acb_init(w);
    arb_set(acb_realref(t), a);
    arb_set(acb_realref(u), b);
    arb_set(acb_realref(v), c);
    arb_set(acb_realref(w), z);
    acb_hypgeom_2f1(t, t, u, v, w, regularized, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
    acb_clear(w);
}

void
arb_hypgeom_pfq(arb_t res, arb_srcptr a, slong p, arb_srcptr b, slong q, const arb_t z, int regularized, slong prec)
{
    acb_ptr t;
    slong i;
    t = _acb_vec_init(p + q + 1);
    for (i = 0; i < p; i++)
        arb_set(acb_realref(t + i), a + i);
    for (i = 0; i < q; i++)
        arb_set(acb_realref(t + p + i), b + i);
    arb_set(acb_realref(t + p + q), z);
    acb_hypgeom_pfq(t, t, p, t + p, q, t + p + q, regularized, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    _acb_vec_clear(t, p + q + 1);
}

void
arb_hypgeom_bessel_j(arb_t res, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_bessel_j(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_bessel_y(arb_t res, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_bessel_y(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_bessel_jy(arb_t res1, arb_t res2, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_bessel_jy(t, u, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res1, acb_realref(t));
    else
        arb_indeterminate(res1);
    if (acb_is_finite(u) && acb_is_real(u))
        arb_swap(res2, acb_realref(u));
    else
        arb_indeterminate(res2);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_bessel_i(arb_t res, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_bessel_i(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_bessel_i_scaled(arb_t res, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_bessel_i_scaled(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_bessel_k(arb_t res, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_bessel_k(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_bessel_k_scaled(arb_t res, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_bessel_k_scaled(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_expint(arb_t res, const arb_t s, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), s);
    arb_set(acb_realref(u), z);
    acb_hypgeom_expint(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_gamma_lower(arb_t res, const arb_t s, const arb_t z, int regularized, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), s);
    arb_set(acb_realref(u), z);
    acb_hypgeom_gamma_lower(t, t, u, regularized, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_gamma_upper(arb_t res, const arb_t s, const arb_t z, int regularized, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), s);
    arb_set(acb_realref(u), z);
    acb_hypgeom_gamma_upper(t, t, u, regularized, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_beta_lower(arb_t res, const arb_t a, const arb_t b, const arb_t z, int regularized, slong prec)
{
    acb_t t, u, v;
    acb_init(t);
    acb_init(u);
    acb_init(v);
    arb_set(acb_realref(t), a);
    arb_set(acb_realref(u), b);
    arb_set(acb_realref(v), z);
    acb_hypgeom_beta_lower(t, t, u, v, regularized, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

void
arb_hypgeom_chebyshev_t(arb_t res, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_chebyshev_t(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_chebyshev_u(arb_t res, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_chebyshev_u(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_jacobi_p(arb_t res, const arb_t n, const arb_t a, const arb_t b, const arb_t z, slong prec)
{
    acb_t t, u, v, w;
    acb_init(t);
    acb_init(u);
    acb_init(v);
    acb_init(w);
    arb_set(acb_realref(t), n);
    arb_set(acb_realref(u), a);
    arb_set(acb_realref(v), b);
    arb_set(acb_realref(w), z);
    acb_hypgeom_jacobi_p(t, t, u, v, w, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
    acb_clear(w);
}

void
arb_hypgeom_gegenbauer_c(arb_t res, const arb_t n, const arb_t m, const arb_t z, slong prec)
{
    acb_t t, u, v;
    acb_init(t);
    acb_init(u);
    acb_init(v);
    arb_set(acb_realref(t), n);
    arb_set(acb_realref(u), m);
    arb_set(acb_realref(v), z);
    acb_hypgeom_gegenbauer_c(t, t, u, v, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

void
arb_hypgeom_laguerre_l(arb_t res, const arb_t n, const arb_t m, const arb_t z, slong prec)
{
    acb_t t, u, v;
    acb_init(t);
    acb_init(u);
    acb_init(v);
    arb_set(acb_realref(t), n);
    arb_set(acb_realref(u), m);
    arb_set(acb_realref(v), z);
    acb_hypgeom_laguerre_l(t, t, u, v, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

void
arb_hypgeom_hermite_h(arb_t res, const arb_t nu, const arb_t z, slong prec)
{
    acb_t t, u;
    acb_init(t);
    acb_init(u);
    arb_set(acb_realref(t), nu);
    arb_set(acb_realref(u), z);
    acb_hypgeom_hermite_h(t, t, u, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
}

void
arb_hypgeom_legendre_q(arb_t res, const arb_t n, const arb_t m, const arb_t z, int type, slong prec)
{
    acb_t t, u, v;
    acb_init(t);
    acb_init(u);
    acb_init(v);
    arb_set(acb_realref(t), n);
    arb_set(acb_realref(u), m);
    arb_set(acb_realref(v), z);
    acb_hypgeom_legendre_q(t, t, u, v, type, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

void
arb_hypgeom_dilog(arb_t res, const arb_t z, slong prec)
{
    acb_t t;
    acb_init(t);
    arb_set(acb_realref(t), z);
    acb_hypgeom_dilog(t, t, prec);
    if (acb_is_finite(t) && acb_is_real(t))
        arb_swap(res, acb_realref(t));
    else
        arb_indeterminate(res);
    acb_clear(t);
}

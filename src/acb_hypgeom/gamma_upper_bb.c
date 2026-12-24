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
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    Gamma(s, z) for exact s of few bits and exact z of many bits, by the
    bit-burst algorithm: Gamma(s, z_0) at a point z_0 of few bits close to
    z (by the methods for such points, which sum by binary splitting),
    then Taylor steps z_j -> z_(j+1) to the truncations of z to twice as
    many bits, by the differential equation z G'' = (s - 1 - z) G' of
    G(z) = Gamma(s, z), with G'(z) = -z^(s-1) e^(-z).  The Taylor
    coefficients a_n of G at z_j satisfy

        z_j (n+2)(n+1) a_(n+2) = (s - 1 - z_j - n)(n+1) a_(n+1) - n a_n,

    and the terms y_n = a_n h^n, h = z_(j+1) - z_j, are summed by binary
    splitting (bb_taylor.c).  The tail is bounded by a geometric majorant:
    |y_(n+2)| <= alpha |h| |y_(n+1)| + beta |h|^2 |y_n| for n >= N with
    alpha = max((|s - 1 - z_j| + N) / (|z_j| (N + 2)), 1 / |z_j|) and
    beta = 1 / (|z_j| (N + 2)), so that |y_(N+k)| <= C t^k for
    t = q |h|, q^2 = alpha q + beta, C = max(|y_N|, |y_(N+1)| / t).
*/

typedef struct
{
    acb_t hz, h2z, w;    /* h conj(z_j), h^2 conj(z_j), s - 1 - z_j */
    arb_t zz;            /* |z_j|^2 */
}
gbb_param;

static void
gbb_leaf(acb_ptr c, arb_t den, slong n, const void * param)
{
    const gbb_param * G = param;

    /* c0 = (w - n)(n+1) h conj(z_j), c1 = -n h^2 conj(z_j) */
    acb_sub_si(c, G->w, n, ARF_PREC_EXACT);
    acb_mul_ui(c, c, n + 1, ARF_PREC_EXACT);
    acb_mul(c, c, G->hz, ARF_PREC_EXACT);
    acb_mul_si(c + 1, G->h2z, -n, ARF_PREC_EXACT);
    arb_mul_ui(den, G->zz, (n + 2) * (n + 1), ARF_PREC_EXACT);
}

/* z rounded to multiples of 2^-r, toward zero */
static void
gbb_trunc(acb_t y, const acb_t z, slong r)
{
    int i;
    for (i = 0; i < 2; i++)
    {
        arb_srcptr x = i ? acb_imagref(z) : acb_realref(z);
        arb_ptr t = i ? acb_imagref(y) : acb_realref(y);
        arf_mul_2exp_si(arb_midref(t), arb_midref(x), r);
        if (arf_sgn(arb_midref(t)) >= 0)
            arf_floor(arb_midref(t), arb_midref(t));
        else
            arf_ceil(arb_midref(t), arb_midref(t));
        arf_mul_2exp_si(arb_midref(t), arb_midref(t), -r);
        mag_zero(arb_radref(t));
    }
}

static double
gbb_abs_d(const acb_t x)
{
    return hypot(arf_get_d(arb_midref(acb_realref(x)), ARF_RND_UP),
                 arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_UP));
}

/* log2 |x| (upper; -1e300 for 0) */
static double
gbb_log2(const acb_t x)
{
    mag_t m;
    double r;
    mag_init(m);
    acb_get_mag(m, x);
    r = mag_is_zero(m) ? -1e300 : mag_get_d_log2_approx(m);
    mag_clear(m);
    return r;
}

static double
gbb_logadd(double a, double b)
{
    if (a < b)
    {
        double t = a; a = b; b = t;
    }
    if (b < -1e299)
        return a;
    return a + log2(1.0 + exp2(b - a));
}

/* the number of terms for 2^-wp relative to the first ones, from the
   majorant recurrence in logarithms; 0 if it does not get there */
static slong
gbb_terms(double aw, double azj, double lh, double l0, double l1, slong wp)
{
    double la, lb, mn, mn1, mx, t;
    slong n;

    mx = fmax(l0, l1);
    if (!(mx > -1e299))
        return 2;
    mn = l0;
    mn1 = l1;
    for (n = 0; n < 10000000; n++)
    {
        la = log2((aw + n) / (azj * (n + 2))) + lh;
        lb = (n == 0) ? -1e300 : log2(n / (azj * (n + 2.0) * (n + 1.0))) + 2 * lh;
        t = gbb_logadd(la + mn1, lb + mn);
        mn = mn1;
        mn1 = t;
        if (n > 4 && la < -1.0 && fmax(mn, mn1) < mx - wp - 10)
            return n + 2;
    }
    return 0;
}

int
_acb_hypgeom_gamma_upper_bb(acb_t res, const acb_t s, const acb_t z, slong prec)
{
    acb_t z0, z1, h, G, G1, t, u, S0, S1;
    acb_ptr X;
    gbb_param P;
    _acb_hypgeom_bbt_rec R;
    slong wp, r, ez, N;
    double zn;
    int ok = 0;

    if (!acb_is_exact(s) || !acb_is_exact(z) || acb_is_zero(z))
        return 0;

    zn = gbb_abs_d(z);
    if (!(zn > 1e-30 && zn < 1e300))
        return 0;
    ez = (slong) floor(log2(zn));

    /* the first point: 32 bits after the leading one, or after the
       binary point for |z| >= 1 */
    r = FLINT_MAX(32, 32 - ez);

    /* (away from the cut on the negative real axis) */
    if (arf_sgn(arb_midref(acb_realref(z))) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), -r + 4) < 0)
        return 0;

    wp = prec + 30;

    acb_init(z0); acb_init(z1); acb_init(h); acb_init(G); acb_init(G1);
    acb_init(t); acb_init(u); acb_init(S0); acb_init(S1);
    X = _acb_vec_init(2);
    acb_init(P.hz); acb_init(P.h2z); acb_init(P.w); arb_init(P.zz);
    R.d = 2;
    R.leaf = gbb_leaf;
    R.param = &P;

    gbb_trunc(z0, z, r);
    if (acb_is_zero(z0) || acb_equal(z0, z))
        goto cleanup;

    /* G(z_0), G'(z_0) = -z_0^(s-1) e^(-z_0) */
    acb_hypgeom_gamma_upper(G, s, z0, 0, wp);
    acb_sub_ui(t, s, 1, wp);
    acb_pow(G1, z0, t, wp);
    acb_neg(t, z0);
    acb_exp(t, t, wp);
    acb_mul(G1, G1, t, wp);
    acb_neg(G1, G1);

    if (!acb_is_finite(G) || !acb_is_finite(G1))
        goto cleanup;

    while (!acb_equal(z0, z))
    {
        double azj, aw;

        r = 2 * r;
        gbb_trunc(z1, z, r);
        acb_sub(h, z1, z0, ARF_PREC_EXACT);
        if (acb_is_zero(h))
            continue;

        /* the parameters of the recurrence */
        acb_conj(t, z0);
        acb_mul(P.hz, h, t, ARF_PREC_EXACT);
        acb_mul(P.h2z, P.hz, h, ARF_PREC_EXACT);
        acb_sub_ui(P.w, s, 1, ARF_PREC_EXACT);
        acb_sub(P.w, P.w, z0, ARF_PREC_EXACT);
        arb_sqr(P.zz, acb_realref(z0), ARF_PREC_EXACT);
        arb_addmul(P.zz, acb_imagref(z0), acb_imagref(z0), ARF_PREC_EXACT);

        azj = gbb_abs_d(z0);
        aw = gbb_abs_d(P.w);

        /* y_0 = G, y_1 = h G' */
        acb_mul(t, G1, h, wp);
        /* (relative to |G|, whose exponent need not fit a double) */
        acb_div(u, t, G, 30);
        N = gbb_terms(aw, azj, gbb_log2(h), 0.0, gbb_log2(u), wp);
        if (N == 0)
            goto cleanup;

        acb_set(X + 0, t);
        acb_set(X + 1, G);
        _acb_hypgeom_bbt_sum(X, S0, S1, &R, N, wp);

        /* the tail */
        {
            arb_t al, be, q, tt, C, v, e0, e1;
            mag_t m;

            arb_init(al); arb_init(be); arb_init(q); arb_init(tt); arb_init(C);
            arb_init(v); arb_init(e0); arb_init(e1);
            mag_init(m);

            /* alpha = max((|w| + N) / (|z_j| (N + 2)), 1 / |z_j|) */
            acb_abs(al, P.w, 30);
            arb_add_ui(al, al, N, 30);
            arb_div_ui(al, al, N + 2, 30);
            arb_one(v);
            arb_max(al, al, v, 30);
            acb_abs(v, z0, 30);
            arb_div(al, al, v, 30);
            /* beta = 1 / (|z_j| (N + 2)) */
            arb_mul_ui(be, v, N + 2, 30);
            arb_inv(be, be, 30);
            /* q = (alpha + sqrt(alpha^2 + 4 beta)) / 2, t = q |h| */
            arb_sqr(q, al, 30);
            arb_addmul_ui(q, be, 4, 30);
            arb_sqrt(q, q, 30);
            arb_add(q, q, al, 30);
            arb_mul_2exp_si(q, q, -1);
            acb_abs(v, h, 30);
            arb_mul(tt, q, v, 30);
            arb_get_ubound_arf(arb_midref(tt), tt, 30);
            mag_zero(arb_radref(tt));

            if (arf_cmp_2exp_si(arb_midref(tt), -1) < 0)
            {
                /* C = max(|y_N|, |y_(N+1)| / t) */
                acb_get_mag(m, X + 1);
                arf_set_mag(arb_midref(C), m);
                acb_get_mag(m, X + 0);
                arf_set_mag(arb_midref(v), m);
                mag_zero(arb_radref(v));
                arb_div(v, v, tt, 30);
                arb_max(C, C, v, 30);
                /* e0 = C / (1 - t), e1 = C (N / (1 - t) + t / (1 - t)^2) */
                arb_sub_ui(v, tt, 1, 30);
                arb_neg(v, v);
                arb_div(e0, C, v, 30);
                arb_mul_ui(e1, e0, N, 30);
                arb_sqr(q, v, 30);
                arb_div(q, tt, q, 30);
                arb_addmul(e1, C, q, 30);

                arb_get_mag(m, e0);
                acb_add_error_mag(S0, m);
                arb_get_mag(m, e1);
                acb_add_error_mag(S1, m);
                ok = 1;
            }

            arb_clear(al); arb_clear(be); arb_clear(q); arb_clear(tt); arb_clear(C);
            arb_clear(v); arb_clear(e0); arb_clear(e1);
            mag_clear(m);
        }

        if (!ok)
            goto cleanup;
        ok = 0;

        /* G(z_(j+1)) = S0, G'(z_(j+1)) = S1 / h */
        acb_swap(G, S0);
        acb_div(G1, S1, h, wp);
        acb_swap(z0, z1);

        if (!acb_is_finite(G))
            goto cleanup;
    }

    ok = (acb_rel_accuracy_bits(G) >= prec - 10);
    if (ok)
        acb_set_round(res, G, prec);

cleanup:
    acb_clear(z0); acb_clear(z1); acb_clear(h); acb_clear(G); acb_clear(G1);
    acb_clear(t); acb_clear(u); acb_clear(S0); acb_clear(S1);
    _acb_vec_clear(X, 2);
    acb_clear(P.hz); acb_clear(P.h2z); acb_clear(P.w); arb_clear(P.zz);
    return ok;
}

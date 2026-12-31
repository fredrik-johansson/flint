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
    Cartesian jets of the incomplete gamma functions in the parameter and
    the argument,

        res[j z_len + k] = (d/ds)^j (d/dz)^k F(s, z) / (j! k!),

    j < s_len, k < z_len, for F = Gamma(s, z), Q(s, z), z^(-s) Gamma(s, z)
    (upper, regularized = 0, 1, 2) and gamma(s, z), P(s, z),
    gamma*(s, z) = z^(-s) P(s, z) (lower), as in acb_hypgeom_gamma_upper
    and acb_hypgeom_gamma_lower.

    In the parameter (k = 0), with s = s0 + e:

    * by the series gamma*(s, z) = e^(-z) sum_k z^k / Gamma(s + 1 + k),
      which is entire in s and z, in series arithmetic in e
      (acb_hypgeom_pfq_series_direct with the lower parameter s + 1 + e,
      regularized), for moderate |s| and |z|; then P = z^s gamma*,
      gamma = Gamma(s) P, Q = 1 - P, Gamma(s, z) = Gamma(s) Q.  At a
      nonpositive integer s0 = -m, Q vanishes at e = 0 and Gamma(s) has a
      pole: Gamma(s, z) = [e Gamma(e - m)] [Q / e] with
      e Gamma(e - m) = (-1)^m (pi e / sin(pi e)) / Gamma(1 + m - e).  Near
      (but not at) such a point the product cancels and the DFT is used;
    * else by the DFT on a circle (_acb_hypgeom_jet_dft), with the
      aliasing bounded by the bounds along the integration contour
      (_acb_hypgeom_gamma_incomplete_integration_bounds) times bounds for
      1/Gamma(s) and z^(-s) on the disk, or by a ball evaluation where
      those fail (near the poles of Gamma(s)).

    At the midpoints of the input, plus a bound for the variation of the
    coefficients over the input balls by Cauchy's estimate on a disk in s
    and the derivative in z (as in bessel_jet.c).

    In the argument (k >= 1): with s = s0 + e as a series and sgn = -1
    (upper) or +1 (lower), d/dz Gamma(s, z) = sgn z^(s-1) e^(-z), so for
    regularized = 0, 1 the coefficients are sgn g_(k-1) / k with
    g(h) = (z + h)^(s-1) e^(-z-h) (divided by Gamma(s) for 1), and
    (z + h) g' = (s - 1 - z - h) g gives

        z (k+1) g_(k+1) = (s - 1 - z - k) g_k - g_(k-1),   g_0 = z^(s-1) e^(-z);

    for regularized = 2, F = z^(-s) G (G = Gamma(s, z), or gamma(s, z) /
    Gamma(s)) satisfies (z + h) F' = -s F + sgn c e^(-z-h) with c = 1, or
    1 / Gamma(s), so

        z (k+1) a_(k+1) = -(s + k) a_k + sgn c e^(-z) (-1)^k / k!.

    These run in ball arithmetic on the input balls, from the jet a_0 in
    s, which encloses the coefficients on the balls, so they need no
    further error bound.
*/

#include <math.h>
#include "fmpq.h"
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "arb_hypgeom.h"
#include "arb_poly.h"

typedef struct
{
    int upper;
    int regularized;
    acb_srcptr z;
}
gjet_param;

static void
gjet_value(acb_t res, int upper, int regularized, const acb_t s, const acb_t z, slong prec)
{
    if (upper)
        acb_hypgeom_gamma_upper(res, s, z, regularized, prec);
    else
        acb_hypgeom_gamma_lower(res, s, z, regularized, prec);
}

static int
gjet_eval(acb_t res, const acb_t s, void * param, slong prec)
{
    const gjet_param * p = param;
    gjet_value(res, p->upper, p->regularized, s, p->z, prec);
    return acb_is_finite(res);
}

/* M >= sup |F| for s in the ball s (z the ball p->z): the bound along
   the contour for Gamma(s, z) or gamma(s, z), times sup |1/Gamma(s)| (Q, P,
   gamma*) and sup |z^(-s)| (z^(-s) Gamma(s, z), gamma*) on the balls; where that
   fails (near a pole of Gamma(s)), F on the ball */
static int
gjet_bound_z(mag_t M, const acb_t s, const acb_t z, int upper, int regularized)
{
    mag_t Ds, t;
    acb_t u;
    int ok;

    mag_init(Ds); mag_init(t);
    acb_init(u);

    /* (P and gamma* of the lower function by 1 + |Q|, which is entire in
       s: the bound of gamma(s, z) is infinite at the poles) */
    if (!upper && (regularized == 1 || regularized == 2))
    {
        ok = gjet_bound_z(M, s, z, 1, 1);
        if (ok)
        {
            mag_add_ui(M, M, 1);
            if (regularized == 2)
            {
                acb_neg(u, s);
                acb_pow(u, z, u, 32);
                acb_get_mag(t, u);
                mag_mul(M, M, t);
            }
            ok = mag_is_finite(M);
        }
        if (ok)
        {
            mag_clear(Ds); mag_clear(t);
            acb_clear(u);
            return 1;
        }
    }

    ok = _acb_hypgeom_gamma_incomplete_integration_bounds(M, Ds, s, z, upper)
            && mag_is_finite(M);
    /* 1 / Gamma(s) for Q, P and gamma* (not for z^(-s) Gamma(s, z)) */
    if (ok && (regularized == 1 || (regularized == 2 && !upper)))
    {
        acb_rgamma(u, s, 32);
        acb_get_mag(t, u);
        mag_mul(M, M, t);
    }
    if (ok && regularized == 2)
    {
        acb_neg(u, s);
        acb_pow(u, z, u, 32);
        acb_get_mag(t, u);
        mag_mul(M, M, t);
    }
    ok = ok && mag_is_finite(M);

    if (!ok)
    {
        gjet_value(u, upper, regularized, s, z, 64);
        ok = acb_is_finite(u);
        if (ok)
            acb_get_mag(M, u);
    }

    mag_clear(Ds); mag_clear(t);
    acb_clear(u);
    return ok;
}

static int
gjet_bound(mag_t M, const acb_t s, void * param)
{
    const gjet_param * p = param;
    return gjet_bound_z(M, s, p->z, p->upper, p->regularized);
}

/* sup |dF/dz| on the balls s, z */
static int
gjet_bound_dz(mag_t D, const acb_t s, const acb_t z, int upper, int regularized)
{
    acb_t u, v;
    mag_t t;
    int ok = 1;

    acb_init(u); acb_init(v);
    mag_init(t);

    if (regularized == 2)
    {
        /* |s / z| sup |F| + |e^(-z) / z| */
        ok = gjet_bound_z(D, s, z, upper, regularized);
        acb_div(u, s, z, 32);
        acb_get_mag(t, u);
        mag_mul(D, D, t);
        acb_neg(u, z);
        acb_exp(u, u, 32);
        acb_div(u, u, z, 32);
        acb_get_mag(t, u);
        mag_add(D, D, t);
    }
    else
    {
        /* |z^(s-1) e^(-z)| (/ |Gamma(s)|), with the bits of the exponents */
        slong xp = 32 + _acb_hypgeom_exp_bits(s, z);
        acb_sub_ui(u, s, 1, xp);
        acb_pow(u, z, u, xp);
        acb_neg(v, z);
        acb_exp(v, v, xp);
        acb_mul(u, u, v, 32);
        if (regularized == 1)
        {
            acb_rgamma(v, s, xp);
            acb_mul(u, u, v, 32);
        }
        acb_get_mag(D, u);
    }

    ok = ok && mag_is_finite(D);

    acb_clear(u); acb_clear(v);
    mag_clear(t);
    return ok;
}

/* exp(e log x) x^c as a series in e, mod e^len */
static void
gjet_pow_series(acb_ptr res, const acb_t x, const acb_t c, slong len, slong prec)
{
    acb_t u;
    slong k;

    acb_init(u);
    acb_pow(res, x, c, prec);
    if (len > 1)
    {
        acb_log(u, x, prec);
        for (k = 1; k < len; k++)
        {
            acb_mul(res + k, res + k - 1, u, prec);
            acb_div_ui(res + k, res + k, k, prec);
        }
    }
    acb_clear(u);
}

/* The cancellation in the series of gjet_series, evaluated: the largest
   term against the sum, whose size follows from gamma(s, z) at 64 bits
   (first form: sum_k z^k / Gamma(s + 1 + k) = e^z z^(-s) gamma(s, z) /
   Gamma(s); Kummer's form: gamma(s, z) z^(-s) / Gamma(s)).  For |s|
   comparable to |z| the classical (|z| -+ Re z) / log 2 is far too high:
   the terms decrease from the first one when |z| < |s + 1| (s ~ 1.44 10^6
   + 3.9 10^5 i, z ~ 0.81 s: 61600 bits by that, which sent the jet at
   8192 bits to the DFT, 1.8 s against 0.03 s for the value).  Returns
   fallback where gamma(s, z) is not bounded away from 0 at 64 bits. */
static double
gjet_series_loss_eval(const acb_t s, const acb_t z, int kummer, double fallback)
{
    acb_t g, l, t;
    mag_t mg;
    double lS, lt, lmax, sr, si, az;
    slong k, kmax;

    slong xp = 64 + _acb_hypgeom_exp_bits(s, z);

    acb_init(g); acb_init(l); acb_init(t);
    mag_init(mg);
    lS = -HUGE_VAL;
    acb_hypgeom_gamma_lower(g, s, z, 0, 64);
    if (acb_is_finite(g) && !acb_contains_zero(g))
    {
        /* log |sum| relative to the first term 1 / Gamma(s + 1): log |gamma|
           - Re(s log z) - Re lgamma(s) (+ Re z for the first form) + Re
           lgamma(s + 1), in ball arithmetic with the bits of these sizes,
           which are large for large |s| (and log |gamma| to absolute
           accuracy from its relative accuracy) */
        acb_log(g, g, xp);
        acb_log(l, z, xp);
        acb_mul(l, l, s, xp);
        acb_sub(g, g, l, xp);
        acb_lgamma(t, s, xp);
        acb_sub(g, g, t, xp);
        if (!kummer)
            acb_add(g, g, z, xp);
        acb_add_ui(t, s, 1, xp);
        acb_lgamma(t, t, xp);
        acb_add(g, g, t, xp);
        if (arb_is_finite(acb_realref(g)) && mag_cmp_2exp_si(arb_radref(acb_realref(g)), 4) < 0)
            lS = arf_get_d(arb_midref(acb_realref(g)), ARF_RND_NEAR);
    }
    acb_clear(g); acb_clear(l); acb_clear(t);
    mag_clear(mg);
    if (!(lS > -1e300 && lS < 1e300))
        return fallback;

    /* the largest term relative to the first (first form:
       |z|^k / |s + 1|_k; Kummer's: |s|_k |z|^k / (|s + 1|_k k!), whose
       ratio is |s + k| |z| / (|s + 1 + k| (k + 1))) */
    sr = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
    si = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
    if (sr < -1e5)
        return fallback;
    az = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    lt = lmax = 0.0;
    kmax = (slong) fmin(1e8, 4.0 * az + 2.0 * hypot(sr, si) + 100.0);
    for (k = 0; k < kmax; k++)
    {
        double d1 = fmax(hypot(sr + 1.0 + k, si), 1e-300), r;
        if (kummer)
            r = log(hypot(sr + k, si) * az / (d1 * (k + 1.0)));
        else
            r = log(az / d1);
        lt += r;
        if (lt > lmax)
            lmax = lt;
        /* (beyond -Re s the ratios decrease: past the largest term) */
        if (r < 0.0 && k + 1.0 >= -sr)
            break;
    }
    if (!(lmax > -1e300 && lmax < 1e300))
        return fallback;
    return fmax((lmax - lS) * 1.4426950408889634, 0.0) + 4.0;
}

/* log2 of an estimate of |P(s, z)| (Re s > 0 large, |z| below |s|; 0
   where it does not apply): the leading term z^s e^(-z) / Gamma(s + 1)
   times the sum of the terms, about (s + 1) / (s + 1 - |z|), at most
   sqrt(s) */
static double
gjet_log2_p(const acb_t s, const acb_t z)
{
    double sr = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
    double si = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
    double zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    double zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    double za = hypot(zr, zi), sa = hypot(sr, si), lp = 0.0;
    acb_t lg, t;
    slong xp;

    if (!(sr > 1.0 && sa < 1e300 && za > 1e-300 && za < sa))
        return 0.0;

    /* Re(s log z - z - lgamma(s + 1)) in ball arithmetic with the bits
       of its terms (they cancel for large s) */
    xp = 64 + _acb_hypgeom_exp_bits(s, z);
    acb_init(lg); acb_init(t);
    acb_add_ui(lg, s, 1, xp);
    acb_lgamma(lg, lg, xp);
    acb_log(t, z, xp);
    acb_mul(t, t, s, xp);
    acb_sub(t, t, z, xp);
    acb_sub(t, t, lg, xp);
    if (arb_is_finite(acb_realref(t)) && mag_cmp_2exp_si(arb_radref(acb_realref(t)), 4) < 0)
        lp = 1.4426950408889634 * (arf_get_d(arb_midref(acb_realref(t)), ARF_RND_NEAR)
            + log((sa + 1.0) / fmax(sa + 1.0 - za, sqrt(sa))));
    acb_clear(lg); acb_clear(t);
    return FLINT_MIN(lp, 0.0);
}

/* whether P(s, z) is small, by more than 20 bits */
static int
gjet_lower_small(const acb_t s, const acb_t z)
{
    return gjet_log2_p(s, z) < -20.0;
}

/*
    The jet in s by the series for gamma*(s, z) at exact s, z.  Returns 0
    if not applicable (the caller then checks the accuracy).
*/
static int
gjet_series(acb_ptr res, int upper, int regularized, const acb_t s, const acb_t z,
    slong len, slong prec)
{
    acb_poly_t a, b, w, F;
    acb_ptr G, E, T;
    acb_t t, u;
    double zr, zi, zabs, sabs, loss;
    slong wp, k, m = 0, len1;
    acb_ptr Gam = NULL;
    int ok = 0, at_pole = 0, kummer, nonreg, need_gamma, ptiny, cplx, bs;
    double tt;

    if (!acb_is_exact(s) || !acb_is_exact(z) || acb_is_zero(z))
        return 0;

    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    zabs = hypot(zr, zi);
    sabs = hypot(arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR),
                 arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR));

    /* the cancellation in the sum, about (|z| - Re z) / log 2 bits for
       sum_k z^k / Gamma(s + 1 + k) (the terms grow like |z|^k / k!, the
       sum like e^z), and (|z| + Re z) / log 2 bits for Kummer's form
       sum_k (s)_k (-z)^k / (Gamma(s + 1 + k) k!) (= gamma* without the
       factor e^(-z)); the form with less */
    kummer = (zr < 0.0);

    /* (as for the values: the first form for |z| < |s|, whose terms
       decrease from the first, also with Re z < 0; Gamma(1 + 200i + e, 30
       pi e^(2.5i)) at 256 bits by Kummer's form, 369 terms at 331 bits,
       9 times the value, which takes the first form, 213 terms at 272
       bits) */
    if (kummer && zabs < sabs)
        kummer = 0;

    /* (the upper function where P is below 2^-prec: a few terms, whose
       bound for the rest is as small, and Q = 1 - P; complex s ~ 2^20
       (11 + 3i) / 8, z ~ 0.81 s at 4096 bits 1.3 ms, against 14 ms by
       the expansion at the end point; this is what happened while the
       term count took log2 |z| from the exponent of z) */
    ptiny = upper && !kummer && gjet_log2_p(s, z) < -(double) (prec + 40);
    if (ptiny)
    {
        loss = 0.0;
        goto have_loss;
    }

    /* The number of terms: for the first form, with the ratio
       |z| / |s + 1 + k| ~ (|z| / |s|) e^(-k / |s|) of the terms, N with
       N L + N^2 / (2 |s|) = prec log 2, L = log(|s| / |z|), that is
       N = |s| (sqrt(L^2 + 2 prec log 2 / |s|) - L) (also for |z| > |s|,
       where the terms grow first); for Kummer's form N with
       N log(N / (e |z|)) = prec log 2 + |z|, plus |s|.
       Only for at most about 4 prec terms, where the series costs less
       than the integration (s = 10^4, z = 9900: 1024 bits, 3700 terms,
       10 against 13 ms; 256 bits, 1800 terms, 3.5 against 1.5 ms). */
    {
        double nt;
        if (kummer)
        {
            /* (the terms decrease like |z|^k / k! beyond |s|: N with
               N log(N / (e |z|)) = prec log 2 + |z| (the depth below the
               largest term, e^|z|, with the cancellation), plus |s|; it was
               |z| + 2 prec, Gamma(1.625, -0.63 (1 + pi 2^-10)) at 33220
               bits: 66000 terms estimated, 2.8 s by the DFT against 0.11
               s by the series) */
            double c = (prec + 10) * 0.6931471805599453 + zabs, N = fmax(c, 2.0);
            int it;
            for (it = 0; it < 30; it++)
                N = c / fmax(log(N / (2.718281828459045 * fmax(zabs, 1e-300))), 1.0);
            nt = N + sabs + 10.0;
        }
        else
        {
            double L = log((sabs + 1.0) / zabs);
            double c = 2.0 * (prec + 10) * 0.6931471805599453;
            /* (as c / (sqrt(L^2 + c / (|s| + 1)) + L), without the
               cancellation for huge |s|) */
            nt = c / (sqrt(L * L + c / (sabs + 1.0)) + L) + 10.0;
        }
        /* (the time of a term: for exact short data above 600 bits, where
           the sum goes by binary splitting (pfq_series_sum), about (0.45 +
           p / 30000) us, twice that for complex data: s ~ 2^20 (11 + 3i)
           / 8, z ~ s, 274000 terms at 33220 bits 0.74 s; else about (0.8
           + h / 200) (1 + p / 30000) us for s of h bits, three times that
           for complex data) */
        cplx = !(acb_is_real(s) && acb_is_real(z));
        bs = prec > 600 && acb_bits(s) < 0.1 * prec && acb_bits(z) < 0.1 * prec;
        if (bs)
            tt = (0.45 + prec / 30000.0) * (cplx ? 2.1 : 1.0);
        else
            tt = (0.8 + acb_bits(s) / 200.0) * (1.0 + prec / 30000.0) * (cplx ? 3.0 : 1.0);

        /* (more for the lower function where P is small, which the
           other methods compute as 1 - Q, and by binary splitting where
           that costs less than 1.5 times the estimate of the other
           methods, some microseconds a unit: Gamma(s + e, z) at the s
           above, z = s - 2 s^(1/3), 33220 bits, 9.9 s by the integration;
           6 times for |z| <= 1.1 |s|, where the jets of the integration
           cost far more than its values, which the estimate is for:
           complex s ~ 2^20 (11 + 3i) / 8, z ~ s + 2 s^(1/3), len 3,
           33220 bits, 13.7 s by the integration (the start piece step by
           step), 1.9 s by the series, the value 0.4 s; but at z ~ 1.6 s,
           s ~ 2^17, 0.24 against 1.0 s) */
        if (!(nt <= 4.0 * prec + 100.0)
            && !(!upper && nt <= 64.0 * prec + 1000.0 && gjet_lower_small(s, z))
            && !(bs && nt < 1e8 && nt * tt <= ((zabs <= 1.1 * sabs) ? 6.0 : 1.5)
                    * _acb_hypgeom_gamma_upper_cost(s, z, prec)))
            return 0;
        /* (for z of many bits, where each term costs a product with a
           long number, about 2.8 + 0.0015 wp units: only if that is below
           the DFT of the values, which costs some ten of them; Gamma(s, z)
           at s ~ 2^40 (11/8 + 3i/8), z ~ 0.81 s: 3400 terms at 1024 bits
           8.6 ms against 1 ms by the DFT, 27000 terms at 8192 bits 0.25
           against 0.05 s (ratio 30 to 40); s ~ 2^20, 3500 terms at 1024
           bits (ratio 15) 3.9 against 1 ms; but s = 1408.25, z ~ s/16 at
           33220 bits (ratio 5.7) 0.083 against 4.0 s, z ~ 0.8 s at 1024
           bits (ratio 8) 1.9 against 54 ms, and z ~ s 0.11 against 2.8 s
           at 33220 bits; these ratios are by the estimate of the values
           before its number of terms of the series was converged, which
           is up to some times lower: with that, the s = 1408.25 cases have
           ratios 21 to 29, the threshold 10 was raised to 40) */
        if (acb_bits(z) > 128
            && nt * (2.8 + 0.0015 * prec) > 40.0 * _acb_hypgeom_gamma_upper_cost(s, z, prec))
            return 0;
        /* (for short z, about (0.8 + h / 200) (1 + prec / 30000) us a term
           for s of h bits, three times that for complex data, against
           some microseconds a unit of the estimate of the other methods,
           times 1.5 for their jets: Gamma(s, 13 s / 16) at s = 2^300 11/8
           took 9.8 ms by the series at 1024 bits, 2.0 ms by the expansion
           at the end point, 33 against 5.7 ms at 4096 bits; s ~ 2^20 15
           against 4.8 ms.  Only where that expansion applies: otherwise
           the integration or the DFT, s = 1408.25, z ~ 0.81 s, 1024 bits
           1.7 against 75 ms.  Not where the other methods cancel: the
           lower function as 1 - Q where P is small.) */
        else if (acb_bits(z) <= 128 && nt > 200.0 && !(!upper && gjet_lower_small(s, z)))
        {
            double tw;
            if (nt * tt > 1.5 * _acb_hypgeom_gamma_upper_cost(s, z, prec)
                && _acb_hypgeom_gamma_endpoint_terms(&tw,
                    arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR),
                    arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR),
                    zr, zi, prec + 10) > 0)
                return 0;
        }
    }
    loss = (zabs - fabs(zr)) * 1.4426950408889634;
    /* (for larger |s|, at precision where the evaluation at 64 bits
       costs little) */
    /* (also below, where the default is large: complex s ~ 2^20, z ~
       0.81 s at 128 bits, (|z| - Re z) / log 2 = 43000 bits against
       none, and the lower jets fell to 1 - Q) */
    if ((prec >= 256 || loss > 0.5 * prec) && sabs >= 8.0)
        loss = gjet_series_loss_eval(s, z, kummer, loss);

    /* (upper: and the cancellation in Q = 1 - P, where |z| exceeds |s|
       and Q ~ z^(s-1) e^(-z) / Gamma(s) is small: Gamma(3.5, 40), len 3,
       at 33220 bits fell 46 bits short and went to the endpoint
       expansion, 2.6 s against 0.02 s) */
    if (upper && zabs > sabs + 2.0)
    {
        acb_t lg;
        double lq;
        acb_init(lg);
        /* (at a nonpositive integer s = -m, the scale of the residue of
           Gamma, 1 / m!, in place of log Gamma(s) = inf: Gamma(e, 164),
           len 2, at 16384 bits fell 216 bits short and went to the
           integration, 3 s against 0.03 s at s = 1/4) */
        if (acb_is_int(s) && arb_is_nonpositive(acb_realref(s)))
        {
            acb_sub_ui(lg, s, 1, 53);
            acb_neg(lg, lg);
            acb_lgamma(lg, lg, 53);
            acb_neg(lg, lg);
        }
        else
            acb_lgamma(lg, s, 53);
        lq = (arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR) - 1.0) * log(zabs)
            - arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR) * atan2(zi, zr) - zr
            - arf_get_d(arb_midref(acb_realref(lg)), ARF_RND_NEAR);
        if (lq < 0.0)
            loss += -lq * 1.4426950408889634;
        acb_clear(lg);
    }

    if (!(loss <= 4.0 * (double) prec))
        return 0;

have_loss:
    /* Gamma(s, z) at a nonpositive integer s0 = -m: one more coefficient
       of Q; near (not at) such a point the product cancels */
    if (upper && regularized != 1)
    {
        if (acb_is_int(s) && arb_is_nonpositive(acb_realref(s)))
        {
            /* (s = -m: a double beyond 2^53 is an integer, and
               s ~ -1.4 10^58 did not fit in an slong) */
            at_pole = 1;
            if (arf_cmpabs_ui(arb_midref(acb_realref(s)), 4 * prec + 20) > 0)
                return 0;
            m = -arf_get_si(arb_midref(acb_realref(s)), ARF_RND_DOWN);
        }
        else
        {
            /* the distance to the nonpositive integers */
            double sr = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
            double si = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
            if (sr < 0.5 && hypot(sr - floor(sr + 0.5), si) < 0.25)
                return 0;
        }
    }

    len1 = len + at_pole;
    /* (with the bits of the exponent s log z of z^s: for s ~ 2^40 the
       lower jets fell 25 bits short) */
    wp = prec + (slong) loss + 2 * len1 + 20 + _acb_hypgeom_exp_bits(s, z);

    acb_poly_init(a); acb_poly_init(b); acb_poly_init(w); acb_poly_init(F);
    G = _acb_vec_init(len1);
    E = _acb_vec_init(len1);
    T = _acb_vec_init(len1);
    acb_init(t); acb_init(u);

    /* sum_k z^k / Gamma(s + 1 + e + k), or (Kummer) sum_k (s + e)_k (-z)^k
       / (Gamma(s + 1 + e + k) k!) (the regularized pFq divides by
       Gamma(b + k) for the lower parameters b = s + 1 + e and 1) */
    /* (s + 1 exactly for exact s: near a pole, s = -10^4 - 2^-158 at 128
       bits, the rounding lost the distance to it, and the jet of
       gamma* was nan) */
    acb_add_ui(t, s, 1, FLINT_MAX(wp, acb_bits(s) + 2));
    acb_poly_set_coeff_acb(b, 0, t);
    acb_poly_set_coeff_si(b, 1, 1);
    /* The sum without the regularization, times R = 1 / Gamma(s + 1 + e):
       where Gamma(s + e) is needed as well, R = 1 / ((s + e) Gamma(s + e))
       from the one series (at 10^5 bits each such series costs 0.15 to
       0.35 s, the sum 0.12 to 0.16 s for |z| = 10^3 to 10^4); at the
       nonpositive integers s (where (s + 1)_k may vanish), the
       regularized sum */
    nonreg = !(acb_is_int(s) && arb_is_nonpositive(acb_realref(s)));
    need_gamma = !(regularized == 2 && !upper) && regularized != 1 && !at_pole;
    if (nonreg)
    {
        acb_ptr R = _acb_vec_init(len1), S = _acb_vec_init(len1), h = _acb_vec_init(2);
        int have = 0;

        acb_set(h, s);
        acb_one(h + 1);
        if (need_gamma)
        {
            Gam = _acb_vec_init(len);
            if (len > 1)
                _acb_poly_gamma_series(Gam, h, 2, len, wp);
            else
                acb_gamma(Gam, s, wp);
            _acb_poly_mullow(T, Gam, len, h, 2, len, wp);
            _acb_poly_inv_series(R, T, len, len, wp);
        }
        else
        {
            acb_add_ui(h, s, 1, FLINT_MAX(wp, acb_bits(s) + 2));
            _acb_poly_rgamma_series(R, h, 2, len1, wp);
        }

        /* (z of many bits and short s: rectangular splitting with exact
           short block numerators, as for the 0F1 jets of J and I, or
           baby-step giant-step (_acb_hypgeom_pfq_jet_rs); also below 1000
           bits, where the power series sum costs more and for complex s
           loses to the wrapping effect or gives no finite tail bound: s =
           1/2 + 100i, z ~ 30 pi, len 2 at 256 bits went to the
           integration, 10 times the value) */
        if (!ptiny && acb_bits(z) > FLINT_MIN(256, prec / 2) && acb_bits(s) <= 64)
        {
            acb_ptr pa = _acb_vec_init(6);
            /* pa: a, alpha, b_0, b_1, beta_0, beta_1 */
            acb_set(pa, s);
            acb_one(pa + 1);
            acb_add_ui(pa + 2, s, 1, ARF_PREC_EXACT);
            acb_one(pa + 3);
            acb_one(pa + 4);
            acb_zero(pa + 5);
            acb_neg(u, z);
            have = kummer ? _acb_hypgeom_pfq_jet_rs(S, pa, pa + 1, 1, pa + 2, pa + 4, 2, u, len1, wp)
                          : _acb_hypgeom_pfq_jet_rs(S, NULL, NULL, 0, pa + 2, pa + 4, 1, z, len1, wp);
            _acb_vec_clear(pa, 6);
        }
        if (!have)
        {
            if (kummer)
            {
                acb_poly_struct bb[2];
                acb_poly_init(bb); acb_poly_init(bb + 1);
                acb_poly_set(bb, b);
                acb_poly_one(bb + 1);
                acb_poly_set_coeff_acb(a, 0, s);
                acb_poly_set_coeff_si(a, 1, 1);
                acb_neg(t, z);
                acb_poly_set_acb(w, t);
                acb_hypgeom_pfq_series_direct(F, a, 1, bb, 2, w, 0, ptiny ? len1 + 2 : -1, len1, wp);
                acb_poly_clear(bb); acb_poly_clear(bb + 1);
            }
            else
            {
                acb_poly_set_acb(w, z);
                acb_hypgeom_pfq_series_direct(F, NULL, 0, b, 1, w, 0, ptiny ? len1 + 2 : -1, len1, wp);
            }
            acb_poly_fit_length(F, len1);
            for (k = F->length; k < len1; k++)
                acb_zero(F->coeffs + k);
            _acb_vec_set(S, F->coeffs, len1);
        }

        acb_poly_fit_length(F, len1);
        _acb_poly_mullow(F->coeffs, S, len1, R, len1, len1, wp);
        _acb_poly_set_length(F, len1);
        _acb_poly_normalise(F);

        _acb_vec_clear(R, len1);
        _acb_vec_clear(S, len1);
        _acb_vec_clear(h, 2);
    }
    else if (kummer)
    {
        acb_poly_struct bb[2];
        acb_poly_init(bb); acb_poly_init(bb + 1);
        acb_poly_set(bb, b);
        acb_poly_one(bb + 1);
        acb_poly_set_coeff_acb(a, 0, s);
        acb_poly_set_coeff_si(a, 1, 1);
        acb_neg(t, z);
        acb_poly_set_acb(w, t);
        acb_hypgeom_pfq_series_direct(F, a, 1, bb, 2, w, 1, -1, len1, wp);
        acb_poly_clear(bb); acb_poly_clear(bb + 1);
    }
    else
    {
        acb_poly_set_acb(w, z);
        acb_hypgeom_pfq_series_direct(F, NULL, 0, b, 1, w, 1, -1, len1, wp);
    }
    acb_poly_fit_length(F, len1);
    for (k = F->length; k < len1; k++)
        acb_zero(F->coeffs + k);

    /* gamma* = e^(-z) sum, or the Kummer sum */
    if (kummer)
        _acb_vec_set(G, F->coeffs, len1);
    else
    {
        acb_neg(t, z);
        acb_exp(t, t, wp);
        _acb_vec_scalar_mul(G, F->coeffs, len1, t, wp);
    }

    if (!(regularized == 2 && !upper))
    {
        /* P = z^(s0 + e) gamma* */
        gjet_pow_series(E, z, s, len1, wp);
        _acb_poly_mullow(T, E, len1, G, len1, len1, wp);
        _acb_vec_swap(G, T, len1);

        if (upper)
        {
            /* Q = 1 - P */
            _acb_vec_neg(G, G, len1);
            acb_add_ui(G, G, 1, wp);
        }

        if (regularized != 1)
        {
            if (at_pole)
            {
                /* Gamma(s, z) = [e Gamma(e - m)] [Q / e]; Q(-m, z) = 0 */
                acb_ptr A = _acb_vec_init(len + 1), B = _acb_vec_init(len);

                /* pi e / sin(pi e) = 1 / sinc(pi e) */
                acb_zero(A);
                if (len > 1)
                    acb_const_pi(A + 1, wp);
                _acb_poly_sinc_series(B, A, FLINT_MIN(len, 2), len, wp);
                _acb_poly_inv_series(T, B, len, len, wp);

                /* 1 / Gamma(1 + m - e) */
                acb_set_si(A, m + 1);
                if (len > 1)
                    acb_set_si(A + 1, -1);
                _acb_poly_rgamma_series(B, A, FLINT_MIN(len, 2), len, wp);
                _acb_poly_mullow(E, T, len, B, len, len, wp);
                if (m % 2)
                    _acb_vec_neg(E, E, len);

                _acb_poly_mullow(T, E, len, G + 1, len, len, wp);
                _acb_vec_swap(G, T, len);

                _acb_vec_clear(A, len + 1);
                _acb_vec_clear(B, len);
            }
            else
            {
                /* times Gamma(s0 + e) */
                if (Gam != NULL)
                    _acb_vec_set(E, Gam, len);
                else
                {
                    acb_set(t, s);
                    acb_one(u);
                    if (len > 1)
                    {
                        acb_struct h[2];
                        h[0] = *t;
                        h[1] = *u;
                        _acb_poly_gamma_series(E, h, 2, len, wp);
                    }
                    else
                        acb_gamma(E, s, wp);
                }
                _acb_poly_mullow(T, E, len, G, len, len, wp);
                _acb_vec_swap(G, T, len);
            }

            if (regularized == 2)
            {
                /* z^(-s0 - e) */
                acb_neg(t, s);
                gjet_pow_series(E, z, t, len, wp);
                /* z^(-s0) exp(e log z) -> z^(-s0) exp(-e log z) */
                for (k = 1; k < len; k += 2)
                    acb_neg(E + k, E + k);
                _acb_poly_mullow(T, E, len, G, len, len, wp);
                _acb_vec_swap(G, T, len);
            }
        }
    }

    for (k = 0; k < len; k++)
        acb_set_round(res + k, G + k, prec);

    if (acb_is_real(s) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
        for (k = 0; k < len; k++)
            arb_zero(acb_imagref(res + k));

    ok = _acb_vec_is_finite(res, len);

    acb_poly_clear(a); acb_poly_clear(b); acb_poly_clear(w); acb_poly_clear(F);
    if (Gam != NULL)
        _acb_vec_clear(Gam, len);
    _acb_vec_clear(G, len1);
    _acb_vec_clear(E, len1);
    _acb_vec_clear(T, len1);
    acb_clear(t); acb_clear(u);
    return ok;
}

/* the radius of the circle in s: the scale of F in s, about
   1 / log(2 + |s| + |z|) (the derivative brings log t, t near the
   saddle point or the end point); a power of two <= 1 */
static void
gjet_scale(mag_t R, const acb_t s, const acb_t z)
{
    mag_t a, b;
    double l;

    mag_init(a); mag_init(b);
    acb_get_mag(a, s);
    acb_get_mag(b, z);
    mag_add(a, a, b);
    mag_add_ui(a, a, 2);
    l = mag_get_d_log2_approx(a) * 0.6931471805599453 + 3.2;
    mag_one(R);
    if (l > 1.0 && l < 1e15)
        mag_mul_2exp_si(R, R, -(slong) ceil(log2(l)));
    mag_clear(a); mag_clear(b);
}

/*
    The jet in s at exact s, z from that of the upper function Gamma(s, z),
    which is entire in s and of a uniform size on a circle around s (by
    the expansion at the end point where it applies,
    _acb_hypgeom_gamma_incomplete_endpoint_jet, else by the DFT): Q = Gamma(s, z) / Gamma(s) and z^(-s) Gamma(s, z) as
    products with the series of 1/Gamma and z^(-s); P = 1 - Q (the
    constant term by the value, as it can cancel), gamma = Gamma(s) P and
    gamma* = z^(-s) P, all without cancellation in the coefficients of
    order >= 1.
*/
/*
    Gamma(s + e, z) = z^(s + e - 1) e^(-z) U*(1 - s - e, 1 - s - e, z) by
    the asymptotic series sum_k (a)_k (-1/z)^k, a = 1 - s - e, for exact s
    and z (of few bits: binary splitting over polynomials in e, as for the
    Hankel expansion in bessel_jet.c; else _acb_hypgeom_pfq_jet_rs_sum),
    with the bound of the expansion for
    b = a (_acb_hypgeom_u_asymp_error) on the disk |e| <= 1/4 times |t_n|
    there, and Cauchy for the coefficients.  It covers |z| from about
    0.8 prec, where the expansion at the end point needs about 2.8 prec
    (Gamma(10.25, 2 10^5), len 3, 10^5 bits: 3.7 s by the integration).
*/
#define GJET_ASYMP_R 0.25

/* P, T (series, length len), Q on [lo, hi): P = prod p_k, Q = prod q_k,
   T = sum_k prod_(j<k) p_j prod_(j>=k) q_j, p_k = a0 + k - e, q_k = winv */
static void
gjet_asymp_bs(acb_ptr P, acb_ptr T, acb_t Q, const acb_t a0, const acb_t winv,
    slong lo, slong hi, slong len, slong prec)
{
    if (hi - lo == 1)
    {
        _acb_vec_zero(P, len);
        _acb_vec_zero(T, len);
        acb_add_si(P, a0, lo, prec);
        if (len > 1)
            acb_set_si(P + 1, -1);
        acb_set(Q, winv);
        acb_set(T, Q);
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

        gjet_asymp_bs(P, T, Q, a0, winv, lo, mid, len, prec);
        gjet_asymp_bs(P2, T2, Q2, a0, winv, mid, hi, len, prec);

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

/* the number of terms of the expansion of the jets at z (gjet_asymp), a
   = 1 - s: on the disk, the terms decreasing below 2^-(prec + 2 len + 30)
   of the largest, or to the smallest term if that is 2 len + 6 bits below
   the precision (Gamma(7/2 + e, 30 pi) at 128 bits, where the terms reach
   2^-136 and the value takes the expansion; len 2 by the bit-burst
   algorithm took 24 times the value); -1 if none; *smaxp the largest */
static slong
gjet_asymp_terms(double * smaxp, const acb_t a0, const acb_t z, slong len, slong prec)
{
    double ar, ai, az, sl, smax, r, smin = 0.0;
    slong j, n = -1, jmin = -1;
    int dec = 0;

    ar = arf_get_d(arb_midref(acb_realref(a0)), ARF_RND_NEAR);
    ai = arf_get_d(arb_midref(acb_imagref(a0)), ARF_RND_NEAR);
    az = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    sl = smax = 0.0;
    for (j = 0; j < 10 * prec + 1000; j++)
    {
        r = log2((hypot(ar + j, ai) + GJET_ASYMP_R) / az);
        if (r < 0.0)
            dec = 1;
        else if (dec)
            break;
        sl += r;
        smax = FLINT_MAX(smax, sl);
        if (sl - smax < smin)
        {
            smin = sl - smax;
            jmin = j;
        }
        if (sl < -(double) (prec + 2 * len + 30) - smax)
        {
            n = j + 1;
            break;
        }
    }
    if (n < 0 && jmin >= 0 && smin < -(double) (prec + 2 * len + 6))
        n = jmin + 1;
    *smaxp = smax;
    return n;
}

static int
gjet_asymp(acb_ptr res, const acb_t s, const acb_t z, slong len, slong prec)
{
    acb_t a0, ab, winv, Q, t, v;
    acb_ptr P, T, E;
    mag_t err, tn, rk;
    slong n, k, wp;
    int ok = 0;

    /* (s of many bits, such as 2^300 (11/8) + 1/4: by binary splitting
       for z of few bits, else by the rectangular splitting up to prec / 8
       bits, and only for |z| >= 2 |s|, where the terms fall by a bit each:
       at z ~ 1.6 s, 33220 bits, some 47000 terms took 3.4 s against 0.42 s
       by the DFT) */
    if (!acb_is_exact(s) || !acb_is_exact(z) || acb_contains_zero(z)
        || acb_bits(s) > ((acb_bits(z) <= 128) ? FLINT_MAX(64, 4 * prec) : FLINT_MAX(64, prec / 8)))
        return 0;
    if (acb_bits(s) > 64)
    {
        mag_t ms, mz;
        int far;
        mag_init(ms); mag_init(mz);
        acb_get_mag(ms, s);
        acb_get_mag_lower(mz, z);
        mag_mul_2exp_si(ms, ms, 1);
        far = (mag_cmp(mz, ms) >= 0);
        mag_clear(ms); mag_clear(mz);
        if (!far)
            return 0;
    }

    acb_init(a0); acb_init(ab); acb_init(winv); acb_init(Q); acb_init(t); acb_init(v);
    mag_init(err); mag_init(tn); mag_init(rk);
    P = _acb_vec_init(len);
    T = _acb_vec_init(len);
    E = _acb_vec_init(len);

    /* a = 1 - s */
    acb_sub_ui(a0, s, 1, ARF_PREC_EXACT);
    acb_neg(a0, a0);

    /* the number of terms (gjet_asymp_terms) */
    {
        double smax;

        n = gjet_asymp_terms(&smax, a0, z, len, prec);
        if (n < 0)
            goto cleanup;
        /* (and the bits of the exponent (s - 1) log z - z of the factor:
           s ~ 2^300 (11/8), z ~ 13 s fell 290 bits short at 33220 bits) */
        wp = prec + (slong) smax + 2 * len + 20 + _acb_hypgeom_exp_bits(s, z);
    }

    /* the bound on the disk: a +- r (b = a), |t_n| = |(a)_n / z^n| */
    acb_set(ab, a0);
    mag_set_d(rk, GJET_ASYMP_R);
    mag_add(arb_radref(acb_realref(ab)), arb_radref(acb_realref(ab)), rk);
    mag_add(arb_radref(acb_imagref(ab)), arb_radref(acb_imagref(ab)), rk);
    if (!_acb_hypgeom_u_asymp_error(err, ab, ab, z, n))
        goto cleanup;
    /* (|t_n| as a product of magnitudes: in complex ball arithmetic the
       boxes grow by up to sqrt(2) a step, the wrapping effect) */
    {
        mag_t mv, mx;
        mag_init(mv); mag_init(mx);
        acb_get_mag_lower(mv, z);
        mag_one(tn);
        for (k = 0; k < n && mag_is_finite(tn); k++)
        {
            acb_add_ui(t, ab, k, 64);
            acb_get_mag(mx, t);
            mag_mul(tn, tn, mx);
            mag_div(tn, tn, mv);
        }
        mag_clear(mv); mag_clear(mx);
    }
    mag_mul(err, err, tn);
    if (!mag_is_finite(err))
        goto cleanup;

    /* the n terms: z of few bits by binary splitting, else by rectangular
       splitting with exact short block numerators */
    acb_neg(winv, z);
    if (acb_bits(z) <= 128)
    {
        gjet_asymp_bs(P, T, Q, a0, winv, 0, n, len, wp);
        acb_inv(Q, Q, wp);
        _acb_vec_scalar_mul(T, T, len, Q, wp);
    }
    else
    {
        acb_set_si(t, -1);
        acb_inv(v, winv, wp);
        if (!_acb_hypgeom_pfq_jet_rs_sum(T, a0, t, 1, NULL, NULL, 0, v, n, len, wp))
            goto cleanup;
    }

    /* the errors by Cauchy on |e| <= r */
    mag_one(rk);
    for (k = 0; k < len; k++)
    {
        mag_div(tn, err, rk);
        acb_add_error_mag(T + k, tn);
        mag_set_d(tn, GJET_ASYMP_R);
        mag_mul_lower(rk, rk, tn);
    }

    /* times z^(s - 1 + e) e^(-z) */
    acb_sub_ui(t, s, 1, wp);
    gjet_pow_series(E, z, t, len, wp);
    acb_neg(t, z);
    acb_exp(t, t, wp);
    _acb_vec_scalar_mul(E, E, len, t, wp);
    _acb_poly_mullow(res, E, len, T, len, len, wp);

    ok = _acb_vec_is_finite(res, len);
    for (k = 0; k < len; k++)
        acb_set_round(res + k, res + k, prec);

cleanup:
    acb_clear(a0); acb_clear(ab); acb_clear(winv); acb_clear(Q); acb_clear(t); acb_clear(v);
    mag_clear(err); mag_clear(tn); mag_clear(rk);
    _acb_vec_clear(P, len);
    _acb_vec_clear(T, len);
    _acb_vec_clear(E, len);
    return ok;
}

/* Gamma(s0 + e, z) -> regularized 1: / Gamma(s0 + e); 2: z^(-s0 - e) */
static void
gjet_regularize_upper(acb_ptr res, int regularized, const acb_t s, const acb_t z, slong len, slong prec)
{
    acb_ptr E = _acb_vec_init(len), T = _acb_vec_init(len);
    slong xp = prec + 10 + _acb_hypgeom_exp_bits(s, z);

    if (regularized == 1)
    {
        acb_ptr h = _acb_vec_init(2);
        acb_set(h, s);
        acb_one(h + 1);
        _acb_poly_rgamma_series(E, h, 2, len, xp);
        _acb_poly_mullow(T, E, len, res, len, len, prec);
        _acb_vec_swap(res, T, len);
        _acb_vec_clear(h, 2);
    }
    else if (regularized == 2)
    {
        acb_t ms;
        slong k;
        acb_init(ms);
        acb_neg(ms, s);
        gjet_pow_series(E, z, ms, len, xp);
        for (k = 1; k < len; k += 2)
            acb_neg(E + k, E + k);
        _acb_poly_mullow(T, E, len, res, len, len, prec);
        _acb_vec_swap(res, T, len);
        acb_clear(ms);
    }

    _acb_vec_clear(E, len);
    _acb_vec_clear(T, len);
}

static int
gjet_from_upper(acb_ptr res, int upper, int regularized, const acb_t s, const acb_t z,
    const mag_t R, slong len, slong prec)
{
    gjet_param p;
    acb_ptr U, E, T, ss;

    acb_t t;
    slong wp = prec + 10, k, xp;
    int ok;

    /* (the factors Gamma(s + e), 1 / Gamma(s + e), z^(-s - e) with the bits
       of their exponents: gamma(s, z) at s ~ 2^200, z ~ s, 128 bits, had
       none left) */
    xp = wp + _acb_hypgeom_exp_bits(s, z);

    p.upper = 1;
    p.regularized = 0;
    p.z = z;

    U = _acb_vec_init(len);
    E = _acb_vec_init(len);
    T = _acb_vec_init(len);
    ss = _acb_vec_init(2);
    acb_init(t);

    /* for the lower function where it does not cancel (P not small), by
       the bit-burst algorithm where it would be taken for the upper one
       (gjet_s): gamma(s + e, z) at s ~ 1.44 10^6, z ~ s of full precision,
       33220 bits, 5.1 s by the integration */
    ok = 0;
    if (!upper && prec >= 20000 && acb_bits(s) <= FLINT_MAX(64, prec / 256) && acb_bits(z) >= 256
        && !gjet_lower_small(s, z))
    {
        double zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        double zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
        double sa = hypot(arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR),
                          arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR));

        if (_acb_hypgeom_gamma_upper_bb_better(s, z, prec, 1.5)
            || (hypot(zr, zi) >= 0.5 * sa
                && hypot(zr, zi) >= prec / 8.0 * fmin(1.0, pow(30000.0 / prec, 0.6))))
        {
            ok = _acb_hypgeom_gamma_upper_bb_jet(U, s, z, len, wp);
            for (k = 0; ok && k < len; k++)
                ok = acb_rel_accuracy_bits(U + k) >= wp - 20;
        }
    }

    /* by the expansion at the end point where it applies (far from the
       saddle point), else by the DFT */
    if (!ok)
        ok = _acb_hypgeom_gamma_incomplete_endpoint_jet(U, s, z, len, wp);
    for (k = 0; ok && k < len; k++)
        ok = acb_rel_accuracy_bits(U + k) >= wp - 20;
    if (!ok)
    {
        ok = gjet_asymp(U, s, z, len, wp);
        for (k = 0; ok && k < len; k++)
            ok = acb_rel_accuracy_bits(U + k) >= wp - 20;
    }
    if (!ok)
    {
        ok = _acb_hypgeom_gamma_incomplete_integration_jet(U, s, z, len, wp);
        for (k = 0; ok && k < len; k++)
            ok = acb_rel_accuracy_bits(U + k) >= wp - 20;
    }
    if (!ok)
        ok = _acb_hypgeom_jet_dft(U, gjet_eval, gjet_bound, &p, s, R, len, wp);

    if (ok)
    {
        acb_set(ss, s);
        acb_one(ss + 1);

        if (upper && regularized == 0)
        {
            _acb_vec_swap(res, U, len);
        }
        else if (upper && regularized == 2)
        {
            acb_neg(t, s);
            gjet_pow_series(E, z, t, len, xp);
            for (k = 1; k < len; k += 2)
                acb_neg(E + k, E + k);
            _acb_poly_mullow(res, U, len, E, len, len, wp);
        }
        else
        {
            /* Q */
            _acb_poly_rgamma_series(E, ss, 2, len, xp);
            _acb_poly_mullow(T, U, len, E, len, len, wp);

            if (upper)
                _acb_vec_swap(res, T, len);
            else
            {
                /* P = 1 - Q */
                _acb_vec_neg(T, T, len);
                gjet_value(T, 0, 1, s, z, wp);

                if (regularized == 1)
                    _acb_vec_swap(res, T, len);
                else if (regularized == 0)
                {
                    _acb_poly_gamma_series(E, ss, 2, len, xp);
                    _acb_poly_mullow(res, T, len, E, len, len, wp);
                }
                else
                {
                    acb_neg(t, s);
                    gjet_pow_series(E, z, t, len, xp);
                    for (k = 1; k < len; k += 2)
                        acb_neg(E + k, E + k);
                    _acb_poly_mullow(res, T, len, E, len, len, wp);
                }
            }
        }

        for (k = 0; k < len; k++)
            acb_set_round(res + k, res + k, prec);
        ok = _acb_vec_is_finite(res, len);
    }

    _acb_vec_clear(U, len);
    _acb_vec_clear(E, len);
    _acb_vec_clear(T, len);
    _acb_vec_clear(ss, 2);
    acb_clear(t);
    return ok;
}

/* Rational s > 0 of few bits and z > 0 short: gamma(s + e, z) by binary
   splitting of its series (the terms are positive, so the series loses
   nothing), and Gamma(s + e, z) = Gamma(s + e) - gamma(s + e, z), with the
   cancellation Gamma(s) / Gamma(s, z) (estimated at 64 bits) where z > s.
   The terms decrease slowly near z ~ s: Gamma(s, z) at s ~ 1.44 10^6,
   z ~ s - 2 s^(1/3), len 2: 260000 terms at 33220 bits, 0.37 against 2.0 s
   by the integration (two pieces of 23000 terms of products of long
   numbers), 470000 terms at 10^5 bits, 0.8 against 23.5 s. */

/* the real bit-burst algorithm (gamma_upper_bb_fmpq.c) for real s, z */
static int
gjet_bb_fmpq(acb_ptr res, const acb_t s, const acb_t z, slong len, slong prec)
{
    fmpq_t a;
    arb_ptr r;
    slong k;
    int ok;

    fmpq_init(a);
    r = _arb_vec_init(len);
    arf_get_fmpq(a, arb_midref(acb_realref(s)));
    ok = _acb_hypgeom_gamma_upper_bb_fmpq_jet(r, a, acb_realref(z), len, prec);
    if (ok)
        for (k = 0; k < len; k++)
            acb_set_arb(res + k, r + k);
    fmpq_clear(a);
    _arb_vec_clear(r, len);
    return ok;
}

static int
gjet_fmpq(acb_ptr res, int upper, int regularized, const acb_t s, const acb_t z,
    slong len, slong prec)
{
    fmpq_t sq;
    arb_t zz, logz, g;
    arb_ptr L, G, h;
    acb_ptr E, T, U;
    mag_t tol, err;
    slong N, wp, k;
    double sd, zd, loss = 0.0;
    int ok = 0;

    if (!acb_is_exact(s) || !acb_is_exact(z) || !acb_is_real(s) || !acb_is_real(z))
        return 0;
    if (!arb_is_positive(acb_realref(s)) || !arb_is_positive(acb_realref(z)))
        return 0;
    if (arb_bits(acb_realref(s)) > 128 || arb_bits(acb_realref(z)) > FLINT_MAX(128, prec / 64))
        return 0;

    sd = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
    zd = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    /* (the series needs about e z terms beyond s; there, the upper
       function is small and the expansions at infinity serve) */
    if (!(sd < 1e30 && zd < 1e30) || zd > 2.0 * sd + 0.25 * prec + 100.0)
        return 0;
    /* (the lower function beyond the saddle point, z > s + 4 sqrt(s): Gamma(s)
       - Gamma(s, z) does not cancel there, and the series needs some 2 s
       (z - s) / s terms more than its estimate below: gamma(2588672 + e,
       1.25 s), len 2, at 383 bits 0.43 s, against 0.4 ms for the value) */
    if (!upper && zd > sd + 4.0 * sqrt(sd) + 10.0 && sd > 1000.0)
        return 0;

    /* The terms: N with N L + N^2 / (2 s) = wp log 2, L = log(s / z), as
       for gjet_series; measured, about (0.45 + wp / 30000) us each (s ~ 2^20,
       z ~ s - 2 s^(1/3): 18700 terms at 128 bits 9.8 ms, 92000 at 4096
       bits 62 ms, 265000 at 33220 bits 0.36 s), against the cost
       estimate of the value (some microseconds per unit) times 1.5 for
       the other methods of the jets: 0.36 against 2.0 s there, but 9.8
       against 3.6 ms at 128 bits.  Unless the other methods cancel: the
       lower function as 1 - Q where it is small (z well below s). */
    {
        double Lz = log((sd + 1.0) / zd);
        double c = 2.0 * (prec + 20) * 0.6931471805599453;
        double nt = c / (sqrt(Lz * Lz + c / (sd + 1.0)) + Lz) + 10.0;
        double tb = nt * (0.45 + prec / 30000.0) + 300.0;
        int cancels = 0;

        if (!upper)
            cancels = gjet_lower_small(s, z);

        if (!(nt < 1e8) || (!cancels && !(tb <= 1.5 * _acb_hypgeom_gamma_upper_cost(s, z, prec))))
            return 0;
    }

    fmpq_init(sq);
    arb_init(zz); arb_init(logz); arb_init(g);
    L = _arb_vec_init(len);
    G = _arb_vec_init(len);
    h = _arb_vec_init(2);
    E = _acb_vec_init(len);
    T = _acb_vec_init(len);
    U = _acb_vec_init(len);
    mag_init(tol); mag_init(err);

    arf_get_fmpq(sq, arb_midref(acb_realref(s)));
    arb_set(zz, acb_realref(z));

    /* the cancellation Gamma(s) / Gamma(s, z) for z > s (at most about one
       bit below) */
    if (upper && zd > sd)
    {
        acb_t v, lg;
        acb_init(v); acb_init(lg);
        acb_hypgeom_gamma_upper(v, s, z, 0, 64);
        acb_lgamma(lg, s, 64);
        if (acb_is_finite(v) && !acb_contains_zero(v) && acb_is_finite(lg))
        {
            acb_log(v, v, 64);
            loss = (arf_get_d(arb_midref(acb_realref(lg)), ARF_RND_NEAR)
                - arf_get_d(arb_midref(acb_realref(v)), ARF_RND_NEAR)) * 1.4426950408889634;
            loss = FLINT_MAX(loss, 0.0);
        }
        else
            loss = INFINITY;
        acb_clear(v); acb_clear(lg);
    }
    if (!(loss <= (double) prec))
        goto cleanup;

    /* (and the bits of the exponent s log z of the factor z^(s + e)) */
    wp = prec + (slong) loss + 2 * len + 20 + _acb_hypgeom_exp_bits(s, z);

    /* gamma(s, z) at 64 bits for the tolerance */
    {
        arb_t ss;
        arb_init(ss);
        arb_set(ss, acb_realref(s));
        arb_hypgeom_gamma_lower(g, ss, zz, 0, 64);
        arb_clear(ss);
    }
    if (!arb_is_finite(g) || arb_contains_zero(g))
        goto cleanup;
    arb_get_mag_lower(tol, g);
    mag_mul_2exp_si(tol, tol, -wp);

    N = _arb_hypgeom_gamma_lower_fmpq_0_choose_N_jet(err, sq, zz, tol, len);
    if (N < 0 || N > 4 * (sd + zd) + 64 * (double) prec)
        goto cleanup;

    arb_log(logz, zz, wp);
    _arb_hypgeom_gamma_lower_fmpq_0_bsplit_jet(L, sq, zz, logz, N, len, wp);
    for (k = 0; k < len; k++)
        arb_add_error_mag(L + k, err);

    if (upper && regularized != 1)
    {
        /* Gamma(s + e, z) = Gamma(s + e) - gamma(s + e, z) */
        arb_set(h, acb_realref(s));
        arb_one(h + 1);
        _arb_poly_gamma_series(G, h, 2, len, wp);
        for (k = 0; k < len; k++)
        {
            arb_sub(L + k, G + k, L + k, wp);
            acb_set_arb(U + k, L + k);
        }
        if (regularized == 2)
            gjet_regularize_upper(U, 2, s, z, len, wp);
    }
    else
    {
        for (k = 0; k < len; k++)
            acb_set_arb(U + k, L + k);

        if (regularized != 0)
        {
            /* P = gamma(s + e, z) / Gamma(s + e) */
            acb_ptr R = _acb_vec_init(len), hh = _acb_vec_init(2);
            acb_set(hh, s);
            acb_one(hh + 1);
            _acb_poly_rgamma_series(R, hh, 2, len, wp);
            _acb_poly_mullow(T, R, len, U, len, len, wp);
            _acb_vec_swap(U, T, len);
            _acb_vec_clear(R, len);
            _acb_vec_clear(hh, 2);

            if (upper)
            {
                /* Q = 1 - P */
                _acb_vec_neg(U, U, len);
                acb_add_ui(U, U, 1, wp);
            }
            else if (regularized == 2)
            {
                /* gamma* = z^(-s - e) P */
                acb_t ms;
                acb_init(ms);
                acb_neg(ms, s);
                gjet_pow_series(E, z, ms, len, wp);
                for (k = 1; k < len; k += 2)
                    acb_neg(E + k, E + k);
                _acb_poly_mullow(T, E, len, U, len, len, wp);
                _acb_vec_swap(U, T, len);
                acb_clear(ms);
            }
        }
    }

    for (k = 0; k < len; k++)
    {
        acb_set_round(res + k, U + k, prec);
        arb_zero(acb_imagref(res + k));
    }
    ok = _acb_vec_is_finite(res, len);

cleanup:
    fmpq_clear(sq);
    arb_clear(zz); arb_clear(logz); arb_clear(g);
    _arb_vec_clear(L, len);
    _arb_vec_clear(G, len);
    _arb_vec_clear(h, 2);
    _acb_vec_clear(E, len);
    _acb_vec_clear(T, len);
    _acb_vec_clear(U, len);
    mag_clear(tol); mag_clear(err);
    return ok;
}

/* the jet in s at the midpoints, with the variation over the input balls */
static int
gjet_s_impl(acb_ptr res, int upper, int regularized, const acb_t s, const acb_t z,
    slong len, slong prec)
{
    acb_t m, mz, b;
    mag_t R, d, rho, M, Dz, t, u, Rd, S;
    slong k;
    int ok = 0, i, have_series;

    acb_init(m); acb_init(mz); acb_init(b);
    mag_init(R); mag_init(d); mag_init(rho); mag_init(M); mag_init(Dz);
    mag_init(t); mag_init(u); mag_init(Rd); mag_init(S);

    acb_get_mid(m, s);
    acb_get_mid(mz, z);

    if (len == 1)
    {
        gjet_value(res, upper, regularized, s, z, prec);
        ok = acb_is_finite(res);
        goto cleanup;
    }

    gjet_scale(R, m, mz);

    /* gamma(s, z) has poles at the nonpositive integers: a disk within
       half the distance */
    if (!upper && regularized == 0)
    {
        double sr = arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR);
        double si = arf_get_d(arb_midref(acb_imagref(m)), ARF_RND_NEAR);
        double dist = (sr < 0.5) ? hypot(sr - floor(sr + 0.5), si) : 1.0;
        if (dist > 0.0 && dist < 1.0)
        {
            slong e = (slong) floor(log2(dist / 2.0));
            if (MAG_EXP(R) > e)
            {
                mag_one(R);
                mag_mul_2exp_si(R, R, e - 1);
            }
        }
    }

    have_series = 0;
    /* (the asymptotic series, where it applies, first: the series for
       gamma* needs about e |z| terms at prec + 1.44 |z| bits for |z| > |s|,
       Gamma(10.25, 2000), len 3, 2000 bits: 15 ms; then, for z of many
       bits at high precision and short s, the bit-burst algorithm, whose
       Taylor steps cost the same for all s and z; measured (len 3), it
       pays from 20000 bits for |z| >= |s| / 2 and |z| >= prec / 8 (about
       prec / 16 at 10^5 bits): Gamma(10.25, ~5000) at 20000 bits 0.20
       against 0.32 s, Gamma(10.25, ~6250) at 10^5 bits 1.9 against 4.1 s,
       Gamma(100000.5, ~10^5) at 30000 bits 0.72 against 8.0 s; but
       Gamma(10.25, ~1250) at 20000 bits 0.23 against 0.21 s,
       Gamma(100000.5, ~30000) at 30000 bits 0.33 against 0.26 s.  From
       50000 bits, it goes first (also before the expansion) where the
       estimates of the value dispatch (gamma_incomplete.c) favour it, with
       the costs of the other methods weighted by 1.5 (their jets lose more
       against it than the values): at 10^6 bits, len 2, Gamma(10.25, z)
       for z ~ 10, 1000, 10^7: 7.7, 7.7, 6.9 s against 19.5, 47, 31.5 s.) */
    if (upper)
    {
        double zr = arf_get_d(arb_midref(acb_realref(mz)), ARF_RND_NEAR);
        double zi = arf_get_d(arb_midref(acb_imagref(mz)), ARF_RND_NEAR);
        double sa = hypot(arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR),
                          arf_get_d(arb_midref(acb_imagref(m)), ARF_RND_NEAR));
        int bb_ok, bb_first;

        bb_ok = prec >= 20000 && acb_bits(m) <= FLINT_MAX(64, prec / 256) && acb_bits(mz) >= 256;
        bb_first = bb_ok && _acb_hypgeom_gamma_upper_bb_better(m, mz, prec, 1.5);
        bb_ok = bb_ok && !bb_first && hypot(zr, zi) >= 0.5 * sa
                && hypot(zr, zi) >= prec / 8.0 * fmin(1.0, pow(30000.0 / prec, 0.6));

        /* (real rational s of few bits, exact real z > 0: the
           bit-burst algorithm with the real kernels of arb_hypgeom, as
           for the values, gamma_upper_bb_fmpq.c; at a nonpositive integer
           s for all such z, where the series at z for the jets costs more:
           len 2, Gamma(-1, 0.94) at 16384 bits 16 against 51 ms, Gamma(0,
           0.094) at 256 bits 0.05 against 0.10 ms, but at 1024 bits 0.27
           against 0.21 ms; and below 512 bits for all such z, where the
           other methods cost 1.2 to 1.8 times as much for z < 64; for
           |s| > 256 below |z| ~ 1.2 |s|: Gamma(10000.25, z) at 4096 bits,
           z ~ 1.1 s 9.3 against 15 ms, z ~ 2 s 8.4 against 3.5 ms; for
           |s| up to 64 prec below z ~ 0.95 |s|: Gamma(10000.25 + e, 0.8 s),
           len 4, at 1024 bits 2.2 against 4.3 ms, at 0.5 s 0.03 against 0.12
           ms, at 0.9 s 3.8 against 5.5 ms; for z
           of few bits (the start at z itself) at all z, 0.4 to 0.85 times
           the cost of the other methods from 256 to 4096 bits; from 96
           bits, 0.55 to 0.95 times at 96 to 192 bits) */
        int rbb = prec >= 96 && acb_is_real(m) && acb_is_real(mz)
            && arb_is_positive(acb_realref(mz)) && acb_bits(m) <= 64
            && (zr >= _acb_hypgeom_gamma_upper_bb_fmpq_zmin(m, prec) || prec < 512
                || acb_bits(mz) <= 128 || (acb_is_int(m) && arb_is_nonpositive(acb_realref(m))))
            && zr < 1e15 && sa < 1e9 && (sa <= 256.0 || (zr < 1.2 * sa && sa <= 4.0 * prec)
                                          || (zr < 0.95 * sa && sa <= 64.0 * prec));

        /* (regularized: Q(s + e, z) = Gamma(s + e, z) / Gamma(s + e) is
           close to 1 for z < s, and the coefficients of its jet cancel by
           about -log2 P(s, z) ~ -log2 (z^s e^-z / Gamma(s + 1)) bits;
           z^(-s-e) Gamma(s + e, z) by about the size of log(z)^k: the
           unregularized jet with these bits more; Q(11 + e, 0.022), len 2,
           at 490 bits lost 70 bits) */
        slong rwp = prec;
        if (rbb && regularized != 0)
        {
            double lz = log(zr);
            rwp += 10 + (slong) (2 * len * (2.0 + log2(1.0 + fabs(lz)) + log2(1.0 + sa)));
            if (regularized == 1 && zr < sa + 1)
            {
                double sr = arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR);
                double lp = (sr * lz - zr - lgamma(sr + 1.0)) * 1.4426950408889634;
                if (sr > 0 && lp < 0)
                    rwp += (slong) FLINT_MIN(-lp, 4.0 * prec);
            }
        }

        /* (not where the expansion at z applies, for z >= 64 of many
           bits: Gamma(7/2 + e, 30 pi), len 2, at 128 bits, where the start
           of the bit-burst algorithm cancels and the expansion converges
           to 136 bits) */
        if (rbb && zr >= 64.0 && acb_bits(mz) > 128 && hypot(zr, zi) > fmax(2.0 * sa, 0.5 * prec))
        {
            acb_t a0;
            double smax;
            acb_init(a0);
            acb_sub_ui(a0, m, 1, ARF_PREC_EXACT);
            acb_neg(a0, a0);
            if (gjet_asymp_terms(&smax, a0, mz, len, prec) >= 0)
                rbb = 0;
            acb_clear(a0);
        }

        if (rbb && gjet_bb_fmpq(res, m, mz, len, rwp))
        {
            have_series = 1;
            gjet_regularize_upper(res, regularized, m, mz, len, rwp);
            _acb_vec_set_round(res, res, len, prec);
        }
        else if ((bb_first && _acb_hypgeom_gamma_upper_bb_jet(res, m, mz, len, prec))
            || (hypot(zr, zi) > fmax(2.0 * sa, 0.5 * prec) && gjet_asymp(res, m, mz, len, prec))
            || (bb_ok && _acb_hypgeom_gamma_upper_bb_jet(res, m, mz, len, prec)))
        {
            have_series = 1;
            gjet_regularize_upper(res, regularized, m, mz, len, prec);
        }
    }
    /* (the lower function with the real kernels of arb_hypgeom, as for the
       values (gamma_upper_bb_fmpq.c), from the |z| of the upper function:
       len 2, gamma(1/4 + e, z) at 1024, 4096, 16384 bits, z ~ 314: 0.75,
       0.75, 0.76 times the cost of the other methods, z ~ 31: 1.08, 1.36,
       1.21; below 1.5 to 3; regularized as below, with the bits by which P
       cancels where it is close to 1 (z > s: -log2 Q(s, z)) and z^(-s-e)
       by log(z)^k) */
    if (!upper && !have_series && prec >= 256 && acb_is_real(m) && acb_is_real(mz)
        && arb_is_positive(acb_realref(mz)) && acb_bits(m) <= 64)
    {
        double zr = arf_get_d(arb_midref(acb_realref(mz)), ARF_RND_NEAR);
        double sr = arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR);

        if (zr >= _acb_hypgeom_gamma_upper_bb_fmpq_zmin(m, prec) && zr < 1e15 && fabs(sr) <= 256.0
            && !(acb_is_int(m) && arb_is_nonpositive(acb_realref(m))))
        {
            fmpq_t a;
            arb_ptr r = _arb_vec_init(len);
            slong rwp = prec;

            if (regularized != 0)
            {
                double lz = log(zr);
                rwp += 10 + (slong) (2 * len * (2.0 + log2(1.0 + fabs(lz)) + log2(1.0 + fabs(sr))));
                if (regularized == 1 && zr > sr && sr > 0)
                {
                    /* Q(s, z) ~ z^(s-1) e^-z / Gamma(s) */
                    double lq = ((sr - 1.0) * lz - zr - lgamma(sr)) * 1.4426950408889634;
                    if (lq < 0)
                        rwp += (slong) FLINT_MIN(-lq, 4.0 * prec);
                }
            }

            fmpq_init(a);
            arf_get_fmpq(a, arb_midref(acb_realref(m)));
            if (_acb_hypgeom_gamma_lower_bb_fmpq_jet(r, a, acb_realref(mz), len, rwp))
            {
                have_series = 1;
                for (k = 0; k < len; k++)
                    acb_set_arb(res + k, r + k);
                if (regularized != 0)
                {
                    /* P = gamma / Gamma(s + e); gamma* = z^(-s - e) P */
                    acb_ptr RG = _acb_vec_init(len), T = _acb_vec_init(len), hh = _acb_vec_init(2);
                    slong xp = rwp + 10 + _acb_hypgeom_exp_bits(m, mz);
                    acb_set(hh, m);
                    acb_one(hh + 1);
                    _acb_poly_rgamma_series(RG, hh, 2, len, xp);
                    _acb_poly_mullow(T, RG, len, res, len, len, rwp + 10);
                    _acb_vec_swap(res, T, len);
                    if (regularized == 2)
                    {
                        acb_neg(hh, m);
                        gjet_pow_series(RG, mz, hh, len, xp);
                        for (k = 1; k < len; k += 2)
                            acb_neg(RG + k, RG + k);
                        _acb_poly_mullow(T, RG, len, res, len, len, rwp + 10);
                        _acb_vec_swap(res, T, len);
                    }
                    _acb_vec_clear(RG, len);
                    _acb_vec_clear(T, len);
                    _acb_vec_clear(hh, 2);
                }
                _acb_vec_set_round(res, res, len, prec);
            }
            fmpq_clear(a);
            _arb_vec_clear(r, len);
        }
    }
    /* (the lower function by the same bit-burst steps, from gamma(s, z_0):
       gamma(s + e, z) at s ~ 1.44 10^6, z of full precision, 10^5 bits:
       z ~ s/16 fell to Gamma(s) - Gamma(s, z) (all bits lost), z ~ 0.81 s
       took 3.7 s by the series with 59000 bits; now 0.8 and 1.1 s) */
    if (!upper && !have_series && prec >= 20000
        && acb_bits(m) <= FLINT_MAX(64, prec / 256) && acb_bits(mz) >= 256)
    {
        double zr = arf_get_d(arb_midref(acb_realref(mz)), ARF_RND_NEAR);
        double zi = arf_get_d(arb_midref(acb_imagref(mz)), ARF_RND_NEAR);
        double sa = hypot(arf_get_d(arb_midref(acb_realref(m)), ARF_RND_NEAR),
                          arf_get_d(arb_midref(acb_imagref(m)), ARF_RND_NEAR));

        /* (for |z| <= 1.25 |s|: beyond, gamma(s, z_0) costs more than
           Gamma(s, z_0), and Gamma(s) - Gamma(s, z) does not cancel (see
           gjet_from_upper): z ~ 1.625 s 1.4 against 1.2 s, z ~ s 2.0
           against 2.5 s) */
        if (hypot(zr, zi) <= 1.25 * sa
            && (_acb_hypgeom_gamma_upper_bb_better(m, mz, prec, 1.5)
                || hypot(zr, zi) >= prec / 8.0 * fmin(1.0, pow(30000.0 / prec, 0.6)))
            && _acb_hypgeom_gamma_lower_bb_jet(res, m, mz, len, prec))
        {
            have_series = 1;
            if (regularized != 0)
            {
                /* P = gamma / Gamma(s + e); gamma* = z^(-s - e) P */
                acb_ptr RG = _acb_vec_init(len), T = _acb_vec_init(len), hh = _acb_vec_init(2);
                slong xp = prec + 10 + _acb_hypgeom_exp_bits(m, mz);
                acb_set(hh, m);
                acb_one(hh + 1);
                _acb_poly_rgamma_series(RG, hh, 2, len, xp);
                _acb_poly_mullow(T, RG, len, res, len, len, prec + 10);
                _acb_vec_swap(res, T, len);
                if (regularized == 2)
                {
                    acb_neg(hh, m);
                    gjet_pow_series(RG, mz, hh, len, xp);
                    for (k = 1; k < len; k += 2)
                        acb_neg(RG + k, RG + k);
                    _acb_poly_mullow(T, RG, len, res, len, len, prec + 10);
                    _acb_vec_swap(res, T, len);
                }
                _acb_vec_clear(RG, len);
                _acb_vec_clear(T, len);
                _acb_vec_clear(hh, 2);
            }
        }
    }
    if (!have_series)
        have_series = gjet_series(res, upper, regularized, m, mz, len, prec);
    if (have_series)
    {
        ok = 1;
        for (k = 0; k < len && ok; k++)
            ok = acb_rel_accuracy_bits(res + k) >= prec - 20;
    }
    /* (for rational s and short z, where the series by itself does not
       apply or falls short) */
    if (!ok)
    {
        acb_ptr r2 = _acb_vec_init(len);
        if (gjet_fmpq(r2, upper, regularized, m, mz, len, prec))
        {
            int ok2 = 1;
            for (k = 0; k < len && ok2; k++)
                ok2 = acb_rel_accuracy_bits(r2 + k) >= prec - 20;
            if (ok2)
            {
                _acb_vec_swap(res, r2, len);
                have_series = ok = 1;
            }
        }
        _acb_vec_clear(r2, len);
    }

    if (!ok)
    {
        /* (both, the narrower ball for each coefficient) */
        acb_ptr r2 = _acb_vec_init(len);
        mag_t R2;
        int ok2 = 0;

        mag_init(R2);
        gjet_scale(R2, m, mz);
        for (i = 0; i < 4 && !ok2; i++)
        {
            ok2 = gjet_from_upper(r2, upper, regularized, m, mz, R2, len, prec);
            if (!ok2)
                mag_mul_2exp_si(R2, R2, -3);
        }
        if (ok2)
        {
            if (have_series)
            {
                for (k = 0; k < len; k++)
                    if (acb_rel_accuracy_bits(r2 + k) > acb_rel_accuracy_bits(res + k))
                        acb_swap(res + k, r2 + k);
            }
            else
                _acb_vec_swap(res, r2, len);
            ok = 1;
        }
        _acb_vec_clear(r2, len);
        mag_clear(R2);
    }

    /* real for real s and z > 0 */
    if (ok && acb_is_real(m) && acb_is_real(mz) && arb_is_positive(acb_realref(mz)))
        for (k = 0; k < len; k++)
            arb_zero(acb_imagref(res + k));

    /* the variation over the balls: by Cauchy on the disks of radius S
       around the points of the ball s (S = R), and the derivative in z */
    if (ok && !(acb_is_exact(s) && acb_is_exact(z)))
    {
        mag_hypot(d, arb_radref(acb_realref(s)), arb_radref(acb_imagref(s)));
        mag_hypot(rho, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));
        mag_set(S, R);

        mag_add(Rd, S, d);
        acb_set(b, s);
        mag_add(arb_radref(acb_realref(b)), arb_radref(acb_realref(b)), Rd);
        mag_add(arb_radref(acb_imagref(b)), arb_radref(acb_imagref(b)), Rd);

        ok = gjet_bound_z(M, b, z, upper, regularized)
            && (mag_is_zero(rho) || gjet_bound_dz(Dz, b, z, upper, regularized));
        if (mag_is_zero(rho))
            mag_zero(Dz);

        for (k = 0; ok && k < len; k++)
        {
            /* the change of the k-th coefficient over the ball s:
               M ((1 + d / S)^(k+1) - 1) / (S + d)^k ... bounded by
               (k+1) (d / S) (1 + d / S)^k M / (S + d)^k; over the ball z:
               rho Dz / (S + d)^k */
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
            acb_add_error_mag(res + k, t);
        }
        ok = ok && _acb_vec_is_finite(res, len);
    }

cleanup:
    acb_clear(m); acb_clear(mz); acb_clear(b);
    mag_clear(R); mag_clear(d); mag_clear(rho); mag_clear(M); mag_clear(Dz);
    mag_clear(t); mag_clear(u); mag_clear(Rd); mag_clear(S);
    return ok;
}

/* (exact s within 2^-L of an integer n <= 0, L > 8: with L more
   bits, the methods lose about that many where they take s at the
   working precision (the series and 1 / Gamma(s + e) near the pole):
   gamma*(s, 100), s = -10^4 - 2^-100, len 3, at 128 bits fell 61 bits
   short, and was nan at s = -10^4 - 2^-158, as Q(s, 100)) */
static int
gjet_s(acb_ptr res, int upper, int regularized, const acb_t s, const acb_t z,
    slong len, slong prec)
{
    slong extra = 0;

    if (acb_is_exact(s) && arf_cmp_2exp_si(arb_midref(acb_realref(s)), -1) < 0 && !acb_is_int(s)
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(s)), FLINT_MIN(prec, 1000)) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(s)), -8) < 0)
    {
        fmpz_t f;
        acb_t dc;
        slong L;

        fmpz_init(f);
        acb_init(dc);
        arf_get_fmpz(f, arb_midref(acb_realref(s)), ARF_RND_NEAR);
        acb_sub_fmpz(dc, s, f, ARF_PREC_EXACT);
        {
            slong er = arf_is_zero(arb_midref(acb_realref(dc))) ? -WORD_MAX : arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(dc)));
            slong ei = arf_is_zero(arb_midref(acb_imagref(dc))) ? -WORD_MAX : arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(dc)));
            L = -FLINT_MAX(er, ei);
        }
        /* (beyond 4 prec: at the integer, moved by d) */
        if (fmpz_sgn(f) <= 0 && L > 4 * prec + 10)
        {
            /* the jet at n of length len + 2, moved by d: c_k(s) = c_k(n)
               + (k + 1) c_(k+1)(n) d + the rest, at most
               sum_(j>=2) binom(k + j, j) M R^-k (|d| / R)^j
               <= 2 binom(k + 2, 2) M R^-k (|d| / R)^2 for |d| / R
               <= 1 / (4 (k + 3)), M >= sup |F| on |s - n| <= R */
            acb_t b, dd;
            acb_ptr c;
            mag_t R, M, t, u, dm;
            slong k;
            int ok;

            acb_init(b); acb_init(dd);
            mag_init(R); mag_init(M); mag_init(t); mag_init(u); mag_init(dm);
            c = _acb_vec_init(len + 2);
            acb_set_fmpz(b, f);
            acb_set(dd, dc);
            acb_get_mag(dm, dc);


            gjet_scale(R, b, z);
            ok = gjet_s_impl(c, upper, regularized, b, z, len + 2, prec + 10);
            if (ok)
            {
                acb_t bb;
                acb_init(bb);
                acb_set(bb, b);
                mag_set(arb_radref(acb_realref(bb)), R);
                mag_set(arb_radref(acb_imagref(bb)), R);
                ok = gjet_bound_z(M, bb, z, upper, regularized);
                acb_clear(bb);
            }
            /* (|d| / R tiny: |d| < 2^-(4 prec + 10), R >= 2^-60) */
            for (k = 0; ok && k < len; k++)
            {
                acb_mul(res + k, c + k + 1, dd, prec + 10);
                acb_mul_ui(res + k, res + k, k + 1, prec + 10);
                acb_add(res + k, res + k, c + k, prec + 10);
                /* 2 binom(k + 2, 2) M R^-k (d / R)^2 */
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
            /* (real for real s and z > 0) */
            if (ok && acb_is_real(s) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
                for (k = 0; k < len; k++)
                    arb_zero(acb_imagref(res + k));

            _acb_vec_clear(c, len + 2);
            acb_clear(b); acb_clear(dd);
            mag_clear(R); mag_clear(M); mag_clear(t); mag_clear(u); mag_clear(dm);
            fmpz_clear(f);
            acb_clear(dc);
            return ok;
        }
        if (fmpz_sgn(f) <= 0 && L > 8)
            extra = L + 10;
        fmpz_clear(f);
        acb_clear(dc);
    }

    if (extra == 0)
        return gjet_s_impl(res, upper, regularized, s, z, len, prec);
    else
    {
        int ok = gjet_s_impl(res, upper, regularized, s, z, len, prec + extra);
        _acb_vec_set_round(res, res, len, prec);
        return ok;
    }
}

static void
gjet(acb_ptr res, int upper, int regularized, const acb_t s, const acb_t z,
    slong s_len, slong z_len, slong prec)
{
    acb_ptr a, g, t, ss;
    acb_t zinv, ez, c;
    slong j, k, m = s_len, wp;
    int sgn = upper ? -1 : 1;

    if (s_len <= 0 || z_len <= 0)
        return;

    if (regularized < 0 || regularized > 2 || !acb_is_finite(s) || !acb_is_finite(z))
    {
        _acb_vec_indeterminate(res, s_len * z_len);
        return;
    }

    /* (gamma(s, z) has poles at the nonpositive integers: there the
       methods failed one by one, 0.2 to 1 s for s ~ -100 to -10^5) */
    if (!upper && regularized == 0 && acb_is_exact(s) && acb_is_int(s)
        && arb_is_nonpositive(acb_realref(s)))
    {
        _acb_vec_indeterminate(res, s_len * z_len);
        return;
    }

    if (z_len == 1)
    {
        if (!gjet_s(res, upper, regularized, s, z, s_len, prec))
            _acb_vec_indeterminate(res, s_len);
        return;
    }

    if (acb_contains_zero(z))
    {
        _acb_vec_indeterminate(res, s_len * z_len);
        return;
    }

    wp = prec + 2 * FLINT_BIT_COUNT(z_len) + 10;

    a = _acb_vec_init(m * z_len);       /* a[k m + j]: a_k, coefficient e^j */
    g = _acb_vec_init(m * (z_len + 1));
    t = _acb_vec_init(m);
    ss = _acb_vec_init(m);
    acb_init(zinv); acb_init(ez); acb_init(c);

    if (!gjet_s(a, upper, regularized, s, z, m, wp))
    {
        _acb_vec_indeterminate(res, s_len * z_len);
        goto cleanup;
    }

    /* s as a series: s0 + e */
    acb_set(ss, s);
    if (m > 1)
        acb_one(ss + 1);

    acb_inv(zinv, z, wp);
    acb_neg(ez, z);
    acb_exp(ez, ez, wp);

    if (regularized != 2)
    {
        /* g_0 = z^(s-1) e^(-z) (/ Gamma(s)) */
        acb_sub_ui(c, s, 1, wp);
        gjet_pow_series(g, z, c, m, wp);
        _acb_vec_scalar_mul(g, g, m, ez, wp);
        if (regularized == 1)
        {
            if (m > 1)
                _acb_poly_rgamma_series(t, ss, 2, m, wp);
            else
                acb_rgamma(t, s, wp);
            _acb_poly_mullow(g + m * z_len, g, m, t, m, m, wp);
            _acb_vec_set(g, g + m * z_len, m);
        }

        /* z (k+1) g_(k+1) = (s - 1 - z - k) g_k - g_(k-1) */
        for (k = 0; k + 2 < z_len; k++)
        {
            acb_ptr r = g + (k + 1) * m;

            _acb_vec_set(t, ss, FLINT_MIN(m, 2));
            if (m > 2)
                _acb_vec_zero(t + 2, m - 2);
            acb_sub(t, t, z, wp);
            acb_sub_ui(t, t, k + 1, wp);
            _acb_poly_mullow(r, g + k * m, m, t, FLINT_MIN(m, 2), m, wp);
            if (k >= 1)
                _acb_vec_sub(r, r, g + (k - 1) * m, m, wp);
            _acb_vec_scalar_mul(r, r, m, zinv, wp);
            _acb_vec_scalar_div_ui(r, r, m, k + 1, wp);
        }

        /* a_k = sgn g_(k-1) / k */
        for (k = 1; k < z_len; k++)
        {
            _acb_vec_scalar_div_ui(a + k * m, g + (k - 1) * m, m, k, wp);
            if (sgn < 0)
                _acb_vec_neg(a + k * m, a + k * m, m);
        }
    }
    else
    {
        /* z (k+1) a_(k+1) = -(s + k) a_k + sgn e^(-z) (-1)^k / k!
           (times 1 / Gamma(s) for gamma*) */
        acb_ptr rg = g;     /* (free here) */
        acb_set(c, ez);
        if (sgn < 0)
            acb_neg(c, c);
        if (!upper)
        {
            if (m > 1)
                _acb_poly_rgamma_series(rg, ss, 2, m, wp);
            else
                acb_rgamma(rg, s, wp);
        }
        for (k = 0; k + 1 < z_len; k++)
        {
            acb_ptr r = a + (k + 1) * m;

            _acb_vec_set(t, ss, FLINT_MIN(m, 2));
            acb_add_ui(t, t, k, wp);
            _acb_poly_mullow(r, a + k * m, m, t, FLINT_MIN(m, 2), m, wp);
            _acb_vec_neg(r, r, m);
            /* c = sgn e^(-z) (-1)^k / k! */
            if (upper)
                acb_add(r, r, c, wp);
            else
                _acb_vec_scalar_addmul(r, rg, m, c, wp);
            acb_neg(c, c);
            acb_div_ui(c, c, k + 1, wp);
            _acb_vec_scalar_mul(r, r, m, zinv, wp);
            _acb_vec_scalar_div_ui(r, r, m, k + 1, wp);
        }
    }

    for (j = 0; j < s_len; j++)
        for (k = 0; k < z_len; k++)
            acb_set_round(res + j * z_len + k, a + k * m + j, prec);

cleanup:
    _acb_vec_clear(a, m * z_len);
    _acb_vec_clear(g, m * (z_len + 1));
    _acb_vec_clear(t, m);
    _acb_vec_clear(ss, m);
    acb_clear(zinv); acb_clear(ez); acb_clear(c);
}

void
acb_hypgeom_gamma_upper_jet(acb_ptr res, const acb_t s, const acb_t z,
    slong s_len, slong z_len, int regularized, slong prec)
{
    gjet(res, 1, regularized, s, z, s_len, z_len, prec);
}

void
acb_hypgeom_gamma_lower_jet(acb_ptr res, const acb_t s, const acb_t z,
    slong s_len, slong z_len, int regularized, slong prec)
{
    gjet(res, 0, regularized, s, z, s_len, z_len, prec);
}

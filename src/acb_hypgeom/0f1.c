/*
    Copyright (C) 2015 Fredrik Johansson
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

void
acb_hypgeom_0f1_asymp(acb_t res, const acb_t a, const acb_t z, int regularized, slong prec)
{
    acb_t t, u, v;
    int neg;

    acb_init(t);
    acb_init(u);
    acb_init(v);

    /* both expansions are correct, but we want the one that works better
       on the real line */
    neg = arf_sgn(arb_midref(acb_realref(z))) < 0;

    if (neg)
        acb_neg(t, z);
    else
        acb_set(t, z);

    acb_sqrt(t, t, prec);
    acb_mul_2exp_si(v, t, 1);
    acb_sub_ui(u, a, 1, prec);

    if (neg)
        acb_hypgeom_bessel_j_asymp(v, u, v, prec);
    else
        acb_hypgeom_bessel_i_asymp(v, u, v, 0, prec);

    acb_neg(u, u);
    acb_pow(t, t, u, prec);
    acb_mul(v, v, t, prec);

    if (!regularized)
    {
        acb_gamma(t, a, prec);
        acb_mul(v, v, t, prec);
    }

    acb_set(res, v);

    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

void
acb_hypgeom_0f1_direct(acb_t res, const acb_t a, const acb_t z, int regularized, slong prec)
{
    if (regularized)
    {
        if (acb_is_int(a) && arf_sgn(arb_midref(acb_realref(a))) <= 0)
        {
            acb_t t, u;
            acb_init(t);
            acb_init(u);
            acb_sub_ui(t, a, 2, prec);
            acb_neg(t, t);
            acb_sub_ui(u, a, 1, prec);
            acb_neg(u, u);
            acb_pow(u, z, u, prec);
            /* this cannot recurse infinitely, because t will
               either be an exact positive integer, or inexact */
            acb_hypgeom_0f1_direct(res, t, z, regularized, prec);
            acb_mul(res, res, u, prec);
            acb_clear(t);
            acb_clear(u);
        }
        else  /* todo: could skip when a=1 or a=2 */
        {
            acb_t t;
            acb_init(t);
            acb_rgamma(t, a, prec);
            acb_hypgeom_0f1_direct(res, a, z, 0, prec);
            acb_mul(res, res, t, prec);
            acb_clear(t);
        }
    }
    else
    {
        acb_struct bb[2];
        bb[0] = *a;
        acb_init(bb + 1);
        acb_one(bb + 1);
        acb_hypgeom_pfq_direct(res, NULL, 0, bb, 2, z, -1, prec);
        acb_clear(bb + 1);
    }
}

/* 0F1(a, z) / Gamma(a) = w^(1-a) I_{a-1}(2w), w = sqrt(z), in the right
   half-plane, and u^(1-a) J_{a-1}(2u), u = sqrt(-z), in the left one:
   both products are even in w (u), so that the principal square roots
   give the entire function of z, and neither square root is evaluated
   near its branch cut.  The Bessel functions are computed by the
   dispatchers in bessel.c, with their choice among the series, the
   expansions, the integrals and the bit-burst algorithm. */
static void
_acb_hypgeom_0f1_bessel(acb_t res, const acb_t a, const acb_t z, int regularized, slong prec)
{
    acb_t w, nu, t, delta;
    mag_t m, dz;
    slong wp = prec + 10, xp, ez, ea;
    int left = arf_sgn(arb_midref(acb_realref(z))) < 0;

    acb_init(w);
    acb_init(nu);
    acb_init(t);
    acb_init(delta);
    mag_init(m);
    mag_init(dz);

    /* (guard bits for w = sqrt(z) and w^(1-a): the function varies at
       the rate 2|w| + |a| relative to w, and w^(1-a) = e^((1-a) log w);
       a - 1 exactly where that is short) */
    acb_get_mag(m, z);
    ez = mag_is_finite(m) ? FLINT_MAX(MAG_EXP(m), 0) : 0;
    acb_get_mag(m, a);
    ea = mag_is_finite(m) ? FLINT_MAX(MAG_EXP(m), 0) : 0;
    ez = FLINT_MIN(ez, 4 * prec + 64);
    ea = FLINT_MIN(ea, 4 * prec + 64);
    xp = wp + FLINT_MAX(ez / 2 + 1, ea) + FLINT_BIT_COUNT(ez + 1) + 2;

    if (left)
        acb_neg(w, z);
    else
        acb_set(w, z);
    acb_sqrt(w, w, xp);

    /* At high precision and exact z, the Bessel function at the exact
       midpoint of w, which is cheaper than at a ball (for a z of many
       bits, the bit-burst algorithm at w): this is the function at
       z' = w^2 (left: -w^2), with the error |z - z'| sup |dF/dz| over
       the segment [z', z], where dF/dz = 0F1(a+1, z) / a, or
       0F1(a+1, z) / Gamma(a+1) for the regularized function (bounded
       at low precision, which at low precision would cost more than
       the ball w saves). */
    mag_inf(dz);
    if (prec > 8192 && acb_is_exact(z) && acb_is_finite(w))
    {
        acb_get_mid(delta, w);
        acb_mul(delta, delta, delta, ARF_PREC_EXACT);
        if (left)
            acb_add(delta, z, delta, 2 * xp + 64);
        else
            acb_sub(delta, z, delta, 2 * xp + 64);
        acb_get_mag(dz, delta);

        if (!mag_is_zero(dz))
        {
            acb_t zb, b;
            acb_init(zb);
            acb_init(b);
            acb_set(zb, z);
            arb_add_error_mag(acb_realref(zb), dz);
            arb_add_error_mag(acb_imagref(zb), dz);
            acb_add_ui(b, a, 1, MAG_BITS);
            acb_hypgeom_0f1(b, b, zb, regularized, MAG_BITS);
            if (!regularized)
                acb_div(b, b, a, MAG_BITS);
            acb_get_mag(m, b);
            mag_mul(dz, dz, m);
            acb_clear(zb);
            acb_clear(b);
        }

        /* (if the bound is not finite, the ball w) */
        if (mag_is_finite(dz))
            acb_get_mid(w, w);
    }

    if (acb_is_exact(a) && acb_bits(a) < xp + 64
        && (arf_is_zero(arb_midref(acb_realref(a)))
            || (arf_cmpabs_2exp_si(arb_midref(acb_realref(a)), -xp - 64) > 0
                && arf_cmpabs_2exp_si(arb_midref(acb_realref(a)), xp + 64) < 0))
        && (arf_is_zero(arb_midref(acb_imagref(a)))
            || arf_cmpabs_2exp_si(arb_midref(acb_imagref(a)), -xp - 64) > 0))
        acb_sub_ui(nu, a, 1, ARF_PREC_EXACT);
    else
        acb_sub_ui(nu, a, 1, xp);
    acb_mul_2exp_si(t, w, 1);

    if (left)
        acb_hypgeom_bessel_j(t, nu, t, wp);
    else
        acb_hypgeom_bessel_i(t, nu, t, wp);

    /* w^(1-a) = w^(-nu) */
    acb_neg(nu, nu);
    acb_pow(w, w, nu, xp);
    acb_mul(t, t, w, wp);

    if (!regularized)
    {
        acb_gamma(w, a, wp);
        acb_mul(t, t, w, wp);
    }

    if (mag_is_finite(dz))
        acb_add_error_mag(t, dz);

    acb_set_round(res, t, prec);

    acb_clear(w);
    acb_clear(nu);
    acb_clear(t);
    acb_clear(delta);
    mag_clear(m);
    mag_clear(dz);
}

/* The direct series where it is short and does not cancel: |z| small,
   or the terms decreasing from the first, |z| <= |a| / 2 with a not
   close to a nonpositive integer; then it costs less than the Bessel
   dispatch and has no dependency on z between the factors of the
   connection formula (for a ball z, w^(1-a) and I_{a-1}(2w) vary
   oppositely by |a| r / |z|). */
static int
acb_hypgeom_0f1_use_direct(const acb_t a, const acb_t z, slong prec)
{
    double zn, an, ar, ai, d;

    if (!acb_is_finite(a) || !acb_is_finite(z) || acb_is_zero(z))
        return 1;

    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), -4) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), -4) < 0)
        return 1;

    /* (beyond the range of doubles: the direct series where |a| is much
       larger, the connection formula otherwise) */
    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 1000) > 0
        || arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), 1000) > 0
        || arf_cmpabs_2exp_si(arb_midref(acb_realref(a)), 1000) > 0
        || arf_cmpabs_2exp_si(arb_midref(acb_imagref(a)), 1000) > 0)
    {
        mag_t za, aa;
        int r;
        mag_init(za);
        mag_init(aa);
        acb_get_mag(za, z);
        acb_get_mag_lower(aa, a);
        mag_mul_2exp_si(za, za, 1);
        r = mag_cmp(za, aa) <= 0;
        mag_clear(za);
        mag_clear(aa);
        return r;
    }

    zn = ACB_HYPGEOM_ABS_D(z);
    ar = arf_get_d(arb_midref(acb_realref(a)), ARF_RND_NEAR);
    ai = arf_get_d(arb_midref(acb_imagref(a)), ARF_RND_NEAR);
    an = hypot(ar, ai);

    /* (distance of a from the nonpositive integers) */
    d = (ar > 0.0) ? an : hypot(ar - floor(ar + 0.5), ai);

    return 2.0 * zn <= an && 2.0 * zn <= fmax(d, 1.0) * an;
}

/* Complex doubles, for the estimates below (estimates.c). */
typedef _acb_hypgeom_cd cd_t;

static cd_t cd(double re, double im) { cd_t r; r.re = re; r.im = im; return r; }
static cd_t cd_add(cd_t x, cd_t y) { return cd(x.re + y.re, x.im + y.im); }
static double cd_abs(cd_t x) { return hypot(x.re, x.im); }
#define cd_mul _acb_hypgeom_cd_mul
#define cd_div _acb_hypgeom_cd_div
#define cd_sqrt _acb_hypgeom_cd_sqrt
#define cd_log _acb_hypgeom_cd_log

/* Re log of the uniform (Debye) approximation of w^(-nu) I_nu(2w),
   z = w^2, in the form s + nu log(2/(nu + s)) - log(2 pi s)/2 with
   s^2 = nu^2 + 4z, which depends on z alone (|s| floored at the
   turning-point scale |nu|^(1/3)) */
static double
re_debye(cd_t nu, cd_t s)
{
    cd_t l = cd_log(cd_div(cd(2.0, 0.0), cd_add(nu, s)));
    double sm = cd_abs(s) + cbrt(cd_abs(nu));
    return s.re + (nu.re * l.re - nu.im * l.im) - 0.5 * log(6.283185307179586 * sm);
}

/* The largest term of sum_k w^k / ((a)_k k!) (log, the first term 1),
   from the ratios |w| / ((k + 1) |a + k|) of its terms in doubles (their
   squares multiplied, the exponent kept apart, and the logarithm only
   at the local maxima, where a ratio below 1 follows one above), up to
   kmax terms; past the largest term once a ratio is below 1 from k >=
   -Re(a) (where |a + k| increases) or where (k + 1) dmin >= |w| (dmin a lower bound for |a + j|
   over the integers j: from there the ratios stay below 1).  With tol
   >= 0, also the number of terms *n until a term is below the largest
   by tol bits and the ratio below 1/2.  Returns 1; 0 if kmax terms do
   not get there; -1 if |a + k| < 10^-6 (near a pole) and poles = 0.
   Shared by the direct series of 0F1 and the jets of J and I
   (bessel_jet.c). */
int
_acb_hypgeom_0f1_log_max_term(double * lmax, slong * n, double ar, double ai,
    double wn, double tol, double kmax, int poles)
{
    double P = 1.0, w2 = wn * wn, q, qprev = 0.0, dmin, lt, lm = 0.0, target;
    slong E = 0, k;
    int ex, past = 0;

    dmin = fmax(fabs(ai), (fabs(ar) < 1e15) ? fabs(ar - floor(ar + 0.5)) : 0.0);
    target = tol * 0.6931471805599453;

    for (k = 0; k < kmax; k++)
    {
        /* the ratio of the terms k + 1 and k, squared */
        double d2 = (ar + k) * (ar + k) + ai * ai;

        if (d2 < 1e-12 && !poles)
            return -1;

        q = w2 / ((double) (k + 1) * (double) (k + 1) * fmax(d2, 1e-300));

        if (q < 1.0 && qprev >= 1.0)
        {
            /* the local maximum at the term k */
            lt = 0.5 * (log(P) + E * 0.6931471805599453);
            lm = fmax(lm, lt);
        }

        if (!past && q < 1.0 && ((double) k >= -ar || (k + 1) * dmin >= wn))
            past = 1;

        if (past)
        {
            if (tol < 0.0)
                break;
            lt = 0.5 * (log(P) + E * 0.6931471805599453);
            if (4.0 * q < 1.0 && lt < lm - target)
                break;
        }

        P *= q;
        if (P > 1e200 || P < 1e-200)
        {
            P = frexp(P, &ex);
            E += ex;
        }
        qprev = q;
    }

    if (k >= kmax)
    {
        /* (the last term, if the terms still grow) */
        if (qprev >= 1.0)
            lm = fmax(lm, 0.5 * (log(P) + E * 0.6931471805599453));
        *lmax = lm;
        if (n != NULL)
            *n = k;
        return 0;
    }

    *lmax = lm;
    if (n != NULL)
        *n = k;
    return 1;
}

/* The cancellation (in bits) of the direct series, from the largest
   term against the magnitude of the sum, and the number of terms *n for
   prec + loss bits; -1 if the series is too long (more than nmax terms),
   or a is too close to a nonpositive integer, to be worth it. */
static double
acb_hypgeom_0f1_direct_loss(slong * n, double ar, double ai, double zr, double zi, slong prec, double nmax)
{
    cd_t a = cd(ar, ai), z = cd(zr, zi), nu = cd(ar - 1.0, ai), s;
    double an = cd_abs(a), zn = cd_abs(z), lmax, lsum, l2, kk;

    /* (the largest term is near k with k |a + k| = |z|; beyond nmax for
       certain if that k is) */
    kk = 0.5 * (sqrt(an * an + 4.0 * zn) - an);
    if (!(kk < nmax))
        return -1.0;

    if (_acb_hypgeom_0f1_log_max_term(&lmax, n, ar, ai, zn, (double) prec + 3.0, nmax, 0) != 1)
        return -1.0;

    /* the 0F1 solution (s ~ nu at z = 0), and for |z| > |nu|^2 / 4 the
       larger of the two exponentials */
    if (cd_abs(nu) > 1e-8)
        s = cd_mul(nu, cd_sqrt(cd_add(cd(1.0, 0.0), cd_div(cd_mul(cd(4.0, 0.0), z), cd_mul(nu, nu)))));
    else
        s = cd_sqrt(cd(4.0 * zr, 4.0 * zi));

    lsum = re_debye(nu, s);
    if (4.0 * zn > cd_abs(cd_mul(nu, nu)))
    {
        l2 = re_debye(nu, cd(-s.re, -s.im));
        lsum = FLINT_MAX(lsum, l2);
    }
    lsum += _acb_hypgeom_d_lgamma_re(a.re, a.im, 0);

    return FLINT_MAX(0.0, (lmax - lsum) * 1.4426950408889634);
}

void
acb_hypgeom_0f1(acb_t res, const acb_t a, const acb_t z, int regularized, slong prec)
{
    int half;

    /* (half-integer a, |a| < 8: the Bessel functions are elementary,
       of |a| + 1/2 terms) */
    half = acb_is_exact(a) && arb_is_zero(acb_imagref(a))
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(a)), 3) < 0
        && arf_is_int_2exp_si(arb_midref(acb_realref(a)), -1)
        && !arf_is_int(arb_midref(acb_realref(a)));

    if (half && !acb_is_zero(z) && acb_is_finite(z)
        && (arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), -4) >= 0
            || arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), -4) >= 0))
    {
        _acb_hypgeom_0f1_bessel(res, a, z, regularized, prec);
        goto real;
    }

    if (acb_hypgeom_0f1_use_direct(a, z, prec))
    {
        acb_hypgeom_0f1_direct(res, a, z, regularized, prec);
        if (acb_is_finite(res) || !acb_is_finite(a) || !acb_is_finite(z))
            return;
    }
    else if (arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 900) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), 900) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(a)), 900) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(a)), 900) < 0)
    {
        /* Otherwise the direct series with extra precision for its
           cancellation, where that is short: at most 2.5 (prec + loss)
           terms with loss <= prec + 32 (beyond, the Bessel functions
           win, even where they are slow).

           For inexact input, where it loses fewer bits (loss and log2 n
           from the radii) than the connection formula, whose factors
           w^(1-a), I_{a-1}(2w) (and Gamma(a)) vary oppositely, so that
           their balls lose about log2(|a| (1 + |log z| / 2)) bits; up
           to 16 prec + 1000 terms. */
        slong n = 0;
        double loss, ar, ai, zr, zi, dep;
        int exact = acb_is_exact(a) && acb_is_exact(z), ok;

        ar = arf_get_d(arb_midref(acb_realref(a)), ARF_RND_NEAR);
        ai = arf_get_d(arb_midref(acb_imagref(a)), ARF_RND_NEAR);
        zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);

        if (exact)
        {
            loss = acb_hypgeom_0f1_direct_loss(&n, ar, ai, zr, zi, prec, 2.5 * (2 * prec + 32));
            ok = loss >= 0.0 && loss <= prec + 32 && n <= 2.5 * (prec + loss);
        }
        else
        {
            dep = log2(1.0 + hypot(ar, ai)) + log2(1.0 + 0.5 * fabs(log(hypot(zr, zi))));
            loss = acb_hypgeom_0f1_direct_loss(&n, ar, ai, zr, zi, prec, 16.0 * prec + 1000);
            ok = loss >= 0.0 && ((loss <= 4.0 && n <= 2.5 * (prec + loss))
                                 || loss + log2(n + 1.0) + 4.0 < dep);
        }

        if (ok)
        {
            acb_t t;
            acb_init(t);
            acb_hypgeom_0f1_direct(t, a, z, regularized, prec + (slong) loss + 10);
            acb_set_round(res, t, prec);

            /* (an underestimate, which happens near zeros and for
               small |a|: the Bessel route, keeping the better result) */
            if (exact && acb_rel_accuracy_bits(res) < prec - 16)
            {
                _acb_hypgeom_0f1_bessel(t, a, z, regularized, prec);
                if (acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(res))
                    acb_swap(res, t);
            }

            acb_clear(t);
            goto real;
        }
    }

    _acb_hypgeom_0f1_bessel(res, a, z, regularized, prec);

real:
    /* (the real line: an exactly real result for real a and z) */
    if (acb_is_real(a) && acb_is_real(z) && acb_is_finite(res))
        arb_zero(acb_imagref(res));
}

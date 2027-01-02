/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Automatic algorithm selection for the incomplete gamma functions with
   complex parameter and argument, combining the convergent and
   asymptotic series (reliable and fast except in the large complex
   transition region |s| ~ |z|) with rigorous numerical integration
   along steepest-descent contours (gamma_incomplete_integration.c).
   This follows the same scheme as for the Bessel functions (bessel.c):
   the cheapest method by estimates of the costs is tried first, at the
   precision raised by the estimated cancellation; each result is
   verified a posteriori and the best kept; with exact input, an
   attempt which falls short by a known number of bits is repeated with
   that many more, and otherwise the working precision doubles; the
   integration, which evaluates the function on the input balls
   directly, is tried before any attempt which is expected to cost
   more; and for inexact inputs there is also the evaluation at the
   midpoints with the propagated error added from derivative bounds
   (the z-derivative -+z^(s-1) e^(-z) in closed form, which makes this
   the first choice when only z is inexact; the s-derivative bounded
   along the steepest-descent contour).  For real s and z > 0 where the
   function is monotone, the values at two corners of the input box
   give its range (see monotone_route), and an inexact s is otherwise
   first tried with Cauchy's estimates and a crude bound for the
   function (see midpoint_route_cauchy).  The easiest cases (a small
   |z|, or the upper function far out) are computed by the series and
   the expansions before any estimates; a ball z which meets the cut
   from both sides is left to them as well; and for input which is as
   accurate as the precision, up to 1000 bits, a first result which is
   a few more bits short of the target is accepted. */

#include <math.h>

#include "arb.h"
#include "fmpq.h"
#include "fmpzi.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/sd.h"
#include "acb_hypgeom/impl.h"
#include "arb_hypgeom/impl.h"

/* the number of bits of s if it is large: acb_gamma and acb_pow lose
   them for complex s */
static slong
large_bits(const acb_t s)
{
    slong e, f;

    if (!acb_is_finite(s))
        return 0;
    e = arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(s)));
    f = arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(s)));
    e = FLINT_MAX(e, f);
    return (e >= 44) ? FLINT_MIN(e, 4000) : 0;
}

/* the radius of an enclosure, as a single magnitude */
static void
enclosure_rad(mag_t r, const acb_t x)
{
    mag_hypot(r, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
}

static void
keep_best(acb_t best, slong * best_acc, const acb_t cand)
{
    slong a;

    if (!acb_is_finite(cand))
        return;

    /* unclamped: deeply negative accuracies carry the recovery
       signal that drives the precision-doubling loop through large
       cancellation */
    a = acb_rel_accuracy_bits(cand);

    if (a > *best_acc)
    {
        acb_set(best, cand);
        *best_acc = a;
        return;
    }

    /* the relative accuracy is degenerate for an enclosure straddling
       zero; since every candidate encloses the same value, the tighter
       one is more informative: decide on the radius whenever neither
       candidate has a relative digit */
    if (a <= 0 && *best_acc <= 0)
    {
        mag_t rc, rb;
        mag_init(rc);
        mag_init(rb);
        enclosure_rad(rc, cand);
        enclosure_rad(rb, best);
        if (!acb_is_finite(best) || mag_cmp(rc, rb) < 0)
        {
            acb_set(best, cand);
            *best_acc = a;
        }
        mag_clear(rc);
        mag_clear(rb);
    }
}

/* Heuristic estimate of the relative accuracy attainable from inexact
   input balls: the relative condition numbers are roughly |z| + |s| + 1
   with respect to z and |s| (1 + |log(2(|s|+1)/|z|)|) with respect
   to s.  This is only used to decide when to stop trying harder; it
   does not affect the correctness of the enclosure. */
static slong
attainable_accuracy(const acb_t s, const acb_t z, int upper, double sn, double zn,
    slong prec)
{
    slong acc = prec, t;

    if (!acb_is_exact(z))
    {
        t = acb_rel_accuracy_bits(z);
        if (t > 0)
        {
            /* the relative condition number in z, |z^s e^(-z) / F|, is
               taken to be at most |z| + |s|; for real s >= 1 and z > 0
               it is at most z for the upper function (Gamma(s, z) >=
               z^(s-1) e^(-z)) and s for the lower one (gamma(s, z) >=
               z^s e^(-z) / s), and on the side of the median of the
               function which holds most of Gamma(s) (z <= s - 1 for
               the upper one, z >= s for the lower one) at most
               2 z^s e^(-z) / Gamma(s): Gamma(1000, z) at z = 905
               rounded has 0.1, where |z| + |s| would take 11 bits.
               (Not for input as accurate as the precision up to 1000
               bits, of which a first result may miss a few bits more:
               a target closer to the precision would only add the
               value at the midpoint there.) */
            double lc = log2(1.0 + zn + sn);

            if ((prec > 1000 || t < prec - 16)
                && acb_is_real(s) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
            {
                double sr = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
                double zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);

                if (sr >= 1.0 && sr < 1e15 && zr > 0.0 && zr < 1e15)
                {
                    double lb = 1.0 + (sr * log(zr) - zr - lgamma(sr)) * 1.4426950408889634;
                    double lcr = upper ? log2(zr) : log2(sr);

                    if (upper ? (zr <= sr - 1.0) : (zr >= sr))
                        lcr = FLINT_MIN(lcr, lb);

                    lc = fmin(lc, log2(1.0 + exp2(fmin(lcr, 1e6))));
                }
            }

            t -= (slong) FLINT_MIN(lc, 1e6);
        }
        acc = FLINT_MIN(acc, t);
    }

    if (!acb_is_exact(s))
    {
        t = upper ? acb_rel_one_accuracy_bits(s) : acb_rel_accuracy_bits(s);
        if (t > 0)
            t -= (slong) fmin(log2(1.0 + sn * (1.0 + fabs(
                log(2.0 * (sn + 1.0)) - log(fmax(zn, 1e-300))))), 1e6);
        acc = FLINT_MIN(acc, t);
    }

    return acc;
}

/* The bits of the size of the exponents (s - 1) log z and z, for
   bounds of |z^(s-1) e^(-z)| at low precision (a precision of 32 bits
   leaves nothing of them for |s| ~ 2^40) */
slong
_acb_hypgeom_exp_bits(const acb_t s, const acb_t z)
{
    double sn, zn, x;
    sn = ACB_HYPGEOM_ABS_D(s);
    zn = ACB_HYPGEOM_ABS_D(z);
    if (!(sn < 1e300 && zn < 1e300))
        return 1000;
    x = (sn + 1.0) * (fabs(log(fmax(zn, 1e-300))) + 4.0) + zn;
    return (x > 1.0) ? FLINT_MIN((slong) log2(x) + 2, 1000) : 0;
}

/* rigorous |d/dz| bound over the input balls: |z^(s-1) e^(-z)|; also
   returns whether the bound is within a factor two of the smallest
   value over the balls */
static int
dz_bound(mag_t Dz, const acb_t s, const acb_t z)
{
    acb_t t, u;
    mag_t lo;
    int tight;

    slong xp = 32 + _acb_hypgeom_exp_bits(s, z);

    acb_init(t);
    acb_init(u);
    mag_init(lo);
    /* (with the bits of the exponent (s - 1) log z - z, which can be large) */
    acb_sub_ui(t, s, 1, xp);
    acb_pow(u, z, t, xp);
    acb_neg(t, z);
    acb_exp(t, t, xp);
    acb_mul(u, u, t, 32);
    acb_get_mag(Dz, u);
    acb_get_mag_lower(lo, u);
    mag_mul_2exp_si(lo, lo, 1);
    tight = mag_cmp(Dz, lo) <= 0;
    acb_clear(t);
    acb_clear(u);
    mag_clear(lo);
    return tight;
}

/* whether the series route for the upper function goes through the
   series for the lower function (see method_series) */
static int
upper_by_lower_series(const acb_t s)
{
    return arf_cmp_si(arb_midref(acb_realref(s)), 1) >= 0;
}

/* gamma(s, z) = s^-1 z^s 1F1(s, s+1, -z) = s^-1 z^s e^-z 1F1(1, s+1, z)
   by the series itself (acb_hypgeom_m would switch to the asymptotic
   expansion for large |z| regardless of s, which fails and is
   expensive for |s| comparable to |z|; the expansion is the other
   route).  The terms of the first series grow to e^|z| and its sum is
   of size e^(-Re z); the terms z^k / (s+1)_k of the second do not grow
   if |z| < |s|, and otherwise grow to at most e^|z| with a sum of size
   e^(Re z).  The form with the smaller cancellation is used (see
   series_cancellation for the working precision this takes). */
static void
lower_series(acb_t res, const acb_t s, const acb_t z, slong wp, const fmpq * sq)
{
    acb_t s1, w, t;
    double zre, zim, zn, sn, ex;
    slong pwp;
    int kummer;

    zre = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zim = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    zn = hypot(zre, zim);
    sn = ACB_HYPGEOM_ABS_D(s);
    kummer = (zre > 0.0 || zn < sn);

    /* (the prefactors z^s and e^-z with the bits of their exponents:
       Gamma(s, z) at s ~ 4000 + 4500i, z ~ 1500 - 3900i lost 19 bits
       there, and took a second attempt) */
    ex = sn * (fabs(log(zn)) + 3.15) + zn;
    pwp = wp + ((ex > 1.0 && ex < 1e300) ? (slong) log2(ex) + 2 : 0);

    acb_init(s1);
    acb_init(w);
    acb_init(t);
    acb_add_ui(s1, s, 1, wp);

    if (kummer)
    {
        /* sum of z^k / (s+1)_k */
        if (sq != NULL)
        {
            fmpq_t b1;
            fmpq_init(b1);
            fmpq_add_ui(b1, sq, 1);
            _acb_hypgeom_pfq_direct_fmpq(t, NULL, NULL, 0, s1, b1, 1, z, wp);
            fmpq_clear(b1);
        }
        else
            acb_hypgeom_pfq_direct(t, NULL, 0, s1, 1, z, -1, wp);
        acb_neg(w, z);
        acb_exp(w, w, pwp);
        acb_mul(t, t, w, wp);
    }
    else
    {
        /* sum of (s)_k (-z)^k / ((s+1)_k k!) */
        acb_struct bb[2];
        bb[0] = *s1;
        acb_init(bb + 1);
        acb_one(bb + 1);
        acb_neg(w, z);
        if (sq != NULL)
        {
            fmpq bq[2];
            fmpq_init(bq);
            fmpq_init(bq + 1);
            fmpq_add_ui(bq, sq, 1);
            fmpq_one(bq + 1);
            _acb_hypgeom_pfq_direct_fmpq(t, s, sq, 1, bb, bq, 2, w, wp);
            fmpq_clear(bq);
            fmpq_clear(bq + 1);
        }
        else
            acb_hypgeom_pfq_direct(t, s, 1, bb, 2, w, -1, wp);
        acb_clear(bb + 1);
    }

    acb_pow(res, z, s, pwp);
    acb_mul(t, t, res, wp);
    acb_div(res, t, s, wp);
    acb_clear(s1);
    acb_clear(w);
    acb_clear(t);
}

/* The series-class route, at the working precision wp (which must
   include the cancellation, see series_cancellation): the series for
   the lower function, and for the upper function with Re(s) >= 1 that
   series subtracted from Gamma(s); otherwise the implementation for
   the upper function, which bundles the convergent series with their
   elementary and singular special cases. */
/* |s| >= 4 |z| + 16 (see method_series) */
static int
mag_series_ok(const acb_t s, const acb_t z)
{
    mag_t a, b;
    int ok;
    mag_init(a);
    mag_init(b);
    acb_get_mag_lower(a, s);
    acb_get_mag(b, z);
    mag_mul_2exp_si(b, b, 2);
    mag_add_ui(b, b, 16);
    ok = mag_cmp(a, b) >= 0;
    mag_clear(a);
    mag_clear(b);
    return ok;
}

/* the real non-integer rational s of the context whose ball s is, or 0 */
static int
ctx_real_fmpq(fmpq_t a, const acb_t s, const acb_hypgeom_gamma_ctx_struct * ctx)
{
    if (ctx != NULL && ctx->exact_q && s == ctx->s && fmpqi_is_real(ctx->q)
        && !fmpz_is_one(fmpqi_denref(ctx->q)))
    {
        fmpq_set_fmpz_frac(a, fmpzi_realref(fmpqi_numref(ctx->q)), fmpqi_denref(ctx->q));
        return 1;
    }
    return 0;
}

static void
method_series(acb_t res, const acb_t s, const acb_t z, int upper,
    slong wp, acb_hypgeom_gamma_ctx_struct * ctx)
{
    acb_t g;
    fmpq_t sq;
    int rat;

    /* (for s the ball of a real rational of the context: the series with
       the rational parameters, the upper function as Gamma(s) minus the
       lower one; the ball to the working precision) */
    if (ctx != NULL && ctx->exact_q && s == ctx->s)
        _acb_hypgeom_gamma_ctx_prepare(ctx, wp);
    fmpq_init(sq);
    rat = ctx_real_fmpq(sq, s, ctx);
    if (rat)
    {
        acb_init(g);
        lower_series(res, s, z, wp, sq);
        if (upper && acb_is_finite(res))
        {
            _acb_hypgeom_gamma_of_s(g, s, wp, ctx);
            acb_sub(res, g, res, wp);
        }
        acb_clear(g);
        if (acb_is_finite(res))
        {
            fmpq_clear(sq);
            return;
        }
    }
    fmpq_clear(sq);

    /* (for Re(s) < 1 and inexact input, the series for the lower
       function and Gamma(s) as well where |s| >= 4 |z| + 16: the terms
       of lower_series decrease from the start, and the classical series
       of the upper function, whose terms grow to e^|z|, can fail on input
       balls; Gamma(s, z) for s ~ (-1 + 1.3 i) 10^12 and z ~ -62 - 370 i
       on balls of radius 2^-512 had 48 bits.  Not for exact input, where
       the classical series costs less: s ~ -131 + 343 i, z ~ 20 - 5 i at
       128 bits, 70 us against 170) */
    if (upper && !upper_by_lower_series(s)
        && !((!acb_is_exact(s) || !acb_is_exact(z))
            && acb_is_finite(s) && acb_is_finite(z) && mag_series_ok(s, z)))
    {
        /* (the series of acb_hypgeom_gamma_upper_nointegration, not its
           choice of the expansion, which is the other route: Gamma(1/2 +
           300i, 100 pi) at 128 bits took the expansion, short, at each
           working precision before the series) */
        if (acb_is_finite(s) && acb_is_finite(z) && !acb_contains_zero(z)
            && !(acb_is_int(s) && arf_cmpabs_2exp_si(arb_midref(acb_realref(s)), 30) < 0
                    && arf_sgn(arb_midref(acb_realref(s))) <= 0))
        {
            _acb_hypgeom_gamma_upper_1f1_ctx(res, s, z, arf_sgn(arb_midref(acb_realref(z))) > 0, 0, wp, ctx);
        }
        else
            acb_hypgeom_gamma_upper_nointegration(res, s, z, 0, wp);
        return;
    }

    acb_init(g);
    lower_series(res, s, z, wp, NULL);

    if (upper)
    {
        if (acb_is_finite(res))
        {
            _acb_hypgeom_gamma_of_s(g, s, wp, ctx);
            acb_sub(res, g, res, wp);
        }
        else
            acb_hypgeom_gamma_upper_nointegration(res, s, z, 0, wp);
    }
    else if (!acb_is_finite(res))
    {
        /* the lower series can fail where the upper series
           converges; reflect through Gamma(s) */
        acb_hypgeom_gamma_upper_nointegration(res, s, z, 0, wp);
        _acb_hypgeom_gamma_of_s(g, s, wp, ctx);
        acb_sub(res, g, res, wp);
    }

    acb_clear(g);
}

/* the asymptotic route: the (self-limiting, divergent) 2F0 expansion
   of the upper gamma; the lower gamma by reflection, whose
   cancellation at small |z| is absorbed by the doubling working
   precision and is complementary to the series route */
static void
method_asymp(acb_t res, const acb_t s, const acb_t z, int upper,
    slong wp, slong lsmall, acb_hypgeom_gamma_ctx_struct * ctx)
{
    /* (for the lower function, Gamma(s,z) is smaller than Gamma(s) by
       about lsmall bits, and needs that many fewer; for s the ball of a
       real rational of the context, the sum with the rational parameter) */
    slong awp = upper ? wp : FLINT_MAX(32, wp - lsmall + 10);

    if (ctx != NULL && ctx->exact_q && s == ctx->s)
        _acb_hypgeom_gamma_ctx_prepare(ctx, wp);

    fmpq_t a;

    fmpq_init(a);
    if (ctx_real_fmpq(a, s, ctx))
        _acb_hypgeom_gamma_upper_asymp_fmpq(res, s, a, z, 0, awp);
    else
        acb_hypgeom_gamma_upper_asymp(res, s, z, 0, awp);
    fmpq_clear(a);
    if (!upper)
    {
        acb_t g;
        acb_init(g);
        _acb_hypgeom_gamma_of_s(g, s, wp, ctx);
        acb_sub(res, g, res, wp);
        acb_clear(g);
    }
}

static void
method_nointegration(acb_t res, const acb_t s, const acb_t z, int upper,
    int regularized, slong wp)
{
    if (upper)
        acb_hypgeom_gamma_upper_nointegration(res, s, z, regularized, wp);
    else
        acb_hypgeom_gamma_lower_nointegration(res, s, z, regularized, wp);
}

static void gamma_incomplete_core(acb_t res, const acb_t s, const acb_t z, int upper, slong prec);

/* (in the main loop of gamma_incomplete_core(): the integration, if it
   has not been tried and is not expected to cost more than the attempt
   which would come next) */
#define TRY_INTEGRATION_IF(next_cost) \
    do { \
        if (S->int_ok && !S->int_tried && !S->inexact && S->c_int <= (next_cost)) \
        { \
            S->int_tried = 1; \
            if (_acb_hypgeom_gamma_incomplete_integration_ctx(S->t, S->s, S->z, S->upper, S->prec, S->ctx)) \
            { \
                S->int_done = 1; \
                keep_best(S->best, &S->best_acc, S->t); \
                if (S->best_acc >= S->accept) \
                    return GAMMA_DONE; \
            } \
        } \
    } while (0)

/* (after the integration on inexact input balls, which as a rule gives
   the image of the balls about as well as anything: where its result
   falls far short of the target, which its error bounds can do with
   exact input as well, the series on the balls and the evaluation at
   the midpoints (for an inexact s, first with Cauchy's estimates), which
   cost about as much as an evaluation with exact input; Gamma(s, z) for |s| ~ 2^40 and |z| ~ 2^8 at 512 bits had 212
   bits instead of 465) */
#define AFTER_INTEGRATION_INEXACT() \
    do { \
        if (S->best_acc < S->accept - 8) \
        { \
            if (S->upper && mag_series_ok(S->s, S->z)) \
                method_series(S->t, S->s, S->z, S->upper, FLINT_MIN(S->wp, S->goal + 30), S->ctx); \
            else \
                method_nointegration(S->t, S->s, S->z, S->upper, 0, FLINT_MIN(S->wp, S->goal + 30)); \
            keep_best(S->best, &S->best_acc, S->t); \
        } \
        if (S->best_acc < S->accept - 8 && !S->sexact && !S->cheap_tried) \
        { \
            S->cheap_tried = 1; \
            midpoint_route_cauchy(S->t, S->s, S->z, S->upper, S->num, S->zn, \
                (S->acc_in < S->prec - 30) ? S->acc_in + 30 : S->prec, S->ctx); \
            keep_best(S->best, &S->best_acc, S->t); \
        } \
        if (S->best_acc < S->accept - 8 && !S->mid_tried) \
        { \
            S->mid_tried = 1; \
            gamma_incomplete_midpoint(S->t, S->s, S->z, S->upper, (S->acc_in < S->prec - 30) ? S->acc_in + 30 : S->prec); \
            keep_best(S->best, &S->best_acc, S->t); \
        } \
    } while (0)

/* (an attempt at the working precision wp which has fallen short of
   the accuracy to accept by a known number of bits) */
#define NOTE_ATTEMPT() \
    do { \
        if (!S->inexact && acb_is_finite(S->t)) \
        { \
            slong a__ = acb_rel_accuracy_bits(S->t); \
            if (a__ > 0 && a__ < S->accept) \
                S->need_wp = FLINT_MIN(S->need_wp, S->wp + (S->accept - a__) + 20); \
        } \
    } while (0)

/* (the bits by which a first result on rounded input may fall short,
   see gamma_incomplete_core) */
#define LAZY_SLACK 2

static int
z_meets_cut(const acb_t s, const acb_t z)
{
    return arb_contains_zero(acb_imagref(z)) && !arb_is_exact(acb_imagref(z))
        && !arb_is_positive(acb_realref(z))
        && !(acb_is_int(s) && arb_is_positive(acb_realref(s)));
}

/* Evaluation at the input midpoints with the propagated error
   sup |dF/dz| rz + sup |dF/ds| rs added: the z-derivative is
   -+z^(s-1) e^(-z), and the s-derivative is bounded along the
   steepest-descent contour.  The result is indeterminate on failure
   (in particular, for a ball z crossing the branch cut); returns 2 if
   the error bound is about as good as possible (s exact, and the
   derivative bound within a factor two of the derivative), and
   otherwise 1 on success. */
static int
gamma_incomplete_midpoint(acb_t res, const acb_t s, const acb_t z, int upper, slong prec)
{
    mag_t D, err, rr;
    acb_t sm, zm;
    int status = 1;

    if (z_meets_cut(s, z))
    {
        acb_indeterminate(res);
        return 0;
    }

    mag_init(D);
    mag_init(err);
    mag_init(rr);
    acb_init(sm);
    acb_init(zm);

    if (!acb_is_exact(z))
    {
        if (dz_bound(D, s, z))
            status = 2;
        enclosure_rad(rr, z);
        mag_mul(err, rr, D);
    }

    if (!acb_is_exact(s))
    {
        status = 1;
        if (!_acb_hypgeom_gamma_incomplete_integration_bounds(rr, D, s, z, upper))
            mag_inf(D);
        enclosure_rad(rr, s);
        mag_addmul(err, rr, D);
    }

    if (mag_is_finite(err))
    {
        acb_get_mid(sm, s);
        acb_get_mid(zm, z);
        gamma_incomplete_core(res, sm, zm, upper, prec);
        acb_add_error_mag(res, err);
    }
    else
    {
        acb_indeterminate(res);
        status = 0;
    }

    mag_clear(D);
    mag_clear(err);
    mag_clear(rr);
    acb_clear(sm);
    acb_clear(zm);

    return status;
}

static void gamma_incomplete(acb_t res, const acb_t s, const acb_t z, int upper,
    int regularized, slong prec);

/* Real s and positive z: where the function is monotone in both
   variables (or in the one which is inexact), its range over the input
   box is the interval between the values at two corners, which are
   computed with exact input: the optimal enclosure, whatever the size
   of the box (and for the regularized functions without the dependency
   between the incomplete and the complete gamma function).  With
   x > 0:

   - Gamma(s,x) = int_x^inf t^(s-1) e^(-t) dt is decreasing in x, and
     increasing in s for x >= 1 (the derivative has the factor log t);
   - gamma(s,x) = int_0^x (s > 0) is increasing in x, and decreasing
     in s for x <= 1;
   - Q(s,x) = Gamma(s,x) / Gamma(s) (s > 0), the probability that a
     gamma variable with the shape s exceeds x, is decreasing in x and
     increasing in s; P = 1 - Q;
   - Gamma(s,x) x^(-s) = int_1^inf u^(s-1) e^(-x u) du is decreasing
     in x and increasing in s;
   - gamma^*(s,x) = e^(-x) sum_k x^k / Gamma(s+k+1) (s > 0) is
     decreasing in x (it is int_0^1 u^(s-1) e^(-x u) du / Gamma(s)),
     and decreasing in s for s >= 1/2, where the gamma functions
     increase.

   dirs: +1 (increasing), -1 (decreasing), 0 (unknown) in s and x.
   Returns 0 if the corners do not apply. */
#define MONOTONE_MAX_ACC 64

static int
monotone_dirs(int * ds, int * dx, const acb_t s, const acb_t z, int upper, int regularized)
{
    const arb_struct * sr = acb_realref(s), * zr = acb_realref(z);
    arb_t t;
    int ok;

    if (!acb_is_real(s) || !acb_is_real(z) || !arb_is_positive(zr))
        return 0;
    if (regularized < 0 || regularized > 2)
        return 0;
    if (!(upper && regularized != 1) && !arb_is_positive(sr))
        return 0;

    arb_init(t);
    *ds = *dx = 0;

    if (upper)
    {
        *dx = -1;
        if (regularized == 0)
        {
            arb_sub_ui(t, zr, 1, 64);
            *ds = arb_is_nonnegative(t) ? 1 : 0;
        }
        else
            *ds = 1;
    }
    else if (regularized == 0)
    {
        *dx = 1;
        arb_sub_ui(t, zr, 1, 64);
        *ds = arb_is_nonpositive(t) ? -1 : 0;
    }
    else if (regularized == 1)
    {
        *dx = 1;
        *ds = -1;
    }
    else
    {
        *dx = -1;
        arb_set_d(t, 0.5);
        arb_sub(t, sr, t, 64);
        *ds = arb_is_nonnegative(t) ? -1 : 0;
    }

    ok = (*ds != 0 || acb_is_exact(s)) && (*dx != 0 || acb_is_exact(z));
    arb_clear(t);
    return ok;
}

static int
monotone_route(acb_t res, const acb_t s, const acb_t z, int upper, int regularized,
    int ds, int dx, slong mprec, slong prec)
{
    arf_t sl, sh, zl, zh;
    acb_t a, b, lo, hi;
    mag_t t;
    int ok, pass;

    arf_init(sl); arf_init(sh); arf_init(zl); arf_init(zh);
    acb_init(a); acb_init(b); acb_init(lo); acb_init(hi);

    /* (the corners, rounded outwards; exact inputs as they are) */
    if (acb_is_exact(s))
    {
        arf_set(sl, arb_midref(acb_realref(s)));
        arf_set(sh, sl);
    }
    else
    {
        arb_get_lbound_arf(sl, acb_realref(s), mprec);
        arb_get_ubound_arf(sh, acb_realref(s), mprec);
    }
    if (acb_is_exact(z))
    {
        arf_set(zl, arb_midref(acb_realref(z)));
        arf_set(zh, zl);
    }
    else
    {
        arb_get_lbound_arf(zl, acb_realref(z), mprec);
        arb_get_ubound_arf(zh, acb_realref(z), mprec);
    }

    /* (still in the domain where the directions hold: the conditions
       s > 0, s >= 1/2, x >= 1, x <= 1 are closed or hold for the
       rounded corners too, except at the boundary of s > 0, x > 0) */
    ok = arf_sgn(zl) > 0 && arf_is_finite(zh) && arf_is_finite(sl) && arf_is_finite(sh)
        && ((upper && regularized != 1) || arf_sgn(sl) > 0);
    if (ok && !upper && regularized == 2 && ds != 0)
        ok = arf_cmp_d(sl, 0.5) >= 0;
    if (ok && regularized == 0 && ds != 0)
        ok = upper ? (arf_cmp_si(zl, 1) >= 0) : (arf_cmp_si(zh, 1) <= 0);

    mag_init(t);

    /* (once more with the full precision if the range is narrower
       than the accuracy of the input suggests) */
    for (pass = 0; pass < 2 && ok; pass++)
    {
        arb_set_arf(acb_realref(a), (ds >= 0) ? sh : sl);
        arb_set_arf(acb_realref(b), (dx >= 0) ? zh : zl);
        gamma_incomplete(hi, a, b, upper, regularized, mprec);
        arb_set_arf(acb_realref(a), (ds >= 0) ? sl : sh);
        arb_set_arf(acb_realref(b), (dx >= 0) ? zl : zh);
        gamma_incomplete(lo, a, b, upper, regularized, mprec);

        ok = acb_is_finite(lo) && acb_is_finite(hi);
        if (ok)
        {
            arb_union(acb_realref(res), acb_realref(lo), acb_realref(hi), mprec);
            arb_zero(acb_imagref(res));
        }

        mag_add(t, arb_radref(acb_realref(lo)), arb_radref(acb_realref(hi)));
        mag_mul_2exp_si(t, t, 3);
        if (mprec >= prec || !ok || mag_cmp(t, arb_radref(acb_realref(res))) <= 0)
            break;
        mprec = prec;
    }

    mag_clear(t);

    arf_clear(sl); arf_clear(sh); arf_clear(zl); arf_clear(zh);
    acb_clear(a); acb_clear(b); acb_clear(lo); acb_clear(hi);
    return ok;
}

/* An inexact s, cheaply (see midpoint_route_cauchy in bessel.c): with M
   a bound for |F(s', z)| on the disk |s' - m| <= R around the midpoint
   m of s, for z in its ball, and for s in its ball of radius r,

       |F(s, z) - F(m, z)| <= r |F'(m, z)| + r^2 M / (R - r)^2,
       |F'(m, z)| <= |F(m + h, z) - F(m, z)| / h + h M / (R - h)^2,

   with F(m, z) and F(m + h, z) enclosed on the ball z by the methods
   for an exact s.  The bounds for Re(z) > 0, with s = sigma + i tau:
   on the ray t = z + u, u >= 0, |t^(s-1)| <= e^(pi |tau| / 2) |t|^(sigma-1)
   and Re(z) <= |t| <= |z| + u, so that

       |Gamma(s,z)| <= e^(pi |tau| / 2) e^(|z| - Re z) Gamma(sigma, |z|)

   if sigma >= 1 and |z| >= 1 on the disk and the ball, and otherwise,
   with p = max(sigma - 1, 0) and q = max(1 - sigma, 0),

       |Gamma(s,z)| <= e^(pi |tau| / 2) max(1, 1 / Re z)^q e^(1 + |z| - Re z) Gamma(p + 1, 1 + |z|);

   for the lower function (Re(s) > 0 on the disk),
   gamma(s,z) = z^s int_0^1 u^(s-1) e^(-z u) du gives |gamma(s,z)| <= |z^s| / sigma,
   and also |gamma(s,z)| <= |Gamma(s)| + |Gamma(s,z)|. */
/* Gamma(x, y) for the bounds at 30 bits, real x and y > 0: the series or
   the expansion directly where they give a few bits, else the full
   function (whose estimates cost as much as an evaluation at 64 bits:
   Gamma(1/4 +- 2^-66, pi) at 64 bits 5.1 times the exact s) */
static void
gamma_upper_bound30(arb_t g, const arb_t x, const arb_t y)
{
    acb_t u, v;
    acb_init(u);
    acb_init(v);
    arb_set(acb_realref(u), x);
    arb_set(acb_realref(v), y);
    acb_hypgeom_gamma_upper_nointegration(u, u, v, 0, 30);
    if (acb_is_finite(u) && arb_is_zero(acb_imagref(u))
            && arb_rel_accuracy_bits(acb_realref(u)) >= 4)
        arb_set(g, acb_realref(u));
    else
        arb_hypgeom_gamma_upper(g, x, y, 0, 30);
    acb_clear(u);
    acb_clear(v);
}

/* A rational c = u/v in the ball x (an inexact real ball with relative
   radius below 2^-64) with |u|, v < 2^48 and v not a power of two (a
   dyadic centre is the midpoint route's own case), if there is one: a
   convergent of the continued fraction of the midpoint m, rounded to
   160 bits, that lies in the ball (a rational with v < 2^48 in a ball
   this narrow is a convergent: |x - u/v| < 1/(2 v^2)), with the
   expansion stopped at v >= 2^48.  The containment is tested only where
   it is possible: with eps >= |m - u/v| for u/v in the ball (the radius
   and the rounding of m), and |m - p_k/q_k| >= 1/(q_k^2 (a_(k+1) + 2)),
   the next partial quotient is then at least 1/(q_k^2 eps) - 2, which
   in a ball of 2^-prec holds for none of the convergents before the
   expansion ends.  (The simplest rational between the end points,
   fmpq_simplest_between, runs to denominators of half the precision
   when there is none: 36 us at 1024 bits, 0.5 ms at 16384; testing
   each convergent, 11 us at 1024 bits.) */
static int
_gamma_rational_centre(fmpq_t c, const arb_t x)
{
    arf_t m;
    fmpz_t a, b, q, p0, p1, q0, q1, t;
    slong e, k;
    double leps;
    int found = 0, cand = 0;

    if (arb_is_exact(x) || !arb_is_finite(x)
        || arf_cmpabs_2exp_si(arb_midref(x), 48) >= 0
        || arf_cmpabs_2exp_si(arb_midref(x), -48) <= 0
        || mag_cmp_2exp_si(arb_radref(x), arf_abs_bound_lt_2exp_si(arb_midref(x)) - 64) > 0)
        return 0;

    arf_init(m);
    fmpz_init(a); fmpz_init(b); fmpz_init(q);
    fmpz_init(p0); fmpz_init(p1); fmpz_init(q0); fmpz_init(q1); fmpz_init(t);

    /* log2 of eps: the radius, and 2^-158 |m| for the rounding */
    leps = FLINT_MAX(mag_get_d_log2_approx(arb_radref(x)),
        (double) arf_abs_bound_lt_2exp_si(arb_midref(x)) - 158.0) + 1.0;

    /* m = a / b */
    arf_set_round(m, arb_midref(x), 160, ARF_RND_NEAR);
    arf_get_fmpz_2exp(a, q, m);
    e = fmpz_get_si(q);
    fmpz_one(b);
    if (e >= 0)
        fmpz_mul_2exp(a, a, e);
    else
        fmpz_mul_2exp(b, b, -e);

    /* convergents p_k / q_k: p_{-1} = 1, q_{-1} = 0, p_{-2} = 0, q_{-2} = 1 */
    fmpz_zero(p0); fmpz_one(q0);
    fmpz_one(p1); fmpz_zero(q1);

    for (k = 0; k < 400; k++)
    {
        if (fmpz_is_zero(b))
        {
            /* (m = p1 / q1 exactly) */
            if (cand)
            {
                fmpz_set(fmpq_numref(c), p1);
                fmpz_set(fmpq_denref(c), q1);
                found = arb_contains_fmpq(x, c);
            }
            break;
        }

        fmpz_fdiv_qr(q, t, a, b);
        fmpz_swap(a, b);
        fmpz_swap(b, t);

        /* the previous convergent, with q as its next partial quotient */
        if (cand && log2(fmpz_get_d(q) + 2.0) >= -2.0 * log2(fmpz_get_d(q1)) - leps - 1.0)
        {
            fmpz_set(fmpq_numref(c), p1);
            fmpz_set(fmpq_denref(c), q1);
            if (arb_contains_fmpq(x, c))
            {
                found = 1;
                break;
            }
        }

        /* (p0, p1) = (p1, q p1 + p0), likewise q */
        fmpz_addmul(p0, q, p1);
        fmpz_swap(p0, p1);
        fmpz_addmul(q0, q, q1);
        fmpz_swap(q0, q1);

        if (fmpz_bits(q1) > 48 || fmpz_bits(p1) > 48)
            break;

        cand = !fmpz_is_one(q1) && fmpz_val2(q1) != fmpz_bits(q1) - 1;
    }

    arf_clear(m);
    fmpz_clear(a); fmpz_clear(b); fmpz_clear(q);
    fmpz_clear(p0); fmpz_clear(p1); fmpz_clear(q0); fmpz_clear(q1); fmpz_clear(t);

    return found;
}

static void gamma_incomplete_core_u(acb_t res, const acb_t s, const acb_t z,
    int upper, slong prec, slong uprec, acb_hypgeom_gamma_ctx_struct * ctx);

static int
midpoint_route_cauchy(acb_t res, const acb_t s, const acb_t z, int upper,
    double num, double zn, slong mprec, acb_hypgeom_gamma_ctx_struct * ctx)
{
    mag_t r, R, M, A, t, u, h, hlo, zmax, zmin;
    acb_t sm, sb, w, dd;
    arb_t x, y, g;
    arf_t xl, smax, smin, e;
    double Rd;
    slong k = 12;
    int status = 0;
    int ok, second = 0, rat = 0;
    fmpq_t c;
    mag_t rc;

    acb_indeterminate(res);

    if (acb_is_exact(s) || !arb_is_positive(acb_realref(z)))
        return 0;

    mag_init(r); mag_init(R); mag_init(M); mag_init(A); mag_init(t); mag_init(u); mag_init(h);
    mag_init(zmax); mag_init(zmin); mag_init(hlo);
    acb_init(sm); acb_init(sb); acb_init(w); acb_init(dd);
    arb_init(x); arb_init(y); arb_init(g);
    arf_init(xl); arf_init(smax); arf_init(smin); arf_init(e);
    fmpq_init(c);
    mag_init(rc);

    acb_get_mid(sm, s);

    Rd = fmin(0.25, 1.0 / (1.0 + fabs(log(fmax(fmax(zn, num), 1e-300)))));
    if (!upper)
        Rd = fmin(Rd, 0.7 * arf_get_d(arb_midref(acb_realref(sm)), ARF_RND_DOWN));
    ok = (Rd > 1e-30);
    if (ok)
        mag_set_ui_2exp_si(R, 1, (slong) floor(log2(Rd)));
    enclosure_rad(r, s);

    /* For a real s and z: the centre at the simplest rational c in the
       ball (as 1/3 for an s = 1/3 of a ball at prec bits), where the
       value costs as much as for an exact rational s (the series with
       the rational parameter, the real kernels), not as for a long
       dyadic s: Gamma(1/3 +- 2^-prec, 3 pi) took 3.1, 5.4, 8.5 times
       Gamma(1/3, 3 pi) at 1024, 4096, 16384 bits.  The ball s is in the
       disk of radius r + |c - m| about c, and the disk of radius R about
       c in the one of radius R + |c - m| about m.  (From 512 bits: at
       128 and 256 it cost up to 1.35 times the midpoint.) */
    if (ok && acb_is_real(s) && acb_is_real(z) && mprec >= 512)
    {
        rat = _gamma_rational_centre(c, acb_realref(s));
        if (rat)
        {
            arb_set_fmpq(x, c, mprec + 64);
            arb_sub(x, x, acb_realref(sm), mprec + 64);
            arb_get_mag(rc, x);
            mag_add(r, r, rc);
        }
    }

    mag_mul_2exp_si(t, r, 2);
    ok = ok && (mag_cmp(t, R) <= 0);

    /* the disk, in a box */
    acb_set(sb, sm);
    mag_add(t, R, rc);
    arb_add_error_mag(acb_realref(sb), t);
    arb_add_error_mag(acb_imagref(sb), t);
    arb_get_lbound_arf(smin, acb_realref(sb), 30);
    arb_get_ubound_arf(smax, acb_realref(sb), 30);
    arb_get_lbound_arf(xl, acb_realref(z), 30);
    acb_get_mag(zmax, z);
    acb_get_mag_lower(zmin, z);

    ok = ok && arf_sgn(xl) > 0 && (upper || arf_sgn(smin) > 0);

    if (ok)
    {
        /* the upper function */
        arf_set_mag(e, zmax);
        if (arf_cmp_si(smin, 1) >= 0 && mag_cmp_2exp_si(zmin, 0) >= 0)
        {
            /* e^(|z| - Re z) Gamma(sigma, |z|) */
            arb_set_arf(x, smax);
            arb_set_arf(y, e);
            gamma_upper_bound30(g, x, y);
            arb_sub_arf(y, y, xl, 30);
        }
        else
        {
            /* max(1, 1 / Re z)^q e^(1 + |z| - Re z) Gamma(p + 1, 1 + |z|) */
            arb_set_arf(x, smax);
            arb_sub_ui(x, x, 1, 30);
            if (arb_is_negative(x))
                arb_zero(x);
            arb_add_ui(x, x, 1, 30);
            arb_set_arf(y, e);
            arb_add_ui(y, y, 1, 30);
            gamma_upper_bound30(g, x, y);
            arb_sub_arf(y, y, xl, 30);
            if (arf_cmp_si(smin, 1) < 0 && arf_cmp_si(xl, 1) < 0)
            {
                arb_t q, v;
                arb_init(q); arb_init(v);
                arb_set_arf(q, smin);
                arb_sub_ui(q, q, 1, 30);
                arb_neg(q, q);
                arb_set_arf(v, xl);
                arb_inv(v, v, 30);
                arb_pow(v, v, q, 30);
                arb_mul(g, g, v, 30);
                arb_clear(q); arb_clear(v);
            }
        }
        arb_exp(y, y, 30);
        arb_mul(g, g, y, 30);
        /* e^(pi |tau| / 2) */
        arb_get_mag(t, acb_imagref(sb));
        arf_set_mag(e, t);
        arb_const_pi(y, 30);
        arb_mul_arf(y, y, e, 30);
        arb_mul_2exp_si(y, y, -1);
        arb_exp(y, y, 30);
        arb_mul(g, g, y, 30);
        arb_get_mag(M, g);
        ok = mag_is_finite(M);

        if (ok && !upper)
        {
            /* |Gamma(s)| + |Gamma(s,z)|, or |z^s| / sigma */
            acb_gamma(w, sb, 30);
            acb_get_mag(t, w);
            mag_add(M, M, t);

            acb_pow(w, z, sb, 30);
            acb_get_mag(A, w);
            arb_set_arf(x, smin);
            arb_get_mag_lower(t, x);
            mag_div(A, A, t);
            mag_min(M, M, A);
            ok = mag_is_finite(M);
        }
    }

    if (ok)
    {
        if (rat)
        {
            rat = _arb_hypgeom_gamma_incomplete_fmpq_fast(x, c, acb_realref(z), 1, 1, 0, upper, mprec);
            if (rat)
                acb_set_arb(res, x);
            else
            {
                /* (back to the midpoint) */
                mag_sub(r, r, rc);
                enclosure_rad(r, s);
                mag_zero(rc);
            }
        }

        if (!rat)
        {
            /* (at the midpoint of the s of a context: with its own
               context, which keeps Gamma there) */
            acb_hypgeom_gamma_ctx_struct * mc = (ctx != NULL && s == ctx->s) ? _acb_hypgeom_gamma_ctx_mid(ctx) : NULL;

            if (mc != NULL && acb_equal(mc->s, sm))
                gamma_incomplete_core_u(res, mc->s, z, upper, mprec, mprec, mc);
            else
                gamma_incomplete_core(res, sm, z, upper, mprec);
        }

        /* the step: see bessel.c */
        if (acb_is_finite(res))
        {
            k = 12;

            acb_get_mag_lower(t, res);
            if (!mag_is_zero(t))
            {
                mag_div(u, M, t);
                mag_div(u, u, R);
                arf_set_mag(e, u);
                k = 4 + arf_abs_bound_lt_2exp_si(e);
                k = FLINT_MAX(k, 12);
                k = FLINT_MIN(k, 4 * mprec + 1000);
            }
            mag_mul_2exp_si(h, R, -k);
            mag_mul_2exp_si(t, r, 3);
            if (mag_cmp(t, h) > 0)
            {
                arf_set_mag(e, t);
                mag_set_ui_2exp_si(h, 1, arf_abs_bound_lt_2exp_si(e));
            }
            mag_mul_2exp_si(t, R, -2);
            second = (mag_cmp(h, t) <= 0);
        }

        if (second)
        {
            /* the second point m' = m + h, rounded: with the bounds
               hlo <= |m' - m| <= h */
            slong wp2 = mprec + k + 200;

            arf_set_mag(e, h);
            arb_add_arf(acb_realref(w), acb_realref(sm), e, wp2);
            arb_set(acb_imagref(w), acb_imagref(sm));
            acb_get_mid(w, w);
            if (rat)
            {
                acb_zero(dd);
                arb_set_fmpq(acb_realref(dd), c, wp2);
                acb_sub(dd, w, dd, wp2);
            }
            else
                acb_sub(dd, w, sm, wp2);
            acb_get_mag(h, dd);
            acb_get_mag_lower(hlo, dd);
            mag_mul_2exp_si(t, R, -2);
            second = !mag_is_zero(hlo) && (mag_cmp(h, t) <= 0);
            if (second)
                acb_set(sm, w);
        }

        if (second)
        {
            /* (its error is multiplied by r / h: fewer bits will do) */
            {
                slong p2 = mprec;

                if (!mag_is_zero(r))
                {
                    arf_set_mag(e, r);
                    p2 = arf_abs_bound_lt_2exp_si(e);
                    arf_set_mag(e, hlo);
                    p2 = mprec - (arf_abs_bound_lt_2exp_si(e) - p2) + 20;
                    p2 = FLINT_MAX(p2, 40);
                    p2 = FLINT_MIN(p2, mprec);
                }
                gamma_incomplete_core(w, sm, z, upper, p2);
            }
            acb_sub(w, w, res, mprec);
            acb_get_mag(A, w);
            mag_div(A, A, hlo);
            mag_mul(A, A, r);                 /* the term of the first order */
            mag_sub_lower(t, R, h);
            mag_mul(t, t, t);
            mag_div(u, M, t);
            mag_mul(u, u, h);
            mag_mul(u, u, r);
            mag_sub_lower(t, R, r);
            mag_mul(t, t, t);
            mag_div(t, M, t);
            mag_mul(t, t, r);
            mag_mul(t, t, r);
            mag_add(u, u, t);                 /* the terms with M */
            mag_add(M, A, u);
            /* (about as good as possible: the terms with M are small) */
            mag_mul_2exp_si(u, u, 2);
            status = (mag_cmp(u, A) <= 0) ? 2 : 1;
        }
        else
        {
            /* r M / (R - r) */
            mag_sub_lower(t, R, r);
            mag_mul(M, M, r);
            mag_div(M, M, t);
            status = 1;
        }

        if (acb_is_finite(res) && mag_is_finite(M))
            acb_add_error_mag(res, M);
        else
        {
            acb_indeterminate(res);
            status = 0;
        }
    }

    mag_clear(r); mag_clear(R); mag_clear(M); mag_clear(A); mag_clear(t); mag_clear(u); mag_clear(h);
    mag_clear(zmax); mag_clear(zmin); mag_clear(hlo);
    acb_clear(sm); acb_clear(sb); acb_clear(w); acb_clear(dd);
    arb_clear(x); arb_clear(y); arb_clear(g);
    arf_clear(xl); arf_clear(smax); arf_clear(smin); arf_clear(e);
    fmpq_clear(c);
    mag_clear(rc);
    return status;
}

/* Rough cost estimates (in microseconds on a typical machine; only the
   ratios matter) of the series at the working precision wp, of the
   asymptotic expansion (see asymp_terms), and of the integration at
   precision prec (see bessel.c).  The terms z^k / (s+1)_k of the
   series decrease from k ~ |z| - Re(s), by a factor |z| / |s + k|. */
static double
series_terms(double sre, double sim, double zn, slong wp)
{
    /* (|s + 1 + k| >= |Im(s)|: for s far off the real axis the terms
       decrease from the first one where |z| < |Im(s)|; gamma(s, z) for
       s ~ (-0.56 + 1.47 i) 10^12, |z| ~ 335 looked like 700 terms, and
       the expansion at the end point took 90 us instead of 16 at 128
       bits) */
    double s1 = fmax(fmax(sre, 0.0) + 1.0, fabs(sim)), k0, k1, b, m, L, f, lb, bits;
    int i;

    /* (an upper bound: the terms decrease by a factor of two or more
       from k0 on) */
    k0 = fmax(2.0 * zn - s1 + 1.0, 0.0);
    m = k0 + (double) wp / fmax(1.0, log2((s1 + k0) / (zn + 1e-300)));

    if (!(zn > 1e-300 && zn < 1e15 && s1 < 1e15))
        return m + 5.0;

    /* The terms grow up to k1 = |z| - s1 (if that is positive), and
       m terms further they have decreased by
       sum_{j < m} log((b + j) / |z|) ~ (b + m) log((b + m) / |z|)
       - b log(b / |z|) - m, with b = max(s1, |z|): the m for which
       this is wp bits, by Newton's method from above (the function is
       convex). */
    k1 = fmax(zn - s1, 0.0);
    b = fmax(s1, zn);
    lb = b * log(b / zn);
    bits = 0.6931471805599453 * (double) wp;
    m = fmax(m - k1, 1.0);

    /* (to convergence: from a start far above, as k0 ~ |z| for |z| just
       below s1, four steps had left m at 4.3 10^7 for Gamma(1.5 10^9,
       0.97 s1) at 10^5 bits, against 2.3 10^6 terms; the series then
       looked 1000 times more costly than it is) */
    for (i = 0; i < 200; i++)
    {
        L = log((b + m) / zn);
        f = (b + m) * L - lb - m - bits;
        if (!(f > 0.0) || !(L > 1e-6))
            break;
        m = fmax(m - f / L, 0.0);
        if (f < 1.0)
            break;
    }

    return k1 + m + 5.0;
}

/* The form of the series for its cost (series_cost): */
#define SERIES_INT_S      1   /* s is an integer */
#define SERIES_1F1        2   /* the sum 1F1(s, s + 1, -z) of lower_series */
#define SERIES_COMPLEX_Z  4   /* z is complex, of full length */
#define SERIES_COMPLEX_S 16   /* s is complex */
#define SERIES_BITS_SHIFT 8   /* the bits of exact s and z, if few */

/* the form of the series for the function at s, z (exact s and z if
   exact): the bits of series_cost */
static int
series_form(const acb_t s, const acb_t z, int upper, double num, double zn, int exact, slong prec)
{
    int f = (acb_is_exact(s) && acb_is_int(s)) ? SERIES_INT_S : 0;

    if ((!upper || upper_by_lower_series(s))
        && !(arf_sgn(arb_midref(acb_realref(z))) > 0 || zn < num))
        f |= SERIES_1F1;
    if (!acb_is_real(z) && acb_bits(z) > 64)
        f |= SERIES_COMPLEX_Z;
    if (!acb_is_real(s))
        f |= SERIES_COMPLEX_S;
    if (exact && FLINT_MAX(acb_bits(s), acb_bits(z)) <= FLINT_MIN(prec / 32, 4096))
        f |= FLINT_MAX(acb_bits(s), acb_bits(z)) << SERIES_BITS_SHIFT;

    return f;
}

static double
series_cost(double sre, double sim, double zn, slong wp, int sform)
{
    double terms = series_terms(sre, sim, zn, wp), p = (double) wp, c;

    /* (at higher precision, the powers and the gamma function cost as
       much as some hundred terms, and the terms are cheap, in particular
       with an integer parameter) */
    if (wp <= 128)
        return 5.0 + terms * (0.12 + 0.0005 * p);

    c = (0.05 + 0.00012 * p) * ((sform & SERIES_INT_S) ? 0.4 : 1.0);

    /* (the series 1F1(s, s+1, -z), which lower_series sums for z in the
       left half-plane with |z| >= |s|: 0.35 to 0.45 microseconds per
       term with a short s, for 100 to 4000 terms from 350 to 3400
       bits; taken into account for an integer s, where the terminating
       expansion is the alternative) */
    if ((sform & (SERIES_INT_S | SERIES_1F1 | SERIES_COMPLEX_Z)) == (SERIES_INT_S | SERIES_1F1))
        c = fmax(c, 0.44);

    /* (a complex z of full length is multiplied in at every term: with
       s = 10^5, z = s (1 + i) / sqrt(2) rounded, 0.54, 1.9 and 12.7
       microseconds per term at 333, 3333 and 33333 bits) */
    if (sform & SERIES_COMPLEX_Z)
    {
        c = fmax(c, 0.4 + 3.5e-4 * p);

        /* (with a complex s, the sums take baby-step giant-step from
           150 terms (pfq_sum), some 0.65 of that: Gamma(1 + 200i, 300 pi
           e^(1.5i)) at 1024 bits, 2775 terms at about 2000 bits, 2.2 ms
           against the 3430 units estimated, and the integration, 5.2 ms
           against 5100 units, was taken) */
        if ((sform & SERIES_COMPLEX_S) && terms >= 150.0 && (wp <= 2048 || !(sform & SERIES_1F1)))
            c *= 0.65;
    }

    /* (exact s and z of h = sform >> SERIES_BITS_SHIFT bits, at high precision: the
       series is summed by binary splitting, some 0.15 to 0.4 per term
       for h of 23 to 43 at 10^5 and 2 10^5 bits; Gamma(1.5 10^9, 0.97
       s) at 2 10^5 bits by the series 1.1 s, which was estimated as
       100 s, by the integration 3.8 s) */
    if ((sform >> SERIES_BITS_SHIFT) > 0 && terms >= 1000.0 && wp >= 2000)
        c = fmin(c, 0.3 + 0.005 * (double) (sform >> SERIES_BITS_SHIFT));

    return 5.0 + 0.2 * (p - 128.0) + terms * c;
}

/* The number of terms (1-s)_k / z^k of the asymptotic expansion needed
   for wp bits: the k-th ratio is |1 - s + k| / |z|, so that n terms gain
   G(n) = sum_(k<n) log(|z| / |a + k|), a = 1 - s, which is computed from
   the integral, n log|z| - Re(a ((1 + t) log(1 + t) - t + t log a)),
   t = n / a; the least n
   with G(n) >= wp log 2 among those up to the last point
   K = -Re a + sqrt(|z|^2 - Im a^2) where the ratios are at most one,
   infinite if there is none.  (It was a fixed-point iteration with the
   ratio modelled as hypot(|s|, k) / |z|, which does not see the dip of
   |1 - s + k| near k = Re s - 1 and had not converged for |s| << |z|:
   Gamma(10.25, 53248) at 10^5 bits got 52500 terms where none suffice.) */
static double
asymp_G(double ar, double ai, double lz, double n)
{
    /* n (log|z| - log|a|) - Re(a ((1 + t) log(1 + t) - t)), t = n / a
       (without the cancellation of the two values of F for |n| << |a|,
       s ~ 2^100) */
    double aa = ar * ar + ai * ai, tr = n * ar / aa, ti = -n * ai / aa, la = 0.5 * log(aa);
    double hr, hi, ur;

    if (tr * tr + ti * ti < 1e-4)
    {
        /* sum_(j>=2) (-1)^j t^j / (j (j - 1)) */
        double pr = tr * tr - ti * ti, pi = 2.0 * tr * ti, qr, qi;
        int jj;
        hr = hi = 0.0;
        for (jj = 2; jj <= 10; jj++)
        {
            double c = ((jj % 2) ? -1.0 : 1.0) / (jj * (jj - 1.0));
            hr += c * pr;
            hi += c * pi;
            qr = pr * tr - pi * ti;
            qi = pr * ti + pi * tr;
            pr = qr;
            pi = qi;
        }
    }
    else
    {
        /* (1 + t) log(1 + t) - t */
        double lr = 0.5 * log((1.0 + tr) * (1.0 + tr) + ti * ti), li = atan2(ti, 1.0 + tr);
        hr = (1.0 + tr) * lr - ti * li - tr;
        hi = (1.0 + tr) * li + ti * lr - ti;
    }
    ur = ar * hr - ai * hi;
    return n * (lz - la) - ur;
}

static double
asymp_terms(double sr, double si, double zn, slong wp, double nterm)
{
    double ar = 1.0 - sr, ai = -si, lz, target, K, lo, hi, n;

    if (!(zn > 0.0) || !(zn < 1e300) || !(fabs(sr) < 1e300) || !(fabs(si) < 1e300) || !(zn > fabs(ai)))
        return INFINITY;
    lz = log(zn);
    target = 0.6931471805599453 * (double) wp;

    /* (the factor of the error bound of the expansion of U(1, 1 + s, z)
       in acb_hypgeom_u_asymp, with sigma = |b - 2a| / |z| = |s - 1| / |z|,
       alpha = 1 / (1 - sigma) and rho = |2a^2 - 2ab + b| / 2 + sigma (1 +
       sigma / 4) alpha^2: 2 alpha exp(2 rho alpha / |z|), no bound for
       sigma >= 1; the terms alone said that the expansion converges
       for real s ~ z, where the bound loses everything: Gamma(23.6, 26)
       had 10 bits at 61, and the quadrature took over at 53 bits, 0.2 ms
       against 12 us by the series) */
    {
        double sig = hypot(sr - 1.0, si) / zn, alpha, rho;

        if (!(sig < 0.98))
            return INFINITY;
        alpha = 1.0 / (1.0 - sig);
        rho = 0.5 * hypot(sr - 1.0, si) + sig * (1.0 + 0.25 * sig) * alpha * alpha;
        target += log(2.0 * alpha) + 2.0 * rho * alpha / zn;
    }

    K = -ar + sqrt((zn - ai) * (zn + ai));
    if (!(K > 0.0))
        return INFINITY;
    /* (a little short of K: the terms there are about as large as at
       K, the end of the range) */
    if (!(asymp_G(ar, ai, lz, K) >= target))
        n = INFINITY;
    else
    {
        /* G increases on [max(0, k1), K], k1 = -ar - sqrt(|z|^2 - ai^2),
           where the ratios are at most one */
        lo = fmax(0.0, -ar - sqrt((zn - ai) * (zn + ai)));
        if (asymp_G(ar, ai, lz, lo) >= target)
            n = lo;
        else
        {
            hi = K;
            while (hi - lo > 1.0 + 1e-9 * hi)
            {
                double mid = 0.5 * (lo + hi);
                if (asymp_G(ar, ai, lz, mid) >= target)
                    hi = mid;
                else
                    lo = mid;
            }
            n = ceil(hi);
        }
    }

    /* (for a positive integer s, the expansion terminates after s
       terms: Gamma(s, z) = (s-1)! e^(-z) sum_{k<s} z^k / k!) */
    return (nterm > 0.0) ? fmin(n, nterm) : n;
}

static double
asymp_cost(double sr, double si, double zn, slong wp, double nterm)
{
    return 4.0 + asymp_terms(sr, si, zn, wp, nterm) * (0.15 + 0.0005 * (double) wp);
}

static double integration_cost_0(double num, double zn, int real, int upper, double bits);

/* The cost of the integration by the saddle-point series with the start
   expanded at the saddle (sd_series.c), where the contour from Log z
   passes the saddle Log s: from |s_0| = |tanh(u / 2)|, u = log(z / s)
   (principal), with a margin (times 1.5, + 50); infinity if none */
static double
sd_start_cost(const acb_t s, const acb_t z, double num, double zn, slong prec)
{
    double sr = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
    double si = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
    double zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    double zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    double ur, ui, ch, sh, as0, c;

    ur = log(zn / num);
    ui = atan2(zi, zr) - atan2(si, sr);
    ui = remainder(ui, 2.0 * 3.141592653589793);
    /* |tanh(x + iy)|^2 = (cosh 2x - cos 2y) / (cosh 2x + cos 2y) */
    ch = cosh(ur);
    sh = cos(ui);
    as0 = (ch + sh > 0.0) ? sqrt((ch - sh) / (ch + sh)) : 1.0;
    c = _acb_hypgeom_sd_series_cost_start(num, as0, prec);
    return (c < INFINITY) ? 1.5 * c + 50.0 : INFINITY;
}

static double
integration_cost(double num, double zn, int real, int upper, slong prec, double zarg)
{
    double bits = (double) prec + 12.0 + log2(2.0 + zn + num), c;

    /* (the contour grows with the argument of z: for complex z of
       modulus 9 to 940 and s = 1/2, 7/2, 1 + 1.5i, 1/4 + 7i, -1/2 + 30i,
       1 + 200i, the integration took 1.3 to 2.4 times as long at arg z =
       1.5 to 3 as at 0.5, at 256 and 1024 bits; with the estimate of the
       series, Gamma(1 + 200i, 100 pi e^(1.5i)) at 256 bits went to the
       integration, 0.68 ms against 0.35 ms by the series) */
    c = integration_cost_0(num, zn, real, upper, bits);
    if (bits > 4 * 53 && isfinite(zarg))
        c *= 1.0 + 0.12 * zarg * zarg;
    return c;
}

static double
integration_cost_0(double num, double zn, int real, int upper, double bits)
{
    double c = _acb_hypgeom_sd_quad_path_cost(bits);

    /* (measured at 64 to 256 bits, with the nodes at hand: 30 to 330
       microseconds for the upper function and 50 to 600 for the lower
       one at 64 bits, for real and complex s and z of sizes up to 1000;
       two to four times that at 128 bits) */
    if (bits <= 4 * 53)
        return (upper ? 4.0 : 8.0) * c;
    /* (a third of the path cost with real variables) */
    if (bits <= 1024.0)
        return (real ? 0.3 : 0.75) * c;
    return (real ? 0.25 : 0.75) * c;
}

/* The cancellation (in bits) which the series route must absorb through
   its working precision: that of the series for the lower function in
   the form used (see lower_series), and for the upper function computed
   from it also that of Gamma(s) - gamma(s,z), where
   |Gamma(s,z)| ~ |z|^(Re(s)-1) e^(-Re z) for |z| beyond Re(s).  For the
   implementation of the upper function used otherwise, the terms grow
   to e^|z| while the function is of size e^(-Re z) or more. */
/* The bits by which Gamma(s) exceeds Gamma(s, z) ~ z^(s-1) e^-z, which
   the upper function computed as Gamma(s) - gamma(s, z) loses: for
   real s > 0 in the form tuned there; otherwise with log |Gamma(s)| at
   the complex s (Gamma(s, z) at s ~ 2^40 (-0.36 + 0.93i), z ~ 21 at 128
   bits, where Gamma(s) is far smaller: the real form gave 10^12 bits,
   capped at 4 prec, and the expansion at z was taken, 85 us against
   15 us by the series) */
static double
upper_loss(double sre, double sim, double zn, double zre, double zim)
{
    /* (at a nonpositive integer s = -m, the scale of the residue of
       Gamma, 1 / m!, in place of log Gamma(s) = inf, which capped the
       cancellation at 4 prec and sent Gamma(0, z) at 256 bits to the
       integration, 0.47 ms against 0.03 ms by the series) */
    if (sim == 0.0 && sre <= 0.0 && sre == floor(sre) && sre > -1e15)
        return fmax(0.0, 1.45 * (-lgamma(1.0 - sre) - (sre - 1.0) * log(zn) + zre));

    if (sim == 0.0 && sre > 0.0)
        return fmax(0.0, 1.45 * (lgamma(fmax(sre, 1.0)) - (sre - 1.0) * log(zn) + zre));

    {
        /* (the subtracted term z^s e^-z / s sum_k z^k / (s+1)_k is about
           Gamma(s) in size for real s, but for complex s its largest term
           can exceed Gamma(s) by far, the sum cancelling: at k ~ sqrt(|z|^2
           - (Im s)^2) - Re s - 1, where the ratio |z| / |s + 1 + k| falls
           below 1; Gamma(1/2 + 300i, 300 pi) at 1024 bits fell 30 bits
           short and took a second attempt) */
        double top = _acb_hypgeom_d_lgamma_re(sre, sim, 0), lz = log(zn), kk;

        if (zn > fabs(sim) && zn < 1e15)
        {
            kk = sqrt((zn - sim) * (zn + sim)) - sre - 1.0;
            if (kk > 0.0)
            {
                double lmax = kk * lz - (_acb_hypgeom_d_lgamma_re(sre + 1.0 + kk, sim, 0)
                    - _acb_hypgeom_d_lgamma_re(sre + 1.0, sim, 0));
                double pre = sre * lz - sim * atan2(zim, zre) - zre - log(hypot(sre, sim));
                if (isfinite(lmax) && isfinite(pre))
                    top = fmax(top, lmax + pre);
            }
        }

        return fmax(0.0, 1.45 * (top - ((sre - 1.0) * lz - sim * atan2(zim, zre) - zre)));
    }
}

/* For complex s, the bits lost by the series route of the upper function
   (and of the lower function, below)
   (Gamma(s) - z^s / s times the series of either form, see lower_series
   and method_series): the largest term of the form used, with its
   prefactor, or Gamma(s), against Gamma(s, z).  The latter is about
   z^(s-1) e^-z for z beyond s, and Gamma(s) where the lower function is
   bounded well below it (the sum of the absolute values of the terms of
   the first form).  (It was the growth of the terms against the lower
   function plus the loss of Gamma(s) - gamma(s, z) with the largest term
   of the first form, which counted the growth twice, and for |z| < |s|
   took Gamma(s, z) as z^(s-1) e^-z: Gamma(1 + 200i, 3 pi e^(3i)) at 256
   bits was summed at 678 bits, where 258 suffice; Gamma(1 + 1.5i, 30 pi
   e^(1.5i)) went to the integration, 4 times the series.)  Returns a
   negative number where the estimate does not apply. */
static double
series_cancellation_complex(int upper, int kummer, double sre, double sim, double sn,
    double zn, double zre, double zim, slong wp)
{
    double lz, az, ls, pre, lmax, lmk, lg, lres, kk, k, t, c;

    if (!(zn > 1e-100 && zn < 1e15 && sn > 1e-100 && sn < 1e15))
        return -1.0;

    lz = log(zn);
    az = atan2(zim, zre);
    ls = log(sn);
    lg = _acb_hypgeom_d_lgamma_re(sre, sim, 0);

    /* the first form: z^s e^-z / s times z^k / (s+1)_k, whose terms grow
       while |z| > |s + 1 + k| */
    pre = sre * lz - sim * az - zre - ls;
    kk = (zn > fabs(sim)) ? sqrt((zn - sim) * (zn + sim)) - sre - 1.0 : 0.0;
    kk = fmax(kk, 0.0);
    lmk = 0.0;
    if (kk > 0.0)
        lmk = kk * lz - (_acb_hypgeom_d_lgamma_re(sre + 1.0 + kk, sim, 0)
                - _acb_hypgeom_d_lgamma_re(sre + 1.0, sim, 0));
    lmk = fmax(lmk, 0.0) + pre;

    if (kummer)
        lmax = lmk;
    else
    {
        /* the second form: z^s / s times s / (s + k) (-z)^k / k!, largest
           at k ~ |z| */
        k = floor(zn);
        lmax = 0.0;
        if (k >= 1.0)
        {
            t = k * lz - lgamma(k + 1.0) - 0.5 * log((sre + k) * (sre + k) + sim * sim) + ls;
            lmax = fmax(lmax, t);
            t = (k + 1.0) * lz - lgamma(k + 2.0) - 0.5 * log((sre + k + 1.0) * (sre + k + 1.0) + sim * sim) + ls;
            lmax = fmax(lmax, t);
        }
        lmax += sre * lz - sim * az - ls;
    }

    if (!isfinite(lmax) || !isfinite(lmk) || !isfinite(lg))
        return -1.0;

    if (upper)
    {
        /* |gamma(s, z)| <= the sum of the terms of the first form; where
           these decrease from the first by ratios of at most 1/2, gamma(s,
           z) is about the first term, and Gamma(s, z) about -gamma(s, z)
           if that is larger than Gamma(s) (Gamma(1 + 200i, 0.3 pi
           e^(0.5i)): e^-106 against e^-311) */
        if (lmk + log(4.0 + 2.0 * kk) < lg - 2.0)
            lres = lg;
        else if (kk == 0.0 && zn <= 0.5 * hypot(sre + 1.0, sim) && pre > lg + 2.0)
            lres = pre;
        else if (zn > sre)
            lres = (sre - 1.0) * lz - sim * az - zre;
        else
            lres = fmin(lg, pre);

        c = fmax(0.0, 1.45 * (fmax(lmax, lg) - lres));
    }
    else
    {
        /* the lower function: about the first term where the terms do
           not grow, and for z beyond s the larger of Gamma(s) and Gamma(s,
           z) (it was taken as e^(Re z) against terms of e^|z|, which for
           Gamma(1 + 200i), e^-311, against Gamma(s, z), e^-321, at z =
           100 pi e^(1.5i) gave 423 bits for 79, and the integration was
           taken, 7 times the series, at 256 bits) */
        double las = (sre - 1.0) * lz - sim * az - zre;

        if (kk == 0.0)
            lres = pre;
        else if (zn > sre && lg > las + 2.0)
            lres = lg;
        else if (zn > sre && las > lg + 2.0)
            lres = las;
        else
            lres = fmin(lg, las);

        lres = fmin(lres, lmk + log(4.0 + 2.0 * kk));
        c = fmax(0.0, 1.45 * (lmax - lres));
    }

    /* (the losses of the sum itself, as the wrapping effect of
       rectangular splitting with complex data, are the business of
       acb_hypgeom_pfq_sum: see the accuracy of the sum there) */

    return c;
}

static double
series_cancellation(int upper, int by_lower, double sre, double sim, double sn,
    double zn, double zre, double zim, slong wp)
{
    double c;

    if (sim != 0.0)
    {
        int kummer = (zre > 0.0) || (zn < sn && (!upper || by_lower || sn >= 4.0 * zn + 16.0));

        c = series_cancellation_complex(upper, kummer, sre, sim, sn, zn, zre, zim, wp);
        if (c >= 0.0)
            return c;
    }

    if (upper && !by_lower)
    {
        /* (at a nonpositive integer s the series is that of the limit,
           with z 2F2(1, 1; 2, 2; -z), whose terms grow to e^|z| / |z| while
           its sum is e^(-Re z) / |z| in size for Re z < 0 and about log |z|
           otherwise: that loss too, which sent Gamma(0, 30) at 64 bits to
           a second attempt, 54 against 18 us for s = 1/3; measured losses
           of the limit 10, 24 and 80 bits at z = 3, 10, 30, estimated 8,
           27 and 85) */
        if (sim == 0.0 && sre <= 0.0 && sre == floor(sre))
            c = fmax(0.0, 1.45 * (zn + fmin(zre, 0.0)) - log2(fmax(zn, 1.0))
                - log2(fmax(log(fmax(zn, 1.0)) + 0.58, 1.0)));
        else
            c = 1.45 * (zn - fabs(zre));
        if (zre > 0.0 && zn > sre)
            c += upper_loss(sre, sim, zn, zre, zim);
        return c;
    }

    if (zre > 0.0 || zn < sn)
    {
        c = (zn < sn) ? 0.0 : 1.45 * (zn - zre);

        /* (The sum of z^k / (s+1)_k is s e^z z^(-s) gamma(s, z).  For
           real s > 0 its size e^(Re z) holds where the integral for
           gamma(s, z) is dominated by its saddle point at t = s - 1,
           which the ray to z passes for Re(z) > s - 1; for 0 < Re(z) < s
           the end point z dominates, the sum is about s / |s - z|, and
           the cancellation is the growth of the largest term,
           e^((|z| - s) - s log(|z| / s)) for |z| > s, with the
           number of terms of that size, up to sqrt(s): with
           s = 10^5, z = s (1 + i) / sqrt(2), a few bits where
           1.45 (|z| - Re(z)) would take 42500.) */
        if (zn >= sn && zre > 0.0 && zre < sre && sn < 1.001 * sre)
        {
            double m = (zn > sn) ? (zn - sn) - sn * log(zn / sn) : 0.0;

            c = fmin(c, 1.45 * m + log2(1.0 + sqrt(sn)) + 4.0);
        }
    }
    else
        c = 1.45 * (zn + zre);

    if (upper && zn > sre)
        c += upper_loss(sre, sim, zn, zre, zim);

    return c;
}

/* a lower bound for the cost 1.5 c + 50 of the saddle-point series as
   estimated by _acb_hypgeom_sd_series_cost_start (c >= 2 sds_cost0 + 100, sds_cost0
   >= 40) */
#define SD_START_COST_MIN 320.0

/* (and it was not chosen below |s| ~ 10^5: none for |s| = 0.5 to 200.5
   at 128 to 4096 bits, z = 0.1 s to 5 s of phase 0 and 0.5, s of phase 0
   to 1, exact z or a ball, nor for |s| = 100.5 to 30000.5 at 16384 and
   33220 bits, z ~ 0.9 s to 1.1 s, where the estimate cost 25 us a call:
   Gamma(2.5, 0.3 pi), a ball z at 1024 bits, 73 -> 42 us) */
#define SD_START_NUM_MIN 1000.0

/* the bit-burst algorithm for the upper function: from about 50000
   bits, and its estimated cost in the units of the other estimates,
   where the series and the expansions take some 0.53 us per unit
   (Gamma(10.25, z), z of full length ~ 10 to 1000, at 10^5, 332000 and
   10^6 bits, 0.49 to 0.59).  It takes 0.16, 0.78 and 2.9 to 3.7 s
   there (s = 10.25, real z of 10^-3 to 10^7): at 10^6 bits Gamma(10.25,
   z ~ 10) 3.3 s against 9.0 s by the series, z ~ 10^-3 2.9 against 4.6
   s, z ~ 10^7 3.1 against 5.8 s by the expansion; at 10^5 bits z ~ 10
   0.16 against 0.14 s, z ~ 1000 0.17 against 0.28 s. */
#define GAMMA_BB_COST(prec) (1.5e6 * pow((double) (prec) / 332000.0, 1.31))
#define GAMMA_BB_PREC 50000
/* the least |s| for the generic bit-burst algorithm (see gamma_core_u_plan) */
#define GAMMA_BB_NUM_MIN 4000.0
/* (against the expansion, whose estimate is 2 to 6 times its cost from
   10^5 to 10^6 bits: Gamma(10.25, z) for z of full length ~ 6 prec at
   10^5 and 332000 bits 0.072 and 0.73 s against 0.39 and 4.3 s, z ~ 10^7
   at 10^6 bits 5.8 against 34 s; also 0.042 against 0.090 s at z ~ 10^12,
   10^5 bits) */
#define GAMMA_BB_ASYMP 0.25

static void gamma_incomplete_core_u(acb_t res, const acb_t s, const acb_t z,
    int upper, slong prec, slong uprec, acb_hypgeom_gamma_ctx_struct * ctx);

/* (the cheapest of the other methods, for exact s and z) */
/* log2 |Gamma(s)| - log2 |Gamma(s, z)|, with Gamma(s, z) ~ z^(s-1) e^-z
   (|z| beyond |s|) */
static double
_lower_by_upper_dl(const acb_t s, double zn, const acb_t z)
{
    double sre = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
    double sim = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
    double zre = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    double zim = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    double lu = (sre - 1.0) * log(zn) - sim * atan2(zim, zre) - zre;
    double d = (_acb_hypgeom_d_lgamma_re(sre, sim, 0) - lu) * 1.4426950408889634;
    return isfinite(d) ? d : 0.0;
}

static double
gamma_upper_other_cost(const acb_t s, const acb_t z, slong prec)
{
    double num, zn, sre, sim, ssim, zre, c_first, c_int, cancel;
    int sform, int_ok;

    if (!acb_is_exact(s) || !acb_is_exact(z)
        || !acb_is_finite(s) || !acb_is_finite(z) || acb_contains_zero(z)
        || (acb_is_int(s) && arf_sgn(arb_midref(acb_realref(s))) > 0))
        return INFINITY;

    zn = ACB_HYPGEOM_ABS_D(z);
    num = ACB_HYPGEOM_ABS_D(s);
    if (!isfinite(zn) || !isfinite(num) || zn > 1e300 || num > 1e300 || zn < 1e-270)
        return INFINITY;
    sre = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
    sim = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
    zre = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    /* (Im(s) for the cost of the series where it is lower_series) */
    ssim = upper_by_lower_series(s) ? sim : 0.0;

    int_ok = arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 860) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), 860) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(s)), 860) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(s)), 860) < 0;
    c_int = int_ok ? integration_cost(num, zn, acb_is_real(s) && acb_is_real(z), 1, prec,
        fabs(atan2(arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR), zre))) : INFINITY;

    sform = series_form(s, z, 1, num, zn, 1, prec);

    cancel = series_cancellation(1, upper_by_lower_series(s), sre, sim, num, zn, zre,
        arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR), prec);
    cancel = FLINT_MIN(cancel, 4.0 * (double) prec);
    c_first = 1.5 * series_cost(sre, ssim, zn, prec + 30 + (slong) cancel, sform);
    if (isfinite(asymp_terms(sre, sim, zn, prec + 8, 0.0)))
        c_first = fmin(c_first, GAMMA_BB_ASYMP * asymp_cost(sre, sim, zn, prec + 8, 0.0));

    /* (the saddle-point series, as below) */
    if (int_ok && num >= SD_START_NUM_MIN && fmin(c_int, c_first) > SD_START_COST_MIN)
        c_int = fmin(c_int, sd_start_cost(s, z, num, zn, prec));

    /* (the expansion at the end point, as below, for |s| >= 64) */
    if (num >= 64.0)
    {
        double tw, lb;
        slong nw;
        nw = _acb_hypgeom_gamma_endpoint_terms(&tw, sre, arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR),
            zre, arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR), prec + 10);
        lb = log2(num) / 300.0;
        {
            slong h = FLINT_MAX(acb_bits(s), acb_bits(z));
            tw = nw * (1.0 + prec / 500.0);
            if (nw >= 64 && h <= prec / 32)
                tw = fmin(tw, nw * (1.0 + (4.0 * h + 40.0) * log2(nw) / 500.0));
        }
        if (nw > 0)
            c_first = fmin(c_first, 300.0 + tw + 600.0 * lb * lb);
    }

    return fmin(c_first, c_int);
}

/* Whether the bit-burst algorithm (gamma_upper_bb.c) is expected to be
   the cheapest for Gamma(s, z) at exact s (not a positive integer) and
   exact z, by the estimates of the dispatch below (a simplified form of
   them, for exact input), with the costs of the other methods
   multiplied by fother (for the jets, gamma_incomplete_jet.c) */
int
_acb_hypgeom_gamma_upper_bb_better(const acb_t s, const acb_t z, slong prec, double fother)
{
    if (prec < GAMMA_BB_PREC)
        return 0;
    return GAMMA_BB_COST(prec) < fother * gamma_upper_other_cost(s, z, prec);
}

/* The estimated cost of Gamma(s, z) for exact s and z (in the units of
   the estimates, some 0.53 us at high precision), the cheapest of the
   methods including the bit-burst algorithm; infinite if not estimated */
double
_acb_hypgeom_gamma_upper_cost(const acb_t s, const acb_t z, slong prec)
{
    double c = gamma_upper_other_cost(s, z, prec);
    if (prec >= GAMMA_BB_PREC && acb_bits(s) <= prec / 256 && acb_bits(z) >= 256)
        c = fmin(c, GAMMA_BB_COST(prec));
    return c;
}

static void
gamma_incomplete_core(acb_t res, const acb_t s, const acb_t z, int upper,
    slong prec)
{
    gamma_incomplete_core_u(res, s, z, upper, prec, prec, NULL);
}

/* The state of gamma_core_u, shared by its stages */
/* a = s for an exact s (dyadic parts): the common denominator of the
   parts, the larger of the two powers of two (not canonicalised) */
static void
acb_get_fmpqi_dyadic(fmpqi_t a, const acb_t s)
{
    fmpq_t x, y;

    fmpq_init(x);
    fmpq_init(y);
    arf_get_fmpq(x, arb_midref(acb_realref(s)));
    arf_get_fmpq(y, arb_midref(acb_imagref(s)));
    if (fmpz_cmp(fmpq_denref(x), fmpq_denref(y)) >= 0)
        fmpz_set(fmpqi_denref(a), fmpq_denref(x));
    else
        fmpz_set(fmpqi_denref(a), fmpq_denref(y));
    fmpz_divexact(fmpzi_realref(fmpqi_numref(a)), fmpqi_denref(a), fmpq_denref(x));
    fmpz_mul(fmpzi_realref(fmpqi_numref(a)), fmpzi_realref(fmpqi_numref(a)), fmpq_numref(x));
    fmpz_divexact(fmpzi_imagref(fmpqi_numref(a)), fmpqi_denref(a), fmpq_denref(y));
    fmpz_mul(fmpzi_imagref(fmpqi_numref(a)), fmpzi_imagref(fmpqi_numref(a)), fmpq_numref(y));
    fmpq_clear(x);
    fmpq_clear(y);
}

typedef struct
{
    acb_ptr res;
    acb_srcptr s;
    acb_srcptr z;
    int upper;
    slong prec, uprec;
    double num, zn, sre, sim, ssim, c_int, c_first, cancel, nterm, aloss, afac;
    int asymp_ok, asymp_first, sform;
    slong wp_next, need_wp, awpl, aterms_wp, lsm, amin;
    double aterms;
    slong wp, acc_in, goal, target, accept, best_acc;
    acb_t best, t;
    int inexact, round, series_plausible, mid_tried, int_ok, int_tried, int_done, int_first;
    int cheap_tried, lazy, easy;
    acb_hypgeom_gamma_ctx_struct * ctx;   /* the context of s, or NULL */
    const fmpqi_struct * q;   /* s exactly, from the context (or NULL) */
    int sexact;   /* s exact, or the ball of q (refreshed to the working precision) */
    int qexact;   /* s known exactly (as q or an exact ball) and z exact */
}
gamma_state;

/* The rational s for the bit-burst kernels: q where the context has it
   (where s is its ball), else the exact dyadic s; its bits */
/* the ball of q to wp + 64 bits at least (before an attempt at wp) */
static void
gamma_s_prepare(gamma_state * S, slong wp)
{
    if (S->q != NULL)
        _acb_hypgeom_gamma_ctx_prepare(S->ctx, wp);
}

static slong
gamma_s_bits(const gamma_state * S)
{
    if (S->q != NULL)
        return FLINT_MAX(fmpzi_bits(fmpqi_numref(S->q)), fmpz_bits(fmpqi_denref(S->q)));
    return acb_bits(S->s);
}

static void
gamma_s_fmpqi(fmpqi_t a, const gamma_state * S)
{
    if (S->q != NULL)
        fmpqi_set(a, S->q);
    else
    {
        acb_get_fmpqi_dyadic(a, S->s);
        fmpqi_canonicalise(a);
    }
}

static void
gamma_s_fmpq(fmpq_t a, const gamma_state * S)
{
    if (S->q != NULL)
        fmpq_set_fmpz_frac(a, fmpzi_realref(fmpqi_numref(S->q)), fmpqi_denref(S->q));
    else
        arf_get_fmpq(a, arb_midref(acb_realref(S->s)));
}

#define GAMMA_CONTINUE 0
#define GAMMA_DONE 1      /* the result is in best */
#define GAMMA_RETURN 3    /* the result is in res, final */

/* checks of the input; the goal, the target and the accepted accuracy (GAMMA_RETURN: res is set) */
static int
gamma_core_u_setup(gamma_state * S)
{
    if (!acb_is_finite(S->s) || !acb_is_finite(S->z))
    {
        method_nointegration(S->res, S->s, S->z, S->upper, 0, S->prec);
        return GAMMA_RETURN;
    }

    S->zn = hypot(arf_get_d(arb_midref(acb_realref(S->z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(S->z)), ARF_RND_NEAR));
    S->num = hypot(arf_get_d(arb_midref(acb_realref(S->s)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(S->s)), ARF_RND_NEAR));

    /* inputs not faithfully representable as doubles: the cost
       estimate below is meaningless, and the series and asymptotic
       expansions handle all such inputs quickly; for arguments beyond
       the range of doubles, with the bits of the exponents of z (z^s
       and e^-z, as for the Bessel functions) */
    if (!isfinite(S->zn) || !isfinite(S->num) || S->zn > 1e300 || S->num > 1e300
        || (S->zn < 1e-300 && !acb_contains_zero(S->z)))
    {
        slong extra = (isfinite(S->num) && S->num <= 1e300) ? _acb_hypgeom_bessel_extreme_bits(S->s, S->z, S->prec) : 0;

        /* (the lower function for huge z: Gamma(s) - Gamma(s, z), with
           Gamma(s) at the precision and only Gamma(s, z) at the raised
           one; the series of the lower function would run at the raised
           precision throughout, Gamma(s) included: 9 s at 2^(10^6)) */
        if (!S->upper && extra != 0 && !(S->zn < 1e-300))
        {
            acb_t g;
            acb_init(g);
            method_nointegration(S->res, S->s, S->z, 1, 0, S->prec + extra);
            acb_hypgeom_gamma(g, S->s, S->prec + 10);
            acb_sub(S->res, g, S->res, S->prec);
            acb_clear(g);
            return GAMMA_RETURN;
        }

        method_nointegration(S->res, S->s, S->z, S->upper, 0, S->prec + extra);
        if (extra != 0)
            acb_set_round(S->res, S->res, S->prec);
        return GAMMA_RETURN;
    }

    /* (the ball of a rational q of the context counts as exact: the
       bit-burst kernels take q, the series and the expansion the rational
       parameter for a real q, and the ball is refreshed to the working
       precision of each attempt, see gamma_s_prepare) */
    S->sexact = acb_is_exact(S->s) || S->q != NULL;
    S->inexact = !S->sexact || !acb_is_exact(S->z);
    S->qexact = !S->inexact;

    /* a ball z which meets the cut (-inf, 0] from both sides (unless s
       is a positive integer, for which there is no cut): no method
       gives more than the jump of the function */
    if (z_meets_cut(S->s, S->z))
    {
        method_nointegration(S->res, S->s, S->z, S->upper, 0, S->prec);
        return GAMMA_RETURN;
    }

    /* the goal is capped by the relative accuracy of the inputs:
       nothing more is attainable, and hopeless input balls then
       terminate after the first cheap attempt; the target also
       accounts (heuristically) for the conditioning */
    /* (Gamma(s,z) is entire in s, while gamma(s,z) has a pole at 0) */
    S->acc_in = S->upper ? acb_rel_one_accuracy_bits(S->s) : acb_rel_accuracy_bits(S->s);
    S->target = acb_rel_accuracy_bits(S->z);
    S->acc_in = FLINT_MIN(S->acc_in, S->target);
    S->acc_in = FLINT_MAX(S->acc_in, 0);
    S->goal = FLINT_MIN(S->prec, S->acc_in);
    S->target = attainable_accuracy(S->s, S->z, S->upper, S->num, S->zn, S->prec);
    S->target = FLINT_MIN(S->goal, S->target);

    /* Accept results this close to the target.  For inexact input the
       target is only a heuristic estimate of what is attainable; a
       result short of it is compared with the integration on the
       input balls. */
    S->accept = S->target - (S->inexact ? 4 : 5);

    /* Input which is as accurate as the precision (the result of
       rounding at this precision, as a rule): up to 1000 bits, a first
       result on the input balls which is a few more bits short is
       accepted, since the function at the midpoints with a bound for
       the variation costs several times as much there, and the caller
       has more bits for less by raising the precision. */
    S->lazy = S->inexact && S->uprec <= 1000 && S->acc_in >= S->uprec - 16;

    return GAMMA_CONTINUE;
}

/* The window of U on the real line below (gamma_core_u_kernels), by
   r = z/s: s >= 1000, 0.95 <= r <= 1.15 up to 160 bits; from s = 10^4
   wider and to 384 bits (s = 10^4 to 10^5, minima of three alternated
   runs: 0.32 to 0.9 of the time of the other methods for r = 0.93 to 1.3
   at 96 to 384 bits, where the transition region is wider; not r = 0.93
   from 256 bits, 1.3 from 256, r > 1.15 at 64 bits, 1.2 to 1.7 times);
   s = 3000 to 10^4 for r = 1.05 to 1.15 to 384 bits (s = 3000.25, r =
   1.1: 0.4 to 0.7 at 192 to 384 bits); below, the other methods
   (s = 300.25 and 1000.25: U up to 9 times slower outside the window) */
static int
gamma_u_real_window(double s, double r, slong prec)
{
    if (s < 1000.0 || s >= 1e15)
        return 0;
    if (prec <= 160 && r >= 0.95 && r <= 1.15)
        return 1;
    if (s >= 10000.0 && prec <= 384)
        return r >= ((prec <= 192) ? 0.93 : 0.95)
            && r <= ((prec < 96) ? 1.15 : (prec <= 192) ? 1.3 : 1.25);
    if (s >= 3000.0 && prec <= 384)
        return r >= 1.05 && r <= 1.15;
    return 0;
}

/* Whether the terminating expansion of Gamma(n, x), x > 0, costs less
   than the series at 0 or the expansion cut short: the series (for x <
   n) and the truncated expansion (for x > n) converge by |log2(x/n)| bits
   per term, so that n terms pay for n |log2(x/n)| <= prec; up to 64
   terms always (the cost of the exponential), and at most 2 prec terms
   near the transition x ~ n, where the other methods cost at least as
   much as that many terms (Gamma(7, z) at z = 1 (1 + pi 2^-10), against
   the series at 0 and the bit-burst steps: 0.023 against 0.22 ms at 4096
   bits, 0.66 against 7.2 ms at 32768, 5.2 against 82 ms at 131072, 0.066
   against 5.7 s at 10^6 bits, about the cost of the exponential) */
static int
gamma_int_sum_pays(double n, double x, slong prec)
{
    if (!(n >= 1.0 && n <= 1e6 && x > 0.0 && x < 1e300))
        return 0;
    if (n <= 64.0)
        return 1;
    return n <= 2.0 * (double) prec && n * fabs(log2(x / n)) <= (double) prec;
}

/* Gamma(n, x) (upper) or gamma(n, x) = Gamma(n) - Gamma(n, x) (lower,
   for x >= n, where Q(n, x) <= 1/2 loses at most a bit) for an integer
   n >= 1 and exact x > 0: Q(n, x) = e^(-x) sum_{k<n} x^k / k! */
static void
gamma_int_sum(arb_t res, ulong n, const arb_t x, int upper, slong prec)
{
    fmpq_t b;
    arb_t S, t;
    slong wp = prec + 6 + FLINT_BIT_COUNT(n);

    /* (e^-x to relative accuracy needs the bits of the exponent of x) */
    wp += FLINT_MIN(FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(x)), 0), 4 * prec + 64);

    fmpq_init(b);
    arb_init(S);
    arb_init(t);

    if (upper && (n <= 12 || (prec <= 128 && n <= 40)))
    {
        /* (by Horner's rule with the integers (n - 1)! / k!, n - 1 full
           multiplications, which costs less than the setup of the
           rectangular splitting for short sums: Gamma(7, z) 0.6 against
           1.4 us at 64 bits; but Gamma(60, 30) at 4096 bits 78 against 35
           us) */
        fmpz_t c;
        ulong k;

        fmpz_init(c);
        fmpz_one(c);
        arb_one(S);
        for (k = n - 1; k >= 1; k--)
        {
            /* S <- S z + (n - 1)! / (k - 1)! */
            fmpz_mul_ui(c, c, k);
            arb_mul(S, S, x, wp);
            arb_add_fmpz(S, S, c, wp);
        }
        fmpz_clear(c);
        arb_neg(t, x);
        arb_exp(t, t, wp);
        arb_mul(res, S, t, prec);
    }
    else
    {
        fmpq_one(b);
        arb_hypgeom_sum_fmpq_arb_rs(S, NULL, 0, b, 1, x, 0, n, wp);
        arb_neg(t, x);
        arb_exp(t, t, wp);
        arb_mul(S, S, t, wp);
        if (!upper)
        {
            arb_sub_ui(S, S, 1, wp);
            arb_neg(S, S);
        }
        arb_fac_ui(t, n - 1, wp);
        arb_mul(res, S, t, prec);
    }

    fmpq_clear(b);
    arb_clear(S);
    arb_clear(t);
}

/* the kernels for exact data ahead of the estimates (U on the real line, the bit-burst kernels) */
static int
gamma_core_u_kernels(gamma_state * S)
{
    /* An integer s = n >= 1 and exact real z > 0 (E_n, the gamma
       distribution of integer shape): the expansion at infinity
       terminates, Gamma(n, z) = (n - 1)! e^(-z) sum_{k<n} z^k / k!,
       with positive terms, so that nothing cancels; the sum costs n
       terms and the exponential. */
    if (!S->inexact && acb_is_real(S->s) && acb_is_real(S->z) && acb_is_int(S->s)
        && arb_is_positive(acb_realref(S->s)) && arb_is_positive(acb_realref(S->z)) && S->goal >= S->prec
        && gamma_int_sum_pays(S->num, S->zn, S->prec)
        && (S->upper || S->zn >= S->num))
    {
        arb_t u;
        arb_init(u);
        gamma_int_sum(u, (ulong) S->num, acb_realref(S->z), S->upper, S->prec + 10);
        if (arb_is_finite(u) && arb_rel_accuracy_bits(u) >= S->accept)
        {
            arb_set_round(acb_realref(S->res), u, S->prec);
            arb_zero(acb_imagref(S->res));
            arb_clear(u);
            return GAMMA_RETURN;
        }
        arb_clear(u);
    }

    /* Real s of few bits, -8 <= s <= 64, exact real z > 0 below 4096 bits,
       where the expansion at infinity does not converge: Legendre's
       continued fraction (gamma_upper_cf_fmpq.c, by the forward
       recurrence), whose N steps give about 4 sqrt(N z) bits, up to f prec
       steps.  For a nonpositive integer s, whose series (the limit, with
       2F2) cancels by about 2.9 z bits, f = min(1, 512 / prec), against
       the bit-burst algorithm from 1024 bits (against the other methods
       at z = c (1 + pi 2^-10), s = 0, -2: at 64 bits 0.17 to 0.38 for c =
       20 to 40, at 128 bits 0.22 to 0.45 for c = 20 to 100, at 256 bits
       0.35 to 0.68 for c = 30 to 100, at 512 bits 0.44 to 0.81 for c = 60
       to 200, at 1024 bits 0.65 to 0.77 for c = 200, 400 (N ~ 0.2 to 0.4
       prec) but 1.33 for c = 100 (N ~ 0.85 prec), at 2048 bits 1.2 to 2
       for N ~ 0.4 to 0.8 prec); otherwise f = 0.65 (64 / prec)^0.28, the
       series costing less (s = 1/3, -3/2, 15/2: 0.24 to 0.6 for N ~ 0.5
       prec at 64 bits, 0.5 to 0.65 at 128 bits, 0.94 for 0.77 prec; at
       256 bits 0.39 to 0.75 for 0.4 to 0.5 prec, at 512 bits 0.42 for
       0.29 prec, 1.0 for 0.53 prec, at 1024 bits 1.41 for 0.85 prec); not
       below s = -8 (s = -21/2 at 512 to 2048 bits 1.2 to 1.6) */
    if (S->upper && S->qexact && S->prec <= 4096 && acb_is_real(S->s) && acb_is_real(S->z)
        && arb_is_positive(acb_realref(S->z)) && S->num <= 64.0 && gamma_s_bits(S) <= 64
        && S->goal >= S->prec && S->zn < 1e15)
    {
        double sre = arf_get_d(arb_midref(acb_realref(S->s)), ARF_RND_NEAR);
        int sing = acb_is_int(S->s) && sre <= 0.0;
        double f = sing ? fmin(1.0, 512.0 / (double) S->prec) : 0.65 * pow(64.0 / (double) S->prec, 0.28);
        slong N;

        /* (not where the expansion at infinity converges well: its terms
           are smallest at k ~ z, about e^-z for small s, where near the
           end of its range the fraction still costs less (s = 0, 1/3 at
           128 bits, z = 100: 0.23, 0.36; but s = 0 at 64 bits, z = 60: 1.2);
           for s >= 2 where it converges at all (s = 15/2 at 64 bits, z =
           100: 1.6)) */
        if (sre >= -8.0 && 1.4426950408889634 * S->zn < 1.15 * ((double) S->prec + 8.0))
            N = _acb_hypgeom_gamma_upper_cf_steps(S->zn, S->prec + 10);
        else
            N = 0;

        if (N > 0 && (double) N <= f * (double) S->prec
            && (sre < 2.0 || !isfinite(asymp_terms(sre, 0.0, S->zn, S->prec + 8, 0.0))))
        {
            fmpq_t a;
            arb_t u;
            int ok;

            fmpq_init(a);
            arb_init(u);
            gamma_s_fmpq(a, S);
            ok = _acb_hypgeom_gamma_upper_cf_fmpq_forward(u, a, acb_realref(S->z), S->prec + 10)
                && arb_rel_accuracy_bits(u) >= S->accept;
            if (ok)
            {
                arb_set_round(acb_realref(S->res), u, S->prec);
                arb_zero(acb_imagref(S->res));
            }
            fmpq_clear(a);
            arb_clear(u);
            if (ok)
                return GAMMA_RETURN;
        }
    }

    /* Real s >= 1000 and exact real z > 0 near the transition (see
       gamma_u_real_window): Gamma(s, z) = e^(-z) U(1 - s, 1 - s, z)
       by the integral on the real line (arb_hypgeom_u_integration, the
       real exp-log engine), which costs less there than the integration
       along the steepest-descent contour in complex arithmetic and the
       other methods (review of 31 Dec): s = 30000.25, z = s + pi/1000 at
       128 bits 9.6 times faster, s = 1000.25 ... 10^6, z/s = 0.97 ... 1.1
       at 53 and 128 bits 1.3 to 4 times; from 256 bits mostly slower. */
    if (S->upper && !S->inexact && S->prec <= 384 && acb_is_real(S->s) && acb_is_real(S->z)
        && arb_is_positive(acb_realref(S->z)) && S->goal >= S->prec)
    {
        double sd = arf_get_d(arb_midref(acb_realref(S->s)), ARF_RND_NEAR);

        if (gamma_u_real_window(sd, S->zn / sd, S->prec))
        {
            arb_t a, u, e;
            slong uwp = S->prec + 10;

            arb_init(a); arb_init(u); arb_init(e);
            arb_sub_ui(a, acb_realref(S->s), 1, uwp);
            arb_neg(a, a);
            arb_hypgeom_u_integration(u, a, a, acb_realref(S->z), uwp);
            arb_neg(e, acb_realref(S->z));
            arb_exp(e, e, uwp);
            arb_mul(u, u, e, uwp);
            if (arb_is_finite(u) && arb_rel_accuracy_bits(u) >= S->accept)
            {
                arb_set_round(acb_realref(S->res), u, S->prec);
                arb_zero(acb_imagref(S->res));
                arb_clear(a); arb_clear(u); arb_clear(e);
                return GAMMA_RETURN;
            }
            arb_clear(a); arb_clear(u); arb_clear(e);
        }
    }

    /* Real rational 0 < s <= 256 (exact or the rational of the context),
       exact real z > 0 up to min(0.6 prec, 8 sqrt(prec)): the series with
       the rational parameter (_arb_hypgeom_gamma_rational_series), as for
       the rational functions of arb_hypgeom, from 512 bits (s = 1/4 to
       200.5, z = 0.7 to 420: 0.87 of the time at 512 bits, 0.84 at 1024,
       0.82 at 4096 and 16384, 0.37 to 0.6 near z ~ 140 and from 16384 bits
       z ~ 40; at 64 bits 1.3, at 256 1.0, and below 1024 bits 1.05 to 1.3
       for s >= 64, z < 0.3 s) */
    if (S->qexact && S->prec >= 512 && acb_is_real(S->s) && acb_is_real(S->z) && arb_is_positive(acb_realref(S->z))
        && S->num <= 256.0 && !(S->prec <= 1024 && S->num >= 64.0 && S->zn < 0.3 * S->num)
        && S->goal >= S->prec && gamma_s_bits(S) <= 64)
    {
        fmpq_t a;
        int ok = 0;

        fmpq_init(a);
        gamma_s_fmpq(a, S);
        if (fmpz_sgn(fmpq_numref(a)) > 0 && _arb_hypgeom_gamma_rational_series_use(a, acb_realref(S->z), S->prec))
        {
            _arb_hypgeom_gamma_rational_series(acb_realref(S->res), a, acb_realref(S->z), S->upper, 0, S->prec);
            arb_zero(acb_imagref(S->res));
            ok = acb_is_finite(S->res) && acb_rel_accuracy_bits(S->res) >= S->accept;
        }
        fmpq_clear(a);
        if (ok)
            return GAMMA_RETURN;
    }

    /* Real rational s of few bits and exact real z > 0 of many bits:
       the bit-burst algorithm with the real kernels of arb_hypgeom
       (gamma_upper_bb_fmpq.c), from the |z| where it costs less than the
       series and the expansion at z itself (see there); for |s| > 256 only
       below the transition region, where the start at z_0 costs little
       (Gamma(10000.25, z) at 4096 bits, z ~ 0.9 s: 2.0 against 3.9 ms; z ~ s
       7.8 against 4.9 ms, z ~ 2 s 3.4 against 1.2 ms; but Gamma(100.25, z),
       z ~ 4 s, 1.05 against 1.7 ms); and at a nonpositive integer s also
       from 128 bits for |z| >= 20, as in the terms of approximate
       functional equations at decreasing precision (Gamma(-1, 47) at 128
       bits: 0.25 times the cost of the other methods then; the |z| from
       which it pays is _acb_hypgeom_gamma_upper_bb_fmpq_zmin_value).  Not where the
       expansion at z converges, which then costs less: Gamma(1/4, z) at
       256 bits, z = 300 pi and 1000 pi, 0.45 and 0.36 of the time; 0.53
       to 0.73 at 512 and 1024 bits for z = 1000 pi, 3000 pi, 0.55 to 0.86
       at 4096 bits; with 2 bits above what is accepted, as for the choice
       of the expansion below: Gamma(0, 30 pi) at 128 bits 1.84 -> 1.0
       times acb_hypgeom_gamma_upper_nointegration. */
    if (S->upper && S->qexact
        && (S->prec >= 256 || (S->prec >= 128 && S->zn >= 20.0 && acb_is_int(S->s) && arb_is_nonpositive(acb_realref(S->s))))
        && acb_is_real(S->s) && acb_is_real(S->z)
        && arb_is_positive(acb_realref(S->z)) && gamma_s_bits(S) <= ACB_HYPGEOM_GAMMA_BB_SBITS(S->prec) && acb_bits(S->z) > 128
        && S->zn >= _acb_hypgeom_gamma_upper_bb_fmpq_zmin_value(S->s, S->prec) && S->zn < 1e15 && S->num < 1e9
        && (S->num <= 256.0 || S->zn < 0.95 * S->num) && S->goal >= S->prec
        && !isfinite(asymp_terms(arf_get_d(arb_midref(acb_realref(S->s)), ARF_RND_NEAR), 0.0, S->zn, S->accept + 2, 0.0)))
    {
        fmpq_t a;
        acb_t u;
        int ok;

        fmpq_init(a);
        acb_init(u);
        gamma_s_fmpq(a, S);
        ok = _acb_hypgeom_gamma_upper_bb_fmpq(acb_realref(u), a, acb_realref(S->z), S->prec);
        if (ok)
            acb_set(S->res, u);
        fmpq_clear(a);
        acb_clear(u);
        if (ok)
            return GAMMA_RETURN;
    }

    /* Complex s of few bits (|s| <= 256), exact real z > 0 of many bits: the
       same pipeline with complex coefficients (gamma_upper_bb_cz.c),
       about 3 times the cost of the real one; measured against the series
       and the expansion at the working precision they need (s = (1 + 2i)/2,
       (1 + 20i)/2, (1 + 200i)/2, (13 + 20i)/4, z = pi c): at 8192 and 16384
       bits 0.41 to 0.82 for c = 1 to 1000; at 4096 bits 0.62 to 0.94 for c
       = 1 to 300, 1.03 to 1.5 for c = 1000 (the expansion at z); at 2048
       bits 0.72 to 0.99 for c = 100 and 300, 1.0 to 1.9 for c <= 30, 1.4 to
       2.1 for c = 1000; at 1024 bits 1.03 to 3.6 (against 0.78 to 0.83
       before the series of 0F1 type with complex parameters took
       pfq_sum_bgs).  For z of at most 128 bits, the start at z itself
       without steps: 0.23 to 0.52 at 4096 bits, 0.49 to 0.96 at 1024 bits
       (z = 3, 99/8, 30, 100, 1001/4, 300), 0.63 to 1.04 at 512 bits for z
       >= 10 (1.45 for z = 3), 0.48 to 1.16 at 256 bits, up to 4.8 at 128
       bits.  For 256 < |s| <= max(1024, prec / 2) from 4096 bits: s =
       1 + 600i, 1 + 1000i, 1/2 + 1000i, 500.5 + 500i, z = pi to 1000 pi,
       0.27 to 1.04 at 4096 bits, 0.27 to 0.78 at 8192 and 16384; s = 1 +
       5000i 0.66 to 0.97 at 8192, s = 1/2 + 10^4 i 0.74 to 0.78 at
       16384, but 1.25 to 1.56 at 4096. */
    if (S->upper && S->qexact && acb_is_real(S->z) && !arb_is_zero(acb_imagref(S->s))
        && arb_is_positive(acb_realref(S->z)) && gamma_s_bits(S) <= ACB_HYPGEOM_GAMMA_BB_CBITS(S->prec)
        && S->zn < 1e15 && S->goal >= S->prec
        && _acb_hypgeom_gamma_upper_bb_fmpqi_pays(S->num, S->zn, acb_bits(S->z), S->prec))
    {
        fmpqi_t a;
        acb_t u;
        int ok;

        fmpqi_init(a);
        acb_init(u);
        gamma_s_fmpqi(a, S);
        ok = _acb_hypgeom_gamma_upper_bb_fmpqi(u, a, acb_realref(S->z), S->prec);
        if (ok)
            acb_set(S->res, u);
        fmpqi_clear(a);
        acb_clear(u);
        if (ok)
            return GAMMA_RETURN;
    }

    /* Exact complex z of many bits, s of few bits: the same
       pipeline with a complex z (gamma_upper_bb_cz.c), for |z| >= 600 from
       4096 bits, where its Taylor steps cost less than the series and the
       expansion at z: s = 1/2, (1 + 20i)/2, (13 + 20i)/4, (1 + 200i)/2, z =
       pi c e^(i theta), theta = 0.3 to 1.3: c = 300 0.53 to 0.86 at 4096
       bits, 0.66 to 0.73 at 8192, 0.74 to 0.79 at 16384; c = 1000 0.56
       at 8192, 0.61 to 0.65 at 16384, c = 3000 0.27 at 16384; up to |z| ~
       prec / 1.44, where the expansion at z takes over: c = 600, 800 0.53
       to 0.66 at 4096 bits, c = 1500 0.56 at 8192, c = 2500 0.44 at
       16384; but c = 100 to 150 0.96 to 1.06, c <= 30 1.2 to 2.8.  Also
       for Re(z) <= 0 from |z| >= 300, where the series costs more: theta
       = 1.7 to 3, c = 100 0.70 to 0.74, c = 300 0.55 to 0.95 at 4096 bits,
       c = 1000 0.40 to 0.71 at 8192, c = 2500 0.25 to 0.5 at 16384; c = 30
       0.93 to 0.96.  Since the tighter choice of the expansion in the
       kernel (2565bc9b), also smaller |z| for the upper function (31 Dec;
       s = 1/4, (1 + 14i)/4, 3 - 2i, z = pi c e^(i theta), theta = 0.93,
       2.21, -0.28): complex s from |z| >= 20 at 4096 bits 0.6 to 1.07, from
       |z| >= 8 at 16384 bits 0.6 to 0.96; real s from 32768 bits (0.59 to
       0.78 at 65536 for c = 1 to 190, but 1.4 to 2.4 at 4096 and 16384
       for c <= 30).  For 256 < |s| <= max(1024, prec / 2), the upper
       function at a complex s, and at a real s for |z| >= max(2000, 2 |s|)
       (s = 500.25 + 100i, 2000.5 + 300i, z = pi c e^(i theta), c = 30 to
       1000, theta = 0.4 to 2.5, 4096 to 32768 bits: 0.21 to 0.9 against
       the other methods, twice 1.3; s = 300.25, 1000.25: 0.66 to 0.9 for c
       = 1000, but 1.15 to 3.2 below; the lower function likewise for |z|
       >= max(2000, 2 |s|), 0.37 to 0.91, but 1.2 to 1.6 for s = 300.25, c
       = 300) */
    /* (the lower function as Gamma(s) - Gamma(s, z) where these differ in
       size by 8 bits or more, each to the bits it needs, unless Gamma(s, z)
       is below Gamma(s) by more than prec / 4 bits (the other methods then
       cost less: gamma(1/2 + 10i, 1000 pi e^(0.5i)) at 8192 bits 6.7
       against 22 ms): s = 1/2, 1/2 + 10i, 13/4 + 10i, at z = 300 pi e^(i
       theta), 4096 bits, theta = 2 to 3: 6.1 to 25 -> 5.1 to 9.3 ms; z =
       1000 pi e^(i theta), 8192 bits, theta = 1.5 to 3: 26 to 133 -> 16 to
       30 ms) */
    if (S->qexact && !acb_is_real(S->z)
        && gamma_s_bits(S) <= ACB_HYPGEOM_GAMMA_BB_CBITS(S->prec) && S->prec >= 4096
        && (S->num <= 256.0 || (S->num <= FLINT_MAX(1024.0, 0.5 * S->prec)
            && ((S->upper && !acb_is_real(S->s)) || (S->zn >= 2000.0 && S->zn >= 2.0 * S->num))))
        && (S->zn >= (arb_is_positive(acb_realref(S->z)) ? 600.0 : 300.0)
            || (S->upper && S->zn >= (S->prec >= 16384 ? 8.0 : 20.0) && (S->prec >= 32768 || !acb_is_real(S->s))))
        && S->zn < 0.69 * S->prec && S->goal >= S->prec
        && !(acb_is_int(S->s) && arb_is_nonpositive(acb_realref(S->s)))
        && (S->upper || (S->zn >= 2.0 * S->num + 8.0 && fabs(_lower_by_upper_dl(S->s, S->zn, S->z)) >= 8.0
            && _lower_by_upper_dl(S->s, S->zn, S->z) < 0.25 * S->prec)))
    {
        fmpqi_t a;
        acb_t u;
        int ok;

        fmpqi_init(a);
        acb_init(u);
        gamma_s_fmpqi(a, S);
        if (S->upper)
        {
            ok = _acb_hypgeom_gamma_upper_bb_cz(u, a, S->z, S->prec);
            if (ok)
                acb_set(S->res, u);
        }
        else
        {
            /* gamma = Gamma(s) - Gamma(s, z), |Gamma(s)| ~ 2^dl |Gamma(s, z)| */
            double dl = _lower_by_upper_dl(S->s, S->zn, S->z);
            slong pu = S->prec + 10 - (slong) FLINT_MAX(0.0, dl) + 4;
            slong pg = S->prec + 10 + (slong) FLINT_MIN(0.0, dl) + 4;
            acb_t g;

            acb_init(g);
            ok = _acb_hypgeom_gamma_upper_bb_cz(u, a, S->z, FLINT_MAX(pu, 64));
            if (ok)
            {
                acb_hypgeom_gamma_fmpqi(g, a, FLINT_MAX(pg, 64));
                acb_sub(g, g, u, S->prec + 10);
                ok = acb_is_finite(g) && acb_rel_accuracy_bits(g) >= S->prec - 2;
                if (ok)
                    acb_set_round(S->res, g, S->prec);
            }
            acb_clear(g);
        }
        fmpqi_clear(a);
        acb_clear(u);
        if (ok)
            return GAMMA_RETURN;
    }

    /* the lower function in the same way (gamma_upper_bb_fmpq.c: from
       Gamma(s) - Gamma(s, z) beyond the transition, else from gamma(s, z_0)
       by the Taylor steps of the upper function), from the same |z| and
       for |s| <= 256: gamma(1/4, z) at 4096 bits, z ~ 31, 314: 1.0 and 0.64
       times the cost of the other methods, at 16384 bits z ~ 3, 31, 314,
       3140: 1.17, 0.93, 0.58, 0.22, at 65536 bits z ~ 3, 31: 0.86, 0.62;
       but below the |z| of the upper function 1.3 to 2.5) */
    if (!S->upper && S->qexact && S->prec >= 256 && acb_is_real(S->s) && acb_is_real(S->z)
        && arb_is_positive(acb_realref(S->z)) && gamma_s_bits(S) <= ACB_HYPGEOM_GAMMA_BB_SBITS(S->prec) && acb_bits(S->z) > 128
        && S->zn >= _acb_hypgeom_gamma_upper_bb_fmpq_zmin_value(S->s, S->prec) && S->zn < 1e15 && S->num <= 256.0
        && !(acb_is_int(S->s) && arb_is_nonpositive(acb_realref(S->s))) && S->goal >= S->prec)
    {
        fmpq_t a;
        acb_t u;
        int ok;

        fmpq_init(a);
        acb_init(u);
        gamma_s_fmpq(a, S);
        ok = _acb_hypgeom_gamma_lower_bb_fmpq(acb_realref(u), a, acb_realref(S->z), S->prec);
        if (ok)
            acb_set(S->res, u);
        fmpq_clear(a);
        acb_clear(u);
        if (ok)
            return GAMMA_RETURN;
    }

    return GAMMA_CONTINUE;
}

/* nothing attainable; the easiest cases, before any estimates */
static int
gamma_core_u_easy(gamma_state * S)
{
    /* nothing is attainable: direct interval propagation is as good as
       anything, quickly */
    if (S->goal <= 0 || S->target < 4)
    {
        /* (unless the function is monotone: the corners of the box) */
        int ds, dx;

        if (!(S->inexact && monotone_dirs(&ds, &dx, S->s, S->z, S->upper, 0)
                && monotone_route(S->res, S->s, S->z, S->upper, 0, ds, dx, FLINT_MIN(S->prec, 64), FLINT_MIN(S->prec, 64))))
            method_nointegration(S->res, S->s, S->z, S->upper, 0, S->prec);
        return GAMMA_RETURN;
    }

    /* The easiest cases, before any estimates (which cost a
       microsecond, as much as these functions at low precision): the
       first attempt as it would be made below.  If the result is not
       accurate, everything follows as usual, with this result for the
       first attempt.

       A small |z|: a few terms of a series.

       The upper function with |z| >= 4 (|s| + prec): the terms of its
       expansion decrease by a factor of four or more each, down to
       the precision. */
    {
        slong p = S->prec + 10 + FLINT_MIN(S->prec / 40, 15);

        /* (not for the candidates of the bit-burst algorithm below, at
           high precision, where the series and the expansion for z of
           many bits cost more unless very close to 0 and infinity: at
           10^6 bits, Gamma(10.25, z) for z ~ 10^-3 and 10^7) */
        if (S->upper && !S->inexact && S->prec >= GAMMA_BB_PREC && acb_bits(S->s) <= S->prec / 256
            && acb_bits(S->z) >= 256)
            ;
        else if (S->zn <= 0.0625)
        {
            if (S->inexact)
                method_nointegration(S->res, S->s, S->z, S->upper, 0, FLINT_MIN(S->prec, S->goal) + 30);
            else
                method_series(S->res, S->s, S->z, S->upper, p, S->ctx);
            S->easy = 1;
        }
        else if (S->upper && !S->inexact && S->zn >= 4.0 * (S->num + (double) S->prec + 30.0))
        {
            method_asymp(S->res, S->s, S->z, S->upper, p, 0, S->ctx);
            S->easy = 2;
        }

        if (S->easy && acb_is_finite(S->res)
            && acb_rel_accuracy_bits(S->res) >= ((S->inexact && S->sexact) ? S->target - 2 : S->accept - (S->lazy ? LAZY_SLACK : 0)))
        {
            acb_set_round(S->res, S->res, S->prec);
            return GAMMA_RETURN;
        }
    }

    /* Real rational s of few bits, exact real z > 0 of few bits: the
       expansion at infinity, the continued fraction or the series at 0 at z
       itself, by binary splitting with the real kernels of arb_hypgeom
       (gamma_upper_bb_fmpq.c): at 4096 bits, Gamma(1/2, z) for z = 50, 300,
       1229, 4096 in 0.11, 0.23, 0.45, 0.11 ms against 0.29, 0.53, 1.3,
       0.28 ms; for |s| > 64 below the transition region (Gamma(10000.25, z)
       at 4096 bits, z ~ 0.3 s, 0.04 against 0.85 ms, but Gamma(100.25, 127)
       0.49 against 0.39 ms); from 128 bits as above */
    if (S->upper && S->qexact
        && (S->prec >= 256 || (S->prec >= 128 && S->zn >= 20.0 && acb_is_int(S->s) && arb_is_nonpositive(acb_realref(S->s))))
        && acb_is_real(S->s) && acb_is_real(S->z)
        && arb_is_positive(acb_realref(S->z)) && gamma_s_bits(S) <= ACB_HYPGEOM_GAMMA_BB_SBITS(S->prec) && acb_bits(S->z) <= 128
        && S->zn < 1e15 && S->num < 1e9 && (S->num <= 64.0 || S->zn < 0.95 * S->num) && S->goal >= S->prec)
    {
        fmpq_t a;
        acb_t u;
        int ok;

        fmpq_init(a);
        acb_init(u);
        gamma_s_fmpq(a, S);
        ok = _acb_hypgeom_gamma_upper_bb_fmpq(acb_realref(u), a, acb_realref(S->z), S->prec);
        if (ok)
            acb_set(S->res, u);
        fmpq_clear(a);
        acb_clear(u);
        if (ok)
            return GAMMA_RETURN;
    }

    return GAMMA_CONTINUE;
}

/* the estimates of the methods and the routes they choose ahead of the main loop */
static int
gamma_core_u_plan(gamma_state * S)
{
    /* with s near the negative real axis and large, the terms of the
       convergent series do not decrease before the Pochhammer symbol
       has passed the negative integers (the other parameter regions
       are handled by the method selection in the series code) */
    {
        double nterms = 0.0;

        S->sim = arf_get_d(arb_midref(acb_imagref(S->s)), ARF_RND_NEAR);
        S->sre = arf_get_d(arb_midref(acb_realref(S->s)), ARF_RND_NEAR);
        /* (Im(s) for the cost of the series where it is lower_series:
           the classical series of the upper function for Re(s) < 1 has
           the terms of its own) */
        S->ssim = (!S->upper || upper_by_lower_series(S->s)) ? S->sim : 0.0;

        if (S->sre < 0.0 && fabs(S->sim) < -S->sre)
            nterms = -S->sre;

        S->series_plausible = (nterms <= 10.0 * (16.0 * (double) S->goal + 480.0));
    }

    /* The integration (planned in double precision) goes first when it
       is expected to be cheaper than the asymptotic expansion, where
       that converges (|z| well beyond |s|), or the series at the
       precision raised by its cancellation of ~1.45 (|z| - |Re z|)
       bits. */
    S->int_ok = arf_cmpabs_2exp_si(arb_midref(acb_realref(S->z)), 860) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(S->z)), 860) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(S->s)), 860) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(S->s)), 860) < 0
        && S->zn > 1e-270 && !acb_contains_zero(S->z);
    S->c_int = integration_cost(S->num, S->zn, acb_is_real(S->s) && acb_is_real(S->z), S->upper, (S->acc_in < S->prec - 30) ? S->acc_in + 30 : S->prec,
        fabs(atan2(arf_get_d(arb_midref(acb_imagref(S->z)), ARF_RND_NEAR),
                   arf_get_d(arb_midref(acb_realref(S->z)), ARF_RND_NEAR))));

    S->sform = series_form(S->s, S->z, S->upper, S->num, S->zn, !S->inexact, S->prec);

    /* A positive integer s: the expansion of the upper function
       terminates, Gamma(s, z) = (s-1)! e^(-z) sum_{j<s} z^j / j!.  The
       terms of this partial sum of the exponential series are largest
       at j = min(s - 1, |z|), and the sum is of the size of e^z or of
       its last term, whichever is larger: for s well beyond |z| it
       loses about 1.45 (|z| - Re z) bits, and nothing for s <= |z|.
       Where the expansion does not converge, all the terms are summed,
       which the implementation does at a precision of more than s
       bits.  (Timings for s = 1000: 0.20 microseconds per term at 1100
       bits and 0.23 at 3333 bits for a short z; 0.42 and 1.7 for a
       complex z of full length.) */
    if (acb_is_exact(S->s) && acb_is_int(S->s) && S->sre >= 1.0 && S->sre <= 1e9)
    {
        double zre = arf_get_d(arb_midref(acb_realref(S->z)), ARF_RND_NEAR);

        S->nterm = S->sre;
        if (!isfinite(asymp_terms(S->sre, S->sim, S->zn, S->goal + 8, 0.0)))
        {
            /* (none for s - 1 <= |z|, where the largest term is the last
               one: computed as the difference of two equal expressions,
               it can be a rounding error on x87, where one of them may
               be kept with extended precision) */
            if (S->zn > 1e-300 && S->sre - 1.0 > S->zn)
            {
                double lzn = log(S->zn);

                S->aloss = 1.45 * fmax(S->zn * lzn - lgamma(S->zn + 1.0)
                    - fmax(zre, (S->sre - 1.0) * lzn - lgamma(S->sre)), 0.0);
            }

            S->amin = (slong) S->sre + 2;

            /* (the measured cost of the terms for s <= |z| + 1, where
               they do not grow; the general estimate otherwise) */
            if (S->sre - 1.0 <= S->zn)
                S->afac = (acb_bits(S->z) <= 128) ? 0.03 : acb_is_real(S->z) ? 0.6 : 1.0;
        }
    }

/* the cost of the expansion at w bits, and its precision */
#define ACOST(w) ((S->afac > 0.0) \
    ? 4.0 + S->nterm * (0.19 + (0.1 + 0.0004 * (double) FLINT_MAX((w), S->amin)) * S->afac) \
    : asymp_cost(S->sre, S->sim, S->zn, FLINT_MAX((w), S->amin), S->nterm))
#define AWP(w) FLINT_MAX((w), S->amin)
/* (the cost of the expansion at w bits for the result: for the lower
   function as Gamma(s) - Gamma(s, z), Gamma(s, z) with lsm bits less) */
#define ACOSTR(w) ACOST(FLINT_MAX((w) - S->lsm, 16))

    /* (with 8 guard bits, or for the upper function, where the
       expansion stops short of them, with 2 bits above what is accepted:
       Gamma(-1/2 + 30i, 30 pi) at 64 bits, where it converges to 70
       bits, and Gamma(1/4, 30 pi) at 128 bits, 132 bits; the series took
       6.8 and 3.3 times as long) */
    S->awpl = S->goal + 8;
    S->aterms = asymp_terms(S->sre, S->sim, S->zn, S->awpl, S->nterm);
    if (S->upper && !isfinite(S->aterms))
    {
        double t2 = asymp_terms(S->sre, S->sim, S->zn, S->accept + 2, S->nterm);

        if (isfinite(t2))
        {
            S->awpl = S->accept + 2;
            S->aterms = t2;
        }
    }
    S->aterms_wp = S->awpl;
    S->asymp_ok = isfinite(S->aterms) && (S->upper || S->aloss == 0.0);

    /* The lower function from the expansion, as Gamma(s) - Gamma(s,z):
       where Gamma(s,z) is small compared to Gamma(s), by lsmall bits,
       that many fewer bits of it are needed (and the expansion need not
       converge to more). */
    if (!S->upper)
    {
        double zre = arf_get_d(arb_midref(acb_realref(S->z)), ARF_RND_NEAR);

        if (S->zn > S->sre && zre > 0.0 && S->sre < 1e15 && S->zn < 1e15)
        {
            /* (with 1 / log 2, not 1.45, and a margin: the bits by which
               Gamma(s, z) is computed with less are not to be
               overestimated, and 1.45 was 360 bits too many for
               Gamma(10.25, 50000), where the result fell short and the
               integration took over the quadrature at 10^5 bits) */
            double lsmall = 1.4426950408889634 * (lgamma(fmax(S->sre, 1.0)) - (S->sre - 1.0) * log(S->zn) + zre);

            /* (for complex s with log |Gamma(s)| and the phase of z^s:
               Gamma(1 + 200i) is e^-311, not 1, against Gamma(s, 100 pi)
               ~ e^-314, and at 256 bits the expansion was taken at 32 and
               93 bits, then the series at 615 bits where 450 suffice) */
            if (S->sim != 0.0)
                lsmall = 1.4426950408889634 * (_acb_hypgeom_d_lgamma_re(S->sre, S->sim, 0)
                    - (S->sre - 1.0) * log(S->zn) + S->sim * atan2(arf_get_d(arb_midref(acb_imagref(S->z)), ARF_RND_NEAR), zre) + zre);
            lsmall = 0.999 * lsmall - 10.0;

            if (lsmall > 0.0)
            {
                S->awpl = S->goal + 8 - (slong) fmin(lsmall, 1e9);
                S->awpl = FLINT_MAX(S->awpl, 16);
                S->asymp_ok = S->asymp_ok || isfinite(asymp_terms(S->sre, S->sim, S->zn, S->awpl, S->nterm));
                /* (only for exact input: the bits are needed otherwise) */
                if (S->asymp_ok && !S->inexact)
                    S->lsm = (slong) fmin(lsmall, 1e9);
            }
        }
    }
    /* (For |z| below Re(s) the lower function is small compared to
       Gamma(s), by about Gamma(s + 1) e^z / z^s: the difference
       Gamma(s) - Gamma(s,z) cancels, and the series, whose terms
       decrease from the first one, is the method.) */
    if (!S->upper && S->asymp_ok && S->sre >= 1.0 && S->zn < S->sre && S->zn > 1e-300 && S->sre < 1e15)
    {
        double zre = arf_get_d(arb_midref(acb_realref(S->z)), ARF_RND_NEAR);

        if (1.45 * (lgamma(S->sre + 1.0) + zre - S->sre * log(S->zn)) > 4.0)
            S->asymp_ok = 0;
    }

    S->cancel = series_cancellation(S->upper, upper_by_lower_series(S->s), S->sre,
                arf_get_d(arb_midref(acb_imagref(S->s)), ARF_RND_NEAR), S->num, S->zn,
                arf_get_d(arb_midref(acb_realref(S->z)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(S->z)), ARF_RND_NEAR), S->goal);
    S->cancel = FLINT_MIN(S->cancel, 4.0 * (double) S->goal);
    /* the cheaper of the expansion, where it converges, and the series */
    S->c_first = 1.5 * series_cost(S->sre, S->ssim, S->zn, S->goal + 30 + (slong) S->cancel, S->sform);
    S->asymp_first = 0;
    if (S->asymp_ok)
    {
        double ca;

        /* (the number of terms found above, where it applies: the
           estimate costs as much as a fifth of the evaluation at 53
           bits) */
        if (S->afac == 0.0 && S->aloss == 0.0 && S->awpl == S->aterms_wp && S->amin <= S->awpl)
            ca = 4.0 + S->aterms * (0.15 + 0.0005 * (double) S->awpl);
        else
            ca = ACOST(S->awpl + (slong) S->aloss);
        if (ca <= S->c_first)
        {
            S->c_first = ca;
            S->asymp_first = 1;
        }
    }
    /* the saddle-point series of the integration (sd_series.c: exact s,
       with Log z close to the saddle Log s, the transition region z ~ s
       for large s), which costs much less than the quadrature there; with
       the complete piece through the saddle when the contour passes it.
       Its estimate takes some 25 us; it is skipped where the other
       methods cost less than the least it can cost (1.5 (2 * 40 + 100) +
       50 with sds_cost0 >= 40), and for |s| < SD_START_NUM_MIN */
    if (S->int_ok && acb_is_exact(S->s) && S->prec >= 128 && S->num >= SD_START_NUM_MIN && S->zn > 0.0
        && fmin(S->c_int, S->c_first) > SD_START_COST_MIN)
        S->c_int = fmin(S->c_int, sd_start_cost(S->s, S->z, S->num, S->zn,
            (S->acc_in < S->prec - 30) ? S->acc_in + 30 : S->prec));
    S->int_first = S->int_ok && (S->c_int < S->c_first);

    /* The expansion at the end point z (Watson's lemma, in
       gamma_incomplete_endpoint.c), for exact input with a start many
       saddle widths from the saddle s - 1: |z - s|^2 >> prec |s|.  Its
       few terms cost little; the bound for the rest of the contour (a
       plan from the end of the expanded segment, and Gamma(s) when that
       runs into the valley at 0) costs about 0.1-1 ms.  (s ~ z ~ 2^300
       complex at 1024 bits: 40 ms by the quadrature or the 2F0
       expansion, 1 ms by this.) */
    if (!S->inexact && S->num >= 64.0)
    {
        double tw, wsi, wzr, wzi, lb, cbb;
        slong nw;

        wsi = arf_get_d(arb_midref(acb_imagref(S->s)), ARF_RND_NEAR);
        wzr = arf_get_d(arb_midref(acb_realref(S->z)), ARF_RND_NEAR);
        wzi = arf_get_d(arb_midref(acb_imagref(S->z)), ARF_RND_NEAR);
        nw = _acb_hypgeom_gamma_endpoint_terms(&tw, S->sre, wsi, wzr, wzi, S->prec + 10);

        /* (the bounds cost about 0.6 ms for |s| ~ 2^300, growing like
           the square of the bits of s) */
        lb = log2(S->num) / 300.0;

        /* (by binary splitting for short data: the terms grow by about
           4 h + 2 log2 n bits) */
        {
            slong h = FLINT_MAX(acb_bits(S->s), acb_bits(S->z));
            tw = nw * (1.0 + S->prec / 500.0);
            if (nw >= 64 && h <= S->prec / 32)
                tw = fmin(tw, nw * (1.0 + (4.0 * h + 40.0) * log2(nw) / 500.0));
        }

        /* (against the bit-burst algorithm below where it applies: the
           expansion costs N full multiplications for z of full length,
           Gamma(1.5 10^9, 0.97 s) at 10^5 bits 9.5 s) */
        cbb = INFINITY;
        if (S->prec >= GAMMA_BB_PREC && acb_bits(S->s) <= S->prec / 256 && acb_bits(S->z) >= 256
            && (S->upper || (S->zn <= 1.25 * S->num && S->sre >= 1.0)))
            cbb = (S->upper ? 1.0 : 2.0) * GAMMA_BB_COST(S->prec);

        if (nw > 0 && 300.0 + tw + 600.0 * lb * lb
                < fmin(fmin(S->c_first, S->int_ok ? S->c_int : INFINITY), cbb))
        {
            acb_init(S->t);
            if (_acb_hypgeom_gamma_incomplete_endpoint_ctx(S->t, S->s, S->z, S->upper, S->prec + 10, S->ctx)
                && acb_rel_accuracy_bits(S->t) >= S->accept)
            {
                acb_set_round(S->res, S->t, S->prec);
                acb_clear(S->t);
                return GAMMA_RETURN;
            }
            acb_clear(S->t);
        }
    }

    /* High precision, exact z of many bits, s of few bits: the
       bit-burst algorithm from a point of few bits close to z, where
       it is expected to be cheaper than the other methods.  (Its cost
       is nearly independent of s and z, see GAMMA_BB_COST.)  Only for
       |s| >= GAMMA_BB_NUM_MIN: for smaller |s| the specialized kernels
       (gamma_core_u_kernels) and the other methods cost less (at 65536
       bits, s = 1/2, 1/4 + i, 300.5 + 200i, 1000.25, z = c e^i, c = 3 to
       1000: 0.17 to 1.0 of the time without it, none slower; 0.47 to 1.0
       at 2 10^5 bits; s = 3000.25 + 500i, z = 4500, gamma at 10^5 bits
       1.1 against 0.51 s), while from |s| ~ 10^4 it gains (s = 10000.25
       and 10^5 + 1/4 near the transition at 10^5 bits: 0.46 -> 0.25 s,
       1.43 -> 0.62 s) */
    if (S->upper && S->prec >= GAMMA_BB_PREC && !S->inexact && acb_is_exact(S->s) && S->num >= GAMMA_BB_NUM_MIN
        && acb_bits(S->s) <= S->prec / 256 && acb_bits(S->z) >= 256
        && GAMMA_BB_COST(S->prec) < fmin(S->asymp_first ? GAMMA_BB_ASYMP * S->c_first : S->c_first,
                                      S->int_ok ? S->c_int : INFINITY)
        && _acb_hypgeom_gamma_upper_bb(S->res, S->s, S->z, S->prec))
        return GAMMA_RETURN;
    /* The lower function likewise as Gamma(s) - Gamma(s, z), where
       Gamma(s, z) is small against Gamma(s) by lsmall >= 0 bits (|z| >
       Re s, Re z > 0) and needs that many fewer: gamma(10.25, 10^4 (1 +
       pi 2^-10)) at 10^5 bits, 0.72 s by the series, 0.3 s this way. */
    if (!S->upper && S->prec >= GAMMA_BB_PREC && !S->inexact && acb_is_exact(S->s) && S->num >= GAMMA_BB_NUM_MIN
        && acb_bits(S->s) <= S->prec / 256 && acb_bits(S->z) >= 256
        && S->zn > S->sre + 1.0 && S->sre >= 1.0 && S->sre < 1e15 && S->zn < 1e15
        && arf_sgn(arb_midref(acb_realref(S->z))) > 0)
    {
        double zre = arf_get_d(arb_midref(acb_realref(S->z)), ARF_RND_NEAR);
        double ls = 1.4426950408889634 * (lgamma(S->sre) - (S->sre - 1.0) * log(S->zn) + zre);
        slong bp;

        ls = 0.999 * ls - 10.0;
        bp = S->prec - (slong) fmax(ls, 0.0) + 20;
        if (bp >= GAMMA_BB_PREC / 2 && GAMMA_BB_COST(bp)
                < fmin(S->asymp_first ? GAMMA_BB_ASYMP * S->c_first : S->c_first, S->int_ok ? S->c_int : INFINITY))
        {
            acb_t g;
            acb_init(g);
            acb_init(S->t);
            if (_acb_hypgeom_gamma_upper_bb(S->t, S->s, S->z, bp))
            {
                _acb_hypgeom_gamma_of_s(g, S->s, S->prec + 10, S->ctx);
                acb_sub(g, g, S->t, S->prec + 10);
                if (acb_rel_accuracy_bits(g) >= S->accept)
                {
                    acb_set_round(S->res, g, S->prec);
                    acb_clear(g);
                    acb_clear(S->t);
                    return GAMMA_RETURN;
                }
            }
            acb_clear(g);
            acb_clear(S->t);
        }
    }
    /* The lower function for |z| up to 1.25 |s| directly, by the steps
       from gamma(s, z_0) (it solves the same equation as Gamma(s, z)):
       gamma(s, z) at s ~ 1.44 10^6, z ~ 0.81 s of full precision, 10^5
       bits, 2.1 -> 0.35 s.  With a margin of 2 against the series, whose
       estimate is high where its terms decrease fast (z ~ 2^-12 s complex
       at 10^5 bits 0.35 s, 1.0 s this way). */
    if (!S->upper && S->prec >= GAMMA_BB_PREC && !S->inexact && acb_is_exact(S->s) && S->num >= GAMMA_BB_NUM_MIN
        && acb_bits(S->s) <= S->prec / 256 && acb_bits(S->z) >= 256
        && S->zn <= 1.25 * S->num && S->sre >= 1.0
        && 2.0 * GAMMA_BB_COST(S->prec) < fmin(S->asymp_first ? GAMMA_BB_ASYMP * S->c_first : S->c_first,
                                      S->int_ok ? S->c_int : INFINITY))
    {
        acb_init(S->t);
        if (_acb_hypgeom_gamma_lower_bb(S->t, S->s, S->z, S->prec + 10)
            && acb_rel_accuracy_bits(S->t) >= S->accept)
        {
            acb_set_round(S->res, S->t, S->prec);
            acb_clear(S->t);
            return GAMMA_RETURN;
        }
        acb_clear(S->t);
    }
    /* (elementary closed forms) */
    if (acb_is_exact(S->s) && acb_is_int(S->s)
        && arf_cmp_si(arb_midref(acb_realref(S->s)), 1) >= 0
        && arf_cmp_si(arb_midref(acb_realref(S->s)), 3) <= 0)
        S->int_first = 0;

    return GAMMA_CONTINUE;
}

/* the main loop: the cheapest method first, the others as the precision rises */
static int
gamma_core_u_ladder(gamma_state * S)
{
    /* the algorithms in order of cheapness, with doubling working
       precision: the series route absorbs any cancellation given
       enough extra precision, and the asymptotic expansion is
       self-limiting.  With inexact input, the goal may be below prec;
       the series can still lose up to ~1.44 |z| bits to cancellation
       (which is only recovered by increasing the working precision for
       exact input) */
    S->wp = S->goal;
    if (S->goal < S->prec)
        S->wp = FLINT_MIN(S->prec, S->goal + (slong) FLINT_MIN((double) S->goal, 1.45 * S->zn));
    else if (!S->asymp_first)
        S->wp = S->goal + (slong) S->cancel;

    for (S->wp = S->wp + 30, S->round = 0; S->wp <= 16 * S->goal + 480;
            S->wp = S->wp_next, S->round++)
    {
        int m, series_first, series_done = 0, asymp_done = 0;
        slong iter_start_acc = S->best_acc, awp, swp;

        S->need_wp = WORD_MAX;
        gamma_s_prepare(S, FLINT_MAX(S->wp + (slong) S->aloss, S->wp + (slong) S->cancel) + S->prec / 16 + 40);

        /* the cheaper of the series and the expansion comes first; the
           expansion with guard bits for its cancellation, and the
           series with those for its own (which the working precision
           includes if the series is the first choice) */
        series_first = !S->asymp_first;
        awp = AWP(S->wp + (slong) S->aloss);
        swp = S->wp;
        if (!S->inexact && S->asymp_first && S->goal >= S->prec)
            swp += (slong) S->cancel;

        /* First, unless the integration is expected to be cheaper, the
           series-and-asymptotics implementation, which is tuned for
           the easy cases. */
        if (S->round == 0 && (!S->int_first || S->easy))
        {
            /* (with an inexact z, the cancellation of the series
               inflates the radius regardless of the precision) */
            /* (as for an inexact z with exact s, also for a narrow ball
               s with exact z, Re z > 0, which goes to the midpoint below
               where the series cancels: on the ball s it falls short and
               it cannot take the bit-burst kernels; Gamma(1/4 +- 2^-258,
               30 pi) at 256 bits 7.4 times the exact s, Gamma(1/4 +-
               2^-66, pi) at 64 bits 5.1 -> 2.5) */
            int narrow_s = S->inexact && !S->sexact && acb_is_exact(S->z)
                && S->acc_in >= S->prec - 64 && arb_is_positive(acb_realref(S->z));

            if (S->easy || !(S->inexact && (S->sexact || narrow_s) && S->cancel >= 4.0 && !S->asymp_ok))
            {
                /* (guard bits for the rounding errors: a few more at
                   high precision, where the sums are longer) */
                slong p0 = S->prec + 10 + FLINT_MIN(S->prec / 40, 15);

                /* (the expansion directly where it is the choice: the
                   thresholds of the implementations differ, and for
                   inexact input with no more bits than the input is
                   good for; with exact input, the series route with its
                   guard bits, and otherwise the implementations, which
                   limit the precision by the accuracy of the input) */
                if (S->easy)
                {
                    /* (the attempt before the estimates) */
                    acb_set(S->t, S->res);
                    asymp_done = (S->easy == 2);
                    series_done = (S->easy == 1) && !S->inexact;
                }
                else if (S->asymp_first)
                {
                    slong pa = p0;

                    /* (at low precision, the guard bits only up to the
                       end of the last limb: the expansion loses some 3
                       bits, against the 5 accepted, and a further limb
                       costs it 1.5 times as much; Gamma(1 + 1.5i, 30 pi)
                       at 128 bits 37 -> 23 us, Gamma(10.5 + 10i, 30 pi)
                       1.9 -> 1.05 times the reference; not for |Im s| >
                       16, where the expansion loses more to the wrapping
                       effect, 8 bits for Gamma(1/2 + 30i, 300 pi) at 256
                       bits, which then took a second attempt) */
                    if (!S->inexact && S->prec <= 4 * FLINT_BITS && fabs(S->sim) <= 16.0)
                    {
                        slong B = ((S->prec + FLINT_BITS - 1) / FLINT_BITS) * FLINT_BITS;
                        if (p0 > B)
                            pa = B;
                    }

                    method_asymp(S->t, S->s, S->z, S->upper, AWP((S->inexact ? FLINT_MIN(S->wp, S->goal + 20) : pa) + (slong) S->aloss), S->lsm, S->ctx);
                    asymp_done = 1;
                }
                else if (!S->inexact)
                {
                    method_series(S->t, S->s, S->z, S->upper, p0 + (slong) S->cancel, S->ctx);
                    series_done = 1;
                }
                else
                    method_nointegration(S->t, S->s, S->z, S->upper, 0, S->wp);
                keep_best(S->best, &S->best_acc, S->t);
                /* (if only z is inexact, the evaluation at the midpoint
                   is cheap and nearly optimal: less slack) */
                if (S->best_acc >= ((S->inexact && S->sexact) ? S->target - 2 : S->accept - (S->lazy ? LAZY_SLACK : 0)))
                    return GAMMA_DONE;

                /* a near miss with exact input is a matter of guard
                   bits: the accuracy is recovered bit for bit */
                if (!S->inexact && S->best_acc > 0)
                {
                    S->wp += (S->accept - S->best_acc) + 20;
                    awp = AWP(S->wp + (slong) S->aloss);
                    swp = S->wp + ((S->asymp_first && S->goal >= S->prec) ? (slong) S->cancel : 0);
                    asymp_done = series_done = 0;
                }
            }

            /* inexact z only: the evaluation at the midpoint with the
               derivative in closed form is cheap and nearly optimal */
            if (S->inexact && S->sexact)
            {
                int status = gamma_incomplete_midpoint(S->t, S->s, S->z, S->upper,
                                (S->acc_in < S->prec - 30) ? S->acc_in + 30 : S->prec);

                S->mid_tried = 1;
                keep_best(S->best, &S->best_acc, S->t);
                if (S->best_acc >= S->accept || status == 2)
                    return GAMMA_DONE;
            }
        }

        /* an inexact s which the first attempt has not settled: the
           corners of the box where the function is monotone (the
           optimal enclosure), and otherwise the midpoint of s with a
           cheap bound for the derivative; both at the cost of two
           evaluations with an exact s, unless the integration on the
           input balls costs less (the evaluations cost more than
           estimated for complex arguments) */
        if (S->inexact && !S->sexact && !S->int_first && !S->cheap_tried)
        {
            int ds, dx;
            slong mprec = (S->acc_in < S->prec - 30) ? S->acc_in + 30 : S->prec;

            S->cheap_tried = 1;

            /* (the corners for wide boxes, where two evaluations at the
               accuracy of the input are cheap; for narrow balls at a
               high precision, one evaluation and a cheap radius are
               better) */
            if (S->acc_in <= MONOTONE_MAX_ACC && monotone_dirs(&ds, &dx, S->s, S->z, S->upper, 0))
            {
                if (monotone_route(S->t, S->s, S->z, S->upper, 0, ds, dx, mprec, S->prec))
                {
                    keep_best(S->best, &S->best_acc, S->t);
                    return GAMMA_DONE;
                }
            }
            /* (also for a narrow ball s and exact z regardless of the
               estimates, which are for the input balls: the evaluation at
               the midpoint is one with an exact s, which can take the
               bit-burst kernels; Gamma(1/4 +- 2^-258, 30 pi) at 256 bits
               cost 7.4 times the exact s by the series, the expansion and
               the integration on the balls) */
            else if (2.0 * ((acb_is_real(S->s) && acb_is_real(S->z)) ? 1.0 : 3.0) * S->c_first < S->c_int
                || (acb_is_exact(S->z) && S->acc_in >= S->prec - 64))
            {
                int status = midpoint_route_cauchy(S->t, S->s, S->z, S->upper, S->num, S->zn, mprec, S->ctx);

                /* (final if the bound is about as good as possible) */
                keep_best(S->best, &S->best_acc, S->t);
                if (S->best_acc >= S->accept || status == 2)
                    return GAMMA_DONE;
            }
        }

        /* the integration, first when expected to be cheapest overall,
           or once it is cheaper than the next round of the series and
           expansions (both: where the expansion no longer gets there,
           the series comes next; the integration with the quadrature at
           high precision costs minutes) */
        if (S->int_ok && !S->int_tried
            && (S->int_first || S->c_int <= (series_first ? series_cost(S->sre, S->ssim, S->zn, swp, S->sform)
                    : fmin(ACOSTR(awp), series_cost(S->sre, S->ssim, S->zn, swp, S->sform)))))
        {
            S->int_tried = 1;
            if (_acb_hypgeom_gamma_incomplete_integration_ctx(S->t, S->s, S->z, S->upper, S->prec, S->ctx))
            {
                S->int_done = 1;
                /* (this is as good as it gets for inexact input, as a
                   rule: see AFTER_INTEGRATION_INEXACT) */
                keep_best(S->best, &S->best_acc, S->t);
                if (S->best_acc >= S->accept)
                    return GAMMA_DONE;
                if (S->inexact && acb_rel_accuracy_bits(S->t) > 0)
                {
                    AFTER_INTEGRATION_INEXACT();
                    return GAMMA_DONE;
                }
            }
        }

        for (m = 0; m < 2; m++)
        {
            if ((m == 0) == series_first)
            {
                if (!series_done)
                {
                    /* (the integration first if the series has become
                       the more expensive of the two) */
                    TRY_INTEGRATION_IF(series_cost(S->sre, S->ssim, S->zn, swp, S->sform));
                    method_series(S->t, S->s, S->z, S->upper, swp, S->ctx);
                    keep_best(S->best, &S->best_acc, S->t);
                    NOTE_ATTEMPT();
                }
            }
            else if (!asymp_done && (S->inexact || S->round >= 2 || S->asymp_ok))
            {
                /* (with exact input, not where the expansion is not
                   expected to get there, unless nothing else has) */
                TRY_INTEGRATION_IF(ACOSTR(awp));
                method_asymp(S->t, S->s, S->z, S->upper, awp, S->lsm, S->ctx);
                keep_best(S->best, &S->best_acc, S->t);
                NOTE_ATTEMPT();
            }
            if (S->best_acc >= S->accept)
                return GAMMA_DONE;
        }

        /* inexact inputs: once the working precision exceeds the
           input accuracy, direct interval propagation cannot gain
           more; evaluate at the midpoint with certified derivative
           bounds for the input radii instead */
        if (S->inexact && !S->mid_tried && S->acc_in <= S->wp - 30)
        {
            S->mid_tried = 1;

            /* the integration evaluates on the input balls directly,
               and is preferred unless much more expensive */
            if (S->int_ok && !S->int_tried && S->c_int <= 1.5 * (S->c_first + 150.0))
            {
                S->int_tried = 1;
                if (_acb_hypgeom_gamma_incomplete_integration_ctx(S->t, S->s, S->z, S->upper, S->prec, S->ctx))
                {
                    S->int_done = 1;
                    /* (this is as good as it gets for inexact input, as
                       a rule: see AFTER_INTEGRATION_INEXACT) */
                    keep_best(S->best, &S->best_acc, S->t);
                    if (S->best_acc >= S->accept)
                        return GAMMA_DONE;
                    if (acb_rel_accuracy_bits(S->t) > 0)
                    {
                        AFTER_INTEGRATION_INEXACT();
                        return GAMMA_DONE;
                    }
                }
            }

            gamma_incomplete_midpoint(S->t, S->s, S->z, S->upper, (S->acc_in < S->prec - 30) ? S->acc_in + 30 : S->prec);
            keep_best(S->best, &S->best_acc, S->t);

            /* the midpoint result is as good as this route gets; if it
               falls far short (the derivative bounds can be pessimistic),
               integration with the input balls may do better, at a
               relatively high cost */
            if (S->best_acc >= FLINT_MIN(S->accept, S->target / 2))
                return GAMMA_DONE;

            /* (more precision does not improve the results on the
               input balls) */
            break;
        }

        /* diminishing returns: cancellation is recovered at about one
           bit per extra bit of working precision; stop doubling when
           the accuracy is not recovering.  While nothing useful has
           been found, keep going (the method choices inside the series
           code can change at a higher precision, and the series may
           need more terms than a lower precision allows), unless the
           series is hopelessly long. */
        if (S->round >= 1 && S->best_acc < iter_start_acc + S->wp / 8
            && (S->best_acc > 0 || !S->series_plausible)
            && S->need_wp == WORD_MAX)
            break;

        /* the next working precision: where an attempt of this round
           has fallen short by a known number of bits (with exact
           input), that many more; otherwise doubled */
        S->wp_next = 2 * S->wp + 30;
        if (S->need_wp < S->wp_next)
            S->wp_next = FLINT_MAX(S->need_wp, S->wp + 30);
    }

    return GAMMA_CONTINUE;
}

/* where the main loop falls short: the other routes, then the series at the target precision */
static int
gamma_core_u_fallback(gamma_state * S)
{
    /* inexact inputs which are more accurate than the precision can
       still spoil the series; the midpoint evaluation is cheap */
    if (S->best_acc < S->accept && S->inexact && !S->mid_tried)
    {
        gamma_incomplete_midpoint(S->t, S->s, S->z, S->upper, S->prec);
        keep_best(S->best, &S->best_acc, S->t);
    }

    if (S->best_acc < S->accept && S->int_ok && !S->int_tried
        && _acb_hypgeom_gamma_incomplete_integration_ctx(S->t, S->s, S->z, S->upper, S->prec, S->ctx))
    {
        S->int_done = 1;
        keep_best(S->best, &S->best_acc, S->t);
    }

    /* the real-variable integral representation (for parameters too
       large for the contours to be planned) */
    if (S->best_acc < S->accept && !S->int_done
        && S->upper && acb_is_real(S->s) && acb_is_real(S->z)
        && arf_cmp_2exp_si(arb_midref(acb_realref(S->z)), -16) > 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(S->s)), 60) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(S->z)), 60) < 0)
    {
        acb_zero(S->t);
        arb_hypgeom_gamma_upper_integration(acb_realref(S->t), acb_realref(S->s),
            acb_realref(S->z), 0, S->prec + 30);
        keep_best(S->best, &S->best_acc, S->t);
    }

    /* last resort: the series at the target precision */
    if (S->best_acc < S->accept)
    {
        method_nointegration(S->t, S->s, S->z, S->upper, 0, S->prec);
        keep_best(S->best, &S->best_acc, S->t);
    }

    return GAMMA_CONTINUE;
}

/* (uprec: the precision of the caller, where prec has been raised for
   the regularization) */
static void
gamma_incomplete_core_u(acb_t res, const acb_t s, const acb_t z, int upper,
    slong prec, slong uprec, acb_hypgeom_gamma_ctx_struct * ctx)
{
    gamma_state S0, * S = &S0;

    S->ctx = ctx;
    S->q = (ctx != NULL && ctx->exact_q && s == ctx->s) ? ctx->q : NULL;
    gamma_s_prepare(S, 2 * prec + 64);
    S->res = res;
    S->s = s;
    S->z = z;
    S->upper = upper;
    S->prec = prec;
    S->uprec = uprec;
    S->sim = 0.0;
    S->ssim = 0.0;
    S->nterm = 0.0;
    S->aloss = 0.0;
    S->afac = 0.0;
    S->lsm = 0;
    S->amin = 0;
    S->best_acc = -WORD_MAX;
    S->mid_tried = 0;
    S->int_tried = 0;
    S->int_done = 0;
    S->cheap_tried = 0;
    S->easy = 0;

    if (gamma_core_u_setup(S) == GAMMA_RETURN)
        return;
    if (gamma_core_u_kernels(S) == GAMMA_RETURN)
        return;
    if (gamma_core_u_easy(S) == GAMMA_RETURN)
        return;
    if (gamma_core_u_plan(S) == GAMMA_RETURN)
        return;

    acb_init(S->best);
    acb_init(S->t);
    acb_indeterminate(S->best);

    if (gamma_core_u_ladder(S) == GAMMA_CONTINUE)
        gamma_core_u_fallback(S);

    acb_set_round(S->res, S->best, S->prec);
    acb_clear(S->best);
    acb_clear(S->t);
}

/* the incomplete gamma functions are real for real s on the positive
   real z-axis (at z = 0 the finite cases are real as well), and for
   positive integer s on the whole real axis; the computed imaginary
   part is then a ball around the exact value 0 */
static int
gamma_real_case(const acb_t s, const acb_t z)
{
    if (!acb_is_real(s) || !acb_is_real(z))
        return 0;
    return arb_is_nonnegative(acb_realref(z))
        || (acb_is_int(s) && arb_is_positive(acb_realref(s)));
}

/* Whether the expansion of erfc(sqrt(z)) at infinity converges to prec
   bits (as in arb_hypgeom_erfc: N! / z^N < 2^-(prec + 5)) within N
   terms; its terms decrease up to N ~ z */
static int
erfc_asymp_within(double z, double N, slong prec)
{
    if (!(z > 4.0 && z < 1e300 && N >= 1.0))
        return 0;
    N = floor(fmin(N, z));
    return (N * (log(N) - 1.0 - log(z))) * 1.4426950408889634 < -(double) prec - 5.0;
}

/* Whether gamma_half_erfc applies: s = n + 1/2 exact, n <= 16 for the
   upper function and n = 0 for the lower one, and an exact z > 0 for n >
   0 (for a ball z the terms of the recurrence vary with z in opposite
   directions where z < n; the corners of the box are exact); not from
   2048 bits where z / log 2 lies in 0.45 prec to prec, where the series
   of erfc cancels by about half the precision or more and the methods
   here cost less (there arb_hypgeom_erfc itself takes Q(1/2, x^2)) */
static int
gamma_half_erfc_use(const acb_t s, const acb_t z, int upper, slong prec)
{
    const arf_struct * m = arb_midref(acb_realref(s));
    double zd, n;

    if (!acb_is_exact(s) || !acb_is_real(s) || !acb_is_real(z) || !arb_is_positive(acb_realref(z))
        || arf_is_int(m) || !arf_is_int_2exp_si(m, -1) || arf_sgn(m) < 0
        || arf_cmpabs_2exp_si(m, 5) >= 0)
        return 0;

    n = arf_get_d(m, ARF_RND_DOWN) - 0.5;
    if (!(upper ? n <= 16.0 : n == 0.0) || (n > 0.0 && !acb_is_exact(z)))
        return 0;

    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 60) > 0
        || arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), -60) < 0)
        return 0;

    zd = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);

    /* (for n > 0 not where the expansion of Gamma(s, z) at infinity
       converges with fewer terms than that of erfc, which for z / log 2 <
       prec does not converge (erfc then sums its series with the
       cancellation): Gamma(17/2, 40) at 64 bits, Gamma(33/2, 60) and
       Gamma(17/2, 100) at 128 bits, 2.1, 1.8 and 3.0 times the time; but
       0.5 to 0.8 for z = 300 at 64 bits, with 12 against 10 terms) */
    if (n > 0.0)
    {
        double na = asymp_terms(n + 0.5, 0.0, zd, prec + 8, 0.0);

        if (isfinite(na) && !erfc_asymp_within(zd, na + 4.0, prec))
            return 0;
    }

    zd *= 1.4426950408889634;
    return prec < 2048 || zd < 0.45 * prec || zd > prec;
}

/* Gamma(n + 1/2, z) = (1/2)_n sqrt(pi) erfc(sqrt(z)) + e^(-z) sum_{j<n}
   (j + 3/2)_(n-1-j) z^(j+1/2) by the recurrence, whose terms are
   positive (the upper function), or gamma(1/2, z) = sqrt(pi) erf(sqrt(z));
   regularized as in acb_hypgeom_gamma_upper.  With the kernels of erf
   and erfc, which do not call back into the incomplete gamma function.
   (The relative error of
   sqrt(z) grows by about 2 z in erfc, whence the bits of log2(2 z + 1)
   more for it.)  Returns 0 if not finite. */
static int
gamma_half_erfc(arb_t res, const arb_t s, const arb_t z, int upper, int regularized, slong prec)
{
    arb_t x, g, t;
    slong n, j, wp, xwp;
    double zd;
    int ok;

    n = arf_get_si(arb_midref(s), ARF_RND_DOWN);
    wp = prec + 10 + FLINT_BIT_COUNT(n);
    zd = arf_get_d(arb_midref(z), ARF_RND_NEAR);
    xwp = wp + (slong) log2(2.0 * zd + 1.0) + 1;

    arb_init(x);
    arb_init(g);
    arb_init(t);

    arb_sqrt(x, z, xwp);
    if (upper)
        arb_hypgeom_erfc(g, x, wp);
    else
        arb_hypgeom_erf(g, x, wp);

    if (!(regularized == 1 && n == 0))
    {
        arb_const_sqrt_pi(t, wp);
        arb_mul(g, g, t, wp);

        if (n > 0)
        {
            /* (e^-z with the bits of the exponent of z) */
            arb_neg(t, z);
            arb_exp(t, t, wp + FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(z)), 0));
            arb_mul(t, t, x, wp);

            for (j = 0; j < n; j++)
            {
                arb_mul_ui(g, g, 2 * j + 1, wp);
                arb_mul_2exp_si(g, g, -1);
                arb_add(g, g, t, wp);
                if (j + 1 < n)
                    arb_mul(t, t, z, wp);
            }
        }

        if (regularized == 1)
        {
            /* Gamma(n + 1/2) = (1/2)_n sqrt(pi) */
            arb_const_sqrt_pi(t, wp);
            for (j = 0; j < n; j++)
            {
                arb_mul_ui(t, t, 2 * j + 1, wp);
                arb_mul_2exp_si(t, t, -1);
            }
            arb_div(g, g, t, wp);
        }
        else if (regularized == 2)
        {
            /* Gamma(s, z) z^-s, gamma(s, z) z^-s / Gamma(s) */
            arb_pow_ui(t, x, 2 * n + 1, wp);
            arb_div(g, g, t, wp);
            if (!upper)
            {
                arb_const_sqrt_pi(t, wp);
                arb_div(g, g, t, wp);
            }
        }
    }

    ok = arb_is_finite(g);
    if (ok)
        arb_set_round(res, g, prec);

    arb_clear(x);
    arb_clear(g);
    arb_clear(t);

    return ok;
}

/* plain: the function on the input balls from the unregularized one,
   without the complementary function and the corners */
/* For real s > 0 and z > 0 (balls): sets res to 1 with a rigorous bound
   for the other regularized function (P for upper, Q for the lower one)
   as its radius, if that bound is below 2^(-prec-20); returns 0 otherwise.
   Q(s, z) <= z^(s-1) e^(-z) / Gamma(s) times 1 for s <= 1, times
   z / (z - s + 1) for s > 1 and z > s - 1 (t^(s-1) <= z^(s-1)
   e^((s-1)(t-z)/z) for t >= z); P(s, z) <= z^s e^(-z) / Gamma(s + 1) times
   (s + 1) / (s + 1 - z) for z < s + 1 (the series of the terms
   z^k / ((s+1)...(s+k)) against the geometric one). */
static int
gamma_other_tiny(acb_t res, const acb_t s, const acb_t z, int upper, slong prec)
{
    arb_t S, Z, t, u;
    mag_t b;
    int ok = 0;

    arb_init(S); arb_init(Z); arb_init(t); arb_init(u);
    mag_init(b);

    arb_set(S, acb_realref(s));
    arb_set(Z, acb_realref(z));

    /* (z^a e^(-z) for the relevant a: the largest on the ball; a crude
       bound is enough, at 30 bits) */
    if (upper)
    {
        /* P: a = s, needs z < s + 1 */
        arb_add_ui(t, S, 1, 30);
        arb_sub(t, t, Z, 30);
        if (arb_is_positive(t))
        {
            arb_add_ui(u, S, 1, 30);
            arb_div(t, u, t, 30);                   /* (s + 1) / (s + 1 - z) */
            arb_pow(u, Z, S, 30);
            arb_mul(t, t, u, 30);
            arb_neg(u, Z);
            arb_exp(u, u, 30);
            arb_mul(t, t, u, 30);
            arb_add_ui(u, S, 1, 30);
            arb_gamma(u, u, 30);
            arb_div(t, t, u, 30);
            ok = 1;
        }
    }
    else
    {
        /* Q: a = s - 1 */
        arb_sub_ui(u, S, 1, 30);
        if (arb_is_nonpositive(u))
        {
            arb_one(t);
            ok = 1;
        }
        else
        {
            arb_sub(t, Z, u, 30);
            if (arb_is_positive(t))
            {
                arb_div(t, Z, t, 30);               /* z / (z - s + 1) */
                ok = 1;
            }
        }
        if (ok)
        {
            arb_pow(u, Z, u, 30);
            arb_mul(t, t, u, 30);
            arb_neg(u, Z);
            arb_exp(u, u, 30);
            arb_mul(t, t, u, 30);
            arb_gamma(u, S, 30);
            arb_div(t, t, u, 30);
        }
    }

    if (ok)
    {
        arb_get_mag(b, t);
        ok = arb_is_finite(t) && mag_cmp_2exp_si(b, -prec - 20) < 0;
    }

    if (ok)
    {
        acb_one(res);
        mag_set(arb_radref(acb_realref(res)), b);
    }

    arb_clear(S); arb_clear(Z); arb_clear(t); arb_clear(u);
    mag_clear(b);
    return ok;
}

static void
gamma_incomplete_x(acb_t res, const acb_t s, const acb_t z, int upper,
    int regularized, slong prec, int plain, slong uprec, acb_hypgeom_gamma_ctx_struct * ctx)
{
    acb_t g;
    slong wp;
    int real_case;
    /* (s exact, or the ball of the rational of the context) */
    int sexact = acb_is_exact(s) || (ctx != NULL && ctx->exact_q && s == ctx->s);

    if (res == s || res == z)
    {
        acb_init(g);
        gamma_incomplete_x(g, s, z, upper, regularized, prec, plain, uprec, ctx);
        acb_swap(res, g);
        acb_clear(g);
        return;
    }

    real_case = gamma_real_case(s, z);

    /* special values at z = 0 and non-finite input are handled by
       the series code */
    if (!acb_is_finite(s) || !acb_is_finite(z) || acb_contains_zero(z))
    {
        method_nointegration(res, s, z, upper, regularized, prec);
        goto finish;
    }

    /* gamma(s, z) has its poles at the nonpositive integers s: without
       the search through the methods (gamma(-3, 7.34) took 1 s at 4096
       bits to give nan) */
    if (!upper && regularized == 0 && acb_is_exact(s) && acb_is_int(s)
        && arb_is_nonpositive(acb_realref(s)))
    {
        acb_indeterminate(res);
        return;
    }

    /* P(s, z) = 1 and gamma*(s, z) = z^-s at a nonpositive integer s
       (where Q = Gamma(s, z) / Gamma(s) = 0): the general code took the
       quotient of the poles and gave nan for s = -100 and -1000, z = 100,
       at 64 and 128 bits */
    if (!upper && (regularized == 1 || regularized == 2) && acb_is_exact(s) && acb_is_int(s)
        && arb_is_nonpositive(acb_realref(s)))
    {
        if (regularized == 1)
            acb_one(res);
        else
        {
            arb_t n;
            arb_init(n);
            arb_neg(n, acb_realref(s));
            acb_pow_arb(res, z, n, prec);
            arb_clear(n);
        }
        goto finish;
    }

    /* Gamma(s, z) for s = 1, 2, 3: the elementary closed forms
       e^(-z) (1, z + 1, z^2 + 2 z + 2), before any estimates (unless
       the polynomial has lost bits close to one of its roots). */
    if (upper && acb_is_exact(s) && acb_is_int(s)
        && arf_cmp_si(arb_midref(acb_realref(s)), 1) >= 0
        && arf_cmp_si(arb_midref(acb_realref(s)), 3) <= 0)
    {
        slong zacc = acb_is_exact(z) ? prec + 4 : acb_rel_accuracy_bits(z);

        acb_hypgeom_gamma_upper_nointegration(res, s, z, regularized, prec + 4);

        /* (on a ball z: within a few bits of its accuracy) */
        if (acb_rel_accuracy_bits(res) >= FLINT_MIN(prec, zacc) - (acb_is_exact(z) ? 2 : 6))
        {
            acb_set_round(res, res, prec);
            goto finish;
        }
    }

    /* An integer s = n >= 4 and exact real z > 0: the terminating
       expansion (gamma_int_sum, also a kernel of the core for the
       midpoints of balls), here ahead of the context's estimates) */
    if (upper && real_case && acb_is_exact(s) && acb_is_exact(z) && acb_is_int(s)
        && arf_cmp_si(arb_midref(acb_realref(s)), 4) >= 0
        && arf_cmp_si(arb_midref(acb_realref(s)), 1000000) <= 0
        && arb_is_positive(acb_realref(z))
        && gamma_int_sum_pays(arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR), prec))
    {
        ulong n = arf_get_si(arb_midref(acb_realref(s)), ARF_RND_DOWN);
        arb_t u, v;

        arb_init(u);
        arb_init(v);
        gamma_int_sum(u, n, acb_realref(z), 1, prec + 10);
        if (regularized == 1)
        {
            arb_fac_ui(v, n - 1, prec + 10);
            arb_div(u, u, v, prec + 10);
        }
        else if (regularized == 2)
        {
            arb_pow_ui(v, acb_realref(z), n, prec + 10);
            arb_div(u, u, v, prec + 10);
        }
        if (arb_is_finite(u))
        {
            arb_set_round(acb_realref(res), u, prec);
            arb_zero(acb_imagref(res));
            arb_clear(u);
            arb_clear(v);
            goto finish;
        }
        arb_clear(u);
        arb_clear(v);
    }

    /* A half-integer s = n + 1/2 and real z > 0 below 8192 bits (erfc,
       the chi-squared distribution of odd degree): Gamma(1/2, z) = sqrt(pi)
       erfc(sqrt(z)), with the kernels of erfc, which cost less there than
       the general code, and for the upper function of n + 1/2 the
       recurrence (gamma_half_erfc) */
    if (real_case && prec < 8192 && gamma_half_erfc_use(s, z, upper, prec))
    {
        if (gamma_half_erfc(acb_realref(res), acb_realref(s), acb_realref(z), upper, regularized, prec))
        {
            arb_zero(acb_imagref(res));
            goto finish;
        }
    }

    /* compensation for the log-scale of Gamma(s) and z^s; capped, since
       no accuracy is attainable when the exponent is huge anyway */
    wp = prec;
    if (regularized)
    {
        mag_t msn;
        slong cap = 4 * prec + 64, e = 0;

        mag_init(msn);
        acb_get_mag(msn, s);
        if (mag_cmp_2exp_si(msn, 1) > 0)
            e = (mag_cmp_2exp_si(msn, cap) >= 0) ? cap : MAG_EXP(msn);
        wp = prec + 15 + e;
        mag_clear(msn);
    }

    /* Q = 1 - P and P = 1 - Q for real s > 0 and z > 0, where the
       other function is small (the lower one for z < s): it is needed
       with fewer bits, by its size, which is estimated from the leading
       terms P ~ z^s e^(-z) / Gamma(s + 1) and Q ~ z^(s-1) e^(-z) / Gamma(s). */
    if (!plain && regularized == 1 && real_case && arb_is_positive(acb_realref(s))
        && arb_is_positive(acb_realref(z)))
    {
        double sd = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
        double zd = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        double lsm = 0.0, lsum = 0.0;

        if (sd < 1e15 && zd < 1e15 && zd > 1e-300 && ((zd < sd) == (upper != 0)))
        {
            if (upper)
            {
                lsm = sd * log(zd) - zd - lgamma(sd + 1.0);
                lsum = log((sd + 1.0) / fmax(sd + 1.0 - zd, sqrt(sd)));
            }
            else
            {
                lsm = (sd - 1.0) * log(zd) - zd - lgamma(sd);
                lsum = log(zd / fmax(zd - sd + 1.0, sqrt(sd)));
            }
            lsm *= 1.4427;
            lsum *= 1.4427;
        }

        /* (The other function is that small where the leading term is,
           times the factor lsum of the sum of the terms, (s + 1) /
           (s + 1 - z) for P and z / (z - s + 1) for Q, which is about
           sqrt(s) at z = s: there neither function is small.  With an
           exact s the other function is computed anyway, since it costs
           less there for large s (P(10^4, 10^4): 0.2 ms instead of 0.4
           at 64 bits); with an inexact s the function itself has the
           classical implementation below, which costs less than the
           other one on the balls: P(s, z) at s, z = 1000 (1 +/- 2^-33325)
           took 124 ms instead of 47 at 33333 bits.) */
        /* (the other function below 2^-prec: 1 with a rigorous bound for
           it, without evaluating it; erf(x) = P(1/2, x^2) at x = 1000
           took 12 us at 16384 bits and 0.2 ms at 262144) */
        if (lsm + lsum < -prec - 40.0 && lsm > -1e15
            && gamma_other_tiny(res, s, z, upper, prec))
            goto finish;

        if (lsm < -3.0 && (sexact || lsm + lsum < -3.0))
        {
            slong p2 = prec + (slong) fmax(lsm, -1e9) + 30, acc, acc2;

            acb_init(g);
            gamma_incomplete_x(g, s, z, !upper, 1, FLINT_MAX(p2, 32), 1, uprec, ctx);

            if (acb_is_finite(g))
            {
                acb_sub_ui(g, g, 1, prec + 10);
                acb_neg(g, g);
                acc = acb_rel_accuracy_bits(s);
                acc2 = acb_rel_accuracy_bits(z);
                acc = FLINT_MIN(acc, acc2);
                acc = FLINT_MIN(prec, FLINT_MAX(acc, 0));
                /* (as good as it gets for the input) */
                if (acb_rel_accuracy_bits(g) >= acc - 8)
                {
                    acb_set_round(res, g, prec);
                    acb_clear(g);
                    goto finish;
                }
            }

            acb_clear(g);
        }
    }

    /* The regularized functions with an inexact s.  First the classical
       implementation, which handles the regularization by itself; if
       its result falls short of the accuracy which the input permits
       (for its conditioning with respect to z) by more than a few
       bits, for real s and z > 0 where the function is monotone, the
       corners of the box (for wide boxes: see gamma_incomplete_core),
       where Gamma(s,z) and Gamma(s) are not taken on the same ball. */
    if (!plain && regularized && !sexact)
    {
        int ds, dx, mono;
        slong acc0, acc;

        acc0 = acb_rel_accuracy_bits(s);
        acc = acb_rel_accuracy_bits(z);
        acc0 = FLINT_MIN(acc0, acc);
        acc0 = FLINT_MAX(acc0, 0);
        acc = attainable_accuracy(s, z, upper,
            fabs(arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR)),
            fabs(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR)), prec);

        mono = (acc0 <= MONOTONE_MAX_ACC) && monotone_dirs(&ds, &dx, s, z, upper, regularized);

        /* (for a wide box the estimate of what the input permits is
           poor, and the corners are cheap) */
        if (!(mono && acc0 <= 24))
        {
            /* (with some more bits, for the rounding errors; a few
               bits less are accepted for input which is as accurate as
               the precision: see gamma_incomplete_core) */
            int lazy = (uprec <= 1000 && acc0 >= uprec - 16);

            method_nointegration(res, s, z, upper, regularized, prec + 30);
            acb_set_round(res, res, prec);

            if (acb_is_finite(res)
                && acb_rel_accuracy_bits(res) >= FLINT_MIN(prec, acc) - 8 - (lazy ? LAZY_SLACK : 0))
                goto finish;
        }
        else
            acb_indeterminate(res);

        if (mono)
        {
            acb_init(g);
            if (monotone_route(g, s, z, upper, regularized, ds, dx,
                    (acc0 < prec - 40) ? acc0 + 40 : prec, prec)
                && (!acb_is_finite(res)
                    || acb_rel_accuracy_bits(g) > acb_rel_accuracy_bits(res)))
                acb_set_round(res, g, prec);
            acb_clear(g);
            if (acb_is_finite(res))
                goto finish;
        }
    }

    acb_init(g);
    gamma_incomplete_core_u(g, s, z, upper, wp, uprec, ctx);

    if (!acb_is_finite(g))
    {
        /* poles in s (the regularized functions may still be finite) */
        slong extra = _acb_hypgeom_bessel_extreme_bits(s, z, prec);
        method_nointegration(res, s, z, upper, regularized, prec + extra);
        if (extra != 0)
            acb_set_round(res, res, prec);
    }
    else if (regularized == 0)
    {
        acb_swap(res, g);
    }
    else if (regularized == 1)
    {
        acb_t rg;
        acb_init(rg);
        _acb_hypgeom_rgamma_of_s(rg, s, wp + large_bits(s), ctx);
        acb_mul(res, g, rg, prec);
        acb_clear(rg);
    }
    else  /* regularized == 2: upper Gamma(s,z) z^-s;
              lower gamma^*(s,z) = z^-s gamma(s,z) / Gamma(s) */
    {
        acb_t p;
        acb_init(p);
        acb_pow(p, z, s, wp + large_bits(s));
        acb_div(res, g, p, wp);
        if (!upper)
        {
            _acb_hypgeom_rgamma_of_s(p, s, wp + large_bits(s), ctx);
            acb_mul(res, res, p, wp);
        }
        acb_set_round(res, res, prec);
        acb_clear(p);
    }

    acb_clear(g);

finish:
    if (real_case && acb_is_finite(res))
        arb_zero(acb_imagref(res));
}

static void
gamma_incomplete(acb_t res, const acb_t s, const acb_t z, int upper,
    int regularized, slong prec)
{
    gamma_incomplete_x(res, s, z, upper, regularized, prec, 0, prec, NULL);
}

void
acb_hypgeom_gamma_upper(acb_t res, const acb_t s, const acb_t z,
    int regularized, slong prec)
{
    gamma_incomplete(res, s, z, 1, regularized, prec);
}

void
acb_hypgeom_gamma_lower(acb_t res, const acb_t s, const acb_t z,
    int regularized, slong prec)
{
    gamma_incomplete(res, s, z, 0, regularized, prec);
}

void
acb_hypgeom_gamma_upper_ctx(acb_t res, acb_hypgeom_gamma_ctx_t ctx, const acb_t z,
    int regularized, slong prec)
{
    _acb_hypgeom_gamma_ctx_prepare(ctx, prec);
    gamma_incomplete_x(res, ctx->s, z, 1, regularized, prec, 0, prec, ctx);
}

void
acb_hypgeom_gamma_lower_ctx(acb_t res, acb_hypgeom_gamma_ctx_t ctx, const acb_t z,
    int regularized, slong prec)
{
    _acb_hypgeom_gamma_ctx_prepare(ctx, prec);
    gamma_incomplete_x(res, ctx->s, z, 0, regularized, prec, 0, prec, ctx);
}

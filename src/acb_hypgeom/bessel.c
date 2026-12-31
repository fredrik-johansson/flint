/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Automatic algorithm selection for J, Y, I, K (and the scaled
   e^{-z} I, e^{z} K), choosing between the z = 0 series, the asymptotic
   expansion at infinity, and rigorous numerical integration along
   steepest-descent contours (bessel_integration.c).

   For each method, the number of guard bits it needs (its
   cancellation) and its cost are estimated in double precision (see
   bessel_model); the cheapest is tried first, with its guard bits.
   Every result is a rigorous enclosure and is verified a posteriori,
   so that the estimates only affect the running time; the best result
   is kept.

     * In the easiest cases (J and I where the terms of the series
       decrease from the first one, K far out) the first attempt is
       made before any estimates, which follow only if its result is
       not accurate.

     * The first attempt, unless the integration is expected to be
       cheaper: the series at the precision raised by its cancellation
       (for J and Y through the implementations
       acb_hypgeom_bessel_*_nointegration, which do that by themselves),
       or the asymptotic expansion with guard bits for its own
       cancellation where it reaches the precision and is cheaper.

     * With exact input, an attempt which falls short by a known number
       of bits is repeated with that many more bits.  Otherwise the
       working precision doubles from one round to the next, and in
       each round the series and the expansion are tried in the order
       of their cost (the expansion only where it is expected to get
       there).

     * For I and K with exact real nu and z > 0 where |nu| and z are
       both large compared to the precision (sqrt(nu^2 + z^2) >= 5 prec),
       the saddle-point series along a contour known in advance
       (sd_series.c, part of the integration), with O(p) arithmetic
       operations: it is tried first where its estimated cost is below
       that of the other methods (for nu and z of the same order of
       magnitude, where the series cancels, the expansion in 1/z does
       not converge and the integration is expensive).

     * Numerical integration evaluates the function on the input balls
       directly with essentially optimal accuracy, at a cost nearly
       independent of the parameters (some hundred microseconds at
       machine precision): it is tried first when its estimated cost is
       below that of the series and expansions, and otherwise before
       any attempt which is expected to cost more.

     * With inexact input, a first result on the input balls is final
       if its radius is within a few bits of that of the image of the
       balls to the first order: this is checked with one function
       value at a low precision (see ode_enclosure_is_tight and
       nu_enclosure_is_tight), or with none close to a zero of J or Y
       on the real axis (oscillatory_enclosure_is_tight).  For input
       which is as accurate as the precision, up to 1000 bits, a first
       result which is a few more bits short of the target is accepted.

     * Where the saddle-point series applies (sd_series.c), the
       integration on the input balls: the series at the midpoints and
       the propagated error to the first order from the derivatives of
       the critical value phi(w_s) (dphi/dnu = -w_s, dphi/dalpha =
       2 sinh w_s), at the cost of one evaluation with exact input.

     * For an inexact z and exact nu, evaluation at the midpoint of z
       with the propagated error bounded through the differential
       equation (see midpoint_route_ode), at little more than the cost
       of an evaluation with exact input.

     * For real nu and z > 0 where the function is monotone in both
       (I, K): the values at two corners of the input box, which give
       its range (see monotone_route).

     * For an inexact nu otherwise, if it is cheap: evaluation at the
       midpoint of nu and at a second point, with Cauchy's estimates
       and a crude bound for the function (see midpoint_route_cauchy).

     * For other inexact inputs, once the working precision exceeds the
       input accuracy, evaluation at the input midpoints with the
       propagated error added from rigorous derivative bounds,

           |F(p) - F(mid)| <= sup |dF/dz| rz + sup |dF/dnu| rnu

       (bounds from the same steepest-descent contours); the
       integration gives about the same enclosure without evaluating
       anything at the midpoint, and is preferred unless more
       expensive; its result is then final.

     * Finally the series-and-asymptotics implementation at the target
       precision.

   An attempt that fails or returns a poor enclosure is cheap relative
   to the one that succeeds, and the schedule bounds the total wasted
   work by a constant factor of the final attempt. */

#include <math.h>

#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "acb_hypgeom/sd.h"

#define KIND_J ACB_HYPGEOM_KIND_BESSEL_J
#define KIND_Y ACB_HYPGEOM_KIND_BESSEL_Y
#define KIND_I ACB_HYPGEOM_KIND_BESSEL_I
#define KIND_K ACB_HYPGEOM_KIND_BESSEL_K

/* see impl.h */
static FLINT_TLS_PREFIX acb_hypgeom_bessel_trace_struct * _acb_hypgeom_bessel_trace = NULL;

void
_acb_hypgeom_bessel_trace_set(acb_hypgeom_bessel_trace_struct * T)
{
    _acb_hypgeom_bessel_trace = T;
}

/* (note an attempt; returns 1, for use in conditions) */
static int
bessel_note(char c, slong wp)
{
    acb_hypgeom_bessel_trace_struct * T = _acb_hypgeom_bessel_trace;

    if (T != NULL)
    {
        if (T->n < ACB_HYPGEOM_BESSEL_TRACE_LEN)
        {
            T->route[T->n] = c;
            T->route[T->n + 1] = '\0';
            T->wp[T->n] = wp;
            T->level[T->n] = T->depth;
        }
        T->n++;
    }
    return 1;
}

/* the bit-burst algorithm: from this precision */
#define BESSEL_BB_PREC 50000

/* Whether the bit-burst algorithm is expected to be cheaper than the
   other methods, by their estimates (us) for an exact z of full
   precision, which are rough there: measured at 10^5 and 332193 bits,
   the series took 2.1 and 3.5 times its estimate, the expansion 4.1
   and 12.4 times (remeasured, J_3 and J_10.25 at z = pi 2^20 and pi
   2^30; 27 times at 10^6 bits, z = pi 2^26: about 12.4 p^0.8, p = prec /
   332193; K 14.7 times at 332193 bits, K_10.25(pi 2^20) and
   K_10.25(pi 2^30)), and the integration 0.6 times; the
   corrections below give 0.9 to 1.3 times the measured costs at 10^6
   bits (the integration 0.34 times), and for the series 1.1 times at
   10^7 bits (J_10.25(~100): 481 s).  The Taylor steps of the
   bit-burst algorithm take about 4.4 s at 332193 bits (complex z; 1.0 s
   at 10^5 bits), some 0.65 of that for real z (J_10.25(z) at 10^6 bits:
   10 to 12 s for z of 10^-3 to 10^8 against 17 s), and 0.25 of it for I
   and K at real nu and z > 0, where all is real (3.3 to 4 s for z of 100
   to 10^6), growing somewhat faster beyond 10^6 bits (J: 234 s at 10^7
   bits), see bessel_bb_rfac.  It also evaluates the
   function and its derivative at the starting point by the other
   methods: a fraction of the steps where the series or the expansion is
   the choice for z, but some 0.7 of the integration at z where that is.
   The costs of the other methods are multiplied by fother (1 for the
   values; more for the jets, where the series loses more against the
   bit-burst algorithm).  At 10^6 bits, J_10.25(z): the series 6.6 s at
   z ~ 100 against 9.9 s, but 17.5 s at z ~ 10^4 against 12 s; the
   expansion 36 s at z ~ 10^8 against 11.4 s (14 s against 8.7 s when
   remeasured, J_10.25(pi 2^26)). */
static int
bessel_bb_better(slong prec, double c_first, int asymp_first, double c_int,
    int kind, double rfac, double fother)
{
    double p = (double) prec / 332193.0;
    double steps = 4400.0 * pow(p, 1.23) * pow(fmax(p / 3.0, 1.0), 0.09) * rfac;
    double old_first, old_int;

    old_first = fother * c_first
        * (asymp_first ? ((kind == KIND_K) ? 0.0147 : 0.0124) * pow(p, 0.8)
                       : 0.0035 * pow(p, 0.45) * pow(fmax(p, 1.0), 0.25));
    old_int = fother * c_int * 0.0006;

    if (old_int < old_first)
        return 0.3 * old_int > 1.2 * steps;
    else
        return old_first > steps;
}

/* (the factor of the cost of the Taylor steps for real data) */
static double
bessel_bb_rfac(int kind, const acb_t nu, const acb_t z)
{
    if (!acb_is_real(z))
        return 1.0;
    if ((kind == KIND_I || kind == KIND_K) && acb_is_real(nu)
        && arb_is_positive(acb_realref(z)))
        return 0.25;
    return 0.65;
}

/* Large orders in the transition region, from 20000 bits: J, Y, K with
   |nu| >= prec and |nu| / 2 <= |z| <= 2 |nu|, where the estimates above
   miss (the series with z of many bits cancels by about |nu| bits there):
   at 33220 bits, nu ~ 10^5, z ~ nu, J 2.2 s against 0.6 s by the bit-burst
   algorithm, Y 6.2 against 2.0 s, K 1.0 against 0.33 s (I: 0.22 against
   0.31 s, not taken). */
static int
bessel_bb_transition(int kind, const acb_t nu, const acb_t z, slong prec)
{
    double an, az;
    if (kind == KIND_I || prec < 20000)
        return 0;
    an = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));
    az = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    return an >= prec && az >= 0.5 * an && az <= 2.0 * an;
}

/* (the bits by which a first result on rounded input may fall short,
   see bessel_slack) */
#define LAZY_SLACK 2

static void bessel(acb_t res, int kind, int scaled, const acb_t nu,
    const acb_t z, slong prec);
static void bessel_slack(acb_t res, int kind, int scaled, const acb_t nu,
    const acb_t z, slong prec, slong slack);

/* (in the main loop of bessel(): an attempt at the working precision wp
   which has fallen short of the accuracy to accept by a known number
   of bits) */
/* (the integration, if it has not been tried and is not expected to
   cost more than the attempt which would come next) */
#define TRY_INTEGRATION_IF(next_cost) \
    do { \
        if (int_ok && !int_tried && !inexact && c_int <= (next_cost)) \
        { \
            int_tried = 1; \
            if (bessel_note('i', prec) && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, prec, flags)) \
            { \
                int_done = 1; \
                keep_best(best, &best_acc, t); \
                if (best_acc >= accept) \
                    goto done; \
            } \
        } \
    } while (0)

/* (after the integration on inexact input balls, which as a rule gives
   the image of the balls about as well as anything: where its result
   falls far short of the target, the corners of the box where the
   function is monotone, and the evaluation at the midpoints, once;
   e^(-x) I_nu(x) at nu ~ 1.3 10^6, x ~ 1.4 10^12 on balls of radius
   2^-512 lost the 41 bits of e^(-x) applied to the balls, which the
   midpoint with the derivative of the scaled function does not) */
#define AFTER_INTEGRATION_INEXACT() \
    do { \
        if (best_acc < accept - 8 && monotone_applicable(kind, scaled, nu, z)) \
        { \
            if (monotone_route(t, kind, scaled, nu, z, mprec, prec)) \
                keep_best(best, &best_acc, t); \
        } \
        if (best_acc < accept - 8 && !mid_tried) \
        { \
            mid_tried = 1; \
            if (midpoint_route_ode(t, &mid_failed, kind, scaled, nu, z, zn, mprec)) \
                keep_best(best, &best_acc, t); \
            if (best_acc < accept - 8 && !acb_is_exact(nu)) \
            { \
                midpoint_route(t, &mid_failed, kind, scaled, nu, z, mprec); \
                keep_best(best, &best_acc, t); \
            } \
        } \
    } while (0)

#define NOTE_ATTEMPT() \
    do { \
        if (!inexact && acb_is_finite(t)) \
        { \
            slong a__ = acb_rel_accuracy_bits(t); \
            if (a__ > 0 && a__ < accept) \
                need_wp = FLINT_MIN(need_wp, wp + (accept - a__) + 20); \
        } \
    } while (0)
static void
method_series(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong wp)
{
    bessel_note('s', wp);

    switch (kind)
    {
        case KIND_J: acb_hypgeom_bessel_j_0f1(res, nu, z, wp); break;
        case KIND_I: acb_hypgeom_bessel_i_0f1(res, nu, z, scaled, wp); break;
        case KIND_K: acb_hypgeom_bessel_k_0f1(res, nu, z, scaled, wp); break;
        default: acb_hypgeom_bessel_y_nointegration(res, nu, z, wp); break;
    }
}

static void
method_asymp(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong wp)
{
    bessel_note('a', wp);

    acb_t h1, h2;

    /* (Y for real nu and z > 0: the imaginary part of H1, one expansion
       instead of those of H1 and H2) */
    if (kind == KIND_Y && acb_is_real(nu) && acb_is_real(z)
        && arb_is_positive(acb_realref(z)))
    {
        acb_init(h1);
        acb_hypgeom_bessel_h1_asymp(h1, nu, z, wp);
        acb_set_arb(res, acb_imagref(h1));
        acb_clear(h1);
        return;
    }

    switch (kind)
    {
        case KIND_J: acb_hypgeom_bessel_j_asymp(res, nu, z, wp); break;
        case KIND_I: acb_hypgeom_bessel_i_asymp(res, nu, z, scaled, wp); break;
        case KIND_K: acb_hypgeom_bessel_k_asymp(res, nu, z, scaled, wp); break;
        default:
            acb_init(h1);
            acb_init(h2);
            acb_hypgeom_bessel_h1_asymp(h1, nu, z, wp);
            acb_hypgeom_bessel_h2_asymp(h2, nu, z, wp);
            acb_sub(res, h1, h2, wp);
            acb_div_onei(res, res);
            acb_mul_2exp_si(res, res, -1);
            acb_clear(h1);
            acb_clear(h2);
    }
}

static void
method_nointegration(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong wp)
{
    bessel_note('n', wp);

    switch (kind)
    {
        case KIND_J: acb_hypgeom_bessel_j_nointegration(res, nu, z, wp); break;
        case KIND_I: _acb_hypgeom_bessel_i_nointegration(res, nu, z, scaled, wp); break;
        case KIND_K: _acb_hypgeom_bessel_k_nointegration(res, nu, z, scaled, wp); break;
        default: acb_hypgeom_bessel_y_nointegration(res, nu, z, wp); break;
    }
}

/* A precision at which acb_exp of exp(x + iy) does not give up for
   exact x (arb_exp gives up on |x| >= 2^(2 prec)): above half the
   exponent of x, up to the limit of _acb_hypgeom_bessel_extreme_bits. */
slong
_acb_hypgeom_exp_prec(const arb_t x, slong prec)
{
    slong e = arf_abs_bound_lt_2exp_si(arb_midref(x));

    if (e >= 2 * prec - 8 && e <= ACB_HYPGEOM_EXTREME_MAGLIM(prec))
        return FLINT_MAX(prec, e / 2 + 16);
    return prec;
}

/* The precision for the series and expansions of method_nointegration
   at arguments beyond the range of doubles.  For huge |z| ~ 2^E, the
   exponentials e^(+-z), e^(+-iz) need z to an absolute accuracy of
   2^-prec, that is E more bits (arb_exp gives up beyond 2^(2 prec)); for
   tiny |z| ~ 2^-E, the power z^nu = e^(nu log z) needs log2 |nu E| more
   bits.  Only where it helps: not for wide balls z (absolute radius of
   the size of 1 for huge z), and not for exponents beyond
   ACB_HYPGEOM_EXTREME_MAGLIM(prec) bits (the cap of arb's sin and cos),
   where the cost would grow with |log z| rather than the precision: the
   result is then the crude enclosure of the plain evaluation. */
slong
_acb_hypgeom_bessel_extreme_bits(const acb_t nu, const acb_t z, slong prec)
{
    slong lim = ACB_HYPGEOM_EXTREME_MAGLIM(prec), extra = 0;
    fmpz_t E, F;
    double num;

    if (!acb_is_finite(z) || acb_contains_zero(z) || !acb_is_finite(nu))
        return 0;

    fmpz_init(E);
    fmpz_init(F);

    /* |z| < 2^E */
    arf_abs_bound_lt_2exp_fmpz(E, arb_midref(acb_realref(z)));
    arf_abs_bound_lt_2exp_fmpz(F, arb_midref(acb_imagref(z)));
    if (arf_is_zero(arb_midref(acb_realref(z))) || (!arf_is_zero(arb_midref(acb_imagref(z))) && fmpz_cmp(F, E) > 0))
        fmpz_swap(E, F);

    num = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));

    /* e^(+-z): only if z is accurate to an absolute 1 */
    if (fmpz_sgn(E) > 0 && fmpz_cmp_si(E, 2 * prec) >= 0 && fmpz_cmp_si(E, lim) <= 0)
    {
        mag_t r;
        mag_init(r);
        mag_hypot(r, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));
        if (mag_cmp_2exp_si(r, 0) < 0)
            extra = fmpz_get_si(E);
        mag_clear(r);
    }

    /* z^nu, z^(-1/2): log2 |(|nu| + 1) log z| */
    fmpz_abs(E, E);
    if (fmpz_cmp_si(E, 64) >= 0 && isfinite(num) && num < 1e300)
        extra += fmpz_bits(E) + (slong) log2(num + 1.0) + 3;

    fmpz_clear(E);
    fmpz_clear(F);
    return FLINT_MIN(extra, lim);
}

static void
method_extreme(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec)
{
    bessel_note('x', prec);

    slong extra = _acb_hypgeom_bessel_extreme_bits(nu, z, prec);

    /* (Y and K of a large integer order at tiny z: the truncated limit
       formula; the finite sum of the full one has |nu| terms) */
    if ((kind == KIND_Y || kind == KIND_K) && acb_is_int(nu)
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 0) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), 0) < 0
        && _acb_hypgeom_bessel_yk_int_order(res, kind, scaled, nu, z, prec + extra))
    {
        acb_set_round(res, res, prec);
        return;
    }

    method_nointegration(res, kind, scaled, nu, z, prec + extra);
    if (extra != 0)
        acb_set_round(res, res, prec);
}

/* an upper bound for the absolute value of e^{-z} (scaled I) or e^{z}
   (scaled K) over the ball z */
static void
scale_factor_bound(mag_t bound, int kind, const acb_t z)
{
    arb_t r;

    arb_init(r);
    if (kind == KIND_I)
        arb_neg(r, acb_realref(z));
    else
        arb_set(r, acb_realref(z));
    arb_exp(r, r, MAG_BITS);
    arb_get_mag(bound, r);
    arb_clear(r);
}

/* the radius of an enclosure, as a single magnitude */
static void
enclosure_rad(mag_t r, const acb_t x)
{
    mag_hypot(r, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
}

/* replace best by cand if cand is more informative */
static void
keep_best(acb_t best, slong * best_acc, const acb_t cand)
{
    slong a;

    if (!acb_is_finite(cand))
        return;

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

/* the propagated error sup |dF/dz| rz + sup |dF/dnu| rnu (for the
   scaled functions, e^{-+z} F has z-derivative e^{-+z} (F' -+ F)) */
static void
propagated_error(mag_t err, const mag_t Dz, const mag_t Dnu, const mag_t M,
    int kind, int scaled, const acb_t nu, const acb_t z)
{
    mag_t rr, D;

    mag_init(rr);
    mag_init(D);
    mag_zero(err);

    if (!acb_is_exact(z))
    {
        mag_set(D, Dz);
        if (scaled)
            mag_add(D, D, M);
        enclosure_rad(rr, z);
        mag_mul(rr, rr, D);
        mag_add(err, err, rr);
    }

    if (!acb_is_exact(nu))
    {
        enclosure_rad(rr, nu);
        mag_mul(rr, rr, Dnu);
        mag_add(err, err, rr);
    }

    if (scaled)
    {
        scale_factor_bound(rr, kind, z);
        mag_mul(err, err, rr);
    }

    mag_clear(rr);
    mag_clear(D);
}

/* Evaluation at the input midpoints (at precision mprec) with the
   propagated error sup |dF/dz| rz + sup |dF/dnu| rnu added from the
   bounds along the steepest-descent contour; res is set to the
   enclosure, or to an indeterminate value on failure, and *mid_failed
   is set if the midpoint value has no relative accuracy (then neither
   has anything else). */
static void
midpoint_route(acb_t res, int * mid_failed, int kind, int scaled,
    const acb_t nu, const acb_t z, slong mprec)
{
    bessel_note('p', mprec);

    mag_t Dz, Dnu, M, err;
    acb_t numid, zmid;

    mag_init(Dz);
    mag_init(Dnu);
    mag_init(M);
    mag_init(err);
    acb_init(numid);
    acb_init(zmid);

    acb_get_mid(numid, nu);
    acb_get_mid(zmid, z);

    /* (scaled functions with both inputs inexact: the function at the
       midpoint of nu on the ball z, whose methods see the derivative of
       the scaled function, e^(-+z) (F' -+ F), plus the error from nu;
       the bound (|F'| + |F|) for the former from the contour loses the
       cancellation of F' and F, log2 |z| bits for e^(-x) I_nu(x) at
       large x) */
    if (scaled && !acb_is_exact(z) && !acb_is_exact(nu))
    {
        bessel(res, kind, scaled, numid, z, mprec);
        *mid_failed = !acb_is_finite(res) || acb_rel_accuracy_bits(res) <= 0;

        if (!*mid_failed && _acb_hypgeom_bessel_integration_bounds(M, Dz, Dnu, kind, nu, z))
        {
            enclosure_rad(err, nu);
            mag_mul(err, err, Dnu);
            scale_factor_bound(M, kind, z);
            mag_mul(err, err, M);
            acb_add_error_mag(res, err);
        }
        else
            acb_indeterminate(res);
    }
    else
    {
        bessel(res, kind, scaled, numid, zmid, mprec);

        *mid_failed = !acb_is_finite(res) || acb_rel_accuracy_bits(res) <= 0;

        if (!*mid_failed && _acb_hypgeom_bessel_integration_bounds(M, Dz, Dnu, kind, nu, z))
        {
            propagated_error(err, Dz, Dnu, M, kind, scaled, nu, z);
            acb_add_error_mag(res, err);
        }
        else
            acb_indeterminate(res);
    }

    mag_clear(Dz);
    mag_clear(Dnu);
    mag_clear(M);
    mag_clear(err);
    acb_clear(numid);
    acb_clear(zmid);
}

/* Real nu and positive z, for I and K: the functions are monotone in
   both variables [DLMF 10.37]: I_nu(x) is increasing in x and
   decreasing in nu >= 0, and K_nu(x) is decreasing in x, even in nu and
   increasing in nu >= 0; so is e^x K_nu(x) = int_0^inf e^(-x (cosh t - 1))
   cosh(nu t) dt.  (e^(-x) I_nu(x) is not monotone in x: only with an
   exact z.)  The range of the function over the input box is then the
   interval between its values at two corners, which are computed with
   exact input: the optimal enclosure, whatever the size of the box.
   The corners are rounded outwards to mprec bits. */
#define MONOTONE_MAX_ACC 64

static int
monotone_applicable(int kind, int scaled, const acb_t nu, const acb_t z)
{
    if (kind != KIND_I && kind != KIND_K)
        return 0;
    if (!acb_is_real(nu) || !acb_is_real(z) || !arb_is_positive(acb_realref(z)))
        return 0;
    if (kind == KIND_I && !arb_is_nonnegative(acb_realref(nu)))
        return 0;
    if (kind == KIND_I && scaled && !acb_is_exact(z))
        return 0;
    return 1;
}

static int
monotone_route(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong mprec, slong prec)
{
    bessel_note('m', mprec);

    arf_t nl, nh, zl, zh;
    acb_t a, b, lo, hi;
    mag_t t;
    int ok, pass;

    arf_init(nl); arf_init(nh); arf_init(zl); arf_init(zh);
    acb_init(a); acb_init(b); acb_init(lo); acb_init(hi);

    arb_get_lbound_arf(zl, acb_realref(z), mprec);
    arb_get_ubound_arf(zh, acb_realref(z), mprec);
    arb_get_lbound_arf(nl, acb_realref(nu), mprec);
    arb_get_ubound_arf(nh, acb_realref(nu), mprec);

    if (kind == KIND_K)
    {
        /* |nu| */
        if (arf_sgn(nh) < 0)
        {
            arf_swap(nl, nh);
            arf_neg(nl, nl);
            arf_neg(nh, nh);
        }
        else if (arf_sgn(nl) < 0)
        {
            arf_neg(nl, nl);
            arf_max(nh, nh, nl);
            arf_zero(nl);
        }
    }

    ok = arf_sgn(zl) > 0 && arf_sgn(nl) >= 0 && arf_is_finite(zh) && arf_is_finite(nh);

    mag_init(t);

    /* (once more with the full precision if the range is narrower
       than the accuracy of the input suggests) */
    for (pass = 0; pass < 2 && ok; pass++)
    {
        /* the largest value: I at (nl, zh), K at (nh, zl) */
        arb_set_arf(acb_realref(a), (kind == KIND_I) ? nl : nh);
        arb_set_arf(acb_realref(b), (kind == KIND_I) ? zh : zl);
        bessel(hi, kind, scaled, a, b, mprec);
        arb_set_arf(acb_realref(a), (kind == KIND_I) ? nh : nl);
        arb_set_arf(acb_realref(b), (kind == KIND_I) ? zl : zh);
        bessel(lo, kind, scaled, a, b, mprec);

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

    if (!ok)
        acb_indeterminate(res);

    arf_clear(nl); arf_clear(nh); arf_clear(zl); arf_clear(zh);
    acb_clear(a); acb_clear(b); acb_clear(lo); acb_clear(hi);
    return ok;
}

/* a bound for |J_nu(z)| or |I_nu(z)| (or e^(-z) I_nu(z)) for nu in the
   box nub with Re(nu) >= 0 and z in its ball, Re(z) > 0: the smaller of
   the bounds from Schlafli's and from Poisson's integrals (see below) */
static void
ji_bound_right(mag_t M, int kind, int scaled, const acb_t nub, const acb_t z)
{
    mag_t A, t, u;
    acb_t w, v;
    arb_t x, y;
    arf_t xl;

    mag_init(A); mag_init(t); mag_init(u);
    acb_init(w); acb_init(v);
    arb_init(x); arb_init(y);
    arf_init(xl);

    /* Schlafli */
    arb_get_lbound_arf(xl, acb_realref(z), 30);
    arb_set_arf(x, xl);                               /* Re z, below */
    arb_get_lbound_arf(xl, acb_realref(nub), 30);
    arb_add_arf(x, x, xl, 30);
    arb_const_pi(y, 30);
    arb_mul(x, x, y, 30);
    arb_get_mag_lower(t, x);
    mag_one(u);
    mag_div(A, u, t);                                 /* 1 / (pi (Re z + Re nu)) */

    arb_get_mag(t, acb_imagref(nub));
    arf_set_mag(xl, t);
    arb_set_arf(x, xl);
    arb_mul(x, x, y, 30);                             /* pi |Im nu| */
    arb_cosh(y, x, 30);
    arb_get_mag(u, y);                                /* cosh(pi Im nu) */

    if (kind == KIND_J)
    {
        mag_mul(A, A, u);
        arb_get_mag(t, acb_imagref(z));
        arf_set_mag(xl, t);
        arb_add_arf(x, x, xl, 30);
        arb_cosh(y, x, 30);
        arb_get_mag(t, y);
        mag_add(A, A, t);
    }
    else
    {
        if (scaled)
            mag_one(t);
        else
        {
            arb_exp(y, acb_realref(z), 30);
            arb_get_mag(t, y);
        }
        mag_add(A, A, t);
        mag_mul(A, A, u);
    }

    /* Poisson */
    acb_mul_2exp_si(w, z, -1);
    acb_pow(w, w, nub, 30);
    acb_get_mag(M, w);
    arb_set_d(x, 0.5);
    arb_add(x, x, acb_realref(nub), 30);
    arb_gamma(y, x, 30);
    arb_get_mag(t, y);
    mag_mul(M, M, t);
    arb_add_ui(x, acb_realref(nub), 1, 30);
    arb_rgamma(y, x, 30);
    arb_get_mag(t, y);
    mag_mul(M, M, t);
    acb_set_d(v, 0.5);
    acb_add(v, v, nub, 30);
    acb_rgamma(v, v, 30);
    acb_get_mag(t, v);
    mag_mul(M, M, t);
    if (kind == KIND_J)
    {
        arb_get_mag(t, acb_imagref(z));
        mag_exp(t, t);
        mag_mul(M, M, t);
    }
    else if (!scaled)
    {
        arb_exp(y, acb_realref(z), 30);
        arb_get_mag(t, y);
        mag_mul(M, M, t);
    }

    mag_min(M, M, A);

    mag_clear(A); mag_clear(t); mag_clear(u);
    acb_clear(w); acb_clear(v);
    arb_clear(x); arb_clear(y);
    arf_clear(xl);
}

/* the same for a box nub anywhere, by the recurrences
   J_nu = (2 (nu + 1) / z) J_{nu+1} - J_{nu+2},
   I_nu = (2 (nu + 1) / z) I_{nu+1} + I_{nu+2}
   from the boxes shifted to the right half plane (not too far) */
static void
ji_bound(mag_t M, int kind, int scaled, const acb_t nub, const acb_t z)
{
    arf_t lo;
    slong n, j;

    if (arb_is_nonnegative(acb_realref(nub)))
    {
        ji_bound_right(M, kind, scaled, nub, z);
        return;
    }

    arf_init(lo);
    arb_get_lbound_arf(lo, acb_realref(nub), 30);
    arf_neg(lo, lo);
    arf_ceil(lo, lo);

    if (arf_cmp_si(lo, 40) > 0)
        mag_inf(M);
    else
    {
        mag_t M1, M2, c;
        acb_t s, q;

        mag_init(M1); mag_init(M2); mag_init(c);
        acb_init(s); acb_init(q);

        n = arf_get_si(lo, ARF_RND_CEIL);

        acb_add_si(s, nub, n + 1, 60);
        ji_bound_right(M2, kind, scaled, s, z);
        acb_add_si(s, nub, n, 60);
        ji_bound_right(M1, kind, scaled, s, z);

        /* M1, M2: for nub + j + 1 and nub + j + 2 */
        for (j = n - 1; j >= 0; j--)
        {
            acb_add_si(s, nub, j + 1, 60);
            acb_mul_2exp_si(s, s, 1);
            acb_div(q, s, z, 30);
            acb_get_mag(c, q);
            mag_mul(c, c, M1);
            mag_add(c, c, M2);
            mag_set(M2, M1);
            mag_set(M1, c);
        }

        mag_set(M, M1);

        mag_clear(M1); mag_clear(M2); mag_clear(c);
        acb_clear(s); acb_clear(q);
    }

    arf_clear(lo);
}

/* An inexact nu, cheaply.  The functions are entire in the order: with
   M a bound for |F(nu', z)| on the disk |nu' - m| <= R around the
   midpoint m of nu, for z in its ball, Cauchy's estimates give
   |F''| <= 2 M / (R - rho)^2 on the disk of radius rho, and so for nu
   in its ball (of radius r) and a step h,

       |F(nu, z) - F(m, z)| <= r |F'(m, z)| + r^2 M / (R - r)^2,
       |F'(m, z)| <= |F(m + h, z) - F(m, z)| / h + h M / (R - h)^2.

   The functions F(m, z) and F(m + h, z) are enclosed on the ball z by
   the methods for an exact order.  With h well below R and r well
   below h, the bound is r |F'(m, z)| up to terms of higher order: of
   the size of the true variation, even with a poor M.  For a wider
   ball nu, the estimate of the first order r M / (R - r) is used.
   The bounds for |F| are those of the integral representations, for
   Re(z) > 0 [DLMF 10.9.4, 10.9.6, 10.32.2, 10.32.4, 10.32.9]:

       |J_nu(z)| <= cosh(|Im z| + pi |Im nu|) + cosh(pi Im nu) / (pi (Re z + Re nu)),
       |I_nu(z)| <= cosh(pi Im nu) (e^(Re z) + 1 / (pi (Re z + Re nu)))

   (Re(nu) >= 0: the integrals of Schlafli's type, with sinh t >= t
   and cosh t >= t; other orders by the recurrences, see ji_bound),
   which are of the right size where the argument dominates,

       |J_nu(z)|, |I_nu(z)| <= |(z/2)^nu| E Gamma(Re nu + 1/2)
                                / (|Gamma(nu + 1/2)| Gamma(Re nu + 1)),

   E = e^|Im z| and e^(Re z) respectively (Poisson's integral), which
   is where the order dominates, and

       |K_nu(z)| <= K_{|Re nu|}(Re z),
       |Y_nu(z)| <= cosh(|Im z| + pi |Im nu|)
                    + (2 / pi) (1 + cosh(pi Im nu)) e^(Re z) K_{|Re nu|}(Re z)

   (for Y [DLMF 10.9.3], with e^(sigma t) <= 2 cosh(sigma t) and
   sinh t >= cosh t - 1).

   Between these regimes the bounds are poor, which matters for wide
   balls only: the result is checked by the caller, which then turns
   to the bounds along the steepest-descent contours. */
static int
midpoint_route_cauchy(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z,
    double num, double zn, slong mprec)
{
    bessel_note('c', mprec);

    mag_t r, R, M, A, t, u, h, hlo;
    acb_t numid, nub, w, v, dd;
    arb_t x, y;
    arf_t xl;
    double Rd;
    slong k = 12;
    int status = 0;
    int ok, second;

    acb_indeterminate(res);

    if (acb_is_exact(nu) || !arb_is_positive(acb_realref(z)))
        return 0;

    mag_init(r); mag_init(R); mag_init(M); mag_init(A); mag_init(t); mag_init(u); mag_init(h); mag_init(hlo);
    acb_init(numid); acb_init(nub); acb_init(w); acb_init(v); acb_init(dd);
    arb_init(x); arb_init(y);
    arf_init(xl);

    acb_get_mid(numid, nu);

    /* R: a power of two of the size of the inverse logarithmic
       derivative */
    Rd = fmin(0.25, 1.0 / (1.0 + fabs(log(2.0 * (num + 1.0)) - log(fmax(zn, 1e-300)))));
    ok = (Rd > 1e-30);
    if (ok)
        mag_set_ui_2exp_si(R, 1, (slong) floor(log2(Rd)));
    enclosure_rad(r, nu);
    mag_mul_2exp_si(t, r, 2);
    ok = ok && (mag_cmp(t, R) <= 0);

    /* the disk, in a box */
    acb_set(nub, numid);
    arb_add_error_mag(acb_realref(nub), R);
    arb_add_error_mag(acb_imagref(nub), R);

    if (ok && (kind == KIND_K || kind == KIND_Y))
    {
        /* K_{sigma}(x) at the largest |Re nu'| and the smallest Re z */
        arb_get_mag(t, acb_realref(nub));
        arf_set_mag(xl, t);
        arb_set_arf(acb_realref(w), xl);
        arb_zero(acb_imagref(w));
        arb_get_lbound_arf(xl, acb_realref(z), 30);
        arb_set_arf(acb_realref(v), xl);
        arb_zero(acb_imagref(v));
        ok = arf_sgn(xl) > 0;
        if (ok)
        {
            bessel(w, KIND_K, scaled || kind == KIND_Y, w, v, 30);
            ok = acb_is_finite(w);
            acb_get_mag(M, w);
        }

        if (ok && kind == KIND_Y)
        {
            /* cosh(|Im z| + pi |Im nu|) + (2 / pi) (1 + cosh(pi Im nu)) e^x K_sigma(x) */
            arb_const_pi(y, 30);
            arb_get_mag(t, acb_imagref(nub));
            arf_set_mag(xl, t);
            arb_mul_arf(x, y, xl, 30);
            arb_cosh(y, x, 30);
            arb_get_mag(u, y);
            mag_add_ui(u, u, 1);
            mag_mul(M, M, u);
            mag_set_d(u, 0.6367);          /* 2 / pi */
            mag_mul(M, M, u);
            arb_get_mag(t, acb_imagref(z));
            arf_set_mag(xl, t);
            arb_add_arf(x, x, xl, 30);
            arb_cosh(y, x, 30);
            arb_get_mag(t, y);
            mag_add(M, M, t);
        }
    }
    else if (ok)
        ji_bound(M, kind, scaled, nub, z);

    if (ok && mag_is_finite(M))
    {
        bessel(res, kind, scaled, numid, z, mprec);

        /* The step: a power of two, with h M / R^2 small compared to
           |F| / R (for a poor M, a smaller step: the difference then
           has fewer bits, but its error is multiplied by r / h), and
           8 r at least (so that the radii of the two values, which
           are multiplied by r / h, do no harm); R / 4 at most. */
        second = 0;
        if (acb_is_finite(res))
        {
            k = 12;

            acb_get_mag_lower(t, res);
            if (!mag_is_zero(t))
            {
                mag_div(u, M, t);
                mag_div(u, u, R);
                arf_set_mag(xl, u);
                k = 4 + arf_abs_bound_lt_2exp_si(xl);
                k = FLINT_MAX(k, 12);
                k = FLINT_MIN(k, 4 * mprec + 1000);
            }
            mag_mul_2exp_si(h, R, -k);
            mag_mul_2exp_si(t, r, 3);
            if (mag_cmp(t, h) > 0)
            {
                arf_set_mag(xl, t);
                mag_set_ui_2exp_si(h, 1, arf_abs_bound_lt_2exp_si(xl));
            }
            mag_mul_2exp_si(t, R, -2);
            second = (mag_cmp(h, t) <= 0);
        }

        if (second)
        {
            /* the second point m' = m + h, rounded: with the bounds
               hlo <= |m' - m| <= h */
            slong wp2 = mprec + k + 200;

            arf_set_mag(xl, h);
            arb_add_arf(acb_realref(w), acb_realref(numid), xl, wp2);
            arb_set(acb_imagref(w), acb_imagref(numid));
            acb_get_mid(w, w);
            acb_sub(dd, w, numid, wp2);
            acb_get_mag(h, dd);
            acb_get_mag_lower(hlo, dd);
            mag_mul_2exp_si(t, R, -2);
            second = !mag_is_zero(hlo) && (mag_cmp(h, t) <= 0);
            if (second)
                acb_set(numid, w);
        }

        if (second)
        {
            /* (its error is multiplied by r / h: fewer bits will do) */
            {
                slong p2 = mprec;

                if (!mag_is_zero(r))
                {
                    arf_set_mag(xl, r);
                    p2 = arf_abs_bound_lt_2exp_si(xl);
                    arf_set_mag(xl, hlo);
                    p2 = mprec - (arf_abs_bound_lt_2exp_si(xl) - p2) + 20;
                    p2 = FLINT_MAX(p2, 40);
                    p2 = FLINT_MIN(p2, mprec);
                }
                bessel(w, kind, scaled, numid, z, p2);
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

    mag_clear(r); mag_clear(R); mag_clear(M); mag_clear(A); mag_clear(t); mag_clear(u); mag_clear(h); mag_clear(hlo);
    acb_clear(numid); acb_clear(nub); acb_clear(w); acb_clear(v); acb_clear(dd);
    arb_clear(x); arb_clear(y);
    arf_clear(xl);
    return status;
}

/* An inexact nu: whether an enclosure res of the function on the input
   balls is about as good as possible, that is, whether its radius is
   at most 2^bits times r |dF/dnu| at the midpoints, the radius of the
   image of the ball nu to the first order.  The derivative is estimated
   from below by a difference quotient with a step h between r and the
   scale on which the function varies, with one more function value at
   a low precision (plain: by the series or the expansion without more
   ado).  (An estimate: it decides whether to look for a better
   enclosure, nothing else.) */
static int
nu_enclosure_is_tight(const acb_t res, int kind, int scaled, const acb_t nu,
    const acb_t z, double num, double zn, int real_case, int bits, int plain)
{
    acb_t nu2, zm, w;
    mag_t r, h, u, v;
    arf_t x;
    double Rd;
    slong e;
    int tight = 0;

    if (!acb_is_finite(res) || acb_is_exact(nu))
        return 0;

    Rd = fmin(0.25, 1.0 / (1.0 + fabs(log(2.0 * (num + 1.0)) - log(fmax(zn, 1e-300)))));
    if (!(Rd > 1e-30))
        return 0;

    acb_init(nu2); acb_init(zm); acb_init(w);
    mag_init(r); mag_init(h); mag_init(u); mag_init(v);
    arf_init(x);

    /* h = 2^e: 2^(-14) of the scale, and 2^6 r at least */
    e = (slong) floor(log2(Rd)) - 14;
    enclosure_rad(r, nu);
    mag_mul_2exp_si(u, r, 6);
    mag_set_ui_2exp_si(h, 1, e);
    if (mag_cmp(u, h) > 0)
    {
        arf_set_mag(x, u);
        e = arf_abs_bound_lt_2exp_si(x);
        mag_set_ui_2exp_si(h, 1, e);
    }

    /* (the midpoint plus h, with the bits that this takes, unless the
       step is negligible compared to the order: an exact sum with an
       order such as 10^(-10^13) + 10^13 i would need 10^14 bits, which
       overflow the shifts of the arithmetic on 32-bit systems) */
    if (e <= (slong) floor(log2(Rd)) - 4)
    {
        arf_srcptr m = arb_midref(acb_realref(nu));
        slong E = arf_is_zero(m) ? e : arf_abs_bound_lt_2exp_si(m);

        if (E > e + 4000)
            goto cleanup;

        acb_get_mid(nu2, nu);
        acb_get_mid(zm, z);
        arf_set_mag(x, h);
        arb_add_arf(acb_realref(nu2), acb_realref(nu2), x, FLINT_MAX(E - e, 0) + 128);

        if (plain)
        {
            method_nointegration(w, kind, scaled, nu2, zm, 50);
            if (!acb_is_finite(w) || acb_rel_accuracy_bits(w) < 30)
                plain = 0;
        }
        if (!plain)
            bessel(w, kind, scaled, nu2, zm, 40);

        if (acb_is_finite(w))
        {
            acb_sub(w, w, res, 60);
            if (real_case)
            {
                arb_get_mag_lower(v, acb_realref(w));
                mag_set(u, arb_radref(acb_realref(res)));
            }
            else
            {
                acb_get_mag_lower(v, w);
                enclosure_rad(u, res);
            }
            /* rad <= 2^bits r |w - res| / h */
            mag_mul_lower(v, v, r);
            mag_mul_2exp_si(v, v, bits - e);
            tight = (mag_cmp(u, v) <= 0);
        }
    }

cleanup:
    acb_clear(nu2); acb_clear(zm); acb_clear(w);
    mag_clear(r); mag_clear(h); mag_clear(u); mag_clear(v);
    arf_clear(x);

    return tight;
}

/* Evaluation at the midpoint of z for exact nu, with the propagated
   error r sup |g'| bounded through the differential equation.  The
   function g (J, Y, I, K, or e^{sigma z} times I or K with sigma = -1,
   +1 for the scaled functions) satisfies

       g'' = a g' - b g,    a = 2 sigma - 1/z,
                            b = 1 - nu^2/z^2             (J, Y)
                            b = sigma^2 - 1 - nu^2/z^2 - sigma/z      (I, K)

   (sigma = 0 for the functions which are not scaled)

   so that v = (g, c g') for a constant c > 0 satisfies v' = A v with
   A = [[0, 1/c], [-c b, a]], and along the segment from the midpoint
   m to any point of the ball (of radius r)

       |v(z)| <= |v(m)| exp(r L),   L^2 = 1/c^2 + c^2 sup |b|^2 + sup |a|^2,

   whence |g'(z)| <= sqrt(|g(m)|^2 / c^2 + |g'(m)|^2) exp(r L).  The
   derivative at the midpoint is obtained from one more function value,
   g' = -+g_{nu+1} + (nu/z + sigma) g.  The constant c balances the two
   components (c ~ |b|^(-1/2)), and is increased where |g'| is small
   compared to |g| as far as the exponential factor allows.  This
   costs little more than the evaluation at the midpoint, and the
   bound is within a small factor of |g'(m)| unless the ball is so
   wide that nothing can be said anyway (or unless g' nearly vanishes
   at the midpoint).  Returns 0 if not applicable, and 2 if the bound
   is within a factor four of r |g'(m)|, so that the enclosure is about
   as good as possible; *mid_failed is set if the midpoint value has no
   relative accuracy. */
static int
ode_nu_out_of_range(const acb_t nu)
{
    return (arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), -1000) < 0
            && !arb_is_zero(acb_realref(nu)))
        || (arf_cmpabs_2exp_si(arb_midref(acb_imagref(nu)), -1000) < 0
            && !arb_is_zero(acb_imagref(nu)))
        || arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 1000) > 0
        || arf_cmpabs_2exp_si(arb_midref(acb_imagref(nu)), 1000) > 0;
}

/* the segments must not cross the branch cut */
static int
ode_segments_ok(int kind, const acb_t nu, const acb_t z)
{
    return arb_is_positive(acb_realref(z)) || !arb_contains_zero(acb_imagref(z))
        || ((kind == KIND_J || kind == KIND_I) && acb_is_int(nu));
}

static int
ode_applicable(int kind, const acb_t nu, const acb_t z)
{
    /* (nu + 1 must be exact) */
    if (!acb_is_exact(nu) || acb_bits(nu) > 1000 || ode_nu_out_of_range(nu))
        return 0;

    return ode_segments_ok(kind, nu, z);
}

/* Also for a narrow ball nu, with z inexact (the value at the midpoint
   of z on the ball nu, and nu + 1 with the same radius; the bound of the
   coefficients is over both balls): used for the scaled functions, whose
   derivative e^(-+z) (F' -+ F) the bounds from the contour do not see
   (see midpoint_route). */
static int
ode_applicable_nu_ball(int kind, const acb_t nu, const acb_t z)
{
    if (acb_is_exact(nu) || acb_is_exact(z) || acb_rel_one_accuracy_bits(nu) < 16
        || ode_nu_out_of_range(nu) || acb_contains_int(nu))
        return 0;

    return ode_segments_ok(kind, nu, z);
}

/* g'(m) to lp bits from an enclosure g0 of g(m) and one more function
   value, g' = -+g_{nu+1} + (nu/z + sigma) g (plain: by the series or
   the expansion without more ado, where the caller knows that these
   are cheap).  For Y and K at an integer order, whose limit formulas
   are expensive at any precision, g_{nu+1} is obtained from the
   Wronskians [DLMF 10.5.2, 10.28.2]

       J_{nu+1} Y_nu - J_nu Y_{nu+1} = 2 / (pi z),
       I_nu K_{nu+1} + I_{nu+1} K_nu = 1 / z

   (which also hold for e^(-z) I and e^z K) unless J_nu(m) or I_nu(m)
   is too small for that. */
static void
ode_derivative(acb_t g1, int kind, int scaled, const acb_t nu, const acb_t zm,
    const acb_t g0, slong lp, int plain)
{
    acb_t nu1, t, u;
    int sigma = scaled ? ((kind == KIND_I) ? -1 : 1) : 0;
    int done = 0;

    acb_init(nu1);
    acb_init(t);
    acb_init(u);

    /* (exactly, unless the real part of nu is so small that this takes
       more than a few thousand bits: then a ball, on which the function
       is evaluated as well) */
    if (arf_is_zero(arb_midref(acb_realref(nu)))
            || arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), -4000) >= 0)
        acb_add_ui(nu1, nu, 1, ARF_PREC_EXACT);
    else
        acb_add_ui(nu1, nu, 1, lp + 64);

    if ((kind == KIND_Y || kind == KIND_K) && acb_is_int(nu))
    {
        int other = (kind == KIND_Y) ? KIND_J : KIND_I;
        slong wp = lp + 20;

        bessel(t, other, scaled, nu, zm, wp);
        bessel(u, other, scaled, nu1, zm, wp);

        if (kind == KIND_Y)
        {
            /* (J_{nu+1} Y_nu - 2 / (pi z)) / J_nu */
            acb_mul(g1, u, g0, wp);
            acb_const_pi(u, wp);
            acb_mul(u, u, zm, wp);
            acb_mul_2exp_si(u, u, -1);
            acb_inv(u, u, wp);
            acb_sub(g1, g1, u, wp);
        }
        else
        {
            /* (1 / z - I_{nu+1} K_nu) / I_nu */
            acb_mul(g1, u, g0, wp);
            acb_inv(u, zm, wp);
            acb_sub(g1, u, g1, wp);
        }
        acb_div(g1, g1, t, wp);

        done = acb_is_finite(g1) && acb_rel_accuracy_bits(g1) >= 8;
    }

    if (!done && plain)
    {
        method_nointegration(g1, kind, scaled, nu1, zm, lp + 10);
        if (!acb_is_finite(g1) || acb_rel_accuracy_bits(g1) < 4)
            plain = 0;
    }
    if (!done && !plain)
        bessel(g1, kind, scaled, nu1, zm, lp);
    if (kind != KIND_I)
        acb_neg(g1, g1);
    acb_div(t, nu, zm, lp);
    acb_add_si(t, t, sigma, lp);
    acb_addmul(g1, t, g0, lp);

    acb_clear(nu1);
    acb_clear(t);
    acb_clear(u);
}

/* Whether an enclosure res of the function on the ball z (with an
   exact nu) is about as good as possible: its radius is at most 2^bits
   times r |g'(m)|, the radius of the image of the ball to the first
   order.  This costs one function value at a low precision. */
static int
ode_enclosure_is_tight(const acb_t res, int kind, int scaled, const acb_t nu,
    const acb_t z, double zn, int real_case, int bits, int plain)
{
    acb_t zm, g1;
    mag_t r, u, v;
    int tight = 0;

    if (!acb_is_finite(res) || !ode_applicable(kind, nu, z))
        return 0;

    acb_init(zm); acb_init(g1);
    mag_init(r); mag_init(u); mag_init(v);

    acb_get_mid(zm, z);
    ode_derivative(g1, kind, scaled, nu, zm, res, 20 + (slong) log2(2.0 + zn), plain);

    if (acb_is_finite(g1))
    {
        acb_get_mag_lower(v, g1);
        enclosure_rad(r, z);
        mag_mul_lower(v, v, r);
        mag_mul_2exp_si(v, v, bits);
        if (real_case)
            mag_set(u, arb_radref(acb_realref(res)));
        else
            enclosure_rad(u, res);
        tight = (mag_cmp(u, v) <= 0);
    }

    acb_clear(zm); acb_clear(g1);
    mag_clear(r); mag_clear(u); mag_clear(v);

    return tight;
}

/* The same without evaluating anything, for J and Y with real nu >= 0
   and z beyond the turning point: there the functions oscillate with
   the amplitudes M of the function and N of its derivative,

       M^2 = 2 / (pi sqrt(z^2 - nu^2)),   N^2 = 2 sqrt(z^2 - nu^2) / (pi z^2)

   to leading order [DLMF 10.18(iii)], and g'^2 / N^2 = 1 - g^2 / M^2:
   close to a zero of the function (|g| <= M / 2) the derivative is of
   the size of N, and the enclosure is as good as possible if its
   radius is within the given number of bits of r N.  (An estimate: it
   decides whether to look for a better enclosure, nothing else.) */
static int
oscillatory_enclosure_is_tight(const acb_t res, int kind, double nr, double zr,
    const acb_t z, int real_case, int bits)
{
    double s, M, N, rad, r, top;

    if (!real_case || !(kind == KIND_J || kind == KIND_Y) || !acb_is_finite(res)
        || !(nr >= 0.0 && zr > 0.0 && zr >= nr + cbrt(nr) && zr < 1e100))
        return 0;

    s = sqrt((zr - nr) * (zr + nr));
    M = sqrt(0.6366197723675814 / s);
    N = sqrt(0.6366197723675814 * s) / zr;

    rad = mag_get_d(arb_radref(acb_realref(res)));
    r = mag_get_d(arb_radref(acb_realref(z)));
    top = fabs(arf_get_d(arb_midref(acb_realref(res)), ARF_RND_UP)) + rad;

    return top <= 0.5 * M && rad <= ldexp(0.5 * r * N, bits);
}

static int
midpoint_route_ode(acb_t res, int * mid_failed, int kind, int scaled,
    const acb_t nu, const acb_t z, double zn, slong mprec)
{
    bessel_note('e', mprec);

    acb_t zm, g1, a, b, t;
    mag_t r, G0, G1, Q, L, cu, cl, u, v;
    double c, c0, c1, cap, Qd, rd, G0d, G1d;
    slong lp;
    int sigma, ok = 0, pass;

    if (!ode_applicable(kind, nu, z) && !(scaled && ode_applicable_nu_ball(kind, nu, z)))
        return 0;

    acb_init(zm); acb_init(g1);
    acb_init(a); acb_init(b); acb_init(t);
    mag_init(r); mag_init(G0); mag_init(G1); mag_init(Q); mag_init(L);
    mag_init(cu); mag_init(cl); mag_init(u); mag_init(v);

    sigma = scaled ? ((kind == KIND_I) ? -1 : 1) : 0;
    lp = 20 + (slong) log2(2.0 + zn);

    acb_get_mid(zm, z);

    /* The value at the midpoint: the error of the result will be
       r |g'(m)| at least, so that the first attempt of the methods for
       exact input will do wherever its error is small compared to
       that (close to a zero of the function, it does not have the
       relative accuracy which those methods aim at: there is no need
       to repeat it with more bits); otherwise once more, to the
       relative accuracy which is needed. */
    for (pass = 0; pass < 2; pass++)
    {
        /* (with an inexact nu, the value at the midpoint of z is the
           enclosure for the ball nu, which must be about as good as
           possible itself: no slack; e^z K_24.98(19.2) with both radii
           ~2^-28 at 64 bits came out with a relative radius of 2^-5
           from the first attempt, the attainable being 2^-28) */
        if (pass == 0)
            bessel_slack(res, kind, scaled, nu, zm, mprec, acb_is_exact(nu) ? mprec : 0);

        *mid_failed = !acb_is_finite(res) || acb_rel_accuracy_bits(res) <= 0;
        ok = 0;

        if (*mid_failed)
        {
            if (pass == 0 && acb_is_finite(res))
            {
                bessel(res, kind, scaled, nu, zm, mprec);
                continue;
            }
            goto cleanup;
        }

        /* g'(m) */
        ode_derivative(g1, kind, scaled, nu, zm, res, lp, 0);

        if (!acb_is_finite(g1))
            goto cleanup;

        acb_get_mag(G0, res);
        acb_get_mag(G1, g1);

        /* a and b on the ball */
        acb_inv(t, z, lp);
        acb_set_si(a, 2 * sigma);
        acb_sub(a, a, t, lp);
        acb_mul(b, nu, t, lp);
        acb_mul(b, b, b, lp);
        acb_neg(b, b);
        if (kind == KIND_J || kind == KIND_Y)
            acb_add_ui(b, b, 1, lp);
        else if (sigma == 1)
            acb_sub(b, b, t, lp);
        else if (sigma == -1)
            acb_add(b, b, t, lp);
        else
            acb_sub_ui(b, b, 1, lp);

        acb_get_mag(Q, b);
        enclosure_rad(r, z);

        Qd = mag_get_d(Q);
        rd = mag_get_d(r);
        G0d = mag_get_d(G0);
        G1d = mag_get_d(G1);

        c0 = (Qd > 0.0) ? 1.0 / sqrt(Qd) : 1e100;
        c1 = (G1d > 0.0) ? 8.0 * G0d / G1d : 1e100;
        cap = (rd * Qd > 0.0) ? 0.125 / (rd * Qd) : 1e100;
        c = fmax(c0, fmin(c1, cap));

        if (!(c >= 1e-100 && c <= 1e100) || !mag_is_finite(Q))
            goto cleanup;

        mag_set_d(cu, c);
        mag_set_d_lower(cl, c);

        /* L */
        mag_mul(u, cu, Q);
        mag_mul(L, u, u);
        mag_one(u);
        mag_div(u, u, cl);
        mag_mul(v, u, u);
        mag_add(L, L, v);
        acb_get_mag(v, a);
        mag_mul(v, v, v);
        mag_add(L, L, v);
        mag_sqrt(L, L);

        /* sqrt(G0^2 / c^2 + G1^2) exp(r L) r */
        mag_mul(u, u, G0);
        mag_hypot(u, u, G1);
        mag_mul(L, L, r);
        mag_exp(L, L);
        mag_mul(u, u, L);
        mag_mul(u, u, r);

        if (!mag_is_finite(u))
            goto cleanup;

        /* (the error of the value at the midpoint: at most a quarter
           of the bound, or as small as the precision allows) */
        enclosure_rad(v, res);
        mag_mul_2exp_si(v, v, 2);
        if (pass == 0 && mag_cmp(v, u) > 0 && acb_rel_accuracy_bits(res) < mprec - 8)
        {
            slong need;
            arf_t x;

            arf_init(x);
            acb_get_mag(v, res);
            mag_div(v, v, u);
            arf_set_mag(x, v);
            need = arf_abs_bound_lt_2exp_si(x) + 4;
            arf_clear(x);

            bessel_slack(res, kind, scaled, nu, zm, mprec,
                acb_is_exact(nu) ? FLINT_MAX(mprec - 8 - need, 0) : 0);
            continue;
        }

        acb_add_error_mag(res, u);
        acb_get_mag_lower(v, g1);
        mag_mul_lower(v, v, r);
        mag_mul_2exp_si(v, v, 2);
        ok = (mag_cmp(u, v) <= 0) ? 2 : 1;
        break;
    }

cleanup:
    acb_clear(zm); acb_clear(g1);
    acb_clear(a); acb_clear(b); acb_clear(t);
    mag_clear(r); mag_clear(G0); mag_clear(G1); mag_clear(Q); mag_clear(L);
    mag_clear(cu); mag_clear(cl); mag_clear(u); mag_clear(v);

    return ok;
}

/* The estimates on which the choice of method is based.  All of this
   is heuristic, in double precision: it decides which method is tried
   first and with how many guard bits, and nothing else; every result
   is verified a posteriori. */
typedef struct
{
    double num, zn;     /* |nu|, |z| */
    double nr, ni, zr, zi;
    double lz, az;      /* log |z/2|, arg z */
    double nser;        /* index of the largest term of the series for J and I */
    double xi;          /* Re(xi) of the Debye approximations (see below; 0 for small orders) */
    double eta;         /* Re(eta) for I and K with a complex order (see _acb_hypgeom_bessel_debye_eta_re) */
    int have_eta;
    double cancel;      /* bits lost by the series to cancellation */
    double cancel_pos, cancel_neg;  /* for Y at noninteger order (see series_cancellation) */
    double areach;      /* bits which the asymptotic expansion can reach */
    double aloss;       /* bits lost by the asymptotic expansion */
    double asumloss;    /* the part of aloss from terms beyond the sum
                           (not the rounding of the phase of J and Y),
                           which also inflates the radii of the input */
    double apen;        /* bits by which its error bound exceeds the first omitted term */
    double apeak;       /* size of its largest term, in bits */
    int real;
    int intorder;
    int hp;             /* which cost model (see series_cost) */
    int shortin;        /* exact nu and z of at most 64 bits */
    slong hbits;        /* the bits of exact nu and z (WORD_MAX if inexact) */
}
bessel_model;

/* log Gamma(x) for x > 0, roughly (these estimates are evaluated on
   every call of the functions, so that their cost matters at low
   precision) */
static double
d_lgamma(double x)
{
    if (x < 8.0)
        return lgamma(x);
    return (x - 0.5) * log(x) - x + 0.9189385332046727 + 1.0 / (12.0 * x);
}

/* Re log Gamma(x + iy), roughly: Stirling's formula after shifting the
   argument to the right.  For x < 1/2, the reflection formula without
   the factor pi / sin(pi (x + iy)) unless regularize is zero: with
   regularize set, this is the size of Gamma away from its poles and
   zeros, which is what matters for the terms of a series at (or near)
   an integer order. */
static double
d_lgamma_re(double x, double y, int regularize)
{
    double s = 0.0, r2;

    if (x < 0.5)
    {
        s = -d_lgamma_re(1.0 - x, -y, 0);
        if (!regularize || fabs(y) > 0.5)
        {
            double sn = sin(3.14159265358979323846 * x);
            double ay = 3.14159265358979323846 * fabs(y);
            /* log |sin(pi (x + iy))| */
            s += 1.1447298858494002
                - ((ay > 20.0) ? ay - 0.6931471805599453
                               : 0.5 * log(fmax(sn * sn + sinh(ay) * sinh(ay), 1e-300)));
        }
        return s;
    }

    if (y == 0.0)
        return d_lgamma(x);

    while (x < 8.0)
    {
        s -= 0.5 * log(x * x + y * y);
        x += 1.0;
    }

    r2 = x * x + y * y;
    return s + (x - 0.5) * 0.5 * log(r2) - y * atan2(y, x) - x
        + 0.9189385332046727 + x / (12.0 * r2);
}

double
_acb_hypgeom_d_lgamma_re(double x, double y, int regularize)
{
    return d_lgamma_re(x, y, regularize);
}

/* Re(xi), xi = s - nu log((nu + s) / w), s = sqrt(nu^2 - w^2) on the
   branch continuous with s = nu at w = 0: the exponent of the
   leading-order (Debye) approximations, J_nu(w) ~ e^xi for |nu| > |w|
   and of size e^|Re xi| in the oscillatory region, Y_nu(w) of size
   e^|Re xi|, and I_nu(z) ~ e^xi, K_nu(z) ~ e^-xi with w = iz. */
double
_acb_hypgeom_bessel_debye_re(double nr, double ni, double wr, double wi)
{
    double qr, qi, m, sr, si, ur, ui, d;

    qr = (nr - ni) * (nr + ni) - (wr - wi) * (wr + wi);
    qi = 2.0 * (nr * ni - wr * wi);
    m = hypot(qr, qi);
    sr = sqrt(0.5 * fmax(m + qr, 0.0));
    si = sqrt(0.5 * fmax(m - qr, 0.0));
    if (qi < 0.0)
        si = -si;
    if (sr * nr + si * ni < 0.0)
    {
        sr = -sr;
        si = -si;
    }

    ur = nr + sr;
    ui = ni + si;
    m = hypot(ur, ui);
    if (!(m > 0.0))
        return sr;

    d = atan2(ui, ur) - atan2(wi, wr);
    if (d > 3.14159265358979323846)
        d -= 6.283185307179586;
    if (d < -3.14159265358979323846)
        d += 6.283185307179586;

    return sr - (nr * (log(m) - log(hypot(wr, wi))) - ni * d);
}

/* Re(eta), eta = s + nu log(z / (nu + s)), s = sqrt(nu^2 + z^2) with
   Re(s) >= 0: I_nu(z) ~ e^eta and K_nu(z) ~ e^(-eta) (up to algebraic
   factors) for Re(nu) >= 0 and |arg(z) - arg(nu)| < pi / 2 [DLMF
   10.41(iv)], which includes z > 0 with any order in the right
   half-plane and on the imaginary axis: K_{i tau}(x) is of the size
   e^(-pi tau / 2) for x <= tau.  (This is Re(xi) + pi Im(nu) / 2 with
   the xi above at w = i z, where the difference of the arguments in
   xi is not reduced.) */
double
_acb_hypgeom_bessel_debye_eta_re(double nr, double ni, double zr, double zi)
{
    double qr, qi, m, sr, si, ur, ui;

    qr = (nr - ni) * (nr + ni) + (zr - zi) * (zr + zi);
    qi = 2.0 * (nr * ni + zr * zi);
    m = hypot(qr, qi);
    sr = sqrt(0.5 * fmax(m + qr, 0.0));
    si = sqrt(0.5 * fmax(m - qr, 0.0));
    if (qi < 0.0)
        si = -si;

    ur = nr + sr;
    ui = ni + si;
    m = hypot(ur, ui);
    if (!(m > 0.0))
        return sr;

    return sr + nr * (log(hypot(zr, zi)) - log(m)) - ni * (atan2(zi, zr) - atan2(ui, ur));
}

/* log of the absolute value of the k-th term (z/2)^(2k +- nu) /
   (k! Gamma(k +- nu + 1)) of the series for J and I (sign = 1) or of
   the series with -nu which Y and K also need (sign = -1) */
static double
series_log_term(const bessel_model * B, double k, int sign)
{
    return 2.0 * k * B->lz + sign * (B->nr * B->lz - B->ni * B->az) - d_lgamma(k + 1.0)
        - d_lgamma_re(k + 1.0 + sign * B->nr, sign * B->ni, 1);
}

/* x - y for logarithms x, y which may be large (|nu| log |nu| for large
   orders): less the rounding errors of their evaluation in double
   precision, which are not cancellation */
static double
_log_diff(double x, double y)
{
    return x - y - 1e-13 * (fabs(x) + fabs(y));
}

/* The cancellation (in bits) which the series must absorb through its
   working precision: the largest term relative to the function, whose
   size is estimated by the Debye approximations (so that this also
   accounts for J being exponentially small beyond the turning point,
   where the alternating series loses twice the growth of its terms,
   and for the series of K and Y with large orders, which do not cancel
   as long as their terms decrease). */
static double
series_cancellation(int kind, bessel_model * B)
{
    double zre = fabs(B->zr), zim = fabs(B->zi), num = B->num, zn = B->zn;
    double cancel, lmax, lfun, x;

    /* the classical estimates: the terms grow to about e^|z|, while J
       and Y are of size e^|Im z|, I of size e^|Re z| and K of size
       e^(-Re z) */
    if (kind == KIND_K)
        cancel = 1.45 * (zn + B->zr);
    else
        cancel = 1.45 * (zn - ((kind == KIND_I) ? zre : zim));

    B->cancel_pos = B->cancel_neg = cancel;

    /* (the terms of the series for J and I decrease from the first one) */
    if ((kind == KIND_J || kind == KIND_I) && B->nser < 1.0 && B->nr >= 0.0)
        return 0.0;

    /* J of a large real order below the turning point at real z: the
       growth of the terms to the peak at K = nser and the size of J
       relative to the first term, in forms without the cancellation of
       the terms of size nu log nu in double precision (the general
       estimate below lost the difference: J_nu(z) for nu ~ 2^60, z ~ 2^40
       got 0 for about 6.4 10^5 bits, and took the series, minutes at 2
       10^5 bits) */
    if (kind == KIND_J && B->ni == 0.0 && B->zi == 0.0 && B->nr >= 1e6 && zn < num
        && num < 1e300 && zn > 1e-300)
    {
        double a = num + 1.0, K = floor(B->nser + 0.5), G, L, t, u1;

        /* G = 2 K log|z/2| - lgamma(K + 1) - (lgamma(a + K) - lgamma(a)),
           the difference by Stirling's formula */
        G = 2.0 * K * B->lz - d_lgamma(K + 1.0)
            - ((a + K - 0.5) * log1p(K / a) + K * log(a) - K
                + 1.0 / (12.0 * (a + K)) - 1.0 / (12.0 * a));
        G = fmax(G, 0.0);

        /* log(J / first term) ~ nu (sqrt(1 - t^2) - 1 - log((1 + sqrt(1 -
           t^2)) / 2)), t = |z| / nu, from the Debye approximation */
        t = zn / num;
        u1 = -t * t / (1.0 + sqrt(1.0 - t * t));   /* sqrt(1 - t^2) - 1 */
        L = num * (u1 - log1p(0.5 * u1));

        return fmax(1.465 * (G - L) + 6.0, 0.0);
    }

    /* (these are accurate for small orders; the estimates below are
       for Re(nu) >= 0, and have only been validated for orders close
       to the real axis, and for I and K with complex orders where
       there is eta) */
    if (num <= 2.0 || B->nr < 0.0 || (fabs(B->ni) > 0.05 * num && !B->have_eta)
        || !(num < 1e100 && zn < 1e100 && zn > 1e-100))
    {
        /* (Y at noninteger order: from J_nu and J_{-nu}, each series
           with its own cancellation, as below; with the classical
           estimate, Y_nu(13 nu / 16), nu = 2^17 (11 + 3i) / 8 + 1/4, at
           33220 bits took the series at 166000 bits, 4.3 s, against
           0.9 s at 33245 bits, which lose 20) */
        /* (and where the terms of both series decrease from the first
           ones, as for K below, without the classical estimate for each:
           Y_nu(z), nu ~ 2^40 e^(0.85i), z ~ 2^20 e^(-1.2i), at 53 bits took
           the integration, 350 us, for a series estimate of about 10^5
           bits, against 20 us by the series; not for huge orders, where
           sin(pi nu) does not come out finite and the series fails) */
        if (kind == KIND_Y && !B->intorder)
        {
            if (B->nr >= 0.0 && num > 2.0 && num < 1e15 && B->nser < 1.0 && zn < 0.5 * num)
                B->cancel_pos = B->cancel_neg = fmin(cancel, 1.45 * (zn + zim) * zn / num + 10.0);
            return 0.0;
        }

        /* (K with |z| < |nu| / 2, Re(nu) >= 0: the terms of both series
           decrease from the first ones, and K ~ Gamma(nu) (z/2)^(-nu) / 2
           is the size of the first term of the series with -nu, up to
           e^(+-z); K_nu(z) at nu ~ 2^40 (complex), |z| ~ 2^8 at 53 bits
           took the integration, 180 us, for an estimate of 511 bits
           against 20 us by the series at 120 bits) */
        if (kind == KIND_K && B->nr >= 0.0 && num > 2.0 && B->nser < 1.0
            && zn < 0.5 * num && !B->intorder)
            return fmin(cancel, 1.45 * (zn + B->zr) * zn / num + 10.0);

        if ((kind == KIND_J || kind == KIND_I) && B->nser >= 1.0 && num < 1e15)
        {
            double growth = 2.0 * B->nser * B->lz - d_lgamma(B->nser + 1.0)
                - (d_lgamma(B->nser + num + 1.0) - d_lgamma(num + 1.0));
            /* (at a complex order with negative real part, in place of
               the classical estimate, which does not apply there: the
               terms of size e^growth can cancel to about e^-growth
               relative to the first one; I_nu(x), nu ~ -96893 - 68432i,
               x ~ 11492, lost 720 bits for a growth of 397 bits, the
               classical estimate being 0, and took 2.3 ms against 0.9;
               nu ~ -1.4 10^8 + 3.6 10^8 i, z ~ 85700 e^(-0.24i): 17
               bits for a growth of 4, the classical estimate 3500) */
            if (B->nr < 0.0 && B->ni != 0.0)
                cancel = 2.9 * growth + 10.0;
            else
                cancel = fmin(cancel, 1.45 * growth + 10.0);
        }

        /* (and J below the turning point, where the sum is small
           compared to its first term: J ~ e^Re(xi) by the Debye
           approximation, also for complex orders, against the first
           term (z/2)^nu / Gamma(nu + 1): J_nu(13 nu / 16), nu = 2^20 (11 +
           3i) / 8 + 1/4, at 10^5 bits took the series at 433000 bits for
           an estimate of 333000 bits, which fell short, and then at
           866000 bits, 80 s) */
        if (kind == KIND_J && B->nr >= 0.0 && num > zn && B->xi != 0.0 && B->xi > -1e15)
        {
            double lf = _log_diff(B->xi, series_log_term(B, 0.0, 1));
            if (lf < 0.0)
                cancel -= 1.45 * lf;
        }

        /* (the same for I at a complex order outside the domain of
           eta: I ~ e^(xi +- pi Im(nu) / 2), + for arg z <= pi/2, as in
           asymp_model; I_nu(z) at nu ~ 2^24 (0.66 + 0.75i), z ~ 2^16
           (0.35 - 0.94i) at 53 bits: the series lost 125 bits for an
           estimate of 71, and with the second attempt took 220 us
           against 140 us by the integration) */
        if (kind == KIND_I && B->nr >= 0.0 && num > zn && B->xi != 0.0 && B->xi > -1e15
            && B->ni != 0.0)
        {
            double lI = B->xi + ((B->az <= 1.5707963267948966)
                ? 1.5707963267948966 : -1.5707963267948966) * B->ni;
            double lf = _log_diff(lI, series_log_term(B, 0.0, 1));
            if (lf < 0.0)
                cancel -= 1.45 * lf;
        }

        return fmax(cancel, 0.0);
    }

    x = B->xi;

    /* the largest term of the series with +nu: the first one or the one
       at the peak */
    lmax = series_log_term(B, 0.0, 1);
    if (B->nser >= 1.0)
        lmax = fmax(lmax, series_log_term(B, B->nser, 1));

    /* (a complex order: the ratio of the terms is |z|^2 / (4 k |k +- nu|),
       which can cross 1 three times, and not where it does for a real
       order: the largest term on a grid, refined; not if the ratio is
       below 1 from the first term on, since k |k + nu| increases and
       k |k - nu| >= |Im(nu)|) */
    if (B->have_eta && B->ni != 0.0)
    {
        int sign, i, bi;
        double kmax = 1.5 * (num + zn) + 10.0, lo, hi, best;

        for (sign = 1; sign >= -1; sign -= 2)
        {
            if (sign == -1 && kind != KIND_K)
                break;

            if (zn * zn < 4.0 * ((sign == 1) ? hypot(1.0 + B->nr, B->ni) : fabs(B->ni)))
                continue;

            bi = 0;
            best = -INFINITY;
            for (i = 0; i <= 24; i++)
            {
                double v = series_log_term(B, kmax * (i / 24.0) * (i / 24.0), sign);

                if (v > best)
                {
                    best = v;
                    bi = i;
                }
            }

            lo = kmax * (FLINT_MAX(bi - 1, 0) / 24.0) * (FLINT_MAX(bi - 1, 0) / 24.0);
            hi = kmax * (FLINT_MIN(bi + 1, 24) / 24.0) * (FLINT_MIN(bi + 1, 24) / 24.0);
            for (i = 0; i < 8; i++)
            {
                double m1 = lo + (hi - lo) / 3.0, m2 = hi - (hi - lo) / 3.0;

                if (series_log_term(B, m1, sign) < series_log_term(B, m2, sign))
                    lo = m1;
                else
                    hi = m2;
            }

            lmax = fmax(lmax, fmax(best, series_log_term(B, 0.5 * (lo + hi), sign)));
        }
    }

    if (B->have_eta)
    {
        if (kind == KIND_I)
        {
            lfun = B->eta;
        }
        else
        {
            double s = sqrt(num * num + zn * zn);

            lmax = fmax(lmax, series_log_term(B, 0.0, -1));
            if (zn >= 0.5 * num)
                lmax = fmax(lmax, series_log_term(B, 0.5 * (num + s), -1));
            if (zn < num)
                lmax = fmax(lmax, series_log_term(B, 0.5 * zn * zn / (num + sqrt(num * num - zn * zn)), -1));

            /* (I_{-nu} - I_nu = (2 / pi) sin(pi nu) K_nu) */
            lfun = -B->eta + fmax(3.14159265358979323846 * fabs(B->ni) - 0.6931471805599453, 0.0);
        }
    }
    else if (kind == KIND_J || kind == KIND_I)
    {
        lfun = (num > zn) ? x : fabs(x);
    }
    else
    {
        /* the series with -nu: the terms decrease from the first one
           while k (|nu| - k) > |z|^2 / 4, and peak again beyond k = |nu| */
        double s = sqrt(num * num + zn * zn);

        lmax = fmax(lmax, series_log_term(B, 0.0, -1));
        /* (for |z| < |nu|/2, the terms near k = |nu| are smaller than
           the first one by a factor below (e^2/16)^|nu|, up to the
           distance of nu to the integers; this also avoids evaluating
           lgamma at k + 1 - nu in double precision, where that difference
           is lost for large |nu|) */
        if (zn >= 0.5 * num)
            lmax = fmax(lmax, series_log_term(B, 0.5 * (num + s), -1));
        if (zn < num)
            lmax = fmax(lmax, series_log_term(B, 0.5 * zn * zn / (num + sqrt(num * num - zn * zn)), -1));

        if (kind == KIND_K)
            lfun = (B->zr >= 0.0) ? -x : fabs(x);
        else
            lfun = fabs(x);

        /* (the combination of the two series is divided by sin(pi nu),
           which is large for complex orders: that is not cancellation) */
        lfun += fmax(3.14159265358979323846 * fabs(B->ni) - 0.6931471805599453, 0.0);

        /* Y at noninteger order is computed from J_nu and J_{-nu} by an
           implementation which raises the precision of each series by
           its own cancellation, and there is none between the two:
           nothing to add to the working precision (the two amounts
           enter the cost) */
        if (kind == KIND_Y && !B->intorder)
        {
            double lpos = series_log_term(B, 0.0, 1);
            if (B->nser >= 1.0)
                lpos = fmax(lpos, series_log_term(B, B->nser, 1));
            B->cancel_pos = fmax(1.45 * _log_diff(lpos, ((num > zn) ? x : fabs(x))) + 6.0, 0.0);
            B->cancel_neg = fmax(1.45 * _log_diff(lmax, lfun) + 6.0, 0.0);
            return 0.0;
        }
    }

    /* (the estimates are of leading order: a margin of one percent
       costs less than a second attempt) */
    return fmax(1.465 * _log_diff(lmax, lfun) + 6.0, 0.0);
}

/* The number of terms of the series for J and I needed at the working
   precision wp: beyond the peak at nser, until the terms have decreased
   by wp bits.  The ratio of consecutive terms at the index k is
   |z|^2 / (4 k (k + |nu|)), and the terms decrease by about half the
   log of the ratio at the last index per term on average. */
static double
series_terms(const bessel_model * B, slong wp)
{
    double num = B->num, zn = B->zn, N, r, bits = 0.6931471805599453 * (double) wp;
    int i;

    if (!(num < 1e300 && zn < 1e300 && zn > 1e-300))
        return 1.4 * zn + (double) wp / 10.0 + 10.0;

    N = B->nser + 10.0 + 0.25 * (double) wp;
    for (i = 0; i < 2; i++)
    {
        /* (in logarithms: |nu| and |z| may be large) */
        r = log(4.0 * N) + log(N + num) - 2.0 * log(zn);
        N = B->nser + 2.0 + 2.0 * bits / fmax(r, 0.05);
    }

    return N + 5.0;
}

/* Rough cost estimates (in microseconds on a typical machine; only the
   ratios matter) of the series at the working precision wp, of the
   asymptotic expansions, and of the integration at precision prec: per
   descent path from a saddle, in N-fold double precision up to N = 4,
   and from there on growing with the exponent 1.6 up to about 1000
   bits and 2.7 beyond (measured up to 10000 bits; the number of nodes
   grows with the precision).  The cost per term of the series grows
   slowly with the precision (measured: like its cube root for real and
   its square root for complex arguments, up to some thousand bits).
   With exact nu and z of few bits the series are summed by binary
   splitting, and a term costs less at a high working precision
   (measured from 400 to 140000 bits, for series of up to 10^5 terms:
   0.3 to 1.8 microseconds, a half to a fifth of the other estimate;
   for real z, measured again from 4600 to 272000 bits with up to
   2 10^5 terms, J near its turning point: 0.44 to 0.92 microseconds,
   flat beyond 70000 bits). */
static double
series_term_cost(const bessel_model * B, double wp)
{
    double c = B->real ? 0.07 * cbrt(wp) : 0.03 * sqrt(wp);

    /* (beyond some 70000 bits, the scalar operations of the rectangular
       splitting dominate, about 4e-5 wp us per term: Y_nu(z), nu ~
       1.5 10^9, z ~ nu / 17 of full length, by the series with -nu of
       1.4 10^6 terms at 10^5 and 2 10^5 bits, 2.6 and 17 s, which were
       estimated as 1.2 s and taken over the integration; for complex
       arguments the scalar operations are on complex numbers, some four
       times as much: J_nu(z), nu ~ 1.4 10^9 of full length, |z| ~ nu/22,
       arg z ~ 1.07, at 332193 bits, 2.1 10^6 terms at 1.36 10^6 bits,
       estimated at 50 s and over 600 s, against 157 s by the integration) */
    c = fmax(c, (B->real ? 4e-5 : 1.6e-4) * wp);

    /* (not the limit formulas of Y and K at integer orders) */
    if (B->shortin && B->hp && !B->intorder)
        c = fmin(c, B->real ? fmin(0.3 + 0.0025 * sqrt(wp), 1.0) : 0.35 + 0.006 * sqrt(wp));

    return c;
}

static double
series_cost(int kind, const bessel_model * B, slong wp)
{
    double terms, c, per_term;

    /* Up to about 200 bits (where the integration runs in N-fold double
       precision), simpler estimates which were tuned there: ~1.4 |z| +
       wp/10 terms, plus ~|nu| for Y and K when |z| is not small
       compared to |nu| and for the limit formula at integer order. */
    if (!B->hp)
    {
        double p = (double) wp + ((kind == KIND_Y && !B->intorder) ? B->cancel_pos : 0.0);

        terms = 1.4 * B->zn + p / 10.0 + 10.0;
        /* (far fewer where |nu| damps the terms) */
        if (B->num > B->zn)
            terms = fmin(terms, series_terms(B, (slong) p));
        if ((kind == KIND_Y || kind == KIND_K) && B->zn > 0.5 * B->num)
            terms += 1.5 * B->num;
        /* (K at a complex order: the two series in full, I_nu and I_-nu
           with their prefactors) */
        if (kind == KIND_K && B->ni != 0.0 && !B->intorder)
            terms *= 2.0;
        c = terms * (0.3 + 0.001 * p);
        if (B->intorder)
            c += 10.0 + 0.1 * p + 2.0 * (1.4 * B->zn + 10.0) * (0.3 + 0.001 * p);
        return c;
    }

    terms = series_terms(B, wp);
    per_term = series_term_cost(B, (double) wp);

    if (kind == KIND_Y && !B->intorder)
    {
        /* the series for J_nu and J_{-nu}, each at the precision raised
           by its cancellation; the terms of the second start decreasing
           at about (|nu| + sqrt(|nu|^2 + |z|^2)) / 2 if |z| is not
           small compared to |nu| */
        /* (the terms of each series until they are below its own
           working precision: Y_nu(z), nu ~ 1.55 10^6 of full length, z ~
           0.4 nu e^(-1.33i), at 33220 bits, 223000 terms at 158000 bits
           for J_nu alone, estimated with the terms for 33220 bits as 2 s,
           over 120 s, against 3.4 s by the integration) */
        double tpos, tneg;

        tpos = series_terms(B, wp + (slong) fmin(B->cancel_pos, 1e9));
        tneg = (series_terms(B, wp + (slong) fmin(B->cancel_neg, 1e9)) - B->nser)
            + ((B->zn > 0.5 * B->num)
                ? 0.5 * (B->num + sqrt(B->num * B->num + B->zn * B->zn)) : 0.0);
        return 4.0 + 0.02 * (double) wp * fmin(log2(2.0 + B->num), 40.0)
            + tpos * series_term_cost(B, (double) wp + B->cancel_pos)
            + tneg * series_term_cost(B, (double) wp + B->cancel_neg);
    }

    /* Y and K need the series with -nu as well, which has ~|nu| more
       terms before they start decreasing when |z| is not small compared
       to |nu| (the limit formula at integer order has a sum of |nu| terms) */
    if (kind == KIND_Y || kind == KIND_K)
    {
        terms *= 2.0;
        if (B->zn > 0.5 * B->num)
            terms += 1.5 * B->num;
    }

    /* (the prefactor: a power and a gamma function; the latter at a
       complex order otherwise by the Stirling series with its Bernoulli numbers,
       measured for |nu| ~ 1.5 10^6: 0.23, 1.0, 9.1 s at 10^5, 2 10^5,
       5 10^5 bits) */
    c = 2.0 + 0.01 * (double) wp * fmin(log2(2.0 + B->num), 40.0) + terms * per_term;
    if (B->ni != 0.0 && wp > 20000)
    {
        /* (exact orders of few bits and moderate size: binary splitting
           over Z[i], 0.12 s at 10^5 bits; see gamma_fmpqi.c) */
        if (B->shortin && fabs(B->ni) <= 0.2 * wp && fabs(B->nr) + 1.0 <= 2.0 * wp)
            c += 1.2e5 * pow((double) wp / 1e5, 1.1);
        else
            c += 2.5e5 * pow((double) wp / 1e5, 2.3);
    }
    /* (the limit formula: a finite sum of |nu| terms as well) */
    if (B->intorder)
        c += 10.0 + 0.1 * (double) wp + 2.0 * (1.4 * B->zn + 10.0 + B->num) * per_term;
    return c;
}

/* the same as asymp_log_term for a complex order nr + i ni:
   prod_{j <= k} |4 nu^2 - (2j-1)^2|
     = 4^k |Gamma(k + 1/2 + nu) Gamma(k + 1/2 - nu) / (Gamma(1/2 + nu) Gamma(1/2 - nu))| */
static double
asymp_log_term_complex(double k, double nr, double ni, double zn)
{
    if (k <= 0.0)
        return 0.0;

    return k * 1.3862943611198906
        + d_lgamma_re(k + 0.5 + nr, ni, 0) + d_lgamma_re(k + 0.5 - nr, -ni, 0)
        - d_lgamma_re(0.5 + nr, ni, 0) - d_lgamma_re(0.5 - nr, -ni, 0)
        - d_lgamma(k + 1.0) - k * log(8.0 * zn);
}

/* log of the absolute value of the k-th term
   prod_{j <= k} (4 nu^2 - (2j-1)^2) / (k! (8z)^k) of the asymptotic
   expansions */
static double
asymp_log_term(double k, double num, double zn)
{
    double v;

    if (k <= 0.0)
        return 0.0;
    if (k < num)
        v = d_lgamma(num + k + 0.5) - d_lgamma(num - k + 0.5);
    else
        v = d_lgamma(num + k + 0.5) + d_lgamma(k - num + 0.5);
    return v - d_lgamma(k + 1.0) - k * log(2.0 * zn);
}

/* The asymptotic expansions sum_k a_k / (c z)^k: for large orders, the
   terms first grow, up to the index k1 = sqrt(|z|^2 + |nu|^2) - |z| (to
   about e^(|nu|^2 / (2 |z|)) if |nu| is small compared to |z|); they
   are smallest (about e^(-2|z|) for small orders) at the index
   k2 = sqrt(|z|^2 + |nu|^2) + |z|.  The sum is the function divided by
   its leading behaviour e^(+-iz) or e^(+-z), of size e^(-+d) with
   d = |Re xi| - |Im z| (|Re z| for I): 0 on the real axis, where the
   expansions lose the growth of their terms to cancellation, and more
   than that off the axis for the component with the small sum.  For K,
   the sum is of size e^(Re z - Re xi), which on the positive real axis
   is the size of the largest term (the terms have the same sign: no
   cancellation).  The error bounds of the implementation exceed the
   first omitted term by a factor of about e^(|nu|^2 / |z|), and need
   |z| > |nu| for K; the number of terms is limited to 50 + 10 times
   the working precision. */
static void
asymp_model_sum(bessel_model * B, int kind)
{
    double num = B->num, zn = B->zn, s, peak, low, lsum;
    /* The error bound of U(a, b, w) (acb_hypgeom_u_asymp) has the factor
       exp(2 rho C1 / |w|), rho ~ |nu|^2, |w| = 2 |z|, with C1 = 1 for
       Re(w) >= 0 and C1 = pi/2 otherwise.  The part of the function that
       dominates has Re(w) < 0 for J and Y off the real line (w = 2iz,
       Im(z) > 0), for I off the imaginary axis (w = -2z) and for K in
       the left half-plane: J_{10^5}(10^5 (1 + i)) reaches 1101 bits, and
       the estimate with C1 = 1 was about 59600.  The expansion of I
       reaches less still, as if C1 were 3.2 to 4.1 (measured for |nu| =
       10^3 and 10^4, |z| = 1.5 to 3 |nu|, arg(z) = 0 to 76 degrees): 3.6. */
    double C1 = (kind == KIND_J || kind == KIND_Y) ? ((B->zi != 0.0) ? 1.5707963267948966 : 1.0)
        : (kind == KIND_I) ? ((B->zr != 0.0) ? 3.6 : 1.0)
        : ((B->zr < 0.0) ? 1.5707963267948966 : 1.0);

    /* (the exponent of the size of I and K: +-eta for a complex order
       where it applies, which xi misses by pi |Im(nu)| / 2 (see
       _acb_hypgeom_bessel_debye_eta_re): K at nu ~ (3.3 - 8.8 i) 10^4,
       |z| ~ 9 10^10, a cancellation of 2 10^5 bits by xi, where there is
       none, and the expansion at 664 bits for 128, 4 times the time) */
    double xk = ((kind == KIND_K || kind == KIND_I) && B->have_eta) ? B->eta : B->xi;
    /* (and that of the leading exponentials of the expansions: e^(+-z)
       for I, and for J and Y e^(+-i omega), omega = z - (nu + 1/2) pi / 2,
       of size e^|Im(z) - pi Im(nu) / 2|: with |Im(z)| alone, the factor
       e^(pi |Im(nu)| / 2) looked like a cancellation of 3 10^6 bits for
       J at nu ~ (-0.53 + 1.4 i) 10^6, |z| ~ 5.6 10^9, and the expansion
       ran at 732 bits for 128 after a first attempt at 141 bits) */
    double wim = (kind == KIND_I) ? B->zr : B->zi - 1.5707963267948966 * B->ni;
    /* (and xi for I is that of J at w = iz: I = e^(-+ i pi nu / 2)
       J(+-iz) for arg(z) <= pi/2 and > pi/2, of size e^(|Re xi| +-
       pi Im(nu) / 2); I at nu ~ (1.0 + 1.2 i) 10^6, z ~ (0.4 - 1.0 i)
       10^12 at 53 bits: a cancellation of 2.6 10^6 bits by |xi| alone,
       and the integration, 0.17 ms against 16 us by the expansion) */
    double xs = fabs(xk);
    if (kind == KIND_I && !B->have_eta)
        xs += ((B->az <= 1.5707963267948966) ? 1.5707963267948966 : -1.5707963267948966) * B->ni;

    B->apen = 0.0;
    B->apeak = 0.0;

    /* (of no use for small |z|, and not needed where the simpler
       criterion is used and fails) */
    if (zn < 4.0 || (!B->hp && !(zn > 1.9 * num + 2.0)))
    {
        B->aloss = 0.0;
        B->areach = 0.0;
        return;
    }

    if (num <= 2.0)
    {
        B->aloss = 0.0;
        B->areach = 2.885 * zn;
        return;
    }

    if (!(num < 1e15 && zn < 1e15) || (kind == KIND_K && zn < num))
    {
        /* (for large |z| far beyond |nu|, the terms grow up to the index
           about t/2, t = |nu|^2 / |z|, to about e^(t/2), and the error
           bound has the factor e^(C1 t), both large for |nu| = 2^256,
           |z| = 2^500: from logarithms, as |nu|^2 can overflow) */
        double lt = 2.0 * log(num) - log(zn);

        B->aloss = 0.0;
        B->areach = 0.0;
        if (zn > 16.0 * num && lt < 34.0)
        {
            double t = exp(lt);

            if (kind == KIND_K)
                lsum = fmin(B->zr - xk, 0.5 * t);
            else
                lsum = -fabs(xs - fabs(wim));
            B->apen = 1.45 * C1 * t;
            B->apeak = 1.45 * 0.5 * t;
            B->aloss = 1.45 * fmax(0.5 * t - lsum, 0.0);
            B->areach = fmax(1.45 * (lsum + 2.0 * zn) - B->apen, 0.0);
        }
        return;
    }

    /* (complex orders: the terms grow while |k^2 - nu^2| > 2 |z| k,
       roughly, that is, outside the roots k1 < k2 of
       k^4 - (2 Re(nu^2) + 4 |z|^2) k^2 + |nu|^4; with no real roots,
       they grow throughout.  J_{1000 i}(2000) reaches 1614 bits, not the
       2.885 |z| of real orders.) */
    if (fabs(B->ni) > 0.05 * num)
    {
        double Bq, disc, k1, k2;

        B->apen = 1.45 * C1 * num * num / zn;
        Bq = 2.0 * (B->nr - B->ni) * (B->nr + B->ni) + 4.0 * zn * zn;
        disc = 0.25 * Bq * Bq - num * num * num * num;

        if (!(Bq > 0.0) || !(disc >= 0.0))
        {
            B->aloss = B->apeak = 0.72 * num * num / zn;
            B->areach = 0.0;
            return;
        }

        k2 = sqrt(0.5 * Bq + sqrt(disc));
        k1 = num * num / k2;
        peak = fmax(asymp_log_term_complex(k1, B->nr, B->ni, zn), 0.0);
        low = asymp_log_term_complex(k2, B->nr, B->ni, zn);

        if (kind == KIND_K)
            lsum = fmin(B->zr - xk, peak);
        else
            lsum = -fabs(xs - fabs(wim));

        B->apeak = 1.45 * peak;
        B->aloss = 1.45 * fmax(peak - lsum, 0.0);
        B->areach = fmax(1.45 * (lsum - low) - B->apen, 0.0);
        return;
    }

    B->apen = 1.45 * C1 * num * num / zn;

    s = sqrt(zn * zn + num * num);
    peak = fmax(asymp_log_term(num * num / (s + zn), num, zn), 0.0);
    low = asymp_log_term(s + zn, num, zn);

    if (kind == KIND_K)
        lsum = fmin(B->zr - xk, peak);
    else
        lsum = -fabs(xs - fabs(wim));

    B->apeak = 1.45 * peak;
    B->aloss = 1.45 * fmax(peak - lsum, 0.0);
    B->areach = 1.45 * (lsum - low) - B->apen;
}

/* The expansions of J and Y are multiplied by e^(+-i (z - (2 nu + 1)
   pi / 4)), whose argument is rounded at the working precision: this
   loses log2 |Re z| bits (53 for J_0(10^15), whose expansion has seven
   terms at 333 bits). */
static void
asymp_model(bessel_model * B, int kind)
{
    asymp_model_sum(B, kind);
    B->asumloss = B->aloss;

    if ((kind == KIND_J || kind == KIND_Y) && fabs(B->zr) > 2.0 && fabs(B->zr) < 1e300)
        B->aloss += log2(fabs(B->zr));
}

/* whether the asymptotic expansion reaches wp bits, with a number of
   guard bits which is not out of proportion */
static int
asymp_converges(const bessel_model * B, slong wp)
{
    /* (the simpler criterion: beyond the turning point region,
       empirically from |z| ~ 1.9 |nu|, where the error is about
       e^(-2 |z|)) */
    if (!B->hp)
        return B->zn > 1.9 * B->num + 2.0 && 2.885 * B->zn >= (double) wp + 3.0;

    return B->areach >= (double) wp + 3.0 && B->aloss <= 3.0 * (double) wp + 100.0;
}

/* the number of terms of the expansion for wp bits: the implementation
   adds terms until they are smaller than the unit roundoff at its
   working precision (wp + aloss bits) divided by the factor in the
   error bound, that is, from the peak until the terms have decreased by
   apeak + wp + aloss + apen bits (by bisection) */
static double
asymp_terms(const bessel_model * B, slong wp)
{
    double num = B->num, zn = B->zn, bits = (double) wp + B->aloss + B->apen + B->apeak;
    double s, lo, hi, target;
    int i;

    if (num > 2.0 && !(num < 1e15 && zn < 1e15) && 2.0 * log(num) - log(zn) > 0.0)
    {
        /* (large |z| and |nu| with t = |nu|^2 / |z| > 1: the terms are
           about (t/2)^k / k! for k much smaller than |nu|; from the peak
           at t/2 down by bits, by bisection) */
        double lt2 = 2.0 * log(num) - log(zn) - 0.6931471805599453, pk;

        if (!(lt2 < 34.0))
            return 1e15;
        lo = fmax(exp(lt2), 1.0);
        pk = lo * lt2 - d_lgamma(lo + 1.0);
        target = fmax(pk, 0.0) - 0.6931471805599453 * bits;
        hi = 4.0 * lo + 2.0 * bits + 10.0;
        for (i = 0; i < 40; i++)
        {
            double mid = 0.5 * (lo + hi);
            if (mid * lt2 - d_lgamma(mid + 1.0) > target)
                lo = mid;
            else
                hi = mid;
        }
        return hi;
    }

    if (num <= 2.0 || !(num < 1e15 && zn < 1e15))
    {
        /* n! / (2 |z|)^n = 2^(-bits): at most 0.4 terms per bit, fewer
           for large |z| */
        double n = 0.4 * bits;

        if (zn < 1e300)
            for (i = 0; i < 3; i++)
                n = fmin(0.6931471805599453 * bits / fmax(1.0 - log((n + 1.0) / (2.0 * zn)), 1.0), 0.4 * bits);
        return n;
    }

    s = sqrt(zn * zn + num * num);
    lo = num * num / (s + zn);
    hi = s + zn;
    target = fmax(asymp_log_term(lo, num, zn), 0.0) - 0.6931471805599453 * bits;

    lo = fmax(lo, 1.0);
    for (i = 0; i < 7; i++)
    {
        double mid = sqrt(lo * hi);
        if (asymp_log_term(mid, num, zn) > target)
            lo = mid;
        else
            hi = mid;
    }

    return hi;
}

/* the precision at which to evaluate the expansion for wp bits: with
   guard bits for its cancellation, and large enough for the number of
   terms to be allowed */
static slong
asymp_prec(const bessel_model * B, slong wp)
{
    double p = (double) wp + fmin(B->aloss, 3.0 * (double) wp + 100.0);

    if (B->num > 2.0)
        p = fmax(p, fmin(0.11 * asymp_terms(B, wp) + 20.0, 4.0 * (double) wp + 100.0));

    return (slong) p;
}

/* whether an attempt t of the expansion at the precision ap with exact
   input fell short of acc by more than its own cancellation explains:
   then the expansion stops at its smallest term (the estimate of its
   reach is optimistic for some complex data: J_nu(z), nu ~ 2^17 (11 +
   3i) / 8, z ~ 1.6 nu, reaches 85000 bits, estimated 302000; 11264 +
   3072i at z = 15000 + 9000i nothing, estimated 14000), and another
   attempt at a higher precision gets no further (Y there at 10^5 bits
   tried it twice, 25 of 49 s) */
static int
asymp_truncated(const acb_t t, const bessel_model * B, int inexact, slong acc, slong ap)
{
    slong ta;
    if (inexact)
        return 0;
    ta = acb_rel_accuracy_bits(t);
    return ta < acc && (double) ap - fmin(B->aloss, 1e9) - (double) ta > 60.0;
}

/* The cost of a term of the expansion at wpe bits (measured up to 30000
   bits: it grows linearly with the precision up to some hundred bits,
   like its square root up to some thousand, and slowly from there). */
static double
asymp_term_cost(double wpe)
{
    return (wpe < 350.0) ? 0.0024 * wpe
        : (wpe < 3500.0) ? 0.045 * sqrt(wpe) : 2.66 * pow(wpe / 3500.0, 0.15);
}

/* A half-integer order (exact, not an integer): the expansions terminate
   after |nu| + 1/2 terms and are exact (the functions are elementary).
   The number of bits by which their largest term exceeds the sum, as in
   asymp_model but with the largest of the terms that there are. */
static int
half_order(const acb_t nu)
{
    return acb_is_exact(nu) && arb_is_zero(acb_imagref(nu))
        && arf_is_int_2exp_si(arb_midref(acb_realref(nu)), -1)
        && !arf_is_int(arb_midref(acb_realref(nu)));
}

static double
half_order_loss(const bessel_model * B, int kind)
{
    double num = B->num, zn = B->zn, s, k1, peak, lsum;

    s = sqrt(zn * zn + num * num);
    k1 = fmin(num * num / (s + zn), num - 0.5);
    peak = fmax(asymp_log_term(k1, num, zn), 0.0);

    if (kind == KIND_K)
        lsum = (B->zi == 0.0 && B->zr > 0.0) ? peak : fmin(B->zr - B->xi, peak);
    else
        lsum = -fabs(fabs(B->xi) - fabs((kind == KIND_I) ? B->zr : B->zi));

    if (num <= 2.0)
        lsum = fmin(lsum, 0.0);

    return 1.45 * fmax(peak - lsum, 0.0);
}

/* the cost of the expansion for wp bits (two expansions except for K) */
static double
asymp_cost(int kind, const bessel_model * B, slong wp)
{
    double N, wpe;

    if (!B->hp)
    {
        double t = fmin(B->num * B->num / B->zn, 1e9);

        /* (|z| far beyond |nu|^2 and the precision: the terms decrease
           by about 2 |z| / k from the first, and a few of them do; the
           whole evaluation takes a few microseconds, which matters
           against the estimate of the integration; from twice |nu|^2 +
           wp: K at 128 bits 4 to 6 us for |nu| = 10 to 3 10^4 and |z| =
           2 to 64 times |nu|^2 + wp, estimated as 12 to 31 units here and
           52 by the formula below, against which the integration took
           over at 22 to 26 us) */
        if (B->zn >= 2.0 * (B->num * B->num + (double) wp + 1.0))
        {
            double n0 = 0.6931471805599453 * (double) wp / log(2.0 * B->zn / ((double) wp + B->num * B->num + 1.0)) + 3.0;
            return 3.0 + n0 * (0.3 + 0.001 * (double) wp);
        }

        /* (up to 96 bits with the loss to the cancellation, none for K,
           the sums in double-double arithmetic, acb_hypgeom_pfq_sum_dfloat:
           measured with |nu| = 10 to 1000,
           |z| = 10 |nu|, 0.085 us per term for K, 0.23 for I and 0.33
           for J and Y, which take two complex sums and the phase; for K
           at the precision of the direct call, asymp_prec) */
        if (((kind == KIND_K) ? (double) asymp_prec(B, wp)
                : (double) wp + ((B->aloss > 0.0) ? B->aloss : 0.72 * t)) <= 96.0)
            return (kind == KIND_K) ? 1.0 + 0.085 * (0.4 * (double) wp + 1.4 * t)
                 : (kind == KIND_I) ? 2.0 + 0.23 * (0.4 * (double) wp + 1.4 * t)
                 : 3.0 + 0.33 * (0.4 * (double) wp + 1.4 * t);

        /* (where the terms grow far beyond the sum, the expansion runs at
           the precision raised by that and has as many more terms:
           J_nu(z), nu ~ 5900 (-0.36 + 0.93 i), |z| ~ 8.6 10^4, at 138
           bits, 1343 terms at 694 bits, 1.37 ms, estimated as 476 units
           (0.25 ms) by the formula alone against 800 for the
           integration, which takes 0.2 ms) */
        {
            double c = 30.0 + (0.4 * (double) wp + 1.4 * t) * (0.3 + 0.001 * ((double) wp + 0.72 * t));

            if (B->aloss > 16.0 && kind != KIND_K)
            {
                double wpa = (double) wp + fmin(B->aloss, 3.0 * (double) wp + 100.0);
                c = fmax(c, 30.0 + asymp_terms(B, wp) * (0.3 + 0.001 * wpa));
            }

            return c;
        }
    }

    N = asymp_terms(B, wp);
    wpe = fmax((double) wp + B->aloss, 0.11 * N);

    /* (measured with |nu| = 2 prec, |z| = 2 to 8 |nu|, 1024 and 4096
       bits, against the expansion: with exact nu and z of few bits, summed
       by binary splitting, 0.2 to 0.45 of the estimate at 1000 to 4000
       bits for J and K (not for I: 1.7 times the estimate at 4096 bits,
       |z| = 2 |nu|).  With full-precision nu and z it is 1.3 to 2.4 times it, but
       raising it sends J and Y at |z| = 2 |nu| and 4096 bits to the
       integration, 6 to 10 times slower on a first call with the
       quadrature nodes: left as it is.) */
    {
        /* (with short input above 4096 bits, 0.34 to 0.41 of the
           estimate, measured for J at 10^4 and 33333 bits: the factor
           is not extrapolated beyond 4096 bits, but rises to 0.38 by
           10^4 bits; J_{10^5}(10^5 (1 + i)) at 33333 bits took the
           expansion, 1.6 s, for the series, 0.11 s) */
        double f = 1.0;

        if (B->shortin && kind != KIND_I)
        {
            if (wpe <= 4096.0)
                f = fmin(1.0, 0.4 * pow(1024.0 / wpe, 0.4));
            else
                f = 0.23 + 0.15 * fmin(1.0, log(wpe / 4096.0) / log(10000.0 / 4096.0));
        }
        /* (measured against the integration, whose estimate is within
           a factor two of its cost, at 2048 to 33220 bits for |nu| =
           2^10 to 2^17 and |z| = 2 to 13 |nu|: complex input costs about
           three times real input for J, Y and K (two complex expansions
           for J and Y, which take one with an imaginary argument for
           real input; for I the estimate fits), and input of full length
           grows faster with the precision than the term cost above, by
           about (wp / 8192)^0.65 from 8192 bits (0.6 us per unit for
           short and 2.3 for full-length real input at 33220 bits; 2.6
           and 5.5 for complex input), and complex input of full length
           costs 1.5 times real input at 2048 bits, 2.3 times from 8192
           bits (Y_nu(13 nu), nu ~ 2^17 (11 + 3i) / 8, at 8192 bits took
           the expansion, 136 ms, for 50 ms by the integration; I_nu(13
           nu), nu ~ 2^17 11 / 8 of full length, at 33220 bits, 0.76 s
           against 0.33 s) */
        if (!B->real && kind != KIND_I)
            f *= B->shortin ? 3.0 : fmin(2.3, 1.5 * pow(fmax((double) wp / 2048.0, 1.0), 0.3));
        if (!B->shortin && wp > 8192)
            f *= pow((double) wp / 8192.0, 0.65);

        return 5.0 + (N + 20.0) * f * asymp_term_cost(wpe) * ((kind == KIND_K) ? 0.45 : 1.0);
    }
}

static void
bessel_model_init(bessel_model * B, int kind, const acb_t nu, const acb_t z,
    int real_case, int intorder, slong goal)
{
    B->hp = (goal > 200);
    B->nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    B->ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    B->zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    B->zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    B->num = hypot(B->nr, B->ni);
    B->zn = hypot(B->zr, B->zi);
    B->real = real_case;
    B->intorder = intorder;
    B->shortin = acb_is_exact(nu) && acb_is_exact(z) && acb_bits(nu) <= 64 && acb_bits(z) <= 64;
    B->hbits = (acb_is_exact(nu) && acb_is_exact(z)) ? FLINT_MAX(acb_bits(nu), acb_bits(z)) : WORD_MAX;
    /* (in the form without cancellation: for nu ~ 2^100, z ~ 2^60 the
       difference gave 0 terms, and the series was taken, 2-60 s at 10^5
       bits against 0.2-0.6 s by the integration) */
    B->nser = 0.5 * B->zn * B->zn / ((B->num + 1.0) + sqrt((B->num + 1.0) * (B->num + 1.0) + B->zn * B->zn));
    B->lz = log(0.5 * B->zn);
    B->az = (B->zi == 0.0 && B->zr > 0.0) ? 0.0 : atan2(B->zi, B->zr);
    B->xi = 0.0;
    if (B->num > 2.0 && B->num < 1e100 && B->zn < 1e100 && B->zn > 1e-100
        && !((kind == KIND_J || kind == KIND_I) && B->nser < 1.0 && B->zn < 4.0))
    {
        if (kind == KIND_J || kind == KIND_Y)
            B->xi = _acb_hypgeom_bessel_debye_re(B->nr, B->ni, B->zr, B->zi);
        else
            B->xi = _acb_hypgeom_bessel_debye_re(B->nr, B->ni, -B->zi, B->zr);
    }

    /* (I and K with a complex order in the domain of eta) */
    B->have_eta = 0;
    B->eta = 0.0;
    if ((kind == KIND_I || kind == KIND_K) && B->ni != 0.0 && B->nr >= 0.0 && B->zr > 0.0
        && B->nr * B->zr + B->ni * B->zi >= 0.0
        && B->num > 2.0 && B->num < 1e100 && B->zn < 1e100 && B->zn > 1e-100
        && !(kind == KIND_I && B->nser < 1.0 && B->zn < 4.0))
    {
        B->eta = _acb_hypgeom_bessel_debye_eta_re(B->nr, B->ni, B->zr, B->zi);
        B->have_eta = 1;
    }

    B->cancel = series_cancellation(kind, B);

    /* Y at a noninteger order close to an integer:
       (J_nu cos(pi nu) - J_{-nu}) / sin(pi nu) loses the bits by which
       sin(pi nu) is small */
    if (kind == KIND_Y && !intorder && fabs(B->ni) < 0.25 && B->num < 1e15)
    {
        double d = fabs(B->nr - floor(B->nr + 0.5));
        d = hypot(d, B->ni);
        if (d < 0.25)
            B->cancel += fmin(-log2(fmax(3.2 * d, 1e-300)), 1000.0);
    }

    asymp_model(B, kind);
}

/* the cancellation of the series for J_nu(z) (which Y also takes), as
   estimated for the model B of the kind */
static double
bessel_j_cancellation(int kind, const bessel_model * B, const acb_t nu, const acb_t z,
    int real_case, slong goal)
{
    bessel_model BJ;

    if (kind == KIND_J)
        return B->cancel;
    bessel_model_init(&BJ, KIND_J, nu, z, real_case, 0, goal);
    return fmax(B->cancel, BJ.cancel);
}

/* |phi''| = |sqrt(nu^2 -+ z^2)| at the saddles of the integrals (at the
   midpoints), for the cost of the saddle-point series (sd_series.c; for
   inexact nu and z at the midpoints, with the propagated error) */
static double
saddle_curvature(int kind, const acb_t nu, const acb_t z)
{
    double nr, ni, zr, zi, ar, ai;

    nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);

    if (!(fabs(nr) + fabs(ni) + fabs(zr) + fabs(zi) < 1e150))
        return 0.0;

    ar = (zr - zi) * (zr + zi);
    ai = 2.0 * zr * zi;
    if (kind == KIND_J || kind == KIND_Y)
    {
        ar = -ar;
        ai = -ai;
    }
    ar += (nr - ni) * (nr + ni);
    ai += 2.0 * nr * ni;

    return sqrt(hypot(ar, ai));
}

/* absA: saddle_curvature(); realz: z real and positive (with nu real, a
   contour known in advance); inexact: inexact nu or z */
static double
integration_cost(int kind, const bessel_model * B, double absA, slong prec, double other, int realz, int inexact)
{
    double num = B->num, zn = B->zn;
    int real = B->real;
    static const double dcost[4] = { 30.0, 45.0, 100.0, 200.0 };
    double bits = (double) prec + 12.0 + log2(2.0 + zn + num), c, cq;
    int npaths;

    if (bits <= 4 * 53)
        c = dcost[(int) ((bits - 1.0) / 53.0)];
    else if (bits <= 1024.0)
        c = 550.0 * pow(bits / 256.0, 1.6);
    else
        c = 550.0 * 9.19 * pow(bits / 1024.0, 2.7);

    /* one saddle for K and for J, I in the monotone regime; two for
       the oscillatory functions (one with real variables, where the
       contributions are complex conjugates, and one for J and I where
       the contribution e^(-|Re xi|) of the second is negligible
       compared to e^(|Re xi|)) */
    if (kind == KIND_K)
        npaths = 2;
    else if (kind == KIND_Y || zn > num)
        npaths = (real || (B->hp && kind != KIND_Y && 2.9 * fabs(B->xi) > bits + 20.0)) ? 2 : 4;
    else
        npaths = 2;

    /* The quadrature nodes are computed on the first call at each
       precision, at several times the cost of an integral (measured:
       10 ms at 300 bits, 60 ms at 1000, 1.1 s at 3333, 14 s at 10000),
       and cached.  A tenth of this is counted, as for the integrals of
       the hypergeometric functions (_acb_hypgeom_est_integration_cost):
       the series are preferred for a single evaluation, and the
       integration if it is much faster. */
    cq = npaths * c;
    if (bits > 4 * 53)
        cq += 0.1 * 60000.0 * pow(bits / 1024.0, 2.6);

    /* per saddle (two paths): the planning of the contour and the
       expansion in place of the quadrature, where that matters (its
       estimate takes from a few microseconds to some hundred at
       thousands of bits, and is only computed if a cheap lower bound
       for it leaves the integration a chance against the other
       methods, of cost other); the expansion needs no nodes */
    /* the saddle-point series (sd_series.c), whose arithmetic is real
       where phi'' is: I and K, and J and Y for |nu| > |z| (real input);
       with exact real input, I, K, and J for |nu| > |z| go along a
       contour known in advance, which needs no planning */
    {
        int realA = real && (kind == KIND_I || kind == KIND_K || num > zn);
        int known = realz && realA && kind != KIND_Y;
        /* (planning, measured: the contour in double precision, the
           choice of the number of terms and the bounds; for inexact
           input the series in ball arithmetic costs about 1.4 times as
           much) */
        double plan = known ? 10.0 : 120.0 + 0.35 * bits;
        double inex = inexact ? 1.4 : 1.0;

        /* (exact data of few bits: the series runs at a rational point
           near the saddle, from 2000 bits for real phi'' and 8000 for
           complex (sdl_rational_choice in sd_series.c), which the model
           of the steps at full precision does not see: measured, 1.3
           times faster at 4096 bits, 2.7 at 16384, 4.5 at 65536 (real),
           and the integration was not taken where it costs less: K_nu(z),
           nu ~ 1.44 10^6, z ~ 0.81 nu, at 10^5 bits 6.0 s by the series
           against 1.0 s, I at 33220 bits 0.26 against 0.15 s; only for
           |nu| >= 4 prec, as measured: I_nu(13 nu), nu ~ 90000, at 33220
           bits took 0.09 s that way, 0.037 by the expansion; not for Y
           below the turning point, whose contour has a piece left to the
           quadrature, which the estimate of the series does not see:
           Y_nu(0.81 nu (1 + pi 2^-10)), nu ~ 1.44 10^6, at 10^5 bits, took
           over 120 s for the start of the bit-burst algorithm; but for
           |z| < |nu|/2, where the contour has no such piece: Y_nu(nu/17),
           nu ~ 1.5 10^9, at 2 10^5 bits, 1.2 s, after the series for 2 s) */
        if (!inexact && B->hbits <= prec / 16 && num >= 4.0 * prec
            && !(kind == KIND_Y && zn < num && zn >= 0.5 * num))
        {
            if (realA && prec >= 2048)
                inex = pow(prec / 2048.0, -0.43);
            else if (!realA && prec >= 8192)
                inex = pow(prec / 8192.0, -0.6);
        }

        /* (the search for the number of terms in _sd_series_cost costs
           about 20 us, as much as the series at 64 bits: a quick
           estimate where the contour is known) */
        if (known)
            cq = fmin(cq, npaths * 0.5 * (plan + inex * _sd_series_cost_quick(absA, num / fmax(absA, 1e-300), realA, prec)));
        /* (the planned series is not used up to 128 bits, see
           bessel_integral; and below 192 bits not counted for Y below the
           turning point, whose contour has a piece left to the quadrature:
           Y_nu(z), nu ~ 2^40, z ~ 2^24, at 140 bits would take 0.26 ms
           against 0.04 ms by the series in z) */
        else if (prec < 129 || (prec < 192 && kind == KIND_Y && zn < num))
            ;
        else if (absA > 0.0
            && npaths * 0.5 * (plan + fmin(inex, 1.0) * _sd_series_cost_lower(absA, realA, prec))
                < fmin(other, cq))
            cq = fmin(cq, npaths * 0.5 * (plan + inex * _sd_series_cost(absA, num / absA, realA, prec)));

        /* near a turning point (|z| close to |nu|), the series with the
           cubic kernel (sd_cubic.c, exact parameters), where the
           Gaussian one does not apply */
        if (!inexact)
        {
            double cc = npaths * 0.5 * (plan + 50.0 + _sd_cubic_cost_est(absA, num, prec));

            if (cc < cq && !(4.0 * absA > 0.3 * prec
                    && _sd_series_cost(absA, num / fmax(absA, 1e-300), realA, prec) < INFINITY))
                cq = cc;
        }
    }

    return cq;
}

/* the expected cost of the series and expansions until success at the
   goal precision: the cheaper of the asymptotic expansion, where it
   converges, and the series at the precision raised by its
   cancellation; infinite where neither applies.  Also sets
   *asymp_first to whether the expansion is the cheaper one. */
static double
first_cost(int * asymp_first, int kind, const bessel_model * B,
    int series_plausible, slong goal)
{
    double ca = INFINITY, cs = INFINITY;
    slong swp = goal + 30 + (slong) fmin(B->cancel, 1e9);
    int conv = asymp_converges(B, goal);

    /* (the series has at least nser terms and the expansion at least
       0.35 per bit: there is often no need to count them) */
    if (B->hp && series_plausible && conv
        && 1.2 * B->nser * series_term_cost(B, (double) swp)
            > 4.0 * (5.0 + (0.4 * ((double) goal + 30.0 + B->aloss + B->apen + B->apeak) + 20.0)
                * 0.0024 * ((double) goal + 30.0 + B->aloss)))
        series_plausible = 0;

    if (series_plausible)
        cs = 1.2 * series_cost(kind, B, swp);
    /* (a lower bound: the cost per term of the expansion grows only
       like wp^0.15 from some thousand bits, asymp_term_cost; with
       0.02 sqrt(wp) the expansion was not considered for J_(1/4)(z ~
       2^20) at 4 10^5 bits, which took the series, 2.4 s against 0.14) */
    if (conv && (!B->hp || 5.0 + (0.35 * ((double) goal + 30.0) + 20.0)
            * fmin(0.02 * sqrt((double) goal + 30.0), asymp_term_cost((double) goal + 30.0)) < cs))
        ca = asymp_cost(kind, B, goal + 30);

    *asymp_first = (ca <= cs) && (ca < INFINITY);
    return fmin(ca, cs);
}

/* whether the integration can be attempted at all (the contours are
   planned in double precision: nu and z must be in the range of
   doubles, with a margin) */
static int
integration_applicable(const acb_t nu, const acb_t z)
{
    return arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 900) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), 900) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 900) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(nu)), 900) < 0
        && !(arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), -900) < 0
             && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), -900) < 0);
}

/* Heuristic estimate of the relative accuracy attainable from inexact
   input balls: the relative condition numbers are roughly
   |z| + |nu| + 1 with respect to z and |nu| (1 + |log(2(|nu|+1)/|z|)|)
   with respect to nu (for small |nu|, the accuracy of nu is counted
   relative to 1: the functions are not sensitive to the relative
   error of an order close to zero).  Near a negative integer -n at distance d (except
   for K, which is even in nu), J_nu ~ (-1)^n J_n + O(d) Y_n and similarly
   for Y and I, so the condition number with respect to nu can grow by a
   factor up to min(1/d, |Y_n / J_n|), where |Y_n / J_n| is roughly
   (2n / (e|z|))^(2n) for n > |z|.  This is only used to decide when to
   stop trying harder; it does not affect the correctness of the
   enclosure. */
slong
_acb_hypgeom_bessel_attainable_accuracy(int kind, int scaled, const acb_t nu, const acb_t z,
    double num, double zn, slong prec)
{
    slong acc = prec, t;

    if (!acb_is_exact(z))
    {
        /* (the relative condition number in z, |z F' / F| ~ |z| + |nu|;
           for K scaled by e^z and I scaled by e^(-z) in the right
           half-plane, where the factor cancels the exponential, |z| |sqrt(1 + nu^2 / z^2)
           - 1| = |nu|^2 / (|z| + sqrt(|z|^2 + |nu|^2)), plus the 1/2 of
           z^(-1/2): e^(-x) I_nu(x) at nu ~ 1.3 10^6, x ~ 1.4 10^12 lost
           41 bits on the balls, which this target accepted) */
        double lc = log2(1.0 + zn + num);

        if (scaled && (kind == KIND_K || (kind == KIND_I && arb_is_positive(acb_realref(z)))))
            lc = log2(1.5 + num * num / (zn + sqrt(zn * zn + num * num)));

        t = acb_rel_accuracy_bits(z);
        if (t > 0)
            t -= (slong) fmin(lc, 1e6);
        acc = FLINT_MIN(acc, t);
    }

    if (!acb_is_exact(nu))
    {
        double lc;

        /* (|d log F / d nu| ~ log(2 |nu| / |z|) for |z| < |nu| + 1, and
           asinh(|nu| / |z|) beyond, which is |nu| / |z| for |z| >> |nu|:
           the logarithm alone, log(|z| / (2 |nu|)), took K_nu(z) at
           |nu| ~ 1.5 10^6, |z| ~ 7 10^9 to lose 24 bits, against 8) */
        if ((kind == KIND_I || kind == KIND_K) && zn >= num + 1.0
                && arb_is_positive(acb_realref(z)))
            /* (I and K in the right half-plane, which do not oscillate:
               |nu| asinh(|nu| / |z|) alone, |nu|^2 / |z| for |z| >> |nu|,
               where the oscillatory J and Y have the phase, ~ |nu|) */
            lc = log2(1.0 + num * asinh(num / zn));
        else
            lc = log2(1.0 + num * (1.0 + ((zn < num + 1.0)
                ? fabs(log(2.0 * (num + 1.0)) - log(fmax(zn, 1e-300)))
                : asinh(num / zn))));

        if (kind != KIND_K && arf_cmp_si(arb_midref(acb_realref(nu)), 0) < 0)
        {
            double n, d, lpole;
            arf_t u, v;

            arf_init(u);
            arf_init(v);

            /* distance of the midpoint to the nearest integer, exactly */
            arf_set_round(u, arb_midref(acb_realref(nu)), 53, ARF_RND_NEAR);
            n = -arf_get_d(u, ARF_RND_NEAR);
            arf_floor(u, arb_midref(acb_realref(nu)));
            arf_sub(v, arb_midref(acb_realref(nu)), u, 53, ARF_RND_NEAR);
            d = arf_get_d(v, ARF_RND_NEAR);
            d = fmin(d, 1.0 - d);
            d = fmax(d, fabs(arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR)));

            arf_clear(u);
            arf_clear(v);

            n = floor(n + 0.5);
            lpole = 2.0 * n * log2(fmax(2.0 * n / (2.718281828 * fmax(zn, 1e-300)), 1.0));
            if (d > 0.0)
                lpole = fmin(lpole, -log2(d));
            lpole = fmax(lpole, 0.0);
            lc = fmax(lc, log2(num) + lpole) + 1.0;
        }

        t = acb_rel_one_accuracy_bits(nu);
        if (t > 0)
            t -= (slong) FLINT_MIN(lc, 1e6);
        acc = FLINT_MIN(acc, t);
    }

    return acc;
}

/* the function is real for real nu on the nonnegative real z-axis, and
   for integer nu on the whole real axis (J and I); the computed
   imaginary part is then a ball around the exact value 0 */
static int
bessel_real_case(int kind, const acb_t nu, const acb_t z)
{
    if (!acb_is_real(nu) || !acb_is_real(z))
        return 0;
    return arb_is_nonnegative(acb_realref(z))
        || ((kind == KIND_J || kind == KIND_I) && acb_is_int(nu));
}

/* Whether the bit-burst algorithm is expected to be the cheapest at
   exact nu and exact z of many bits, by the estimates of the dispatch
   below, with the costs of the other methods multiplied by fother (for
   the jets, bessel_jet.c) */
int
_acb_hypgeom_bessel_bb_better(int kind, const acb_t nu, const acb_t z, slong prec, double fother)
{
    bessel_model B;
    double zn, num, c_first, c_int;
    int asymp_first, intorder, series_plausible, int_ok;

    if (prec < BESSEL_BB_PREC || !acb_is_exact(nu) || !acb_is_exact(z)
        || acb_contains_zero(z) || !acb_is_finite(nu) || !acb_is_finite(z))
        return 0;

    if (bessel_bb_transition(kind, nu, z, prec))
        return 1;

    zn = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    num = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));
    if (!isfinite(zn) || !isfinite(num) || zn > 1e300 || num > 1e300 || zn < 1e-300)
        return 0;

    intorder = (kind == KIND_Y || kind == KIND_K) && acb_contains_int(nu);
    bessel_model_init(&B, kind, nu, z, bessel_real_case(kind, nu, z), intorder, prec);
    series_plausible = (B.nser <= 10.0 * (16.0 * (double) prec + 480.0))
                        && ((intorder ? num : 0.0) <= 20.0 * (double) prec + 20000.0);
    int_ok = integration_applicable(nu, z);
    c_first = first_cost(&asymp_first, kind, &B, series_plausible, prec);
    c_int = integration_cost(kind, &B, saddle_curvature(kind, nu, z), prec, c_first,
        acb_is_real(z) && arb_is_positive(acb_realref(z)), 0);

    return bessel_bb_better(prec, c_first, asymp_first, int_ok ? c_int : INFINITY,
        kind, bessel_bb_rfac(kind, nu, z), fother);
}

/* The estimates of the dispatch below for exact nu, z, for the jets
   (bessel_jet.c), which take the route the values would take: the cost
   of the series or the expansion (*c_first; *asymp_first if the
   expansion), and of the integration (*c_int, infinite where it does not
   apply); 0 if there are none */
int
_acb_hypgeom_bessel_costs(double * c_first, int * asymp_first, double * c_int,
    int kind, const acb_t nu, const acb_t z, slong prec)
{
    bessel_model B;
    double zn, num;
    int intorder, series_plausible;

    if (!acb_is_exact(nu) || !acb_is_exact(z)
        || acb_contains_zero(z) || !acb_is_finite(nu) || !acb_is_finite(z))
        return 0;

    zn = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    num = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));
    if (!isfinite(zn) || !isfinite(num) || zn > 1e300 || num > 1e300 || zn < 1e-300)
        return 0;

    intorder = (kind == KIND_Y || kind == KIND_K) && acb_contains_int(nu);
    bessel_model_init(&B, kind, nu, z, bessel_real_case(kind, nu, z), intorder, prec);
    series_plausible = (B.nser <= 10.0 * (16.0 * (double) prec + 480.0))
                        && ((intorder ? num : 0.0) <= 20.0 * (double) prec + 20000.0);
    *c_first = first_cost(asymp_first, kind, &B, series_plausible, prec);
    *c_int = integration_applicable(nu, z) ? integration_cost(kind, &B, saddle_curvature(kind, nu, z),
        prec, *c_first, acb_is_real(z) && arb_is_positive(acb_realref(z)), 0) : INFINITY;
    return 1;
}

static void
bessel_slack(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, slong slack);
static void
bessel_main(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, slong slack, int flags);

/* kind is J, Y, I or K; scaled is only allowed with I and K */
static void
bessel(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec)
{
    bessel_slack(res, kind, scaled, nu, z, prec, 0);
}

/* the larger of the radii of the real and imaginary parts */
static void
bessel_rad(mag_t r, const acb_t x)
{
    mag_max(r, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
}

/* Inexact input with a poor enclosure (wide balls, where the methods
   propagate the radii badly, as the series for nu +- 0.1 at |z| ~ 10):
   from the bounds along the planned contours on the input balls,
   F(m) +- (sup |dF/dnu| |nu - m_nu| + sup |dF/dz| |z - m_z|) by the mean
   value theorem on the convex balls, and 0 +- sup |F|; the smaller of
   these and res.  Unscaled functions only. */
static void
bessel_bounds_enclosure(acb_t res, int kind, const acb_t nu, const acb_t z, slong prec)
{
    mag_t M, Dz, Dnu, r, t, best;
    acb_t m, nm, zm;

    mag_init(M); mag_init(Dz); mag_init(Dnu); mag_init(r); mag_init(t); mag_init(best);
    acb_init(m); acb_init(nm); acb_init(zm);

    if (_acb_hypgeom_bessel_integration_bounds(M, Dz, Dnu, kind, nu, z))
    {
        if (acb_is_finite(res))
            bessel_rad(best, res);
        else
            mag_inf(best);

        /* 0 +- M */
        if (mag_cmp(M, best) < 0)
        {
            acb_zero(res);
            acb_add_error_mag(res, M);
            mag_set(best, M);
        }

        /* F(m) +- (Dnu |nu - m_nu| + Dz |z - m_z|) */
        mag_hypot(r, arb_radref(acb_realref(nu)), arb_radref(acb_imagref(nu)));
        mag_mul(r, r, Dnu);
        mag_hypot(t, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));
        mag_addmul(r, t, Dz);
        if (mag_cmp(r, best) < 0)
        {
            acb_get_mid(nm, nu);
            acb_get_mid(zm, z);
            bessel(m, kind, 0, nm, zm, FLINT_MIN(prec, 128));
            if (acb_is_finite(m))
            {
                acb_add_error_mag(m, r);
                bessel_rad(t, m);
                if (mag_cmp(t, best) < 0)
                    acb_set_round(res, m, prec);
            }
        }
    }

    mag_clear(M); mag_clear(Dz); mag_clear(Dnu); mag_clear(r); mag_clear(t); mag_clear(best);
    acb_clear(m); acb_clear(nm); acb_clear(zm);
}

/* (slack: a result which has this many bits less than what is aimed at
   is accepted, if it has one bit at least; for callers which need an
   absolute accuracy) */
static void
bessel_main(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, slong slack, int flags)
{
    double zn, num, nser, nlim, cancel, c_int, c_first;
    bessel_model B;
    int asymp_first;
    slong wp_next, need_wp;
    slong wp, acc_in, goal, target, accept, best_acc = -WORD_MAX;
    acb_t best, t;
    int inexact, real_case, round, series_plausible, intorder;
    int mid_tried = 0, mid_failed = 0, int_ok, int_tried = 0, int_done = 0, int_first, lazy;
    int easy = 0, turn_probe = 0;
    slong mprec;

    if (res == nu || res == z)
    {
        acb_init(t);
        bessel_main(t, kind, scaled, nu, z, prec, slack, flags);
        acb_swap(res, t);
        acb_clear(t);
        return;
    }

    /* reflection formulas: K_{-nu} = K_nu, and for integer n,
       J_{-n} = (-1)^n J_n, Y_{-n} = (-1)^n Y_n, I_{-n} = I_n; the
       methods below work better with Re(nu) >= 0 */
    if (acb_is_finite(nu) && arf_sgn(arb_midref(acb_realref(nu))) < 0
        && (kind == KIND_K || (acb_is_int(nu) && acb_is_exact(nu))))
    {
        acb_init(t);
        acb_neg(t, nu);
        bessel_main(res, kind, scaled, t, z, prec, slack, flags);
        if ((kind == KIND_J || kind == KIND_Y)
            && !arf_is_int_2exp_si(arb_midref(acb_realref(nu)), 1))
            acb_neg(res, res);
        acb_clear(t);
        return;
    }

    /* For a large negative real order -mu which is not an integer
       (mu >= 2^40), the connection formulas
         J_{-mu} = cos(pi mu) J_mu - sin(pi mu) Y_mu,
         Y_{-mu} = sin(pi mu) J_mu + cos(pi mu) Y_mu,
         I_{-mu} = I_mu + (2/pi) sin(pi mu) K_mu,
       with sin and cos of the exact order (whose fractional part may lie
       below the precision): the direct methods would work with the
       rounded nu + 1 or would have to plan contours around saddles near
       Re w = +/- log |nu|.  The terms do not cancel except near zeros of
       the function; the precision is raised by the bits lost, for exact
       input. */
    if (acb_is_finite(nu) && acb_is_finite(z) && arb_is_zero(acb_imagref(nu))
        && arf_sgn(arb_midref(acb_realref(nu))) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 40) >= 0
        && kind != KIND_K && !acb_contains_zero(z))
    {
        acb_t mnu, A, Bv, sn, cs;
        slong wq = prec + 10, acc, iter;

        acb_init(mnu); acb_init(A); acb_init(Bv); acb_init(sn); acb_init(cs);
        acb_init(t);
        acb_neg(mnu, nu);
        /* sin and cos of pi mu with mu = -nu > 0 (the formulas above are
           for the order -mu) */
        acb_sin_cos_pi(sn, cs, mnu, prec + 20);

        for (iter = 0; iter < 3; iter++)
        {
            if (kind == KIND_I)
            {
                bessel_main(A, KIND_I, scaled, mnu, z, wq, slack, flags);
                bessel_main(Bv, KIND_K, scaled, mnu, z, wq, slack, flags);
                if (scaled)
                {
                    acb_mul_2exp_si(t, z, 1);
                    acb_neg(t, t);
                    acb_exp(t, t, wq);
                    acb_mul(Bv, Bv, t, wq);
                }
                acb_mul(Bv, Bv, sn, wq);
                arb_const_pi(acb_realref(t), wq);
                arb_zero(acb_imagref(t));
                acb_div(Bv, Bv, t, wq);
                acb_mul_2exp_si(Bv, Bv, 1);
                acb_add(res, A, Bv, prec);
            }
            else
            {
                bessel_main(A, KIND_J, 0, mnu, z, wq, slack, flags);
                bessel_main(Bv, KIND_Y, 0, mnu, z, wq, slack, flags);
                if (kind == KIND_J)
                {
                    acb_mul(A, A, cs, wq);
                    acb_mul(Bv, Bv, sn, wq);
                    acb_sub(res, A, Bv, prec);
                }
                else
                {
                    acb_mul(A, A, sn, wq);
                    acb_mul(Bv, Bv, cs, wq);
                    acb_add(res, A, Bv, prec);
                }
            }

            acc = acb_rel_accuracy_bits(res);
            if (acc >= prec - 5 - slack || !acb_is_exact(nu) || !acb_is_exact(z)
                || !acb_is_finite(res) || acc < -prec)
                break;
            wq += FLINT_MIN(prec - acc, 2 * prec) + 10;
        }

        acb_clear(mnu); acb_clear(A); acb_clear(Bv); acb_clear(sn); acb_clear(cs);
        acb_clear(t);
        return;
    }

    real_case = bessel_real_case(kind, nu, z);

    if (!acb_is_finite(nu) || !acb_is_finite(z) || acb_contains_zero(z))
    {
        method_nointegration(res, kind, scaled, nu, z, prec);
        goto finish;
    }

    /* A ball z which meets the cut (-inf, 0] from both sides (Y and K,
       and J and I unless nu is an exact integer, where they are
       entire): no method gives more than the jump of the function,
       which the previous implementation encloses in a fraction of the
       time of the integrals on the two sides (J_{1/3} on
       -5 + (+/- 10^-10) (1 + i): 6 microseconds instead of 0.7 ms at
       64 bits). */
    if (arb_contains_zero(acb_imagref(z)) && !arb_is_exact(acb_imagref(z))
        && !arb_is_positive(acb_realref(z))
        && !((kind == KIND_J || kind == KIND_I) && acb_is_int(nu) && acb_is_exact(nu)))
    {
        method_nointegration(res, kind, scaled, nu, z, prec);
        goto finish;
    }

    zn = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    num = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));

    /* inputs not faithfully representable as doubles: the cost
       estimate below is meaningless there, and the series and
       asymptotic expansions handle all such inputs quickly */
    if (!isfinite(zn) || !isfinite(num)
        || zn > 1e300 || num > 1e300 || zn < 1e-300)
    {
        method_extreme(res, kind, scaled, nu, z, prec);
        goto finish;
    }

    inexact = !acb_is_exact(nu) || !acb_is_exact(z);

    /* the goal is capped by the relative accuracy of the inputs (that
       of nu relative to max(1, |nu|)):
       nothing more is attainable, and hopeless input balls then
       terminate after the first cheap attempt; the target also
       accounts (heuristically) for the conditioning */
    if (inexact)
    {
        acc_in = acb_rel_one_accuracy_bits(nu);
        target = acb_rel_accuracy_bits(z);
        acc_in = FLINT_MIN(acc_in, target);
        acc_in = FLINT_MAX(acc_in, 0);
        goal = FLINT_MIN(prec, acc_in);
        target = _acb_hypgeom_bessel_attainable_accuracy(kind, scaled, nu, z, num, zn, prec);
        target = FLINT_MIN(goal, target);
    }
    else
    {
        acc_in = WORD_MAX;
        goal = target = prec;
    }

    /* Accept results this close to the target.  For inexact input the
       target is only a heuristic estimate of what is attainable; a
       result short of it is compared with the integration on the
       input balls. */
    accept = target - (inexact ? 4 : 5);
    if (slack > 0)
        accept = FLINT_MAX(accept - slack, 1);

    /* Input which is as accurate as the precision (the result of
       rounding at this precision, as a rule): up to 1000 bits, a first
       result on the input balls which is a few more bits short is
       accepted, since the function at the midpoints with a bound for
       the variation costs several times as much there, and the caller
       has more bits for less by raising the precision. */
    lazy = inexact && prec <= 1000 && acc_in >= prec - 16;

    /* nothing is attainable: direct interval propagation is as good as
       anything, quickly */
    if (goal <= 0 || target < 4)
    {
        /* (unless the function is monotone: the corners of the box) */
        if (!(inexact && monotone_applicable(kind, scaled, nu, z)
                && monotone_route(res, kind, scaled, nu, z, FLINT_MIN(prec, 64), FLINT_MIN(prec, 64))))
            method_nointegration(res, kind, scaled, nu, z, prec);
        goto finish;
    }

    /* The easiest cases, before any estimates (which cost a
       microsecond, as much as these functions at low precision): the
       first attempt as it would be made below.  If the result is not
       accurate, everything follows as usual, with this result for the
       first attempt.

       J and I with Re(nu) >= 0 where the terms of the series decrease
       from the first one, |z|^2 < 4 (|nu| + 2): the series, which
       loses nothing.

       K with |z| far beyond |nu|^2 and beyond the precision: its
       expansion, whose terms decrease from the first one to less than
       the precision. */
    if (slack == 0 && !(!inexact && prec >= BESSEL_BB_PREC && acb_bits(nu) <= prec / 256
                && acb_bits(z) >= 256))
    {
        /* (not for the candidates of the bit-burst algorithm, which at
           high precision costs less unless very close to 0 or infinity
           in the scaled variables, see below: at 10^6 bits, K_10.25(z ~
           10^6) 24 s by the expansion against 3.8 s, at 10^7 bits
           J_10.25(z ~ 1) 322 s by the series against 181 s) */
        slong p = prec + 10 + FLINT_MIN(prec / 40, 15);

        if ((kind == KIND_J || kind == KIND_I)
            && arf_sgn(arb_midref(acb_realref(nu))) >= 0
            && zn * zn < 4.0 * (num + 2.0))
        {
            if (inexact)
                method_nointegration(res, kind, scaled, nu, z,
                    FLINT_MIN(prec, goal + (slong) FLINT_MIN((double) goal, 1.45 * zn)) + 30);
            else if (kind == KIND_I)
                method_series(res, kind, scaled, nu, z, p);
            else
                method_nointegration(res, kind, scaled, nu, z, p);
            easy = 1;
        }
        else if (kind == KIND_K && !inexact && zn >= 64.0 * (num * num + 1.0)
            && 2.885 * zn >= (double) prec + 40.0)
        {
            method_asymp(res, kind, scaled, nu, z, p);
            easy = 2;
        }
        /* Y and K of a large integer order with |z|^2 << |nu|: the
           truncated finite sum of the limit formula (whose full sum and
           the series in the order have |nu| terms) */
        else if ((kind == KIND_Y || kind == KIND_K) && !inexact && num >= 64.0
            && zn * zn <= 0.5 * num && acb_is_int(nu)
            && bessel_note('o', p) && _acb_hypgeom_bessel_yk_int_order(res, kind, scaled, nu, z, p))
        {
            easy = 3;
        }
        /* Y and K of a large integer order n from about the turning point
           down, at short z > 0: the recurrence forward from the orders 0
           and 1 (bessel_bb.c), where the series of the limit formula with
           the order as a series cost much; measured: Y_n(z), n = 180224,
           z = 0.5 n, 0.8 n at 33220 bits 15 and 22 s against 0.14 s, z =
           0.95 n, 1.2 n over 60 s against 0.23 and 0.14 s; n = 400000, z =
           0.8 n at 10^5 bits 137 against 0.45 s; n = 10000, z = 0.8 n at
           2048 bits 51 against 4 ms; K_n(0.8 n), n = 50000 at 33220 bits 5.6
           against 0.04 s, n = 180224 at 65536 bits over 2 minutes.  Not for
           much larger n, where the other methods cost less than the n
           steps (Y_n(0.8 n), n = 10^6 at 33220 bits 0.35 against 1.0 s, n =
           2000 at 128 bits 0.05 against 0.7 ms), nor for K at z beyond
           the turning point (whose expansion is short); for complex z
           with the Hankel function in its stable direction for Y:
           Y_n(z), n = 10000, z = 8000 - 1846i at 8192 bits 0.83 against
           0.03 s, K 1.2 against 0.02 s */
        else if ((kind == KIND_Y || kind == KIND_K) && !inexact && !scaled
            && prec >= 256 && acb_is_int(nu) && acb_is_real(nu)
            && arb_is_positive(acb_realref(z)) && acb_bits(z) <= 256
            && num >= FLINT_MIN(0.5 * prec, (kind == KIND_Y) ? 4000.0 : 2000.0)
            && num <= ((kind == KIND_Y) ? 8.0 : 3.0) * prec
            && zn <= ((kind == KIND_Y) ? 2.0 : 1.6) * num
            && zn >= ((kind == KIND_Y) ? 0.25 : 0.0) * num
            && bessel_note('r', prec) && _acb_hypgeom_bessel_yk_int_rec(res, kind, nu, z, prec))
        {
            easy = 4;
        }

        if (easy && acb_is_finite(res)
            && acb_rel_accuracy_bits(res) >= ((inexact && acb_is_exact(nu)) ? target - 2 : accept - (lazy ? LAZY_SLACK : 0)))
        {
            acb_set_round(res, res, prec);
            goto finish;
        }
    }

    /* number of terms of the 0F1 series (the connection formulas for Y
       and K cost a small multiple); at integer order, Y and K are
       computed from a limit formula which also includes a finite sum of
       |nu| terms (this is feasible for moderately large |nu|) */
    intorder = (kind == KIND_Y || kind == KIND_K) && acb_contains_int(nu);
    nlim = intorder ? num : 0.0;
    bessel_model_init(&B, kind, nu, z, real_case, intorder, goal);
    nser = B.nser;

    series_plausible = (nser <= 10.0 * (16.0 * (double) goal + 480.0))
                        && (nlim <= 20.0 * (double) goal + 20000.0);

    /* precision for the midpoint evaluation */
    mprec = (acc_in < prec - 30) ? acc_in + 30 : prec;

    /* the integration goes first when it is expected to be cheaper
       than the series (at the precision raised by the cancellation it
       must absorb) or the asymptotic expansion, where that converges */
    int_ok = integration_applicable(nu, z);
    cancel = fmin(B.cancel, 1e9);
    c_first = first_cost(&asymp_first, kind, &B, series_plausible, goal);
    c_int = integration_cost(kind, &B, saddle_curvature(kind, nu, z), FLINT_MIN(prec, mprec), c_first,
        acb_is_real(z) && arb_is_positive(acb_realref(z)), inexact);

    /* (with an inexact nu, no direct attempt with the expansion where
       its terms grow far beyond the sum, see below: it then takes the
       evaluations of the midpoint route; Y_{10^4 + 1/3}(10^5) at 3333
       bits, 45 ms that way and 9 ms by the integration) */
    if (asymp_first && inexact && !acb_is_exact(nu) && B.hp
        && B.asumloss >= 16.0 + 0.1 * (double) goal)
        c_first *= (acb_is_exact(z) ? 2.0 : 4.0) * (real_case ? 1.0 : 3.0);

    int_first = int_ok && (c_int < c_first);

    /* (at high precision with exact input, by the measured costs against
       the estimates, as in bessel_bb_better: the series about 2 to 3.5
       times its estimate from 10^5 to 332193 bits, the expansion 19 to 35
       times, the integration 0.6 times; Y_nu(z), nu ~ 2^60, z ~ 2^40 of
       full length, at 2 10^5 bits by the series 16 s for an estimate of
       6.2 s, the integration 6.8 s); only for z of many bits, where
       these were measured: for data of few bits the estimates are within
       about 2 times of the costs from 8192 to 10^5 bits (geometric means
       0.65 to 1.3 for the series, the expansion and the integration over
       J, Y, I, K at nu = 10.25, 2^a 11/8 + 1/4 and complex nu, z from
       nu / 5 to 16 nu), and I_nu(16 nu), nu = 180224.25, at 65536 bits
       took 0.45 s by the integration against 0.12 s by the expansion) */
    if (int_ok && !inexact && prec >= BESSEL_BB_PREC && acb_bits(z) >= 256)
    {
        double pp = (double) prec / 332193.0;
        double f = asymp_first ? ((kind == KIND_K) ? 14.7 : 12.4) * pow(pp, 0.8)
                               : 3.5 * pow(pp, 0.45) * pow(fmax(pp, 1.0), 0.25);
        int_first = (0.6 * c_int < f * c_first);
    }

    /* (J, Y close to the turning point, for exact data of few bits from
       SD_TURN_PREC bits: the integration first, with the series at the
       turning point by binary splitting, real or Gaussian rational,
       sd_cubic.c, which the estimates do not see; at 33220 bits, nu ~
       2^20 (11/8 + 3i/8), z = nu +- 2 nu^(1/3): 3.6 and 1.9 s against 23
       and 3.5 s by the series; real nu: 0.5 against 1.0 s; 10^5 bits,
       nu ~ 2^20: 0.28 against 6.7 s; from 2048 bits: 2.5-4 times
       faster at 2048-16384 bits for nu ~ 2^17 ... 2^40, real and complex.
       Only where the curvature |A| ~ 2 nu^(2/3) is at least about
       11 prec^(2/3), 13 prec^(2/3) for J with real data (measured at
       4096 ... 10^5 bits; J_nu(nu - 2 nu^(1/3)), nu ~ 2^17 11/8, at 12288
       bits 0.19 s by the series against 0.43 s): below, the integration
       costs more, nu = 1400 at 20500 bits 6.7 s against 0.02 s by the
       series; and only for |nu| >= 12 prec, where the plan of the cubic
       kernel succeeds: below, the pieces next to the turning point go to
       the Taylor chords, J_nu(z), nu ~ 2^18 (11 + 3i) / 8, z ~ nu + 1200 of
       few bits, at 10^5 bits 235 s against 21 s by the series) */
    /* (farther from the turning point, up to |A|^2 ~ |nu| prec, where the
       series at the turning point applies in a band whose width the
       estimates do not resolve and outside of which the integration
       falls back to the quadrature: the integration first without the
       quadrature, which fails within the planning (4-8 ms at 2048 and
       4096 bits) where it does not apply; from 4096 bits, for Y, for
       complex data, and for J with real data from |nu| = 24 prec, where
       the series is cheaper below.  Measured at z = nu + d nu^(1/3),
       nu = 12 prec ... 32 prec + 1/4, |d| <= 32: Y at 4096 bits, d = 8,
       nu = 16 prec, 426 against 41 ms (the 0F1 series at J_-nu fell
       short and was repeated at a higher precision), geomean 0.75 for J
       and Y; complex nu, z (1 + 3i/8): Y 1102 against 167 ms, geomean
       0.70; at 8192 bits Y 0.23-0.47 times where it applies, J at nu =
       24 prec 0.56-0.66 times, but J at 12 and 16 prec 1.3-6.7 times;
       at 2048 bits no gain) */
    turn_probe = 0;
    if (int_ok && !int_first && !inexact && (kind == KIND_J || kind == KIND_Y)
        && prec >= SD_TURN_PREC && acb_bits(nu) <= prec / 64 && acb_bits(z) <= prec / 64)
    {
        double absA = saddle_curvature(kind, nu, z), p23 = pow((double) prec, 2.0 / 3.0);
        if (num >= 12.0 * (double) prec && absA >= 11.0 * p23)
        {
            if (absA * absA < 0.05 * num * (double) prec
                && absA >= ((kind == KIND_J && acb_is_real(nu) && acb_is_real(z)) ? 13.0 : 11.0) * p23)
                int_first = 1;
            else if (absA * absA < num * (double) prec && prec >= 4096
                && (kind == KIND_Y || !(acb_is_real(nu) && acb_is_real(z)) || num >= 24.0 * (double) prec))
                turn_probe = 1;
        }
    }

    /* (J, Y at real z in the band of a turning point at high precision,
       where the integration would fall back to the quadrature: by the
       recurrence in the order from outside the band, see bessel_bb.c;
       J_nu, Y_nu, nu ~ 5 10^6, z ~ 0.93 nu at 2 10^5 bits: minutes by
       the quadrature.  For z of few bits; for z and nu of many bits
       (the bit-burst algorithm below takes nu of few bits, with its
       start values from here) only where the series cancels by more
       than prec bits and the expansion is not first: the products of
       the recurrence then have full-length entries, about 8 m
       multiplications for m ~ 3-4.5 prec, which the series and the
       expansion beat elsewhere (for Y, the cancellation of J_nu, which
       its series route computes).  J_nu(z), nu ~ 193244, z ~ 1.085 nu,
       at 33220 bits: 199 s by the series (cancelling 184000 bits, a
       division by a full-length number per term), 14 s that way; Y at
       nu ~ 120000, z ~ 1.085 nu, 20000 bits: 293 against 5 s; nu ~
       419680, z ~ 0.26 nu and 1.035 nu at 10^5 bits: 1.2 and 14 s by
       the series (20600 bits) and the expansion, 323 and 136 s that
       way) */
    if (!inexact && !scaled && (kind == KIND_J || kind == KIND_Y) && prec >= 20000
        && (acb_bits(z) < 256 || (acb_bits(nu) > prec / 256 && !asymp_first
            && bessel_j_cancellation(kind, &B, nu, z, real_case, goal) >= (double) prec))
        && bessel_note('d', prec) && _acb_hypgeom_bessel_jy_band(res, kind, nu, z, prec))
        goto finish;

    /* High precision, exact z of many bits, nu of few bits: the
       bit-burst algorithm (bessel_bb.c) from a point of few bits close
       to z, where it is expected to be cheaper than the other methods,
       see bessel_bb_better. */
    /* (not at small half-integer orders, where the terminating
       expansions below are exact and short: K_(1/2)(z) at 2 10^5 bits
       took 0.49 s that way against 3.6 ms at 10^5 bits) */
    if (!inexact && acb_bits(nu) <= prec / 256 && acb_bits(z) >= 256
        && !(half_order(nu) && num < 1000.0 && half_order_loss(&B, kind) <= (double) goal)
        && ((prec >= BESSEL_BB_PREC
                && bessel_bb_better(prec, c_first, asymp_first, int_ok ? c_int : INFINITY,
                    kind, bessel_bb_rfac(kind, nu, z), 1.0))
            || bessel_bb_transition(kind, nu, z, prec))
        && bessel_note('b', prec) && _acb_hypgeom_bessel_bb(res, kind, scaled, nu, z, prec))
        goto finish;

    acb_init(best);
    acb_init(t);
    /* (no candidate yet; before the probe, whose result is kept as a
       candidate if it falls short: best_acc refers to it) */
    acb_indeterminate(best);

    /* (the integration near a turning point without the quadrature, see
       above) */
    if (turn_probe)
    {
        if (bessel_note('q', prec) && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, prec,
                flags | ACB_HYPGEOM_BESSEL_NOQUAD))
        {
            int_tried = int_done = 1;
            keep_best(best, &best_acc, t);
        }
        if (best_acc >= accept)
            goto done;
    }

    /* (inexact input where the saddle-point series applies: the
       integration, at the cost of one evaluation, see sd_series.c) */

    /* Inexact input whose midpoint is close to a turning point: the
       series with the cubic kernel (sd_cubic.c) applies to exact
       parameters only, and the integration on the balls is then a
       quadrature.  The evaluation at the midpoint with the propagated
       error (the derivatives bounded along the contour) goes first if
       its estimated cost is well below that of the quadrature. */
    if (inexact && int_ok && mprec >= 400)
    {
        double c_mid = integration_cost(kind, &B, saddle_curvature(kind, nu, z), mprec, c_first,
            acb_is_real(z) && arb_is_positive(acb_realref(z)), 0);

        if (2.0 * c_mid + 200.0 < c_int)
        {
            mid_tried = 1;
            midpoint_route(t, &mid_failed, kind, scaled, nu, z, mprec);
            keep_best(best, &best_acc, t);
            if (best_acc >= accept)
                goto done;
        }
    }

    /* A half-integer order: the terminating expansions, if they cost
       less than the other methods with the bits that their terms lose
       (once more with the missing bits if the estimate was short); also
       for a ball z, through which the elementary functions propagate
       the error as they should. */
    if (half_order(nu) && num < 1e7
        && !(kind == KIND_Y && !arb_is_positive(acb_realref(z))))
    {
        double loss = half_order_loss(&B, kind), ch;
        int i;

        for (i = 0; i < 2 && loss <= 3.0 * (double) goal + 100.0; i++)
        {
            ch = 5.0 + (num + 20.5) * asymp_term_cost((double) goal + 30.0 + loss)
                    * ((kind == KIND_K) ? 0.45 : 1.0);

            if (!(ch < fmin(c_first, int_ok ? c_int : INFINITY)))
                break;

            method_asymp(t, kind, scaled, nu, z, prec + 12 + (slong) loss);
            keep_best(best, &best_acc, t);

            if (best_acc >= accept)
                goto done;

            if (!acb_is_finite(t))
                break;

            loss += (double) accept - fmax((double) acb_rel_accuracy_bits(t), 0.0) + 10.0;
        }
    }

    /* A long series with exact nu and z of few bits, which is summed by
       binary splitting: with the whole cancellation, where the rounds
       below would not get there (they limit the precision to five
       times the goal and the peak of the terms to the index 4 prec),
       if it costs less than the asymptotic expansion and less than
       three quarters of the integration.  For J_nu(nu) at
       nu = 10^5 and 3333 bits the series loses 78000 bits and takes 65
       milliseconds, the integration 300 with the nodes at hand. */
    if (!inexact && B.shortin && B.hp && series_plausible && kind != KIND_Y && !asymp_first && !int_first
        && (nser > 4.0 * (double) prec + 1000.0 || cancel > 4.0 * (double) goal)
        && cancel < 1e6 && goal >= prec)
    {
        slong swp = goal + 30 + (slong) cancel;

        if (1.2 * series_cost(kind, &B, swp) < 0.75 * (int_ok ? c_int : INFINITY))
        {
            method_series(t, kind, scaled, nu, z, swp);
            keep_best(best, &best_acc, t);

            if (best_acc >= accept)
                goto done;
        }
    }

    /* The initial working precision: with the cancellation of the
       series, when that is the method to be used.  With inexact input,
       the goal may be below prec; the series can still lose up to
       ~1.45 |z| bits to cancellation (which is only recovered by
       increasing the working precision for exact input). */
    wp = goal;
    if (goal < prec)
        wp = FLINT_MIN(prec, goal + (slong) FLINT_MIN((double) goal, 1.45 * zn));
    else if (series_plausible && !asymp_first)
        /* (at most four times the goal, but up to 1024 bits in any case:
           J_1000.25(900) at 128 bits loses 598 bits, which the estimate
           gives within 10, and the cap at 4 goal took a second sum) */
        wp = goal + (slong) FLINT_MIN(cancel, fmax(4.0 * (double) goal, 1024.0));

    for (wp = wp + 30, round = 0; wp <= 16 * goal + 480;
            wp = wp_next, round++)
    {
        int m, series_first, series_done = 0, asymp_done = 0, asymp_bad = 0;
        slong iter_start_acc = best_acc, swp;

        need_wp = WORD_MAX;

        /* the cheaper of the series and the expansion comes first */
        series_first = !asymp_first;

        /* the series with guard bits for its cancellation (which the
           working precision includes if the series is the first choice) */
        swp = wp;
        if (!inexact && asymp_first && goal >= prec)
            swp += (slong) FLINT_MIN(cancel, 4.0 * (double) goal);

        /* First, unless the integration is expected to be cheaper, the
           series-and-asymptotics implementation, which is tuned for
           the easy cases, or the asymptotic expansion.  Only the
           implementation of J raises the precision by the cancellation
           of the series. */
        if (round == 0 && (!int_first || easy))
        {
            /* (guard bits for the rounding errors: a few more at high
               precision, where the sums are longer) */
            slong p0 = prec + 10 + FLINT_MIN(prec / 40, 15);
            int conv, direct, series0;

            /* The expansion directly: for K as soon as it converges
               (its series cancels heavily); where it is the cheaper
               method by the estimates (at low precision, where the
               simpler estimates are used, the implementations of J and
               I switch from the series by themselves instead); and for
               inexact input well beyond the turning point, where there
               is no cancellation to inflate the input radii (with inexact
               input, never where the terms grow far beyond the sum, which
               inflates the radii as much: Y_nu(10 nu) with an inexact
               nu = 10^4 + 1/3 at 3333 bits loses 735 bits; with |nu| =
               1000, 82 bits, which costs about ten at 1000 bits and is
               allowed).  At low precision also with exact input where
               the terms grow beyond the sum by more than a few bits,
               for which the implementations have no guard bits (J_nu(z), nu ~ (-0.53 + 1.4 i) 10^6, |z| ~ 5.6 10^9,
               a peak of 287 bits, at 128 bits: the expansion at 141 and
               then at 717 bits, 2.2 ms). */
            conv = asymp_converges(&B, goal);
            direct = conv && (kind == KIND_K
                    || ((B.hp || (!inexact && B.aloss > 16.0))
                        && asymp_first && !(inexact && B.asumloss >= 16.0 + 0.1 * (double) goal))
                    || (inexact && zn > 1.9 * num + 2.0 && B.asumloss < 16.0 + 0.1 * (double) goal))
                && !(kind == KIND_Y && !arb_is_positive(acb_realref(z)));

            /* With exact input, when the series is the choice: the
               series itself for I and K (whose implementations only
               choose between the series and the expansion, by a simpler
               criterion and without guard bits for the latter), and
               also for J where its implementation would choose the
               expansion.  Otherwise the implementation of J raises the
               precision of the series by its cancellation. */
            series0 = !inexact && !direct && !asymp_first
                && (kind == KIND_I || kind == KIND_K
                    || (kind == KIND_J && zn >= 8.0 && 2.0 * zn >= (double) p0
                        && _acb_hypgeom_bessel_asymp_converges(nu, z, p0)));

            if ((kind != KIND_J || series0) && !direct
                && (series0 || !(conv && 2.0 * zn >= (double) p0)))
                p0 += (slong) FLINT_MIN(cancel, 4.0 * (double) goal);

            /* (with an inexact z, the cancellation of the series
               inflates the radius regardless of the precision (for Y
               at a noninteger order, that of the series with -nu, which
               is of the size of Y, as well), and so
               does the expansion close to where it stops converging;
               the evaluation at the midpoint is then better: the
               implementation of J does that by itself at integer
               orders, with a bound for the derivative which is of the
               right size where the function oscillates) */
            if (easy || !(inexact && ((kind == KIND_Y && !B.intorder)
                        ? fmax(cancel, B.cancel_neg) : cancel)
                        >= (acb_is_exact(nu) ? 4.0 : 16.0)
                    && !(asymp_converges(&B, goal) && zn > 1.9 * num + 2.0 && B.asumloss < 16.0 + 0.1 * (double) goal)
                    && !(kind == KIND_J && zn >= 8.0 && zn > num && acb_is_int(nu))))
            {
                if (easy)
                {
                    /* (the attempt before the estimates) */
                    acb_set(t, res);
                    asymp_done = (easy == 2);
                    series_done = (easy == 1) && !inexact;
                }
                else if (direct)
                {
                    /* (for inexact input, no more bits than the input
                       is good for: the expansion would be summed to
                       its smallest term) */
                    method_asymp(t, kind, scaled, nu, z,
                        inexact ? FLINT_MIN(wp, goal + 20) + (slong) FLINT_MIN(B.aloss, (double) goal + 100.0)
                                : asymp_prec(&B, p0));
                    asymp_done = 1;
                    asymp_bad = asymp_truncated(t, &B, inexact, accept, asymp_prec(&B, p0));
                }
                else if (series0)
                {
                    method_series(t, kind, scaled, nu, z, p0);
                    series_done = 1;
                }
                else
                {
                    method_nointegration(t, kind, scaled, nu, z, inexact ? wp : p0);
                    /* (this is the series, for exact input) */
                    series_done = !inexact;
                }
                keep_best(best, &best_acc, t);
                /* (if only z is inexact, the evaluation at the midpoint
                   is cheap and nearly optimal: less slack) */
                if (best_acc >= ((inexact && acb_is_exact(nu)) ? target - 2 : accept - (lazy ? LAZY_SLACK : 0)))
                    goto done;

                /* (an inexact z only, close to a zero of the function,
                   say: the result is final if its radius is within
                   three bits of that of the image of the ball; within
                   four close to a zero of J or Y, where that takes no
                   function value) */
                if (inexact && acb_is_exact(nu)
                    && (oscillatory_enclosure_is_tight(best, kind, B.nr, B.zr, z, real_case, 5)
                        || ode_enclosure_is_tight(best, kind, scaled, nu, z, zn, real_case, 3, !direct)))
                    goto done;

                /* (likewise for an inexact nu: the radius of the image
                   of its ball) */
                if (inexact && !acb_is_exact(nu) && best_acc > 0
                    && nu_enclosure_is_tight(best, kind, scaled, nu, z, num, zn, real_case, 3, !direct))
                    goto done;

                /* a near miss with exact input is a matter of guard
                   bits: the accuracy is recovered bit for bit */
                if (!inexact && best_acc > 0)
                {
                    wp += (accept - best_acc) + 20;
                    asymp_done = asymp_bad;
                    series_done = 0;
                    swp = wp;
                    if (asymp_first && goal >= prec)
                        swp += (slong) FLINT_MIN(cancel, 4.0 * (double) goal);
                }
            }

            /* inexact z only: the evaluation at the midpoint with the
               derivative bounded through the differential equation */
            if (inexact)
            {
                int ode = midpoint_route_ode(t, &mid_failed, kind, scaled, nu, z, zn, mprec);

                if (ode)
                {
                    keep_best(best, &best_acc, t);
                    if (best_acc >= accept || ode == 2)
                        goto done;
                }
            }
        }

        /* inexact input which the first attempt has not settled: the
           corners of the box where the function is monotone (the
           optimal enclosure), and otherwise, for an inexact nu, the
           midpoint of nu with a cheap bound for the derivative; both
           at the cost of evaluations with exact nu */
        if (round == 0 && inexact && !int_first)
        {
            /* (the corners for wide boxes, where two evaluations at the
               accuracy of the input are cheap and the bounds of the
               first order are not sharp; for narrow balls at a high
               precision, one evaluation and a cheap radius are better) */
            if (acc_in <= MONOTONE_MAX_ACC && monotone_applicable(kind, scaled, nu, z))
            {
                if (monotone_route(t, kind, scaled, nu, z, mprec, prec))
                {
                    keep_best(best, &best_acc, t);
                    goto done;
                }
            }
            else if (!acb_is_exact(nu)
                && (acb_is_exact(z) ? 2.0 : 4.0) * (real_case ? 1.0 : 3.0)
                    * ((kind == KIND_Y && !acb_is_exact(z)) ? 2.5 : 1.0) * c_first < c_int)
            {
                /* (two evaluations, each of them two for an inexact z,
                   which cost more than estimated for complex
                   arguments, and for Y on a ball: unless the
                   integration on the input balls costs less) */
                int status = midpoint_route_cauchy(t, kind, scaled, nu, z, num, zn, mprec);

                /* (final if the bound is about as good as possible:
                   close to a zero of the function, say, the accuracy
                   which is aimed at cannot be had) */
                keep_best(best, &best_acc, t);
                if (best_acc >= accept || status == 2)
                    goto done;
            }
        }

        /* the integration, first when expected to be cheapest overall,
           or once it is cheaper than the next round of the series and
           expansions */
        if (int_ok && !int_tried
            && (int_first || c_int <= (series_first ? series_cost(kind, &B, wp) : asymp_cost(kind, &B, wp))))
        {
            int_tried = 1;
            if (bessel_note('i', inexact ? mprec : prec) && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, inexact ? mprec : prec, flags))
            {
                int_done = 1;
                /* (this is as good as it gets for inexact input, as a
                   rule: see AFTER_INTEGRATION_INEXACT) */
                keep_best(best, &best_acc, t);
                if (best_acc >= accept)
                    goto done;
                if (inexact && acb_rel_accuracy_bits(t) > 0)
                {
                    AFTER_INTEGRATION_INEXACT();
                    goto done;
                }
            }
        }

        /* inexact inputs: once the working precision exceeds the
           input accuracy, direct interval propagation cannot gain
           more; evaluate at the midpoint with certified derivative
           bounds for the input radii instead */
        if (inexact && !mid_tried && acc_in <= wp - 30)
        {
            mid_tried = 1;

            /* the integration evaluates on the input balls directly,
               and is preferred unless much more expensive */
            if (int_ok && !int_tried && c_int <= 1.5 * (c_first + 150.0))
            {
                int_tried = 1;
                if (bessel_note('i', inexact ? mprec : prec) && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, inexact ? mprec : prec, flags))
                {
                    int_done = 1;
                    /* (this is as good as it gets for inexact input, as
                       a rule: see AFTER_INTEGRATION_INEXACT) */
                    keep_best(best, &best_acc, t);
                    if (best_acc >= accept)
                        goto done;
                    if (acb_rel_accuracy_bits(t) > 0)
                    {
                        AFTER_INTEGRATION_INEXACT();
                        goto done;
                    }
                }
            }

            midpoint_route(t, &mid_failed, kind, scaled, nu, z, mprec);
            keep_best(best, &best_acc, t);

            /* the midpoint result is as good as this route gets; if it
               falls far short (the derivative bounds can be pessimistic
               for wide balls), integration with the input balls may do
               better, at a relatively high cost */
            if (best_acc >= FLINT_MIN(accept, target / 2))
                goto done;
            if (best_acc >= 2)
                break;
        }

        for (m = 0; m < 2; m++)
        {
            if ((m == 0) == series_first)
            {
                if (nser <= 4.0 * (double) prec + 1000.0 && series_plausible
                    && !(inexact && round == 0 && kind == KIND_Y)
                    && !series_done)
                {
                    /* (the integration first if the series has become
                       the more expensive of the two) */
                    TRY_INTEGRATION_IF(series_cost(kind, &B, swp));
                    method_series(t, kind, scaled, nu, z, swp);
                    keep_best(best, &best_acc, t);
                    series_done = 1;
                    NOTE_ATTEMPT();
                }
            }
            else if (kind == KIND_Y && !arb_is_positive(acb_realref(z)))
            {
                /* the Hankel expansions need Re(z) > 0; the series
                   method for Y also uses the asymptotic expansion of J
                   where appropriate */
                if (!series_done)
                {
                    acb_hypgeom_bessel_y_nointegration(t, nu, z, wp);
                    keep_best(best, &best_acc, t);
                    NOTE_ATTEMPT();
                }
            }
            else if (!asymp_done && !asymp_bad && (inexact || round >= 2 || asymp_converges(&B, accept)))
            {
                /* (with exact input, not where the expansion is not
                   expected to get there, unless nothing else has) */
                TRY_INTEGRATION_IF(asymp_cost(kind, &B, wp));
                /* (with guard bits for its own cancellation) */
                method_asymp(t, kind, scaled, nu, z,
                    inexact ? wp + (slong) FLINT_MIN(B.aloss, (double) wp + 100.0) : asymp_prec(&B, wp));
                keep_best(best, &best_acc, t);
                asymp_bad = asymp_bad || asymp_truncated(t, &B, inexact, accept, asymp_prec(&B, wp));
                asymp_done = asymp_bad;
                NOTE_ATTEMPT();
            }
            if (best_acc >= accept)
                goto done;
        }

        /* diminishing returns: cancellation is recovered at about one
           bit per extra bit of working precision; stop doubling when
           the accuracy is not recovering.  While nothing useful has
           been found, keep going (the method choices inside the series
           code can change at a higher precision, and the series may
           need more terms than a lower precision allows), unless the
           series is hopelessly long. */
        if (round >= 1 && best_acc < iter_start_acc + wp / 8
            && (best_acc > 0 || !series_plausible)
            && need_wp == WORD_MAX)
            break;

        /* the next working precision: where an attempt of this round
           has fallen short by a known number of bits (with exact
           input), that many more; otherwise doubled */
        wp_next = 2 * wp + 30;
        if (need_wp < wp_next)
            wp_next = FLINT_MAX(need_wp, wp + 30);
    }

    /* inexact inputs which are more accurate than the precision can
       still spoil the series (near a singularity in nu of the formulas
       used); the midpoint evaluation is cheap */
    if (best_acc < accept && inexact && !mid_tried)
    {
        midpoint_route(t, &mid_failed, kind, scaled, nu, z, mprec);
        keep_best(best, &best_acc, t);
    }

    if (best_acc < accept && int_ok && !int_tried && !mid_failed
        && bessel_note('i', inexact ? mprec : prec)
        && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, inexact ? mprec : prec, flags))
    {
        int_done = 1;
        keep_best(best, &best_acc, t);
    }

    /* the real-variable integral representations for I and K (for
       parameters too large for the contours to be planned) */
    if (best_acc < accept && !int_done
        && (kind == KIND_I || kind == KIND_K)
        && acb_is_real(nu) && acb_is_real(z)
        && arf_cmp_d(arb_midref(acb_realref(nu)), 0.51) > 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 60) < 0
        && arf_cmp_2exp_si(arb_midref(acb_realref(z)), -16) > 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 60) < 0)
    {
        acb_zero(t);
        if (kind == KIND_I)
            arb_hypgeom_bessel_i_integration(acb_realref(t), acb_realref(nu),
                acb_realref(z), scaled, prec + 30);
        else
            arb_hypgeom_bessel_k_integration(acb_realref(t), acb_realref(nu),
                acb_realref(z), scaled, prec + 30);
        keep_best(best, &best_acc, t);
    }

    if (best_acc < accept)
    {
        method_nointegration(t, kind, scaled, nu, z, prec);
        keep_best(best, &best_acc, t);
    }

done:
    acb_set_round(res, best, prec);
    acb_clear(best);
    acb_clear(t);

finish:
    if (!scaled && slack == 0 && (!acb_is_exact(nu) || !acb_is_exact(z))
        && acb_rel_accuracy_bits(res) < 4)
        bessel_bounds_enclosure(res, kind, nu, z, prec);
    if (real_case && acb_is_finite(res))
        arb_zero(acb_imagref(res));
}

static void
bessel_slack(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, slong slack)
{
    if (_acb_hypgeom_bessel_trace != NULL)
        _acb_hypgeom_bessel_trace->depth++;
    bessel_main(res, kind, scaled, nu, z, prec, slack, 0);
    if (_acb_hypgeom_bessel_trace != NULL)
        _acb_hypgeom_bessel_trace->depth--;
}

/* the dispatcher with flags (see impl.h): they apply to this evaluation
   and its reductions, not to the evaluations of the inexact routes and
   probes nested in it */
void
_acb_hypgeom_bessel_flags(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, int flags)
{
    if (_acb_hypgeom_bessel_trace != NULL)
        _acb_hypgeom_bessel_trace->depth++;
    bessel_main(res, kind, scaled, nu, z, prec, 0, flags);
    if (_acb_hypgeom_bessel_trace != NULL)
        _acb_hypgeom_bessel_trace->depth--;
}

void
acb_hypgeom_bessel_j(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    bessel(res, KIND_J, 0, nu, z, prec);
}

void
acb_hypgeom_bessel_y(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    bessel(res, KIND_Y, 0, nu, z, prec);
}

void
acb_hypgeom_bessel_i(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    bessel(res, KIND_I, 0, nu, z, prec);
}

void
acb_hypgeom_bessel_i_scaled(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    bessel(res, KIND_I, 1, nu, z, prec);
}

void
acb_hypgeom_bessel_k(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    bessel(res, KIND_K, 0, nu, z, prec);
}

void
acb_hypgeom_bessel_k_scaled(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    bessel(res, KIND_K, 1, nu, z, prec);
}

void
acb_hypgeom_bessel_jy(acb_t res1, acb_t res2, const acb_t nu, const acb_t z,
    slong prec)
{
    double zn, num;
    slong acc_in, goal, target, accept;
    acb_t t, u;
    int classic, hopeless, done = 0;

    zn = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    num = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));

    acb_init(t);
    acb_init(u);

    acc_in = acb_rel_one_accuracy_bits(nu);
    accept = acb_rel_accuracy_bits(z);
    acc_in = FLINT_MIN(acc_in, accept);
    acc_in = FLINT_MAX(acc_in, 0);
    goal = FLINT_MIN(prec, acc_in);
    target = _acb_hypgeom_bessel_attainable_accuracy(KIND_Y, 0, nu, z, num, zn, prec);
    accept = _acb_hypgeom_bessel_attainable_accuracy(KIND_J, 0, nu, z, num, zn, prec);
    target = FLINT_MIN(target, accept);
    target = FLINT_MIN(target, goal);
    accept = target - ((acb_is_exact(nu) && acb_is_exact(z)) ? 5 : 8);

    hopeless = goal <= 0 || target < 4 || !acb_is_finite(nu) || !acb_is_finite(z)
        || !isfinite(zn) || !isfinite(num);

    /* Y of a large integer order with |z|^2 << |nu|: the truncated limit
       formula in bessel (the joint methods have the full finite sum of
       |nu| terms, or the integration: 2 ms instead of 20 us for
       nu = 10^100, z = 2^-20 at 64 bits) */
    if (acb_is_int(nu) && acb_is_exact(nu) && acb_is_exact(z)
        && isfinite(num) && num >= 64.0 && num <= 1e300
        && (zn * zn <= 0.5 * num || zn < 1e-300) && !acb_contains_zero(z))
    {
        if (res1 != NULL)
            bessel(res1, KIND_J, 0, nu, z, prec);
        bessel(res2, KIND_Y, 0, nu, z, prec);
        acb_clear(t);
        acb_clear(u);
        return;
    }

    /* arguments beyond the range of doubles: the series and expansions
       with the bits of the exponents of z (see method_extreme) */
    if (acb_is_finite(nu) && acb_is_finite(z) && !acb_contains_zero(z)
        && isfinite(num) && num <= 1e300 && (!isfinite(zn) || zn > 1e300 || zn < 1e-300))
    {
        slong extra = _acb_hypgeom_bessel_extreme_bits(nu, z, prec);

        acb_hypgeom_bessel_jy_nointegration((res1 != NULL) ? t : NULL, u, nu, z, prec + extra);
        if ((res1 == NULL || bessel_real_case(KIND_J, nu, z)) && acb_is_finite(t))
            arb_zero(acb_imagref(t));
        if (bessel_real_case(KIND_Y, nu, z) && acb_is_finite(u))
            arb_zero(acb_imagref(u));
        if (res1 != NULL)
            acb_set_round(res1, t, prec);
        acb_set_round(res2, u, prec);
        acb_clear(t);
        acb_clear(u);
        return;
    }

    /* (where the bit-burst algorithm is the choice for J and Y, one by
       one: the joint methods below do not see it; H_nu(15 nu), nu ~ 5.2
       10^6, z of full length, at 50000 bits went to the expansion with
       its 3 10^5 terms) */
    if (!hopeless && acb_is_exact(nu) && acb_is_exact(z) && prec >= 20000
        && acb_bits(nu) <= prec / 256 && acb_bits(z) >= 256
        && _acb_hypgeom_bessel_bb_better(KIND_Y, nu, z, prec, 1.0))
    {
        if (res1 != NULL)
            bessel(res1, KIND_J, 0, nu, z, prec);
        bessel(res2, KIND_Y, 0, nu, z, prec);
        acb_clear(t);
        acb_clear(u);
        return;
    }

    /* where the series is short or the asymptotic expansion converges,
       computing J and Y together through the series and asymptotic
       expansions shares work; the result is kept if it is accurate */
    classic = hopeless || (zn < 24.0 && num < 64.0)
        || (_acb_hypgeom_bessel_asymp_converges(nu, z, prec + 10)
            /* (not where the terms of the expansion first grow for some
               |nu|^2 / (2|z|) terms, where J and Y one by one have cheaper
               methods: |z| ~ |nu|^1.5, nu ~ 10^5, at 512 bits 7 ms
               against 0.6 ms) */
            && !(num * num > zn * (16.0 + 0.25 * (double) prec)));

    if (classic)
    {
        /* (with guard bits for exact input, and those of the
           cancellation in Y = (J_nu cos(pi nu) - J_-nu) / sin(pi nu) of
           the series for nu at the distance d from an integer, some
           log2(1/d): J and Y of order 1.3 at 1.5 had 47 bits of 53, and
           J and Y one by one followed; the expansions, where they
           converge, have those of the Hankel functions) */
        slong wp0 = prec;
        int asymp = !hopeless && _acb_hypgeom_bessel_asymp_converges(nu, z, prec + 10);

        if (acb_is_exact(nu) && acb_is_exact(z) && !hopeless)
        {
            wp0 = prec + 10;
            if (!asymp && arb_is_zero(acb_imagref(nu)) && !acb_is_int(nu))
            {
                double d, x = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
                d = fabs(x - floor(x + 0.5));
                if (d > 0.0 && d < 0.25)
                    wp0 += (slong) fmin(-log2(d), (double) prec);
            }
        }

        acb_hypgeom_bessel_jy_nointegration((res1 != NULL) ? t : NULL, u, nu, z, wp0);

        if ((res1 == NULL || bessel_real_case(KIND_J, nu, z)) && acb_is_finite(t))
            arb_zero(acb_imagref(t));
        if (bessel_real_case(KIND_Y, nu, z) && acb_is_finite(u))
            arb_zero(acb_imagref(u));

        done = hopeless || (acb_rel_accuracy_bits(u) >= accept
            && (res1 == NULL || acb_rel_accuracy_bits(t) >= accept));

        /* (a near miss with exact input, as from the cancellation in Y
           for nu close to an integer: once more with the bits missing,
           which costs less than J and Y one by one: J and Y of order
           0.0051 at 1.3 10^12 took 27 us instead of 10 at 53 bits) */
        if (!done && acb_is_exact(nu) && acb_is_exact(z)
            && acb_is_finite(u) && (res1 == NULL || acb_is_finite(t)))
        {
            slong a = acb_rel_accuracy_bits(u);

            if (res1 != NULL)
                a = FLINT_MIN(a, acb_rel_accuracy_bits(t));

            if (a > 0 && accept - a <= FLINT_MAX(prec / 2, 32))
            {
                slong wp = prec + (accept - a) + 10;

                acb_hypgeom_bessel_jy_nointegration((res1 != NULL) ? t : NULL, u, nu, z, wp);

                if ((res1 == NULL || bessel_real_case(KIND_J, nu, z)) && acb_is_finite(t))
                    arb_zero(acb_imagref(t));
                if (bessel_real_case(KIND_Y, nu, z) && acb_is_finite(u))
                    arb_zero(acb_imagref(u));

                done = (acb_rel_accuracy_bits(u) >= accept
                    && (res1 == NULL || acb_rel_accuracy_bits(t) >= accept));
            }
        }
    }

    if (!done && res1 == NULL)
    {
        bessel(u, KIND_Y, 0, nu, z, prec);
        done = 1;
    }

    /* J and Y together from the two Hankel integrals along the
       steepest-descent contours, when that is expected to be
       cheaper than the series for Y alone; not where the bit-burst
       algorithm is the choice for them one by one (H_nu(0.93 nu) for
       nu ~ 5.2 10^6, z of full length, at 50000 bits: the integral fell
       back to the quadrature, minutes) */
    if (!done && integration_applicable(nu, z)
        && !(acb_is_exact(nu) && acb_is_exact(z) && acb_bits(nu) <= prec / 256 && acb_bits(z) >= 256
            && (bessel_bb_transition(KIND_Y, nu, z, prec)
                || _acb_hypgeom_bessel_bb_better(KIND_Y, nu, z, prec, 1.0))))
    {
        double nser = 0.5 * zn * zn / ((num + 1.0) + sqrt((num + 1.0) * (num + 1.0) + zn * zn));
        int intorder = acb_contains_int(nu);
        int series_plausible = (nser <= 10.0 * (16.0 * (double) goal + 480.0))
                                && (!intorder || num <= 20.0 * (double) goal + 20000.0);

        bessel_model B;
        int asymp_first;

        bessel_model_init(&B, KIND_Y, nu, z, bessel_real_case(KIND_Y, nu, z), intorder, goal);

        double c_first = first_cost(&asymp_first, KIND_Y, &B, series_plausible, goal);

        if (integration_cost(KIND_Y, &B, saddle_curvature(KIND_Y, nu, z), goal, c_first, 0,
                !acb_is_exact(nu) || !acb_is_exact(z)) < c_first
            && _acb_hypgeom_bessel_integration(t, u, ACB_HYPGEOM_KIND_BESSEL_JY, nu, z, 0, prec)
            && acb_rel_accuracy_bits(t) >= accept
            && acb_rel_accuracy_bits(u) >= accept)
        {
            if (bessel_real_case(KIND_J, nu, z))
                arb_zero(acb_imagref(t));
            if (bessel_real_case(KIND_Y, nu, z))
                arb_zero(acb_imagref(u));
            done = 1;
        }
    }

    if (!done)
    {
        bessel(t, KIND_J, 0, nu, z, prec);
        bessel(u, KIND_Y, 0, nu, z, prec);
    }

    if (res1 != NULL)
        acb_set_round(res1, t, prec);
    acb_set_round(res2, u, prec);
    acb_clear(t);
    acb_clear(u);
}

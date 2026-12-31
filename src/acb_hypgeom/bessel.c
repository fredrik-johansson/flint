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
#include "acb_hypgeom/bessel_impl.h"

/* see impl.h */
static FLINT_TLS_PREFIX acb_hypgeom_bessel_trace_struct * _acb_hypgeom_bessel_trace = NULL;

void
_acb_hypgeom_bessel_trace_set(acb_hypgeom_bessel_trace_struct * T)
{
    _acb_hypgeom_bessel_trace = T;
}

/* (note an attempt; returns 1, for use in conditions) */
int
_acb_hypgeom_bessel_note(char c, slong wp)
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
int
_acb_hypgeom_bessel_bb_better_est(slong prec, double c_first, int asymp_first, double c_int,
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
double
_acb_hypgeom_bessel_bb_rfac(int kind, const acb_t nu, const acb_t z)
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
int
_acb_hypgeom_bessel_bb_transition(int kind, const acb_t nu, const acb_t z, slong prec)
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

/* (in the main loop of _acb_hypgeom_bessel_disp(): an attempt at the working precision wp
   which has fallen short of the accuracy to accept by a known number
   of bits) */
/* (the integration, if it has not been tried and is not expected to
   cost more than the attempt which would come next) */
#define TRY_INTEGRATION_IF(next_cost) \
    do { \
        if (int_ok && !int_tried && !inexact && c_int <= (next_cost)) \
        { \
            int_tried = 1; \
            if (_acb_hypgeom_bessel_note('i', prec) && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, prec, flags)) \
            { \
                int_done = 1; \
                _acb_hypgeom_bessel_keep_best(best, &best_acc, t); \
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
        if (best_acc < accept - 8 && _acb_hypgeom_bessel_inexact_monotone_applicable(kind, scaled, nu, z)) \
        { \
            if (_acb_hypgeom_bessel_inexact_monotone_route(t, kind, scaled, nu, z, mprec, prec)) \
                _acb_hypgeom_bessel_keep_best(best, &best_acc, t); \
        } \
        if (best_acc < accept - 8 && !mid_tried) \
        { \
            mid_tried = 1; \
            if (_acb_hypgeom_bessel_inexact_midpoint_route_ode(t, &mid_failed, kind, scaled, nu, z, zn, mprec)) \
                _acb_hypgeom_bessel_keep_best(best, &best_acc, t); \
            if (best_acc < accept - 8 && !acb_is_exact(nu)) \
            { \
                _acb_hypgeom_bessel_inexact_midpoint_route(t, &mid_failed, kind, scaled, nu, z, mprec); \
                _acb_hypgeom_bessel_keep_best(best, &best_acc, t); \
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
    _acb_hypgeom_bessel_note('s', wp);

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
    _acb_hypgeom_bessel_note('a', wp);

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

void
_acb_hypgeom_bessel_method_nointegration(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong wp)
{
    _acb_hypgeom_bessel_note('n', wp);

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
    _acb_hypgeom_bessel_note('x', prec);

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

    _acb_hypgeom_bessel_method_nointegration(res, kind, scaled, nu, z, prec + extra);
    if (extra != 0)
        acb_set_round(res, res, prec);
}

void
_acb_hypgeom_bessel_slack(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, slong slack);
static void
bessel_main(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, slong slack, int flags);

/* kind is J, Y, I or K; scaled is only allowed with I and K */
void
_acb_hypgeom_bessel_disp(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_slack(res, kind, scaled, nu, z, prec, 0);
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
            _acb_hypgeom_bessel_disp(m, kind, 0, nm, zm, FLINT_MIN(prec, 128));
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

    real_case = _acb_hypgeom_bessel_model_real_case(kind, nu, z);

    if (!acb_is_finite(nu) || !acb_is_finite(z) || acb_contains_zero(z))
    {
        _acb_hypgeom_bessel_method_nointegration(res, kind, scaled, nu, z, prec);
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
        _acb_hypgeom_bessel_method_nointegration(res, kind, scaled, nu, z, prec);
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
        if (!(inexact && _acb_hypgeom_bessel_inexact_monotone_applicable(kind, scaled, nu, z)
                && _acb_hypgeom_bessel_inexact_monotone_route(res, kind, scaled, nu, z, FLINT_MIN(prec, 64), FLINT_MIN(prec, 64))))
            _acb_hypgeom_bessel_method_nointegration(res, kind, scaled, nu, z, prec);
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
                _acb_hypgeom_bessel_method_nointegration(res, kind, scaled, nu, z,
                    FLINT_MIN(prec, goal + (slong) FLINT_MIN((double) goal, 1.45 * zn)) + 30);
            else if (kind == KIND_I)
                method_series(res, kind, scaled, nu, z, p);
            else
                _acb_hypgeom_bessel_method_nointegration(res, kind, scaled, nu, z, p);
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
            && _acb_hypgeom_bessel_note('o', p) && _acb_hypgeom_bessel_yk_int_order(res, kind, scaled, nu, z, p))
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
            && _acb_hypgeom_bessel_note('r', prec) && _acb_hypgeom_bessel_yk_int_rec(res, kind, nu, z, prec))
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
    _acb_hypgeom_bessel_model_init(&B, kind, nu, z, real_case, intorder, goal);
    nser = B.nser;

    series_plausible = (nser <= 10.0 * (16.0 * (double) goal + 480.0))
                        && (nlim <= 20.0 * (double) goal + 20000.0);

    /* precision for the midpoint evaluation */
    mprec = (acc_in < prec - 30) ? acc_in + 30 : prec;

    /* the integration goes first when it is expected to be cheaper
       than the series (at the precision raised by the cancellation it
       must absorb) or the asymptotic expansion, where that converges */
    int_ok = _acb_hypgeom_bessel_model_integration_applicable(nu, z);
    cancel = fmin(B.cancel, 1e9);
    c_first = _acb_hypgeom_bessel_model_first_cost(&asymp_first, kind, &B, series_plausible, goal);
    c_int = _acb_hypgeom_bessel_model_integration_cost(kind, &B, _acb_hypgeom_bessel_model_saddle_curvature(kind, nu, z), FLINT_MIN(prec, mprec), c_first,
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
        double absA = _acb_hypgeom_bessel_model_saddle_curvature(kind, nu, z), p23 = pow((double) prec, 2.0 / 3.0);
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
            && _acb_hypgeom_bessel_model_j_cancellation(kind, &B, nu, z, real_case, goal) >= (double) prec))
        && _acb_hypgeom_bessel_note('d', prec) && _acb_hypgeom_bessel_jy_band(res, kind, nu, z, prec))
        goto finish;

    /* High precision, exact z of many bits, nu of few bits: the
       bit-burst algorithm (bessel_bb.c) from a point of few bits close
       to z, where it is expected to be cheaper than the other methods,
       see bessel_bb_better. */
    /* (not at small half-integer orders, where the terminating
       expansions below are exact and short: K_(1/2)(z) at 2 10^5 bits
       took 0.49 s that way against 3.6 ms at 10^5 bits) */
    if (!inexact && acb_bits(nu) <= prec / 256 && acb_bits(z) >= 256
        && !(_acb_hypgeom_bessel_model_half_order(nu) && num < 1000.0 && _acb_hypgeom_bessel_model_half_order_loss(&B, kind) <= (double) goal)
        && ((prec >= BESSEL_BB_PREC
                && _acb_hypgeom_bessel_bb_better_est(prec, c_first, asymp_first, int_ok ? c_int : INFINITY,
                    kind, _acb_hypgeom_bessel_bb_rfac(kind, nu, z), 1.0))
            || _acb_hypgeom_bessel_bb_transition(kind, nu, z, prec))
        && _acb_hypgeom_bessel_note('b', prec) && _acb_hypgeom_bessel_bb(res, kind, scaled, nu, z, prec))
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
        if (_acb_hypgeom_bessel_note('q', prec) && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, prec,
                flags | ACB_HYPGEOM_BESSEL_NOQUAD))
        {
            int_tried = int_done = 1;
            _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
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
        double c_mid = _acb_hypgeom_bessel_model_integration_cost(kind, &B, _acb_hypgeom_bessel_model_saddle_curvature(kind, nu, z), mprec, c_first,
            acb_is_real(z) && arb_is_positive(acb_realref(z)), 0);

        if (2.0 * c_mid + 200.0 < c_int)
        {
            mid_tried = 1;
            _acb_hypgeom_bessel_inexact_midpoint_route(t, &mid_failed, kind, scaled, nu, z, mprec);
            _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
            if (best_acc >= accept)
                goto done;
        }
    }

    /* A half-integer order: the terminating expansions, if they cost
       less than the other methods with the bits that their terms lose
       (once more with the missing bits if the estimate was short); also
       for a ball z, through which the elementary functions propagate
       the error as they should. */
    if (_acb_hypgeom_bessel_model_half_order(nu) && num < 1e7
        && !(kind == KIND_Y && !arb_is_positive(acb_realref(z))))
    {
        double loss = _acb_hypgeom_bessel_model_half_order_loss(&B, kind), ch;
        int i;

        for (i = 0; i < 2 && loss <= 3.0 * (double) goal + 100.0; i++)
        {
            ch = 5.0 + (num + 20.5) * _acb_hypgeom_bessel_model_asymp_term_cost((double) goal + 30.0 + loss)
                    * ((kind == KIND_K) ? 0.45 : 1.0);

            if (!(ch < fmin(c_first, int_ok ? c_int : INFINITY)))
                break;

            method_asymp(t, kind, scaled, nu, z, prec + 12 + (slong) loss);
            _acb_hypgeom_bessel_keep_best(best, &best_acc, t);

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

        if (1.2 * _acb_hypgeom_bessel_model_series_cost(kind, &B, swp) < 0.75 * (int_ok ? c_int : INFINITY))
        {
            method_series(t, kind, scaled, nu, z, swp);
            _acb_hypgeom_bessel_keep_best(best, &best_acc, t);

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
            conv = _acb_hypgeom_bessel_model_asymp_converges(&B, goal);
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
                    && !(_acb_hypgeom_bessel_model_asymp_converges(&B, goal) && zn > 1.9 * num + 2.0 && B.asumloss < 16.0 + 0.1 * (double) goal)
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
                                : _acb_hypgeom_bessel_model_asymp_prec(&B, p0));
                    asymp_done = 1;
                    asymp_bad = _acb_hypgeom_bessel_model_asymp_truncated(t, &B, inexact, accept, _acb_hypgeom_bessel_model_asymp_prec(&B, p0));
                }
                else if (series0)
                {
                    method_series(t, kind, scaled, nu, z, p0);
                    series_done = 1;
                }
                else
                {
                    _acb_hypgeom_bessel_method_nointegration(t, kind, scaled, nu, z, inexact ? wp : p0);
                    /* (this is the series, for exact input) */
                    series_done = !inexact;
                }
                _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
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
                    && (_acb_hypgeom_bessel_inexact_oscillatory_enclosure_is_tight(best, kind, B.nr, B.zr, z, real_case, 5)
                        || _acb_hypgeom_bessel_inexact_ode_enclosure_is_tight(best, kind, scaled, nu, z, zn, real_case, 3, !direct)))
                    goto done;

                /* (likewise for an inexact nu: the radius of the image
                   of its ball) */
                if (inexact && !acb_is_exact(nu) && best_acc > 0
                    && _acb_hypgeom_bessel_inexact_nu_enclosure_is_tight(best, kind, scaled, nu, z, num, zn, real_case, 3, !direct))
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
                int ode = _acb_hypgeom_bessel_inexact_midpoint_route_ode(t, &mid_failed, kind, scaled, nu, z, zn, mprec);

                if (ode)
                {
                    _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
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
            if (acc_in <= MONOTONE_MAX_ACC && _acb_hypgeom_bessel_inexact_monotone_applicable(kind, scaled, nu, z))
            {
                if (_acb_hypgeom_bessel_inexact_monotone_route(t, kind, scaled, nu, z, mprec, prec))
                {
                    _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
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
                int status = _acb_hypgeom_bessel_inexact_midpoint_route_cauchy(t, kind, scaled, nu, z, num, zn, mprec);

                /* (final if the bound is about as good as possible:
                   close to a zero of the function, say, the accuracy
                   which is aimed at cannot be had) */
                _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
                if (best_acc >= accept || status == 2)
                    goto done;
            }
        }

        /* the integration, first when expected to be cheapest overall,
           or once it is cheaper than the next round of the series and
           expansions */
        if (int_ok && !int_tried
            && (int_first || c_int <= (series_first ? _acb_hypgeom_bessel_model_series_cost(kind, &B, wp) : _acb_hypgeom_bessel_model_asymp_cost(kind, &B, wp))))
        {
            int_tried = 1;
            if (_acb_hypgeom_bessel_note('i', inexact ? mprec : prec) && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, inexact ? mprec : prec, flags))
            {
                int_done = 1;
                /* (this is as good as it gets for inexact input, as a
                   rule: see AFTER_INTEGRATION_INEXACT) */
                _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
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
                if (_acb_hypgeom_bessel_note('i', inexact ? mprec : prec) && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, inexact ? mprec : prec, flags))
                {
                    int_done = 1;
                    /* (this is as good as it gets for inexact input, as
                       a rule: see AFTER_INTEGRATION_INEXACT) */
                    _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
                    if (best_acc >= accept)
                        goto done;
                    if (acb_rel_accuracy_bits(t) > 0)
                    {
                        AFTER_INTEGRATION_INEXACT();
                        goto done;
                    }
                }
            }

            _acb_hypgeom_bessel_inexact_midpoint_route(t, &mid_failed, kind, scaled, nu, z, mprec);
            _acb_hypgeom_bessel_keep_best(best, &best_acc, t);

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
                    TRY_INTEGRATION_IF(_acb_hypgeom_bessel_model_series_cost(kind, &B, swp));
                    method_series(t, kind, scaled, nu, z, swp);
                    _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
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
                    _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
                    NOTE_ATTEMPT();
                }
            }
            else if (!asymp_done && !asymp_bad && (inexact || round >= 2 || _acb_hypgeom_bessel_model_asymp_converges(&B, accept)))
            {
                /* (with exact input, not where the expansion is not
                   expected to get there, unless nothing else has) */
                TRY_INTEGRATION_IF(_acb_hypgeom_bessel_model_asymp_cost(kind, &B, wp));
                /* (with guard bits for its own cancellation) */
                method_asymp(t, kind, scaled, nu, z,
                    inexact ? wp + (slong) FLINT_MIN(B.aloss, (double) wp + 100.0) : _acb_hypgeom_bessel_model_asymp_prec(&B, wp));
                _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
                asymp_bad = asymp_bad || _acb_hypgeom_bessel_model_asymp_truncated(t, &B, inexact, accept, _acb_hypgeom_bessel_model_asymp_prec(&B, wp));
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
        _acb_hypgeom_bessel_inexact_midpoint_route(t, &mid_failed, kind, scaled, nu, z, mprec);
        _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
    }

    if (best_acc < accept && int_ok && !int_tried && !mid_failed
        && _acb_hypgeom_bessel_note('i', inexact ? mprec : prec)
        && _acb_hypgeom_bessel_integration_flags(t, NULL, kind, nu, z, scaled, inexact ? mprec : prec, flags))
    {
        int_done = 1;
        _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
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
        _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
    }

    if (best_acc < accept)
    {
        _acb_hypgeom_bessel_method_nointegration(t, kind, scaled, nu, z, prec);
        _acb_hypgeom_bessel_keep_best(best, &best_acc, t);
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

void
_acb_hypgeom_bessel_slack(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, slong slack)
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
    _acb_hypgeom_bessel_disp(res, KIND_J, 0, nu, z, prec);
}

void
acb_hypgeom_bessel_y(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_disp(res, KIND_Y, 0, nu, z, prec);
}

void
acb_hypgeom_bessel_i(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_disp(res, KIND_I, 0, nu, z, prec);
}

void
acb_hypgeom_bessel_i_scaled(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_disp(res, KIND_I, 1, nu, z, prec);
}

void
acb_hypgeom_bessel_k(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_disp(res, KIND_K, 0, nu, z, prec);
}

void
acb_hypgeom_bessel_k_scaled(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_disp(res, KIND_K, 1, nu, z, prec);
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
       formula in _acb_hypgeom_bessel_disp (the joint methods have the full finite sum of
       |nu| terms, or the integration: 2 ms instead of 20 us for
       nu = 10^100, z = 2^-20 at 64 bits) */
    if (acb_is_int(nu) && acb_is_exact(nu) && acb_is_exact(z)
        && isfinite(num) && num >= 64.0 && num <= 1e300
        && (zn * zn <= 0.5 * num || zn < 1e-300) && !acb_contains_zero(z))
    {
        if (res1 != NULL)
            _acb_hypgeom_bessel_disp(res1, KIND_J, 0, nu, z, prec);
        _acb_hypgeom_bessel_disp(res2, KIND_Y, 0, nu, z, prec);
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
        if ((res1 == NULL || _acb_hypgeom_bessel_model_real_case(KIND_J, nu, z)) && acb_is_finite(t))
            arb_zero(acb_imagref(t));
        if (_acb_hypgeom_bessel_model_real_case(KIND_Y, nu, z) && acb_is_finite(u))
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
            _acb_hypgeom_bessel_disp(res1, KIND_J, 0, nu, z, prec);
        _acb_hypgeom_bessel_disp(res2, KIND_Y, 0, nu, z, prec);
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

        if ((res1 == NULL || _acb_hypgeom_bessel_model_real_case(KIND_J, nu, z)) && acb_is_finite(t))
            arb_zero(acb_imagref(t));
        if (_acb_hypgeom_bessel_model_real_case(KIND_Y, nu, z) && acb_is_finite(u))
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

                if ((res1 == NULL || _acb_hypgeom_bessel_model_real_case(KIND_J, nu, z)) && acb_is_finite(t))
                    arb_zero(acb_imagref(t));
                if (_acb_hypgeom_bessel_model_real_case(KIND_Y, nu, z) && acb_is_finite(u))
                    arb_zero(acb_imagref(u));

                done = (acb_rel_accuracy_bits(u) >= accept
                    && (res1 == NULL || acb_rel_accuracy_bits(t) >= accept));
            }
        }
    }

    if (!done && res1 == NULL)
    {
        _acb_hypgeom_bessel_disp(u, KIND_Y, 0, nu, z, prec);
        done = 1;
    }

    /* J and Y together from the two Hankel integrals along the
       steepest-descent contours, when that is expected to be
       cheaper than the series for Y alone; not where the bit-burst
       algorithm is the choice for them one by one (H_nu(0.93 nu) for
       nu ~ 5.2 10^6, z of full length, at 50000 bits: the integral fell
       back to the quadrature, minutes) */
    if (!done && _acb_hypgeom_bessel_model_integration_applicable(nu, z)
        && !(acb_is_exact(nu) && acb_is_exact(z) && acb_bits(nu) <= prec / 256 && acb_bits(z) >= 256
            && (_acb_hypgeom_bessel_bb_transition(KIND_Y, nu, z, prec)
                || _acb_hypgeom_bessel_bb_better(KIND_Y, nu, z, prec, 1.0))))
    {
        double nser = 0.5 * zn * zn / ((num + 1.0) + sqrt((num + 1.0) * (num + 1.0) + zn * zn));
        int intorder = acb_contains_int(nu);
        int series_plausible = (nser <= 10.0 * (16.0 * (double) goal + 480.0))
                                && (!intorder || num <= 20.0 * (double) goal + 20000.0);

        bessel_model B;
        int asymp_first;

        _acb_hypgeom_bessel_model_init(&B, KIND_Y, nu, z, _acb_hypgeom_bessel_model_real_case(KIND_Y, nu, z), intorder, goal);

        double c_first = _acb_hypgeom_bessel_model_first_cost(&asymp_first, KIND_Y, &B, series_plausible, goal);

        if (_acb_hypgeom_bessel_model_integration_cost(KIND_Y, &B, _acb_hypgeom_bessel_model_saddle_curvature(KIND_Y, nu, z), goal, c_first, 0,
                !acb_is_exact(nu) || !acb_is_exact(z)) < c_first
            && _acb_hypgeom_bessel_integration(t, u, ACB_HYPGEOM_KIND_BESSEL_JY, nu, z, 0, prec)
            && acb_rel_accuracy_bits(t) >= accept
            && acb_rel_accuracy_bits(u) >= accept)
        {
            if (_acb_hypgeom_bessel_model_real_case(KIND_J, nu, z))
                arb_zero(acb_imagref(t));
            if (_acb_hypgeom_bessel_model_real_case(KIND_Y, nu, z))
                arb_zero(acb_imagref(u));
            done = 1;
        }
    }

    if (!done)
    {
        _acb_hypgeom_bessel_disp(t, KIND_J, 0, nu, z, prec);
        _acb_hypgeom_bessel_disp(u, KIND_Y, 0, nu, z, prec);
    }

    if (res1 != NULL)
        acb_set_round(res1, t, prec);
    acb_set_round(res2, u, prec);
    acb_clear(t);
    acb_clear(u);
}

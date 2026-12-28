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
    The Hankel functions H1, H2 = J +- i Y, choosing among

    - the asymptotic expansion (Re z > 0, where it converges);
    - J +- i Y from acb_hypgeom_bessel_jy, which cancels where H is
      recessive: for H1 with Im z > 0 (H2 with Im z < 0) |H| is about
      e^(-2 |Im z|) times |J| and |Y| when |z| is beyond |nu|, so the
      precision is raised by up to 2.885 |Im z| bits, where that is
      cheap;
    - the integration along the Hankel contour itself
      (acb_hypgeom_bessel_h1_integration), which does not cancel;

    and, for exact input, J +- i Y at doubling precision as a last
    resort.
*/

#include <math.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* from this precision, the integration first without the quadrature */
#define HANKEL_NOQUAD_PREC 2048

static void
hankel_jy(acb_t res, int which, const acb_t nu, const acb_t z, slong prec)
{
    acb_t J, Y;

    acb_init(J);
    acb_init(Y);
    acb_hypgeom_bessel_jy(J, Y, nu, z, prec);
    if (which == 1)
        acb_mul_onei(Y, Y);
    else
        acb_div_onei(Y, Y);
    acb_add(res, J, Y, prec);
    acb_clear(J);
    acb_clear(Y);
}

/* H1(z) = -(2i/pi) e^(-i pi nu/2) K(-iz), -pi/2 < arg z <= pi,
   H2(z) = (2i/pi) e^(i pi nu/2) K(iz), -pi < arg z <= pi/2 */
static void
hankel_k(acb_t res, int which, const acb_t nu, const acb_t z, slong prec)
{
    acb_t u, t;

    acb_init(u);
    acb_init(t);
    if (which == 1)
        acb_div_onei(u, z);
    else
        acb_mul_onei(u, z);
    acb_hypgeom_bessel_k(t, nu, u, prec);
    acb_mul_2exp_si(u, nu, -1);
    if (which == 1)
        acb_neg(u, u);
    /* (with the bits of the exponent of e^(pi |Im nu| / 2)) */
    acb_exp_pi_i(u, u, prec + 4 + FLINT_MAX(0, FLINT_MIN(
        arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(nu))), 4 * prec)));
    acb_mul(t, t, u, prec);
    acb_const_pi(u, prec);
    acb_div(t, t, u, prec);
    acb_mul_2exp_si(t, t, 1);
    if (which == 1)
        acb_div_onei(res, t);
    else
        acb_mul_onei(res, t);
    acb_clear(u);
    acb_clear(t);
}

static int
hankel_k_applies(int which, const acb_t z)
{
    if (which == 1)
        return arb_is_positive(acb_imagref(z)) || arb_is_positive(acb_realref(z));
    else
        return arb_is_negative(acb_imagref(z)) || arb_is_positive(acb_realref(z));
}

static void
hankel(acb_t res, const acb_t nu, const acb_t z, int which, slong prec)
{
    acb_t t, best;
    slong acc, best_acc, wp, goal;
    double zim, loss, nn, zn;
    int exact, kfirst;

    if (!acb_is_finite(nu) || !acb_is_finite(z) || acb_contains_zero(z))
    {
        acb_indeterminate(res);
        return;
    }

    acb_init(t);
    acb_init(best);
    acb_indeterminate(best);
    best_acc = -WORD_MAX;

    exact = acb_is_exact(nu) && acb_is_exact(z);
    /* (for inexact input, the accuracy of the input caps the goal; the
       attempts below then run in turn and the best is kept) */
    goal = exact ? prec : FLINT_MIN(prec, FLINT_MIN(acb_rel_one_accuracy_bits(nu), acb_rel_accuracy_bits(z)));
    goal = FLINT_MAX(goal, 2);

    nn = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));
    zn = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));

    /* (and by the conditioning, as estimated for J and Y: otherwise the
       attempts which cannot reach the goal on the balls all run, the
       integration included: H_1.3(3.7 (1 +/- 2^-53)) took 0.18 ms
       instead of 8 us) */
    if (!exact && isfinite(nn) && isfinite(zn))
        goal = FLINT_MIN(goal, _acb_hypgeom_bessel_attainable_accuracy(
            ACB_HYPGEOM_KIND_BESSEL_J, 0, nu, z, nn, zn, prec));
    goal = FLINT_MAX(goal, 2);

#define TRY(expr) \
    do { \
        expr; \
        acc = acb_rel_accuracy_bits(t); \
        if (acb_is_finite(t) && (acc > best_acc || !acb_is_finite(best))) \
        { \
            acb_swap(best, t); \
            best_acc = acc; \
        } \
        if (best_acc >= goal - 5) \
            goto done; \
    } while (0)

    /* arguments beyond the range of doubles: K at -iz or iz where H is
       recessive, and J +- i Y, whose dispatchers add the bits of the
       exponents of z to the precision; the integration does not apply
       there */
    {
        double zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        double zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
        double zm = hypot(zr, zi);

        if (!isfinite(zm) || zm > 1e300 || zm < 1e-300)
        {

            /* where H is recessive (and on the positive real line):
               H1(z) = -(2i/pi) e^(-i pi nu/2) K(-iz), -pi/2 < arg z <= pi,
               H2(z) = (2i/pi) e^(i pi nu/2) K(iz), -pi < arg z <= pi/2 */
            if (zm > 1.0 &&
                ((which == 1 ? arb_is_positive(acb_imagref(z)) : arb_is_negative(acb_imagref(z)))
                || (arb_is_zero(acb_imagref(z)) && arb_is_positive(acb_realref(z)))))
            {
                TRY(hankel_k(t, which, nu, z, prec + 10));
            }

            TRY(hankel_jy(t, which, nu, z, prec + 10));

            /* (J and Y one by one, which give at least the bound of their
               asymptotic expansions for real z far beyond the precision) */
            {
                acb_t u;
                acb_init(u);
                acb_hypgeom_bessel_j(t, nu, z, prec + 10);
                acb_hypgeom_bessel_y(u, nu, z, prec + 10);
                if (which == 1)
                    acb_mul_onei(u, u);
                else
                    acb_div_onei(u, u);
                acb_add(t, t, u, prec + 10);
                acb_clear(u);
                TRY((void) 0);
            }
            goto done;
        }
    }

    /* (high precision, exact z of many bits, nu of few bits, where the
       bit-burst algorithm is the choice for J and Y and they do not
       cancel much: J +- i Y one by one; the expansion and the
       integration of H do not see it: H_nu(15 nu), nu ~ 5.2 10^6, at
       50000 bits, 18 s by the expansion) */
    if (exact && prec >= 20000 && acb_bits(nu) <= prec / 256 && acb_bits(z) >= 256)
    {
        double zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
        double ls = 2.885 * ((which == 1) ? zi : -zi);
        double zz = zn;

        /* (also where the expansion of H would first grow for some
           |nu|^2 / (2 |z|) terms) */
        if (ls < (double) prec / 8 && isfinite(nn) && isfinite(zz) && zz > 0.0
            && (nn * nn > 0.5 * zz * (double) prec
                || _acb_hypgeom_bessel_bb_better(ACB_HYPGEOM_KIND_BESSEL_Y, nu, z, prec, 1.0)))
        {
            slong wp2 = prec + 10 + (slong) fmax(ls, 0.0);
            acb_t u;
            acb_init(u);
            acb_hypgeom_bessel_j(t, nu, z, wp2);
            acb_hypgeom_bessel_y(u, nu, z, wp2);
            if (which == 1)
                acb_mul_onei(u, u);
            else
                acb_div_onei(u, u);
            acb_add(t, t, u, wp2);
            acb_clear(u);
            TRY((void) 0);
        }
    }

    /* the asymptotic expansion (which terminates and is exact at
       half-integer orders: H_(1/2)(z) at 2 10^5 bits 0.3 s otherwise);
       not where its terms first grow for some |nu|^2 / (2|z|) terms, a
       long sum where J and Y have cheaper methods (|z| ~ |nu|^1.5 for
       |nu| from 2^8 to 2^24: up to 16 times J and Y together) */
    if (arb_is_positive(acb_realref(z))
        && !(nn * nn > zn * (16.0 + 0.25 * (double) prec))
        && (_acb_hypgeom_bessel_asymp_converges(nu, z, prec)
            || (acb_is_exact(nu) && arb_is_zero(acb_imagref(nu))
                && arf_is_int_2exp_si(arb_midref(acb_realref(nu)), -1)
                && !arf_is_int(arb_midref(acb_realref(nu)))
                && arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 10) < 0)))
    {
        if (which == 1)
            TRY(acb_hypgeom_bessel_h1_asymp(t, nu, z, prec + 10));
        else
            TRY(acb_hypgeom_bessel_h2_asymp(t, nu, z, prec + 10));
    }

    /* J +- i Y, with the precision raised by the expected cancellation
       where H is recessive, if that is less than prec */
    zim = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    loss = (which == 1) ? zim : -zim;
    loss = (loss > 0.0) ? 2.885 * loss : 0.0;

    /* (at high precision, where that raises the precision by much: first
       K(-+iz), as below; H_nu(z), nu ~ 625968 + 453492i, z ~ 7492 +
       19720i, both of 10^5 bits, at 10^5 bits took 141 s as J + i Y at
       156900 bits (with |nu| beyond |z|, H is not even recessive), 33 s
       by the integration and 2.1 s by K.  Not beyond: for |z| far
       beyond |nu| the series of the integration costs less than K, as at
       2048 bits, |nu| ~ 2^20, |z| ~ 2^32: 1.7 against 5.2 ms) */
    kfirst = 0;
    if (prec >= HANKEL_NOQUAD_PREC && loss >= 64.0 + prec / 16 && loss < (double) prec
        && hankel_k_applies(which, z))
    {
        TRY(hankel_k(t, which, nu, z, prec + 10));
        kfirst = 1;
    }

    if (loss < (double) prec)
    {
        TRY(hankel_jy(t, which, nu, z, prec + 10 + (slong) loss));

        /* (for inexact input, J and Y one by one, whose dispatchers
           treat the input balls better than the joint function, before
           the integration: H_nu(z) at nu, z ~ 2^-16 (1 +/- 2^-512) took
           6 ms by the integration, after 504 bits instead of 510 from
           J +- i Y together) */
        if (!exact)
        {
            acb_t u;
            acb_init(u);
            acb_hypgeom_bessel_j(t, nu, z, prec + 10 + (slong) loss);
            acb_hypgeom_bessel_y(u, nu, z, prec + 10 + (slong) loss);
            if (which == 1)
                acb_mul_onei(u, u);
            else
                acb_div_onei(u, u);
            acb_add(t, t, u, prec + 10 + (slong) loss);
            acb_clear(u);
            TRY((void) 0);
        }
    }

    /* the integration; at high precision first without the quadrature
       (whose Gauss-Legendre nodes cost minutes there), then
       K(-+iz) where that applies, whose dispatcher has the bit-burst
       algorithm: H_nu(z), nu ~ 78246 + 56686i, z ~ 29967 + 78881i, at
       33220 bits, where the Gaussian series does not reach the
       precision (|A| ~ 2.9 prec, |nu / A| ~ 1), took over two minutes
       by the quadrature and 1.1 s by K) */
    if (prec >= HANKEL_NOQUAD_PREC)
    {
        int noquad = _acb_hypgeom_bessel_noquad;

        /* (the flag restored before TRY, which may leave) */
        _acb_hypgeom_bessel_noquad = 1;
        if (which == 1)
            acb_hypgeom_bessel_h1_integration(t, nu, z, prec);
        else
            acb_hypgeom_bessel_h2_integration(t, nu, z, prec);
        _acb_hypgeom_bessel_noquad = noquad;
        TRY((void) 0);

        if (!kfirst && hankel_k_applies(which, z))
            TRY(hankel_k(t, which, nu, z, prec + 10));
    }

    if (which == 1)
        TRY(acb_hypgeom_bessel_h1_integration(t, nu, z, prec));
    else
        TRY(acb_hypgeom_bessel_h2_integration(t, nu, z, prec));

    /* J +- i Y at doubling precision (exact input) */
    if (exact)
    {
        for (wp = 2 * prec + 20 + (slong) fmin(loss, 1e6); wp <= 16 * prec + 4000 + 4 * (slong) fmin(loss, 1e6); wp *= 2)
            TRY(hankel_jy(t, which, nu, z, wp));
    }
    else if (loss >= (double) prec)
        TRY(hankel_jy(t, which, nu, z, prec + 10));

done:
#undef TRY
    acb_set_round(res, best, prec);
    acb_clear(t);
    acb_clear(best);
}

void
acb_hypgeom_bessel_h1(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    hankel(res, nu, z, 1, prec);
}

void
acb_hypgeom_bessel_h2(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    hankel(res, nu, z, 2, prec);
}

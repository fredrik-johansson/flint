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

static void
hankel(acb_t res, const acb_t nu, const acb_t z, int which, slong prec)
{
    acb_t t, best;
    slong acc, best_acc, wp, goal;
    double zim, loss;
    int exact;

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

#define TRY(expr) \
    do { \
        expr; \
        acc = acb_rel_accuracy_bits(t); \
        if (acb_is_finite(t) && acc > best_acc) \
        { \
            acb_swap(best, t); \
            best_acc = acc; \
        } \
        if (best_acc >= goal - 5) \
            goto done; \
    } while (0)

    /* the asymptotic expansion */
    if (arb_is_positive(acb_realref(z)) && _acb_hypgeom_bessel_asymp_converges(nu, z, prec))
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
    if (loss < (double) prec)
        TRY(hankel_jy(t, which, nu, z, prec + 10 + (slong) loss));

    /* the integration */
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

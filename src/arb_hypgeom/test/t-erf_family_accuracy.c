/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq.h"
#include "arb.h"
#include "arb_hypgeom.h"

/* Exact arguments of full precision: the functions of the erf and
   exponential-integral families lost bits for large or small arguments
   (z^2 rounded before exp(-z^2), the scaled Fresnel argument, the
   truncation of the Ci series against a result of size sin(x) / x), and
   P(s, z) = 1 - Q took the time of Q where Q < 2^-prec. */

static void
set_arg(arb_t x, double c, slong prec)
{
    arb_t t;
    arb_init(t);
    arb_set_d(x, c);
    arb_const_pi(t, prec);
    arb_mul_2exp_si(t, t, -10);
    arb_add_ui(t, t, 1, prec);
    arb_mul(x, x, t, prec);
    arb_get_mid_arb(x, x);
    arb_clear(t);
}

static void
check(const char * name, const arb_t r, const arb_t x, slong prec, slong slack)
{
    if (!arb_is_finite(r) || arb_rel_accuracy_bits(r) < prec - slack)
    {
        flint_printf("FAIL: %s, prec = %wd\n\nx = ", name, prec);
        arb_printd(x, 30);
        flint_printf("\n\nr = ");
        arb_printd(r, 30);
        flint_printf("\n\naccuracy = %wd\n\n", arb_rel_accuracy_bits(r));
        flint_abort();
    }
}

TEST_FUNCTION_START(arb_hypgeom_erf_family_accuracy, state)
{
    static const double big[] = { 1000.0, 10000.0, 1e6 };
    static const slong precs[] = { 64, 256, 1024 };
    arb_t x, r, u;
    fmpq_t h;
    slong i, j, prec;

    arb_init(x);
    arb_init(r);
    arb_init(u);
    fmpq_init(h);

    for (j = 0; j < 3; j++)
    {
        prec = precs[j];

        for (i = 0; i < 3; i++)
        {
            set_arg(x, big[i], prec);

            arb_hypgeom_erfc(r, x, prec);
            check("erfc", r, x, prec, 4);
            arb_hypgeom_erfi(r, x, prec);
            check("erfi", r, x, prec, 6);
            arb_hypgeom_fresnel(r, u, x, 1, prec);
            check("fresnel S", r, x, prec, 4);
            check("fresnel C", u, x, prec, 4);
        }

        set_arg(x, 0.01, prec);
        arb_hypgeom_fresnel(r, u, x, 1, prec);
        check("fresnel S (small)", r, x, prec, 4);
        check("fresnel C (small)", u, x, prec, 4);

        set_arg(x, 3000.0, prec);
        arb_hypgeom_ci(r, x, prec);
        check("ci", r, x, prec, 4);
    }

    /* Ci where the series is used for large x */
    set_arg(x, 1000.0, 4096);
    arb_hypgeom_ci(r, x, 4096);
    check("ci", r, x, 4096, 4);

    /* P(1/2, z) = erf(sqrt(z)) for z with Q(1/2, z) far below 2^-prec:
       1 with the bound of Q as the radius; against 1 - Q */
    fmpq_set_si(h, 1, 2);
    for (j = 0; j < 3; j++)
    {
        prec = precs[j];
        set_arg(x, 1e6, prec);
        arb_hypgeom_gamma_lower_fmpq(r, h, x, 1, prec);
        arb_hypgeom_gamma_upper_fmpq(u, h, x, 1, prec);
        arb_sub_ui(u, u, 1, prec);
        arb_neg(u, u);
        if (!arb_overlaps(r, u) || !arb_contains_si(r, 1) || arb_rel_accuracy_bits(r) < prec)
        {
            flint_printf("FAIL: P(1/2, z) near 1, prec = %wd\n\nr = ", prec);
            arb_printd(r, 30);
            flint_printf("\n\nu = ");
            arb_printd(u, 30);
            flint_printf("\n\n");
            flint_abort();
        }
    }

    arb_clear(x);
    arb_clear(r);
    arb_clear(u);
    fmpq_clear(h);

    TEST_FUNCTION_END(state);
}

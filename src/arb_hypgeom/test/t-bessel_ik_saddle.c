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
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* an exact number of size about m: a short dyadic (m n/2^k) or with prec bits */
static void
_randnum(arb_t x, flint_rand_t state, double m, slong prec)
{
    if (n_randint(state, 2))
    {
        arb_set_d(x, m);
        arb_set_round(x, x, 2 + n_randint(state, 20));
        arb_mul_2exp_si(x, x, n_randint(state, 4));
        arb_add_ui(x, x, n_randint(state, 4), prec + 64);
        arb_mul_2exp_si(x, x, -(slong) n_randint(state, 3));
    }
    else
    {
        arb_t t;
        arb_init(t);
        arb_urandom(x, state, prec);
        arb_add_ui(x, x, 1, prec);
        arb_set_d(t, m);
        arb_mul(x, x, t, prec);
        arb_clear(t);
    }
    arb_get_mid_arb(x, x);
}

TEST_FUNCTION_START(arb_hypgeom_bessel_ik_saddle, state)
{
    slong iter;

    for (iter = 0; iter < 500 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t nu, x, r, s;
        slong prec;
        double scale;
        int kind, scaled, path, ok;

        arb_init(nu);
        arb_init(x);
        arb_init(r);
        arb_init(s);

        prec = 16 + n_randint(state, n_randint(state, 4) ? 300 : 1500);
        kind = n_randint(state, 2);
        scaled = n_randint(state, 2);
        path = (int) n_randint(state, 6) - 1;
        scale = prec * (1 + n_randint(state, 100));

        /* R = sqrt(nu^2 + x^2) up to about 100 prec */
        switch (n_randint(state, 4))
        {
            case 0: arb_zero(nu); break;
            case 1: _randnum(nu, state, 1 + n_randint(state, 5), prec); break;
            default: _randnum(nu, state, scale * n_randint(state, 1000) / 1000.0, prec);
        }
        if (n_randint(state, 4) == 0)
            _randnum(x, state, 1 + n_randint(state, 20), prec);
        else
            _randnum(x, state, scale * (1 + n_randint(state, 1000)) / 1000.0, prec);
        if (n_randint(state, 4) == 0)
            arb_neg(nu, nu);

        ok = _arb_hypgeom_bessel_ik_saddle(r, nu, x, kind, scaled, path, prec);

        if (ok)
        {
            int ref_ok = 0;

            /* an independent reference at low precision: the integration
               along steepest-descent contours (which does not use this
               function) */
            if (prec <= 400)
            {
                acb_t a, b, c;
                acb_init(a);
                acb_init(b);
                acb_init(c);
                acb_set_arb(a, nu);
                acb_set_arb(b, x);
                ref_ok = _acb_hypgeom_bessel_integration_contour(c, NULL,
                    kind ? ACB_HYPGEOM_KIND_BESSEL_K : ACB_HYPGEOM_KIND_BESSEL_I,
                    a, b, scaled, prec + 30);
                arb_set(s, acb_realref(c));
                acb_clear(a);
                acb_clear(b);
                acb_clear(c);
            }

            if (ref_ok)
                ;
            else if (kind == 0)
            {
                if (scaled)
                    arb_hypgeom_bessel_i_scaled(s, nu, x, prec + 30);
                else
                    arb_hypgeom_bessel_i(s, nu, x, prec + 30);
            }
            else
            {
                if (scaled)
                    arb_hypgeom_bessel_k_scaled(s, nu, x, prec + 30);
                else
                    arb_hypgeom_bessel_k(s, nu, x, prec + 30);
            }

            if (!arb_overlaps(r, s) ||
                ((kind == 1 || arf_sgn(arb_midref(nu)) >= 0) && arb_rel_accuracy_bits(r) < prec - 4))
            {
                flint_printf("FAIL\n\n");
                flint_printf("kind = %d, scaled = %d, path = %d, prec = %wd\n\n", kind, scaled, path, prec);
                flint_printf("nu = "); arb_printd(nu, 30); flint_printf("\n\n");
                flint_printf("x = "); arb_printd(x, 30); flint_printf("\n\n");
                flint_printf("r = "); arb_printd(r, 30); flint_printf("\n\n");
                flint_printf("s = "); arb_printd(s, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* the dispatcher with balls around nu and x (the corners of the
           box, evaluated by this function): contains the value at the
           midpoints */
        if (ok && !scaled && n_randint(state, 4) == 0 && (kind == 1 || arf_sgn(arb_midref(nu)) >= 0))
        {
            acb_t a, b, c;
            mag_t m;
            slong q = n_randint(state, 2) ? prec / 2 : prec;

            acb_init(a);
            acb_init(b);
            acb_init(c);
            mag_init(m);

            acb_set_arb(a, nu);
            acb_set_arb(b, x);
            arb_get_mag(m, nu);
            mag_mul_2exp_si(m, m, -q);
            arb_add_error_mag(acb_realref(a), m);
            arb_get_mag(m, x);
            mag_mul_2exp_si(m, m, -q);
            arb_add_error_mag(acb_realref(b), m);

            if (kind == 0)
                acb_hypgeom_bessel_i(c, a, b, prec);
            else
                acb_hypgeom_bessel_k(c, a, b, prec);

            if (!arb_contains(acb_realref(c), r) || !arb_contains_zero(acb_imagref(c)))
            {
                flint_printf("FAIL (ball input)\n\n");
                flint_printf("kind = %d, prec = %wd, q = %wd\n\n", kind, prec, q);
                flint_printf("nu = "); acb_printd(a, 30); flint_printf("\n\n");
                flint_printf("x = "); acb_printd(b, 30); flint_printf("\n\n");
                flint_printf("c = "); acb_printd(c, 30); flint_printf("\n\n");
                flint_printf("r = "); arb_printd(r, 30); flint_printf("\n\n");
                flint_abort();
            }

            acb_clear(a);
            acb_clear(b);
            acb_clear(c);
            mag_clear(m);
        }

        arb_clear(nu);
        arb_clear(x);
        arb_clear(r);
        arb_clear(s);
    }

    TEST_FUNCTION_END(state);
}

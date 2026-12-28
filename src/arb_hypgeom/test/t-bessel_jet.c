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
#include "arb_poly.h"
#include "acb_poly.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"

/* the real jets and series against the complex ones (whose imaginary
   parts must contain 0), and indeterminate for z(0) <= 0 */
TEST_FUNCTION_START(arb_hypgeom_bessel_jet, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t nu, z;
        acb_t a, b;
        arb_ptr r;
        acb_ptr c;
        arb_poly_t N, Z, F, F2;
        acb_poly_t AN, AZ, AF;
        slong nl, zl, len, prec, k;
        int kind, upper, reg, negative;

        arb_init(nu); arb_init(z); acb_init(a); acb_init(b);
        arb_poly_init(N); arb_poly_init(Z); arb_poly_init(F); arb_poly_init(F2);
        acb_poly_init(AN); acb_poly_init(AZ); acb_poly_init(AF);

        prec = 32 + n_randint(state, 150);
        nl = 1 + n_randint(state, 3);
        zl = 1 + n_randint(state, 3);
        kind = n_randint(state, 6);
        negative = (n_randint(state, 8) == 0);

        arb_set_si(nu, (slong) n_randint(state, 200) - 50);
        arb_mul_2exp_si(nu, nu, -2);
        arb_set_ui(z, 1 + n_randint(state, 400));
        arb_mul_2exp_si(z, z, -2);
        if (negative)
            arb_neg(z, z);
        acb_set_arb(a, nu);
        acb_set_arb(b, z);

        /* jets */
        r = _arb_vec_init(nl * zl);
        c = _acb_vec_init(nl * zl);
        if (kind == 0)
        {
            arb_hypgeom_bessel_j_jet(r, nu, z, nl, zl, prec);
            acb_hypgeom_bessel_j_jet(c, a, b, nl, zl, prec);
        }
        else if (kind == 1)
        {
            arb_hypgeom_bessel_y_jet(r, nu, z, nl, zl, prec);
            acb_hypgeom_bessel_y_jet(c, a, b, nl, zl, prec);
        }
        else if (kind == 2)
        {
            arb_hypgeom_bessel_i_jet(r, nu, z, nl, zl, prec);
            acb_hypgeom_bessel_i_jet(c, a, b, nl, zl, prec);
        }
        else if (kind == 3)
        {
            arb_hypgeom_bessel_k_jet(r, nu, z, nl, zl, prec);
            acb_hypgeom_bessel_k_jet(c, a, b, nl, zl, prec);
        }
        else if (kind == 4)
        {
            arb_hypgeom_bessel_i_scaled_jet(r, nu, z, nl, zl, prec);
            acb_hypgeom_bessel_i_scaled_jet(c, a, b, nl, zl, prec);
        }
        else
        {
            arb_hypgeom_bessel_k_scaled_jet(r, nu, z, nl, zl, prec);
            acb_hypgeom_bessel_k_scaled_jet(c, a, b, nl, zl, prec);
        }
        for (k = 0; k < nl * zl; k++)
        {
            if (negative ? arb_is_finite(r + k)
                : (!arb_overlaps(r + k, acb_realref(c + k)) || !arb_contains_zero(acb_imagref(c + k))))
            {
                flint_printf("FAIL: jet, kind = %d, k = %wd\n", kind, k);
                flint_printf("nu = "); arb_printd(nu, 20); flint_printf("\n");
                flint_printf("z = "); arb_printd(z, 20); flint_printf("\n");
                arb_printd(r + k, 20); flint_printf("\n");
                acb_printd(c + k, 20); flint_printf("\n");
                flint_abort();
            }
        }
        _arb_vec_clear(r, nl * zl);
        _acb_vec_clear(c, nl * zl);

        /* series2 and series */
        if (!negative)
        {
            len = 1 + n_randint(state, 5);
            arb_poly_randtest(N, state, nl, prec, 3);
            arb_poly_set_coeff_arb(N, 0, nu);
            arb_poly_randtest(Z, state, zl, prec, 3);
            arb_poly_set_coeff_arb(Z, 0, z);
            acb_poly_set_arb_poly(AN, N);
            acb_poly_set_arb_poly(AZ, Z);

            if (kind == 0)
            {
                arb_hypgeom_bessel_j_series2(F, N, Z, len, prec);
                acb_hypgeom_bessel_j_series2(AF, AN, AZ, len, prec);
            }
            else if (kind == 1)
            {
                arb_hypgeom_bessel_y_series2(F, N, Z, len, prec);
                acb_hypgeom_bessel_y_series2(AF, AN, AZ, len, prec);
            }
            else if (kind == 2)
            {
                arb_hypgeom_bessel_i_series2(F, N, Z, len, prec);
                acb_hypgeom_bessel_i_series2(AF, AN, AZ, len, prec);
            }
            else
            {
                arb_hypgeom_bessel_k_series2(F, N, Z, len, prec);
                acb_hypgeom_bessel_k_series2(AF, AN, AZ, len, prec);
            }

            for (k = 0; k < len; k++)
            {
                arb_t x;
                acb_t y;
                arb_init(x); acb_init(y);
                arb_poly_get_coeff_arb(x, F, k);
                acb_poly_get_coeff_acb(y, AF, k);
                if (!arb_overlaps(x, acb_realref(y)) || !arb_contains_zero(acb_imagref(y)))
                {
                    flint_printf("FAIL: series2, kind = %d, k = %wd\n", kind, k);
                    flint_printf("N = "); arb_poly_printd(N, 20); flint_printf("\n");
                    flint_printf("Z = "); arb_poly_printd(Z, 20); flint_printf("\n");
                    arb_printd(x, 20); flint_printf("\n");
                    acb_printd(y, 20); flint_printf("\n");
                    flint_abort();
                }
                arb_clear(x); acb_clear(y);
            }

            /* the constant order: series against series2 */
            if (kind != 0)
            {
                arb_poly_set_arb(N, nu);
                if (kind == 1)
                {
                    arb_hypgeom_bessel_y_series(F, nu, Z, len, prec);
                    arb_hypgeom_bessel_y_series2(F2, N, Z, len, prec);
                }
                else if (kind == 2)
                {
                    arb_hypgeom_bessel_i_series(F, nu, Z, len, prec);
                    arb_hypgeom_bessel_i_series2(F2, N, Z, len, prec);
                }
                else
                {
                    arb_hypgeom_bessel_k_series(F, nu, Z, len, prec);
                    arb_hypgeom_bessel_k_series2(F2, N, Z, len, prec);
                }
                if (!arb_poly_overlaps(F, F2))
                {
                    flint_printf("FAIL: series, kind = %d\n", kind);
                    flint_printf("nu = "); arb_printd(nu, 20); flint_printf("\n");
                    flint_printf("Z = "); arb_poly_printd(Z, 20); flint_printf("\n");
                    arb_poly_printd(F, 20); flint_printf("\n");
                    arb_poly_printd(F2, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        /* incomplete gamma jets */
        upper = n_randint(state, 2);
        reg = n_randint(state, 3);
        r = _arb_vec_init(nl * zl);
        c = _acb_vec_init(nl * zl);
        if (upper)
        {
            arb_hypgeom_gamma_upper_jet(r, nu, z, nl, zl, reg, prec);
            acb_hypgeom_gamma_upper_jet(c, a, b, nl, zl, reg, prec);
        }
        else
        {
            arb_hypgeom_gamma_lower_jet(r, nu, z, nl, zl, reg, prec);
            acb_hypgeom_gamma_lower_jet(c, a, b, nl, zl, reg, prec);
        }
        for (k = 0; k < nl * zl; k++)
        {
            if (negative ? arb_is_finite(r + k)
                : (!arb_overlaps(r + k, acb_realref(c + k)) || !arb_contains_zero(acb_imagref(c + k))))
            {
                flint_printf("FAIL: gamma jet, upper = %d, reg = %d, k = %wd\n", upper, reg, k);
                flint_printf("s = "); arb_printd(nu, 20); flint_printf("\n");
                flint_printf("z = "); arb_printd(z, 20); flint_printf("\n");
                arb_printd(r + k, 20); flint_printf("\n");
                acb_printd(c + k, 20); flint_printf("\n");
                flint_abort();
            }
        }
        _arb_vec_clear(r, nl * zl);
        _acb_vec_clear(c, nl * zl);

        arb_clear(nu); arb_clear(z); acb_clear(a); acb_clear(b);
        arb_poly_clear(N); arb_poly_clear(Z); arb_poly_clear(F); arb_poly_clear(F2);
        acb_poly_clear(AN); acb_poly_clear(AZ); acb_poly_clear(AF);
    }

    TEST_FUNCTION_END(state);
}

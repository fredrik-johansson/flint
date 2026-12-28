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
#include "acb.h"
#include "acb_hypgeom.h"

/* The jets of the scaled functions e^(-z) I_nu(z) and e^z K_nu(z): the
   value is the scaled function; the first derivative in z is
   e^(-+z) (F' -+ F) with F' = (F_(nu-1) + F_(nu+1)) / 2 for I and
   -(F_(nu-1) + F_(nu+1)) / 2 for K, from the scaled values; the first
   derivative in nu is that of the jet of the unscaled function times
   e^(-+z). */
TEST_FUNCTION_START(acb_hypgeom_bessel_scaled_jet, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, z, t, u, a, b;
        acb_ptr J, U;
        slong prec, nu_len, z_len, n;
        int kind;

        acb_init(nu); acb_init(z); acb_init(t); acb_init(u); acb_init(a); acb_init(b);

        prec = 32 + n_randint(state, 200);
        kind = n_randint(state, 2);
        nu_len = 2;
        z_len = 2 + n_randint(state, 3);
        n = nu_len * z_len;
        J = _acb_vec_init(n);
        U = _acb_vec_init(n);

        acb_randtest(nu, state, 1 + n_randint(state, 100), 3);
        acb_randtest(z, state, 1 + n_randint(state, 100), 6);
        if (n_randint(state, 2))
        {
            /* (real data, and |z| large: the unscaled values are large or
               small) */
            arb_zero(acb_imagref(nu));
            arb_zero(acb_imagref(z));
            arb_abs(acb_realref(z), acb_realref(z));
            acb_mul_2exp_si(z, z, n_randint(state, 12));
        }
        if (acb_contains_zero(z))
            acb_add_ui(z, z, 1, prec);

        if (kind == 0)
            acb_hypgeom_bessel_i_scaled_jet(J, nu, z, nu_len, z_len, prec);
        else
            acb_hypgeom_bessel_k_scaled_jet(J, nu, z, nu_len, z_len, prec);

        /* value */
        if (kind == 0)
            acb_hypgeom_bessel_i_scaled(t, nu, z, prec);
        else
            acb_hypgeom_bessel_k_scaled(t, nu, z, prec);

        /* d/dz: e^(-+z) (F' -+ F) */
        acb_sub_ui(a, nu, 1, prec);
        acb_add_ui(b, nu, 1, prec);
        if (kind == 0)
        {
            acb_hypgeom_bessel_i_scaled(a, a, z, prec);
            acb_hypgeom_bessel_i_scaled(b, b, z, prec);
            acb_add(u, a, b, prec);
            acb_mul_2exp_si(u, u, -1);
            acb_sub(u, u, t, prec);
        }
        else
        {
            acb_hypgeom_bessel_k_scaled(a, a, z, prec);
            acb_hypgeom_bessel_k_scaled(b, b, z, prec);
            acb_add(u, a, b, prec);
            acb_mul_2exp_si(u, u, -1);
            acb_sub(u, t, u, prec);
        }

        /* d/dnu: from the unscaled jet */
        if (kind == 0)
            acb_hypgeom_bessel_i_jet(U, nu, z, nu_len, 1, prec);
        else
            acb_hypgeom_bessel_k_jet(U, nu, z, nu_len, 1, prec);
        if (kind == 0)
            acb_neg(a, z);
        else
            acb_set(a, z);
        acb_exp(a, a, prec);
        acb_mul(U + 1, U + 1, a, prec);

        if (!acb_overlaps(J, t) || !acb_overlaps(J + 1, u) || !acb_overlaps(J + z_len, U + 1))
        {
            flint_printf("FAIL\n\n");
            flint_printf("kind = %d, prec = %wd, z_len = %wd\n\n", kind, prec, z_len);
            flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
            flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
            flint_printf("J0 = "); acb_printd(J, 30); flint_printf("\n\n");
            flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
            flint_printf("J1 = "); acb_printd(J + 1, 30); flint_printf("\n\n");
            flint_printf("u = "); acb_printd(u, 30); flint_printf("\n\n");
            flint_printf("Jnu = "); acb_printd(J + z_len, 30); flint_printf("\n\n");
            flint_printf("Unu = "); acb_printd(U + 1, 30); flint_printf("\n\n");
            flint_abort();
        }

        _acb_vec_clear(J, n);
        _acb_vec_clear(U, n);
        acb_clear(nu); acb_clear(z); acb_clear(t); acb_clear(u); acb_clear(a); acb_clear(b);
    }

    TEST_FUNCTION_END(state);
}

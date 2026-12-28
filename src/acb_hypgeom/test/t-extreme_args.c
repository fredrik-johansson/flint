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
#include "fmpz.h"
#include "acb.h"
#include "acb_hypgeom.h"

/* The Bessel functions and the incomplete gamma functions at exact
   arguments z = m 2^E far outside the range of doubles (|E| beyond 1000,
   and tiny z with exponents like -10^100): the result is finite, accurate
   to about the working precision where the function has no zeros nearby,
   and satisfies Wronskians and recurrences. */

static int
acc_ok(const acb_t r, slong prec)
{
    return acb_is_finite(r) && acb_rel_accuracy_bits(r) >= prec - 24;
}

TEST_FUNCTION_START(acb_hypgeom_extreme_args, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, nu1, z, j0, j1, y0, y1, i0, i1, k0, k1, h, t, u;
        fmpz_t E;
        slong prec, a, b;
        int huge, real;

        acb_init(nu); acb_init(nu1); acb_init(z);
        acb_init(j0); acb_init(j1); acb_init(y0); acb_init(y1);
        acb_init(i0); acb_init(i1); acb_init(k0); acb_init(k1);
        acb_init(h); acb_init(t); acb_init(u);
        fmpz_init(E);

        prec = 16 + n_randint(state, 240);
        huge = n_randint(state, 2);

        if (huge)
            fmpz_set_ui(E, 500 + n_randint(state, 5000));
        else if (n_randint(state, 4) == 0)
        {
            fmpz_ui_pow_ui(E, 10, 4 + n_randint(state, 100));
            fmpz_neg(E, E);
        }
        else
            fmpz_set_si(E, -(slong) (500 + n_randint(state, 5000)));

        /* z = (a + b i) / 16 * 2^E */
        real = (n_randint(state, 3) == 0);
        do {
            a = (slong) n_randint(state, 64) - 32;
            b = real ? 0 : (slong) n_randint(state, 64) - 32;
        } while (a == 0 && b == 0);
        if (real)
            a = FLINT_ABS(a);
        acb_set_si_si(z, a, b);
        acb_mul_2exp_si(z, z, -4);
        acb_mul_2exp_fmpz(z, z, E);

        /* Re nu away from 0 (so that tiny z gives no cancellation);
           real order for real z */
        arb_set_si(acb_realref(nu), (slong) n_randint(state, 40) + 2);
        arb_mul_2exp_si(acb_realref(nu), acb_realref(nu), -2);
        if (n_randint(state, 2))
            arb_neg(acb_realref(nu), acb_realref(nu));
        if (!real && n_randint(state, 2))
        {
            arb_set_si(acb_imagref(nu), (slong) n_randint(state, 17) - 8);
            arb_mul_2exp_si(acb_imagref(nu), acb_imagref(nu), -2);
        }
        acb_add_ui(nu1, nu, 1, prec);

        acb_hypgeom_bessel_jy(j0, y0, nu, z, prec);
        acb_hypgeom_bessel_jy(j1, y1, nu1, z, prec);
        acb_hypgeom_bessel_i(i0, nu, z, prec);
        acb_hypgeom_bessel_i(i1, nu1, z, prec);
        acb_hypgeom_bessel_k(k0, nu, z, prec);
        acb_hypgeom_bessel_k(k1, nu1, z, prec);

        /* accuracy away from zeros: tiny z everywhere (Re nu != 0, and
           non-integer -nu for Y and K take the dominant power); huge z
           for J, Y off the real line, I off the imaginary line, K always */
        if (!huge || b != 0)
        {
            if (!acc_ok(j0, prec) || !acc_ok(y0, prec))
            {
                flint_printf("FAIL: J, Y accuracy\n\n");
                flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
                flint_printf("\nnu = "); acb_printd(nu, 20);
                flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
                flint_printf("J = "); acb_printd(j0, 20);
                flint_printf("\nY = "); acb_printd(y0, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        if ((!huge || a != 0) && !acc_ok(i0, prec))
        {
            flint_printf("FAIL: I accuracy\n\n");
            flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
            flint_printf("\nnu = "); acb_printd(nu, 20);
            flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
            flint_printf("I = "); acb_printd(i0, 20); flint_printf("\n\n");
            flint_abort();
        }

        if (!acc_ok(k0, prec))
        {
            flint_printf("FAIL: K accuracy\n\n");
            flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
            flint_printf("\nnu = "); acb_printd(nu, 20);
            flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
            flint_printf("K = "); acb_printd(k0, 20); flint_printf("\n\n");
            flint_abort();
        }

        if (!acb_is_finite(j0) || !acb_is_finite(y0) || !acb_is_finite(j1)
            || !acb_is_finite(y1) || !acb_is_finite(i1) || !acb_is_finite(k1))
        {
            flint_printf("FAIL: finite\n\n");
            flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
            flint_printf("\nnu = "); acb_printd(nu, 20);
            flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n\n", a, b);
            flint_abort();
        }

        /* J_{nu+1} Y_nu - J_nu Y_{nu+1} = 2 / (pi z) */
        acb_mul(t, j1, y0, prec);
        acb_submul(t, j0, y1, prec);
        acb_const_pi(u, prec);
        acb_mul(u, u, z, prec);
        acb_inv(u, u, prec);
        acb_mul_2exp_si(u, u, 1);
        if (!acb_overlaps(t, u))
        {
            flint_printf("FAIL: J, Y Wronskian\n\n");
            flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
            flint_printf("\nnu = "); acb_printd(nu, 20);
            flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
            flint_printf("t = "); acb_printd(t, 20);
            flint_printf("\nu = "); acb_printd(u, 20); flint_printf("\n\n");
            flint_abort();
        }

        /* I_nu K_{nu+1} + I_{nu+1} K_nu = 1 / z */
        acb_mul(t, i0, k1, prec);
        acb_addmul(t, i1, k0, prec);
        acb_inv(u, z, prec);
        if (!acb_overlaps(t, u))
        {
            flint_printf("FAIL: I, K Wronskian\n\n");
            flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
            flint_printf("\nnu = "); acb_printd(nu, 20);
            flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
            flint_printf("t = "); acb_printd(t, 20);
            flint_printf("\nu = "); acb_printd(u, 20); flint_printf("\n\n");
            flint_abort();
        }

        /* the same for the scaled functions (no exponentials of z) */
        acb_hypgeom_bessel_i_scaled(i0, nu, z, prec);
        acb_hypgeom_bessel_i_scaled(i1, nu1, z, prec);
        acb_hypgeom_bessel_k_scaled(k0, nu, z, prec);
        acb_hypgeom_bessel_k_scaled(k1, nu1, z, prec);
        acb_mul(t, i0, k1, prec);
        acb_addmul(t, i1, k0, prec);
        if (!acb_overlaps(t, u) || !acb_is_finite(t)
            || (huge && arb_is_positive(acb_realref(z)) && !acc_ok(t, prec)))
        {
            flint_printf("FAIL: scaled I, K Wronskian\n\n");
            flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
            flint_printf("\nnu = "); acb_printd(nu, 20);
            flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
            flint_printf("t = "); acb_printd(t, 20);
            flint_printf("\nu = "); acb_printd(u, 20); flint_printf("\n\n");
            flint_abort();
        }

        /* H1 = J + i Y */
        acb_hypgeom_bessel_h1(h, nu, z, prec);
        acb_mul_onei(t, y0);
        acb_add(t, t, j0, prec);
        if (!acb_overlaps(h, t) || !acb_is_finite(h)
            || (huge && b > 0 && !acc_ok(h, prec)))
        {
            flint_printf("FAIL: H1\n\n");
            flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
            flint_printf("\nnu = "); acb_printd(nu, 20);
            flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
            flint_printf("h = "); acb_printd(h, 20);
            flint_printf("\nt = "); acb_printd(t, 20); flint_printf("\n\n");
            flint_abort();
        }

        /* H2 = J - i Y */
        acb_hypgeom_bessel_h2(h, nu, z, prec);
        acb_div_onei(t, y0);
        acb_add(t, t, j0, prec);
        if (!acb_overlaps(h, t) || !acb_is_finite(h)
            || (huge && b < 0 && !acc_ok(h, prec)))
        {
            flint_printf("FAIL: H2\n\n");
            flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
            flint_printf("\nnu = "); acb_printd(nu, 20);
            flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
            flint_printf("h = "); acb_printd(h, 20);
            flint_printf("\nt = "); acb_printd(t, 20); flint_printf("\n\n");
            flint_abort();
        }

        /* incomplete gamma with s = nu: Gamma(s+1, z) = s Gamma(s, z)
           + z^s e^-z, gamma(s+1, z) = s gamma(s, z) - z^s e^-z,
           and Gamma(s, z) + gamma(s, z) = Gamma(s) */
        if (!(huge && a < 0) && !(acb_is_int(nu) && arb_is_nonpositive(acb_realref(nu))))
        {
            slong wp = prec + 64 + (huge ? fmpz_get_si(E) : 0);

            acb_pow(u, z, nu, wp + fmpz_bits(E));
            acb_neg(t, z);
            acb_exp(t, t, wp);
            acb_mul(u, u, t, wp);   /* z^s e^-z */

            acb_hypgeom_gamma_upper(i0, nu, z, 0, prec);
            acb_hypgeom_gamma_upper(i1, nu1, z, 0, prec);
            acb_hypgeom_gamma_lower(k0, nu, z, 0, prec);
            acb_hypgeom_gamma_lower(k1, nu1, z, 0, prec);

            acb_mul(t, nu, i0, prec);
            acb_add(t, t, u, prec);
            if (!acb_overlaps(t, i1) || !acc_ok(i0, prec))
            {
                flint_printf("FAIL: upper gamma\n\n");
                flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
                flint_printf("\ns = "); acb_printd(nu, 20);
                flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
                flint_printf("G0 = "); acb_printd(i0, 20);
                flint_printf("\nG1 = "); acb_printd(i1, 20);
                flint_printf("\nt = "); acb_printd(t, 20); flint_printf("\n\n");
                flint_abort();
            }

            acb_mul(t, nu, k0, prec);
            acb_sub(t, t, u, prec);
            if (!acb_overlaps(t, k1) || (!(huge && a == 0) && !acc_ok(k0, prec)))
            {
                flint_printf("FAIL: lower gamma\n\n");
                flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
                flint_printf("\ns = "); acb_printd(nu, 20);
                flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
                flint_printf("g0 = "); acb_printd(k0, 20);
                flint_printf("\ng1 = "); acb_printd(k1, 20);
                flint_printf("\nt = "); acb_printd(t, 20); flint_printf("\n\n");
                flint_abort();
            }

            acb_add(t, i0, k0, prec);
            acb_gamma(u, nu, prec);
            if (!acb_overlaps(t, u))
            {
                flint_printf("FAIL: Gamma(s, z) + gamma(s, z)\n\n");
                flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
                flint_printf("\ns = "); acb_printd(nu, 20);
                flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
                flint_printf("t = "); acb_printd(t, 20);
                flint_printf("\nu = "); acb_printd(u, 20); flint_printf("\n\n");
                flint_abort();
            }

            /* P + Q = 1 */
            acb_hypgeom_gamma_upper(i0, nu, z, 1, prec);
            acb_hypgeom_gamma_lower(k0, nu, z, 1, prec);
            acb_add(t, i0, k0, prec);
            acb_sub_ui(t, t, 1, prec);
            {
                mag_t m, r;
                int bad;

                /* radius <= 2^(20-prec) (1 + |Q|) where P, Q do not
                   cancel */
                mag_init(m);
                mag_init(r);
                acb_get_mag(m, i0);
                mag_add_ui(m, m, 1);
                mag_mul_2exp_si(m, m, 20 - prec);
                mag_hypot(r, arb_radref(acb_realref(t)), arb_radref(acb_imagref(t)));
                bad = !acb_contains_zero(t) || !acb_is_finite(t)
                    || ((huge || arb_is_positive(acb_realref(nu))) && mag_cmp(r, m) > 0);
                mag_clear(m);
                mag_clear(r);

                if (bad)
                {
                    flint_printf("FAIL: P + Q\n\n");
                    flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
                    flint_printf("\ns = "); acb_printd(nu, 20);
                    flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
                    flint_printf("Q = "); acb_printd(i0, 20);
                    flint_printf("\nP = "); acb_printd(k0, 20); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        /* beyond the cap on the bits of the exponentials (|z| ~ 2^(10^6)
           at low precision): crude but finite bounds on the real line,
           computed quickly (the test would time out otherwise) */
        if (huge && real && acb_is_real(nu) && prec < 128)
        {
            mag_t m;
            int bad;

            mag_init(m);
            acb_set_si(u, a);
            acb_mul_2exp_si(u, u, 1000000);
            acb_hypgeom_bessel_j(t, nu, u, prec);
            acb_get_mag(m, t);
            bad = !acb_is_finite(t) || mag_cmp_2exp_si(m, 0) > 0;
            acb_hypgeom_bessel_k(t, nu, u, prec);
            acb_get_mag(m, t);
            bad = bad || !acb_is_finite(t) || mag_cmp_2exp_si(m, 0) > 0;
            acb_hypgeom_gamma_upper(t, nu, u, 0, prec);
            bad = bad || !acb_is_finite(t);
            if (bad)
            {
                flint_printf("FAIL: beyond the cap\n\n");
                flint_printf("prec = %wd, a = %wd\nnu = ", prec, a); acb_printd(nu, 20);
                flint_printf("\nt = "); acb_printd(t, 20); flint_printf("\n\n");
                flint_abort();
            }
            mag_clear(m);
        }

        /* wide real balls at huge real z, with a radius far beyond 1
           (where the phase of the oscillation is lost): finite bounds
           which contain the values at the midpoint, for J and Y of
           modulus at most 1 */
        if (huge && real && acb_is_real(nu))
        {
            mag_t m;
            int bad = 0, f;

            mag_init(m);
            acb_get_mag(m, z);
            mag_mul_2exp_si(m, m, -10);
            acb_set(u, z);
            arb_add_error_mag(acb_realref(u), m);

            for (f = 0; f < 4 && !bad; f++)
            {
                if (f == 0)
                {
                    acb_hypgeom_bessel_j(t, nu, u, prec);
                    acb_hypgeom_bessel_j(h, nu, z, prec);
                }
                else if (f == 1)
                {
                    acb_hypgeom_bessel_y(t, nu, u, prec);
                    acb_hypgeom_bessel_y(h, nu, z, prec);
                }
                else if (f == 2)
                {
                    acb_hypgeom_bessel_k(t, nu, u, prec);
                    acb_hypgeom_bessel_k(h, nu, z, prec);
                }
                else if (arb_is_nonnegative(acb_realref(nu)))
                {
                    acb_hypgeom_bessel_i(t, nu, u, prec);
                    acb_hypgeom_bessel_i(h, nu, z, prec);
                }
                else
                    break;

                bad = !acb_is_finite(t) || !acb_overlaps(t, h);
                if (!bad && f <= 1)
                {
                    acb_get_mag(m, t);
                    bad = mag_cmp_2exp_si(m, 1) > 0;
                }
            }

            if (bad)
            {
                flint_printf("FAIL: wide ball (%d)\n\n", f - 1);
                flint_printf("prec = %wd, E = ", prec); fmpz_print(E);
                flint_printf("\nnu = "); acb_printd(nu, 20);
                flint_printf("\nz = (%wd + %wd i)/16 * 2^E\n", a, b);
                flint_printf("t = "); acb_printd(t, 20); flint_printf("\n\n");
                flint_abort();
            }
            mag_clear(m);
        }

        acb_clear(nu); acb_clear(nu1); acb_clear(z);
        acb_clear(j0); acb_clear(j1); acb_clear(y0); acb_clear(y1);
        acb_clear(i0); acb_clear(i1); acb_clear(k0); acb_clear(k1);
        acb_clear(h); acb_clear(t); acb_clear(u);
        fmpz_clear(E);
    }

    TEST_FUNCTION_END(state);
}

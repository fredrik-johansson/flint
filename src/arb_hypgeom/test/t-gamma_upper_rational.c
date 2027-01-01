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
#include "fmpzi.h"
#include "arb.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"

/* Gamma(s, z), gamma(s, z) and their jets at rational s (and s in Q(i)) against the
   general functions with s as a ball */
TEST_FUNCTION_START(arb_hypgeom_gamma_upper_rational, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq_t s;
        fmpqi_t si;
        arb_t sb, z;
        mag_t big, tm;
        acb_t sc, zc;
        arb_ptr r1, r2;
        acb_ptr c1, c2;
        slong prec, s_len, z_len, n, k, q;
        int regularized, upper;

        fmpq_init(s);
        fmpqi_init(si);
        arb_init(sb); arb_init(z);
        mag_init(big); mag_init(tm);
        acb_init(sc); acb_init(zc);

        prec = 2 + n_randint(state, n_randint(state, 4) == 0 ? 3000 : 900);
        s_len = 1 + n_randint(state, 3);
        z_len = (n_randint(state, 6) == 0) ? 2 : 1;
        n = s_len * z_len;
        regularized = n_randint(state, 3);

        upper = n_randint(state, 2);
        q = 1 + n_randint(state, 12);
        do {
            fmpq_set_si(s, (slong) n_randint(state, 60 * q + 1) - 30 * q, q);
        } while (!upper && fmpz_is_one(fmpq_denref(s)) && fmpz_sgn(fmpq_numref(s)) <= 0);

        /* z > 0, exact or not, from 2^-6 to 2^12 */
        arb_urandom(z, state, 2 + n_randint(state, prec + 20));
        arb_add_ui(z, z, 1, prec + 20);
        arb_mul_2exp_si(z, z, (slong) n_randint(state, 19) - 6);
        if (n_randint(state, 2))
            mag_zero(arb_radref(z));
        else
            mag_set_ui_2exp_si(arb_radref(z), 1, -(slong) n_randint(state, prec + 10));

        r1 = _arb_vec_init(n);
        r2 = _arb_vec_init(n);
        c1 = _acb_vec_init(n);
        c2 = _acb_vec_init(n);

        arb_set_fmpq(sb, s, prec + 100);
        if (upper)
        {
            arb_hypgeom_gamma_upper_fmpq_jet(r1, s, z, s_len, z_len, regularized, prec);
            arb_hypgeom_gamma_upper_jet(r2, sb, z, s_len, z_len, regularized, prec + 30);
        }
        else
        {
            arb_hypgeom_gamma_lower_fmpq_jet(r1, s, z, s_len, z_len, regularized, prec);
            arb_hypgeom_gamma_lower_jet(r2, sb, z, s_len, z_len, regularized, prec + 30);
        }

        /* (the accuracy: the value to prec - 30 bits; the higher
           coefficients of a jet to min(prec - 30, prec / 2 - 10) bits,
           relative to themselves or to the largest coefficient, as the
           jets are accepted before a DFT fallback) */
        mag_zero(big);
        for (k = 0; k < n; k++)
        {
            arb_get_mag_lower(tm, r2 + k);
            mag_max(big, big, tm);
        }

        for (k = 0; k < n; k++)
        {
            slong need = (k == 0) ? prec - 30 : FLINT_MIN(prec - 30, prec / 2 - 10);
            int acc_ok;

            mag_mul_2exp_si(tm, big, -need);
            acc_ok = arb_rel_accuracy_bits(r1 + k) >= need
                || (k > 0 && mag_cmp(arb_radref(r1 + k), tm) <= 0);

            if (!arb_overlaps(r1 + k, r2 + k) ||
                (arb_is_exact(z) && prec > 64 && !arb_contains_zero(r2 + k)
                    && arb_rel_accuracy_bits(r2 + k) > prec && !acc_ok))
            {
                flint_printf("FAIL (real)\n\n");
                flint_printf("upper = %d, prec = %wd, s_len = %wd, z_len = %wd, regularized = %d, k = %wd\n\n", upper, prec, s_len, z_len, regularized, k);
                flint_printf("s = "); fmpq_print(s); flint_printf("\n\n");
                flint_printf("z = "); arb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); arb_printd(r1 + k, 30); flint_printf("\n\n");
                flint_printf("r2 = "); arb_printd(r2 + k, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* Q(i): the real part as s, an imaginary part sometimes */
        fmpz_set(fmpzi_realref(fmpqi_numref(si)), fmpq_numref(s));
        fmpz_set(fmpqi_denref(si), fmpq_denref(s));
        if (n_randint(state, 2))
            fmpz_set_si(fmpzi_imagref(fmpqi_numref(si)), (slong) n_randint(state, 41) - 20);
        fmpqi_canonicalise(si);

        acb_set_arb(zc, z);
        if (upper)
            acb_hypgeom_gamma_upper_fmpqi_jet(c1, si, zc, s_len, z_len, regularized, prec);
        else
            acb_hypgeom_gamma_lower_fmpqi_jet(c1, si, zc, s_len, z_len, regularized, prec);

        arb_set_fmpz(acb_realref(sc), fmpzi_realref(fmpqi_numref(si)));
        arb_set_fmpz(acb_imagref(sc), fmpzi_imagref(fmpqi_numref(si)));
        acb_div_fmpz(sc, sc, fmpqi_denref(si), prec + 100);
        if (upper)
            acb_hypgeom_gamma_upper_jet(c2, sc, zc, s_len, z_len, regularized, prec + 30);
        else
            acb_hypgeom_gamma_lower_jet(c2, sc, zc, s_len, z_len, regularized, prec + 30);

        for (k = 0; k < n; k++)
        {
            if (!acb_overlaps(c1 + k, c2 + k))
            {
                flint_printf("FAIL (complex)\n\n");
                flint_printf("prec = %wd, s_len = %wd, z_len = %wd, regularized = %d, k = %wd\n\n", prec, s_len, z_len, regularized, k);
                flint_printf("z = "); arb_printd(z, 30); flint_printf("\n\n");
                flint_printf("c1 = "); acb_printd(c1 + k, 30); flint_printf("\n\n");
                flint_printf("c2 = "); acb_printd(c2 + k, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        _arb_vec_clear(r1, n);
        _arb_vec_clear(r2, n);
        _acb_vec_clear(c1, n);
        _acb_vec_clear(c2, n);
        fmpq_clear(s);
        fmpqi_clear(si);
        arb_clear(sb); arb_clear(z);
        mag_clear(big); mag_clear(tm);
        acb_clear(sc); acb_clear(zc);
    }

    /* a ball s containing a short rational (the rational centre of
       the midpoint route, from 512 bits): against the rational s */
    for (iter = 0; iter < 30 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq_t q;
        arb_t sb, z, r1, r2;
        slong prec = 512 + n_randint(state, 1500);
        int upper = n_randint(state, 2), regularized = n_randint(state, 3);

        fmpq_init(q);
        arb_init(sb); arb_init(z); arb_init(r1); arb_init(r2);

        fmpq_set_si(q, 1 + n_randint(state, 100), 3 + n_randint(state, 50));
        arb_set_fmpq(sb, q, prec);
        if (n_randint(state, 2))
            mag_mul_2exp_si(arb_radref(sb), arb_radref(sb), n_randint(state, prec / 2));
        arb_set_ui(z, 1 + n_randint(state, 60));
        arb_div_ui(z, z, 1 + n_randint(state, 8), prec);

        if (upper)
        {
            arb_hypgeom_gamma_upper(r1, sb, z, regularized, prec);
            arb_hypgeom_gamma_upper_fmpq(r2, q, z, regularized, prec);
        }
        else
        {
            arb_hypgeom_gamma_lower(r1, sb, z, regularized, prec);
            arb_hypgeom_gamma_lower_fmpq(r2, q, z, regularized, prec);
        }

        /* (r1 contains r2 as the ball s contains q) */
        if (!arb_contains(r1, r2) && arb_rel_accuracy_bits(r2) > arb_rel_accuracy_bits(r1))
        {
            flint_printf("FAIL (ball s)\n\n");
            flint_printf("q = "); fmpq_print(q); flint_printf(", prec = %wd, upper = %d, regularized = %d\n\n", prec, upper, regularized);
            flint_printf("r1 = "); arb_printd(r1, 30); flint_printf("\n\n");
            flint_printf("r2 = "); arb_printd(r2, 30); flint_printf("\n\n");
            flint_abort();
        }

        fmpq_clear(q);
        arb_clear(sb); arb_clear(z); arb_clear(r1); arb_clear(r2);
    }

    TEST_FUNCTION_END(state);
}

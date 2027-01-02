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
#include "acb_hypgeom/impl.h"

/* Gamma(a, z) for rational a and exact real z > 0 by the real kernels of
   arb_hypgeom (gamma_upper_bb_fmpq.c: values, jets in a), by the continued
   fraction (gamma_upper_cf_fmpq.c, by binary splitting and by the forward
   recurrence), against the general code with s as a
   ball of radius 2^-(prec+100) around a (which does not take these paths);
   the same a several times, at growing precision (the cached Gamma(a + e)) */
TEST_FUNCTION_START(acb_hypgeom_gamma_upper_bb_fmpq, state)
{
    slong iter, succ_bb = 0, succ_cf = 0, succ_jet = 0;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq_t a;
        arb_t z, r1;
        acb_t s, zz, r2;
        arb_ptr J1;
        acb_ptr J2;
        slong prec, zbits, e, len, k, rep;
        int ok;

        fmpq_init(a);
        arb_init(z); arb_init(r1);
        acb_init(s); acb_init(zz); acb_init(r2);

        /* a = p/q, |a| <= 40, the denominators of the special cases and others */
        {
            static const slong qs[] = { 1, 2, 3, 4, 5, 6, 7, 8, 12 };
            slong q = qs[n_randint(state, 9)];
            fmpq_set_si(a, (slong) n_randint(state, 80 * q + 1) - 40 * q, q);
            /* (sometimes plus 2^-e: a of more than 64 bits, which the
               kernels take up to ACB_HYPGEOM_GAMMA_BB_SBITS(prec)) */
            if (n_randint(state, 8) == 0)
            {
                fmpq_t t;
                fmpq_init(t);
                fmpz_one(fmpq_numref(t));
                fmpz_one_2exp(fmpq_denref(t), 1 + n_randint(state, 150));
                fmpq_add(a, a, t);
                fmpq_clear(t);
            }
        }

        len = 1 + n_randint(state, 3);
        J1 = _arb_vec_init(len);
        J2 = _acb_vec_init(len);

        for (rep = 0; rep < 2; rep++)
        {
            prec = 64 + n_randint(state, 1200) + 300 * rep;

            /* z of few or many bits, from 2^-6 to 2^13 */
            zbits = n_randint(state, 2) ? 2 + n_randint(state, 30) : 2 + n_randint(state, 2 * prec);
            e = (slong) n_randint(state, 20) - 6;
            arb_urandom(z, state, zbits);
            mag_zero(arb_radref(z));
            arb_mul_2exp_si(z, z, e);
            if (arb_is_zero(z))
                arb_one(z);

            arb_set_fmpq(acb_realref(s), a, prec + 200);
            arb_get_mid_arb(acb_realref(s), acb_realref(s));
            mag_set_ui_2exp_si(arb_radref(acb_realref(s)), 1, -prec - 100);
            arb_zero(acb_imagref(s));
            acb_set_arb(zz, z);

            /* the values */
            ok = _acb_hypgeom_gamma_upper_bb_fmpq(r1, a, z, prec);
            if (ok)
            {
                succ_bb++;
                acb_hypgeom_gamma_upper(r2, s, zz, 0, prec);
                if (!arb_overlaps(r1, acb_realref(r2)) || arb_rel_accuracy_bits(r1) < prec - 4)
                {
                    flint_printf("FAIL: values\n\n");
                    flint_printf("prec = %wd, a = ", prec); fmpq_print(a); flint_printf("\n\n");
                    flint_printf("z = "); arb_printd(z, 30); flint_printf("\n\n");
                    flint_printf("r1 = "); arb_printd(r1, 30); flint_printf("\n\n");
                    flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }

            /* the lower function */
            if (!(fmpz_is_one(fmpq_denref(a)) && fmpz_sgn(fmpq_numref(a)) <= 0))
            {
                ok = _acb_hypgeom_gamma_lower_bb_fmpq_jet(J1, a, z, len, prec);
                if (ok)
                {
                    succ_bb++;
                    if (len == 1)
                        acb_hypgeom_gamma_lower(J2, s, zz, 0, prec);
                    else
                        acb_hypgeom_gamma_lower_jet(J2, s, zz, len, 1, 0, prec);
                    for (k = 0; k < len; k++)
                    {
                        if (!arb_overlaps(J1 + k, acb_realref(J2 + k)) || arb_rel_accuracy_bits(J1 + k) < prec - 4)
                        {
                            flint_printf("FAIL: lower\n\n");
                            flint_printf("prec = %wd, len = %wd, k = %wd, a = ", prec, len, k); fmpq_print(a); flint_printf("\n\n");
                            flint_printf("z = "); arb_printd(z, 30); flint_printf("\n\n");
                            flint_printf("J1 = "); arb_printd(J1 + k, 30); flint_printf("\n\n");
                            flint_printf("J2 = "); acb_printd(J2 + k, 30); flint_printf("\n\n");
                            flint_abort();
                        }
                    }
                }
            }

            /* the continued fraction (z of few bits) */
            if (arf_bits(arb_midref(z)) <= 64)
            {
                ok = _acb_hypgeom_gamma_upper_cf_fmpq(r1, a, z, prec);
                if (ok)
                {
                    succ_cf++;
                    acb_hypgeom_gamma_upper(r2, s, zz, 0, prec);
                    if (!arb_overlaps(r1, acb_realref(r2)) || arb_rel_accuracy_bits(r1) < prec - 4)
                    {
                        flint_printf("FAIL: continued fraction\n\n");
                        flint_printf("prec = %wd, a = ", prec); fmpq_print(a); flint_printf("\n\n");
                        flint_printf("z = "); arb_printd(z, 30); flint_printf("\n\n");
                        flint_printf("r1 = "); arb_printd(r1, 30); flint_printf("\n\n");
                        flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                        flint_abort();
                    }
                }
            }

            /* the continued fraction by the forward recurrence (z of any
               length) */
            ok = _acb_hypgeom_gamma_upper_cf_fmpq_forward(r1, a, z, prec);
            if (ok)
            {
                succ_cf++;
                acb_hypgeom_gamma_upper(r2, s, zz, 0, prec);
                if (!arb_overlaps(r1, acb_realref(r2)) || arb_rel_accuracy_bits(r1) < prec - 4)
                {
                    flint_printf("FAIL: continued fraction (forward)\n\n");
                    flint_printf("prec = %wd, a = ", prec); fmpq_print(a); flint_printf("\n\n");
                    flint_printf("z = "); arb_printd(z, 30); flint_printf("\n\n");
                    flint_printf("r1 = "); arb_printd(r1, 30); flint_printf("\n\n");
                    flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }

            /* the jets */
            if (len > 1)
            {
                ok = _acb_hypgeom_gamma_upper_bb_fmpq_jet(J1, a, z, len, prec);
                if (ok)
                {
                    succ_jet++;
                    acb_hypgeom_gamma_upper_jet(J2, s, zz, len, 1, 0, prec);
                    for (k = 0; k < len; k++)
                    {
                        if (!arb_overlaps(J1 + k, acb_realref(J2 + k)) || arb_rel_accuracy_bits(J1 + k) < prec - 4)
                        {
                            flint_printf("FAIL: jets\n\n");
                            flint_printf("prec = %wd, len = %wd, k = %wd, a = ", prec, len, k); fmpq_print(a); flint_printf("\n\n");
                            flint_printf("z = "); arb_printd(z, 30); flint_printf("\n\n");
                            flint_printf("J1 = "); arb_printd(J1 + k, 30); flint_printf("\n\n");
                            flint_printf("J2 = "); acb_printd(J2 + k, 30); flint_printf("\n\n");
                            flint_abort();
                        }
                    }
                }
            }
        }

        /* complex a = (p + i r)/q (gamma_upper_bb_cz.c) */
        {
            fmpqi_t sc;
            acb_t c1, c2, sb;
            slong cprec = 64 + n_randint(state, 1500);

            fmpqi_init(sc);
            acb_init(c1); acb_init(c2); acb_init(sb);

            fmpz_set_si(fmpqi_denref(sc), 1 + n_randint(state, 8));
            fmpz_set_si(fmpzi_realref(fmpqi_numref(sc)), (slong) n_randint(state, 81) - 40);
            fmpz_set_si(fmpzi_imagref(fmpqi_numref(sc)), (slong) n_randint(state, 401) - 200);
            /* (sometimes |s| up to some 3000 at 4096 bits and above) */
            if (n_randint(state, 16) == 0)
            {
                fmpz_set_si(fmpzi_imagref(fmpqi_numref(sc)), (slong) n_randint(state, 6001) - 3000);
                cprec = 4096 + n_randint(state, 2000);
            }
            if (fmpz_is_zero(fmpzi_imagref(fmpqi_numref(sc))))
                fmpz_one(fmpzi_imagref(fmpqi_numref(sc)));
            /* (sometimes of more than 64 bits) */
            if (n_randint(state, 8) == 0)
            {
                slong e = 1 + n_randint(state, 100);
                fmpz_mul_2exp(fmpqi_denref(sc), fmpqi_denref(sc), e);
                fmpz_mul_2exp(fmpzi_realref(fmpqi_numref(sc)), fmpzi_realref(fmpqi_numref(sc)), e);
                fmpz_add_ui(fmpzi_realref(fmpqi_numref(sc)), fmpzi_realref(fmpqi_numref(sc)), 1);
                fmpz_mul_2exp(fmpzi_imagref(fmpqi_numref(sc)), fmpzi_imagref(fmpqi_numref(sc)), e);
            }
            fmpqi_canonicalise(sc);

            if (_acb_hypgeom_gamma_upper_bb_fmpqi(c1, sc, z, cprec))
            {
                succ_bb++;
                arb_set_fmpz(acb_realref(sb), fmpzi_realref(fmpqi_numref(sc)));
                arb_set_fmpz(acb_imagref(sb), fmpzi_imagref(fmpqi_numref(sc)));
                acb_div_fmpz(sb, sb, fmpqi_denref(sc), cprec + 100);
                /* (inexact, so that the reference does not take the
                   kernel itself) */
                acb_get_mid(sb, sb);
                arb_add_error_2exp_si(acb_realref(sb), -cprec - 100);
                acb_set_arb(zz, z);
                acb_hypgeom_gamma_upper(c2, sb, zz, 0, cprec + 20);
                if (!acb_overlaps(c1, c2) || acb_rel_accuracy_bits(c1) < cprec - 4)
                {
                    flint_printf("FAIL: complex\n\n");
                    flint_printf("prec = %wd, s = ", cprec); fmpqi_print(sc); flint_printf("\n\n");
                    flint_printf("z = "); arb_printd(z, 30); flint_printf("\n\n");
                    flint_printf("c1 = "); acb_printd(c1, 30); flint_printf("\n\n");
                    flint_printf("c2 = "); acb_printd(c2, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }

            fmpqi_clear(sc);
            acb_clear(c1); acb_clear(c2); acb_clear(sb);
        }

        /* complex z (gamma_upper_bb_cz.c) */
        {
            fmpqi_t sc;
            acb_t c1, c2, sb, zc;
            slong cprec = 64 + n_randint(state, 1500);

            fmpqi_init(sc);
            acb_init(c1); acb_init(c2); acb_init(sb); acb_init(zc);

            fmpz_set_si(fmpqi_denref(sc), 1 + n_randint(state, 8));
            fmpz_set_si(fmpzi_realref(fmpqi_numref(sc)), (slong) n_randint(state, 81) - 40);
            fmpz_set_si(fmpzi_imagref(fmpqi_numref(sc)), n_randint(state, 2) ? 0 : (slong) n_randint(state, 401) - 200);
            fmpqi_canonicalise(sc);

            acb_set_arb(zc, z);
            arb_urandom(acb_imagref(zc), state, 2 + n_randint(state, 2 * cprec));
            arb_mul_2exp_si(acb_imagref(zc), acb_imagref(zc), (slong) n_randint(state, 16) - 4);
            mag_zero(arb_radref(acb_imagref(zc)));
            if (n_randint(state, 2))
                arb_neg(acb_imagref(zc), acb_imagref(zc));
            /* (also Re z <= 0) */
            if (n_randint(state, 3) == 0)
                arb_neg(acb_realref(zc), acb_realref(zc));
            else if (n_randint(state, 8) == 0)
                arb_zero(acb_realref(zc));

            if (_acb_hypgeom_gamma_upper_bb_cz(c1, sc, zc, cprec))
            {
                succ_bb++;
                arb_set_fmpz(acb_realref(sb), fmpzi_realref(fmpqi_numref(sc)));
                arb_set_fmpz(acb_imagref(sb), fmpzi_imagref(fmpqi_numref(sc)));
                acb_div_fmpz(sb, sb, fmpqi_denref(sc), cprec + 100);
                acb_get_mid(sb, sb);
                arb_add_error_2exp_si(acb_realref(sb), -cprec - 100);
                acb_hypgeom_gamma_upper(c2, sb, zc, 0, cprec + 20);
                if (!acb_overlaps(c1, c2) || acb_rel_accuracy_bits(c1) < cprec - 4)
                {
                    flint_printf("FAIL: complex z\n\n");
                    flint_printf("prec = %wd, s = ", cprec); fmpqi_print(sc); flint_printf("\n\n");
                    flint_printf("z = "); acb_printd(zc, 30); flint_printf("\n\n");
                    flint_printf("c1 = "); acb_printd(c1, 30); flint_printf("\n\n");
                    flint_printf("c2 = "); acb_printd(c2, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }

            fmpqi_clear(sc);
            acb_clear(c1); acb_clear(c2); acb_clear(sb); acb_clear(zc);
        }

        _arb_vec_clear(J1, len);
        _acb_vec_clear(J2, len);
        fmpq_clear(a);
        arb_clear(z); arb_clear(r1);
        acb_clear(s); acb_clear(zz); acb_clear(r2);
    }

    if (succ_bb == 0 || succ_cf == 0 || succ_jet == 0)
    {
        flint_printf("FAIL: not exercised (%wd, %wd, %wd)\n", succ_bb, succ_cf, succ_jet);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}

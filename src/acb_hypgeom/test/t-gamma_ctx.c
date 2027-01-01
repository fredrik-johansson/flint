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
#include "fmpzi.h"
#include "acb.h"
#include "acb_hypgeom.h"

/* the evaluation with a context against the plain functions: several z
   for one s, at precisions rising and falling from call to call */
TEST_FUNCTION_START(acb_hypgeom_gamma_ctx, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_hypgeom_gamma_ctx_t ctx;
        acb_t s, z, r1, r2, g;
        slong k, prec;
        int upper, regularized;

        acb_init(s); acb_init(z); acb_init(r1); acb_init(r2); acb_init(g);

        switch (n_randint(state, 4))
        {
            case 0:   /* exact, small */
                acb_set_si(s, (slong) n_randint(state, 40) - 20);
                arb_set_si(acb_imagref(s), (slong) n_randint(state, 3) - 1);
                acb_mul_2exp_si(s, s, -(slong) n_randint(state, 3));
                break;
            case 1:   /* a ball */
                acb_randtest(s, state, 2 + n_randint(state, 200), 4);
                break;
            case 2:   /* exact, large */
                acb_set_d_d(s, (double) n_randint(state, 4000) - 2000.0 + 0.25, (double) n_randint(state, 600) - 300.0);
                break;
            default:
                acb_urandom(s, state, 200);
                acb_mul_2exp_si(s, s, n_randint(state, 6));
                acb_get_mid(s, s);
        }

        acb_hypgeom_gamma_ctx_init(ctx, s);

        /* Gamma(s) from the context */
        prec = 2 + n_randint(state, 400);
        acb_hypgeom_gamma_ctx_gamma(r1, ctx, prec);
        acb_gamma(r2, s, prec);
        if (!acb_overlaps(r1, r2))
        {
            flint_printf("FAIL: gamma\n\ns = "); acb_printd(s, 30);
            flint_printf("\n\nr1 = "); acb_printd(r1, 30); flint_printf("\n\nr2 = "); acb_printd(r2, 30); flint_printf("\n\n");
            flint_abort();
        }

        for (k = 0; k < 6; k++)
        {
            prec = 2 + n_randint(state, 600);
            upper = n_randint(state, 2);
            regularized = n_randint(state, 3);

            acb_randtest(z, state, 2 + n_randint(state, 200), 4);
            if (n_randint(state, 2))
                acb_get_mid(z, z);

            if (upper)
            {
                acb_hypgeom_gamma_upper_ctx(r1, ctx, z, regularized, prec);
                acb_hypgeom_gamma_upper(r2, s, z, regularized, prec);
            }
            else
            {
                acb_hypgeom_gamma_lower_ctx(r1, ctx, z, regularized, prec);
                acb_hypgeom_gamma_lower(r2, s, z, regularized, prec);
            }

            if (!acb_overlaps(r1, r2))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("upper = %d, regularized = %d, prec = %wd\n\n", upper, regularized, prec);
                flint_printf("s = "); acb_printd(s, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }

            /* the context's values are those of the caller's accuracy at
               least, up to rounding */
            if (acb_is_finite(r2) && acb_rel_accuracy_bits(r1) < FLINT_MIN(acb_rel_accuracy_bits(r2), prec) - 10
                && acb_rel_accuracy_bits(r2) > 10)
            {
                flint_printf("FAIL: accuracy\n\n");
                flint_printf("upper = %d, regularized = %d, prec = %wd\n\n", upper, regularized, prec);
                flint_printf("s = "); acb_printd(s, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }

            /* aliasing of the result with z */
            acb_set(g, z);
            if (upper)
                acb_hypgeom_gamma_upper_ctx(g, ctx, g, regularized, prec);
            else
                acb_hypgeom_gamma_lower_ctx(g, ctx, g, regularized, prec);
            if (!acb_overlaps(g, r2))
            {
                flint_printf("FAIL: aliasing\n\n");
                flint_abort();
            }
        }

        acb_hypgeom_gamma_ctx_clear(ctx);
        acb_clear(s); acb_clear(z); acb_clear(r1); acb_clear(r2); acb_clear(g);
    }

    /* a context of an exact s in Q(i) against s as a ball */
    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_hypgeom_gamma_ctx_t ctx;
        fmpqi_t q;
        acb_t s, z, r1, r2;
        slong k, prec;
        int upper, regularized;

        fmpqi_init(q);
        acb_init(s); acb_init(z); acb_init(r1); acb_init(r2);

        fmpz_set_si(fmpzi_realref(fmpqi_numref(q)), (slong) n_randint(state, 400) - 200);
        if (n_randint(state, 2))
            fmpz_set_si(fmpzi_imagref(fmpqi_numref(q)), (slong) n_randint(state, 400) - 200);
        fmpz_set_ui(fmpqi_denref(q), 1 + n_randint(state, 40));
        fmpqi_canonicalise(q);

        acb_hypgeom_gamma_ctx_init_fmpqi(ctx, q);

        for (k = 0; k < 4; k++)
        {
            prec = (n_randint(state, 30) == 0) ? 4096 + n_randint(state, 1000) : 2 + n_randint(state, 600);
            upper = n_randint(state, 2);
            regularized = n_randint(state, 3);

            acb_randtest(z, state, 2 + n_randint(state, 200), 4);
            if (n_randint(state, 2))
                acb_get_mid(z, z);
            if (prec > 1000)
            {
                /* (a z of many bits with |z| ~ 300, where the kernels take q) */
                acb_set_d_d(z, (double) n_randint(state, 600) - 300.0, (double) n_randint(state, 600) - 300.0);
                acb_const_pi(r1, prec);
                acb_mul(z, z, r1, prec);
                acb_get_mid(z, z);
            }

            arb_set_fmpz(acb_realref(s), fmpzi_realref(fmpqi_numref(q)));
            arb_set_fmpz(acb_imagref(s), fmpzi_imagref(fmpqi_numref(q)));
            acb_div_fmpz(s, s, fmpqi_denref(q), prec + 64);

            if (upper)
            {
                acb_hypgeom_gamma_upper_ctx(r1, ctx, z, regularized, prec);
                acb_hypgeom_gamma_upper(r2, s, z, regularized, prec);
            }
            else
            {
                acb_hypgeom_gamma_lower_ctx(r1, ctx, z, regularized, prec);
                acb_hypgeom_gamma_lower(r2, s, z, regularized, prec);
            }

            /* (the accuracy for exact z: with an inexact z, the ball s of
               the plain function and the exact s of the context go to
               different routes, which may differ by more than a few bits
               where either is close to what the input permits) */
            if (!acb_overlaps(r1, r2)
                || (acb_is_exact(z) && acb_is_finite(r2) && acb_rel_accuracy_bits(r2) > 10
                    && acb_rel_accuracy_bits(r1) < FLINT_MIN(acb_rel_accuracy_bits(r2), prec) - 10))
            {
                flint_printf("FAIL: fmpqi (%s)\n\n", acb_overlaps(r1, r2) ? "accuracy" : "overlap");
                flint_printf("upper = %d, regularized = %d, prec = %wd\n\n", upper, regularized, prec);
                flint_printf("q = "); fmpqi_print(q); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_hypgeom_gamma_ctx_clear(ctx);
        fmpqi_clear(q);
        acb_clear(s); acb_clear(z); acb_clear(r1); acb_clear(r2);
    }

    /* rationals with long parts (the rational series over the
       context's ball, where a non-finite result had cleared the
       rational twice), near the nonpositive integers */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpqi_t q;
        acb_t s, z, r1, r2;
        slong prec, e;

        fmpqi_init(q);
        acb_init(s); acb_init(z); acb_init(r1); acb_init(r2);

        e = 62 + n_randint(state, 140);
        prec = 64 + n_randint(state, 300);
        fmpz_one(fmpqi_denref(q));
        fmpz_mul_2exp(fmpqi_denref(q), fmpqi_denref(q), e);
        fmpz_add_ui(fmpqi_denref(q), fmpqi_denref(q), 1 + n_randint(state, 100));
        fmpz_mul_si(fmpzi_realref(fmpqi_numref(q)), fmpqi_denref(q), -(slong) n_randint(state, 30));
        fmpz_add_si(fmpzi_realref(fmpqi_numref(q)), fmpzi_realref(fmpqi_numref(q)), n_randint(state, 2) ? 1 : -1);
        fmpqi_canonicalise(q);
        acb_one(z);
        acb_mul_2exp_si(z, z, -(slong) n_randint(state, 80));
        if (n_randint(state, 2))
            acb_mul_si(z, z, 3 + n_randint(state, 100), prec);

        acb_hypgeom_gamma_upper_fmpqi(r1, q, z, n_randint(state, 3), prec);
        arb_set_fmpz(acb_realref(s), fmpzi_realref(fmpqi_numref(q)));
        acb_div_fmpz(s, s, fmpqi_denref(q), 2 * prec + e + 200);
        acb_hypgeom_gamma_upper_nointegration(r2, s, z, 0, 2 * prec + e + 200);
        acb_hypgeom_gamma_upper_fmpqi(r1, q, z, 0, prec);

        if (!acb_overlaps(r1, r2))
        {
            flint_printf("FAIL: long rationals near the poles\n\n");
            flint_printf("q = "); fmpqi_print(q); flint_printf("\n\n");
            flint_printf("z = "); acb_printd(z, 20); flint_printf("\n\n");
            flint_printf("r1 = "); acb_printd(r1, 20); flint_printf("\n\n");
            flint_printf("r2 = "); acb_printd(r2, 20); flint_printf("\n\n");
            flint_abort();
        }

        fmpqi_clear(q);
        acb_clear(s); acb_clear(z); acb_clear(r1); acb_clear(r2);
    }

    TEST_FUNCTION_END(state);
}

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

static void
bessel_plain(acb_t res, int kind, const acb_t nu, const acb_t z, slong prec)
{
    switch (kind)
    {
        case 0: acb_hypgeom_bessel_j(res, nu, z, prec); break;
        case 1: acb_hypgeom_bessel_y(res, nu, z, prec); break;
        case 2: acb_hypgeom_bessel_i(res, nu, z, prec); break;
        case 3: acb_hypgeom_bessel_i_scaled(res, nu, z, prec); break;
        case 4: acb_hypgeom_bessel_k(res, nu, z, prec); break;
        default: acb_hypgeom_bessel_k_scaled(res, nu, z, prec); break;
    }
}

static void
bessel_ctx(acb_t res, int kind, acb_hypgeom_bessel_ctx_t ctx, const acb_t z, slong prec)
{
    switch (kind)
    {
        case 0: acb_hypgeom_bessel_j_ctx(res, ctx, z, prec); break;
        case 1: acb_hypgeom_bessel_y_ctx(res, ctx, z, prec); break;
        case 2: acb_hypgeom_bessel_i_ctx(res, ctx, z, prec); break;
        case 3: acb_hypgeom_bessel_i_scaled_ctx(res, ctx, z, prec); break;
        case 4: acb_hypgeom_bessel_k_ctx(res, ctx, z, prec); break;
        default: acb_hypgeom_bessel_k_scaled_ctx(res, ctx, z, prec); break;
    }
}

/* the evaluation with a context against the plain functions: several z
   and kinds for one order, at precisions rising and falling from call
   to call */
TEST_FUNCTION_START(acb_hypgeom_bessel_ctx, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_hypgeom_bessel_ctx_t ctx;
        acb_t nu, z, r1, r2;
        fmpqi_t q;
        slong k, prec;
        int kind, rational = 0;

        acb_init(nu); acb_init(z); acb_init(r1); acb_init(r2);
        fmpqi_init(q);

        switch (n_randint(state, 7))
        {
            case 0:   /* an integer or half-integer */
                acb_set_si(nu, (slong) n_randint(state, 40) - 20);
                acb_mul_2exp_si(nu, nu, -(slong) n_randint(state, 2));
                break;
            case 1:   /* a ball */
                acb_randtest(nu, state, 2 + n_randint(state, 200), 4);
                break;
            case 2:   /* exact, large */
                acb_set_d_d(nu, (double) n_randint(state, 2000) - 1000.0 + 0.25,
                    n_randint(state, 2) ? 0.0 : (double) n_randint(state, 600) - 300.0);
                break;
            case 3:   /* exact, real */
                arb_randtest(acb_realref(nu), state, 2 + n_randint(state, 200), 4);
                arb_get_mid_arb(acb_realref(nu), acb_realref(nu));
                break;
            case 4:
                acb_urandom(nu, state, 200);
                acb_mul_2exp_si(nu, nu, n_randint(state, 6));
                acb_get_mid(nu, nu);
                break;
            default:  /* a rational order (the plain functions with it as a ball) */
                rational = 1;
                fmpz_set_si(fmpzi_realref(fmpqi_numref(q)), (slong) n_randint(state, 60) - 30);
                if (n_randint(state, 4) == 0)
                    fmpz_set_si(fmpzi_imagref(fmpqi_numref(q)), (slong) n_randint(state, 20) - 10);
                fmpz_set_ui(fmpqi_denref(q), 1 + n_randint(state, 12));
                fmpqi_canonicalise(q);
        }

        if (rational)
            acb_hypgeom_bessel_ctx_init_fmpqi(ctx, q);
        else
            acb_hypgeom_bessel_ctx_init(ctx, nu);

        for (k = 0; k < 6; k++)
        {
            prec = 2 + n_randint(state, 500);
            kind = n_randint(state, 6);

            acb_randtest(z, state, 2 + n_randint(state, 200), 4);
            if (rational && n_randint(state, 2))
                arb_zero(acb_imagref(z));
            if (n_randint(state, 2))
                acb_get_mid(z, z);

            if (rational)
            {
                arb_set_fmpz(acb_realref(nu), fmpzi_realref(fmpqi_numref(q)));
                arb_set_fmpz(acb_imagref(nu), fmpzi_imagref(fmpqi_numref(q)));
                acb_div_fmpz(nu, nu, fmpqi_denref(q), 2 * prec + 100);
            }

            bessel_ctx(r1, kind, ctx, z, prec);
            bessel_plain(r2, kind, nu, z, prec);

            if (!acb_overlaps(r1, r2)
                || (acb_is_finite(r2) && acb_rel_accuracy_bits(r2) > 10
                    && acb_rel_accuracy_bits(r1) < FLINT_MIN(acb_rel_accuracy_bits(r2), prec) - 10))
            {
                flint_printf("FAIL: %s\n\n", acb_overlaps(r1, r2) ? "accuracy" : "overlap");
                flint_printf("kind = %d, prec = %wd\n\n", kind, prec);
                flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }

            /* aliasing of the result with z */
            acb_set(r1, z);
            bessel_ctx(r1, kind, ctx, r1, prec);
            if (!acb_overlaps(r1, r2))
            {
                flint_printf("FAIL: aliasing\n\n");
                flint_abort();
            }
        }

        acb_hypgeom_bessel_ctx_clear(ctx);
        acb_clear(nu); acb_clear(z); acb_clear(r1); acb_clear(r2);
        fmpqi_clear(q);
    }

    TEST_FUNCTION_END(state);
}

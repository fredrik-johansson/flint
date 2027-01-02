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
#include "acb_hypgeom/impl.h"

static void
bessel_q(acb_t res, int kind, int scaled, const fmpqi_t q, const acb_t z, slong prec)
{
    if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
        acb_hypgeom_bessel_j_fmpqi(res, q, z, prec);
    else if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
        acb_hypgeom_bessel_y_fmpqi(res, q, z, prec);
    else if (kind == ACB_HYPGEOM_KIND_BESSEL_I)
    {
        if (scaled)
            acb_hypgeom_bessel_i_scaled_fmpqi(res, q, z, prec);
        else
            acb_hypgeom_bessel_i_fmpqi(res, q, z, prec);
    }
    else
    {
        if (scaled)
            acb_hypgeom_bessel_k_scaled_fmpqi(res, q, z, prec);
        else
            acb_hypgeom_bessel_k_fmpqi(res, q, z, prec);
    }
}

/* the bit-burst algorithm for the Bessel functions of a rational order
   (Kummer's parameters with a denominator), with the derivative, at
   modest precision against the functions of that order */
TEST_FUNCTION_START(acb_hypgeom_bessel_bb_q, state)
{
    slong iter, succ = 0;

    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_hypgeom_bessel_ctx_t ctx;
        fmpqi_t q, q1;
        acb_t z, r1, d1, r2, d2, t;
        slong prec, zbits, e;
        int ok, kind, scaled, neg;
        static const ulong dens[] = { 3, 5, 6, 7, 9, 12, 24, 1000 };

        fmpqi_init(q); fmpqi_init(q1);
        acb_init(z); acb_init(r1); acb_init(d1); acb_init(r2); acb_init(d2); acb_init(t);

        prec = 64 + n_randint(state, 800);
        zbits = 2 + n_randint(state, 2 * prec);

        switch (n_randint(state, 4))
        {
            case 0: kind = ACB_HYPGEOM_KIND_BESSEL_J; break;
            case 1: kind = ACB_HYPGEOM_KIND_BESSEL_Y; break;
            case 2: kind = ACB_HYPGEOM_KIND_BESSEL_I; break;
            default: kind = ACB_HYPGEOM_KIND_BESSEL_K; break;
        }
        scaled = (kind == ACB_HYPGEOM_KIND_BESSEL_I || kind == ACB_HYPGEOM_KIND_BESSEL_K)
            && n_randint(state, 2);

        fmpz_set_si(fmpzi_realref(fmpqi_numref(q)), (slong) n_randint(state, 201) - 100);
        if (n_randint(state, 4) == 0)
            fmpz_set_si(fmpzi_imagref(fmpqi_numref(q)), (slong) n_randint(state, 41) - 20);
        fmpz_set_ui(fmpqi_denref(q), dens[n_randint(state, 8)]);
        fmpqi_canonicalise(q);

        e = (slong) n_randint(state, 20) - 4;
        arb_urandom(acb_realref(z), state, zbits);
        arb_urandom(acb_imagref(z), state, zbits);
        mag_zero(arb_radref(acb_realref(z)));
        mag_zero(arb_radref(acb_imagref(z)));
        if (n_randint(state, 2))
            arb_neg(acb_realref(z), acb_realref(z));
        if (n_randint(state, 2))
            arb_neg(acb_imagref(z), acb_imagref(z));
        if (n_randint(state, 3) == 0)
            arb_zero(acb_imagref(z));
        acb_mul_2exp_si(z, z, e);

        /* the order of the context or its negative */
        acb_hypgeom_bessel_ctx_init_fmpqi(ctx, q);
        neg = n_randint(state, 2);
        if (neg)
            fmpzi_neg(fmpqi_numref(q), fmpqi_numref(q));

        ok = _acb_hypgeom_bessel_bb2_ctx(r1, d1, kind, scaled, neg ? ctx->mnu : ctx->nu, z, prec, ctx);

        if (ok)
        {
            succ++;

            bessel_q(r2, kind, scaled, q, z, prec);

            if (!acb_overlaps(r1, r2) || acb_rel_accuracy_bits(r1) < prec - 12)
            {
                flint_printf("FAIL: overlap or accuracy\n\n");
                flint_printf("kind = %d, scaled = %d, prec = %wd\n\n", kind, scaled, prec);
                flint_printf("nu = "); fmpqi_print(q); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }

            /* F' = (nu / z) F - s F_(nu+1), s = -1 for I */
            if (!scaled)
            {
                fmpqi_set(q1, q);
                fmpz_add(fmpzi_realref(fmpqi_numref(q1)), fmpzi_realref(fmpqi_numref(q1)), fmpqi_denref(q1));
                bessel_q(d2, kind, 0, q1, z, prec);
                if (kind == ACB_HYPGEOM_KIND_BESSEL_I)
                    acb_neg(d2, d2);
                arb_set_fmpz(acb_realref(t), fmpzi_realref(fmpqi_numref(q)));
                arb_set_fmpz(acb_imagref(t), fmpzi_imagref(fmpqi_numref(q)));
                acb_div_fmpz(t, t, fmpqi_denref(q), prec + 64);
                acb_div(t, t, z, prec + 64);
                acb_mul(t, t, r2, prec + 64);
                acb_sub(d2, t, d2, prec);

                if (!acb_overlaps(d1, d2))
                {
                    flint_printf("FAIL: derivative\n\n");
                    flint_printf("kind = %d, prec = %wd\n\n", kind, prec);
                    flint_printf("nu = "); fmpqi_print(q); flint_printf("\n\n");
                    flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                    flint_printf("d1 = "); acb_printd(d1, 30); flint_printf("\n\n");
                    flint_printf("d2 = "); acb_printd(d2, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        acb_hypgeom_bessel_ctx_clear(ctx);
        fmpqi_clear(q); fmpqi_clear(q1);
        acb_clear(z); acb_clear(r1); acb_clear(d1); acb_clear(r2); acb_clear(d2); acb_clear(t);
    }

    if (succ == 0)
    {
        flint_printf("FAIL: no successful evaluation\n");
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}

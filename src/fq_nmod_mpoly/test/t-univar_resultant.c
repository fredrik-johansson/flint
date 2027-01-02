/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "gr.h"
#include "gr_poly.h"
#include "fq_nmod_poly.h"
#include "fq_nmod_mpoly.h"

/* the resultant in x_0 of univariate fx and gx against gr_poly_resultant,
   with the conversions to and from fq_nmod_poly */
static void
test_resultant(const fq_nmod_mpoly_t fx, const fq_nmod_mpoly_t gx,
                                        const fq_nmod_mpoly_ctx_t ctx)
{
    fq_nmod_mpoly_univar_t F, G;
    fq_nmod_poly_t f, g;
    fq_nmod_mpoly_t R, T;
    fq_nmod_t r;
    gr_ctx_t K;

    _gr_ctx_init_fq_nmod_from_ref(K, ctx->fqctx);
    fq_nmod_mpoly_univar_init(F, ctx);
    fq_nmod_mpoly_univar_init(G, ctx);
    fq_nmod_poly_init(f, ctx->fqctx);
    fq_nmod_poly_init(g, ctx->fqctx);
    fq_nmod_mpoly_init(R, ctx);
    fq_nmod_mpoly_init(T, ctx);
    fq_nmod_init(r, ctx->fqctx);

    if (!fq_nmod_mpoly_is_fq_nmod_poly(fx, 0, ctx) ||
        !fq_nmod_mpoly_get_fq_nmod_poly(f, fx, 0, ctx) ||
        !fq_nmod_mpoly_get_fq_nmod_poly(g, gx, 0, ctx))
    {
        flint_printf("FAIL: get_fq_nmod_poly\n");
        fflush(stdout);
        flint_abort();
    }
    fq_nmod_mpoly_set_fq_nmod_poly(T, f, 0, ctx);
    if (!fq_nmod_mpoly_equal(T, fx, ctx))
    {
        flint_printf("FAIL: set_fq_nmod_poly\n");
        fflush(stdout);
        flint_abort();
    }

    if (f->length == 0 || g->length == 0)
        fq_nmod_zero(r, ctx->fqctx);
    else
        GR_MUST_SUCCEED(gr_poly_resultant(r, (const gr_poly_struct *) f,
                                        (const gr_poly_struct *) g, K));

    fq_nmod_mpoly_to_univar(F, fx, 0, ctx);
    fq_nmod_mpoly_to_univar(G, gx, 0, ctx);
    fq_nmod_mpoly_univar_resultant(R, F, G, ctx);

    if (!fq_nmod_mpoly_equal_fq_nmod(R, r, ctx))
    {
        flint_printf("FAIL: Check resultant against univariate\n");
        flint_printf("fx: ");
        fq_nmod_mpoly_print_pretty(fx, NULL, ctx);
        flint_printf("\n");
        flint_printf("gx: ");
        fq_nmod_mpoly_print_pretty(gx, NULL, ctx);
        flint_printf("\n");
        flint_printf("R: ");
        fq_nmod_mpoly_print_pretty(R, NULL, ctx);
        flint_printf("\n");
        fflush(stdout);
        flint_abort();
    }

    fq_nmod_clear(r, ctx->fqctx);
    fq_nmod_mpoly_univar_clear(F, ctx);
    fq_nmod_mpoly_univar_clear(G, ctx);
    fq_nmod_poly_clear(f, ctx->fqctx);
    fq_nmod_poly_clear(g, ctx->fqctx);
    fq_nmod_mpoly_clear(R, ctx);
    fq_nmod_mpoly_clear(T, ctx);
    /* (K refers to ctx->fqctx, which it does not own: no gr_ctx_clear) */
}

TEST_FUNCTION_START(fq_nmod_mpoly_univar_resultant, state)
{
    slong i;

    {
        fq_nmod_mpoly_ctx_t ctx;
        fq_nmod_mpoly_t t, s;
        fq_nmod_mpoly_univar_t f;
        const char * vars[] = {"a", "b", "c", "d"};

        fq_nmod_mpoly_ctx_init_deg(ctx, 4, ORD_DEGLEX, 3, 4);
        fq_nmod_mpoly_init(t, ctx);
        fq_nmod_mpoly_init(s, ctx);
        fq_nmod_mpoly_univar_init(f, ctx);

        fq_nmod_mpoly_univar_zero(f, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "a", vars, ctx);
        fq_nmod_mpoly_univar_set_coeff_ui(f, 1, t, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "b", vars, ctx);
        fq_nmod_mpoly_univar_set_coeff_ui(f, 0, t, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "1", vars, ctx);
        fq_nmod_mpoly_univar_discriminant(s, f, ctx);
        if (!fq_nmod_mpoly_equal(s, t, ctx))
        {
            flint_printf("FAIL: check linear discriminant\n");
            fflush(stdout);
            flint_abort();
        }

        fq_nmod_mpoly_univar_zero(f, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "a", vars, ctx);
        fq_nmod_mpoly_univar_set_coeff_ui(f, 2, t, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "b", vars, ctx);
        fq_nmod_mpoly_univar_set_coeff_ui(f, 1, t, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "c", vars, ctx);
        fq_nmod_mpoly_univar_set_coeff_ui(f, 0, t, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "b^2-4*a*c", vars, ctx);
        fq_nmod_mpoly_univar_discriminant(s, f, ctx);
        if (!fq_nmod_mpoly_equal(s, t, ctx))
        {
            flint_printf("FAIL: check quadratic discriminant\n");
            fflush(stdout);
            flint_abort();
        }

        fq_nmod_mpoly_univar_zero(f, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "a", vars, ctx);
        fq_nmod_mpoly_univar_set_coeff_ui(f, 3, t, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "b", vars, ctx);
        fq_nmod_mpoly_univar_set_coeff_ui(f, 2, t, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "c", vars, ctx);
        fq_nmod_mpoly_univar_set_coeff_ui(f, 1, t, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "d", vars, ctx);
        fq_nmod_mpoly_univar_set_coeff_ui(f, 0, t, ctx);
        fq_nmod_mpoly_set_str_pretty(t, "b^2*c^2-4*a*c^3-4*b^3*d-27*a^2*d^2+18*a*b*c*d", vars, ctx);
        fq_nmod_mpoly_univar_discriminant(s, f, ctx);
        if (!fq_nmod_mpoly_equal(s, t, ctx))
        {
            flint_printf("FAIL: check cubic discriminant\n");
            fflush(stdout);
            flint_abort();
        }

        fq_nmod_mpoly_clear(t, ctx);
        fq_nmod_mpoly_clear(s, ctx);
        fq_nmod_mpoly_univar_clear(f, ctx);
        fq_nmod_mpoly_ctx_clear(ctx);
    }

    for (i = 0; i < 3 * flint_test_multiplier(); i++)
    {
        fq_nmod_mpoly_ctx_t ctx;
        fq_nmod_mpoly_t f, g;
        slong j;

        fq_nmod_mpoly_ctx_init_deg(ctx, 1, mpoly_ordering_randtest(state),
                        n_randtest_prime(state, 0), 1 + n_randint(state, 4));
        fq_nmod_mpoly_init(f, ctx);
        fq_nmod_mpoly_init(g, ctx);

        for (j = 0; j < 5; j++)
        {
            fq_nmod_mpoly_randtest_bound(f, state, 12, 20, ctx);
            fq_nmod_mpoly_randtest_bound(g, state, 12, 20, ctx);
            test_resultant(f, g, ctx);
        }

        fq_nmod_mpoly_clear(f, ctx);
        fq_nmod_mpoly_clear(g, ctx);
        fq_nmod_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}

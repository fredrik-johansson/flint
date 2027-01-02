/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "fq_zech.h"
#include "mpoly.h"
#include "fq_zech_mpoly_factor.h"

/* a random polynomial with at most len terms of degree < expbound in each
   variable, built from the generators */
static void
_randpoly(fq_zech_mpoly_t A, flint_rand_t state, slong len, ulong expbound,
                                                const fq_zech_mpoly_ctx_t ctx)
{
    slong i, v, nvars = ctx->minfo->nvars;
    fq_zech_mpoly_t m, g;
    fq_zech_t c;

    fq_zech_mpoly_init(m, ctx);
    fq_zech_mpoly_init(g, ctx);
    fq_zech_init(c, ctx->fqctx);
    fq_zech_mpoly_zero(A, ctx);
    for (i = 0; i < len; i++)
    {
        fq_zech_rand(c, state, ctx->fqctx);
        fq_zech_mpoly_set_fq_zech(m, c, ctx);
        for (v = 0; v < nvars; v++)
        {
            fq_zech_mpoly_gen(g, v, ctx);
            fq_zech_mpoly_pow_ui(g, g, n_randint(state, expbound), ctx);
            fq_zech_mpoly_mul(m, m, g, ctx);
        }
        fq_zech_mpoly_add(A, A, m, ctx);
    }
    fq_zech_clear(c, ctx->fqctx);
    fq_zech_mpoly_clear(g, ctx);
    fq_zech_mpoly_clear(m, ctx);
}

/* the factorization of random products: the product of the factors is A,
   with at least as many factors (counted with multiplicity) as there are
   nonconstant factors in the product, each factor monic */
TEST_FUNCTION_START(fq_zech_mpoly_factor, state)
{
    slong i, j, k;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fq_zech_mpoly_ctx_t ctx;
        fq_zech_mpoly_t a, t, p;
        fq_zech_mpoly_factor_t f;
        slong nvars, nfacs, len, lower, omega;
        ulong expbound, pow;
        ulong primes[] = {2, 3, 5, 7, 101};
        ulong q = primes[n_randint(state, 5)];

        nvars = 1 + n_randint(state, 4);
        fq_zech_mpoly_ctx_init_deg(ctx, nvars, mpoly_ordering_randtest(state),
                                   q, 1 + n_randint(state, q < 100 ? 3 : 1));
        fq_zech_mpoly_init(a, ctx);
        fq_zech_mpoly_init(t, ctx);
        fq_zech_mpoly_init(p, ctx);
        fq_zech_mpoly_factor_init(f, ctx);

        nfacs = 1 + n_randint(state, 4);
        expbound = 2 + 16 / nfacs / nvars;
        lower = 0;
        fq_zech_mpoly_one(a, ctx);
        for (j = 0; j < nfacs; j++)
        {
            len = 1 + n_randint(state, 8);
            _randpoly(t, state, len, expbound, ctx);
            if (fq_zech_mpoly_is_zero(t, ctx))
                fq_zech_mpoly_one(t, ctx);
            pow = 1 + n_randint(state, 2);
            if (!fq_zech_mpoly_is_fq_zech(t, ctx))
                lower += pow;
            fq_zech_mpoly_pow_ui(t, t, pow, ctx);
            fq_zech_mpoly_mul(a, a, t, ctx);
        }

        /* also through the algorithm-specific functions (which run the
           generic core) */
        if (!(i % 4 == 0 ? fq_zech_mpoly_factor(f, a, ctx) :
              i % 4 == 1 ? fq_zech_mpoly_factor_wang(f, a, ctx) :
              i % 4 == 2 ? fq_zech_mpoly_factor_zassenhaus(f, a, ctx) :
                           fq_zech_mpoly_factor_zippel(f, a, ctx)))
        {
            flint_printf("FAIL: no factorization\n");
            fflush(stdout);
            flint_abort();
        }

        fq_zech_mpoly_set_fq_zech(p, f->constant, ctx);
        omega = 0;
        for (k = 0; k < f->num; k++)
        {
            if (fmpz_sgn(f->exp + k) <= 0 ||
                !fq_zech_is_one(f->poly[k].coeffs + 0, ctx->fqctx))
            {
                flint_printf("FAIL: factor %wd not monic or bad exponent\n", k);
                fflush(stdout);
                flint_abort();
            }
            omega += fmpz_get_si(f->exp + k);
            fq_zech_mpoly_pow_ui(t, f->poly + k, fmpz_get_ui(f->exp + k), ctx);
            fq_zech_mpoly_mul(p, p, t, ctx);
        }

        if (!fq_zech_mpoly_equal(p, a, ctx) || omega < lower)
        {
            flint_printf("FAIL: product or factor count, i = %wd\n", i);
            fflush(stdout);
            flint_abort();
        }

        fq_zech_mpoly_factor_clear(f, ctx);
        fq_zech_mpoly_clear(p, ctx);
        fq_zech_mpoly_clear(t, ctx);
        fq_zech_mpoly_clear(a, ctx);
        fq_zech_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}

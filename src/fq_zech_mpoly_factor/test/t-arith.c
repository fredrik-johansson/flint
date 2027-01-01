/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fq_zech.h"
#include "fq_nmod.h"
#include "mpoly.h"
#include "fq_nmod_mpoly.h"
#include "fq_zech_mpoly.h"

/* fq_zech_mpoly has no test module of its own: multiplication, exact
   division, division with remainder, derivatives and evaluation agree with
   fq_nmod_mpoly, in place and not; univariate forms convert back */

static void
_rand_zech(fq_zech_mpoly_t A, flint_rand_t state, slong len, ulong expbound,
                                                const fq_zech_mpoly_ctx_t ctx)
{
    slong j, k, nvars = ctx->minfo->nvars;
    fq_zech_mpoly_t m, t;
    fq_zech_t c;

    fq_zech_mpoly_init(m, ctx);
    fq_zech_mpoly_init(t, ctx);
    fq_zech_init(c, ctx->fqctx);
    fq_zech_mpoly_zero(A, ctx);
    for (j = 0; j < len; j++)
    {
        fq_zech_rand(c, state, ctx->fqctx);
        fq_zech_mpoly_set_fq_zech(m, c, ctx);
        for (k = 0; k < nvars; k++)
        {
            fq_zech_mpoly_gen(t, k, ctx);
            fq_zech_mpoly_pow_ui(t, t, n_randint(state, expbound), ctx);
            fq_zech_mpoly_mul(m, m, t, ctx);
        }
        fq_zech_mpoly_add(A, A, m, ctx);
    }
    fq_zech_clear(c, ctx->fqctx);
    fq_zech_mpoly_clear(m, ctx);
    fq_zech_mpoly_clear(t, ctx);
}

TEST_FUNCTION_START(fq_zech_mpoly_arith, state)
{
    slong i;

    for (i = 0; i < 200 * flint_test_multiplier(); i++)
    {
        fq_zech_mpoly_ctx_t ctx;
        fq_nmod_mpoly_ctx_t nctx;
        fq_zech_mpoly_t a, b, p, q, r, t;
        fq_nmod_mpoly_t A, B, P, Q, R;
        slong nvars;
        ulong expbound;
        ulong primes[] = {2, 3, 5, 7, 101};
        ulong pr = primes[n_randint(state, 5)];
        int which = n_randint(state, 3), ok;

        nvars = 1 + n_randint(state, 4);
        fq_zech_mpoly_ctx_init_deg(ctx, nvars, mpoly_ordering_randtest(state),
                                   pr, 1 + n_randint(state, pr < 100 ? 3 : 1));
        /* shallow: the same monomial data and field */
        *nctx->minfo = *ctx->minfo;
        *nctx->fqctx = *ctx->fqctx->fq_nmod_ctx;

        fq_zech_mpoly_init(a, ctx);
        fq_zech_mpoly_init(b, ctx);
        fq_zech_mpoly_init(p, ctx);
        fq_zech_mpoly_init(q, ctx);
        fq_zech_mpoly_init(r, ctx);
        fq_zech_mpoly_init(t, ctx);
        fq_nmod_mpoly_init(A, nctx);
        fq_nmod_mpoly_init(B, nctx);
        fq_nmod_mpoly_init(P, nctx);
        fq_nmod_mpoly_init(Q, nctx);
        fq_nmod_mpoly_init(R, nctx);

        expbound = n_randint(state, 5) ? 1 + n_randint(state, 6) : 300;
        _rand_zech(a, state, n_randint(state, 25), expbound, ctx);
        _rand_zech(b, state, n_randint(state, 10), expbound, ctx);
        _rand_zech(q, state, 3, 3, ctx);    /* garbage outputs */
        _rand_zech(r, state, 3, 3, ctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(A, nctx, a, ctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(B, nctx, b, ctx);

        /* product */
        fq_nmod_mpoly_mul(P, A, B, nctx);
        if (which == 0)
            fq_zech_mpoly_mul(p, a, b, ctx);
        else if (which == 1)
        {
            fq_zech_mpoly_set(p, a, ctx);
            fq_zech_mpoly_mul_johnson(p, p, b, ctx);
        }
        else
        {
            fq_zech_mpoly_set(p, b, ctx);
            fq_zech_mpoly_mul(p, a, p, ctx);
        }
        fq_zech_mpoly_assert_canonical(p, ctx);
        _fq_zech_mpoly_set_fq_nmod_mpoly(t, ctx, P, nctx);
        if (!fq_zech_mpoly_equal(p, t, ctx))
        {
            flint_printf("FAIL: mul, which = %d\n", which);
            flint_abort();
        }

        if (b->length > 0)
        {
            /* exact division */
            if (which == 0)
                ok = fq_zech_mpoly_divides(q, p, b, ctx);
            else if (which == 1)
                ok = fq_zech_mpoly_divides_monagan_pearce(q, p, b, ctx);
            else
            {
                fq_zech_mpoly_set(q, p, ctx);
                ok = fq_zech_mpoly_divides(q, q, b, ctx);
            }
            fq_zech_mpoly_assert_canonical(q, ctx);
            if (!ok || !fq_zech_mpoly_equal(q, a, ctx))
            {
                flint_printf("FAIL: divides, which = %d\n", which);
                flint_abort();
            }

            /* inexact division */
            fq_zech_mpoly_add(t, p, r, ctx);
            ok = fq_zech_mpoly_divides(q, t, b, ctx);
            _fq_zech_mpoly_get_fq_nmod_mpoly(A, nctx, t, ctx);
            if (ok != fq_nmod_mpoly_divides(Q, A, B, nctx) ||
                (!ok && !fq_zech_mpoly_is_zero(q, ctx)))
            {
                flint_printf("FAIL: inexact divides\n");
                flint_abort();
            }

            /* with remainder */
            fq_nmod_mpoly_divrem(Q, R, A, B, nctx);
            if (which == 0)
                fq_zech_mpoly_divrem(q, r, t, b, ctx);
            else if (which == 1)
            {
                fq_zech_mpoly_set(r, t, ctx);
                fq_zech_mpoly_divrem_monagan_pearce(q, r, r, b, ctx);
            }
            else
            {
                fq_zech_mpoly_set(q, b, ctx);
                fq_zech_mpoly_divrem(q, r, t, q, ctx);
            }
            fq_zech_mpoly_assert_canonical(q, ctx);
            fq_zech_mpoly_assert_canonical(r, ctx);
            _fq_zech_mpoly_set_fq_nmod_mpoly(p, ctx, Q, nctx);
            _fq_zech_mpoly_set_fq_nmod_mpoly(t, ctx, R, nctx);
            if (!fq_zech_mpoly_equal(q, p, ctx) || !fq_zech_mpoly_equal(r, t, ctx))
            {
                flint_printf("FAIL: divrem, which = %d\n", which);
                flint_abort();
            }
        }

        /* derivative and evaluation at one variable */
        {
            slong var = n_randint(state, nvars);
            fq_zech_t z;
            fq_nmod_t Z;

            fq_zech_init(z, ctx->fqctx);
            fq_nmod_init(Z, nctx->fqctx);
            fq_zech_rand(z, state, ctx->fqctx);
            fq_zech_get_fq_nmod(Z, z, ctx->fqctx);
            _fq_zech_mpoly_get_fq_nmod_mpoly(A, nctx, a, ctx);

            fq_nmod_mpoly_derivative(P, A, var, nctx);
            fq_zech_mpoly_set(p, a, ctx);
            if (which == 0)
                fq_zech_mpoly_derivative(p, p, var, ctx);
            else
                fq_zech_mpoly_derivative(p, a, var, ctx);
            fq_zech_mpoly_assert_canonical(p, ctx);
            _fq_zech_mpoly_set_fq_nmod_mpoly(t, ctx, P, nctx);
            if (!fq_zech_mpoly_equal(p, t, ctx))
            {
                flint_printf("FAIL: derivative\n");
                flint_abort();
            }

            fq_nmod_mpoly_evaluate_one_fq_nmod(P, A, var, Z, nctx);
            fq_zech_mpoly_set(p, a, ctx);
            if (which == 0)
                fq_zech_mpoly_evaluate_one_fq_zech(p, p, var, z, ctx);
            else
                fq_zech_mpoly_evaluate_one_fq_zech(p, a, var, z, ctx);
            fq_zech_mpoly_assert_canonical(p, ctx);
            _fq_zech_mpoly_set_fq_nmod_mpoly(t, ctx, P, nctx);
            if (!fq_zech_mpoly_equal(p, t, ctx))
            {
                flint_printf("FAIL: evaluate_one\n");
                flint_abort();
            }

            /* to and from univar */
            {
                fq_zech_mpoly_univar_t U;
                fq_zech_mpoly_univar_init(U, ctx);
                fq_zech_mpoly_to_univar(U, a, var, ctx);
                fq_zech_mpoly_univar_assert_canonical(U, ctx);
                if (which == 0)
                    fq_zech_mpoly_from_univar(p, U, var, ctx);
                else
                    fq_zech_mpoly_from_univar_bits(p, a->bits, U, var, ctx);
                fq_zech_mpoly_assert_canonical(p, ctx);
                if (!fq_zech_mpoly_equal(p, a, ctx))
                {
                    flint_printf("FAIL: univar\n");
                    flint_abort();
                }
                fq_zech_mpoly_univar_clear(U, ctx);
            }

            fq_zech_clear(z, ctx->fqctx);
            fq_nmod_clear(Z, nctx->fqctx);
        }

        fq_zech_mpoly_clear(a, ctx);
        fq_zech_mpoly_clear(b, ctx);
        fq_zech_mpoly_clear(p, ctx);
        fq_zech_mpoly_clear(q, ctx);
        fq_zech_mpoly_clear(r, ctx);
        fq_zech_mpoly_clear(t, ctx);
        fq_nmod_mpoly_clear(A, nctx);
        fq_nmod_mpoly_clear(B, nctx);
        fq_nmod_mpoly_clear(P, nctx);
        fq_nmod_mpoly_clear(Q, nctx);
        fq_nmod_mpoly_clear(R, nctx);
        fq_zech_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}

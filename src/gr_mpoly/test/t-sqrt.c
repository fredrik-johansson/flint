/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr_mpoly.h"

static void
_fail(const char * what, gr_ctx_t cctx, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    flint_printf("FAIL: %s\n", what);
    gr_ctx_println(cctx);
    flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
    fflush(stdout);
    flint_abort();
}

/* status of sqrt(A) into Q, with Q^2 = A checked on success */
static int
_check_sqrt(gr_mpoly_t Q, const gr_mpoly_t A, gr_ctx_t cctx, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t T;
    int status = gr_mpoly_sqrt(Q, A, ctx);

    if (status == GR_SUCCESS)
    {
        gr_mpoly_init(T, ctx);
        gr_mpoly_assert_canonical(Q, ctx);
        if (gr_mpoly_mul(T, Q, Q, ctx) == GR_SUCCESS &&
            gr_mpoly_equal(T, A, ctx) == T_FALSE)
            _fail("Q^2 != A", cctx, A, ctx);
        gr_mpoly_clear(T, ctx);
    }

    return status;
}

TEST_FUNCTION_START(gr_mpoly_sqrt, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx, ctx1;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t f, A, Q, B;
        slong len;
        flint_bitcnt_t ebits;
        int status, exact;

        gr_ctx_init_nmod8(ctx1, n_randprime(state, 8, 1));

        /* exact = 1: fields and Z, where squares of random polynomials must
           have a square root; exact = 2: finite fields whose elements may
           have no implemented square root (GR_UNABLE then) */
        exact = 1;
        switch (n_randint(state, 8))
        {
            case 0:
                gr_ctx_init_fmpz(cctx);
                break;
            case 1:
                gr_ctx_init_fmpq(cctx);
                break;
            case 2:
            case 3:
                gr_ctx_init_random_finite_field(cctx, state);
                exact = 2;
                break;
            case 4:
                gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0));
                GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
                break;
            case 5:
                {
                    fmpz_t p;
                    fmpz_init(p);
                    fmpz_randprime(p, state, 66 + n_randint(state, 100), 0);
                    gr_ctx_init_fmpz_mod(cctx, p);
                    GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
                    fmpz_clear(p);
                }
                break;
            default:
                gr_ctx_init_debug(cctx, ctx1, n_randint(state, 2), n_randint(state, 2) ? 0.0 : 0.001);
                exact = 0;
                break;
        }

        gr_mpoly_ctx_init_rand(ctx, state, cctx, 6);
        gr_mpoly_init(f, ctx);
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(Q, ctx);
        gr_mpoly_init(B, ctx);

        len = 1 + n_randint(state, n_randint(state, 8) == 0 ? 60 : 15);
        ebits = 1 + n_randint(state, n_randint(state, 8) == 0 ? 100 : 6);

        status = gr_mpoly_randtest_bits(f, state, len, ebits, ctx);
        status |= gr_mpoly_mul(A, f, f, ctx);

        if (status == GR_SUCCESS)
        {
            status = _check_sqrt(Q, A, cctx, ctx);
            if ((exact == 1 && status != GR_SUCCESS) ||
                (exact == 2 && status == GR_DOMAIN))
                _fail("square not recognised", cctx, A, ctx);

            /* aliasing */
            status |= gr_mpoly_set(B, A, ctx);
            if (status == GR_SUCCESS)
            {
                status = gr_mpoly_sqrt(B, B, ctx);
                if ((exact == 1 && status != GR_SUCCESS) || (exact == 2 && status == GR_DOMAIN) ||
                    (status == GR_SUCCESS && gr_mpoly_equal(B, Q, ctx) == T_FALSE))
                    _fail("aliasing", cctx, A, ctx);
            }

            /* a perturbed square: a root, if found, must be right */
            status = gr_mpoly_randtest_bits(B, state, 1 + n_randint(state, 3), ebits, ctx);
            status |= gr_mpoly_add(B, A, B, ctx);
            if (status == GR_SUCCESS)
                _check_sqrt(Q, B, cctx, ctx);

            /* times a generator: not a square unless zero */
            if (GR_MPOLY_NVARS(ctx) > 0 && gr_mpoly_is_zero(A, ctx) == T_FALSE)
            {
                status = gr_mpoly_gen(B, n_randint(state, GR_MPOLY_NVARS(ctx)), ctx);
                status |= gr_mpoly_mul(B, A, B, ctx);
                if (status == GR_SUCCESS && gr_mpoly_is_zero(B, ctx) == T_FALSE &&
                    _check_sqrt(Q, B, cctx, ctx) == GR_SUCCESS)
                    _fail("A x_i is a square", cctx, B, ctx);
            }
        }

        /* arbitrary inputs */
        status = gr_mpoly_randtest_bits(B, state, len, ebits, ctx);
        if (status == GR_SUCCESS)
            _check_sqrt(Q, B, cctx, ctx);

        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(Q, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
        gr_ctx_clear(ctx1);
    }

    TEST_FUNCTION_END(state);
}

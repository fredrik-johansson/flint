/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/* gr_mpoly_get/set/is_gr_poly: round trips, rejection of polynomials in
   other variables, exponents of more than one word; gr_mpoly_make_monic */
TEST_FUNCTION_START(gr_mpoly_get_set_is_gr_poly, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C;
        gr_poly_t p, q;
        slong var, nvars, shift;
        int status;

        gr_ctx_init_random(cctx, state);
        nvars = 1 + n_randint(state, 4);
        gr_mpoly_ctx_init(ctx, cctx, nvars, mpoly_ordering_randtest(state));
        var = n_randint(state, nvars);

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(B, ctx);
        gr_mpoly_init(C, ctx);
        gr_poly_init(p, cctx);
        gr_poly_init(q, cctx);

        /* set then get: the polynomial back */
        status = gr_poly_randtest(p, state, n_randint(state, 20), cctx);
        status |= gr_mpoly_set_gr_poly(A, p, var, ctx);
        if (status == GR_SUCCESS)
        {
            if (gr_mpoly_is_canonical(A, ctx) == T_FALSE ||
                gr_mpoly_is_gr_poly(A, var, ctx) != T_TRUE)
            {
                flint_printf("FAIL: set_gr_poly not canonical or not univariate\n");
                flint_abort();
            }
            status = gr_mpoly_get_gr_poly(q, A, var, ctx);
            if (status == GR_SUCCESS && gr_poly_equal(p, q, cctx) == T_FALSE)
            {
                flint_printf("FAIL: get(set(p)) != p\n");
                gr_ctx_println(ctx);
                flint_abort();
            }
        }

        /* with a huge exponent in another variable: not a polynomial in
           x_var; times a huge power of x_var: the exponents of more than
           one word */
        if (nvars >= 2 && A->length > 0)
        {
            fmpz_t e;
            ulong * ex = flint_calloc(nvars, sizeof(ulong));
            fmpz_init(e);
            fmpz_one(e);
            fmpz_mul_2exp(e, e, 70 + n_randint(state, 40));

            if (gr_mpoly_gen(B, (var + 1) % nvars, ctx) == GR_SUCCESS &&
                gr_mpoly_pow_fmpz(B, B, e, ctx) == GR_SUCCESS &&
                gr_mpoly_mul(C, A, B, ctx) == GR_SUCCESS && C->length > 0 &&
                (gr_mpoly_is_gr_poly(C, var, ctx) != T_FALSE ||
                 gr_mpoly_get_gr_poly(q, C, var, ctx) != GR_DOMAIN))
            {
                flint_printf("FAIL: not univariate\n");
                flint_abort();
            }

            /* x_var^shift A, the shift small enough for gr_poly */
            shift = n_randint(state, 30);
            fmpz_set_ui(e, shift);
            if (gr_mpoly_gen(B, var, ctx) == GR_SUCCESS &&
                gr_mpoly_pow_fmpz(B, B, e, ctx) == GR_SUCCESS &&
                gr_mpoly_mul(C, A, B, ctx) == GR_SUCCESS)
            {
                /* repacked into more than one word */
                flint_bitcnt_t bits = 2 * FLINT_BITS;
                gr_mpoly_fit_length_fit_bits(C, C->length, bits, ctx);
                if (gr_mpoly_get_gr_poly(q, C, var, ctx) == GR_SUCCESS)
                {
                    gr_poly_t r;
                    gr_poly_init(r, cctx);
                    GR_MUST_SUCCEED(gr_poly_shift_left(r, p, shift, cctx));
                    if (gr_poly_equal(r, q, cctx) == T_FALSE)
                    {
                        flint_printf("FAIL: get_gr_poly with shift %wd\n", shift);
                        flint_abort();
                    }
                    gr_poly_clear(r, cctx);
                }
            }

            fmpz_clear(e);
            flint_free(ex);
        }

        /* make_monic over fields: lc 1 and lc(A) times it is A */
        if (gr_ctx_is_field(cctx) == T_TRUE && A->length > 0)
        {
            if (gr_mpoly_make_monic(B, A, ctx) == GR_SUCCESS)
            {
                if (gr_is_one(B->coeffs, cctx) == T_FALSE)
                {
                    flint_printf("FAIL: make_monic\n");
                    flint_abort();
                }
                if (gr_mpoly_mul_scalar(C, B, A->coeffs, ctx) == GR_SUCCESS &&
                    gr_mpoly_equal(C, A, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: lc(A) make_monic(A) != A\n");
                    flint_abort();
                }
            }
        }
        GR_IGNORE(gr_mpoly_zero(C, ctx));
        if (gr_mpoly_make_monic(B, C, ctx) != GR_DOMAIN)
        {
            flint_printf("FAIL: make_monic of 0\n");
            flint_abort();
        }

        gr_poly_clear(p, cctx);
        gr_poly_clear(q, cctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(C, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

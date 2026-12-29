/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz_vec.h"
#include "gr_mpoly.h"

static int
_vec_fits(const fmpz * e, slong n, int sgn)
{
    slong j;
    for (j = 0; j < n; j++)
        if (sgn ? !fmpz_fits_si(e + j) : !fmpz_abs_fits_ui(e + j))
            return 0;
    return 1;
}

/* The terms of A sum to A; their exponents, read in each form, agree;
   setting a term's exponents to what they are changes nothing, and
   setting them to larger ones repacks A. */
TEST_FUNCTION_START(gr_mpoly_get_term, state)
{
    slong iter, tested = 0;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, M, T;
        fmpz * e;
        fmpz ** ep;
        ulong * eu;
        slong * es;
        slong i, j, nvars;
        flint_bitcnt_t ebits;
        int status = GR_SUCCESS, one_is_zero;

        gr_ctx_init_random(cctx, state);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, 5);
        nvars = GR_MPOLY_NVARS(ctx);

        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx);
        gr_mpoly_init(M, ctx); gr_mpoly_init(T, ctx);
        e = _fmpz_vec_init(nvars);
        ep = flint_malloc((nvars + 1) * sizeof(fmpz *));
        eu = flint_malloc((nvars + 1) * sizeof(ulong));
        es = flint_malloc((nvars + 1) * sizeof(slong));
        for (j = 0; j < nvars; j++)
            ep[j] = e + j;

        ebits = n_randint(state, 4) ? 1 + n_randint(state, 20) : 1 + n_randint(state, 200);
        status |= gr_mpoly_randtest_bits(A, state, n_randint(state, 12), ebits, ctx);
        status |= gr_mpoly_zero(B, ctx);
        status |= gr_mpoly_one(T, ctx);
        one_is_zero = (T->length == 0);

        for (i = 0; i < A->length && status == GR_SUCCESS; i++)
        {
            int fits_ui = gr_mpoly_term_exp_fits_ui(A, i, ctx);
            int fits_si = gr_mpoly_term_exp_fits_si(A, i, ctx);

            gr_mpoly_get_term_exp_fmpz(ep, A, i, ctx);

            if (fits_ui != _vec_fits(e, nvars, 0) || fits_si != _vec_fits(e, nvars, 1))
            {
                flint_printf("FAIL: term_exp_fits\n");
                flint_abort();
            }

            if (fits_ui)
            {
                gr_mpoly_get_term_exp_ui(eu, A, i, ctx);
                for (j = 0; j < nvars; j++)
                    if (!fmpz_equal_ui(e + j, eu[j]) || gr_mpoly_get_term_var_exp_ui(A, i, j, ctx) != eu[j])
                    {
                        flint_printf("FAIL: get_term_exp_ui\n");
                        flint_abort();
                    }
            }

            if (fits_si)
            {
                gr_mpoly_get_term_exp_si(es, A, i, ctx);
                for (j = 0; j < nvars; j++)
                    if (!fmpz_equal_si(e + j, es[j]) || gr_mpoly_get_term_var_exp_si(A, i, j, ctx) != es[j])
                    {
                        flint_printf("FAIL: get_term_exp_si\n");
                        flint_abort();
                    }
            }

            /* the term, and its monomial */
            status |= gr_mpoly_get_term(M, A, i, ctx);
            gr_mpoly_assert_canonical(M, ctx);
            status |= gr_mpoly_add(B, B, M, ctx);
            status |= gr_mpoly_get_term_monomial(T, A, i, ctx);
            gr_mpoly_assert_canonical(T, ctx);
            /* (where one is provably zero, the monomial is zero) */
            if (status == GR_SUCCESS && !one_is_zero && (T->length != 1 ||
                gr_is_one(T->coeffs, cctx) == T_FALSE ||
                !mpoly_monomial_equal(T->exps, M->exps, mpoly_words_per_exp(M->bits, GR_MPOLY_MCTX(ctx)))))
            {
                flint_printf("FAIL: get_term_monomial\n");
                gr_ctx_println(ctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("M = "); gr_mpoly_print_pretty(M, ctx); flint_printf("\n");
                flint_printf("T = "); gr_mpoly_print_pretty(T, ctx); flint_printf("\n");
                flint_abort();
            }

            /* setting the exponents they have */
            status |= gr_mpoly_set(T, A, ctx);
            gr_mpoly_set_term_exp_fmpz(T, i, ep, ctx);
            if (gr_mpoly_equal(T, A, ctx) == T_FALSE)
            {
                flint_printf("FAIL: set_term_exp_fmpz\n");
                flint_abort();
            }
            if (fits_ui)
            {
                gr_mpoly_set_term_exp_ui(T, i, eu, ctx);
                if (gr_mpoly_equal(T, A, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: set_term_exp_ui\n");
                    flint_abort();
                }
            }

            /* larger exponents repack; reading them back */
            for (j = 0; j < nvars; j++)
                fmpz_mul_2exp(e + j, e + j, n_randint(state, 100));
            gr_mpoly_set_term_exp_fmpz(T, i, ep, ctx);
            {
                fmpz * f = _fmpz_vec_init(nvars);
                fmpz ** fp = flint_malloc((nvars + 1) * sizeof(fmpz *));
                for (j = 0; j < nvars; j++)
                    fp[j] = f + j;
                gr_mpoly_get_term_exp_fmpz(fp, T, i, ctx);
                if (!_fmpz_vec_equal(e, f, nvars))
                {
                    flint_printf("FAIL: set_term_exp_fmpz with repacking\n");
                    flint_abort();
                }
                flint_free(fp);
                _fmpz_vec_clear(f, nvars);
            }

            /* in place */
            status |= gr_mpoly_set(T, A, ctx);
            status |= gr_mpoly_get_term(T, T, i, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(T, M, ctx) == T_FALSE)
            {
                flint_printf("FAIL: get_term aliasing\n");
                flint_abort();
            }
        }

        if (status == GR_SUCCESS && gr_mpoly_equal(A, B, ctx) == T_FALSE)
        {
            flint_printf("FAIL: the terms do not sum to A\n");
            gr_ctx_println(ctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
            flint_abort();
        }

        tested += (status == GR_SUCCESS && A->length > 1);

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(M, ctx); gr_mpoly_clear(T, ctx);
        _fmpz_vec_clear(e, nvars);
        flint_free(ep); flint_free(eu); flint_free(es);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    if (tested < 30 * flint_test_multiplier())
    {
        flint_printf("FAIL: only %wd nontrivial cases\n", tested);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}

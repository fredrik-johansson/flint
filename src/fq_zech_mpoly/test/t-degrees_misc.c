/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "helpers.h"

/* degrees and total degrees against fq_nmod_mpoly, the leading coefficient,
   exponent fits, allocation (init2, init3, fit_length, fit_bits), swaps,
   the canonical-form check, printing, and changing the field degree */
TEST_FUNCTION_START(fq_zech_mpoly_degrees_misc, state)
{
    slong i, j;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fq_zech_mpoly_ctx_t ctx;
        fq_nmod_mpoly_ctx_t nctx;
        fq_zech_mpoly_t a, b, c;
        fq_nmod_mpoly_t A;
        fq_zech_mpoly_univar_t U, V;
        slong nvars, *d1, *d2;
        fmpz * f1, * f2, ** p1, ** p2;
        fmpz_t t1, t2;
        FILE * file;

        _zech_ctx_rand(ctx, state, 4);
        _zech_nctx(nctx, ctx);
        nvars = fq_zech_mpoly_ctx_nvars(ctx);
        ZECH_CHECK(nvars == ctx->minfo->nvars && fq_zech_mpoly_ctx_ord(ctx) == ctx->minfo->ord, "ctx");

        fq_zech_mpoly_init2(a, n_randint(state, 10), ctx);
        fq_zech_mpoly_init3(b, n_randint(state, 10), mpoly_fix_bits(8 + n_randint(state, 100), ctx->minfo), ctx);
        fq_zech_mpoly_init(c, ctx);
        fq_nmod_mpoly_init(A, nctx);
        d1 = flint_malloc(2 * nvars * sizeof(slong));
        d2 = d1 + nvars;
        f1 = _fmpz_vec_init(2 * nvars);
        f2 = f1 + nvars;
        p1 = flint_malloc(2 * nvars * sizeof(fmpz *));
        p2 = p1 + nvars;
        for (j = 0; j < nvars; j++)
        {
            p1[j] = f1 + j;
            p2[j] = f2 + j;
        }
        fmpz_init(t1);
        fmpz_init(t2);

        _zech_rand(a, state, n_randint(state, 30), _zech_expbound(state), ctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(A, nctx, a, ctx);
        ZECH_CHECK(fq_zech_mpoly_is_canonical(a, ctx), "is_canonical");

        /* degrees */
        ZECH_CHECK(fq_zech_mpoly_degrees_fit_si(a, ctx) == fq_nmod_mpoly_degrees_fit_si(A, nctx), "degrees_fit_si");
        fq_zech_mpoly_degrees_si(d1, a, ctx);
        fq_nmod_mpoly_degrees_si(d2, A, nctx);
        fq_zech_mpoly_degrees_fmpz(p1, a, ctx);
        fq_nmod_mpoly_degrees_fmpz(p2, A, nctx);
        for (j = 0; j < nvars; j++)
        {
            ZECH_CHECK(d1[j] == d2[j] && fmpz_equal(f1 + j, f2 + j), "degrees");
            fq_zech_mpoly_degree_fmpz(t1, a, j, ctx);
            ZECH_CHECK(fmpz_equal(t1, f2 + j) &&
                       fq_zech_mpoly_degree_si(a, j, ctx) == d2[j], "degree");
        }
        fq_zech_mpoly_total_degree_fmpz(t1, a, ctx);
        fq_nmod_mpoly_total_degree_fmpz(t2, A, nctx);
        ZECH_CHECK(fmpz_equal(t1, t2), "total_degree_fmpz");
        ZECH_CHECK(fq_zech_mpoly_total_degree_fits_si(a, ctx) == fmpz_fits_si(t2), "total_degree_fits_si");
        if (fmpz_fits_si(t2))
            ZECH_CHECK(fq_zech_mpoly_total_degree_si(a, ctx) == fmpz_get_si(t2), "total_degree_si");

        /* leading coefficient and exponent fits */
        if (a->length > 0)
        {
            ZECH_CHECK(fq_zech_equal(fq_zech_mpoly_leadcoeff(a, ctx), a->coeffs + 0, ctx->fqctx), "leadcoeff");
            for (j = 0; j < a->length; j++)
            {
                fmpz * e = _fmpz_vec_init(nvars);
                slong k;
                int si = 1, ui = 1;
                mpoly_get_monomial_ffmpz(e, a->exps + j * mpoly_words_per_exp(a->bits, ctx->minfo), a->bits, ctx->minfo);
                for (k = 0; k < nvars; k++)
                {
                    si &= fmpz_fits_si(e + k);
                    ui &= fmpz_abs_fits_ui(e + k);
                }
                ZECH_CHECK(fq_zech_mpoly_term_exp_fits_si(a, j, ctx) == si, "term_exp_fits_si");
                ZECH_CHECK(fq_zech_mpoly_term_exp_fits_ui(a, j, ctx) == ui, "term_exp_fits_ui");
                _fmpz_vec_clear(e, nvars);
            }
        }

        /* allocation keeps the value */
        fq_zech_mpoly_set(b, a, ctx);
        fq_zech_mpoly_fit_length(b, b->length + n_randint(state, 20), ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx), "fit_length");
        fq_zech_mpoly_fit_bits(b, mpoly_fix_bits(a->bits + n_randint(state, 100), ctx->minfo), ctx);
        fq_zech_mpoly_assert_canonical(b, ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx), "fit_bits");

        /* swaps: b = c, then b and a exchange values */
        _zech_rand(c, state, 5, 5, ctx);
        fq_zech_mpoly_set(b, c, ctx);
        fq_zech_mpoly_swap(b, a, ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(a, c, ctx), "swap");
        fq_zech_mpoly_swap(b, a, ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(b, c, ctx), "swap back");

        fq_zech_mpoly_univar_init(U, ctx);
        fq_zech_mpoly_univar_init(V, ctx);
        fq_zech_mpoly_to_univar(U, a, 0, ctx);
        fq_zech_mpoly_univar_fit_length(V, n_randint(state, 5), ctx);
        fq_zech_mpoly_univar_swap(U, V, ctx);
        fq_zech_mpoly_univar_assert_canonical(V, ctx);
        fq_zech_mpoly_from_univar(b, V, 0, ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx), "univar_swap");

        /* printing, to a temporary file */
        file = tmpfile();
        if (file != NULL)
        {
            ZECH_CHECK(fq_zech_mpoly_fprint_pretty(file, a, NULL, ctx) >= 0, "fprint_pretty");
            fclose(file);
        }

        fq_zech_mpoly_univar_clear(U, ctx);
        fq_zech_mpoly_univar_clear(V, ctx);
        fq_zech_mpoly_clear(a, ctx);
        fq_zech_mpoly_clear(b, ctx);
        fq_zech_mpoly_clear(c, ctx);
        fq_nmod_mpoly_clear(A, nctx);
        flint_free(d1);
        flint_free(p1);
        _fmpz_vec_clear(f1, 2 * nvars);
        fmpz_clear(t1);
        fmpz_clear(t2);

        /* a new field degree over the same prime */
        if (n_randint(state, 10) == 0 && fq_zech_ctx_prime(ctx->fqctx) < 100)
        {
            fq_zech_mpoly_ctx_change_modulus(ctx, 1 + n_randint(state, 2));
            fq_zech_mpoly_init(a, ctx);
            _zech_rand(a, state, 10, 5, ctx);
            fq_zech_mpoly_init(b, ctx);
            fq_zech_mpoly_mul(b, a, a, ctx);
            fq_zech_mpoly_assert_canonical(b, ctx);
            fq_zech_mpoly_clear(a, ctx);
            fq_zech_mpoly_clear(b, ctx);
        }

        fq_zech_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}

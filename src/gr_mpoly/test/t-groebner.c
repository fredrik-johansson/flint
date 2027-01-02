/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/
#include "test_helpers.h"
#include "fmpq_poly.h"
#include "gr_vec.h"
#include "gr_mpoly.h"

/* random polynomials with small coefficients */
static void
_randvec(gr_mpoly_vec_t F, flint_rand_t state, slong len, slong plen,
                                        ulong exp_bound, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, k, n = GR_MPOLY_NVARS(ctx);
    ulong * e = flint_malloc(sizeof(ulong) * FLINT_MAX(n, 1));
    gr_ptr c;

    GR_TMP_INIT(c, cctx);
    gr_mpoly_vec_set_length(F, len, ctx);
    for (i = 0; i < len; i++)
    {
        gr_mpoly_struct * f = F->entries + i;
        GR_MUST_SUCCEED(gr_mpoly_zero(f, ctx));
        while (f->length == 0)
        {
            for (j = 0; j < plen; j++)
            {
                for (k = 0; k < n; k++)
                    e[k] = n_randint(state, exp_bound + 1);
                GR_MUST_SUCCEED(gr_randtest_small(c, state, cctx));
                GR_MUST_SUCCEED(gr_mpoly_push_term_scalar_ui(f, c, e, ctx));
            }
            gr_mpoly_sort_terms(f, ctx);
            GR_MUST_SUCCEED(gr_mpoly_combine_like_terms(f, ctx));
        }
    }
    GR_TMP_CLEAR(c, cctx);
    flint_free(e);
}

/* whether every entry of A is an entry of B and conversely */
static int
_same_set(const gr_mpoly_vec_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx)
{
    slong i, j;

    if (A->length != B->length)
        return 0;

    for (i = 0; i < A->length; i++)
    {
        for (j = 0; j < B->length; j++)
            if (gr_mpoly_equal(A->entries + i, B->entries + j, ctx) == T_TRUE)
                break;
        if (j == B->length)
            return 0;
    }

    return 1;
}

TEST_FUNCTION_START(gr_mpoly_groebner, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_vec_t F, F2, G, H, G2, H2;
        slong nvars, len, plen, i;
        ulong bound;
        int which, ff, status;

        which = n_randint(state, 7);
        switch (which)
        {
            case 0: gr_ctx_init_fmpz(cctx); break;
            case 1: gr_ctx_init_fmpq(cctx); break;
            case 2: GR_MUST_SUCCEED(gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0))); break;
            case 3: { fmpz_t p; fmpz_init(p); fmpz_randprime(p, state, 80, 0); gr_ctx_init_fmpz_mod(cctx, p); fmpz_clear(p); GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE)); break; }
            case 4: gr_ctx_init_fq_nmod(cctx, n_randprime(state, 4, 0), 1 + n_randint(state, 3), "a"); break;
            case 5: gr_ctx_init_fmpz_poly(cctx); break;
            default:
            {
                fmpq_poly_t m;
                fmpq_poly_init(m);
                fmpq_poly_set_str(m, "3  -2 0 1");
                gr_ctx_init_nf(cctx, m);
                fmpq_poly_clear(m);
            }
        }

        /* the fraction-free algorithm over the domains that are not
           fields, either one over Q */
        ff = (gr_ctx_is_field(cctx) != T_TRUE) || (which == 1 && n_randint(state, 2));

        nvars = 1 + n_randint(state, 4);
        if (nvars == 1 && n_randint(state, 2))
            nvars = 2;
        gr_mpoly_ctx_init(ctx, cctx, nvars, mpoly_ordering_randtest(state));

        gr_mpoly_vec_init(F, 0, ctx);
        gr_mpoly_vec_init(F2, 0, ctx);
        gr_mpoly_vec_init(G, 0, ctx);
        gr_mpoly_vec_init(H, 0, ctx);
        gr_mpoly_vec_init(G2, 0, ctx);
        gr_mpoly_vec_init(H2, 0, ctx);

        len = 2 + n_randint(state, (nvars >= 3) ? 2 : 3);
        plen = 1 + n_randint(state, (nvars >= 3) ? 3 : 4);
        bound = 1 + n_randint(state, (nvars >= 3) ? 2 : 3);
        if (which == 5 || which == 6)
        {
            len = FLINT_MIN(len, 3);
            plen = FLINT_MIN(plen, 3);
            bound = FLINT_MIN(bound, 2);
        }
        _randvec(F, state, len, plen, bound, ctx);

        /* often in a proper ideal: the generators times a common factor, or
           binomials */
        if (n_randint(state, 3) == 0)
        {
            gr_mpoly_vec_t C;
            gr_mpoly_vec_init(C, 0, ctx);
            _randvec(C, state, 1, 2, 1, ctx);
            for (i = 0; i < F->length; i++)
                GR_MUST_SUCCEED(gr_mpoly_mul(F->entries + i, F->entries + i, C->entries, ctx));
            gr_mpoly_vec_clear(C, ctx);
        }
        else if (n_randint(state, 2) == 0)
        {
            _randvec(F, state, len + 1, 2, bound + 1, ctx);
        }

        /* limits on the number of polynomials, their lengths and the
           sizes of their coefficients (a few inputs, over Z[t] above all,
           would otherwise take most of the time of the test) */
        status = ff ? gr_mpoly_buchberger_naive_fraction_free_with_limits(G, F, (which == 5) ? 8 : 30, 100, 512, ctx)
                    : gr_mpoly_buchberger_naive_with_limits(G, F, 30, 100, 512, ctx);

        if (status == GR_UNABLE)
            goto cleanup;

        if (status != GR_SUCCESS)
        {
            flint_printf("FAIL: status %d, ring %d\n", status, which);
            flint_abort();
        }

        if (gr_mpoly_vec_is_groebner(G, F, ctx) == T_FALSE)
        {
            flint_printf("FAIL: not a Groebner basis, ring %d\n", which);
            gr_ctx_println(ctx);
            flint_abort();
        }

        /* the reduced basis, independent of the order of the generators
           and of the algorithm */
        GR_MUST_SUCCEED(gr_mpoly_vec_autoreduction_groebner(H, G, ctx));
        if (gr_mpoly_vec_is_autoreduced(H, ctx) == T_FALSE ||
            gr_mpoly_vec_is_groebner(H, F, ctx) == T_FALSE)
        {
            flint_printf("FAIL: autoreduction_groebner, ring %d\n", which);
            flint_abort();
        }

        GR_MUST_SUCCEED(gr_mpoly_vec_set(F2, F, ctx));
        for (i = F2->length - 1; i > 0; i--)
            gr_mpoly_swap(F2->entries + i, F2->entries + n_randint(state, i + 1), ctx);

        if (gr_ctx_is_field(cctx) == T_TRUE && n_randint(state, 2))
            status = gr_mpoly_buchberger_naive(G2, F2, ctx);
        else
            status = gr_mpoly_buchberger_naive_fraction_free(G2, F2, ctx);
        GR_MUST_SUCCEED(status);

        /* the general autoreduction of a Groebner basis is the reduced one */
        GR_MUST_SUCCEED(gr_mpoly_vec_autoreduction(H2, G2, ctx));
        if (!_same_set(H, H2, ctx))
        {
            flint_printf("FAIL: reduced bases differ, ring %d\n", which);
            gr_ctx_println(ctx);
            flint_abort();
        }

        /* the spoly of two basis elements reduces to zero */
        if (G->length >= 2)
        {
            gr_mpoly_t s;
            gr_mpoly_init(s, ctx);
            GR_MUST_SUCCEED(gr_mpoly_spoly(s, G->entries + 0, G->entries + 1, ctx));
            if (gr_ctx_is_field(cctx) == T_TRUE)
                GR_MUST_SUCCEED(gr_mpoly_reduction_monic_part(s, s, G, ctx));
            else
                GR_MUST_SUCCEED(gr_mpoly_reduction_primitive_part(s, s, G, ctx));
            if (s->length != 0)
            {
                flint_printf("FAIL: spoly, ring %d\n", which);
                flint_abort();
            }
            gr_mpoly_clear(s, ctx);
        }

        /* the length limit: either the basis or GR_UNABLE */
        status = gr_mpoly_buchberger_naive_fraction_free_with_limits(G2, F, WORD_MAX, 2, WORD_MAX, ctx);
        if (status == GR_SUCCESS && gr_mpoly_vec_is_groebner(G2, F, ctx) == T_FALSE)
        {
            flint_printf("FAIL: length limit, ring %d\n", which);
            flint_abort();
        }
        for (i = 0; i < G2->length && G2->length >= 2 && status == GR_SUCCESS; i++)
        {
            if (G2->entries[i].length > 2)
            {
                flint_printf("FAIL: length limit not applied\n");
                flint_abort();
            }
        }

        /* the height limit (gr_height_bits of the coefficients) */
        status = gr_mpoly_buchberger_naive_fraction_free_with_limits(G2, F, WORD_MAX, WORD_MAX, 3, ctx);
        for (i = 0; i < G2->length && G2->length >= 2 && status == GR_SUCCESS; i++)
        {
            slong b;
            if (_gr_vec_height_bits(&b, G2->entries[i].coeffs, G2->entries[i].length, cctx) == GR_SUCCESS && b > 3)
            {
                flint_printf("FAIL: height limit not applied, ring %d\n", which);
                flint_abort();
            }
        }

        /* the fraction-free S-polynomial is a multiple of the monic one */
        if (F->length >= 2 && gr_ctx_is_field(cctx) == T_TRUE)
        {
            gr_mpoly_t s1, s2, t1, t2;
            gr_mpoly_init(s1, ctx); gr_mpoly_init(s2, ctx);
            gr_mpoly_init(t1, ctx); gr_mpoly_init(t2, ctx);
            if (gr_mpoly_spoly(s1, F->entries + 0, F->entries + 1, ctx) == GR_SUCCESS &&
                gr_mpoly_spoly_fraction_free(s2, F->entries + 0, F->entries + 1, ctx) == GR_SUCCESS)
            {
                int ok = (s1->length == s2->length);
                if (ok && s1->length > 0)
                {
                    GR_MUST_SUCCEED(gr_mpoly_mul_scalar(t1, s1, s2->coeffs, ctx));
                    GR_MUST_SUCCEED(gr_mpoly_mul_scalar(t2, s2, s1->coeffs, ctx));
                    ok = (gr_mpoly_equal(t1, t2, ctx) == T_TRUE);
                }
                if (!ok)
                {
                    flint_printf("FAIL: spoly_fraction_free, ring %d\n", which);
                    flint_abort();
                }
            }
            gr_mpoly_clear(s1, ctx); gr_mpoly_clear(s2, ctx);
            gr_mpoly_clear(t1, ctx); gr_mpoly_clear(t2, ctx);
        }

        /* the ideal length limit: on failure, G2 still generates the ideal
           of F (each F_i reduces to zero modulo a Groebner basis of G2) */
        status = gr_mpoly_buchberger_naive_fraction_free_with_limits(G2, F, 1 + n_randint(state, 3), WORD_MAX, WORD_MAX, ctx);
        if (status == GR_UNABLE &&
            gr_mpoly_buchberger_naive_fraction_free_with_limits(H2, G2, 40, WORD_MAX, WORD_MAX, ctx) == GR_SUCCESS)
        {
            for (i = 0; i < F->length; i++)
            {
                gr_mpoly_t s;
                gr_mpoly_init(s, ctx);
                if (gr_ctx_is_field(cctx) == T_TRUE)
                    GR_MUST_SUCCEED(gr_mpoly_reduction_monic_part(s, F->entries + i, H2, ctx));
                else
                    GR_MUST_SUCCEED(gr_mpoly_reduction_primitive_part(s, F->entries + i, H2, ctx));
                if (s->length != 0)
                {
                    flint_printf("FAIL: the basis after a limit does not generate the ideal, ring %d\n", which);
                    flint_abort();
                }
                gr_mpoly_clear(s, ctx);
            }
        }

cleanup:
        gr_mpoly_vec_clear(F, ctx);
        gr_mpoly_vec_clear(F2, ctx);
        gr_mpoly_vec_clear(G, ctx);
        gr_mpoly_vec_clear(H, ctx);
        gr_mpoly_vec_clear(G2, ctx);
        gr_mpoly_vec_clear(H2, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Paths of the generic gcd that random small inputs do not reach (their
    thresholds are above the sizes of gr_mpoly_gcd's test): Zippel2 (called
    directly and through small extensions), the extensions of tiny fields,
    and Brown's algorithm with threads on inputs of over 1024 terms.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "thread_support.h"
#include "gr_mpoly.h"

/* G = gcd(A, B) with the cofactors, C dividing G (planted) */
static void
_gcd_paths_check(const char * what, const gr_mpoly_t G, const gr_mpoly_t Abar,
        const gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t T, R;
    int ok;

    gr_mpoly_init(T, ctx);
    gr_mpoly_init(R, ctx);

    ok = gr_mpoly_mul(T, G, Abar, ctx) == GR_SUCCESS && gr_mpoly_equal(T, A, ctx) == T_TRUE;
    ok = ok && gr_mpoly_mul(T, G, Bbar, ctx) == GR_SUCCESS && gr_mpoly_equal(T, B, ctx) == T_TRUE;
    ok = ok && gr_mpoly_divides(T, G, C, ctx) == GR_SUCCESS;
    /* the same as the default gcd (the gcd, not a divisor of it) */
    ok = ok && gr_mpoly_gcd(R, A, B, ctx) == GR_SUCCESS && gr_mpoly_equal(R, G, ctx) == T_TRUE;

    if (!ok)
    {
        flint_printf("FAIL: %s\n", what);
        gr_ctx_println(GR_MPOLY_CCTX(ctx));
        flint_printf("A = "); GR_IGNORE(gr_mpoly_print_pretty(A, ctx)); flint_printf("\n");
        flint_printf("B = "); GR_IGNORE(gr_mpoly_print_pretty(B, ctx)); flint_printf("\n");
        flint_printf("G = "); GR_IGNORE(gr_mpoly_print_pretty(G, ctx)); flint_printf("\n");
        flint_abort();
    }

    gr_mpoly_clear(T, ctx);
    gr_mpoly_clear(R, ctx);
}

TEST_FUNCTION_START(gr_mpoly_gcd_paths, state)
{
    slong iter, z2_ok = 0, z2_tried = 0, ext_ok = 0, ext_tried = 0, sep_ok = 0, sep_tried = 0;

    /* Zippel2 over prime fields with enough points, sparse inputs in 3 to
       5 variables */
    for (iter = 0; iter < 20 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, P, Q, G, Abar, Bbar;
        int status = GR_SUCCESS;

        gr_ctx_init_nmod(cctx, n_randprime(state, 10 + n_randint(state, 3), 1));
        gr_mpoly_ctx_init(ctx, cctx, 3 + n_randint(state, 3), (ordering_t) n_randint(state, 3));
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(C, ctx);
        gr_mpoly_init(P, ctx); gr_mpoly_init(Q, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx);

        status |= gr_mpoly_randtest_bound(C, state, 2 + n_randint(state, 20), 4 + n_randint(state, 12), ctx);
        status |= gr_mpoly_randtest_bound(P, state, 2 + n_randint(state, 20), 4 + n_randint(state, 12), ctx);
        status |= gr_mpoly_randtest_bound(Q, state, 2 + n_randint(state, 20), 4 + n_randint(state, 12), ctx);
        status |= gr_mpoly_mul(A, P, C, ctx);
        status |= gr_mpoly_mul(B, Q, C, ctx);

        if (status == GR_SUCCESS && A->length > 0 && B->length > 0)
        {
            z2_tried++;
            status = _gr_mpoly_gcd_zippel2(G, Abar, Bbar, A, B, ctx);
            if (status == GR_SUCCESS)
            {
                z2_ok++;
                _gcd_paths_check("zippel2", G, Abar, Bbar, A, B, C, ctx);
            }
            else if (status != GR_UNABLE)
            {
                flint_printf("FAIL: zippel2 status %d\n", status);
                flint_abort();
            }
        }

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(P, ctx); gr_mpoly_clear(Q, ctx); gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* the extensions of tiny fields, plain and for Zippel2 */
    for (iter = 0; iter < 20 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, P, Q, G, Abar, Bbar;
        fmpz_t q;
        int status = GR_SUCCESS, zippel2 = n_randint(state, 2);
        ulong p = n_randint(state, 2) ? 2 : (n_randint(state, 2) ? 3 : 5);

        if (n_randint(state, 3) == 0)
            gr_ctx_init_fq_nmod(cctx, p, 2, "a");
        else
            gr_ctx_init_nmod(cctx, p);
        fmpz_init(q);
        GR_MUST_SUCCEED(gr_ctx_cardinality_fmpz(q, cctx));
        gr_mpoly_ctx_init(ctx, cctx, 2 + n_randint(state, 3), (ordering_t) n_randint(state, 3));
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(C, ctx);
        gr_mpoly_init(P, ctx); gr_mpoly_init(Q, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx);

        status |= gr_mpoly_randtest_bound(C, state, 1 + n_randint(state, 15), 3 + n_randint(state, 10), ctx);
        status |= gr_mpoly_randtest_bound(P, state, 1 + n_randint(state, 15), 3 + n_randint(state, 10), ctx);
        status |= gr_mpoly_randtest_bound(Q, state, 1 + n_randint(state, 15), 3 + n_randint(state, 10), ctx);
        status |= gr_mpoly_mul(A, P, C, ctx);
        status |= gr_mpoly_mul(B, Q, C, ctx);

        if (status == GR_SUCCESS && A->length > 0 && B->length > 0)
        {
            ext_tried++;
            status = _gr_mpoly_gcd_extension(G, Abar, Bbar, A, B, q, zippel2, ctx);
            if (status == GR_SUCCESS)
            {
                ext_ok++;
                _gcd_paths_check(zippel2 ? "extension (zippel2)" : "extension", G, Abar, Bbar, A, B, C, ctx);
            }
            else if (status != GR_UNABLE)
            {
                flint_printf("FAIL: extension status %d\n", status);
                flint_abort();
            }
        }

        fmpz_clear(q);
        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(P, ctx); gr_mpoly_clear(Q, ctx); gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* Brown's algorithm with image batches in threads: dense trivariate
       inputs of over 1024 terms (the same result as with one thread) */
    for (iter = 0; iter < 2; iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, P, Q, G, Abar, Bbar, G1;
        int status = GR_SUCCESS;

        gr_ctx_init_nmod(cctx, n_randprime(state, 40 + n_randint(state, 20), 1));
        gr_mpoly_ctx_init(ctx, cctx, 3, ORD_LEX);
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(C, ctx);
        gr_mpoly_init(P, ctx); gr_mpoly_init(Q, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx); gr_mpoly_init(G1, ctx);

        status |= gr_mpoly_randtest_bound(C, state, 200, 9, ctx);
        status |= gr_mpoly_randtest_bound(P, state, 200, 9, ctx);
        status |= gr_mpoly_randtest_bound(Q, state, 200, 9, ctx);
        status |= gr_mpoly_mul(A, P, C, ctx);
        status |= gr_mpoly_mul(B, Q, C, ctx);

        if (status == GR_SUCCESS && A->length > 0 && B->length > 0)
        {
            flint_set_num_threads(1);
            GR_MUST_SUCCEED(gr_mpoly_gcd(G1, A, B, ctx));
            flint_set_num_threads(2 + n_randint(state, 3));
            {
                /* Brown directly (the dispatch might choose another) */
                gr_mpoly_gcd_limits_struct L;
                slong dA[3], dB[3], j;
                ulong Amax[3], Bmax[3];
                gr_mpoly_degrees_si(dA, A, ctx);
                gr_mpoly_degrees_si(dB, B, ctx);
                for (j = 0; j < 3; j++)
                {
                    Amax[j] = dA[j];
                    Bmax[j] = dB[j];
                }
                L.Amax = Amax;
                L.Bmax = Bmax;
                L.Alead = L.Atail = L.Blead = L.Btail = NULL;
                status = _gr_mpoly_gcd_brown(G, Abar, Bbar, A, B, &L, ctx);
                /* (canonical, as the gcd of the dispatch) */
                if (status == GR_SUCCESS)
                    status = gr_mpoly_canonical_associate(G, NULL, G, ctx);
                if (status == GR_SUCCESS)
                    status = gr_mpoly_divides(Abar, A, G, ctx);
                if (status == GR_SUCCESS)
                    status = gr_mpoly_divides(Bbar, B, G, ctx);
            }
            if (status != GR_SUCCESS)
                GR_MUST_SUCCEED(gr_mpoly_gcd_cofactors(G, Abar, Bbar, A, B, ctx));
            flint_set_num_threads(1);
            if (gr_mpoly_equal(G, G1, ctx) != T_TRUE)
            {
                flint_printf("FAIL: threaded gcd differs\n");
                flint_abort();
            }
            _gcd_paths_check("threaded", G, Abar, Bbar, A, B, C, ctx);
        }

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(P, ctx); gr_mpoly_clear(Q, ctx); gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx); gr_mpoly_clear(G1, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* separating terms, through the dispatch: a gcd with many more terms
       than the cofactors, in 6 variables */
    for (iter = 0; iter < 2; iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, P, Q, G, Abar, Bbar;
        int status = GR_SUCCESS;

        gr_ctx_init_nmod(cctx, n_randprime(state, 40 + n_randint(state, 20), 1));
        gr_mpoly_ctx_init(ctx, cctx, 6, ORD_LEX);
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(C, ctx);
        gr_mpoly_init(P, ctx); gr_mpoly_init(Q, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx);

        status |= gr_mpoly_randtest_bound(C, state, 300, 6, ctx);
        status |= gr_mpoly_randtest_bound(P, state, 8, 6, ctx);
        status |= gr_mpoly_randtest_bound(Q, state, 8, 6, ctx);
        status |= gr_mpoly_mul(A, P, C, ctx);
        status |= gr_mpoly_mul(B, Q, C, ctx);

        if (status == GR_SUCCESS && A->length > 0 && B->length > 0)
        {
            status = _gr_mpoly_gcd_separate_ratio(G, Abar, Bbar, A, B, 3.0, ctx);
            if (status == GR_SUCCESS)
            {
                sep_ok++;
                _gcd_paths_check("separate (ratio)", G, Abar, Bbar, A, B, C, ctx);
            }
            sep_tried++;
            GR_MUST_SUCCEED(gr_mpoly_gcd_cofactors(G, Abar, Bbar, A, B, ctx));
            _gcd_paths_check("separate (dispatch)", G, Abar, Bbar, A, B, C, ctx);
        }

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(P, ctx); gr_mpoly_clear(Q, ctx); gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    if (flint_test_multiplier() >= 1 && sep_ok == 0)
    {
        flint_printf("FAIL: separating terms %wd of %wd\n", sep_ok, sep_tried);
        flint_abort();
    }

    if (flint_test_multiplier() >= 1 &&
        (z2_tried == 0 || z2_ok < z2_tried / 2 || ext_tried == 0 || ext_ok == 0))
    {
        flint_printf("FAIL: zippel2 %wd of %wd, extensions %wd of %wd\n",
                                        z2_ok, z2_tried, ext_ok, ext_tried);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}

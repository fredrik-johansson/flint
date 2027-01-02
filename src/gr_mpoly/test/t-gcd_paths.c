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
    Brown's algorithm with threads on inputs of over 1024 terms, the
    separating-terms gate, and Brown short of points in many variables.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "thread_support.h"
#include "profiler.h"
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

/* a term of the fixed example below */
typedef struct
{
    ulong c;
    ulong e[20];
}
_cv_term;

static void
_cv_set(gr_mpoly_t A, const _cv_term * T, slong len, gr_mpoly_ctx_t ctx)
{
    slong i;
    GR_MUST_SUCCEED(gr_mpoly_zero(A, ctx));
    for (i = 0; i < len; i++)
        GR_MUST_SUCCEED(gr_mpoly_set_coeff_ui_ui(A, T[i].c, T[i].e, ctx));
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

        gr_ctx_init_nmod(cctx, n_randprime(state, FLINT_MIN(40 + n_randint(state, 20), FLINT_BITS - 2), 1));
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

        gr_ctx_init_nmod(cctx, n_randprime(state, FLINT_MIN(40 + n_randint(state, 20), FLINT_BITS - 2), 1));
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

    /* Brown over a field with too few points for the degrees, in many
       variables: a gcd (of a content in fmpz_mod_mpoly_content_vars) that
       took seconds when every image short of points was retried by the
       reductions at each level, where the extension takes milliseconds */
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, P, Q, G, Abar, Bbar;
        timeit_t T;
    static const _cv_term G13[] = {
        {1, {1,0,0,1,2,1,2,0,3,0,1,3,3,1,0,0,0,0,1,1}},
        {9, {1,0,0,0,1,1,3,0,2,0,1,1,3,2,1,0,0,0,2,2}},
        {3, {0,0,1,1,1,1,1,0,2,1,1,3,0,2,0,1,0,0,0,3}},
        {7, {0,1,2,1,2,0,0,0,3,1,1,1,0,1,1,0,0,0,1,1}},
        {9, {1,0,2,1,2,0,1,0,3,1,1,0,0,1,0,0,0,0,1,1}},
        {1, {1,1,0,0,0,0,0,0,0,0,0,3,2,2,1,1,0,0,0,2}}};
    static const _cv_term A13[] = {
        {1, {0,2,2,0,1,1,3,0,2,1,1,1,3,2,0,0,0,0,1,3}},
        {4, {0,3,1,0,1,1,1,0,2,1,1,3,3,2,1,0,0,0,2,0}},
        {5, {0,1,2,1,2,1,3,0,0,1,2,3,1,2,0,0,0,0,1,0}},
        {2, {1,2,2,0,1,1,2,0,2,0,1,0,3,1,1,0,0,0,0,3}},
        {8, {0,2,1,1,0,0,0,0,1,1,2,3,1,2,0,1,0,0,2,2}},
        {3, {0,1,0,1,0,1,1,0,3,0,0,0,2,1,1,1,0,0,0,2}},
        {3, {0,1,1,0,1,1,0,0,1,0,1,2,0,0,0,1,0,0,2,2}}};
    static const _cv_term B13[] = {
        {10, {1,4,1,0,2,0,1,0,3,1,2,3,2,1,0,1,0,0,2,3}},
        {9, {1,0,0,1,2,0,3,0,0,0,0,3,3,2,1,1,0,0,1,1}},
        {12, {0,3,1,0,2,1,1,0,2,1,1,0,3,0,0,1,0,0,2,1}},
        {1, {0,4,0,0,0,1,1,0,3,0,1,2,2,0,1,0,0,0,2,0}},
        {6, {0,2,1,1,0,0,0,0,1,1,2,0,1,1,0,1,0,0,1,1}},
        {11, {0,2,2,1,0,0,0,0,3,0,0,0,1,0,1,0,0,0,2,1}}};

        gr_ctx_init_nmod(cctx, 13);
        gr_mpoly_ctx_init(ctx, cctx, 20, ORD_DEGREVLEX);
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(C, ctx);
        gr_mpoly_init(P, ctx); gr_mpoly_init(Q, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx);

        _cv_set(C, G13, 6, ctx);
        _cv_set(P, A13, 7, ctx);
        _cv_set(Q, B13, 6, ctx);
        GR_MUST_SUCCEED(gr_mpoly_mul(A, P, C, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(B, Q, C, ctx));

        timeit_start(T);
        GR_MUST_SUCCEED(gr_mpoly_gcd_cofactors(G, Abar, Bbar, A, B, ctx));
        timeit_stop(T);
        _gcd_paths_check("few points", G, Abar, Bbar, A, B, C, ctx);
        if (G->length != 6 || (flint_test_multiplier() >= 1 && T->wall > 5000))
        {
            flint_printf("FAIL: few points, %wd terms, %wd ms\n", G->length, T->wall);
            flint_abort();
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

    /* the multimodular gcd over Z with coefficients of hundreds to
       thousands of bits: the residues in batches of primes (remainder
       trees) and the CRT merges over many primes; a common factor C of
       large or small coefficients, so that the gcd needs many primes or
       stops early by division */
    for (iter = 0; iter < 6 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, G, Abar, Bbar, T;
        slong i, nvars = 3;
        flint_bitcnt_t cbits = 300 + n_randint(state, 3000);
        int status = GR_SUCCESS;

        gr_ctx_init_fmpz(cctx);
        gr_mpoly_ctx_init(ctx, cctx, nvars, mpoly_ordering_randtest(state));
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(C, ctx);
        gr_mpoly_init(G, ctx); gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx);
        gr_mpoly_init(T, ctx);

        status |= gr_mpoly_randtest_bound(A, state, 6 + n_randint(state, 8), 5, ctx);
        status |= gr_mpoly_randtest_bound(B, state, 6 + n_randint(state, 8), 5, ctx);
        status |= gr_mpoly_randtest_bound(C, state, 2 + n_randint(state, 5), 4, ctx);
        for (i = 0; i < A->length; i++)
            fmpz_randtest_not_zero((fmpz *) A->coeffs + i, state, cbits);
        for (i = 0; i < B->length; i++)
            fmpz_randtest_not_zero((fmpz *) B->coeffs + i, state, cbits);
        for (i = 0; i < C->length; i++)
            fmpz_randtest_not_zero((fmpz *) C->coeffs + i, state,
                                    n_randint(state, 2) ? cbits : 10);
        _gr_mpoly_normalise(A, ctx);
        _gr_mpoly_normalise(B, ctx);
        _gr_mpoly_normalise(C, ctx);
        status |= gr_mpoly_mul(A, A, C, ctx);
        status |= gr_mpoly_mul(B, B, C, ctx);
        if (status != GR_SUCCESS || A->length == 0 || B->length == 0)
            goto big_cleanup;

        status = gr_mpoly_gcd_cofactors(G, Abar, Bbar, A, B, ctx);
        if (status != GR_SUCCESS)
        {
            flint_printf("FAIL: large coefficients, status %d\n", status);
            flint_abort();
        }
        status |= gr_mpoly_mul(T, G, Abar, ctx);
        if (gr_mpoly_equal(T, A, ctx) != T_TRUE)
        {
            flint_printf("FAIL: large coefficients, G Abar != A\n");
            flint_abort();
        }
        status |= gr_mpoly_mul(T, G, Bbar, ctx);
        if (gr_mpoly_equal(T, B, ctx) != T_TRUE)
        {
            flint_printf("FAIL: large coefficients, G Bbar != B\n");
            flint_abort();
        }
        if (gr_mpoly_divides(T, G, C, ctx) != GR_SUCCESS)
        {
            flint_printf("FAIL: large coefficients, C does not divide G\n");
            flint_abort();
        }
        /* the cofactors coprime: their gcd 1 */
        status |= gr_mpoly_gcd(T, Abar, Bbar, ctx);
        if (status != GR_SUCCESS || gr_mpoly_is_one(T, ctx) != T_TRUE)
        {
            flint_printf("FAIL: large coefficients, the cofactors are not coprime\n");
            flint_abort();
        }

    big_cleanup:
        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(G, ctx); gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

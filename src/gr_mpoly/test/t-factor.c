/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "nmod_mpoly_factor.h"
#include "fmpz_mod_mpoly_factor.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/* a field */
static void
_field(gr_ctx_t cctx, flint_rand_t state)
{
    fmpz_t p;

    switch (n_randint(state, 7))
    {
        case 0:
            gr_ctx_init_fmpq(cctx);
            break;
        case 1:
            gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0));
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
            break;
        case 2:
            gr_ctx_init_nmod(cctx, n_randint(state, 2) ? 2 : 3);
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
            break;
        case 3:
            fmpz_init(p);
            fmpz_randprime(p, state, 70, 0);
            gr_ctx_init_fmpz_mod(cctx, p);
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
            fmpz_clear(p);
            break;
        case 4:
            gr_ctx_init_fq_nmod(cctx, n_randint(state, 2) ? 2 : 5, 1 + n_randint(state, 3), "a");
            break;
        case 5:
            gr_ctx_init_fq_nmod_packed(cctx, n_randint(state, 2) ? 3 : 7, 2 + n_randint(state, 2), "a");
            break;
        default:
            gr_ctx_init_fq_zech(cctx, 2, 1 + n_randint(state, 4), "a");
    }
}

/* A = c prod fac[i]^exp[i] */
static int
_check_product(const gr_mpoly_t A, gr_srcptr c, const gr_mpoly_vec_t fac,
                                const fmpz_vec_t exp, gr_mpoly_ctx_t ctx)
{
    slong i;
    gr_mpoly_t P, T;
    int ok;

    gr_mpoly_init(P, ctx);
    gr_mpoly_init(T, ctx);
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(P, c, ctx));
    for (i = 0; i < fac->length; i++)
    {
        GR_MUST_SUCCEED(gr_mpoly_pow_fmpz(T, fac->entries + i, exp->entries + i, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(P, P, T, ctx));
    }
    ok = (gr_mpoly_equal(P, A, ctx) == T_TRUE);
    gr_mpoly_clear(P, ctx);
    gr_mpoly_clear(T, ctx);
    return ok;
}

/* the factors are monic, of positive degree, pairwise prime, and each
   squarefree (prime to all of its partial derivatives) */
static int
_check_squarefree(const gr_mpoly_vec_t fac, gr_mpoly_ctx_t ctx)
{
    slong i, j, v;
    gr_mpoly_t g, d;
    int ok = 1;

    gr_mpoly_init(g, ctx);
    gr_mpoly_init(d, ctx);

    for (i = 0; i < fac->length && ok; i++)
    {
        const gr_mpoly_struct * f = fac->entries + i;

        if (f->length == 0 || gr_is_one(f->coeffs, GR_MPOLY_CCTX(ctx)) != T_TRUE ||
            gr_mpoly_is_one(f, ctx) == T_TRUE)
        {
            ok = 0;
            break;
        }

        for (j = 0; j < i && ok; j++)
        {
            GR_MUST_SUCCEED(gr_mpoly_gcd(g, f, fac->entries + j, ctx));
            ok = (gr_mpoly_is_one(g, ctx) == T_TRUE);
        }

        GR_MUST_SUCCEED(gr_mpoly_set(g, f, ctx));
        for (v = 0; v < GR_MPOLY_NVARS(ctx); v++)
        {
            GR_MUST_SUCCEED(gr_mpoly_derivative(d, f, v, ctx));
            GR_MUST_SUCCEED(gr_mpoly_gcd(g, g, d, ctx));
        }
        ok = ok && (gr_mpoly_is_one(g, ctx) == T_TRUE);
    }

    gr_mpoly_clear(g, ctx);
    gr_mpoly_clear(d, ctx);
    return ok;
}

/* a random polynomial in x_v alone, of degree 1 to deg */
static void
_rand_univar(gr_mpoly_t A, slong v, slong deg, flint_rand_t state, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, d = 1 + n_randint(state, deg), nvars = GR_MPOLY_NVARS(ctx);
    ulong * e = flint_calloc(nvars, sizeof(ulong));
    gr_ptr c;

    GR_TMP_INIT(c, cctx);
    GR_MUST_SUCCEED(gr_mpoly_zero(A, ctx));
    for (i = 0; i <= d; i++)
    {
        e[v] = i;
        if (i == d)
            GR_MUST_SUCCEED(gr_one(c, cctx));
        else
            GR_MUST_SUCCEED(gr_randtest(c, state, cctx));
        GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(A, c, e, ctx));
    }
    GR_TMP_CLEAR(c, cctx);
    flint_free(e);
}

/*
    The number of irreducible factors (with multiplicity) is at least the
    number of nonconstant factors planted: an independent lower bound (the
    typed factorizations are now the same generic code), which catches a
    reducible factor reported as irreducible.
*/
static int
_at_least(const fmpz_vec_t exp, slong planted)
{
    slong i, n = 0;
    for (i = 0; i < exp->length; i++)
    {
        /* (an exponent over a word counts for all: a power of x) */
        if (!fmpz_fits_si(exp->entries + i))
            return 1;
        n += fmpz_get_si(exp->entries + i);
    }
    return n >= planted;
}

/* every planted factor irreducible: the count is exact */
static int
_at_least_exactly(const fmpz_vec_t exp, slong planted)
{
    slong i, n = 0;
    for (i = 0; i < exp->length; i++)
        n += fmpz_get_si(exp->entries + i);
    return n == planted;
}

static int
_nonconstant(const gr_mpoly_t f, gr_mpoly_ctx_t ctx)
{
    return f->length > 1 || (f->length == 1 && gr_mpoly_total_degree_si(f, ctx) > 0);
}

/* A = c times a product of n random polynomials (some squared); returns
   the number of nonconstant ones, with multiplicity */
static slong
_rand_product(gr_mpoly_t A, slong n, slong len, slong deg, flint_rand_t state,
                                                            gr_mpoly_ctx_t ctx)
{
    slong planted = 0;
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_mpoly_t f, T;
    gr_ptr c;
    slong j;

    gr_mpoly_init(f, ctx);
    gr_mpoly_init(T, ctx);
    c = gr_heap_init(cctx);

    GR_MUST_SUCCEED(gr_randtest_not_zero(c, state, cctx));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(A, c, ctx));
    for (j = 0; j < n; j++)
    {
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(f, state, 1 + n_randint(state, len),
                                                2 + n_randint(state, deg), ctx));
        if (f->length == 0)
            continue;
        {
            ulong e = 1 + (n_randint(state, 5) == 0);
            GR_MUST_SUCCEED(gr_mpoly_pow_ui(T, f, e, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));
            if (_nonconstant(f, ctx))
                planted += e;
        }
    }

    gr_heap_clear(c, cctx);
    gr_mpoly_clear(f, ctx);
    gr_mpoly_clear(T, ctx);

    return planted;
}

/*
    Over a finite field without a known cardinality or characteristic for
    the point search (or where all its points are bad): the factorisation
    must end (it looped through the same few points), and be right where it
    succeeds. The field is GF(2)[t]/(t^2 + t + 1); the first input has bad
    points only.
*/
static void
_factor_quotient_field(flint_rand_t state)
{
    gr_ctx_t base, K;
    gr_mpoly_ctx_t ctx;
    gr_poly_t m;
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    gr_mpoly_t A, B, P;
    gr_ptr c;
    slong iter, i;

    gr_ctx_init_nmod(base, 2);
    gr_poly_init(m, base);
    GR_MUST_SUCCEED(gr_poly_set_coeff_ui(m, 0, 1, base));
    GR_MUST_SUCCEED(gr_poly_set_coeff_ui(m, 1, 1, base));
    GR_MUST_SUCCEED(gr_poly_set_coeff_ui(m, 2, 1, base));
    gr_ctx_init_gr_poly_quotient(K, base, m);
    GR_MUST_SUCCEED(gr_ctx_set_is_field(K, T_TRUE));
    gr_mpoly_ctx_init(ctx, K, 2, ORD_LEX);
    gr_mpoly_init(A, ctx);
    gr_mpoly_init(B, ctx);
    gr_mpoly_init(P, ctx);
    gr_mpoly_vec_init(fac, 0, ctx);
    fmpz_vec_init(exp, 0);
    c = gr_heap_init(K);

    for (iter = 0; iter < 10; iter++)
    {
        int status;

        if (iter == 0)
        {
            ulong E[7][2] = {{3,4},{3,2},{2,2},{1,4},{1,2},{1,0},{0,2}};
            GR_MUST_SUCCEED(gr_one(c, K));
            GR_MUST_SUCCEED(gr_mpoly_zero(A, ctx));
            for (i = 0; i < 7; i++)
                GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(A, c, E[i], ctx));
        }
        else
        {
            do {
                GR_MUST_SUCCEED(gr_mpoly_randtest_bits(A, state, 1 + n_randint(state, 5), 3, ctx));
                GR_MUST_SUCCEED(gr_mpoly_randtest_bits(B, state, 1 + n_randint(state, 5), 3, ctx));
                GR_MUST_SUCCEED(gr_mpoly_mul(A, A, B, ctx));
            } while (A->length == 0);
        }

        status = gr_mpoly_factor(c, fac, exp, A, 0, ctx);
        if (status == GR_SUCCESS)
        {
            GR_MUST_SUCCEED(gr_mpoly_set_scalar(P, c, ctx));
            for (i = 0; i < fac->length; i++)
            {
                GR_MUST_SUCCEED(gr_mpoly_pow_fmpz(B, fac->entries + i, exp->entries + i, ctx));
                GR_MUST_SUCCEED(gr_mpoly_mul(P, P, B, ctx));
            }
            if (gr_mpoly_equal(P, A, ctx) != T_TRUE)
            {
                flint_printf("FAIL: factorisation over a quotient field\n");
                flint_printf("A = "); GR_IGNORE(gr_mpoly_print_pretty(A, ctx)); flint_printf("\n");
                flint_abort();
            }
        }
    }

    gr_heap_clear(c, K);
    gr_mpoly_clear(A, ctx);
    gr_mpoly_clear(B, ctx);
    gr_mpoly_clear(P, ctx);
    gr_mpoly_vec_clear(fac, ctx);
    fmpz_vec_clear(exp);
    gr_mpoly_ctx_clear(ctx);
    gr_ctx_clear(K);
    gr_poly_clear(m, base);
    gr_ctx_clear(base);
}

TEST_FUNCTION_START(gr_mpoly_factor, state)
{
    slong iter, planted, huge_ok;

    _factor_quotient_field(state);

    /* squarefree factorization of products of powers */
    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f, T;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong i, n, nvars;
        ulong p = 0;
        fmpz_t pp;
        int status;

        _field(cctx, state);
        nvars = 1 + n_randint(state, 4);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, nvars);
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_init(T, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);

        fmpz_init(pp);
        if (gr_ctx_fq_prime(pp, cctx) == GR_SUCCESS && fmpz_cmp_ui(pp, 10) < 0)
            p = fmpz_get_ui(pp);
        fmpz_clear(pp);

        /* A = c prod f_i^e_i, the e_i sometimes multiples of p */
        GR_MUST_SUCCEED(gr_randtest_not_zero(c, state, cctx));
        GR_MUST_SUCCEED(gr_mpoly_set_scalar(A, c, ctx));
        n = n_randint(state, 4);
        for (i = 0; i < n; i++)
        {
            ulong e = 1 + n_randint(state, 3);
            if (p != 0 && n_randint(state, 3) == 0)
                e = p * (1 + n_randint(state, 2));
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(f, state, 1 + n_randint(state, 5),
                                                    1 + n_randint(state, 3), ctx));
            if (f->length == 0)
                continue;
            GR_MUST_SUCCEED(gr_mpoly_pow_ui(T, f, e, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));
        }

        status = gr_mpoly_factor_squarefree(c, fac, exp, A, ctx);

        if (status == GR_SUCCESS &&
            (!_check_product(A, c, fac, exp, ctx) || !_check_squarefree(fac, ctx)))
        {
            flint_printf("FAIL: squarefree\n");
            gr_ctx_println(cctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            for (i = 0; i < fac->length; i++)
            {
                gr_mpoly_print_pretty(fac->entries + i, ctx);
                flint_printf("  ^ "); fmpz_print(exp->entries + i); flint_printf("\n");
            }
            flint_abort();
        }

        if (status != GR_SUCCESS && gr_ctx_is_finite(cctx) == T_TRUE)
        {
            flint_printf("FAIL: squarefree failed over a finite field\n");
            gr_ctx_println(cctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_heap_clear(c, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* the generic reductions without a core: products of univariate
       polynomials in different variables, against nmod_mpoly_factor */
    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        nmod_mpoly_ctx_t nctx;
        gr_mpoly_t A, f, T;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong j, nvars, v;
        ulong p;
        int status;

        p = n_randint(state, 2) ? n_randtest_prime(state, 0) : n_nth_prime(1 + n_randint(state, 4));
        nvars = 1 + n_randint(state, 4);
        nmod_mpoly_ctx_init(nctx, nvars, mpoly_ordering_randtest(state), p);
        _gr_mpoly_ctx_view_nmod_mpoly(ctx, cctx, nctx);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_init(T, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);

        GR_MUST_SUCCEED(gr_randtest_not_zero(c, state, cctx));
        GR_MUST_SUCCEED(gr_mpoly_set_scalar(A, c, ctx));
        planted = 0;
        for (v = 0; v < nvars; v++)
        {
            slong k = n_randint(state, 3);
            for (j = 0; j < k; j++)
            {
                ulong e = 1 + n_randint(state, 3);
                if (n_randint(state, 4) == 0)
                    GR_MUST_SUCCEED(gr_mpoly_gen(f, v, ctx));
                else
                    _rand_univar(f, v, 6, state, ctx);
                GR_MUST_SUCCEED(gr_mpoly_pow_ui(T, f, e, ctx));
                GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));
                if (_nonconstant(f, ctx))
                    planted += e;
            }
        }

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);

        if (status != GR_SUCCESS || !_check_product(A, c, fac, exp, ctx))
        {
            flint_printf("FAIL: reductions, status %d\n", status);
            flint_printf("p = %wu\nA = ", p); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        if (!_at_least(exp, planted))
        {
            flint_printf("FAIL: reductions, fewer factors than planted\n");
            flint_printf("p = %wu\nA = ", p); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_heap_clear(c, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(T, ctx);
        nmod_mpoly_ctx_clear(nctx);
    }

    /* two variables: the generic bivariate core */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        nmod_mpoly_ctx_t nctx;
        gr_mpoly_t A, f, T;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong j, n;
        ulong p;
        int status;

        p = n_randint(state, 2) ? n_randtest_prime(state, 0) : n_nth_prime(1 + n_randint(state, 20));
        nmod_mpoly_ctx_init(nctx, 2, mpoly_ordering_randtest(state), p);
        _gr_mpoly_ctx_view_nmod_mpoly(ctx, cctx, nctx);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_init(T, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);

        GR_MUST_SUCCEED(gr_randtest_not_zero(c, state, cctx));
        GR_MUST_SUCCEED(gr_mpoly_set_scalar(A, c, ctx));
        n = 1 + n_randint(state, 4);
        planted = 0;
        for (j = 0; j < n; j++)
        {
            ulong e = 1 + (n_randint(state, 4) == 0);
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(f, state, 1 + n_randint(state, 12),
                                                    2 + n_randint(state, 8), ctx));
            if (f->length == 0)
                continue;
            GR_MUST_SUCCEED(gr_mpoly_pow_ui(T, f, e, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));
            if (_nonconstant(f, ctx))
                planted += e;
        }

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);

        if (status == GR_SUCCESS &&
            (!_check_product(A, c, fac, exp, ctx) || !_at_least(exp, planted)))
        {
            slong i;
            flint_printf("FAIL: bivariate\n");
            flint_printf("p = %wu\nA = ", p); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            for (i = 0; i < fac->length; i++)
            {
                gr_mpoly_print_pretty(fac->entries + i, ctx);
                flint_printf("  ^ "); fmpz_print(exp->entries + i); flint_printf("\n");
            }
            flint_abort();
        }

        if (status != GR_SUCCESS)
        {
            flint_printf("FAIL: bivariate status %d\n", status);
            flint_printf("p = %wu\nA = ", p); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_heap_clear(c, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(T, ctx);
        nmod_mpoly_ctx_clear(nctx);
    }

    /* three to five variables: Wang's and Zippel's lifting, for dense and
       sparse products */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        nmod_mpoly_ctx_t nctx;
        gr_mpoly_t A;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong nvars = 3 + n_randint(state, 3);
        ulong p;
        int status, sparse = n_randint(state, 2);

        p = n_randint(state, 3) ? n_randtest_prime(state, 0) : n_nth_prime(1 + n_randint(state, 10));
        nmod_mpoly_ctx_init(nctx, nvars, mpoly_ordering_randtest(state), p);
        _gr_mpoly_ctx_view_nmod_mpoly(ctx, cctx, nctx);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

        gr_mpoly_init(A, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);

        if (sparse)
            planted = _rand_product(A, 1 + n_randint(state, 3), 5, 6 + n_randint(state, 6), state, ctx);
        else
            planted = _rand_product(A, 1 + n_randint(state, 3), 12, 3, state, ctx);

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);

        if (status != GR_SUCCESS || !_check_product(A, c, fac, exp, ctx) ||
                                    !_at_least(exp, planted))
        {
            slong i;
            flint_printf("FAIL: multivariate, status %d\n", status);
            flint_printf("p = %wu\nA = ", p); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            for (i = 0; i < fac->length; i++)
            {
                gr_mpoly_print_pretty(fac->entries + i, ctx);
                flint_printf("  ^ "); fmpz_print(exp->entries + i); flint_printf("\n");
            }
            flint_abort();
        }

        gr_heap_clear(c, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        nmod_mpoly_ctx_clear(nctx);
    }

    /* four or five variables over fmpz_mod (elements with heap data):
       sparse products, Zippel's lifting */
    for (iter = 0; iter < 40 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        fmpz_mod_mpoly_ctx_t fctx;
        gr_mpoly_t A;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        fmpz_t p;
        int status, ok;

        fmpz_init(p);
        fmpz_randprime(p, state, 60 + n_randint(state, 80), 0);
        fmpz_mod_mpoly_ctx_init(fctx, 4 + n_randint(state, 2), ORD_LEX, p);
        _gr_mpoly_ctx_view_fmpz_mod_mpoly(ctx, cctx, fctx);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

        gr_mpoly_init(A, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);

        planted = _rand_product(A, 2 + n_randint(state, 2), 6, 6 + n_randint(state, 4), state, ctx);

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);
        ok = (status == GR_SUCCESS && _check_product(A, c, fac, exp, ctx) &&
              _at_least(exp, planted));

        if (!ok)
        {
            flint_printf("FAIL: over fmpz_mod, status %d\n", status);
            flint_printf("p = "); fmpz_print(p); flint_printf("\nA = ");
            gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_heap_clear(c, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        fmpz_mod_mpoly_ctx_clear(fctx);
        fmpz_clear(p);
    }

    /* many local factors (the Hensel tree, the lattice, recombination):
       x^n - a y - b, irreducible, but split by most y = alpha over
       GF(65537) for n | 2^16, times linear factors */
    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        nmod_mpoly_ctx_t nctx;
        gr_mpoly_t A, f;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong j, n, k;
        ulong p = 65537, e[2];
        int status;

        nmod_mpoly_ctx_init(nctx, 2, ORD_LEX, p);
        _gr_mpoly_ctx_view_nmod_mpoly(ctx, cctx, nctx);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);

        GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
        /* the first with enough local factors for the Hensel tree (30 +
           5 bits(deg) or more, whatever the multiplier): 70 linear ones */
        n = WORD(1) << (2 + n_randint(state, 3));
        k = (iter == 0) ? 0 : 1 + n_randint(state, 3);
        planted = k;
        for (j = 0; j < k; j++)
        {
            GR_MUST_SUCCEED(gr_mpoly_zero(f, ctx));
            e[0] = n; e[1] = 0;
            GR_MUST_SUCCEED(gr_set_ui(c, 1, cctx));
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(f, c, e, ctx));
            e[0] = 0; e[1] = 1;
            GR_MUST_SUCCEED(gr_set_ui(c, 1 + n_randint(state, p - 1), cctx));
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(f, c, e, ctx));
            e[0] = 0; e[1] = 0;
            GR_MUST_SUCCEED(gr_set_ui(c, n_randint(state, p), cctx));
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(f, c, e, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
        }
        k = (iter == 0) ? 70 : n_randint(state, 50);
        planted += k;
        for (j = 0; j < k; j++)
        {
            GR_MUST_SUCCEED(gr_mpoly_zero(f, ctx));
            e[0] = 1; e[1] = 0;
            GR_MUST_SUCCEED(gr_set_ui(c, 1, cctx));
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(f, c, e, ctx));
            e[0] = 0; e[1] = 1 + n_randint(state, 2);
            GR_MUST_SUCCEED(gr_set_ui(c, n_randint(state, p), cctx));
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(f, c, e, ctx));
            e[0] = 0; e[1] = 0;
            GR_MUST_SUCCEED(gr_set_ui(c, n_randint(state, p), cctx));
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(f, c, e, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
        }

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);

        if (status != GR_SUCCESS || !_check_product(A, c, fac, exp, ctx) ||
            !_at_least(exp, planted) || !_at_least_exactly(exp, planted))
        {
            flint_printf("FAIL: many local factors, status %d\n", status);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_heap_clear(c, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        nmod_mpoly_ctx_clear(nctx);
    }

    /* two to four variables over other finite fields (Zippel's lifting
       from four): the product, and each factor irreducible (factored
       again, it is its only factor) */
    for (iter = 0; iter < 150 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f, T;
        gr_mpoly_vec_t fac, fac2;
        fmpz_vec_t exp, exp2;
        gr_ptr c, c2;
        slong i, j, n, nvars = 2 + n_randint(state, 3);
        int status;

        do {
            _field(cctx, state);
            if (gr_ctx_is_finite(cctx) == T_TRUE)
                break;
            gr_ctx_clear(cctx);
        } while (1);

        gr_mpoly_ctx_init(ctx, cctx, nvars, mpoly_ordering_randtest(state));
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_init(T, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        gr_mpoly_vec_init(fac2, 0, ctx);
        fmpz_vec_init(exp, 0);
        fmpz_vec_init(exp2, 0);
        c = gr_heap_init(cctx);
        c2 = gr_heap_init(cctx);

        GR_MUST_SUCCEED(gr_randtest_not_zero(c, state, cctx));
        GR_MUST_SUCCEED(gr_mpoly_set_scalar(A, c, ctx));
        n = 1 + n_randint(state, 3);
        for (j = 0; j < n; j++)
        {
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(f, state, 1 + n_randint(state, 10),
                                                    2 + n_randint(state, nvars == 2 ? 6 : nvars == 3 ? 4 : 3), ctx));
            if (f->length == 0)
                continue;
            GR_MUST_SUCCEED(gr_mpoly_pow_ui(T, f, 1 + (n_randint(state, 4) == 0), ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));
        }

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);

        if (status != GR_SUCCESS || !_check_product(A, c, fac, exp, ctx))
        {
            flint_printf("FAIL: over a finite field, status %d\n", status);
            gr_ctx_println(cctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        for (i = 0; i < fac->length; i++)
        {
            status = gr_mpoly_factor_generic(c2, fac2, exp2, fac->entries + i, 0, ctx);
            if (status != GR_SUCCESS || fac2->length != 1 || !fmpz_is_one(exp2->entries + 0))
            {
                flint_printf("FAIL: a factor is not irreducible\n");
                gr_ctx_println(cctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("f = "); gr_mpoly_print_pretty(fac->entries + i, ctx); flint_printf("\n");
                flint_abort();
            }
        }

        gr_heap_clear(c, cctx);
        gr_heap_clear(c2, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        gr_mpoly_vec_clear(fac2, ctx);
        fmpz_vec_clear(exp);
        fmpz_vec_clear(exp2);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* exponents above one word: products with a variable inflated by a
       huge stride (and a huge shift) */
    huge_ok = 0;
    for (iter = 0; iter < 20 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        fmpz * shift, * stride;
        slong nvars = 2 + n_randint(state, 2), v, i;
        int status;

        if (n_randint(state, 2))
            gr_ctx_init_fmpz(cctx);
        else
            gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0));
        gr_mpoly_ctx_init(ctx, cctx, nvars, (ordering_t) n_randint(state, 3));
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(B, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);
        shift = _fmpz_vec_init(nvars);
        stride = _fmpz_vec_init(nvars);

        planted = _rand_product(B, 1 + n_randint(state, 3), 5, 4, state, ctx);
        for (i = 0; i < nvars; i++)
            fmpz_one(stride + i);
        v = n_randint(state, nvars);
        fmpz_one(stride + v);
        fmpz_mul_2exp(stride + v, stride + v, 64 + n_randint(state, 20));
        if (n_randint(state, 2))
            fmpz_mul_2exp(shift + v, stride + v, 1);
        GR_MUST_SUCCEED(gr_mpoly_inflate(A, B, shift, stride, ctx));

        status = gr_mpoly_factor(c, fac, exp, A, 0, ctx);
        if (status == GR_SUCCESS &&
            (!_check_product(A, c, fac, exp, ctx) || !_at_least(exp, planted)))
        {
            flint_printf("FAIL: huge exponents\n");
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }
        if (status != GR_SUCCESS && status != GR_UNABLE)
        {
            flint_printf("FAIL: huge exponents, status %d\n", status);
            flint_abort();
        }
        huge_ok += (status == GR_SUCCESS);

        _fmpz_vec_clear(shift, nvars);
        _fmpz_vec_clear(stride, nvars);
        gr_heap_clear(c, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    if (flint_test_multiplier() >= 1 && huge_ok == 0)
    {
        flint_printf("FAIL: no factorization with huge exponents\n");
        flint_abort();
    }

    /* the multivariate core called directly, in any ordering (it works in
       lexicographic order), on products of factors in all three variables
       with a term x_0 and a constant term (primitive in each variable) */
    for (iter = 0; iter < 3 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f, t;
        gr_mpoly_vec_t Af;
        slong i, j, n = 2 + n_randint(state, 2);
        ulong e[3];
        int status;

        gr_ctx_init_nmod(cctx, n_randprime(state, FLINT_MIN(20 + n_randint(state, 20), FLINT_BITS - 2), 1));
        gr_mpoly_ctx_init(ctx, cctx, 3, (ordering_t) (1 + n_randint(state, 2)));
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_init(t, ctx);
        gr_mpoly_vec_init(Af, 0, ctx);

        GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
        for (i = 0; i < n; i++)
        {
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(f, state, 4, 3, ctx));
            e[0] = 1 + n_randint(state, 2); e[1] = e[2] = 0;
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_ui_ui(f, 1, e, ctx));
            e[0] = 0; e[1] = 1 + n_randint(state, 2); e[2] = 1 + n_randint(state, 2);
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_ui_ui(f, 1 + n_randint(state, 5), e, ctx));
            e[1] = e[2] = 0;
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_ui_ui(f, 1 + n_randint(state, 5), e, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
        }

        status = _gr_mpoly_factor_irred_multivar(Af, A, ctx);
        if (status == GR_SUCCESS)
        {
            GR_MUST_SUCCEED(gr_mpoly_one(t, ctx));
            for (j = 0; j < Af->length; j++)
                GR_MUST_SUCCEED(gr_mpoly_mul(t, t, Af->entries + j, ctx));
            GR_MUST_SUCCEED(gr_mpoly_canonical_associate(f, NULL, A, ctx));
            GR_MUST_SUCCEED(gr_mpoly_canonical_associate(t, NULL, t, ctx));
            if (gr_mpoly_equal(t, f, ctx) != T_TRUE || Af->length < n ||
                _nonconstant(Af->entries + 0, ctx) == 0)
            {
                flint_printf("FAIL: the multivariate core, %wd factors of %wd\n", Af->length, n);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_abort();
            }
        }
        else if (status != GR_UNABLE)
        {
            flint_printf("FAIL: the multivariate core, status %d\n", status);
            flint_abort();
        }

        gr_mpoly_vec_clear(Af, ctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(t, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* twenty factors x_0 + x_1 + i x_2 + i^2 (the Hensel lifting for many
       factors) */
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong i, r = 20;
        ulong e[3];

        gr_ctx_init_nmod(cctx, n_randprime(state, FLINT_MIN(40, FLINT_BITS - 2), 1));
        gr_mpoly_ctx_init(ctx, cctx, 3, ORD_LEX);
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);

        GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
        for (i = 1; i <= r; i++)
        {
            GR_MUST_SUCCEED(gr_mpoly_zero(f, ctx));
            e[0] = 1; e[1] = e[2] = 0;
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_ui_ui(f, 1, e, ctx));
            e[0] = 0; e[1] = 1;
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_ui_ui(f, 1, e, ctx));
            e[1] = 0; e[2] = 1;
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_ui_ui(f, i, e, ctx));
            e[2] = 0;
            GR_MUST_SUCCEED(gr_mpoly_set_coeff_ui_ui(f, i * i, e, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
        }

        GR_MUST_SUCCEED(gr_mpoly_factor(c, fac, exp, A, 0, ctx));
        if (!_check_product(A, c, fac, exp, ctx) || fac->length != r)
        {
            flint_printf("FAIL: twenty factors, %wd\n", fac->length);
            flint_abort();
        }

        gr_heap_clear(c, cctx);
        fmpz_vec_clear(exp);
        gr_mpoly_vec_clear(fac, ctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

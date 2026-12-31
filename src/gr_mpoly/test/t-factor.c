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
    The factorization c, fac, exp equals the one by the typed algorithms of
    nmod_mpoly (nmod_mpoly_factor_wang, which does not use the generic
    code in three or more variables). In two variables, both are mapped by
    y -> y + z into three variables, where irreducible factors stay
    irreducible.
*/
static int
_matches_typed(gr_srcptr c, const gr_mpoly_vec_t fac, const fmpz_vec_t exp,
            const gr_mpoly_t A, const nmod_mpoly_ctx_t nctx, gr_mpoly_ctx_t ctx)
{
    nmod_mpoly_factor_t nf;
    nmod_mpoly_ctx_t n3;
    nmod_mpoly_t A3, g3;
    nmod_mpoly_struct * gens[2];
    const nmod_mpoly_ctx_struct * tctx = nctx;
    const nmod_mpoly_struct * TA = (const nmod_mpoly_struct *) A;
    slong i, j, ntyped, ngen, nvars = nctx->minfo->nvars;
    int ok, lifted = (nvars == 2);

    if (lifted)
    {
        nmod_mpoly_ctx_init(n3, 3, nctx->minfo->ord, nctx->mod.n);
        nmod_mpoly_init(A3, n3);
        nmod_mpoly_init(g3, n3);
        gens[0] = flint_malloc(2 * sizeof(nmod_mpoly_struct));
        gens[1] = gens[0] + 1;
        nmod_mpoly_init(gens[0], n3);
        nmod_mpoly_init(gens[1], n3);
        nmod_mpoly_gen(gens[0], 0, n3);
        nmod_mpoly_gen(gens[1], 1, n3);
        nmod_mpoly_gen(g3, 2, n3);
        nmod_mpoly_add(gens[1], gens[1], g3, n3);
        if (!nmod_mpoly_compose_nmod_mpoly(A3, TA, gens, nctx, n3))
        {
            flint_printf("FAIL: compose\n");
            flint_abort();
        }
        tctx = n3;
        TA = A3;
    }

    nmod_mpoly_factor_init(nf, tctx);
    if (!nmod_mpoly_factor_wang(nf, TA, tctx))
    {
        flint_printf("FAIL: typed\n");
        flint_abort();
    }

    for (ntyped = 0, i = 0; i < nf->num; i++)
        ntyped += fmpz_get_si(nf->exp + i);
    for (ngen = 0, i = 0; i < fac->length; i++)
        ngen += fmpz_get_si(exp->entries + i);

    /* every factor is one of the typed ones, with its exponent */
    for (i = 0; i < fac->length && ntyped == ngen; i++)
    {
        const nmod_mpoly_struct * g = (const nmod_mpoly_struct *) (fac->entries + i);

        if (lifted)
        {
            if (!nmod_mpoly_compose_nmod_mpoly(g3, g, gens, nctx, n3))
            {
                flint_printf("FAIL: compose\n");
                flint_abort();
            }
            nmod_mpoly_make_monic(g3, g3, n3);
            g = g3;
        }

        for (j = 0; j < nf->num; j++)
            if (nmod_mpoly_equal(g, nf->poly + j, tctx) &&
                fmpz_equal(exp->entries + i, nf->exp + j))
                break;
        if (j == nf->num)
            ngen = -1;
    }

    ok = (ntyped == ngen && nf->constant == *(const ulong *) c);
    nmod_mpoly_factor_clear(nf, tctx);

    if (lifted)
    {
        nmod_mpoly_clear(gens[0], n3);
        nmod_mpoly_clear(gens[1], n3);
        flint_free(gens[0]);
        nmod_mpoly_clear(A3, n3);
        nmod_mpoly_clear(g3, n3);
        nmod_mpoly_ctx_clear(n3);
    }

    return ok;
}

/* A = c times a product of n random polynomials (some squared) */
static void
_rand_product(gr_mpoly_t A, slong n, slong len, slong deg, flint_rand_t state,
                                                            gr_mpoly_ctx_t ctx)
{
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
        GR_MUST_SUCCEED(gr_mpoly_pow_ui(T, f, 1 + (n_randint(state, 5) == 0), ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));
    }

    gr_heap_clear(c, cctx);
    gr_mpoly_clear(f, ctx);
    gr_mpoly_clear(T, ctx);
}

TEST_FUNCTION_START(gr_mpoly_factor, state)
{
    slong iter;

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
            }
        }

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);

        if (status != GR_SUCCESS || !_check_product(A, c, fac, exp, ctx))
        {
            flint_printf("FAIL: reductions, status %d\n", status);
            flint_printf("p = %wu\nA = ", p); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        if (!_matches_typed(c, fac, exp, A, nctx, ctx))
        {
            flint_printf("FAIL: reductions against the typed factorization\n");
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

    /* two variables: the generic bivariate core against nmod_mpoly_factor */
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
        for (j = 0; j < n; j++)
        {
            ulong e = 1 + (n_randint(state, 4) == 0);
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(f, state, 1 + n_randint(state, 12),
                                                    2 + n_randint(state, 8), ctx));
            if (f->length == 0)
                continue;
            GR_MUST_SUCCEED(gr_mpoly_pow_ui(T, f, e, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));
        }

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);

        if (status == GR_SUCCESS &&
            (!_check_product(A, c, fac, exp, ctx) || !_matches_typed(c, fac, exp, A, nctx, ctx)))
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

    /* three to five variables: Wang's and Zippel's lifting against the
       typed nmod_mpoly_factor_wang, for dense and sparse products */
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
            _rand_product(A, 1 + n_randint(state, 3), 5, 6 + n_randint(state, 6), state, ctx);
        else
            _rand_product(A, 1 + n_randint(state, 3), 12, 3, state, ctx);

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);

        if (status != GR_SUCCESS || !_check_product(A, c, fac, exp, ctx) ||
                                    !_matches_typed(c, fac, exp, A, nctx, ctx))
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
       sparse products, Zippel's lifting, against fmpz_mod_mpoly_factor_wang */
    for (iter = 0; iter < 40 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        fmpz_mod_mpoly_ctx_t fctx;
        fmpz_mod_mpoly_factor_t ff;
        gr_mpoly_t A;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        fmpz_t p;
        slong i, j, nt, ng;
        int status, ok;

        fmpz_init(p);
        fmpz_randprime(p, state, 60 + n_randint(state, 80), 0);
        fmpz_mod_mpoly_ctx_init(fctx, 4 + n_randint(state, 2), ORD_LEX, p);
        _gr_mpoly_ctx_view_fmpz_mod_mpoly(ctx, cctx, fctx);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

        gr_mpoly_init(A, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        fmpz_mod_mpoly_factor_init(ff, fctx);
        c = gr_heap_init(cctx);

        _rand_product(A, 2 + n_randint(state, 2), 6, 6 + n_randint(state, 4), state, ctx);

        status = gr_mpoly_factor_generic(c, fac, exp, A, 0, ctx);
        ok = (status == GR_SUCCESS && _check_product(A, c, fac, exp, ctx));

        /* the same factors as the typed Wang */
        if (ok)
        {
            ok = fmpz_mod_mpoly_factor_wang(ff, (const fmpz_mod_mpoly_struct *) A, fctx);
            for (nt = 0, i = 0; i < ff->num; i++)
                nt += fmpz_get_si(ff->exp + i);
            for (ng = 0, i = 0; i < fac->length; i++)
                ng += fmpz_get_si(exp->entries + i);
            ok = ok && (nt == ng);
            for (i = 0; i < fac->length && ok; i++)
            {
                for (j = 0; j < ff->num; j++)
                    if (fmpz_mod_mpoly_equal((const fmpz_mod_mpoly_struct *) (fac->entries + i),
                                             ff->poly + j, fctx) &&
                        fmpz_equal(exp->entries + i, ff->exp + j))
                        break;
                ok = (j < ff->num);
            }
        }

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
        fmpz_mod_mpoly_factor_clear(ff, fctx);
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
        n = WORD(1) << (2 + n_randint(state, 3));
        k = 1 + n_randint(state, 3);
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
        k = n_randint(state, 50);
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
            !_matches_typed(c, fac, exp, A, nctx, ctx))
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

    TEST_FUNCTION_END(state);
}

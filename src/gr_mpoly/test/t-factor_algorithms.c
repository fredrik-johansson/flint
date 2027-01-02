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
#include "gr_mpoly.h"

/* Z, Q or a finite field */
static void
_fa_ring(gr_ctx_t cctx, flint_rand_t state)
{
    fmpz_t p;

    switch (n_randint(state, 8))
    {
        case 0:
            gr_ctx_init_fmpz(cctx);
            break;
        case 1:
            gr_ctx_init_fmpq(cctx);
            break;
        case 2:
            gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0));
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
            break;
        case 3:
            gr_ctx_init_nmod(cctx, n_randint(state, 2) ? 2 : 3);
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
            break;
        case 4:
            fmpz_init(p);
            fmpz_randprime(p, state, 70, 0);
            gr_ctx_init_fmpz_mod(cctx, p);
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
            fmpz_clear(p);
            break;
        case 5:
            gr_ctx_init_fq_nmod(cctx, n_randint(state, 2) ? 2 : 5, 1 + n_randint(state, 3), "a");
            break;
        case 6:
            gr_ctx_init_fq_zech(cctx, 3, 1 + n_randint(state, 3), "a");
            break;
        default:
            gr_ctx_init_nmod(cctx, n_randprime(state, 20, 1));
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
    }
}

/* A = c prod fac[i]^exp[i] */
static int
_fa_check_product(const gr_mpoly_t A, gr_srcptr c, const gr_mpoly_vec_t fac,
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

/* the same factors with the same exponents, in any order */
static int
_fa_same(const gr_mpoly_vec_t f, const fmpz_vec_t e, const gr_mpoly_vec_t g,
                                const fmpz_vec_t h, gr_mpoly_ctx_t ctx)
{
    slong i, j;
    char * used;
    int ok = 1;

    if (f->length != g->length)
        return 0;

    used = flint_calloc(FLINT_MAX(g->length, 1), 1);
    for (i = 0; i < f->length && ok; i++)
    {
        for (j = 0; j < g->length; j++)
            if (!used[j] && fmpz_equal(e->entries + i, h->entries + j) &&
                gr_mpoly_equal(f->entries + i, g->entries + j, ctx) == T_TRUE)
                break;
        if (j == g->length)
            ok = 0;
        else
            used[j] = 1;
    }
    flint_free(used);
    return ok;
}

static const char * _fa_names[3] = {"wang", "zippel", "zassenhaus"};

/*
    gr_mpoly_factor_wang, _zippel and _zassenhaus over Z, Q and finite
    fields agree with gr_mpoly_factor on products of random factors in
    three or four variables (Wang's and Zassenhaus's dense lifting with few
    terms and low degrees). They may return GR_UNABLE, but every method
    succeeds on most inputs (over finite fields through extensions); over
    other rings they return GR_UNABLE.
*/
TEST_FUNCTION_START(gr_mpoly_factor_algorithms, state)
{
    slong iter, i, k, tries[3] = {0, 0, 0}, wins[3] = {0, 0, 0};

    for (iter = 0; iter < 40 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, T, U;
        gr_mpoly_vec_t f, g;
        fmpz_vec_t e, h;
        gr_ptr c, d;
        slong nvars, nfac;
        int status;

        _fa_ring(cctx, state);
        nvars = 3 + n_randint(state, 2);
        gr_mpoly_ctx_init(ctx, cctx, nvars, mpoly_ordering_randtest(state));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(T, ctx);
        gr_mpoly_init(U, ctx);
        gr_mpoly_vec_init(f, 0, ctx);
        gr_mpoly_vec_init(g, 0, ctx);
        fmpz_vec_init(e, 0);
        fmpz_vec_init(h, 0);
        c = gr_heap_init(cctx);
        d = gr_heap_init(cctx);

        /* factors of degree at least 2 in each variable, which the
           reductions do not settle (usually) */
        status = gr_mpoly_one(A, ctx);
        nfac = 1 + n_randint(state, 3);
        for (i = 0; i < nfac; i++)
        {
            slong j;
            status |= gr_mpoly_randtest_bound(T, state, 2 + n_randint(state, 4),
                                                 2 + n_randint(state, 2), ctx);
            for (j = 0; j < nvars; j++)
            {
                status |= gr_mpoly_gen(U, j, ctx);
                status |= gr_mpoly_pow_ui(U, U, 2, ctx);
                status |= gr_mpoly_add(T, T, U, ctx);
            }
            status |= gr_mpoly_one(U, ctx);
            status |= gr_mpoly_add(T, T, U, ctx);
            if (n_randint(state, 6) == 0)
                status |= gr_mpoly_mul(A, A, T, ctx);
            status |= gr_mpoly_mul(A, A, T, ctx);
        }
        if (status != GR_SUCCESS || A->length == 0)
            goto cleanup;

        if (gr_mpoly_factor(c, f, e, A, 0, ctx) != GR_SUCCESS)
            goto cleanup;

        for (k = 0; k < 3; k++)
        {
            status = (k == 0) ? gr_mpoly_factor_wang(d, g, h, A, 0, ctx) :
                     (k == 1) ? gr_mpoly_factor_zippel(d, g, h, A, 0, ctx) :
                                gr_mpoly_factor_zassenhaus(d, g, h, A, 0, ctx);
            tries[k]++;
            if (status == GR_UNABLE)
                continue;
            wins[k]++;

            if (status != GR_SUCCESS || !_fa_check_product(A, d, g, h, ctx) ||
                !_fa_same(f, e, g, h, ctx) || gr_equal(c, d, cctx) != T_TRUE)
            {
                flint_printf("FAIL: gr_mpoly_factor_%s\n", _fa_names[k]);
                gr_ctx_println(cctx);
                flint_printf("A = "); GR_MUST_SUCCEED(gr_mpoly_print_pretty(A, ctx)); flint_printf("\n");
                flint_printf("default: %wd factors, %s: status %d, %wd factors\n",
                             f->length, _fa_names[k], status, g->length);
                flint_abort();
            }
        }

    cleanup:
        gr_heap_clear(c, cctx);
        gr_heap_clear(d, cctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_clear(U, ctx);
        gr_mpoly_vec_clear(f, ctx);
        gr_mpoly_vec_clear(g, ctx);
        fmpz_vec_clear(e);
        fmpz_vec_clear(h);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    for (k = 0; k < 3; k++)
    {
        if (tries[k] > 20 && 4 * wins[k] < 3 * tries[k])
        {
            flint_printf("FAIL: gr_mpoly_factor_%s succeeded on %wd of %wd\n",
                         _fa_names[k], wins[k], tries[k]);
            flint_abort();
        }
    }

    /* an irreducible factor whose images x0^2 - c x1^2 split wherever c is
       a square, times another: Zassenhaus's recombination of the local
       factors, and the same two factors by every method */
    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, T;
        gr_mpoly_vec_t g;
        fmpz_vec_t h;
        gr_ptr d;
        const char * vars[] = {"x0", "x1", "x2", "x3"};
        int status;

        if (n_randint(state, 3) == 0)
            gr_ctx_init_fq_nmod(cctx, 3, 2, "a");
        else
        {
            gr_ctx_init_nmod(cctx, n_nextprime(2 + n_randint(state, 1000), 1));
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
        }
        gr_mpoly_ctx_init(ctx, cctx, 4, mpoly_ordering_randtest(state));
        GR_MUST_SUCCEED(gr_ctx_set_gen_names(ctx, vars));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(T, ctx);
        gr_mpoly_vec_init(g, 0, ctx);
        fmpz_vec_init(h, 0);
        d = gr_heap_init(cctx);

        GR_MUST_SUCCEED(gr_set_str(A, "x0^2 - x1^2*(x2^2 + x2*x3^2 + x3^3 + 1)", ctx));
        GR_MUST_SUCCEED(gr_set_str(T, "x0^2 + x1*x2 + x3^2 + x0 + x1^2 + 1", ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));

        for (k = 0; k < 3; k++)
        {
            status = (k == 0) ? gr_mpoly_factor_wang(d, g, h, A, 0, ctx) :
                     (k == 1) ? gr_mpoly_factor_zippel(d, g, h, A, 0, ctx) :
                                gr_mpoly_factor_zassenhaus(d, g, h, A, 0, ctx);
            if (status != GR_SUCCESS || g->length != 2 ||
                !_fa_check_product(A, d, g, h, ctx))
            {
                flint_printf("FAIL: gr_mpoly_factor_%s, two factors\n", _fa_names[k]);
                gr_ctx_println(cctx);
                flint_printf("status %d, %wd factors\n", status, g->length);
                flint_abort();
            }
        }

        gr_heap_clear(d, cctx);
        fmpz_vec_clear(h);
        gr_mpoly_vec_clear(g, ctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* elsewhere (over the reals) GR_UNABLE */
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A;
        gr_mpoly_vec_t g;
        fmpz_vec_t h;
        gr_ptr d;

        gr_ctx_init_real_arb(cctx, 64);
        gr_mpoly_ctx_init(ctx, cctx, 3, ORD_LEX);
        gr_mpoly_init(A, ctx);
        gr_mpoly_vec_init(g, 0, ctx);
        fmpz_vec_init(h, 0);
        d = gr_heap_init(cctx);
        GR_MUST_SUCCEED(gr_mpoly_gen(A, 0, ctx));
        if (gr_mpoly_factor_wang(d, g, h, A, 0, ctx) != GR_UNABLE ||
            gr_mpoly_factor_zippel(d, g, h, A, 0, ctx) != GR_UNABLE ||
            gr_mpoly_factor_zassenhaus(d, g, h, A, 0, ctx) != GR_UNABLE)
        {
            flint_printf("FAIL: GR_UNABLE over the reals\n");
            flint_abort();
        }
        gr_heap_clear(d, cctx);
        fmpz_vec_clear(h);
        gr_mpoly_vec_clear(g, ctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

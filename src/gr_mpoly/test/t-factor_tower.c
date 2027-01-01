/*
    Copyright (C) 2027 Fredrik Johansson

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
#include "fmpz_mpoly_q.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/*
    Factorization over the rational function fields Q(t_1, ..., t_r)
    (fmpz_mpoly_q) and over towers of gr_poly_quotient fields over Q and
    Q(t_1, ..., t_r).
*/

/* A = c prod fac[i]^exp[i] with canonical nonconstant factors */
static int
_ft_check(const gr_mpoly_t A, gr_srcptr c, const gr_mpoly_vec_t fac,
                const fmpz_vec_t exp, gr_mpoly_ctx_t ctx)
{
    slong i;
    gr_mpoly_t P, T;
    int ok = 1;

    gr_mpoly_init(P, ctx);
    gr_mpoly_init(T, ctx);
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(P, c, ctx));
    for (i = 0; i < fac->length && ok; i++)
    {
        GR_MUST_SUCCEED(gr_mpoly_canonical_associate(T, NULL, fac->entries + i, ctx));
        ok = (gr_mpoly_equal(T, fac->entries + i, ctx) == T_TRUE) &&
             gr_mpoly_total_degree_si(T, ctx) > 0 && fmpz_sgn(exp->entries + i) > 0;
        GR_MUST_SUCCEED(gr_mpoly_pow_fmpz(T, fac->entries + i, exp->entries + i, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(P, P, T, ctx));
    }
    ok = ok && (gr_mpoly_equal(P, A, ctx) == T_TRUE);
    gr_mpoly_clear(P, ctx);
    gr_mpoly_clear(T, ctx);
    return ok;
}

/* the number of irreducible factors of A, with multiplicities */
static slong
_ft_count(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    gr_ptr c;
    slong i, total = 0;
    int status;

    gr_mpoly_vec_init(fac, 0, ctx);
    fmpz_vec_init(exp, 0);
    c = gr_heap_init(GR_MPOLY_CCTX(ctx));
    status = gr_mpoly_factor(c, fac, exp, A, 0, ctx);
    if (status != GR_SUCCESS || !_ft_check(A, c, fac, exp, ctx))
    {
        flint_printf("FAIL: factorization, status %d\n", status);
        gr_ctx_println(ctx);
        flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
        flint_abort();
    }
    for (i = 0; i < fac->length; i++)
        total += fmpz_get_si(exp->entries + i);
    gr_heap_clear(c, GR_MPOLY_CCTX(ctx));
    gr_mpoly_vec_clear(fac, ctx);
    fmpz_vec_clear(exp);
    return total;
}

/* a small random element of K (a tower over Q or Q(t)) */
static void
_ft_rand_elem(gr_ptr x, flint_rand_t state, gr_ctx_t K)
{
    if (K->which_ring == GR_CTX_GR_POLY_QUOTIENT)
    {
        gr_ctx_struct * B = gr_poly_quotient_ctx_base(K);
        slong i, d = gr_poly_quotient_ctx_degree(K);
        gr_poly_t p;
        gr_ptr c = gr_heap_init(B);

        gr_poly_init(p, B);
        for (i = 0; i < d; i++)
        {
            if (i > 0 && n_randint(state, 2))
                continue;
            _ft_rand_elem(c, state, B);
            GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(p, i, c, B));
        }
        GR_MUST_SUCCEED(gr_poly_quotient_set_poly(x, p, K));
        gr_poly_clear(p, B);
        gr_heap_clear(c, B);
    }
    else if (K->which_ring == GR_CTX_FMPZ_MPOLY_Q)
    {
        fmpz_mpoly_ctx_struct * mctx = gr_ctx_fmpz_mpoly_q_mctx(K);
        fmpz_mpoly_q_struct * q = x;
        fmpz_mpoly_t t;
        slong r = mctx->minfo->nvars;

        fmpz_mpoly_init(t, mctx);
        fmpz_mpoly_q_set_si(q, (slong) n_randint(state, 5) - 2, mctx);
        fmpz_mpoly_gen(t, n_randint(state, r), mctx);
        fmpz_mpoly_scalar_mul_si(t, t, (slong) n_randint(state, 5) - 2, mctx);
        fmpz_mpoly_add(fmpz_mpoly_q_numref(q), fmpz_mpoly_q_numref(q), t, mctx);
        if (n_randint(state, 4) == 0)
        {
            fmpz_mpoly_gen(fmpz_mpoly_q_denref(q), n_randint(state, r), mctx);
            fmpz_mpoly_add_si(fmpz_mpoly_q_denref(q), fmpz_mpoly_q_denref(q), 1, mctx);
        }
        fmpz_mpoly_q_canonicalise(q, mctx);
        fmpz_mpoly_clear(t, mctx);
    }
    else
    {
        GR_MUST_SUCCEED(gr_set_si(x, (slong) n_randint(state, 7) - 3, K));
    }
}

static void
_ft_rand(gr_mpoly_t A, flint_rand_t state, slong len, ulong deg, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, n = GR_MPOLY_NVARS(ctx);
    ulong * e = flint_malloc(n * sizeof(ulong));
    gr_ptr c = gr_heap_init(K);

    GR_MUST_SUCCEED(gr_mpoly_zero(A, ctx));
    for (i = 0; i < len; i++)
    {
        for (j = 0; j < n; j++)
            e[j] = n_randint(state, deg + 1);
        _ft_rand_elem(c, state, K);
        GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(A, c, e, ctx));
    }
    gr_heap_clear(c, K);
    flint_free(e);
}

/* the factorization of the product of random polynomials is that of the
   factors */
static void
_ft_products(flint_rand_t state, gr_ctx_t K, slong nmax, slong lenmax, ulong deg)
{
    gr_mpoly_ctx_t ctx;
    gr_mpoly_t A, f;
    slong i, n, count = 0;

    gr_mpoly_ctx_init(ctx, K, 1 + n_randint(state, 3), mpoly_ordering_randtest(state));
    gr_mpoly_init(A, ctx);
    gr_mpoly_init(f, ctx);

    GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
    n = 1 + n_randint(state, nmax);
    for (i = 0; i < n; i++)
    {
        _ft_rand(f, state, 2 + n_randint(state, lenmax - 1), deg, ctx);
        if (gr_mpoly_total_degree_si(f, ctx) <= 0)
            continue;
        if (n_randint(state, 5) == 0)
            GR_MUST_SUCCEED(gr_mpoly_mul(f, f, f, ctx));
        count += _ft_count(f, ctx);
        GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
    }

    if (_ft_count(A, ctx) != count)
    {
        flint_printf("FAIL: product\n");
        gr_ctx_println(ctx);
        flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
        flint_abort();
    }

    gr_mpoly_clear(A, ctx);
    gr_mpoly_clear(f, ctx);
    gr_mpoly_ctx_clear(ctx);
}

/* the number of factors of the polynomial s over K in x, y */
static slong
_ft_count_str(const char * s, gr_ctx_t K)
{
    gr_mpoly_ctx_t ctx;
    gr_mpoly_t A;
    const char * v[] = {"x", "y"};
    slong n;

    gr_mpoly_ctx_init(ctx, K, 2, ORD_LEX);
    GR_MUST_SUCCEED(gr_ctx_set_gen_names(ctx, v));
    gr_mpoly_init(A, ctx);
    GR_MUST_SUCCEED(gr_set_str(A, s, ctx));
    n = _ft_count(A, ctx);
    gr_mpoly_clear(A, ctx);
    gr_mpoly_ctx_clear(ctx);
    return n;
}

/* K = B[a]/(a^2 - c) or B[a]/(a^3 - c) (c given as a string over B), a field */
static void
_ft_quotient(gr_ctx_t K, gr_ctx_t B, slong d, const char * c, const char * name)
{
    gr_poly_t m;
    gr_ptr u = gr_heap_init(B);
    gr_poly_init(m, B);
    GR_MUST_SUCCEED(gr_poly_set_coeff_si(m, d, 1, B));
    GR_MUST_SUCCEED(gr_set_str(u, c, B));
    GR_MUST_SUCCEED(gr_neg(u, u, B));
    GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(m, 0, u, B));
    gr_ctx_init_gr_poly_quotient(K, B, m);
    GR_MUST_SUCCEED(gr_ctx_set_is_field(K, T_TRUE));
    GR_MUST_SUCCEED(gr_ctx_set_gen_name(K, name));
    gr_poly_clear(m, B);
    gr_heap_clear(u, B);
}

TEST_FUNCTION_START(gr_mpoly_factor_tower, state)
{
    slong iter;

    /* over Q(t) and Q(t, u) */
    for (iter = 0; iter < 20 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K;
        gr_ctx_init_fmpz_mpoly_q(K, 1 + n_randint(state, 2), mpoly_ordering_randtest(state));
        _ft_products(state, K, 3, 4, 2);
        gr_ctx_clear(K);
    }

    /* known factorizations over Q(t, u), also univariate ones */
    {
        gr_ctx_t K, Pol;
        gr_ptr f, c;
        gr_vec_t fac;
        fmpz_vec_t exp;
        const char * tv[] = {"t", "u"};

        gr_ctx_init_fmpz_mpoly_q(K, 2, ORD_LEX);
        GR_MUST_SUCCEED(gr_ctx_set_gen_names(K, tv));

        if (_ft_count_str("x^2 - t*y^2", K) != 1 ||
            _ft_count_str("x^2 - t^2*y^2", K) != 2 ||
            _ft_count_str("(x^2 + y/(t + u))^3 * (x*t - y*u) * u", K) != 4 ||
            _ft_count_str("x^4 - t^4*y^4", K) != 3 ||
            _ft_count_str("x^4 - t^2*u^2*y^4", K) != 2)
        {
            flint_printf("FAIL: known factorizations over Q(t, u)\n");
            flint_abort();
        }

        gr_ctx_init_gr_poly(Pol, K);
        GR_MUST_SUCCEED(gr_ctx_set_gen_name(Pol, "x"));
        f = gr_heap_init(Pol);
        c = gr_heap_init(Pol);
        gr_vec_init(fac, 0, Pol);
        fmpz_vec_init(exp, 0);
        GR_MUST_SUCCEED(gr_set_str(f, "(x^2 - t^2) * (x^3 - u) * (x - 1/t)^2 / u", Pol));
        if (gr_factor(c, fac, exp, f, 0, Pol) != GR_SUCCESS || fac->length != 4)
        {
            flint_printf("FAIL: univariate over Q(t, u)\n");
            flint_abort();
        }
        gr_vec_clear(fac, Pol);
        fmpz_vec_clear(exp);
        gr_heap_clear(f, Pol);
        gr_heap_clear(c, Pol);
        gr_ctx_clear(Pol);
        gr_ctx_clear(K);
    }

    /* over Q(t)[a]/(a^2 - t), Q[a]/(a^3 - 2) and Q(t)[a]/(a^2 - t) */
    for (iter = 0; iter < 6 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t B, K;
        const char * tv[] = {"t"};

        if (iter % 2 == 0)
        {
            gr_ctx_init_fmpz_mpoly_q(B, 1, ORD_LEX);
            GR_MUST_SUCCEED(gr_ctx_set_gen_names(B, tv));
            _ft_quotient(K, B, 2, "t", "a");
        }
        else
        {
            gr_ctx_init_fmpq(B);
            _ft_quotient(K, B, 3, "2", "a");
        }
        _ft_products(state, K, 2, 3, 2);
        gr_ctx_clear(K);
        gr_ctx_clear(B);
    }

    /* known factorizations over towers: Q(t, u)(sqrt(t)), Q(sqrt(2), sqrt(3)),
       Q(t, u)(sqrt(t), sqrt(u)) */
    {
        gr_ctx_t B, K1, K2, Q, L1, L2, Pol;
        const char * tv[] = {"t", "u"};
        gr_ptr f, c;
        gr_vec_t fac;
        fmpz_vec_t exp;

        gr_ctx_init_fmpz_mpoly_q(B, 2, ORD_LEX);
        GR_MUST_SUCCEED(gr_ctx_set_gen_names(B, tv));
        _ft_quotient(K1, B, 2, "t", "a");
        _ft_quotient(K2, K1, 2, "u", "b");
        gr_ctx_init_fmpq(Q);
        _ft_quotient(L1, Q, 2, "2", "a");
        _ft_quotient(L2, L1, 2, "3", "b");

        if (_ft_count_str("x^2 - t*y^2", K1) != 2 ||
            _ft_count_str("(x^2 - t*y^2) * (x^2 - u*y^2) * (x + a*y + 1)", K1) != 4 ||
            _ft_count_str("x^2 - t*u*y^2", K2) != 2 ||
            _ft_count_str("x^2 - (t + u + 2*a*b)*y^2", K2) != 2 ||
            _ft_count_str("x^2 - 6*y^2", L2) != 2 ||
            _ft_count_str("x^4 - 10*x^2*y^2 + y^4", L2) != 4 ||
            _ft_count_str("x^2 - 5*y^2", L2) != 1)
        {
            flint_printf("FAIL: known factorizations over towers\n");
            flint_abort();
        }

        /* univariate: the minimal polynomial of sqrt(2) + sqrt(3) */
        gr_ctx_init_gr_poly(Pol, L2);
        GR_MUST_SUCCEED(gr_ctx_set_gen_name(Pol, "x"));
        f = gr_heap_init(Pol);
        c = gr_heap_init(Pol);
        gr_vec_init(fac, 0, Pol);
        fmpz_vec_init(exp, 0);
        GR_MUST_SUCCEED(gr_set_str(f, "(x^4 - 10*x^2 + 1) * (x^2 - 7)", Pol));
        if (gr_factor(c, fac, exp, f, 0, Pol) != GR_SUCCESS || fac->length != 5)
        {
            flint_printf("FAIL: univariate over Q(sqrt(2), sqrt(3))\n");
            flint_abort();
        }
        gr_vec_clear(fac, Pol);
        fmpz_vec_clear(exp);
        gr_heap_clear(f, Pol);
        gr_heap_clear(c, Pol);
        gr_ctx_clear(Pol);

        gr_ctx_clear(L2);
        gr_ctx_clear(L1);
        gr_ctx_clear(Q);
        gr_ctx_clear(K2);
        gr_ctx_clear(K1);
        gr_ctx_clear(B);
    }

    TEST_FUNCTION_END(state);
}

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
#include "fmpz_vec.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"
#include "tca.h"
#include <string.h>

/*
    Multivariate polynomials over the tca fields: gcds, also over nested
    polynomial rings, and factorizations (absolute: over the field, which
    contains the roots of its polynomials), over the complex and the real
    fields.
*/

/* a random constant: small integer combination of 1, sqrt(2), i, pi */
static void
_tm_const(gr_ptr c, flint_rand_t state, int alg, gr_ctx_t K)
{
    gr_ptr t;
    GR_TMP_INIT(t, K);
    GR_MUST_SUCCEED(gr_set_si(c, (slong) n_randint(state, 5) - 2, K));
    switch (n_randint(state, alg ? 3 : 4))
    {
        case 0: GR_MUST_SUCCEED(gr_set_ui(t, 2, K)); GR_MUST_SUCCEED(gr_sqrt(t, t, K)); break;
        case 1: if (gr_ctx_is_algebraically_closed(K) == T_TRUE) GR_MUST_SUCCEED(gr_i(t, K)); else GR_MUST_SUCCEED(gr_one(t, K)); break;
        case 2: GR_MUST_SUCCEED(gr_zero(t, K)); break;
        default: GR_MUST_SUCCEED(gr_pi(t, K));
    }
    GR_MUST_SUCCEED(gr_mul_si(t, t, (slong) n_randint(state, 3) - 1, K));
    GR_MUST_SUCCEED(gr_add(c, c, t, K));
    GR_TMP_CLEAR(t, K);
}

static void
_tm_rand(gr_mpoly_t A, flint_rand_t state, slong len, ulong deg, int alg, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, n = GR_MPOLY_NVARS(ctx);
    ulong * e = flint_malloc(n * sizeof(ulong));
    gr_ptr c;

    GR_TMP_INIT(c, K);
    GR_MUST_SUCCEED(gr_mpoly_zero(A, ctx));
    for (i = 0; i < len; i++)
    {
        for (j = 0; j < n; j++)
            e[j] = n_randint(state, deg + 1);
        _tm_const(c, state, alg, K);
        GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(A, c, e, ctx));
    }
    GR_TMP_CLEAR(c, K);
    flint_free(e);
}

/* parses s as a polynomial in x, y, z (the first variables of ctx) with
   the constants S = sqrt(pi), R = sqrt(e), P = pi, E = e, W = sqrt(2),
   I = i (0 in the real field), G = Gamma(1/5) (not known to be
   transcendental, let alone independent of pi), H = Gamma(1/3) and
   Q = e^pi (each algebraically independent of pi: Chudnovsky,
   Nesterenko, but the three together not known to be), F = Gamma(1/6)
   (algebraic over Q(pi, Gamma(1/3)), in a tower of several algebraic
   steps) */
static void
_tm_parse(gr_mpoly_t A, const char * str, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong n = GR_MPOLY_NVARS(ctx), i;
    const char * names[] = {"x", "y", "z", "S", "R", "P", "E", "W", "I", "G", "H", "Q", "F"};
    const char * vn[13];
    gr_mpoly_ctx_t c6;
    gr_mpoly_t B;
    gr_mpoly_struct * C[13];
    gr_mpoly_struct V[13];
    gr_ptr t;

    GR_TMP_INIT(t, K);
    for (i = 0; i < n; i++)
        vn[i] = names[i];
    for (i = 0; i < 10; i++)
        vn[n + i] = names[3 + i];
    gr_mpoly_ctx_init(c6, K, n + 10, ORD_LEX);
    GR_MUST_SUCCEED(gr_ctx_set_gen_names(c6, vn));
    gr_mpoly_init(B, c6);
    GR_MUST_SUCCEED(gr_set_str(B, str, c6));
    for (i = 0; i < n + 10; i++)
    {
        gr_mpoly_init(V + i, ctx);
        C[i] = V + i;
    }
    for (i = 0; i < n; i++)
        GR_MUST_SUCCEED(gr_mpoly_gen(V + i, i, ctx));
    GR_MUST_SUCCEED(gr_pi(t, K));
    GR_MUST_SUCCEED(gr_sqrt(t, t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n, t, ctx));
    GR_MUST_SUCCEED(gr_one(t, K));
    GR_MUST_SUCCEED(gr_exp(t, t, K));
    GR_MUST_SUCCEED(gr_sqrt(t, t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n + 1, t, ctx));
    GR_MUST_SUCCEED(gr_pi(t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n + 2, t, ctx));
    GR_MUST_SUCCEED(gr_one(t, K));
    GR_MUST_SUCCEED(gr_exp(t, t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n + 3, t, ctx));
    GR_MUST_SUCCEED(gr_set_ui(t, 2, K));
    GR_MUST_SUCCEED(gr_sqrt(t, t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n + 4, t, ctx));
    if (gr_i(t, K) != GR_SUCCESS)
        GR_MUST_SUCCEED(gr_zero(t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n + 5, t, ctx));
    GR_MUST_SUCCEED(gr_set_ui(t, 1, K));
    GR_MUST_SUCCEED(gr_div_ui(t, t, 5, K));
    GR_MUST_SUCCEED(gr_gamma(t, t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n + 6, t, ctx));
    GR_MUST_SUCCEED(gr_set_ui(t, 1, K));
    GR_MUST_SUCCEED(gr_div_ui(t, t, 3, K));
    GR_MUST_SUCCEED(gr_gamma(t, t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n + 7, t, ctx));
    GR_MUST_SUCCEED(gr_pi(t, K));
    GR_MUST_SUCCEED(gr_exp(t, t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n + 8, t, ctx));
    GR_MUST_SUCCEED(gr_set_ui(t, 1, K));
    GR_MUST_SUCCEED(gr_div_ui(t, t, 6, K));
    GR_MUST_SUCCEED(gr_gamma(t, t, K));
    GR_MUST_SUCCEED(gr_mpoly_set_scalar(V + n + 9, t, ctx));
    GR_MUST_SUCCEED(gr_mpoly_compose_gr_mpoly(A, B, C, c6, ctx));
    for (i = 0; i < n + 10; i++)
        gr_mpoly_clear(V + i, ctx);
    gr_mpoly_clear(B, c6);
    gr_mpoly_ctx_clear(c6);
    GR_TMP_CLEAR(t, K);
}

/* the factorization of A: its product is A, the factors are canonical
   and not constant; returns the number of factors with multiplicities */
static slong
_tm_count_flags(const gr_mpoly_t A, int flags, int allow_unable, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    gr_mpoly_t P, T;
    gr_ptr c;
    slong i, total = 0;
    int status, ok;

    gr_mpoly_vec_init(fac, 0, ctx);
    fmpz_vec_init(exp, 0);
    gr_mpoly_init(P, ctx);
    gr_mpoly_init(T, ctx);
    GR_TMP_INIT(c, K);

    status = gr_mpoly_factor(c, fac, exp, A, flags, ctx);
    if (status == GR_UNABLE && allow_unable)
    {
        total = -1;
        goto cleanup;
    }
    ok = (status == GR_SUCCESS);
    if (ok)
    {
        GR_MUST_SUCCEED(gr_mpoly_set_scalar(P, c, ctx));
        for (i = 0; i < fac->length && ok; i++)
        {
            GR_MUST_SUCCEED(gr_mpoly_canonical_associate(T, NULL, fac->entries + i, ctx));
            ok = (gr_mpoly_equal(T, fac->entries + i, ctx) == T_TRUE) &&
                 gr_mpoly_total_degree_si(T, ctx) > 0 && fmpz_sgn(exp->entries + i) > 0;
            GR_MUST_SUCCEED(gr_mpoly_pow_fmpz(T, fac->entries + i, exp->entries + i, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(P, P, T, ctx));
            total += fmpz_get_si(exp->entries + i);
        }
        ok = ok && (gr_mpoly_equal(P, A, ctx) == T_TRUE);
    }

    if (!ok)
    {
        flint_printf("FAIL: factorization (status %d)\n", status);
        flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
        for (i = 0; i < fac->length; i++)
        {
            flint_printf("  "); gr_mpoly_print_pretty(fac->entries + i, ctx); flint_printf("\n");
        }
        flint_abort();
    }

cleanup:
    GR_TMP_CLEAR(c, K);
    gr_mpoly_clear(P, ctx);
    gr_mpoly_clear(T, ctx);
    gr_mpoly_vec_clear(fac, ctx);
    fmpz_vec_clear(exp);
    return total;
}

static slong
_tm_count(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    return _tm_count_flags(A, 0, 0, ctx);
}

/* the number of factors of s with the given flags, or -1 for GR_UNABLE */
static slong
_tm_count_str_flags(const char * s, slong nvars, int flags, gr_ctx_t K)
{
    gr_mpoly_ctx_t ctx;
    gr_mpoly_t A;
    slong n;

    gr_mpoly_ctx_init(ctx, K, nvars, ORD_LEX);
    gr_mpoly_init(A, ctx);
    _tm_parse(A, s, ctx);
    n = _tm_count_flags(A, flags, 1, ctx);
    gr_mpoly_clear(A, ctx);
    gr_mpoly_ctx_clear(ctx);
    return n;
}

/* the numbers of factors of s by default (-1 for GR_UNABLE) and with
   GR_FACTOR_PARTIAL, over the complex field C */
static void
_tm_expect_proof(const char * s, slong nvars, slong ndefault, slong npartial, gr_ctx_t C)
{
    slong n0 = _tm_count_str_flags(s, nvars, 0, C);
    slong n1 = _tm_count_str_flags(s, nvars, GR_FACTOR_PARTIAL, C);

    if (n0 != ndefault || n1 != npartial)
    {
        flint_printf("FAIL: proven factorization of %s: %wd factors (expected %wd), "
                     "partial %wd (expected %wd)\n", s, n0, ndefault, n1, npartial);
        flint_abort();
    }
}

static slong
_tm_count_str(const char * s, slong nvars, gr_ctx_t K)
{
    gr_mpoly_ctx_t ctx;
    gr_mpoly_t A;
    slong n;

    gr_mpoly_ctx_init(ctx, K, nvars, ORD_LEX);
    gr_mpoly_init(A, ctx);
    _tm_parse(A, s, ctx);
    n = _tm_count(A, ctx);
    gr_mpoly_clear(A, ctx);
    gr_mpoly_ctx_clear(ctx);
    return n;
}

/* the factorization of s has the expected number of factors over the
   complex (nc) and the real (nr) fields */
static void
_tm_expect(const char * s, slong nvars, slong nc, slong nr, gr_ctx_t C, gr_ctx_t R)
{
    slong a = _tm_count_str(s, nvars, C);
    slong b = (nr >= 0) ? _tm_count_str(s, nvars, R) : -1;
    if (a != nc || b != nr)
    {
        flint_printf("FAIL: %s: %wd factors over C (expected %wd), %wd over R (expected %wd)\n", s, a, nc, b, nr);
        flint_abort();
    }
}

TEST_FUNCTION_START(tca_mpoly, state)
{
    slong iter;
    gr_ctx_t QQ;

    gr_ctx_init_fmpq(QQ);

    /* gcd(a g, b g), divisible by g */
    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t a, b, g, h, q;

        gr_ctx_init_tca(K, QQ, n_randint(state, 3) == 0 ? TCA_REAL : 0);
        gr_mpoly_ctx_init(ctx, K, 1 + n_randint(state, 3), mpoly_ordering_randtest(state));
        gr_mpoly_init(a, ctx);
        gr_mpoly_init(b, ctx);
        gr_mpoly_init(g, ctx);
        gr_mpoly_init(h, ctx);
        gr_mpoly_init(q, ctx);

        _tm_rand(a, state, 1 + n_randint(state, 3), 2, 0, ctx);
        _tm_rand(b, state, 1 + n_randint(state, 3), 2, 0, ctx);
        _tm_rand(g, state, 1 + n_randint(state, 3), 2, 0, ctx);
        GR_MUST_SUCCEED(gr_mpoly_mul(a, a, g, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(b, b, g, ctx));

        if (gr_mpoly_gcd(h, a, b, ctx) != GR_SUCCESS ||
            (g->length != 0 && gr_mpoly_divides(q, h, g, ctx) != GR_SUCCESS) ||
            (h->length != 0 && (gr_mpoly_divides(q, a, h, ctx) != GR_SUCCESS ||
                                gr_mpoly_divides(q, b, h, ctx) != GR_SUCCESS)))
        {
            flint_printf("FAIL: gcd\n");
            flint_printf("a = "); gr_mpoly_print_pretty(a, ctx); flint_printf("\n");
            flint_printf("b = "); gr_mpoly_print_pretty(b, ctx); flint_printf("\n");
            flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_mpoly_clear(a, ctx);
        gr_mpoly_clear(b, ctx);
        gr_mpoly_clear(g, ctx);
        gr_mpoly_clear(h, ctx);
        gr_mpoly_clear(q, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(K);
    }

    /* gcds over nested polynomial rings over tca */
    {
        gr_ctx_t K, C, R;
        gr_ptr a, b, g, h;
        const char * v[] = {"x", "y"};

        gr_ctx_init_tca(K, QQ, 0);
        gr_ctx_init_gr_poly(C, K);
        GR_MUST_SUCCEED(gr_ctx_set_gen_name(C, "z"));
        gr_ctx_init_gr_mpoly(R, C, 2, ORD_LEX);
        GR_MUST_SUCCEED(gr_ctx_set_gen_names(R, v));
        a = gr_heap_init(R);
        b = gr_heap_init(R);
        g = gr_heap_init(R);
        h = gr_heap_init(R);
        GR_MUST_SUCCEED(gr_set_str(a, "x^2 + z*y - 1", R));
        GR_MUST_SUCCEED(gr_set_str(b, "x*y + z^2 + 2", R));
        GR_MUST_SUCCEED(gr_set_str(g, "x + y*z + 3", R));
        GR_MUST_SUCCEED(gr_mul(a, a, g, R));
        GR_MUST_SUCCEED(gr_mul(b, b, g, R));
        if (gr_gcd(h, a, b, R) != GR_SUCCESS || gr_equal(h, g, R) != T_TRUE)
        {
            flint_printf("FAIL: nested gcd\n");
            flint_abort();
        }
        gr_heap_clear(a, R);
        gr_heap_clear(b, R);
        gr_heap_clear(g, R);
        gr_heap_clear(h, R);
        gr_ctx_clear(R);
        gr_ctx_clear(C);
        gr_ctx_clear(K);
    }

    /* known factorizations over C and R: transcendental and algebraic
       coefficients, several algebraic steps */
    {
        gr_ctx_t C, R;

        gr_ctx_init_tca(C, QQ, 0);
        gr_ctx_init_tca(R, QQ, TCA_REAL);

        _tm_expect("x^2 - P*y^2", 2, 2, 2, C, R);
        _tm_expect("x^2 + y^2", 2, 2, 1, C, R);
        _tm_expect("x^2 + P*y^2 + E", 2, 1, 1, C, R);
        _tm_expect("x^2 - 2*y^2", 2, 2, 2, C, R);
        _tm_expect("(x^2 - P*E*y^2)*(x + y + S)", 2, 3, 3, C, R);
        _tm_expect("x^2 - (P + E + 2*S*R)*y^2", 2, 2, 2, C, R);
        _tm_expect("x^3 - P*y^3 + 1", 2, 1, 1, C, R);
        _tm_expect("x^3*y - P", 2, 1, 1, C, R);
        _tm_expect("(x^2 + y^2 + 1)^2 - P*y^4", 2, 2, 2, C, R);
        _tm_expect("(x^2 + y^2 + 1)^2 + P*y^4", 2, 2, 1, C, R);
        _tm_expect("(x^2 + y + W)^2 - P*y^2", 2, 2, 2, C, R);
        _tm_expect("x*z + P*y^2 + 1", 3, 1, 1, C, R);
        _tm_expect("x^2*z^2 - P*y^4", 3, 2, 2, C, R);
        _tm_expect("(x^2 - P*y^2*z^2)*(x^2 - E*z)", 3, 3, 3, C, R);
        _tm_expect("(x^2 - P*y*z^2)*(x^2 - E*z)", 3, 2, 2, C, R);
        _tm_expect("(x + S*y)^2*(x - y*z + P)^3", 3, 5, 5, C, R);

        gr_ctx_clear(C);
        gr_ctx_clear(R);
    }

    /* factorizations not proven irreducible: Gamma(1/5) is not known to
       be transcendental. By default GR_UNABLE unless every
       factor is irreducible whatever the relations between the constants
       (in one variable, of total degree 1, of degree 1 in a variable with
       a number as its coefficient, or with an indecomposable Newton
       polytope); with GR_FACTOR_PARTIAL, the factors found */
    {
        gr_ctx_t C;

        gr_ctx_init_tca(C, QQ, 0);

        _tm_expect_proof("x^2 + G*y^2 + 1", 2, -1, 1, C);
        _tm_expect_proof("x^2 + G*P*y^2 + P", 2, -1, 1, C);
        _tm_expect_proof("x^2 - G*y^2", 2, 2, 2, C);
        _tm_expect_proof("(x + G*y + 1)*(x + y^2 + P)", 2, 2, 2, C);
        _tm_expect_proof("(x^2 + G*y^2 + 1)*(x^2 - P*y^2)", 2, -1, 3, C);
        _tm_expect_proof("(x^2 + G*y^2 + 1)*(x - P)^2*(y + G)", 2, -1, 4, C);
        _tm_expect_proof("x^2 + P*y^2 + E", 2, 1, 1, C);
        _tm_expect_proof("x^2 - (G + P)*y^2 + 2*G*P", 2, -1, 1, C);
        /* beyond the effort limits of the absolute splitting (extensions of
           degree 4): with GR_FACTOR_PARTIAL, a factorization whose factors
           need not be split (checked by its product) */
        if (_tm_count_str_flags("(x^2 + y + 1)^4 - P*y^4", 2, GR_FACTOR_PARTIAL, C) < 1 ||
            _tm_count_str_flags("(x^2 + y^2 + W)^4 - E*y^8", 2, GR_FACTOR_PARTIAL, C) < 1)
        {
            flint_printf("FAIL: partial factorization\n");
            flint_abort();
        }

        /* proven independent (Chudnovsky, Nesterenko): pi with Gamma(1/3),
           pi with e^pi; not known: the three together */
        _tm_expect_proof("x^2 + H*y^2 + 1", 2, 1, 1, C);
        _tm_expect_proof("x^2 + H*P*y^2 + P", 2, 1, 1, C);
        _tm_expect_proof("x^2 + Q*y^2 + P", 2, 1, 1, C);
        _tm_expect_proof("x^2 + H*Q*y^2 + P", 2, -1, 1, C);
        /* Gamma(1/6) = 2^(-1/3) sqrt(3/pi) Gamma(1/3)^2: a modular
           certificate needs a place for each of the algebraic steps */
        _tm_expect_proof("x^2 + F*y^2 + 1", 2, 1, 1, C);

        /* irreducible by the Newton polytope, whatever the coefficients */
        _tm_expect_proof("x^2 + G*y^3 + 1", 2, 1, 1, C);
        _tm_expect_proof("x^2*z + y^2 + G", 3, 1, 1, C);

        gr_ctx_clear(C);
    }

    /* x^2 - pi y^2 = (x - sqrt(pi) y)(x + sqrt(pi) y), with the readable
       generator sqrt(pi) */
    {
        gr_ctx_t C;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong i;

        gr_ctx_init_tca(C, QQ, 0);
        gr_mpoly_ctx_init(ctx, C, 2, ORD_LEX);
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(B, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        GR_TMP_INIT(c, C);

        _tm_parse(A, "x^2 - P*y^2", ctx);
        GR_MUST_SUCCEED(gr_mpoly_factor(c, fac, exp, A, 0, ctx));
        for (i = 0; i < fac->length; i++)
        {
            char * str;
            _tm_parse(B, "x - S*y", ctx);
            if (gr_mpoly_equal(B, fac->entries + i, ctx) == T_TRUE)
                continue;
            _tm_parse(B, "x + S*y", ctx);
            if (gr_mpoly_equal(B, fac->entries + i, ctx) != T_TRUE)
            {
                flint_printf("FAIL: x^2 - pi y^2\n");
                flint_abort();
            }
            GR_MUST_SUCCEED(gr_get_str(&str, fac->entries + i, (gr_ctx_struct *) ctx));
            if (strstr(str, "sqrt(pi)") == NULL)
            {
                flint_printf("FAIL: x^2 - pi y^2, generator: %s\n", str);
                flint_abort();
            }
            flint_free(str);
        }
        if (fac->length != 2)
        {
            flint_printf("FAIL: x^2 - pi y^2, %wd factors\n", fac->length);
            flint_abort();
        }

        GR_TMP_CLEAR(c, C);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(C);
    }

    /* products of random polynomials with transcendental and algebraic
       coefficients: the factorization of the product is that of the
       factors */
    for (iter = 0; iter < 4 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f;
        slong i, n, count = 0;

        gr_ctx_init_tca(K, QQ, n_randint(state, 3) == 0 ? TCA_REAL : 0);
        gr_mpoly_ctx_init(ctx, K, 2 + n_randint(state, 2), mpoly_ordering_randtest(state));
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);

        GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
        n = 1 + n_randint(state, 2);
        for (i = 0; i < n; i++)
        {
            _tm_rand(f, state, 2 + n_randint(state, 2), 2, 0, ctx);
            if (gr_mpoly_total_degree_si(f, ctx) <= 0)
                continue;
            count += _tm_count(f, ctx);
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
        }

        if (_tm_count(A, ctx) != count)
        {
            flint_printf("FAIL: product\n");
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(K);
    }

    /* products of conjugates over Q(pi): f(sqrt(pi)) f(-sqrt(pi)), f with
       coefficients in Z[sqrt(pi), pi, i] (or a conjugate under sqrt(2)), which
       is over Q(pi) and splits absolutely */
    for (iter = 0; iter < 4 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f, g;
        char s1[256], s2[256];
        const char * gen = (iter % 3 == 2) ? "W" : "S";
        const char * other = (iter % 2) ? "P" : "I";
        slong i, len = 2 + n_randint(state, 2), nvars = 2 + (iter % 4 == 3);
        int real = (n_randint(state, 3) == 0);

        gr_ctx_init_tca(K, QQ, real ? TCA_REAL : 0);
        if (real)
            other = "P";
        gr_mpoly_ctx_init(ctx, K, nvars, mpoly_ordering_randtest(state));
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_init(g, ctx);

        /* the leading term x^2, then random terms of degree at most 1 in
           each variable (keeping the extensions of the absolute splitting
           small) */
        flint_sprintf(s1, "x^2");
        flint_sprintf(s2, "x^2");
        for (i = 0; i < len; i++)
        {
            slong a = n_randint(state, 2), b = n_randint(state, 2), c = (slong) n_randint(state, 5) - 2;
            slong d = n_randint(state, 2) ? (slong) n_randint(state, 3) - 1 : 0;
            char t[64];
            flint_sprintf(t, " + (%wd + %wd*%s + %s)*x^%wd*y^%wd%s", c, d, gen,
                    (i == 0) ? other : "0", a, b, (nvars == 3 && i == 1) ? "*z" : "");
            strcat(s1, t);
            flint_sprintf(t, " + (%wd - %wd*%s + %s)*x^%wd*y^%wd%s", c, d, gen,
                    (i == 0) ? other : "0", a, b, (nvars == 3 && i == 1) ? "*z" : "");
            strcat(s2, t);
        }

        _tm_parse(f, s1, ctx);
        _tm_parse(g, s2, ctx);
        GR_MUST_SUCCEED(gr_mpoly_mul(A, f, g, ctx));
        if (gr_mpoly_total_degree_si(f, ctx) > 0 &&
            _tm_count(A, ctx) != _tm_count(f, ctx) + _tm_count(g, ctx))
        {
            flint_printf("FAIL: conjugates\n");
            flint_printf("f = %s\n", s1);
            flint_abort();
        }

        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(g, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(K);
    }

    /* a coefficient whose step is refined: a root of x^4 + 4 pi^4
       (reducible over Q(pi)) adjoined as a dynamic step, the factoring
       degree limit of the root finding being low */
    {
        gr_ctx_t C;
        gr_ctx_t Pol;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, T;
        gr_ptr f, r, t;
        gr_vec_t roots;
        fmpz_vec_t mult;

        gr_ctx_init_tca(C, QQ, 0);
        GR_MUST_SUCCEED(tca_ctx_set_option(C, GR_TOWER_OPT_ROOTS_FACTOR_DEGREE_LIMIT, 1));
        gr_ctx_init_gr_poly(Pol, C);
        GR_TMP_INIT3(f, r, t, C);
        gr_vec_init(roots, 0, C);
        fmpz_vec_init(mult, 0);

        {
            gr_ptr p = gr_heap_init(Pol);
            GR_MUST_SUCCEED(gr_pi(t, C));
            GR_MUST_SUCCEED(gr_pow_ui(t, t, 4, C));
            GR_MUST_SUCCEED(gr_mul_ui(t, t, 4, C));
            GR_MUST_SUCCEED(gr_poly_set_coeff_si(p, 4, 1, C));
            GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(p, 0, t, C));
            GR_MUST_SUCCEED(gr_poly_roots(roots, mult, p, 0, C));
            gr_heap_clear(p, Pol);
        }
        if (roots->length != 4)
        {
            flint_printf("FAIL: roots of x^4 + 4 pi^4\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_set(r, gr_vec_entry_ptr(roots, 0, C), C));
        GR_MUST_SUCCEED(tca_ctx_set_option(C, GR_TOWER_OPT_ROOTS_FACTOR_DEGREE_LIMIT,
            gr_tower_option_default(GR_TOWER_OPT_ROOTS_FACTOR_DEGREE_LIMIT)));

        /* x^2 - r y^2, (x + r y)(x^2 - r y z) */
        gr_mpoly_ctx_init(ctx, C, 3, ORD_LEX);
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(T, ctx);
        _tm_parse(A, "x^2", ctx);
        _tm_parse(T, "y^2", ctx);
        GR_MUST_SUCCEED(gr_mpoly_mul_scalar(T, T, r, ctx));
        GR_MUST_SUCCEED(gr_mpoly_sub(A, A, T, ctx));
        if (_tm_count(A, ctx) != 2)
        {
            flint_printf("FAIL: x^2 - r y^2\n");
            flint_abort();
        }
        _tm_parse(A, "x^2 - y*z", ctx);
        _tm_parse(T, "x + y", ctx);
        GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul_scalar(A, A, r, ctx));
        if (_tm_count(A, ctx) != 2)
        {
            flint_printf("FAIL: r (x^2 - y z)(x + y)\n");
            flint_abort();
        }

        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_vec_clear(roots, C);
        fmpz_vec_clear(mult);
        GR_TMP_CLEAR3(f, r, t, C);
        gr_ctx_clear(Pol);
        gr_ctx_clear(C);
    }

    /* factoring over a nested polynomial ring over tca */
    {
        gr_ctx_t K, Cz, R;
        gr_ptr a, c;
        gr_vec_t fac;
        fmpz_vec_t exp;
        const char * v[] = {"x", "y"};

        gr_ctx_init_tca(K, QQ, 0);
        gr_ctx_init_gr_poly(Cz, K);
        GR_MUST_SUCCEED(gr_ctx_set_gen_name(Cz, "z"));
        gr_ctx_init_gr_mpoly(R, Cz, 2, ORD_LEX);
        GR_MUST_SUCCEED(gr_ctx_set_gen_names(R, v));
        a = gr_heap_init(R);
        c = gr_heap_init(R);
        gr_vec_init(fac, 0, R);
        fmpz_vec_init(exp, 0);
        GR_MUST_SUCCEED(gr_set_str(a, "(x^2 + z^2*y^2) * (x + y + z)", R));
        if (gr_factor(c, fac, exp, a, 0, R) != GR_SUCCESS || fac->length != 3)
        {
            flint_printf("FAIL: nested factorization\n");
            flint_abort();
        }
        gr_vec_clear(fac, R);
        fmpz_vec_clear(exp);
        gr_heap_clear(a, R);
        gr_heap_clear(c, R);
        gr_ctx_clear(R);
        gr_ctx_clear(Cz);
        gr_ctx_clear(K);
    }

    gr_ctx_clear(QQ);

    TEST_FUNCTION_END(state);
}

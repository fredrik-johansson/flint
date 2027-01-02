/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq_poly.h"
#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "qqbar.h"
#include "gr_mpoly.h"

/* A = c prod fac[i]^exp[i], the factors canonical and not constant; the
   sum of the exponents at least nmin */
static int
_fc0_check(const gr_mpoly_t A, gr_srcptr c, const gr_mpoly_vec_t fac,
                const fmpz_vec_t exp, slong nmin, gr_mpoly_ctx_t ctx)
{
    slong i, total = 0;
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
        total += fmpz_get_si(exp->entries + i);
    }
    ok = ok && (gr_mpoly_equal(P, A, ctx) == T_TRUE) && total >= nmin;
    gr_mpoly_clear(P, ctx);
    gr_mpoly_clear(T, ctx);
    return ok;
}

/* a number field of degree 1 to 4: cyclotomic, pure, or random */
static void
_fc0_nf(gr_ctx_t K, slong * cyc, flint_rand_t state)
{
    fmpz_poly_t m;
    static const ulong cycs[] = {3, 4, 5, 8, 12};

    fmpz_poly_init(m);
    *cyc = 0;
    switch (n_randint(state, 4))
    {
        case 0:
            *cyc = cycs[n_randint(state, 5)];
            fmpz_poly_cyclotomic(m, *cyc);
            break;
        case 1:
            fmpz_poly_set_coeff_si(m, 2 + n_randint(state, 2), 1);
            fmpz_poly_set_coeff_si(m, 0, n_randint(state, 2) ? -2 : 3);
            break;
        default:
            do {
                fmpz_poly_randtest_irreducible(m, state, 2 + n_randint(state, 3), 3);
            } while (fmpz_poly_length(m) < 2);
    }
    gr_ctx_init_nf_fmpz_poly(K, m);
    fmpz_poly_clear(m);
}

/* the sum of the exponents of the factorization of A (which must succeed) */
static slong
_fc0_count(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    gr_ptr c;
    slong i, total = 0;

    gr_mpoly_vec_init(fac, 0, ctx);
    fmpz_vec_init(exp, 0);
    c = gr_heap_init(GR_MPOLY_CCTX(ctx));
    if (gr_mpoly_factor(c, fac, exp, A, 0, ctx) != GR_SUCCESS ||
        !_fc0_check(A, c, fac, exp, 0, ctx))
    {
        flint_printf("FAIL: count\n");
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

/* a random polynomial over qqbar with coefficients a + b gamma, gamma one
   of a few algebraic numbers (or rational coefficients) */
static void
_fc0_qqbar_rand(gr_mpoly_t A, flint_rand_t state, slong len, ulong deg,
                                        slong which, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * R = GR_MPOLY_CCTX(ctx);
    qqbar_t g, t;
    slong i;
    ulong * e;

    qqbar_init(g);
    qqbar_init(t);
    e = flint_malloc(GR_MPOLY_NVARS(ctx) * sizeof(ulong));

    switch (which)
    {
        case 0: qqbar_zero(g); break;
        case 1: qqbar_sqrt_ui(g, 2); break;
        case 2: qqbar_i(g); break;
        case 3: qqbar_set_ui(g, 2); qqbar_root_ui(g, g, 3); break;
        default: qqbar_sqrt_ui(g, 3); qqbar_i(t); qqbar_add(g, g, t);
    }

    GR_MUST_SUCCEED(gr_mpoly_zero(A, ctx));
    for (i = 0; i < len; i++)
    {
        slong j;
        for (j = 0; j < GR_MPOLY_NVARS(ctx); j++)
            e[j] = n_randint(state, deg + 1);
        qqbar_mul_si(t, g, (slong) n_randint(state, 5) - 2);
        qqbar_add_si(t, t, (slong) n_randint(state, 7) - 3);
        GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(A, t, e, ctx));
    }

    (void) R;
    flint_free(e);
    qqbar_clear(g);
    qqbar_clear(t);
}

/* A += c x0^e0 x1^e1 (a monomial not in A) with c = a + b sqrt(d) */
static void
_fc0_add_term(gr_mpoly_t A, slong a, slong b, ulong d, ulong e0, ulong e1,
                                                        gr_mpoly_ctx_t ctx)
{
    qqbar_t c, t;
    ulong e[2];

    qqbar_init(c);
    qqbar_init(t);
    qqbar_sqrt_ui(t, d);
    qqbar_mul_si(t, t, b);
    qqbar_add_si(c, t, a);
    e[0] = e0;
    e[1] = e1;
    GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(A, c, e, ctx));
    qqbar_clear(c);
    qqbar_clear(t);
}

TEST_FUNCTION_START(gr_mpoly_factor_char0, state)
{
    slong iter;

    /* over Z and Q, through the kernel methods */
    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong i, n, nmin = 0;
        int status;

        if (n_randint(state, 2))
            gr_ctx_init_fmpz(cctx);
        else
            gr_ctx_init_fmpq(cctx);
        gr_mpoly_ctx_init(ctx, cctx, 1 + n_randint(state, 4), mpoly_ordering_randtest(state));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(cctx);

        GR_MUST_SUCCEED(gr_mpoly_set_si(A, n_randint(state, 2) ? -6 : 1, ctx));
        n = n_randint(state, 4);
        for (i = 0; i < n; i++)
        {
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(f, state, 2 + n_randint(state, 5), 4, ctx));
            if (gr_mpoly_total_degree_si(f, ctx) <= 0)
                continue;
            if (n_randint(state, 3) == 0)
            {
                GR_MUST_SUCCEED(gr_mpoly_mul(f, f, f, ctx));
                nmin++;
            }
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
            nmin++;
        }

        status = gr_mpoly_factor(c, fac, exp, A, 0, ctx);
        if (status != GR_SUCCESS || !_fc0_check(A, c, fac, exp, nmin, ctx))
        {
            flint_printf("FAIL: Z, Q, status %d\n", status);
            gr_ctx_println(ctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_heap_clear(c, cctx);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* over number fields: products of random polynomials, the
       factorization of the product that of the factors; x^n - y^n over
       Q(zeta_n) into n linear factors */
    for (iter = 0; iter < 20 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f;
        gr_mpoly_vec_t fac;
        fmpz_vec_t exp;
        gr_ptr c;
        slong i, n, cyc, nvars, count = 0;
        int status;

        _fc0_nf(K, &cyc, state);
        nvars = 1 + n_randint(state, 3);
        gr_mpoly_ctx_init(ctx, K, nvars, mpoly_ordering_randtest(state));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_vec_init(fac, 0, ctx);
        fmpz_vec_init(exp, 0);
        c = gr_heap_init(K);

        GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
        n = 1 + n_randint(state, 3);
        for (i = 0; i < n; i++)
        {
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(f, state, 2 + n_randint(state, 4), 3, ctx));
            if (gr_mpoly_total_degree_si(f, ctx) <= 0)
                continue;
            if (n_randint(state, 4) == 0)
                GR_MUST_SUCCEED(gr_mpoly_mul(f, f, f, ctx));
            count += _fc0_count(f, ctx);
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
        }

        if (_fc0_count(A, ctx) != count)
        {
            flint_printf("FAIL: number field, product\n");
            gr_ctx_println(ctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        if (cyc != 0 && nvars >= 2)
        {
            gr_mpoly_t g;
            gr_mpoly_init(g, ctx);
            GR_MUST_SUCCEED(gr_mpoly_gen(A, 0, ctx));
            GR_MUST_SUCCEED(gr_mpoly_pow_ui(A, A, cyc, ctx));
            GR_MUST_SUCCEED(gr_mpoly_gen(g, 1, ctx));
            GR_MUST_SUCCEED(gr_mpoly_pow_ui(g, g, cyc, ctx));
            GR_MUST_SUCCEED(gr_mpoly_sub(A, A, g, ctx));
            status = gr_mpoly_factor(c, fac, exp, A, 0, ctx);
            if (status != GR_SUCCESS || !_fc0_check(A, c, fac, exp, cyc, ctx) ||
                fac->length != cyc)
            {
                flint_printf("FAIL: x^n - y^n over Q(zeta_n)\n");
                gr_ctx_println(ctx);
                flint_abort();
            }
            gr_mpoly_clear(g, ctx);
        }

        gr_heap_clear(c, K);
        gr_mpoly_vec_clear(fac, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(K);
    }

    /* univariate over number fields (gr_factor on gr_poly) */
    for (iter = 0; iter < 20 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K, Pol;
        gr_ptr A, f, c, t;
        gr_vec_t fac;
        fmpz_vec_t exp;
        slong i, n, cyc, total;

        _fc0_nf(K, &cyc, state);
        gr_ctx_init_gr_poly(Pol, K);
        A = gr_heap_init(Pol);
        f = gr_heap_init(Pol);
        c = gr_heap_init(Pol);
        t = gr_heap_init(Pol);
        gr_vec_init(fac, 0, Pol);
        fmpz_vec_init(exp, 0);

        /* prod (x - r_i) (x^2 - s_i) */
        GR_MUST_SUCCEED(gr_poly_one(A, K));
        n = 1 + n_randint(state, 3);
        for (i = 0; i < n; i++)
        {
            GR_MUST_SUCCEED(gr_poly_randtest(f, state, 2, K));
            GR_MUST_SUCCEED(gr_poly_set_coeff_si(f, 1, 1, K));
            GR_MUST_SUCCEED(gr_mul(A, A, f, Pol));
        }
        if (cyc != 0)
        {
            /* x^n - 1 into n linear factors */
            GR_MUST_SUCCEED(gr_poly_zero(f, K));
            GR_MUST_SUCCEED(gr_poly_set_coeff_si(f, cyc, 1, K));
            GR_MUST_SUCCEED(gr_poly_set_coeff_si(f, 0, -1, K));
            GR_MUST_SUCCEED(gr_mul(A, A, f, Pol));
            n += cyc;
        }
        GR_MUST_SUCCEED(gr_poly_randtest(f, state, 3, K));
        if (((gr_poly_struct *) f)->length == 3)
        {
            GR_MUST_SUCCEED(gr_mul(A, A, f, Pol));
            n += 1;
        }

        if (gr_factor(c, fac, exp, A, 0, Pol) != GR_SUCCESS)
        {
            flint_printf("FAIL: univariate status\n");
            gr_ctx_println(Pol);
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_set(t, c, Pol));
        for (total = 0, i = 0; i < fac->length; i++)
        {
            GR_MUST_SUCCEED(gr_pow_fmpz(f, gr_vec_entry_srcptr(fac, i, Pol), exp->entries + i, Pol));
            GR_MUST_SUCCEED(gr_mul(t, t, f, Pol));
            total += fmpz_get_si(exp->entries + i);
        }
        if (gr_equal(t, A, Pol) != T_TRUE || total < n - (((gr_poly_struct *) f)->length == 3))
        {
            flint_printf("FAIL: univariate\n");
            gr_ctx_println(Pol);
            flint_printf("A = "); gr_println(A, Pol);
            flint_abort();
        }

        gr_vec_clear(fac, Pol);
        fmpz_vec_clear(exp);
        gr_heap_clear(A, Pol);
        gr_heap_clear(f, Pol);
        gr_heap_clear(c, Pol);
        gr_heap_clear(t, Pol);
        gr_ctx_clear(Pol);
        gr_ctx_clear(K);
    }

    /* univariate over the real algebraic numbers: x^4 + 1, x^3 - 2, x^2 + 1 */
    {
        gr_ctx_t R, Pol;
        gr_ptr A, c;
        gr_vec_t fac;
        fmpz_vec_t exp;
        slong k;
        static const slong expect[3] = {2, 2, 1};
        static const char * polys[3] = {"x^4+1", "x^3-2", "x^2+1"};

        gr_ctx_init_real_qqbar(R);
        gr_ctx_init_gr_poly(Pol, R);
        A = gr_heap_init(Pol);
        c = gr_heap_init(Pol);
        gr_vec_init(fac, 0, Pol);
        fmpz_vec_init(exp, 0);
        for (k = 0; k < 3; k++)
        {
            GR_MUST_SUCCEED(gr_set_str(A, polys[k], Pol));
            if (gr_factor(c, fac, exp, A, 0, Pol) != GR_SUCCESS || fac->length != expect[k])
            {
                flint_printf("FAIL: real qqbar, %s\n", polys[k]);
                flint_abort();
            }
        }
        gr_vec_clear(fac, Pol);
        fmpz_vec_clear(exp);
        gr_heap_clear(A, Pol);
        gr_heap_clear(c, Pol);
        gr_ctx_clear(Pol);
        gr_ctx_clear(R);
    }

    /* over qqbar: products of random polynomials (the factorization of
       the product that of the factors), and products of the conjugates of
       a polynomial over Q(sqrt(2), i), which is defined over Q */
    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t R;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f, g;
        slong i, n, which, count = 0, nvars = 2 + n_randint(state, 2);

        if (n_randint(state, 4) == 0)
            gr_ctx_init_real_qqbar(R);
        else
            gr_ctx_init_complex_qqbar(R);
        gr_mpoly_ctx_init(ctx, R, nvars, mpoly_ordering_randtest(state));
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(f, ctx);
        gr_mpoly_init(g, ctx);

        GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
        /* the factors over one field Q(g) of degree at most 4 (the norms
           over a compositum of degree 12 take seconds) */
        n = 1 + n_randint(state, 2);
        which = n_randint(state, 5);
        for (i = 0; i < n; i++)
        {
            _fc0_qqbar_rand(f, state, 2 + n_randint(state, 3), 2, which, ctx);
            if (gr_mpoly_total_degree_si(f, ctx) <= 0)
                continue;
            if (gr_ctx_is_algebraically_closed(R) != T_TRUE)
            {
                /* real coefficients */
                slong j;
                for (j = 0; j < f->length; j++)
                    qqbar_re((qqbar_ptr) f->coeffs + j, (qqbar_srcptr) f->coeffs + j);
                GR_MUST_SUCCEED(gr_mpoly_combine_like_terms(f, ctx));
                if (gr_mpoly_total_degree_si(f, ctx) <= 0)
                    continue;
            }
            count += _fc0_count(f, ctx);
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
        }

        if (_fc0_count(A, ctx) != count)
        {
            flint_printf("FAIL: qqbar, product\n");
            gr_ctx_println(ctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }

        if (gr_ctx_is_algebraically_closed(R) == T_TRUE)
        {
            /* f(sqrt(2), i) f(-sqrt(2), i) f(sqrt(2), -i) f(-sqrt(2), -i)
               with f = x_0 + sqrt(2) u + i v + 1 (u, v monomials in the
               other variables), which has 4 absolute factors */
            slong k;
            qqbar_t s2, im, t;
            ulong * e = flint_calloc(nvars, sizeof(ulong));

            qqbar_init(s2);
            qqbar_init(im);
            qqbar_init(t);
            GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
            for (k = 0; k < 4; k++)
            {
                slong j;
                qqbar_sqrt_ui(s2, 2);
                qqbar_i(im);
                if (k & 1) qqbar_neg(s2, s2);
                if (k & 2) qqbar_neg(im, im);
                GR_MUST_SUCCEED(gr_mpoly_one(f, ctx));
                for (j = 0; j < nvars; j++) e[j] = 0;
                e[0] = 1 + (iter % 2);
                qqbar_one(t);
                GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(f, t, e, ctx));
                for (j = 0; j < nvars; j++) e[j] = 0;
                e[1] = 1;
                GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(f, s2, e, ctx));
                for (j = 0; j < nvars; j++) e[j] = 0;
                e[nvars - 1] += 1 + (iter % 3 == 0);
                e[1] += (iter % 3 == 1);
                GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(f, im, e, ctx));
                GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));
            }
            if (_fc0_count(A, ctx) != 4)
            {
                flint_printf("FAIL: qqbar, conjugates\n");
                gr_ctx_println(ctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_abort();
            }
            qqbar_clear(s2);
            qqbar_clear(im);
            qqbar_clear(t);
            flint_free(e);
        }

        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(g, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(R);
    }

    /* fixed cases over qqbar: factors with coefficients in two fields
       (the primitive element of the compositum), and over the real
       algebraic numbers conjugate pairs of absolute factors */
    {
        gr_ctx_t R;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, f;
        slong real, count;

        for (real = 0; real < 2; real++)
        {
            if (real)
                gr_ctx_init_real_qqbar(R);
            else
                gr_ctx_init_complex_qqbar(R);
            gr_mpoly_ctx_init(ctx, R, 2, ORD_LEX);
            gr_mpoly_init(A, ctx);
            gr_mpoly_init(f, ctx);

            GR_MUST_SUCCEED(gr_mpoly_zero(A, ctx));
            GR_MUST_SUCCEED(gr_mpoly_zero(f, ctx));
            if (!real)
            {
                /* (x^2 + sqrt(2) y + 1) (x^3 + sqrt(3) y^2 + y + 2) */
                _fc0_add_term(A, 1, 0, 1, 2, 0, ctx);
                _fc0_add_term(A, 0, 1, 2, 0, 1, ctx);
                _fc0_add_term(A, 1, 0, 1, 0, 0, ctx);
                _fc0_add_term(f, 1, 0, 1, 3, 0, ctx);
                _fc0_add_term(f, 0, 1, 3, 0, 2, ctx);
                _fc0_add_term(f, 1, 0, 1, 0, 1, ctx);
                _fc0_add_term(f, 2, 0, 1, 0, 0, ctx);
            }
            else
            {
                /* (x^2 + (y + 1)^2) (x^2 - 2 y^3 + 3), with 3 absolute
                   factors */
                _fc0_add_term(A, 1, 0, 1, 2, 0, ctx);
                _fc0_add_term(A, 1, 0, 1, 0, 2, ctx);
                _fc0_add_term(A, 2, 0, 1, 0, 1, ctx);
                _fc0_add_term(A, 1, 0, 1, 0, 0, ctx);
                _fc0_add_term(f, 1, 0, 1, 2, 0, ctx);
                _fc0_add_term(f, -2, 0, 1, 0, 3, ctx);
                _fc0_add_term(f, 3, 0, 1, 0, 0, ctx);
            }
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, f, ctx));

            count = _fc0_count(A, ctx);
            if (count != 2)
            {
                flint_printf("FAIL: qqbar, fixed case, %wd factors\n", count);
                gr_ctx_println(ctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_abort();
            }

            gr_mpoly_clear(A, ctx);
            gr_mpoly_clear(f, ctx);
            gr_mpoly_ctx_clear(ctx);
            gr_ctx_clear(R);
        }
    }

    TEST_FUNCTION_END(state);
}

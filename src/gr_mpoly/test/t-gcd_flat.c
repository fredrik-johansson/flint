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
#include "fmpq.h"
#include "fmpq_poly.h"
#include "fmpz_mpoly_q.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/*
    Modular gcds over towers of gr_poly_quotient fields over Q and Q(t)
    (_gr_mpoly_gcd_flat), compared with the generic algorithms; with small
    primes, unlucky primes and points, reducible moduli modulo p and
    vanishing leading coefficients are frequent.
*/

static void
_gf_rand_elem(gr_ptr x, flint_rand_t state, gr_ctx_t K)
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
            _gf_rand_elem(c, state, B);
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

        fmpz_mpoly_init(t, mctx);
        fmpz_mpoly_q_set_si(q, (slong) n_randint(state, 7) - 3, mctx);
        fmpz_mpoly_gen(t, n_randint(state, mctx->minfo->nvars), mctx);
        if (n_randint(state, 2))
            fmpz_mpoly_mul(t, t, t, mctx);
        fmpz_mpoly_scalar_mul_si(t, t, (slong) n_randint(state, 5) - 2, mctx);
        fmpz_mpoly_add(fmpz_mpoly_q_numref(q), fmpz_mpoly_q_numref(q), t, mctx);
        if (n_randint(state, 4) == 0)
        {
            fmpz_mpoly_gen(fmpz_mpoly_q_denref(q), n_randint(state, mctx->minfo->nvars), mctx);
            fmpz_mpoly_add_si(fmpz_mpoly_q_denref(q), fmpz_mpoly_q_denref(q), 1 + n_randint(state, 2), mctx);
        }
        fmpz_mpoly_q_canonicalise(q, mctx);
        fmpz_mpoly_clear(t, mctx);
    }
    else if (K->which_ring == GR_CTX_NF)
    {
        gr_ctx_t Q;
        gr_ptr a, c;
        slong i;
        gr_ctx_init_fmpq(Q);
        a = gr_heap_init(K);
        c = gr_heap_init(Q);
        GR_MUST_SUCCEED(gr_gen(a, K));
        GR_MUST_SUCCEED(gr_zero(x, K));
        for (i = 0; i < 3; i++)
        {
            _gf_rand_elem(c, state, Q);
            GR_MUST_SUCCEED(gr_mul(x, x, a, K));
            GR_MUST_SUCCEED(gr_add_other(x, x, c, Q, K));
        }
        gr_heap_clear(a, K);
        gr_heap_clear(c, Q);
        gr_ctx_clear(Q);
    }
    else
    {
        fmpq_t c;
        fmpq_init(c);
        fmpz_set_si(fmpq_numref(c), (slong) n_randint(state, 21) - 10);
        fmpz_set_ui(fmpq_denref(c), 1 + n_randint(state, 3));
        fmpq_canonicalise(c);
        GR_MUST_SUCCEED(gr_set_fmpq(x, c, K));
        fmpq_clear(c);
    }
}

static void
_gf_rand(gr_mpoly_t A, flint_rand_t state, slong len, ulong deg, gr_mpoly_ctx_t ctx)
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
        _gf_rand_elem(c, state, K);
        GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(A, c, e, ctx));
    }
    gr_heap_clear(c, K);
    flint_free(e);
}

/* K = B[a]/(m), m = a^d - c (c given as a string over B) */
static void
_gf_quotient(gr_ctx_t K, gr_ctx_t B, slong d, const char * c, const char * name)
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

/* the fields: K[0] the base, K[depth] the field */
static slong
_gf_field(gr_ctx_struct * K, slong which)
{
    const char * tv[] = {"t"};

    switch (which)
    {
        case 0:
            gr_ctx_init_fmpq(K);
            _gf_quotient(K + 1, K, 2, "2", "a");
            return 1;
        case 1:
            gr_ctx_init_fmpq(K);
            _gf_quotient(K + 1, K, 3, "3/2", "a");
            return 1;
        case 2:
            gr_ctx_init_fmpq(K);
            _gf_quotient(K + 1, K, 2, "2", "a");
            _gf_quotient(K + 2, K + 1, 2, "3", "b");
            return 2;
        case 3:
            gr_ctx_init_fmpq(K);
            _gf_quotient(K + 1, K, 4, "-1", "a");
            return 1;
        case 4:
            gr_ctx_init_fmpz_mpoly_q(K, 1, ORD_LEX);
            GR_MUST_SUCCEED(gr_ctx_set_gen_names(K, tv));
            _gf_quotient(K + 1, K, 2, "t", "a");
            return 1;
        case 5:
            gr_ctx_init_fmpz_mpoly_q(K, 1, ORD_LEX);
            GR_MUST_SUCCEED(gr_ctx_set_gen_names(K, tv));
            _gf_quotient(K + 1, K, 3, "t/(t^2+1)", "a");
            return 1;
        case 6:
            gr_ctx_init_fmpz_mpoly_q(K, 1, ORD_LEX);
            GR_MUST_SUCCEED(gr_ctx_set_gen_names(K, tv));
            _gf_quotient(K + 1, K, 2, "t", "a");
            _gf_quotient(K + 2, K + 1, 2, "a + 1", "b");
            return 2;
        case 7:
            gr_ctx_init_fmpq(K);
            _gf_quotient(K + 1, K, 2, "-1", "a");
            _gf_quotient(K + 2, K + 1, 3, "a + 2", "b");
            return 2;
        case 8:
        case 9:
        case 10:
        case 11:
        {
            /* number fields (nf), also with non-monic defining polynomials:
               3a^2 - 5, a^4 + 1, a^3 - a - 1/2, a^6 + a^3 + 1 */
            static const slong pols[4][8] = {{3, -5, 0, 3}, {5, 1, 0, 0, 0, 1}, {4, -1, -2, 0, 2}, {7, 1, 0, 0, 1, 0, 0, 1}};
            fmpq_poly_t m;
            slong l;
            fmpq_poly_init(m);
            for (l = 0; l < pols[which - 8][0]; l++)
                fmpq_poly_set_coeff_si(m, l, pols[which - 8][1 + l]);
            gr_ctx_init_fmpq(K);
            gr_ctx_init_nf(K + 1, m);
            fmpq_poly_clear(m);
            return 1;
        }
        case 12:
            gr_ctx_init_fmpz_mpoly_q(K, 2, ORD_LEX);
            return 0;
        default:
            gr_ctx_init_fmpz_mpoly_q(K, 1, ORD_LEX);
            GR_MUST_SUCCEED(gr_ctx_set_gen_names(K, tv));
            return 0;
    }
}

TEST_FUNCTION_START(gr_mpoly_gcd_flat, state)
{
    slong iter;

    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        gr_ctx_struct K[3];
        gr_ctx_struct * F;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, G, A1, B1, g, abar, bbar, g2, t;
        gr_mpoly_flat_field_struct FF;
        slong depth, n, which, i;
        int status, small;

        which = n_randint(state, 14);
        depth = _gf_field(K, which);
        F = K + depth;
        small = n_randint(state, 2);
        _gr_mpoly_flat_gcd_prime_bits = small ? 10 + n_randint(state, 10) : 0;

        n = 1 + n_randint(state, 3);
        gr_mpoly_ctx_init(ctx, F, n, mpoly_ordering_randtest(state));
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(B, ctx);
        gr_mpoly_init(G, ctx);
        gr_mpoly_init(A1, ctx);
        gr_mpoly_init(B1, ctx);
        gr_mpoly_init(g, ctx);
        gr_mpoly_init(abar, ctx);
        gr_mpoly_init(bbar, ctx);
        gr_mpoly_init(g2, ctx);
        gr_mpoly_init(t, ctx);

        _gf_rand(G, state, 1 + n_randint(state, 4), 2, ctx);
        _gf_rand(A1, state, 1 + n_randint(state, 4), 2, ctx);
        _gf_rand(B1, state, 1 + n_randint(state, 4), 2, ctx);
        if (n_randint(state, 4) == 0)
            GR_MUST_SUCCEED(gr_mpoly_mul(A1, A1, B1, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(A, G, A1, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(B, G, B1, ctx));

        /* through the method */
        status = gr_mpoly_gcd_cofactors(g, abar, bbar, A, B, ctx);
        if (status != GR_SUCCESS)
        {
            flint_printf("FAIL: status %d\n", status);
            flint_abort();
        }

        GR_MUST_SUCCEED(gr_mpoly_mul(t, g, abar, ctx));
        if (gr_mpoly_equal(t, A, ctx) != T_TRUE)
        {
            flint_printf("FAIL: cofactor A (field %wd)\n", which);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_mpoly_mul(t, g, bbar, ctx));
        if (gr_mpoly_equal(t, B, ctx) != T_TRUE)
        {
            flint_printf("FAIL: cofactor B\n");
            flint_abort();
        }

        /* the generic gcd */
        GR_MUST_SUCCEED(gr_mpoly_gcd_cofactors_generic(g2, NULL, NULL, A, B, ctx));
        if (gr_mpoly_equal(g, g2, ctx) != T_TRUE)
        {
            flint_printf("FAIL: gcd (field %wd, small %d)\n", which, small);
            gr_ctx_println(F);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
            flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
            flint_printf("g2 = "); gr_mpoly_print_pretty(g2, ctx); flint_printf("\n");
            flint_abort();
        }

        /* the modular algorithm directly (it must succeed with the
           default primes) */
        if (depth >= 1 && F->which_ring != GR_CTX_NF && A->length > 0 && B->length > 0)
        {
            GR_MUST_SUCCEED(_gr_mpoly_flat_field_init(&FF, F, n));
            _gr_mpoly_flat_gcd_cutoffs = 0;
            status = _gr_mpoly_gcd_flat(g2, NULL, NULL, A, B, ctx, &FF);
            _gr_mpoly_flat_gcd_cutoffs = 1;
            _gr_mpoly_flat_field_clear(&FF);
            if ((status != GR_SUCCESS && !small) ||
                (status == GR_SUCCESS && gr_mpoly_equal(g, g2, ctx) != T_TRUE))
            {
                flint_printf("FAIL: modular (field %wd, small %d, status %d)\n", which, small, status);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
                flint_printf("g2 = "); gr_mpoly_print_pretty(g2, ctx); flint_printf("\n");
                flint_abort();
            }
        }

        /* univariate */
        if (n == 1)
        {
            gr_poly_t a, b, h, h2;
            slong sz = F->sizeof_elem;
            gr_poly_init(a, F);
            gr_poly_init(b, F);
            gr_poly_init(h, F);
            gr_poly_init(h2, F);
            for (i = 0; i < A->length; i++)
            {
                ulong e;
                gr_mpoly_get_term_exp_ui(&e, A, i, ctx);
                GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(a, e, GR_ENTRY(A->coeffs, i, sz), F));
            }
            for (i = 0; i < B->length; i++)
            {
                ulong e;
                gr_mpoly_get_term_exp_ui(&e, B, i, ctx);
                GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(b, e, GR_ENTRY(B->coeffs, i, sz), F));
            }
            GR_MUST_SUCCEED(gr_poly_gcd(h, a, b, F));
            GR_MUST_SUCCEED(gr_poly_gcd_wrapper((gr_method_poly_gcd_op) _gr_poly_gcd_generic, 1, h2, a, b, F));
            if (gr_poly_equal(h, h2, F) != T_TRUE)
            {
                flint_printf("FAIL: univariate (field %wd)\n", which);
                gr_poly_print(a, F); flint_printf("\n");
                gr_poly_print(b, F); flint_printf("\n");
                gr_poly_print(h, F); flint_printf("\n");
                gr_poly_print(h2, F); flint_printf("\n");
                flint_abort();
            }
            gr_poly_clear(a, F);
            gr_poly_clear(b, F);
            gr_poly_clear(h, F);
            gr_poly_clear(h2, F);
        }

        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(A1, ctx);
        gr_mpoly_clear(B1, ctx);
        gr_mpoly_clear(g, ctx);
        gr_mpoly_clear(abar, ctx);
        gr_mpoly_clear(bbar, ctx);
        gr_mpoly_clear(g2, ctx);
        gr_mpoly_clear(t, ctx);
        gr_mpoly_ctx_clear(ctx);
        for (i = depth; i >= 0; i--)
            gr_ctx_clear(K + i);
    }

    _gr_mpoly_flat_gcd_prime_bits = 0;

    TEST_FUNCTION_END(state);
}

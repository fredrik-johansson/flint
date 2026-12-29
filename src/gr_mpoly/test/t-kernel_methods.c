/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "gr_mpoly.h"

/* The GR_METHOD_MPOLY_* methods of a ring agree with the generic gr_mpoly
   code, with and without aliasing. */

#define KM_FAIL(msg)                                                       \
    do {                                                                \
        flint_printf("FAIL: %s\n", msg);                                \
        gr_ctx_println(cctx);                                           \
        gr_ctx_println(ctx);                                            \
        flint_printf("f = "); gr_mpoly_print_pretty(f, ctx); flint_printf("\n"); \
        flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n"); \
        flint_abort();                                                  \
    } while (0)

static void
_km_check_equal(const gr_mpoly_t a, const gr_mpoly_t b, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_assert_canonical(a, ctx);
    if (gr_mpoly_equal(a, b, ctx) == T_FALSE)
    {
        flint_printf("FAIL: results differ\n");
        gr_ctx_println(ctx);
        flint_printf("a = "); gr_mpoly_print_pretty(a, ctx); flint_printf("\n");
        flint_printf("b = "); gr_mpoly_print_pretty(b, ctx); flint_printf("\n");
        flint_abort();
    }
}

static void
_km_check_binary(gr_method_mpoly_binary_op op, gr_method_mpoly_binary_op ref,
    const gr_mpoly_t f, const gr_mpoly_t g, gr_ctx_t cctx, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t r, s, t;
    int status;

    gr_mpoly_init(r, ctx);
    gr_mpoly_init(s, ctx);
    gr_mpoly_init(t, ctx);

    status = ref(r, f, g, ctx);

    if (status == GR_SUCCESS)
    {
        if (op(s, f, g, ctx) != GR_SUCCESS)
            KM_FAIL("method failed where the generic code succeeded");
        _km_check_equal(s, r, ctx);

        /* aliasing of the output with each input */
        if (gr_mpoly_set(t, f, ctx) != GR_SUCCESS || op(t, t, g, ctx) != GR_SUCCESS)
            KM_FAIL("aliasing A = B");
        _km_check_equal(t, r, ctx);

        if (gr_mpoly_set(t, g, ctx) != GR_SUCCESS || op(t, f, t, ctx) != GR_SUCCESS)
            KM_FAIL("aliasing A = C");
        _km_check_equal(t, r, ctx);
    }

    /* B = C, and A = B = C */
    status = ref(r, f, f, ctx);
    if (status == GR_SUCCESS)
    {
        if (op(s, f, f, ctx) != GR_SUCCESS)
            KM_FAIL("method failed where the generic code succeeded (B = C)");
        _km_check_equal(s, r, ctx);

        if (gr_mpoly_set(t, f, ctx) != GR_SUCCESS || op(t, t, t, ctx) != GR_SUCCESS)
            KM_FAIL("aliasing A = B = C");
        _km_check_equal(t, r, ctx);
    }

    gr_mpoly_clear(r, ctx);
    gr_mpoly_clear(s, ctx);
    gr_mpoly_clear(t, ctx);
}

static void
_km_check_divides(const gr_mpoly_t f, const gr_mpoly_t g, int arbitrary, gr_ctx_t cctx, gr_mpoly_ctx_t ctx)
{
    gr_method_mpoly_binary_op op = GR_MPOLY_BINARY_OP(cctx, MPOLY_DIVIDES);
    gr_mpoly_t h, q, r, t;
    int s1, s2;

    gr_mpoly_init(h, ctx);
    gr_mpoly_init(q, ctx);
    gr_mpoly_init(r, ctx);
    gr_mpoly_init(t, ctx);

    /* exact quotients, then arbitrary ones */
    if (gr_mpoly_mul(h, f, g, ctx) == GR_SUCCESS)
    {
        s1 = gr_mpoly_divides(r, h, g, ctx);
        s2 = op(q, h, g, ctx);

        if (s1 != GR_UNABLE && s2 != GR_UNABLE && s1 != s2)
            KM_FAIL("divides: status differs from the generic code (exact)");
        if (s1 == GR_SUCCESS && s2 == GR_SUCCESS)
            _km_check_equal(q, r, ctx);
        if (s2 == GR_SUCCESS && gr_mpoly_mul(t, q, g, ctx) == GR_SUCCESS)
            _km_check_equal(t, h, ctx);

        /* aliasing */
        if (s2 == GR_SUCCESS)
        {
            if (gr_mpoly_set(t, h, ctx) != GR_SUCCESS || op(t, t, g, ctx) != GR_SUCCESS)
                KM_FAIL("divides: aliasing Q = A");
            _km_check_equal(t, q, ctx);

            if (gr_mpoly_set(t, g, ctx) != GR_SUCCESS || op(t, h, t, ctx) != GR_SUCCESS)
                KM_FAIL("divides: aliasing Q = B");
            _km_check_equal(t, q, ctx);
        }
    }

    /* An inexact division can take a very long time to fail when the
       exponents are large, so this is only done with small exponents. */
    if (arbitrary)
    {
        s1 = gr_mpoly_divides(r, f, g, ctx);
        s2 = op(q, f, g, ctx);

        if (s1 != GR_UNABLE && s2 != GR_UNABLE && s1 != s2)
            KM_FAIL("divides: status differs from the generic code");
        if (s1 == GR_SUCCESS && s2 == GR_SUCCESS)
            _km_check_equal(q, r, ctx);
        if (s2 == GR_SUCCESS && gr_mpoly_mul(t, q, g, ctx) == GR_SUCCESS)
            _km_check_equal(t, f, ctx);
    }

    gr_mpoly_clear(h, ctx);
    gr_mpoly_clear(q, ctx);
    gr_mpoly_clear(r, ctx);
    gr_mpoly_clear(t, ctx);
}

static void
_km_check_divrem(const gr_mpoly_t f, const gr_mpoly_t g, int arbitrary, gr_ctx_t cctx, gr_mpoly_ctx_t ctx)
{
    gr_method_mpoly_divrem_op op = GR_MPOLY_DIVREM_OP(cctx, MPOLY_DIVREM);
    gr_mpoly_t q1, r1, q2, r2, t;

    gr_mpoly_init(q1, ctx);
    gr_mpoly_init(r1, ctx);
    gr_mpoly_init(q2, ctx);
    gr_mpoly_init(r2, ctx);
    gr_mpoly_init(t, ctx);

    if (arbitrary && gr_mpoly_divrem(q1, r1, f, g, ctx) == GR_SUCCESS)
    {
        if (op(q2, r2, f, g, ctx) != GR_SUCCESS)
            KM_FAIL("divrem: method failed where the generic code succeeded");
        _km_check_equal(q2, q1, ctx);
        _km_check_equal(r2, r1, ctx);

        /* aliasing of the outputs with the inputs */
        if (gr_mpoly_set(t, f, ctx) != GR_SUCCESS || op(t, r2, t, g, ctx) != GR_SUCCESS)
            KM_FAIL("divrem: aliasing Q = A");
        _km_check_equal(t, q1, ctx);
        _km_check_equal(r2, r1, ctx);

        if (gr_mpoly_set(t, f, ctx) != GR_SUCCESS || op(q2, t, t, g, ctx) != GR_SUCCESS)
            KM_FAIL("divrem: aliasing R = A");
        _km_check_equal(q2, q1, ctx);
        _km_check_equal(t, r1, ctx);

        if (gr_mpoly_set(t, g, ctx) != GR_SUCCESS || op(t, r2, f, t, ctx) != GR_SUCCESS)
            KM_FAIL("divrem: aliasing Q = B");
        _km_check_equal(t, q1, ctx);
        _km_check_equal(r2, r1, ctx);

        if (gr_mpoly_set(t, g, ctx) != GR_SUCCESS || op(q2, t, f, t, ctx) != GR_SUCCESS)
            KM_FAIL("divrem: aliasing R = B");
        _km_check_equal(q2, q1, ctx);
        _km_check_equal(t, r1, ctx);
    }

    gr_mpoly_clear(q1, ctx);
    gr_mpoly_clear(r1, ctx);
    gr_mpoly_clear(q2, ctx);
    gr_mpoly_clear(r2, ctx);
    gr_mpoly_clear(t, ctx);
}

static void
_km_ring_init(gr_ctx_t cctx, flint_rand_t state)
{
    fmpz_t n;

    switch (n_randint(state, 7))
    {
        case 0:
            gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0));
            break;
        case 1:
            /* often composite, and sometimes 1 */
            gr_ctx_init_nmod(cctx, 1 + n_randtest(state) % (n_randint(state, 2) ? 100 : UWORD_MAX));
            break;
        case 2:
            gr_ctx_init_fmpz(cctx);
            break;
        case 3:
            fmpz_init(n);
            fmpz_randtest_unsigned(n, state, 200);
            fmpz_add_ui(n, n, 1);
            if (n_randint(state, 2))
                fmpz_nextprime(n, n, 0);
            gr_ctx_init_fmpz_mod(cctx, n);
            fmpz_clear(n);
            break;
        case 5:
            gr_ctx_init_fq_nmod_packed(cctx, n_randtest_prime(state, 0), 1 + n_randint(state, 4), "a");
            break;
        case 4:
            /* the generic defaults */
            gr_ctx_init_nmod8(cctx, n_randint(state, 255) + 1);
            break;
        default:
            if (n_randint(state, 2))
                gr_ctx_init_fq_nmod(cctx, n_randtest_prime(state, 0), 1 + n_randint(state, 4), "a");
            else
                gr_ctx_init_fmpq(cctx);
            break;
    }
}

TEST_FUNCTION_START(gr_mpoly_kernel_methods, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t f, g;
        slong len;
        flint_bitcnt_t ebits;
        int status;

        _km_ring_init(cctx, state);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, 5);

        gr_mpoly_init(f, ctx);
        gr_mpoly_init(g, ctx);

        len = n_randint(state, 2) ? 10 : 60;
        /* sometimes exponents wider than one word */
        ebits = n_randint(state, 8) ? 1 + n_randint(state, 8) : 1 + n_randint(state, 200);

        status = GR_SUCCESS;
        status |= gr_mpoly_randtest_bits(f, state, n_randint(state, len + 1), ebits, ctx);
        status |= gr_mpoly_randtest_bits(g, state, n_randint(state, len + 1), ebits, ctx);

        if (status == GR_SUCCESS)
        {
            _km_check_binary(GR_MPOLY_BINARY_OP(cctx, MPOLY_ADD), (gr_method_mpoly_binary_op) gr_mpoly_add_generic, f, g, cctx, ctx);
            _km_check_binary(GR_MPOLY_BINARY_OP(cctx, MPOLY_SUB), (gr_method_mpoly_binary_op) gr_mpoly_sub_generic, f, g, cctx, ctx);
            _km_check_binary(GR_MPOLY_BINARY_OP(cctx, MPOLY_MUL), (gr_method_mpoly_binary_op) gr_mpoly_mul_heap, f, g, cctx, ctx);
            _km_check_divides(f, g, ebits <= 8, cctx, ctx);
            _km_check_divrem(f, g, ebits <= 8, cctx, ctx);
        }

        gr_mpoly_clear(f, ctx);
        gr_mpoly_clear(g, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

#undef KM_FAIL

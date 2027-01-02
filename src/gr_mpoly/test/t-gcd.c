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

static void
_ring(gr_ctx_t cctx, flint_rand_t state)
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
            break;
        case 3:
            gr_ctx_init_nmod(cctx, n_randint(state, 2) ? 2 : 7);
            break;
        case 4:
            fmpz_init(p);
            fmpz_randprime(p, state, 70, 0);
            gr_ctx_init_fmpz_mod(cctx, p);
            GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
            fmpz_clear(p);
            break;
        case 5:
            gr_ctx_init_fq_nmod(cctx, n_randint(state, 2) ? 3 : 1048583, 1 + n_randint(state, 3), "a");
            break;
        default:
            gr_ctx_init_random(cctx, state);
    }
}

/* A (and B) with the variables other than those in keep evaluated at small
   integers */
static int
_keep_vars(gr_mpoly_t A, slong keep0, slong keep1, flint_rand_t state, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong v, nvars = GR_MPOLY_NVARS(ctx);
    gr_ptr c;
    int status = GR_SUCCESS;

    GR_TMP_INIT(c, cctx);
    for (v = 0; v < nvars; v++)
    {
        if (v == keep0 || v == keep1)
            continue;
        status |= gr_set_si(c, 1 + n_randint(state, 3), cctx);
        status |= gr_mpoly_evaluate_one(A, A, v, c, ctx);
    }
    GR_TMP_CLEAR(c, cctx);

    return status;
}

/* times a random term */
static int
_mul_term(gr_mpoly_t A, flint_rand_t state, flint_bitcnt_t ebits, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t M;
    int status;

    gr_mpoly_init(M, ctx);
    status = gr_mpoly_randtest_bits(M, state, 1, ebits, ctx);
    status |= gr_mpoly_mul(A, A, M, ctx);
    gr_mpoly_clear(M, ctx);

    return status;
}

static int
_large_field(gr_ctx_t cctx)
{
    fmpz_t q;
    int r;

    if (gr_ctx_is_finite(cctx) != T_TRUE || gr_ctx_is_field(cctx) != T_TRUE)
        return 0;
    fmpz_init(q);
    r = gr_ctx_cardinality_fmpz(q, cctx) == GR_SUCCESS && fmpz_cmp_ui(q, 10000) > 0;
    fmpz_clear(q);
    return r;
}

/* A = A (1 + c x0^i x1^j + x0 + x1) with i, j >= 64 random (in two
   variables, of large degree) */
static int
_mul_high(gr_mpoly_t A, flint_rand_t state, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = GR_MPOLY_NVARS(ctx);
    gr_mpoly_t F, T;
    ulong * e;
    gr_ptr c;
    int status = GR_SUCCESS;

    if (nvars < 2)
        return GR_SUCCESS;

    gr_mpoly_init(F, ctx);
    gr_mpoly_init(T, ctx);
    GR_TMP_INIT(c, cctx);
    e = flint_calloc(nvars, sizeof(ulong));

    status |= gr_mpoly_one(F, ctx);
    status |= gr_mpoly_gen(T, 0, ctx);
    status |= gr_mpoly_add(F, F, T, ctx);
    status |= gr_mpoly_gen(T, 1, ctx);
    status |= gr_mpoly_add(F, F, T, ctx);
    e[0] = 64 + n_randint(state, 40);
    e[1] = 64 + n_randint(state, 40);
    status |= gr_set_si(c, 1 + n_randint(state, 5), cctx);
    status |= gr_mpoly_set_coeff_scalar_ui(F, c, e, ctx);
    status |= gr_mpoly_mul(A, A, F, ctx);

    flint_free(e);
    GR_TMP_CLEAR(c, cctx);
    gr_mpoly_clear(F, ctx);
    gr_mpoly_clear(T, ctx);

    return status;
}

/* inputs for the special cases of the gcd algorithms */
static int
_shaped_inputs(gr_mpoly_t A, gr_mpoly_t B, flint_rand_t state, slong len,
                                        flint_bitcnt_t ebits, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx);
    gr_mpoly_t P;
    fmpz * shift, * stride;
    int status = GR_SUCCESS;

    gr_mpoly_init(P, ctx);
    status |= gr_mpoly_randtest_bits(A, state, len, ebits, ctx);
    status |= gr_mpoly_randtest_bits(B, state, len, ebits, ctx);
    status |= gr_mpoly_randtest_bits(P, state, 1 + n_randint(state, 4), ebits, ctx);

    switch (n_randint(state, 8))
    {
        case 7:     /* two variables of large degree, over a finite field
                       with enough points for Brown (elsewhere this is
                       too slow for a test) */
            if (!_large_field(GR_MPOLY_CCTX(ctx)))
            {
                status |= gr_mpoly_mul(A, A, P, ctx);
                status |= gr_mpoly_mul(B, B, P, ctx);
                break;
            }
            status |= _keep_vars(A, 0, 1, state, ctx);
            status |= _keep_vars(B, 0, 1, state, ctx);
            status |= _keep_vars(P, 0, 1, state, ctx);
            status |= _mul_high(P, state, ctx);
            status |= gr_mpoly_mul(A, A, P, ctx);
            status |= gr_mpoly_mul(B, B, P, ctx);
            break;
        case 6:     /* one univariate, with a common univariate factor */
            status |= _keep_vars(B, 0, -1, state, ctx);
            status |= _keep_vars(P, 0, -1, state, ctx);
            status |= gr_mpoly_mul(A, A, P, ctx);
            status |= gr_mpoly_mul(B, B, P, ctx);
            break;
        case 0:     /* monomial cofactors */
            status |= gr_mpoly_set(A, P, ctx);
            status |= gr_mpoly_set(B, P, ctx);
            break;
        case 1:     /* essential parts in disjoint variables */
            status |= _keep_vars(A, 0, -1, state, ctx);
            status |= _keep_vars(B, nvars > 1, -1, state, ctx);
            break;
        case 2:     /* univariate, with a common factor */
            status |= _keep_vars(A, 0, -1, state, ctx);
            status |= _keep_vars(B, 0, -1, state, ctx);
            status |= _keep_vars(P, 0, -1, state, ctx);
            status |= gr_mpoly_mul(A, A, P, ctx);
            status |= gr_mpoly_mul(B, B, P, ctx);
            break;
        case 3:     /* a variable of only one */
            status |= _keep_vars(B, 1, 2, state, ctx);
            status |= _keep_vars(P, 1, 2, state, ctx);
            status |= gr_mpoly_mul(A, A, P, ctx);
            status |= gr_mpoly_mul(B, B, P, ctx);
            break;
        case 4:     /* one divides the other */
            status |= gr_mpoly_mul(A, B, P, ctx);
            break;
        default:    /* a common factor */
            status |= gr_mpoly_mul(A, A, P, ctx);
            status |= gr_mpoly_mul(B, B, P, ctx);
    }

    status |= _mul_term(A, state, ebits, ctx);
    status |= _mul_term(B, state, ebits, ctx);
    if (n_randint(state, 2))
        gr_mpoly_swap(A, B, ctx);

    /* strides, and exponents beyond a word */
    if (n_randint(state, 3) == 0)
    {
        shift = _fmpz_vec_init(2 * nvars);
        stride = shift + nvars;
        for (j = 0; j < nvars; j++)
        {
            fmpz_set_ui(stride + j, 1 + n_randint(state, 3));
            if (n_randint(state, 4) == 0)
            {
                fmpz_one(shift + j);
                fmpz_mul_2exp(shift + j, shift + j, FLINT_BITS + n_randint(state, 10));
            }
            if (n_randint(state, 4) == 0)
                fmpz_mul_2exp(stride + j, stride + j, FLINT_BITS + n_randint(state, 10));
        }
        status |= gr_mpoly_inflate(A, A, shift, stride, ctx);
        if (n_randint(state, 2))
            for (j = 0; j < nvars; j++)
                fmpz_zero(shift + j);
        status |= gr_mpoly_inflate(B, B, shift, stride, ctx);
        _fmpz_vec_clear(shift, 2 * nvars);
    }

    gr_mpoly_clear(P, ctx);

    return status;
}

/* G = gcd(A, B) divides A and B with coprime cofactors, gcd(A C, B C) is
   the canonical associate of G C, the method agrees with the generic
   version, and outputs may alias inputs. */
/*
    Fixed inputs where a Zippel image of a proper divisor D of the gcd
    G = D (1 + y^3) has a smaller leading monomial than the exact images:
    D = t^5 + 1 + c y^3 with c = x - 1 (Brown's Zippel images, the first
    point x = 1) or c = the first prime of the multimodular algorithm
    (over Z). Both returned D with success.
*/
static int
_add_ui(gr_mpoly_t A, const gr_mpoly_t B, ulong c, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t C;
    int status;
    gr_mpoly_init(C, ctx);
    status = gr_mpoly_set_ui(C, c, ctx);
    status |= gr_mpoly_add(A, B, C, ctx);
    gr_mpoly_clear(C, ctx);
    return status;
}

static void
_gcd_zippel_divisor_regression(void)
{
    slong which, ord;

    for (which = 0; which < 7; which++)
    for (ord = 0; ord < 3; ord++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t x, t, y, D, U, T, G0, A, B, G, Q;
        slong nvars = (which == 6) ? 2 : 3;
        slong iy = nvars - 1, it = nvars - 2;
        int status = GR_SUCCESS;
        fmpz_t p;

        fmpz_init(p);
        switch (which)
        {
            case 0: gr_ctx_init_nmod(cctx, 101); break;
            case 1: gr_ctx_init_nmod(cctx, 1000003); break;
            case 2: gr_ctx_init_fmpz(cctx); break;
            case 3:
                fmpz_set_str(p, "170141183460469231731687303715884105727", 10);
                gr_ctx_init_fmpz_mod(cctx, p);
                break;
            case 4: gr_ctx_init_fq_nmod(cctx, 7, 6, "a"); break;
            case 5: gr_ctx_init_fmpq(cctx); break;
            default: gr_ctx_init_fmpz(cctx); break;
        }
        gr_mpoly_ctx_init(ctx, cctx, nvars, (ordering_t) ord);
        gr_mpoly_init(x, ctx); gr_mpoly_init(t, ctx); gr_mpoly_init(y, ctx);
        gr_mpoly_init(D, ctx); gr_mpoly_init(U, ctx); gr_mpoly_init(T, ctx);
        gr_mpoly_init(G0, ctx); gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx);
        gr_mpoly_init(G, ctx); gr_mpoly_init(Q, ctx);

        status |= gr_mpoly_gen(t, it, ctx);
        status |= gr_mpoly_gen(y, iy, ctx);
        if (nvars == 3)
        {
            status |= gr_mpoly_gen(x, 0, ctx);
            status |= _add_ui(T, x, 0, ctx);
            status |= gr_mpoly_set_si(G, -1, ctx);
            status |= gr_mpoly_add(T, T, G, ctx);
        }
        else
        {
            status |= gr_mpoly_zero(x, ctx);
            status |= gr_mpoly_set_ui(T, UWORD(4611686018427388039), ctx);
        }
        /* D = t^5 + 1 + c y^3, U = 1 + y^3 */
        status |= gr_mpoly_pow_ui(U, y, 3, ctx);
        status |= gr_mpoly_mul(D, T, U, ctx);
        status |= gr_mpoly_pow_ui(T, t, 5, ctx);
        status |= gr_mpoly_add(D, D, T, ctx);
        status |= _add_ui(D, D, 1, ctx);
        status |= _add_ui(U, U, 1, ctx);
        status |= gr_mpoly_mul(G0, D, U, ctx);
        /* A = G0 (t^2 + y^4 + x + 2), B = G0 (t^3 + y^5 + x y + 3) */
        status |= gr_mpoly_pow_ui(A, t, 2, ctx);
        status |= gr_mpoly_pow_ui(T, y, 4, ctx);
        status |= gr_mpoly_add(A, A, T, ctx);
        status |= gr_mpoly_add(A, A, x, ctx);
        status |= _add_ui(A, A, 2, ctx);
        status |= gr_mpoly_mul(A, A, G0, ctx);
        status |= gr_mpoly_pow_ui(B, t, 3, ctx);
        status |= gr_mpoly_pow_ui(T, y, 5, ctx);
        status |= gr_mpoly_add(B, B, T, ctx);
        status |= gr_mpoly_mul(T, x, y, ctx);
        status |= gr_mpoly_add(B, B, T, ctx);
        status |= _add_ui(B, B, 3, ctx);
        status |= gr_mpoly_mul(B, B, G0, ctx);
        if (status != GR_SUCCESS)
            flint_abort();

        status = gr_mpoly_gcd(G, A, B, ctx);
        if (status == GR_SUCCESS &&
            (G->length != G0->length ||
             gr_mpoly_divides(Q, G, G0, ctx) != GR_SUCCESS))
        {
            flint_printf("FAIL: gcd divisor regression (ring %wd, ordering %wd)\n", which, ord);
            flint_printf("G = "); GR_IGNORE(gr_mpoly_print_pretty(G, ctx)); flint_printf("\n");
            flint_printf("true = "); GR_IGNORE(gr_mpoly_print_pretty(G0, ctx)); flint_printf("\n");
            flint_abort();
        }

        gr_mpoly_clear(x, ctx); gr_mpoly_clear(t, ctx); gr_mpoly_clear(y, ctx);
        gr_mpoly_clear(D, ctx); gr_mpoly_clear(U, ctx); gr_mpoly_clear(T, ctx);
        gr_mpoly_clear(G0, ctx); gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(G, ctx); gr_mpoly_clear(Q, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
        fmpz_clear(p);
    }
}

TEST_FUNCTION_START(gr_mpoly_gcd, state)
{
    slong iter, tested = 0, hensel_ok, hensel_tried, sep_ok, sep_tried, bma_ok = 0, bma_tried = 0;

    _gcd_zippel_divisor_regression();

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, G, H, Abar, Bbar, T;
        int status = GR_SUCCESS, s2;
        slong len = 1 + n_randint(state, 6);
        flint_bitcnt_t ebits = 1 + n_randint(state, 3);

        _ring(cctx, state);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, 3);

        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(C, ctx);
        gr_mpoly_init(G, ctx); gr_mpoly_init(H, ctx);
        gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx); gr_mpoly_init(T, ctx);

        if (n_randint(state, 2))
        {
            status |= gr_mpoly_randtest_bits(A, state, len, ebits, ctx);
            status |= gr_mpoly_randtest_bits(B, state, len, ebits, ctx);
        }
        else
        {
            status |= _shaped_inputs(A, B, state, len, ebits, ctx);
        }
        status |= gr_mpoly_randtest_bits(C, state, 1 + n_randint(state, 4), ebits, ctx);
        if (n_randint(state, 8) == 0)
            status |= gr_mpoly_zero(n_randint(state, 2) ? A : B, ctx);

        s2 = gr_mpoly_gcd_cofactors(G, Abar, Bbar, A, B, ctx);

        if (status == GR_SUCCESS && s2 == GR_SUCCESS)
        {
            gr_mpoly_assert_canonical(G, ctx);
            gr_mpoly_assert_canonical(Abar, ctx);
            gr_mpoly_assert_canonical(Bbar, ctx);

            /* canonical */
            status |= gr_mpoly_canonical_associate(T, NULL, G, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(T, G, ctx) == T_FALSE)
            {
                flint_printf("FAIL: not canonical\n");
                gr_ctx_println(ctx);
                flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                flint_abort();
            }

            /* cofactors */
            status |= gr_mpoly_mul(T, Abar, G, ctx);
            status |= gr_mpoly_mul(H, Bbar, G, ctx);
            if (status == GR_SUCCESS && (gr_mpoly_equal(T, A, ctx) == T_FALSE || gr_mpoly_equal(H, B, ctx) == T_FALSE))
            {
                flint_printf("FAIL: cofactors\n");
                gr_ctx_println(ctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                flint_abort();
            }

            /* coprime cofactors */
            if (G->length > 0 && gr_mpoly_gcd(T, Abar, Bbar, ctx) == GR_SUCCESS &&
                    gr_mpoly_is_one(T, ctx) == T_FALSE)
            {
                flint_printf("FAIL: cofactors not coprime\n");
                gr_ctx_println(ctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                flint_printf("T = "); gr_mpoly_print_pretty(T, ctx); flint_printf("\n");
                flint_abort();
            }

            /* the generic version, with cofactors, aliasing A and Abar or B */
            {
                gr_mpoly_t U, V, W;
                int alias = n_randint(state, 3);
                gr_mpoly_init(U, ctx); gr_mpoly_init(V, ctx); gr_mpoly_init(W, ctx);
                status |= gr_mpoly_set(V, A, ctx);
                status |= gr_mpoly_set(W, B, ctx);
                if (alias == 0)
                    s2 = gr_mpoly_gcd_cofactors_generic(U, V, W, V, W, ctx);
                else if (alias == 1)
                    s2 = gr_mpoly_gcd_cofactors_generic(V, U, W, V, W, ctx);
                else
                    s2 = gr_mpoly_gcd_cofactors_generic(U, W, V, A, B, ctx);
                if (s2 == GR_SUCCESS)
                {
                    gr_mpoly_struct * g = (alias == 1) ? V : U;
                    gr_mpoly_struct * ab = (alias == 0) ? V : (alias == 1) ? U : W;
                    gr_mpoly_struct * bb = (alias == 2) ? V : W;
                    if (gr_mpoly_equal(g, G, ctx) == T_FALSE ||
                        gr_mpoly_equal(ab, Abar, ctx) == T_FALSE ||
                        gr_mpoly_equal(bb, Bbar, ctx) == T_FALSE)
                    {
                        flint_printf("FAIL: generic cofactors (alias %d)\n", alias);
                        gr_ctx_println(ctx);
                        flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                        flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                        flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                        flint_printf("g = "); gr_mpoly_print_pretty(g, ctx); flint_printf("\n");
                        flint_printf("Abar = "); gr_mpoly_print_pretty(Abar, ctx); flint_printf("\n");
                        flint_printf("abar = "); gr_mpoly_print_pretty(ab, ctx); flint_printf("\n");
                        flint_printf("Bbar = "); gr_mpoly_print_pretty(Bbar, ctx); flint_printf("\n");
                        flint_printf("bbar = "); gr_mpoly_print_pretty(bb, ctx); flint_printf("\n");
                        flint_abort();
                    }
                }
                gr_mpoly_clear(U, ctx); gr_mpoly_clear(V, ctx); gr_mpoly_clear(W, ctx);
            }

            /* the generic version */
            if (gr_mpoly_gcd_cofactors_generic(T, NULL, NULL, A, B, ctx) == GR_SUCCESS &&
                    gr_mpoly_equal(T, G, ctx) == T_FALSE)
            {
                flint_printf("FAIL: method and generic version differ\n");
                gr_ctx_println(ctx);
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                flint_printf("T = "); gr_mpoly_print_pretty(T, ctx); flint_printf("\n");
                flint_abort();
            }

            /* gcd(A C, B C) = canonical(G C) */
            status |= gr_mpoly_mul(T, A, C, ctx);
            status |= gr_mpoly_mul(H, B, C, ctx);
            if (status == GR_SUCCESS && gr_mpoly_gcd(T, T, H, ctx) == GR_SUCCESS)
            {
                status |= gr_mpoly_mul(H, G, C, ctx);
                status |= gr_mpoly_canonical_associate(H, NULL, H, ctx);
                if (status == GR_SUCCESS && gr_mpoly_equal(T, H, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: gcd(A C, B C)\n");
                    gr_ctx_println(ctx);
                    flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                    flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                    flint_printf("C = "); gr_mpoly_print_pretty(C, ctx); flint_printf("\n");
                    flint_printf("T = "); gr_mpoly_print_pretty(T, ctx); flint_printf("\n");
                    flint_printf("H = "); gr_mpoly_print_pretty(H, ctx); flint_printf("\n");
                    flint_abort();
                }
                tested++;
            }

            /* aliasing */
            status |= gr_mpoly_set(T, A, ctx);
            if (gr_mpoly_gcd(T, T, B, ctx) == GR_SUCCESS && gr_mpoly_equal(T, G, ctx) == T_FALSE)
            {
                flint_printf("FAIL: aliasing\n");
                flint_abort();
            }
        }

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(G, ctx); gr_mpoly_clear(H, ctx);
        gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx); gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    if (tested < 50 * flint_test_multiplier())
    {
        flint_printf("FAIL: only %wd nontrivial cases\n", tested);
        flint_abort();
    }

    /* over Z with large coefficients (the multimodular generic version):
       agrees with the method, with the cofactors, also when one input
       divides the other or the leading coefficients are negative */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, P, Q, C, G, H, Abar, Bbar, T;
        int status = GR_SUCCESS;
        slong k;

        gr_ctx_init_fmpz(cctx);
        gr_mpoly_ctx_init_rand(ctx, state, cctx, 5);
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(P, ctx);
        gr_mpoly_init(Q, ctx); gr_mpoly_init(C, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(H, ctx); gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx);
        gr_mpoly_init(T, ctx);

        status |= gr_mpoly_randtest_bound(C, state, 1 + n_randint(state, 10), 2 + n_randint(state, 5), ctx);
        status |= gr_mpoly_randtest_bound(P, state, 1 + n_randint(state, 10), 2 + n_randint(state, 5), ctx);
        status |= gr_mpoly_randtest_bound(Q, state, 1 + n_randint(state, 10), 2 + n_randint(state, 5), ctx);
        if (n_randint(state, 2))
        {
            for (k = 0; k < C->length; k++)
                fmpz_randtest_not_zero(((fmpz *) C->coeffs) + k, state, 150);
        }
        status |= gr_mpoly_mul(A, P, C, ctx);
        status |= gr_mpoly_mul(B, Q, C, ctx);
        if (n_randint(state, 3) == 0)
            status |= gr_mpoly_mul(B, A, Q, ctx);
        if (n_randint(state, 2))
            status |= gr_mpoly_neg(A, A, ctx);

        if (status == GR_SUCCESS &&
            gr_mpoly_gcd(G, A, B, ctx) == GR_SUCCESS &&
            gr_mpoly_gcd_cofactors_generic(H, Abar, Bbar, A, B, ctx) == GR_SUCCESS)
        {
            status |= gr_mpoly_mul(T, H, Abar, ctx);
            if (gr_mpoly_equal(G, H, ctx) == T_FALSE || gr_mpoly_equal(T, A, ctx) == T_FALSE ||
                gr_mpoly_mul(T, H, Bbar, ctx) != GR_SUCCESS || gr_mpoly_equal(T, B, ctx) == T_FALSE)
            {
                flint_printf("FAIL: over Z\n");
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                flint_printf("H = "); gr_mpoly_print_pretty(H, ctx); flint_printf("\n");
                flint_abort();
            }

            /* the BMA core directly (three or more variables) */
            if (_gr_mpoly_gcd_bma(H, Abar, Bbar, A, B, ctx) == GR_SUCCESS)
            {
                status |= gr_mpoly_mul(T, H, Abar, ctx);
                if (gr_mpoly_equal(G, H, ctx) == T_FALSE || gr_mpoly_equal(T, A, ctx) == T_FALSE ||
                    gr_mpoly_mul(T, H, Bbar, ctx) != GR_SUCCESS || gr_mpoly_equal(T, B, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: bma over Z\n");
                    flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                    flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                    flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                    flint_printf("H = "); gr_mpoly_print_pretty(H, ctx); flint_printf("\n");
                    flint_abort();
                }
                bma_ok++;
            }
            if (GR_MPOLY_NVARS(ctx) >= 3)
                bma_tried++;
        }

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(P, ctx);
        gr_mpoly_clear(Q, ctx); gr_mpoly_clear(C, ctx); gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(H, ctx); gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* the BMA core in 5 to 8 variables against the multimodular GCD (an
       independent algorithm; the dispatch may itself use the BMA core) */
    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, P, Q, C, G, H, Abar, Bbar, T;
        int status = GR_SUCCESS;

        gr_ctx_init_fmpz(cctx);
        gr_mpoly_ctx_init(ctx, cctx, 5 + n_randint(state, 4),
                            n_randint(state, 2) ? ORD_LEX : ORD_DEGREVLEX);
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(P, ctx);
        gr_mpoly_init(Q, ctx); gr_mpoly_init(C, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(H, ctx); gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx);
        gr_mpoly_init(T, ctx);

        status |= gr_mpoly_randtest_bound(C, state, 2 + n_randint(state, 12), 2 + n_randint(state, 7), ctx);
        status |= gr_mpoly_randtest_bound(P, state, 1 + n_randint(state, 12), 2 + n_randint(state, 7), ctx);
        status |= gr_mpoly_randtest_bound(Q, state, 1 + n_randint(state, 12), 2 + n_randint(state, 7), ctx);
        status |= gr_mpoly_mul(A, P, C, ctx);
        status |= gr_mpoly_mul(B, Q, C, ctx);

        if (status == GR_SUCCESS && A->length > 0 && B->length > 0 &&
            _gr_mpoly_gcd_multimod(G, NULL, NULL, A, B, ctx) == GR_SUCCESS &&
            _gr_mpoly_gcd_bma(H, Abar, Bbar, A, B, ctx) == GR_SUCCESS)
        {
            status |= gr_mpoly_mul(T, H, Abar, ctx);
            if (gr_mpoly_equal(G, H, ctx) == T_FALSE || gr_mpoly_equal(T, A, ctx) == T_FALSE ||
                gr_mpoly_mul(T, H, Bbar, ctx) != GR_SUCCESS || gr_mpoly_equal(T, B, ctx) == T_FALSE ||
                gr_mpoly_divides(T, H, C, ctx) != GR_SUCCESS)
            {
                flint_printf("FAIL: bma over Z against multimod\n");
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                flint_printf("H = "); gr_mpoly_print_pretty(H, ctx); flint_printf("\n");
                flint_abort();
            }
        }

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(P, ctx);
        gr_mpoly_clear(Q, ctx); gr_mpoly_clear(C, ctx); gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(H, ctx); gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* the BMA core in many variables, where the Kronecker range of the
       inputs does not fit in a word (the gcd alone, or a larger prime; the
       multiprecision phase) */
    for (iter = 0; iter < 8 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, P, Q, C, G, H, Abar, Bbar, T;
        int status = GR_SUCCESS;

        gr_ctx_init_fmpz(cctx);
        gr_mpoly_ctx_init(ctx, cctx, 20 + n_randint(state, 16), ORD_LEX);
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(P, ctx);
        gr_mpoly_init(Q, ctx); gr_mpoly_init(C, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(H, ctx); gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx);
        gr_mpoly_init(T, ctx);

        status |= gr_mpoly_randtest_bound(C, state, 1 + n_randint(state, 20), 2 + n_randint(state, 6), ctx);
        status |= gr_mpoly_randtest_bound(P, state, 1 + n_randint(state, 20), 2 + n_randint(state, 6), ctx);
        status |= gr_mpoly_randtest_bound(Q, state, 1 + n_randint(state, 20), 2 + n_randint(state, 6), ctx);
        status |= gr_mpoly_mul(A, P, C, ctx);
        status |= gr_mpoly_mul(B, Q, C, ctx);

        if (status == GR_SUCCESS && A->length > 0 && B->length > 0 &&
            gr_mpoly_gcd(G, A, B, ctx) == GR_SUCCESS &&
            _gr_mpoly_gcd_bma(H, Abar, Bbar, A, B, ctx) == GR_SUCCESS)
        {
            status |= gr_mpoly_mul(T, H, Abar, ctx);
            if (gr_mpoly_equal(G, H, ctx) == T_FALSE || gr_mpoly_equal(T, A, ctx) == T_FALSE ||
                gr_mpoly_mul(T, H, Bbar, ctx) != GR_SUCCESS || gr_mpoly_equal(T, B, ctx) == T_FALSE)
            {
                flint_printf("FAIL: bma over Z, many variables\n");
                flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                flint_abort();
            }
        }

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(P, ctx);
        gr_mpoly_clear(Q, ctx); gr_mpoly_clear(C, ctx); gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(H, ctx); gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    if (bma_ok < bma_tried / 2 || (flint_test_multiplier() >= 1 && bma_tried == 0))
    {
        flint_printf("FAIL: bma succeeded only %wd times of %wd\n", bma_ok, bma_tried);
        flint_abort();
    }

    hensel_ok = hensel_tried = sep_ok = sep_tried = 0;
    /* sparse gcds in 3 to 6 variables over finite fields (Zippel's images
       in the generic version): the gcd is a multiple of the common factor,
       divides both with the cofactors returned, and agrees with the method */
    for (iter = 0; iter < 120 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, F, P, Q, G, G2, Abar, Bbar, T;
        fmpz_t p;
        slong nvars = 3 + n_randint(state, 4);
        int status = GR_SUCCESS;

        switch (n_randint(state, 8))
        {
            case 5:     /* tiny prime fields: through an extension */
                gr_ctx_init_nmod(cctx, n_randint(state, 2) ? 2 : 3);
                break;
            case 6:     /* small prime powers: embedded in an extension */
                {
                    ulong pp = n_randint(state, 2) ? 2 : 3;
                    slong dd = 2 + n_randint(state, 2);
                    switch (n_randint(state, 3))
                    {
                        case 0: gr_ctx_init_fq_nmod_packed(cctx, pp, dd, "a"); break;
                        case 1: gr_ctx_init_fq_nmod(cctx, pp, dd, "a"); break;
                        default: gr_ctx_init_fq_zech(cctx, pp, dd, "a");
                    }
                }
                break;
            case 7:
                fmpz_init(p);
                fmpz_set_ui(p, 5);
                gr_ctx_init_fq(cctx, p, 2, "a");
                fmpz_clear(p);
                break;
            case 0:
                gr_ctx_init_nmod(cctx, n_randprime(state, 7 + n_randint(state, 6), 1));
                break;
            case 4:     /* small: unlucky points and wrong supports */
                gr_ctx_init_nmod(cctx, n_randprime(state, 5 + n_randint(state, 2), 1));
                break;
            case 1:
                gr_ctx_init_nmod(cctx, n_randprime(state, 20 + n_randint(state, FLINT_BITS - 21), 1));
                break;
            case 2:
                fmpz_init(p);
                fmpz_randprime(p, state, 70, 0);
                gr_ctx_init_fmpz_mod(cctx, p);
                GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));
                fmpz_clear(p);
                break;
            default:
                gr_ctx_init_fq_nmod(cctx, 1048583, 1 + n_randint(state, 3), "a");
        }
        gr_mpoly_ctx_init(ctx, cctx, nvars, n_randint(state, 3) == 0 ? ORD_DEGREVLEX : ORD_LEX);

        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(F, ctx);
        gr_mpoly_init(P, ctx); gr_mpoly_init(Q, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(G2, ctx); gr_mpoly_init(Abar, ctx); gr_mpoly_init(Bbar, ctx);
        gr_mpoly_init(T, ctx);

        status |= gr_mpoly_randtest_bits(F, state, 2 + n_randint(state, 8), 3, ctx);
        status |= gr_mpoly_randtest_bits(P, state, 2 + n_randint(state, 8), 3, ctx);
        status |= gr_mpoly_randtest_bits(Q, state, 2 + n_randint(state, 8), 3, ctx);
        status |= gr_mpoly_mul(A, F, P, ctx);
        status |= gr_mpoly_mul(B, F, Q, ctx);

        if (status == GR_SUCCESS && gr_mpoly_is_zero(A, ctx) == T_FALSE &&
            gr_mpoly_is_zero(B, ctx) == T_FALSE &&
            gr_mpoly_gcd_cofactors_generic(G, Abar, Bbar, A, B, ctx) == GR_SUCCESS)
        {
            status |= gr_mpoly_mul(T, G, Abar, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(T, A, ctx) == T_FALSE)
            {
                flint_printf("FAIL: sparse, A != G Abar\n");
                flint_abort();
            }
            status |= gr_mpoly_mul(T, G, Bbar, ctx);
            if (status == GR_SUCCESS && gr_mpoly_equal(T, B, ctx) == T_FALSE)
            {
                flint_printf("FAIL: sparse, B != G Bbar\n");
                flint_abort();
            }
            if (gr_mpoly_divides(T, G, F, ctx) == GR_DOMAIN)
            {
                flint_printf("FAIL: sparse, F does not divide G\n");
                flint_abort();
            }
            if (gr_mpoly_gcd(G2, A, B, ctx) == GR_SUCCESS && gr_mpoly_equal(G, G2, ctx) == T_FALSE)
            {
                flint_printf("FAIL: sparse, generic and method differ\n");
                gr_ctx_println(cctx);
                flint_abort();
            }

            /* Hensel lifting directly, possibly with valid degree bounds
               (those of G, or one more) */
            {
                slong * gb = NULL, v;
                int hs;
                if (n_randint(state, 2) && G->length > 0)
                {
                    gb = flint_malloc(GR_MPOLY_NVARS(ctx) * sizeof(slong));
                    gr_mpoly_degrees_si(gb, G, ctx);
                    for (v = 0; v < GR_MPOLY_NVARS(ctx); v++)
                        gb[v] = FLINT_MAX(gb[v], 0) + n_randint(state, 2);
                }
                hs = _gr_mpoly_gcd_hensel_bounded(G2, Abar, Bbar, A, B,
                                            n_randint(state, 2), gb, ctx);
                flint_free(gb);
                if (hs != GR_SUCCESS)
                    goto hensel_done;
            }
            {
                status |= gr_mpoly_mul(T, G2, Abar, ctx);
                if (status == GR_SUCCESS && gr_mpoly_equal(T, A, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: hensel, A != G Abar\n");
                    flint_abort();
                }
                status |= gr_mpoly_mul(T, G2, Bbar, ctx);
                if (status == GR_SUCCESS && gr_mpoly_equal(T, B, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: hensel, B != G Bbar\n");
                    flint_abort();
                }
                status |= gr_mpoly_canonical_associate(G2, NULL, G2, ctx);
                if (status == GR_SUCCESS && gr_mpoly_equal(G, G2, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: hensel and generic differ\n");
                    gr_ctx_println(cctx);
                    flint_abort();
                }
                hensel_ok++;
            }
hensel_done:
            hensel_tried++;

            /* separating terms directly (fields of at least 2^16 elements) */
            if (_gr_mpoly_gcd_separate(G2, Abar, Bbar, A, B, ctx) == GR_SUCCESS)
            {
                status |= gr_mpoly_mul(T, G2, Abar, ctx);
                if (status == GR_SUCCESS && gr_mpoly_equal(T, A, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: separate, A != G Abar\n");
                    flint_abort();
                }
                status |= gr_mpoly_mul(T, G2, Bbar, ctx);
                if (status == GR_SUCCESS && gr_mpoly_equal(T, B, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: separate, B != G Bbar\n");
                    flint_abort();
                }
                if (status == GR_SUCCESS && gr_mpoly_equal(G, G2, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: separate and generic differ\n");
                    gr_ctx_println(cctx);
                    flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
                    flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
                    flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                    flint_printf("G2 = "); gr_mpoly_print_pretty(G2, ctx); flint_printf("\n");
                    flint_abort();
                }
                sep_ok++;
            }
            {
                fmpz_t q;
                fmpz_init(q);
                if (gr_ctx_cardinality_fmpz(q, cctx) == GR_SUCCESS && fmpz_bits(q) > 16)
                    sep_tried++;
                fmpz_clear(q);
            }
        }

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(F, ctx);
        gr_mpoly_clear(P, ctx); gr_mpoly_clear(Q, ctx); gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(G2, ctx); gr_mpoly_clear(Abar, ctx); gr_mpoly_clear(Bbar, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    if (hensel_ok < hensel_tried / 4 || (flint_test_multiplier() >= 1 && hensel_tried == 0))
    {
        flint_printf("FAIL: hensel succeeded only %wd times of %wd\n", hensel_ok, hensel_tried);
        flint_abort();
    }

    if (sep_ok < sep_tried / 2 || (flint_test_multiplier() >= 1 && sep_tried == 0))
    {
        flint_printf("FAIL: separate succeeded only %wd times of %wd\n", sep_ok, sep_tried);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}

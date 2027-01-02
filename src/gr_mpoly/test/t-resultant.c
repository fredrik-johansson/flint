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
#include "gr_poly.h"
#include "gr_mpoly.h"

TEST_FUNCTION_START(gr_mpoly_resultant, state)
{
    slong iter;

    /* res(A B, C) = res(A, C) res(B, C); the generic algorithm agrees with
       the one over Z and Q */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, C, AB, R1, R2, R3;
        gr_mpoly_univar_t u, w;
        slong var;

        switch (n_randint(state, 3))
        {
            case 0: gr_ctx_init_fmpz(cctx); break;
            case 1: gr_ctx_init_fmpq(cctx); break;
            default: gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0));
        }
        gr_mpoly_ctx_init(ctx, cctx, 1 + n_randint(state, 3), mpoly_ordering_randtest(state));
        var = n_randint(state, GR_MPOLY_NVARS(ctx));

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(B, ctx);
        gr_mpoly_init(C, ctx);
        gr_mpoly_init(AB, ctx);
        gr_mpoly_init(R1, ctx);
        gr_mpoly_init(R2, ctx);
        gr_mpoly_init(R3, ctx);
        gr_mpoly_univar_init(u, ctx);
        gr_mpoly_univar_init(w, ctx);

        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(A, state, n_randint(state, 6), 4, ctx));
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(B, state, n_randint(state, 6), 4, ctx));
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(C, state, n_randint(state, 6), 4, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(AB, A, B, ctx));

        GR_MUST_SUCCEED(gr_mpoly_resultant(R1, A, C, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_resultant(R2, B, C, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(R1, R1, R2, ctx));
        GR_MUST_SUCCEED(gr_mpoly_resultant(R2, AB, C, var, ctx));

        GR_MUST_SUCCEED(gr_mpoly_to_univar(u, AB, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_to_univar(w, C, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_univar_resultant(R3, u, w, ctx));

        if (gr_mpoly_equal(R1, R2, ctx) != T_TRUE || gr_mpoly_equal(R2, R3, ctx) != T_TRUE ||
            gr_mpoly_degree_si(R2, var, ctx) > 0)
        {
            flint_printf("FAIL\n");
            gr_ctx_println(ctx);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
            flint_printf("C = "); gr_mpoly_print_pretty(C, ctx); flint_printf("\n");
            flint_printf("R1 = "); gr_mpoly_print_pretty(R1, ctx); flint_printf("\n");
            flint_printf("R2 = "); gr_mpoly_print_pretty(R2, ctx); flint_printf("\n");
            flint_printf("R3 = "); gr_mpoly_print_pretty(R3, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_mpoly_univar_clear(u, ctx);
        gr_mpoly_univar_clear(w, ctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(AB, ctx);
        gr_mpoly_clear(R1, ctx);
        gr_mpoly_clear(R2, ctx);
        gr_mpoly_clear(R3, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* the dense algorithm through Kronecker substitution agrees with the
       subresultants, over the rings where it applies, also over fields
       too small for it */
    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, R1, R2;
        gr_mpoly_univar_t u, w;
        slong var, nvars, e;
        int status;
        fmpz_t p;

        fmpz_init(p);
        switch (n_randint(state, 8))
        {
            case 0: gr_ctx_init_fmpz(cctx); break;
            case 1: GR_IGNORE(gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0))); break;
            case 2: fmpz_randprime(p, state, 70, 0); gr_ctx_init_fmpz_mod(cctx, p);
                    GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE)); break;
            case 3: gr_ctx_init_fq_nmod(cctx, n_randprime(state, 2 + n_randint(state, 6), 1), 1 + n_randint(state, 4), "a"); break;
            case 4: gr_ctx_init_fq_zech(cctx, n_randprime(state, 2 + n_randint(state, 3), 1), 1 + n_randint(state, 4), "a"); break;
            case 5: fmpz_randprime(p, state, 2 + n_randint(state, 70), 0); gr_ctx_init_fq(cctx, p, 1 + n_randint(state, 3), "a"); break;
            case 6: gr_ctx_init_fq_nmod(cctx, 2, 1 + n_randint(state, 3), "a"); break;
            default: GR_IGNORE(gr_ctx_init_nmod(cctx, n_randint(state, 2) ? 2 : 3)); break;
        }
        fmpz_clear(p);

        nvars = 1 + n_randint(state, 4);
        gr_mpoly_ctx_init(ctx, cctx, nvars, mpoly_ordering_randtest(state));
        var = n_randint(state, nvars);
        e = (nvars <= 2) ? 10 : (nvars == 3) ? 5 : 3;

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(B, ctx);
        gr_mpoly_init(R1, ctx);
        gr_mpoly_init(R2, ctx);
        gr_mpoly_univar_init(u, ctx);
        gr_mpoly_univar_init(w, ctx);

        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(A, state, n_randint(state, 25), 1 + n_randint(state, e), ctx));
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(B, state, n_randint(state, 25), 1 + n_randint(state, e), ctx));
        if (n_randint(state, 4) == 0)
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(R1, state, 20, 10, ctx));

        status = gr_mpoly_resultant_kronecker(R1, A, B, var, ctx);
        GR_MUST_SUCCEED(gr_mpoly_to_univar(u, A, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_to_univar(w, B, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_univar_resultant(R2, u, w, ctx));

        if ((status != GR_SUCCESS && status != GR_UNABLE) ||
            (status == GR_SUCCESS && (gr_mpoly_is_canonical(R1, ctx) != T_TRUE ||
                                      gr_mpoly_equal(R1, R2, ctx) != T_TRUE)))
        {
            flint_printf("FAIL: kronecker, status %d\n", status);
            gr_ctx_println(ctx);
            flint_printf("var = %wd\n", var);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("B = "); gr_mpoly_print_pretty(B, ctx); flint_printf("\n");
            flint_printf("R1 = "); gr_mpoly_print_pretty(R1, ctx); flint_printf("\n");
            flint_printf("R2 = "); gr_mpoly_print_pretty(R2, ctx); flint_printf("\n");
            flint_abort();
        }

        /* aliasing */
        if (n_randint(state, 2))
        {
            GR_MUST_SUCCEED(gr_mpoly_resultant(A, A, B, var, ctx));
            if (gr_mpoly_equal(A, R2, ctx) != T_TRUE)
            {
                flint_printf("FAIL: aliasing\n");
                flint_abort();
            }
        }

        gr_mpoly_univar_clear(u, ctx);
        gr_mpoly_univar_clear(w, ctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(R1, ctx);
        gr_mpoly_clear(R2, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* the discriminant through the resultant agrees with the subresultants
       of the univariate form, also in small characteristic (the
       derivative of lower degree) */
    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, D1, D2;
        gr_mpoly_univar_t u;
        slong var, nvars;
        int s1, s2;

        switch (n_randint(state, 5))
        {
            case 0: gr_ctx_init_fmpz(cctx); break;
            case 1: gr_ctx_init_fmpq(cctx); break;
            case 2: GR_IGNORE(gr_ctx_init_nmod(cctx, n_randint(state, 2) ? 2 : 3)); break;
            case 3: GR_IGNORE(gr_ctx_init_nmod(cctx, n_randtest_prime(state, 0))); break;
            default: gr_ctx_init_fq_nmod(cctx, n_randprime(state, 2 + n_randint(state, 4), 1), 1 + n_randint(state, 3), "a"); break;
        }

        nvars = 1 + n_randint(state, 3);
        gr_mpoly_ctx_init(ctx, cctx, nvars, mpoly_ordering_randtest(state));
        var = n_randint(state, nvars);

        gr_mpoly_init(A, ctx);
        gr_mpoly_init(D1, ctx);
        gr_mpoly_init(D2, ctx);
        gr_mpoly_univar_init(u, ctx);

        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(A, state, n_randint(state, 12), 1 + n_randint(state, 6), ctx));

        s1 = gr_mpoly_discriminant(D1, A, var, ctx);
        GR_MUST_SUCCEED(gr_mpoly_to_univar(u, A, var, ctx));
        s2 = gr_mpoly_univar_discriminant(D2, u, ctx);

        if (s1 != s2 && !(s1 == GR_DOMAIN && s2 == GR_UNABLE))
        {
            flint_printf("FAIL: discriminant status %d %d\n", s1, s2);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_abort();
        }
        if (s1 == GR_SUCCESS && gr_mpoly_equal(D1, D2, ctx) != T_TRUE)
        {
            flint_printf("FAIL: discriminant\n");
            gr_ctx_println(ctx);
            flint_printf("var = %wd\n", var);
            flint_printf("A = "); gr_mpoly_print_pretty(A, ctx); flint_printf("\n");
            flint_printf("D1 = "); gr_mpoly_print_pretty(D1, ctx); flint_printf("\n");
            flint_printf("D2 = "); gr_mpoly_print_pretty(D2, ctx); flint_printf("\n");
            flint_abort();
        }

        gr_mpoly_univar_clear(u, ctx);
        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(D1, ctx);
        gr_mpoly_clear(D2, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    /* rings that are not integral domains: univariate resultants agree
       with gr_poly_resultant (Sylvester determinants), the others are not
       computed (the subresultant algorithm is invalid there) */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t cctx;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, R;
        gr_poly_t a, b;
        gr_ptr r;
        slong var, nvars = 1 + n_randint(state, 3);
        int status = GR_SUCCESS;

        gr_ctx_init_nmod(cctx, 4 + 2 * n_randint(state, 6));
        gr_mpoly_ctx_init(ctx, cctx, nvars, (ordering_t) n_randint(state, 3));
        var = n_randint(state, nvars);
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(R, ctx);
        gr_poly_init(a, cctx); gr_poly_init(b, cctx);
        r = gr_heap_init(cctx);

        GR_MUST_SUCCEED(gr_poly_randtest(a, state, 1 + n_randint(state, 6), cctx));
        GR_MUST_SUCCEED(gr_poly_randtest(b, state, 1 + n_randint(state, 6), cctx));
        GR_MUST_SUCCEED(gr_mpoly_set_gr_poly(A, a, var, ctx));
        GR_MUST_SUCCEED(gr_mpoly_set_gr_poly(B, b, var, ctx));

        status = gr_mpoly_resultant(R, A, B, var, ctx);
        if (status == GR_SUCCESS)
        {
            GR_MUST_SUCCEED(gr_poly_resultant(r, a, b, cctx));
            GR_MUST_SUCCEED(gr_mpoly_set_scalar(A, r, ctx));
            if (gr_mpoly_equal(R, A, ctx) != T_TRUE)
            {
                flint_printf("FAIL: resultant over a non-domain\n");
                gr_ctx_println(cctx);
                flint_printf("a = "); GR_IGNORE(gr_poly_print(a, cctx)); flint_printf("\n");
                flint_printf("b = "); GR_IGNORE(gr_poly_print(b, cctx)); flint_printf("\n");
                flint_printf("R = "); GR_IGNORE(gr_mpoly_print_pretty(R, ctx)); flint_printf("\n");
                flint_abort();
            }
        }

        /* with a second variable: no answer rather than a wrong one */
        if (nvars >= 2)
        {
            GR_MUST_SUCCEED(gr_mpoly_gen(R, (var + 1) % nvars, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(R, R, B, ctx));
            GR_MUST_SUCCEED(gr_mpoly_add(B, B, R, ctx));
            status = gr_mpoly_resultant(R, A, B, var, ctx);
            if (status == GR_SUCCESS && gr_mpoly_degree_si(A, var, ctx) > 0 &&
                    gr_mpoly_degree_si(B, var, ctx) > 0)
            {
                flint_printf("FAIL: multivariate resultant over a non-domain\n");
                flint_abort();
            }
        }

        gr_heap_clear(r, cctx);
        gr_poly_clear(a, cctx); gr_poly_clear(b, cctx);
        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(R, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(cctx);
    }

    TEST_FUNCTION_END(state);
}

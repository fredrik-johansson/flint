/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Times gr_mpoly_gcd_cofactors_generic against the GCD method of the
    coefficient ring (the typed algorithms, where a kernel exists) on
    inputs of several shapes:

        common2, common3, common4   random A = P G, B = Q G in 2, 3 and 4
                                    variables with P, Q, G of few terms
        sparse5, sparse7, sparse4big  the same with 20, 30 and 40 terms in
                                    5, 7 and 4 variables
        univar                      a univariate gcd of degree 40 inputs,
                                    with monomial factors
        missing                     a variable of only A
        moncof                      cofactors that are monomials
        divides                     B divides A

    Output: one line per measurement, tab separated:
        ring  shape  generic_seconds  method_seconds
    A time of -1 means that the generic version gave up (GR_UNABLE) or
    exceeded the time limit of P_GCD_LIMIT seconds (default 2) on the first
    call. P_GCD_ONLY=substring restricts the runs to the lines
    "ring shape" containing the substring, and P_GCD_GENERIC_ONLY=1 skips
    the method. P_GCD_SEEDS=n runs n random instances of each shape (one
    by default), printing the instance number after the shape.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "profiler.h"
#include "fmpz.h"
#include "gr.h"
#include "gr_mpoly.h"

static double limit = 2.0;

static double
timegcd(int generic, gr_mpoly_t G, gr_mpoly_t A, gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    double best = 1e300;
    slong reps = 1, i;
    int r, status = GR_SUCCESS;
    timeit_t T;

    for (;;)
    {
        timeit_start(T);
        for (i = 0; i < reps; i++)
            status |= generic ? gr_mpoly_gcd_cofactors_generic(G, NULL, NULL, A, B, ctx)
                              : gr_mpoly_gcd(G, A, B, ctx);
        timeit_stop(T);
        if (status != GR_SUCCESS)
            return -1;
        if (reps == 1 && T->wall * 1e-3 > limit)
            return -1;
        if (T->wall > 50 || reps > 100000)
            break;
        reps *= 4;
    }

    for (r = 0; r < 3; r++)
    {
        timeit_start(T);
        for (i = 0; i < reps; i++)
            status |= generic ? gr_mpoly_gcd_cofactors_generic(G, NULL, NULL, A, B, ctx)
                              : gr_mpoly_gcd(G, A, B, ctx);
        timeit_stop(T);
        if (T->wall * 1e-3 / reps < best)
            best = T->wall * 1e-3 / reps;
    }

    return best;
}

/* the variables other than v0, v1 evaluated at small integers */
static void
keep_vars(gr_mpoly_t A, slong v0, slong v1, flint_rand_t st, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong v;
    gr_ptr c;

    GR_TMP_INIT(c, cctx);
    for (v = 0; v < GR_MPOLY_NVARS(ctx); v++)
    {
        if (v == v0 || v == v1)
            continue;
        GR_MUST_SUCCEED(gr_set_si(c, 2 + n_randint(st, 5), cctx));
        GR_MUST_SUCCEED(gr_mpoly_evaluate_one(A, A, v, c, ctx));
    }
    GR_TMP_CLEAR(c, cctx);
}

static void
rand_poly(gr_mpoly_t A, flint_rand_t st, slong len, ulong deg, gr_mpoly_ctx_t ctx)
{
    do {
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(A, st, len, deg + 1, ctx));
    } while (A->length < 2);
}

static void
make_shape(gr_mpoly_t A, gr_mpoly_t B, int shape, flint_rand_t st, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t P, Q, G;

    gr_mpoly_init(P, ctx);
    gr_mpoly_init(Q, ctx);
    gr_mpoly_init(G, ctx);

    if (shape == 3)
    {
        /* univariate */
        rand_poly(P, st, 20, 20, ctx);
        rand_poly(Q, st, 20, 20, ctx);
        rand_poly(G, st, 20, 20, ctx);
        keep_vars(P, 0, -1, st, ctx);
        keep_vars(Q, 0, -1, st, ctx);
        keep_vars(G, 0, -1, st, ctx);
    }
    else if (shape >= 7)
    {
        /* larger sparse: sparse5, sparse7, sparse4big */
        slong len = (shape == 7) ? 20 : (shape == 8) ? 30 : 40;
        ulong deg = (shape == 7) ? 6 : (shape == 8) ? 4 : 10;
        rand_poly(P, st, len, deg, ctx);
        rand_poly(Q, st, len, deg, ctx);
        rand_poly(G, st, len, deg, ctx);
    }
    else
    {
        rand_poly(P, st, 6, 4, ctx);
        rand_poly(Q, st, 6, 4, ctx);
        rand_poly(G, st, 6, 4, ctx);
    }

    if (shape == 4)
    {
        /* a variable (0) of only A */
        keep_vars(Q, 1, 2, st, ctx);
        keep_vars(G, 1, 2, st, ctx);
    }

    GR_MUST_SUCCEED(gr_mpoly_mul(A, P, G, ctx));
    GR_MUST_SUCCEED(gr_mpoly_mul(B, Q, G, ctx));

    if (shape == 5)
    {
        GR_MUST_SUCCEED(gr_mpoly_mul(A, G, P, ctx));
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(Q, st, 1, 5, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(B, A, Q, ctx));
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(Q, st, 1, 5, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(A, A, Q, ctx));
    }
    else if (shape == 6)
    {
        GR_MUST_SUCCEED(gr_mpoly_mul(B, B, P, ctx));
    }

    gr_mpoly_clear(P, ctx);
    gr_mpoly_clear(Q, ctx);
    gr_mpoly_clear(G, ctx);
}

int main(void)
{
    const char * shapes[] = {"common2", "common3", "common4", "univar", "missing", "moncof", "divides",
                             "sparse5", "sparse7", "sparse4big"};
    const char * rings[] = {"nmod62", "fmpz", "fmpq", "fmpz_mod100", "fq_nmod_packed(3^3)", "fq_zech(3^3)", "mpn_mod100",
                            "nmod3", "nmod17"};
    int ring, shape;
    flint_rand_t st;
    char * s, * only;
    int generic_only, nseeds, seed;
    char name[100];

    if ((s = getenv("P_GCD_LIMIT")) != NULL)
        limit = atof(s);
    only = getenv("P_GCD_ONLY");
    generic_only = (getenv("P_GCD_GENERIC_ONLY") != NULL);
    nseeds = (getenv("P_GCD_SEEDS") != NULL) ? atoi(getenv("P_GCD_SEEDS")) : 1;

    flint_rand_init(st);

    for (ring = 0; ring < 9; ring++)
    {
        gr_ctx_t cctx;
        fmpz_t p;

        fmpz_init(p);
        fmpz_set_str(p, "1267650600228229401496703205653", 10);   /* 2^100 + 277 */

        if (ring == 0) gr_ctx_init_nmod(cctx, UWORD(4611686018427388039));
        else if (ring == 1) gr_ctx_init_fmpz(cctx);
        else if (ring == 2) gr_ctx_init_fmpq(cctx);
        else if (ring == 3) { gr_ctx_init_fmpz_mod(cctx, p); GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE)); }
        else if (ring == 4)
        {
            /* P_GCD_FQ="p d" for another field (named fq_nmod_packed(3^3)) */
            ulong fp = 3, fd = 3;
            if ((s = getenv("P_GCD_FQ")) != NULL)
                sscanf(s, "%lu %lu", &fp, &fd);
            gr_ctx_init_fq_nmod_packed(cctx, fp, fd, "a");
        }
        else if (ring == 5) gr_ctx_init_fq_zech(cctx, 3, 3, "a");
        else if (ring == 6) { GR_MUST_SUCCEED(gr_ctx_init_mpn_mod(cctx, p)); GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE)); }
        else if (ring == 7) gr_ctx_init_nmod(cctx, 3);
        else
        {
            /* P_GCD_NMOD=n for another small modulus (named nmod17) */
            ulong n = 17;
            if ((s = getenv("P_GCD_NMOD")) != NULL)
                n = strtoul(s, NULL, 10);
            gr_ctx_init_nmod(cctx, n);
        }

        for (shape = 0; shape < 10; shape++)
        for (seed = 0; seed < nseeds; seed++)
        {
            gr_mpoly_ctx_t ctx;
            gr_mpoly_t A, B, G;
            slong nvars = (shape <= 2) ? shape + 2 : (shape == 7) ? 5 :
                          (shape == 8) ? 7 : (shape == 9) ? 4 : 3;
            double tg, tm;

            snprintf(name, sizeof(name), "%s %s", rings[ring], shapes[shape]);
            if (only != NULL && strstr(name, only) == NULL)
                continue;

            flint_rand_set_seed(st, 1 + shape + 1000 * seed, 1 + shape + 1000 * seed);

            gr_mpoly_ctx_init(ctx, cctx, nvars, ORD_LEX);
            gr_mpoly_init(A, ctx);
            gr_mpoly_init(B, ctx);
            gr_mpoly_init(G, ctx);

            make_shape(A, B, shape, st, ctx);
            tg = timegcd(1, G, A, B, ctx);
            tm = generic_only ? -1 : timegcd(0, G, A, B, ctx);

            if (nseeds == 1)
                flint_printf("%s\t%s\t%.3g\t%.3g\n", rings[ring], shapes[shape], tg, tm);
            else
                flint_printf("%s\t%s.%d\t%.3g\t%.3g\n", rings[ring], shapes[shape], seed, tg, tm);
            fflush(stdout);

            gr_mpoly_clear(A, ctx);
            gr_mpoly_clear(B, ctx);
            gr_mpoly_clear(G, ctx);
            gr_mpoly_ctx_clear(ctx);
        }

        gr_ctx_clear(cctx);
        fmpz_clear(p);
    }

    flint_rand_clear(st);

    return 0;
}

/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Times the BMA GCD over Z, _gr_mpoly_gcd_bma, against the multimodular
    _gr_mpoly_gcd_multimod, gr_mpoly_gcd_cofactors_generic and the method
    of the ring (the typed fmpz_mpoly_gcd) on inputs A = P G, B = Q G over
    Z of the shapes of p-gcd and p-gcd_separate:

        common3      3 variables, 6 terms of degree <= 4 each (as p-gcd)
        common4      4 variables, 6 terms of degree <= 4 each (as p-gcd)
        sparse5      5 variables, 20 terms of degree <= 6
        sparse7      7 variables, 30 terms of degree <= 4
        sparse4big   4 variables, 40 terms of degree <= 10
        sparse8      8 variables, G of 100 terms, P, Q of 30, degree <= 12
        sparse8g     8 variables, G of 400 terms, P, Q of 20, degree <= 15
        sparse12     12 variables, 50 terms of degree <= 6
        sparse16     16 variables, G of 200 terms, P, Q of 10, degree <= 8
        sparse24     24 variables, G of 100 terms, P, Q of 10, degree <= 3
        sparse32     32 variables, G of 200 terms, P, Q of 10, degree <= 2
        sparse32d3   32 variables, G of 100 terms, P, Q of 10, degree <= 3
                     (the Kronecker range of G beyond a word)


    All compute the cofactors. Output, tab separated:
        shape.seed  #A  #G  bma  multimod  generic  method  (seconds)
    -1 means GR_UNABLE or more than P_GCD_LIMIT seconds (default 5) on the
    first call. P_GCD_ONLY=substring restricts to the shapes containing
    it, P_GCD_SEEDS=n runs n instances (default 1).
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "profiler.h"
#include "fmpz.h"
#include "gr.h"
#include "gr_mpoly.h"

static double limit = 5.0;

static int
run(int which, gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            gr_mpoly_t A, gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    if (which == 0)
        return _gr_mpoly_gcd_bma(G, Abar, Bbar, A, B, ctx);
    else if (which == 1)
        return _gr_mpoly_gcd_multimod(G, Abar, Bbar, A, B, ctx);
    else if (which == 2)
        return gr_mpoly_gcd_cofactors_generic(G, Abar, Bbar, A, B, ctx);
    else
        return gr_mpoly_gcd_cofactors(G, Abar, Bbar, A, B, ctx);
}

/* the best of three timings (of enough repetitions) */
static double
timegcd(int which, gr_mpoly_t G, gr_mpoly_t A, gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    double best = 1e300;
    slong reps = 1, i;
    int r, status = GR_SUCCESS;
    gr_mpoly_t Abar, Bbar;
    timeit_t T;

    gr_mpoly_init(Abar, ctx);
    gr_mpoly_init(Bbar, ctx);

    for (;;)
    {
        timeit_start(T);
        for (i = 0; i < reps; i++)
            status |= run(which, G, Abar, Bbar, A, B, ctx);
        timeit_stop(T);
        if (status != GR_SUCCESS || (reps == 1 && T->wall * 1e-3 > limit))
        {
            best = -1;
            goto cleanup;
        }
        if (T->wall > 50 || reps > 100000)
            break;
        reps *= 4;
    }

    for (r = 0; r < 3; r++)
    {
        timeit_start(T);
        for (i = 0; i < reps; i++)
            status |= run(which, G, Abar, Bbar, A, B, ctx);
        timeit_stop(T);
        if (T->wall * 1e-3 / reps < best)
            best = T->wall * 1e-3 / reps;
    }

cleanup:
    gr_mpoly_clear(Abar, ctx);
    gr_mpoly_clear(Bbar, ctx);
    return best;
}

static void
rand_poly(gr_mpoly_t A, flint_rand_t st, slong len, ulong deg, gr_mpoly_ctx_t ctx)
{
    do {
        GR_MUST_SUCCEED(gr_mpoly_randtest_bound(A, st, len, deg + 1, ctx));
    } while (A->length < 2);
}

#define NSHAPES 12
static const char * shapes[NSHAPES] = {"common3", "common4", "sparse5", "sparse7", "sparse4big",
                    "sparse8", "sparse8g", "sparse12", "sparse16", "sparse24", "sparse32", "sparse32d3"};
static const slong shape_nvars[NSHAPES] = {3, 4, 5, 7, 4, 8, 8, 12, 16, 24, 32, 32};
static const slong shape_lenG[NSHAPES] = {6, 6, 20, 30, 40, 100, 400, 50, 200, 100, 200, 100};
static const slong shape_lenPQ[NSHAPES] = {6, 6, 20, 30, 40, 30, 20, 50, 10, 10, 10, 10};
static const ulong shape_deg[NSHAPES] = {4, 4, 6, 4, 10, 12, 15, 6, 8, 3, 2, 3};

int main(void)
{
    int shape, nseeds, seed;
    flint_rand_t st;
    gr_ctx_t cctx;
    char * s, * only;

    if ((s = getenv("P_GCD_LIMIT")) != NULL)
        limit = atof(s);
    only = getenv("P_GCD_ONLY");
    nseeds = (getenv("P_GCD_SEEDS") != NULL) ? atoi(getenv("P_GCD_SEEDS")) : 1;

    flint_rand_init(st);
    gr_ctx_init_fmpz(cctx);

    for (shape = 0; shape < NSHAPES; shape++)
    for (seed = 0; seed < nseeds; seed++)
    {
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, G, P, Q;
        double t[4];
        int w;

        if (only != NULL && strstr(shapes[shape], only) == NULL)
            continue;

        flint_rand_set_seed(st, 1 + shape + 1000 * seed, 1 + shape + 1000 * seed);

        gr_mpoly_ctx_init(ctx, cctx, shape_nvars[shape], ORD_LEX);
        gr_mpoly_init(A, ctx);
        gr_mpoly_init(B, ctx);
        gr_mpoly_init(G, ctx);
        gr_mpoly_init(P, ctx);
        gr_mpoly_init(Q, ctx);

        rand_poly(G, st, shape_lenG[shape], shape_deg[shape], ctx);
        rand_poly(P, st, shape_lenPQ[shape], shape_deg[shape], ctx);
        rand_poly(Q, st, shape_lenPQ[shape], shape_deg[shape], ctx);
        GR_MUST_SUCCEED(gr_mpoly_mul(A, P, G, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(B, Q, G, ctx));

        for (w = 0; w < 4; w++)
            t[w] = timegcd(w, G, A, B, ctx);

        flint_printf("%s.%d\t%wd\t%wd\t%.3g\t%.3g\t%.3g\t%.3g\n", shapes[shape], seed,
                A->length, G->length, t[0], t[1], t[2], t[3]);
        fflush(stdout);

        gr_mpoly_clear(A, ctx);
        gr_mpoly_clear(B, ctx);
        gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(P, ctx);
        gr_mpoly_clear(Q, ctx);
        gr_mpoly_ctx_clear(ctx);
    }

    gr_ctx_clear(cctx);
    flint_rand_clear(st);

    return 0;
}

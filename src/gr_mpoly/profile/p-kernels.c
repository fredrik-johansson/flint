/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Times the routed gr_mpoly arithmetic (add, mul, sqr, divides, exact
    division, divrem) over the rings with kernel methods (nmod with 62-bit
    and 10-bit moduli, fmpz, fmpz_mod with a 100-bit modulus) on random
    polynomials in three variables of 2 to 1000 terms. Compiled against two
    trees, it compares the kernels with the generic code.

    Output: one line per measurement, tab separated:
        ring  operation  length  seconds
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "profiler.h"
#include "fmpz.h"
#include "gr.h"
#include "gr_mpoly.h"

/* the exact product, divided by B for "divexact" */
static gr_mpoly_struct * R0;
static double timeop(int op, gr_mpoly_t R, gr_mpoly_t Q, gr_mpoly_t A, gr_mpoly_t B, gr_mpoly_t P, gr_mpoly_ctx_t ctx)
{
    double best = 1e300; slong reps = 1, i; int r;
    timeit_t T;
    for (;;)
    {
        timeit_start(T);
        for (i = 0; i < reps; i++)
        {
            int s = 0;
            if (op == 0) s = gr_mpoly_mul(R, A, B, ctx);
            else if (op == 1) s = gr_mpoly_add(R, A, B, ctx);
            else if (op == 2) s = gr_mpoly_divides(Q, P, B, ctx);
            else if (op == 3) s = gr_mpoly_divrem(Q, R, P, A, ctx);
            else if (op == 5) s = gr_mpoly_divides(Q, R0, B, ctx);
            else s = gr_mpoly_sqr(R, A, ctx);
            (void) s;
        }
        timeit_stop(T);
        if (T->wall > 50 || reps > 1000000) break;
        reps *= 4;
    }
    for (r = 0; r < 3; r++)
    {
        timeit_start(T);
        for (i = 0; i < reps; i++)
        {
            int s = 0;
            if (op == 0) s = gr_mpoly_mul(R, A, B, ctx);
            else if (op == 1) s = gr_mpoly_add(R, A, B, ctx);
            else if (op == 2) s = gr_mpoly_divides(Q, P, B, ctx);
            else if (op == 3) s = gr_mpoly_divrem(Q, R, P, A, ctx);
            else if (op == 5) s = gr_mpoly_divides(Q, R0, B, ctx);
            else s = gr_mpoly_sqr(R, A, ctx);
            (void) s;
        }
        timeit_stop(T);
        if (T->wall * 1e-3 / reps < best) best = T->wall * 1e-3 / reps;
    }
    return best;
}

int main(void)
{
    const char * opn[] = {"mul", "add", "divides", "divrem", "sqr", "divexact"};
    slong lens[] = {2, 8, 40, 200, 1000};
    int ring, li, op;
    flint_rand_t st;
    flint_rand_init(st);
    for (ring = 0; ring < 4; ring++)
    {
        gr_ctx_t cctx; gr_mpoly_ctx_t ctx; fmpz_t m;
        const char * rn;
        fmpz_init(m);
        if (ring == 0) { gr_ctx_init_nmod(cctx, UWORD(4611686018427388039)); rn = "nmod62"; }
        else if (ring == 1) { gr_ctx_init_nmod(cctx, 1021); rn = "nmod10"; }
        else if (ring == 2) { gr_ctx_init_fmpz(cctx); rn = "fmpz"; }
        else { fmpz_set_str(m, "1267650600228229401496703205653", 10); gr_ctx_init_fmpz_mod(cctx, m); rn = "fmpz_mod100"; }
        gr_mpoly_ctx_init(ctx, cctx, 3, ORD_DEGREVLEX);
        for (li = 0; li < 5; li++)
        {
            gr_mpoly_t A, B, P, Q, R;
            gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(P, ctx); gr_mpoly_init(Q, ctx); gr_mpoly_init(R, ctx);
            flint_rand_set_seed(st, 1 + li, 2 + li);
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(A, st, lens[li], 4 + lens[li] / 20, ctx));
            GR_MUST_SUCCEED(gr_mpoly_randtest_bound(B, st, lens[li], 4 + lens[li] / 20, ctx));
            if (B->length == 0) GR_MUST_SUCCEED(gr_mpoly_one(B, ctx));
            if (A->length == 0) GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(P, A, B, ctx));
            R0 = flint_malloc(sizeof(gr_mpoly_struct));
            gr_mpoly_init(R0, ctx);
            GR_MUST_SUCCEED(gr_mpoly_set(R0, P, ctx));
            GR_MUST_SUCCEED(gr_mpoly_add(P, P, A, ctx));
            for (op = 0; op < 6; op++)
            {
                if (ring == 2 && op == 3) continue;
                printf("%s\t%s\tlen%ld\t%.4e\n", rn, opn[op], lens[li], timeop(op, R, Q, A, B, P, ctx));
            }
            gr_mpoly_clear(R0, ctx); flint_free(R0);
            gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(P, ctx); gr_mpoly_clear(Q, ctx); gr_mpoly_clear(R, ctx);
        }
        gr_mpoly_ctx_clear(ctx); gr_ctx_clear(cctx); fmpz_clear(m);
    }
    return 0;
}

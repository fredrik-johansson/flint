/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Times the typed GCDs (nmod_mpoly with a 62-bit prime, fmpz_mpoly,
    fmpz_mod_mpoly with a 100-bit prime, fq_nmod_mpoly over GF(1048583^3)),
    with and without cofactors, on small inputs in three variables of the
    shapes that the reductions of _gr_mpoly_gcd_cofactors_reduce handle:
    a single term, monomial cofactors, a univariate gcd, a variable of only
    one input, essential parts in disjoint variables, a common factor (the
    core), a divisor (the core's trial division), strides, and one input
    univariate (the univariate divisor). Compiled against two trees, it
    compares the per-call overhead of the shared dispatch.

    Output: one line per measurement, tab separated:
        ring  operation  shape  seconds
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "profiler.h"
#include "fmpz.h"
#include "nmod_mpoly.h"
#include "fmpz_mpoly.h"
#include "fmpz_mod_mpoly.h"
#include "fq_nmod_mpoly.h"

static double bestof(void (*f)(void *), void * arg)
{
    double best = 1e300; slong reps = 1, i; int r; timeit_t T;
    for (;;) { timeit_start(T); for (i = 0; i < reps; i++) f(arg); timeit_stop(T); if (T->wall > 30) break; reps *= 4; }
    for (r = 0; r < 5; r++) { timeit_start(T); for (i = 0; i < reps; i++) f(arg); timeit_stop(T); if (T->wall * 1e-3 / reps < best) best = T->wall * 1e-3 / reps; }
    return best;
}

typedef struct { nmod_mpoly_struct * G, * Ab, * Bb, * A, * B; nmod_mpoly_ctx_struct * ctx; int cof; } nargs;
static void nrun(void * v) { nargs * a = v; if (a->cof) nmod_mpoly_gcd_cofactors(a->G, a->Ab, a->Bb, a->A, a->B, a->ctx); else nmod_mpoly_gcd(a->G, a->A, a->B, a->ctx); }
typedef struct { fmpz_mpoly_struct * G, * Ab, * Bb, * A, * B; fmpz_mpoly_ctx_struct * ctx; int cof; } zargs;
static void zrun(void * v) { zargs * a = v; if (a->cof) fmpz_mpoly_gcd_cofactors(a->G, a->Ab, a->Bb, a->A, a->B, a->ctx); else fmpz_mpoly_gcd(a->G, a->A, a->B, a->ctx); }

typedef struct { fmpz_mod_mpoly_struct * G, * Ab, * Bb, * A, * B; fmpz_mod_mpoly_ctx_struct * ctx; int cof; } margs;
static void mrun(void * v) { margs * a = v; if (a->cof) fmpz_mod_mpoly_gcd_cofactors(a->G, a->Ab, a->Bb, a->A, a->B, a->ctx); else fmpz_mod_mpoly_gcd(a->G, a->A, a->B, a->ctx); }
typedef struct { fq_nmod_mpoly_struct * G, * Ab, * Bb, * A, * B; fq_nmod_mpoly_ctx_struct * ctx; int cof; } qargs;
static void qrun(void * v) { qargs * a = v; if (a->cof) fq_nmod_mpoly_gcd_cofactors(a->G, a->Ab, a->Bb, a->A, a->B, a->ctx); else fq_nmod_mpoly_gcd(a->G, a->A, a->B, a->ctx); }

static const char * shapes[] = {"term", "moncof", "univar", "missing", "disjoint", "common", "divides", "stride", "uvdiv"};

int main(void)
{
    slong shape;

    for (shape = 0; shape < 9; shape++)
    {
        nmod_mpoly_ctx_t ctx;
        nmod_mpoly_t A, B, G, Ab, Bb;
        fmpz_mpoly_ctx_t zctx;
        fmpz_mpoly_t zA, zB, zG, zAb, zBb;
        const char * vars[] = {"x", "y", "z"};
        nargs na; zargs za;
        double t1, t2, t3, t4;

        nmod_mpoly_ctx_init(ctx, 3, ORD_DEGREVLEX, UWORD(4611686018427388039));
        fmpz_mpoly_ctx_init(zctx, 3, ORD_DEGREVLEX);
        nmod_mpoly_init(A, ctx); nmod_mpoly_init(B, ctx); nmod_mpoly_init(G, ctx); nmod_mpoly_init(Ab, ctx); nmod_mpoly_init(Bb, ctx);
        fmpz_mpoly_init(zA, zctx); fmpz_mpoly_init(zB, zctx); fmpz_mpoly_init(zG, zctx); fmpz_mpoly_init(zAb, zctx); fmpz_mpoly_init(zBb, zctx);

        switch (shape)
        {
            case 0: nmod_mpoly_set_str_pretty(A, "3*x^2*y+5*x*y^3*z+7*x^4+y*z^2+x*y*z", vars, ctx);
                    nmod_mpoly_set_str_pretty(B, "11*x*y^2*z", vars, ctx); break;
            case 1: nmod_mpoly_set_str_pretty(A, "x^2*y*(3*x+5*y*z+7*z^2+x*y+1)", vars, ctx);
                    nmod_mpoly_set_str_pretty(B, "4*x*z^3*(3*x+5*y*z+7*z^2+x*y+1)", vars, ctx); break;
            case 2: nmod_mpoly_set_str_pretty(A, "y^2*z*(x^3+2*x+1)*(x^2+3)", vars, ctx);
                    nmod_mpoly_set_str_pretty(B, "y*z^2*(x^3+2*x+1)*(x^4+x+5)", vars, ctx); break;
            case 3: nmod_mpoly_set_str_pretty(A, "(x^2+y+z)*(x*y+3)*(z+1)", vars, ctx);
                    nmod_mpoly_set_str_pretty(B, "(y^2+z)*(z+1)*(y+2)", vars, ctx); break;
            case 4: nmod_mpoly_set_str_pretty(A, "x^2*(y^2+y+3)", vars, ctx);
                    nmod_mpoly_set_str_pretty(B, "x*(z^3+2*z+1)", vars, ctx); break;
            case 5: nmod_mpoly_set_str_pretty(A, "(x+y+z+1)*(x*y+z^2+2)", vars, ctx);
                    nmod_mpoly_set_str_pretty(B, "(x+y+z+1)*(x*z+y^2+3)", vars, ctx); break;
            case 6: nmod_mpoly_set_str_pretty(A, "(x+y+z+1)*(x*y+z^2+2)", vars, ctx);
                    nmod_mpoly_set_str_pretty(B, "(x+y+z+1)", vars, ctx); break;
            case 8: nmod_mpoly_set_str_pretty(A, "(x^3+2*x+1)*(x*y+z^2+2*x^2*z+y^3+1)", vars, ctx);
                    nmod_mpoly_set_str_pretty(B, "y*z*(x^3+2*x+1)*(x^2+5)", vars, ctx); break;
            default: nmod_mpoly_set_str_pretty(A, "(x^1000+y^2+z+1)*(x^2000*y+z^4+2)", vars, ctx);
                    nmod_mpoly_set_str_pretty(B, "(x^1000+y^2+z+1)*(x^3000*z^2+y^4+3)", vars, ctx); break;
        }
        /* the same over Z */
        {
            char * s = nmod_mpoly_get_str_pretty(A, vars, ctx); fmpz_mpoly_set_str_pretty(zA, s, vars, zctx); flint_free(s);
            s = nmod_mpoly_get_str_pretty(B, vars, ctx); fmpz_mpoly_set_str_pretty(zB, s, vars, zctx); flint_free(s);
        }

        na.G = G; na.Ab = Ab; na.Bb = Bb; na.A = A; na.B = B; na.ctx = ctx;
        za.G = zG; za.Ab = zAb; za.Bb = zBb; za.A = zA; za.B = zB; za.ctx = zctx;
        na.cof = 0; t1 = bestof(nrun, &na);
        na.cof = 1; t2 = bestof(nrun, &na);
        za.cof = 0; t3 = bestof(zrun, &za);
        za.cof = 1; t4 = bestof(zrun, &za);
        flint_printf("nmod\tgcd\t%s\t%.4g\n", shapes[shape], t1);
        flint_printf("nmod\tgcd_cof\t%s\t%.4g\n", shapes[shape], t2);
        flint_printf("fmpz\tgcd\t%s\t%.4g\n", shapes[shape], t3);
        flint_printf("fmpz\tgcd_cof\t%s\t%.4g\n", shapes[shape], t4);
        flint_printf("# %s %wd %wd %wd\n", shapes[shape], G->length, Ab->length, zG->length);
        {
            fmpz_t p; fmpz_mod_mpoly_ctx_t mctx; fmpz_mod_mpoly_t mA, mB, mG, mAb, mBb; margs ma;
            fq_nmod_mpoly_ctx_t qctx; fq_nmod_mpoly_t qA, qB, qG, qAb, qBb; qargs qa;
            char * sa = nmod_mpoly_get_str_pretty(A, vars, ctx), * sb = nmod_mpoly_get_str_pretty(B, vars, ctx);
            fmpz_init(p); fmpz_set_str(p, "1267650600228229401496703205653", 10);
            fmpz_mod_mpoly_ctx_init(mctx, 3, ORD_DEGREVLEX, p);
            fmpz_mod_mpoly_init(mA, mctx); fmpz_mod_mpoly_init(mB, mctx); fmpz_mod_mpoly_init(mG, mctx); fmpz_mod_mpoly_init(mAb, mctx); fmpz_mod_mpoly_init(mBb, mctx);
            fmpz_mod_mpoly_set_str_pretty(mA, sa, vars, mctx); fmpz_mod_mpoly_set_str_pretty(mB, sb, vars, mctx);
            ma.G = mG; ma.Ab = mAb; ma.Bb = mBb; ma.A = mA; ma.B = mB; ma.ctx = mctx;
            ma.cof = 0; flint_printf("fmpz_mod\tgcd\t%s\t%.4g\n", shapes[shape], bestof(mrun, &ma));
            ma.cof = 1; flint_printf("fmpz_mod\tgcd_cof\t%s\t%.4g\n", shapes[shape], bestof(mrun, &ma));
            fq_nmod_mpoly_ctx_init_deg(qctx, 3, ORD_DEGREVLEX, 1048583, 3);
            fq_nmod_mpoly_init(qA, qctx); fq_nmod_mpoly_init(qB, qctx); fq_nmod_mpoly_init(qG, qctx); fq_nmod_mpoly_init(qAb, qctx); fq_nmod_mpoly_init(qBb, qctx);
            fq_nmod_mpoly_set_str_pretty(qA, sa, vars, qctx); fq_nmod_mpoly_set_str_pretty(qB, sb, vars, qctx);
            qa.G = qG; qa.Ab = qAb; qa.Bb = qBb; qa.A = qA; qa.B = qB; qa.ctx = qctx;
            qa.cof = 0; flint_printf("fq_nmod\tgcd\t%s\t%.4g\n", shapes[shape], bestof(qrun, &qa));
            qa.cof = 1; flint_printf("fq_nmod\tgcd_cof\t%s\t%.4g\n", shapes[shape], bestof(qrun, &qa));
            fmpz_mod_mpoly_clear(mA, mctx); fmpz_mod_mpoly_clear(mB, mctx); fmpz_mod_mpoly_clear(mG, mctx); fmpz_mod_mpoly_clear(mAb, mctx); fmpz_mod_mpoly_clear(mBb, mctx);
            fmpz_mod_mpoly_ctx_clear(mctx);
            fq_nmod_mpoly_clear(qA, qctx); fq_nmod_mpoly_clear(qB, qctx); fq_nmod_mpoly_clear(qG, qctx); fq_nmod_mpoly_clear(qAb, qctx); fq_nmod_mpoly_clear(qBb, qctx);
            fq_nmod_mpoly_ctx_clear(qctx);
            flint_free(sa); flint_free(sb); fmpz_clear(p);
        }

        nmod_mpoly_clear(A, ctx); nmod_mpoly_clear(B, ctx); nmod_mpoly_clear(G, ctx); nmod_mpoly_clear(Ab, ctx); nmod_mpoly_clear(Bb, ctx);
        fmpz_mpoly_clear(zA, zctx); fmpz_mpoly_clear(zB, zctx); fmpz_mpoly_clear(zG, zctx); fmpz_mpoly_clear(zAb, zctx); fmpz_mpoly_clear(zBb, zctx);
        nmod_mpoly_ctx_clear(ctx); fmpz_mpoly_ctx_clear(zctx);
    }
    return 0;
}

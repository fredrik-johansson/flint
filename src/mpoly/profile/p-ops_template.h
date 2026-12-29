/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Included by p-ops.c once per benchmarked ring, with MP(f) naming the
   function f of the mpoly type, BN(f) a name local to the ring, RING the
   label, CTX_SETUP(ctx, nvars), CTX_CLEANUP(ctx), and
   PUSH_RANDOM_TERM(A, exps, ctx), which pushes a term with a random nonzero
   coefficient drawn from rnd().

   Inputs are generated here rather than with the library's randtest
   functions so that they stay the same when the library changes. */

static void
BN(randpoly)(MP(t) A, slong length, ulong exp_bound, slong nvars, const MP(ctx_t) ctx)
{
    slong i, j;
    ulong * exps = flint_malloc(sizeof(ulong) * nvars);

    MP(zero)(A, ctx);
    for (i = 0; i < length; i++)
    {
        for (j = 0; j < nvars; j++)
            exps[j] = rnd() % exp_bound;
        PUSH_RANDOM_TERM(A, exps, ctx);
    }
    MP(sort_terms)(A, ctx);
    MP(combine_like_terms)(A, ctx);
    flint_free(exps);
}

static void
BN(bench_shape)(const shape_t * sh)
{
    MP(ctx_t) ctx;
    MP(t) A, B, C, P, Q, R;
    slong * degs;
    double t;
    int ok = 1;

    CTX_SETUP(ctx, sh->nvars);
    MP(init)(A, ctx); MP(init)(B, ctx); MP(init)(C, ctx);
    MP(init)(P, ctx); MP(init)(Q, ctx); MP(init)(R, ctx);
    degs = flint_malloc(sizeof(slong) * sh->nvars);

    BN(randpoly)(A, sh->lenA, sh->exp_bound, sh->nvars, ctx);
    BN(randpoly)(B, sh->lenB, sh->exp_bound, sh->nvars, ctx);
    if (MP(is_zero)(B, ctx))
        MP(one)(B, ctx);

    /* inputs of later operations, whichever are timed */
    MP(mul)(P, A, B, ctx);

    if (op_wanted("add")) { TIME(t, MP(add)(C, A, B, ctx)); report(RING, "add", sh->name, t); }
    if (op_wanted("mul")) { TIME(t, MP(mul)(P, A, B, ctx)); report(RING, "mul", sh->name, t); }
    if (op_wanted("mul_self")) { TIME(t, MP(mul)(C, A, A, ctx)); report(RING, "mul_self", sh->name, t); }
    if (op_wanted("divides")) { TIME(t, ok &= MP(divides)(Q, P, B, ctx)); report(RING, "divides", sh->name, t); }
    MP(add)(C, P, A, ctx);
    if (op_wanted("divrem")) { TIME(t, MP(divrem)(Q, R, C, B, ctx)); report(RING, "divrem", sh->name, t); }
    if (sh->lenA <= 30 || sh->nvars == 2)
    {
        if (op_wanted("pow_ui_3")) { TIME(t, ok &= MP(pow_ui)(C, A, 3, ctx)); report(RING, "pow_ui_3", sh->name, t); }
    }
    MP(mul)(C, A, A, ctx);
    if (op_wanted("sqrt")) { TIME(t, ok &= MP(sqrt)(Q, C, ctx)); report(RING, "sqrt", sh->name, t); }
    if (op_wanted("derivative")) { TIME(t, MP(derivative)(C, P, 0, ctx)); report(RING, "derivative", sh->name, t); }
    if (op_wanted("degrees_si")) { TIME(t, MP(degrees_si)(degs, P, ctx)); report(RING, "degrees_si", sh->name, t); }
    if (op_wanted("total_degree_si")) { TIME(t, sink += MP(total_degree_si)(P, ctx)); report(RING, "total_degree_si", sh->name, t); }
    if (op_wanted("term_content")) { TIME(t, MP(term_content)(C, P, ctx)); report(RING, "term_content", sh->name, t); }
    if (op_wanted("inflate") || op_wanted("deflate"))
    {
        fmpz * shift = _fmpz_vec_init(sh->nvars);
        fmpz * stride = _fmpz_vec_init(sh->nvars);
        slong j;
        for (j = 0; j < sh->nvars; j++)
        {
            fmpz_set_ui(shift + j, 1);
            fmpz_set_ui(stride + j, 2);
        }
        MP(inflate)(C, P, shift, stride, ctx);
        if (op_wanted("inflate")) { TIME(t, MP(inflate)(Q, P, shift, stride, ctx)); report(RING, "inflate", sh->name, t); }
        if (op_wanted("deflate")) { TIME(t, MP(deflate)(Q, C, shift, stride, ctx)); report(RING, "deflate", sh->name, t); }
        _fmpz_vec_clear(shift, sh->nvars);
        _fmpz_vec_clear(stride, sh->nvars);
    }
#ifdef EVAL_ONE
    if (op_wanted("evaluate_one")) { TIME(t, EVAL_ONE(C, P, 0, ctx)); report(RING, "evaluate_one", sh->name, t); }
    if (op_wanted("evaluate_one_last")) { TIME(t, EVAL_ONE(C, P, sh->nvars - 1, ctx)); report(RING, "evaluate_one_last", sh->name, t); }
#endif
    {
        MP(univar_t) U;
        MP(univar_init)(U, ctx);
        MP(to_univar)(U, P, 0, ctx);
        if (op_wanted("to_univar")) { TIME(t, MP(to_univar)(U, P, 0, ctx)); report(RING, "to_univar", sh->name, t); }
        if (op_wanted("from_univar")) { TIME(t, MP(from_univar)(C, U, 0, ctx)); report(RING, "from_univar", sh->name, t); }
        MP(univar_clear)(U, ctx);
    }

    MP(mul)(C, A, B, ctx);
    check(RING, sh->name, A->length, B->length, C->length);
    if (!ok)
        flint_printf("# %s %s: unexpected division failure\n", RING, sh->name);

    flint_free(degs);
    MP(clear)(A, ctx); MP(clear)(B, ctx); MP(clear)(C, ctx);
    MP(clear)(P, ctx); MP(clear)(Q, ctx); MP(clear)(R, ctx);
    CTX_CLEANUP(ctx);
}

static void
BN(bench_gcd)(const gcd_shape_t * sh)
{
    MP(ctx_t) ctx;
    MP(t) G, A, B, C, Abar, Bbar;
    double t;
    int ok = 1;

    CTX_SETUP(ctx, sh->nvars);
    MP(init)(G, ctx); MP(init)(A, ctx); MP(init)(B, ctx);
    MP(init)(C, ctx); MP(init)(Abar, ctx); MP(init)(Bbar, ctx);

    BN(randpoly)(G, sh->lenG, sh->exp_bound, sh->nvars, ctx);
    BN(randpoly)(A, sh->lenAB, sh->exp_bound, sh->nvars, ctx);
    BN(randpoly)(B, sh->lenAB, sh->exp_bound, sh->nvars, ctx);
    MP(mul)(A, A, G, ctx);
    MP(mul)(B, B, G, ctx);

    if (op_wanted("gcd")) { TIME(t, ok &= MP(gcd)(C, A, B, ctx)); report(RING, "gcd", sh->name, t); }
    check(RING, sh->name, A->length, B->length, C->length);
    if (op_wanted("gcd_cofactors")) { TIME(t, ok &= MP(gcd_cofactors)(C, Abar, Bbar, A, B, ctx)); report(RING, "gcd_cofactors", sh->name, t); }
    if (sh->lenAB <= 10 || sh->nvars == 2)
    {
        BN(randpoly)(A, sh->lenAB, sh->exp_bound, sh->nvars, ctx);
        BN(randpoly)(B, sh->lenAB, sh->exp_bound, sh->nvars, ctx);
        if (op_wanted("resultant")) { TIME(t, ok &= MP(resultant)(C, A, B, 0, ctx)); report(RING, "resultant", sh->name, t); }
        if (op_wanted("discriminant")) { TIME(t, ok &= MP(discriminant)(C, A, 0, ctx)); report(RING, "discriminant", sh->name, t); }
    }

    if (!ok)
        flint_printf("# %s %s: gcd or resultant failed\n", RING, sh->name);

    MP(clear)(G, ctx); MP(clear)(A, ctx); MP(clear)(B, ctx);
    MP(clear)(C, ctx); MP(clear)(Abar, ctx); MP(clear)(Bbar, ctx);
    CTX_CLEANUP(ctx);
}

static void
BN(bench_all)(void)
{
    slong i;
    /* the inputs of each shape do not depend on which shapes run */
    for (i = 0; i < NUM_SHAPES; i++)
    {
        rnd_state = 1 + i;
        if (shape_wanted(shapes[i].name))
            BN(bench_shape)(shapes + i);
    }
    for (i = 0; i < NUM_GCD_SHAPES; i++)
    {
        rnd_state = 1001 + i;
        if (shape_wanted(gcd_shapes[i].name))
            BN(bench_gcd)(gcd_shapes + i);
    }
}

/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Included by mpoly_diff.c once per ring. The includer defines

     MP(f)             the function f of the mpoly type
     BN(f)             a name local to this ring
     RING              the label of the ring
     CTX_SETUP(ctx, nvars, ord), CTX_CLEANUP(ctx)
     PUSH_RANDOM_TERM(A, exps, ctx)    push a term with a random nonzero
                                       coefficient from rnd()
     HASH_TERM_COEFF(h, A, i, ctx)     hash the coefficient of term i
     HASH_CONSTANT(h, f, ctx)          hash the constant of a factorization
     LC_INVERTIBLE(B, ctx)             whether lc(B) is a unit
     EVAL_ONE(R, A, var, ctx)          R = A evaluated at x_var = some value
     IS_FIELD, HAS_GCD, HAS_FACTOR, HAS_DIVREM, HAS_MAKE_MONIC   0 or 1
     DIVIDES_OK(ord)                   whether divides may be called
                                       (see below)

   With a composite modulus, nmod_mpoly_divides and fmpz_mod_mpoly_divides
   can abort in their dense algorithm when the leading coefficient in lex
   order is not invertible, even if the one in the order of the context is;
   DIVIDES_OK avoids those cases. GCDs, square roots, resultants and
   factoring need a prime modulus (HAS_GCD, HAS_FACTOR).
*/

static ulong
BN(hash_poly)(const MP(t) A, const MP(ctx_t) ctx)
{
    ulong h = hash_init();
    slong i, j, nvars = ctx->minfo->nvars;
    fmpz * e = _fmpz_vec_init(nvars);
    fmpz ** ep = flint_malloc(sizeof(fmpz *) * (nvars + 1));

    for (j = 0; j < nvars; j++)
        ep[j] = e + j;

    h = hash_si(h, A->length);
    for (i = 0; i < A->length; i++)
    {
        MP(get_term_exp_fmpz)(ep, A, i, ctx);
        for (j = 0; j < nvars; j++)
            h = hash_fmpz(h, e + j);
        HASH_TERM_COEFF(h, A, i, ctx);
    }

    _fmpz_vec_clear(e, nvars);
    flint_free(ep);
    return h;
}

static void
BN(randpoly)(MP(t) A, slong length, ulong exp_bound, const MP(ctx_t) ctx)
{
    slong i, j, nvars = ctx->minfo->nvars;
    ulong * exps = flint_malloc(sizeof(ulong) * (nvars + 1));

    MP(zero)(A, ctx);
    for (i = 0; i < length; i++)
    {
        for (j = 0; j < nvars; j++)
            exps[j] = (exp_bound == 0) ? rnd() : rnd() % exp_bound;
        PUSH_RANDOM_TERM(A, exps, ctx);
    }
    MP(sort_terms)(A, ctx);
    MP(combine_like_terms)(A, ctx);
    flint_free(exps);
}

#define OUT_POLY(op, P) out(RING, op, case_id, BN(hash_poly)(P, ctx))
#define OUT_INT(op, x) out(RING, op, case_id, (ulong) (x))

static void
BN(run_case)(slong case_id, slong nvars, const ordering_t ord,
    slong lenA, slong lenB, ulong exp_bound)
{
    MP(ctx_t) ctx;
    MP(t) A, B, C, D, E, Q, R;
    fmpz * shift, * stride, * degs;
    fmpz_t t;
    int small, tiny, huge;
    slong i;
    ulong h;

    CTX_SETUP(ctx, nvars, ord);
    MP(init)(A, ctx); MP(init)(B, ctx); MP(init)(C, ctx);
    MP(init)(D, ctx); MP(init)(E, ctx); MP(init)(Q, ctx); MP(init)(R, ctx);
    shift = _fmpz_vec_init(nvars);
    stride = _fmpz_vec_init(nvars);
    degs = _fmpz_vec_init(nvars);
    fmpz_init(t);

    BN(randpoly)(A, lenA, exp_bound, ctx);
    BN(randpoly)(B, lenB, exp_bound, ctx);

    /* huge: exponents of any size; small: cheap enough for gcd, resultants
       and factoring */
    huge = (exp_bound == 0);
    small = !huge && lenA <= 12 && lenB <= 12 && exp_bound <= 8 && nvars <= 4;
    tiny = small && lenA <= 6 && lenB <= 6 && nvars <= 3;

    OUT_POLY("A", A);
    OUT_POLY("B", B);

    /* arithmetic */
    MP(add)(C, A, B, ctx); OUT_POLY("add", C);
    MP(sub)(C, A, B, ctx); OUT_POLY("sub", C);
    MP(neg)(C, A, ctx); OUT_POLY("neg", C);
    MP(mul)(C, A, B, ctx); OUT_POLY("mul", C);
    MP(mul)(D, A, A, ctx); OUT_POLY("mul_self", D);

    if (!MP(is_zero)(B, ctx) && LC_INVERTIBLE(B, ctx) && DIVIDES_OK(ord))
    {
        OUT_INT("divides_exact", MP(divides)(Q, C, B, ctx));
        OUT_POLY("divides_exact_q", Q);
        OUT_INT("divides", MP(divides)(Q, A, B, ctx));
        if (HAS_DIVREM)
        {
            MP(add)(D, C, A, ctx);
            MP(divrem)(Q, R, D, B, ctx);
            OUT_POLY("divrem_q", Q);
            OUT_POLY("divrem_r", R);
        }
    }

    if (!huge && lenA <= 30)
    {
        for (i = 0; i <= 3; i++)
        {
            OUT_INT("pow_ui_ok", MP(pow_ui)(C, A, i, ctx));
            OUT_POLY("pow_ui", C);
        }
        fmpz_set_ui(t, 2);
        OUT_INT("pow_fmpz_ok", MP(pow_fmpz)(C, A, t, ctx));
        OUT_POLY("pow_fmpz", C);
    }

    if (HAS_GCD && !huge)
    {
        MP(mul)(D, A, A, ctx);
        OUT_INT("sqrt_ok", MP(sqrt)(Q, D, ctx));
        OUT_POLY("sqrt", Q);
        MP(add)(D, D, B, ctx);
        OUT_INT("sqrt_other_ok", MP(sqrt)(Q, D, ctx));
    }

    /* small functions */
    if (nvars > 0)
    {
        MP(derivative)(C, A, nvars - 1, ctx); OUT_POLY("derivative", C);
    }

    {
        fmpz ** dp = flint_malloc(sizeof(fmpz *) * (nvars + 1));
        for (i = 0; i < nvars; i++)
            dp[i] = degs + i;
        MP(degrees_fmpz)(dp, A, ctx);
        flint_free(dp);
    }
    h = hash_init();
    for (i = 0; i < nvars; i++)
        h = hash_fmpz(h, degs + i);
    OUT_INT("degrees_fmpz", h);

    MP(total_degree_fmpz)(t, A, ctx);
    OUT_INT("total_degree_fmpz", hash_fmpz(hash_init(), t));

    {
        int * used = flint_malloc(sizeof(int) * (nvars + 1));
        MP(used_vars)(used, A, ctx);
        h = hash_init();
        for (i = 0; i < nvars; i++)
            h = hash_si(h, used[i] != 0);
        OUT_INT("used_vars", h);
        flint_free(used);
    }

    MP(term_content)(C, A, ctx); OUT_POLY("term_content", C);

    MP(deflation)(shift, stride, A, ctx);
    h = hash_init();
    for (i = 0; i < nvars; i++)
    {
        h = hash_fmpz(h, shift + i);
        h = hash_fmpz(h, stride + i);
    }
    OUT_INT("deflation", h);
    MP(deflate)(C, A, shift, stride, ctx); OUT_POLY("deflate", C);
    MP(inflate)(D, C, shift, stride, ctx); OUT_POLY("inflate", D);
    MP(set)(D, A, ctx);
    MP(deflate)(D, D, shift, stride, ctx); OUT_POLY("deflate_inplace", D);
    MP(inflate)(D, D, shift, stride, ctx); OUT_POLY("inflate_inplace", D);
    MP(term_content)(D, D, ctx); OUT_POLY("term_content_inplace", D);
    if (nvars > 0)
    {
        /* a zero stride collapses the last variable, combining terms */
        for (i = 0; i < nvars; i++)
        {
            fmpz_set_ui(shift + i, i % 2);
            fmpz_set_ui(stride + i, (i == nvars - 1) ? 0 : 1 + i % 3);
        }
        MP(inflate)(D, A, shift, stride, ctx); OUT_POLY("inflate_zero_stride", D);
    }

    /* univariate form in each of the first three variables */
    for (i = 0; i < FLINT_MIN(nvars, 3); i++)
    {
        MP(univar_t) U;
        slong j;

        MP(univar_init)(U, ctx);
        MP(to_univar)(U, A, i, ctx);
        h = hash_si(hash_init(), U->length);
        for (j = 0; j < U->length; j++)
        {
            h = hash_fmpz(h, U->exps + j);
            h = hash_ui(h, BN(hash_poly)(U->coeffs + j, ctx));
        }
        OUT_INT("to_univar", h);
        MP(from_univar)(C, U, i, ctx);
        OUT_POLY("from_univar", C);
        if (U->length > 0)
        {
            /* coefficients free of the variable, copied out first */
            MP(set)(D, U->coeffs + U->length - 1, ctx);
            MP(univar_set_coeff_ui)(U, 1, D, ctx);
            MP(set)(D, U->coeffs + 0, ctx);
            MP(univar_set_coeff_ui)(U, 0, D, ctx);
            MP(from_univar)(C, U, i, ctx);
            OUT_POLY("univar_set_coeff_ui", C);
        }
        MP(univar_clear)(U, ctx);
    }

    OUT_INT("cmp", MP(cmp)(A, B, ctx));
    OUT_INT("equal", MP(equal)(A, B, ctx));

#if HAS_MAKE_MONIC
    if (!MP(is_zero)(A, ctx) && LC_INVERTIBLE(A, ctx))
    {
        MP(make_monic)(C, A, ctx); OUT_POLY("make_monic", C);
    }
#endif

    if (nvars > 0 && !huge)
    {
        EVAL_ONE(C, A, 0, ctx); OUT_POLY("evaluate_one", C);
    }

    /* gcd, resultants, factoring */
    if (HAS_GCD && small)
    {
        MP(mul)(C, A, B, ctx);
        MP(add)(D, A, B, ctx);
        MP(mul)(D, D, B, ctx);
        OUT_INT("gcd_ok", MP(gcd)(Q, C, D, ctx));
        OUT_POLY("gcd", Q);
        OUT_INT("gcd_cofactors_ok", MP(gcd_cofactors)(Q, R, E, C, D, ctx));
        OUT_POLY("gcd_cofactors_g", Q);
        OUT_POLY("gcd_cofactors_a", R);
        OUT_POLY("gcd_cofactors_b", E);

        if (nvars > 0 && tiny)
        {
            OUT_INT("resultant_ok", MP(resultant)(C, A, B, 0, ctx));
            OUT_POLY("resultant", C);
            OUT_INT("discriminant_ok", MP(discriminant)(C, A, 0, ctx));
            OUT_POLY("discriminant", C);
        }
    }

    if (HAS_FACTOR && tiny)
    {
        MP(factor_t) f;
        ulong * fh;

        MP(mul)(C, A, B, ctx);
        MP(mul)(C, C, A, ctx);
        MP(factor_init)(f, ctx);
        OUT_INT("factor_ok", MP(factor)(f, C, ctx));

        /* the factors in sorted order */
        fh = flint_malloc(sizeof(ulong) * (f->num + 1));
        for (i = 0; i < f->num; i++)
            fh[i] = hash_fmpz(BN(hash_poly)(f->poly + i, ctx), f->exp + i);
        qsort(fh, f->num, sizeof(ulong), cmp_ulong);
        h = hash_init();
        HASH_CONSTANT(h, f, ctx);
        for (i = 0; i < f->num; i++)
            h = hash_ui(h, fh[i]);
        OUT_INT("factor", h);
        flint_free(fh);

        MP(factor_clear)(f, ctx);
    }

    fmpz_clear(t);
    _fmpz_vec_clear(shift, nvars);
    _fmpz_vec_clear(stride, nvars);
    _fmpz_vec_clear(degs, nvars);
    MP(clear)(A, ctx); MP(clear)(B, ctx); MP(clear)(C, ctx);
    MP(clear)(D, ctx); MP(clear)(E, ctx); MP(clear)(Q, ctx); MP(clear)(R, ctx);
    CTX_CLEANUP(ctx);
}

static void
BN(run_all)(slong num_cases)
{
    static const slong nvars_tab[] = {1, 2, 3, 4, 6, 9};
    static const slong len_tab[] = {0, 1, 2, 5, 12, 30, 120};
    static const ulong bound_tab[] = {2, 4, 8, 30, 1000, 0};
    slong i;

    rnd_state = 12345;
    for (i = 0; i < num_cases; i++)
    {
        slong nvars = nvars_tab[rnd() % 6];
        ordering_t ord = (ordering_t) (rnd() % 3);
        slong lenA = len_tab[rnd() % 7];
        slong lenB = len_tab[rnd() % 7];
        ulong eb = bound_tab[rnd() % 6];

        BN(run_case)(i, nvars, ord, lenA, lenB, eb);
    }
}

#undef OUT_POLY
#undef OUT_INT

/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpoly.h"
#include "gr_mpoly.h"

/* the GCD of A[0], ..., A[Alen - 1], starting with the two shortest */
static int
_vec_content(gr_mpoly_t g, const gr_mpoly_struct * A, slong Alen, gr_mpoly_ctx_t ctx)
{
    slong i, j1, j2;
    int status;

    if (Alen <= 1)
    {
        if (Alen == 1)
            return gr_mpoly_canonical_associate(g, NULL, A + 0, ctx);
        else
            return gr_mpoly_zero(g, ctx);
    }

    j1 = 0;
    j2 = 1;
    for (i = 2; i < Alen; i++)
    {
        if (A[i].length < A[j1].length)
            j1 = i;
        else if (A[i].length < A[j2].length)
            j2 = i;
    }

    status = gr_mpoly_gcd(g, A + j1, A + j2, ctx);

    for (i = 0; i < Alen && status == GR_SUCCESS; i++)
    {
        if (i == j1 || i == j2)
            continue;

        status = gr_mpoly_gcd(g, g, A + i, ctx);
    }

    return status;
}

/*
    The content with respect to x_0, ..., x_{num_vars - 1} in lexicographic
    order with one-word exponents: the terms with the same exponents in the
    other variables are consecutive, and their GCD (with those exponents
    removed) is the content. g != A.
*/
static int
_lex_content(gr_mpoly_t g, const gr_mpoly_t A, slong num_vars, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong sz = GR_MPOLY_CCTX(ctx)->sizeof_elem;
    slong i, j, off, shift, start;
    ulong old_shift, new_shift;
    slong N = mpoly_words_per_exp_sp(A->bits, mctx);
    const ulong * Aexps = A->exps;
    slong Alen = A->length;
    gr_mpoly_struct * v;
    slong vlen, valloc;
    int status;

    FLINT_ASSERT(g != A);
    FLINT_ASSERT(Alen > 0);
    FLINT_ASSERT(mctx->ord == ORD_LEX);
    FLINT_ASSERT(0 < num_vars && num_vars < mctx->nvars);

    mpoly_gen_offset_shift_sp(&off, &shift, num_vars - 1, A->bits, mctx);

    valloc = 4;
    v = FLINT_ARRAY_ALLOC(valloc, gr_mpoly_struct);
    vlen = 0;
    start = 0;
    old_shift = Aexps[off] >> shift;

    for (i = 1; i <= Alen; i++)
    {
        if (i < Alen)
        {
            new_shift = (Aexps + N*i)[off] >> shift;

            if (new_shift == old_shift)
            {
                for (j = off + 1; j < N; j++)
                    if ((Aexps + N*(i - 1))[j] != (Aexps + N*i)[j])
                        break;

                if (j == N)
                    continue;
            }

            old_shift = new_shift;
        }

        /* the terms start, ..., i - 1 form one coefficient */
        if (vlen + 1 > valloc)
        {
            valloc += 2 + valloc/2;
            v = FLINT_ARRAY_REALLOC(v, valloc, gr_mpoly_struct);
        }

        v[vlen].bits = A->bits;
        v[vlen].coeffs = GR_ENTRY(A->coeffs, start, sz);
        v[vlen].exps = (ulong *) Aexps + N*start;
        v[vlen].length = i - start;
        v[vlen].coeffs_alloc = i - start;
        v[vlen].exps_alloc = N*(i - start);
        vlen++;
        start = i;
    }

    status = _vec_content(g, v, vlen, ctx);

    if (status == GR_SUCCESS)
    {
        /* remove x_0, ..., x_{num_vars - 1} from the answer, with the
           exponents of A */
        ulong mask;

        if (g->bits != A->bits)
        {
            ulong * t = FLINT_ARRAY_ALLOC(N * g->length, ulong);
            int ok = mpoly_repack_monomials(t, A->bits, g->exps, g->bits, g->length, mctx);

            FLINT_ASSERT(ok);
            (void) ok;
            if (g->exps_alloc > 0)
                flint_free(g->exps);
            g->exps = t;
            g->exps_alloc = N * g->length;
            g->bits = A->bits;
        }

        mask = (shift > 0) ? ((-UWORD(1)) >> (FLINT_BITS - shift)) : 0;
        for (i = 0; i < g->length; i++)
        {
            (g->exps + N*i)[off] &= mask;
            for (j = off + 1; j < N; j++)
                (g->exps + N*i)[j] = 0;
        }
    }

    flint_free(v);

    return status;
}

/*
    The content of A with respect to the variables vars[0], ...: the GCD of
    its coefficients as a polynomial in them. In lexicographic order with
    vars = 0, 1, ..., by consecutive runs of terms; otherwise by repeated
    conversion to univariate form.
*/
int
gr_mpoly_content_vars(gr_mpoly_t g, const gr_mpoly_t A, const slong * vars,
                                    slong num_vars, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, k;
    gr_mpoly_vec_t v, w;
    gr_mpoly_univar_t u;
    int status = GR_SUCCESS;

    if (num_vars < 1)
        return gr_mpoly_set(g, A, ctx);

    for (i = 0; i < num_vars; i++)
        if ((ulong) vars[i] >= (ulong) mctx->nvars)
            return GR_DOMAIN;

    if (A->length == 0)
        return gr_mpoly_zero(g, ctx);

    if (A->bits <= FLINT_BITS && mctx->ord == ORD_LEX && num_vars < mctx->nvars)
    {
        for (i = 0; i < num_vars; i++)
            if (vars[i] != i)
                goto general;

        if (g == A)
        {
            gr_mpoly_t t;
            gr_mpoly_init(t, ctx);
            status = _lex_content(t, A, num_vars, ctx);
            gr_mpoly_swap(g, t, ctx);
            gr_mpoly_clear(t, ctx);
            return status;
        }

        return _lex_content(g, A, num_vars, ctx);
    }

general:

    gr_mpoly_vec_init(v, 0, ctx);
    gr_mpoly_vec_init(w, 0, ctx);
    gr_mpoly_univar_init(u, ctx);

    status |= gr_mpoly_to_univar(u, A, vars[0], ctx);
    gr_mpoly_vec_set_length(v, u->length, ctx);
    for (j = 0; j < u->length; j++)
        gr_mpoly_swap(v->entries + j, u->coeffs + j, ctx);

    for (i = 1; i < num_vars && status == GR_SUCCESS; i++)
    {
        slong wlen = 0;

        for (k = 0; k < v->length && status == GR_SUCCESS; k++)
        {
            status |= gr_mpoly_to_univar(u, v->entries + k, vars[i], ctx);
            gr_mpoly_vec_set_length(w, wlen + u->length, ctx);
            for (j = 0; j < u->length; j++)
                gr_mpoly_swap(w->entries + wlen + j, u->coeffs + j, ctx);
            wlen += u->length;
        }

        FLINT_SWAP(gr_mpoly_vec_struct, *v, *w);
        gr_mpoly_vec_set_length(w, 0, ctx);
    }

    gr_mpoly_univar_clear(u, ctx);
    gr_mpoly_vec_clear(w, ctx);

    if (status == GR_SUCCESS)
        status = _vec_content(g, v->entries, v->length, ctx);

    gr_mpoly_vec_clear(v, ctx);

    return status;
}

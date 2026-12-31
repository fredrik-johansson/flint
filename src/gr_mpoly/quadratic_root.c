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
#include "gr_vec.h"
#include "gr_mpoly.h"

/* the trace over GF(2) of x in GF(2^d) */
static int
_trace(gr_ptr t, gr_srcptr x, slong d, gr_ptr u, gr_ctx_t cctx)
{
    slong i;
    int status = GR_SUCCESS;

    status |= gr_set(u, x, cctx);
    status |= gr_set(t, x, cctx);
    for (i = 1; i < d; i++)
    {
        status |= gr_sqr(u, u, cctx);
        status |= gr_add(t, t, u, cctx);
    }

    return status;
}

/*
    z with z^2 + z = c in GF(2^d), d >= 2, from an element u of trace 1:
    z = sum_{i=1}^{d-1} c^(2^i) (u + u^2 + ... + u^(2^(i-1))). GR_DOMAIN if
    there is none (the trace of c is 1).
*/
static int
_quadratic_root_const(gr_ptr z, gr_srcptr c, gr_srcptr u, slong d, gr_ctx_t cctx)
{
    slong i;
    gr_ptr ut, up, cp, ct, p;
    int status = GR_SUCCESS;

    GR_TMP_INIT5(ut, up, cp, ct, p, cctx);

    status |= gr_set(cp, c, cctx);
    status |= gr_zero(ut, cctx);
    status |= gr_set(up, u, cctx);
    status |= gr_set(ct, c, cctx);
    status |= gr_zero(z, cctx);
    for (i = 0; i < d - 1; i++)
    {
        status |= gr_add(ut, ut, up, cctx);
        status |= gr_sqr(cp, cp, cctx);
        status |= gr_mul(p, cp, ut, cctx);
        status |= gr_add(z, z, p, cctx);
        status |= gr_add(ct, ct, cp, cctx);
        status |= gr_sqr(up, up, cctx);
    }

    if (status == GR_SUCCESS && gr_is_zero(ct, cctx) != T_TRUE)
        status = GR_DOMAIN;

    GR_TMP_CLEAR5(ut, up, cp, ct, p, cctx);
    return status;
}

/*
    Characteristic 2, after fq_nmod_mpoly_quadratic_root (Daniel Schultz):
    solve x^2 + A x = B term by term. If x = Q + x' for the terms Q found so
    far, x'^2 + A x' = B - Q^2 - A Q. The heap holds B (index (-1, j)), Q^2
    ((-2, j)) and A Q ((i, j), 0 <= i < Alen). The leading monomial m of the
    right-hand side is matched by c x^e with either 2 e = m above lm(A)
    (then c^2 is the coefficient), e lm(A) = m with e = lm(A) (then c^2 +
    lc(A) c is the coefficient), or e lm(A) = m with e below lm(A) (then
    lc(A) c is). mcmp tracks which of these the last term was, since the
    monomials of Q decrease.
*/
static int
_gr_mpoly_quadratic_root_heap(gr_mpoly_t Q,
    gr_srcptr Acoeffs, const ulong * Aexps, slong Alen,
    gr_srcptr Bcoeffs, const ulong * Bexps, slong Blen,
    flint_bitcnt_t bits, slong N, const ulong * cmpmask,
    slong d, gr_srcptr u, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong sz = cctx->sizeof_elem;
    slong i, j, Qlen, Qs, As;
    slong next_loc;
    slong heap_len = 2;
    mpoly_heap_s * heap;
    mpoly_heap_t * chain;
    slong * store, * store_base;
    mpoly_heap_t * x;
    ulong * exp, * exps;
    ulong ** exp_list;
    slong exp_next;
    ulong mask;
    gr_ptr acc, c, lcAinv;
    int mcmp, status = GR_SUCCESS;
    int gf2 = (d == 1);
    slong count;
    TMP_INIT;

    FLINT_ASSERT(Alen > 0);
    FLINT_ASSERT(Blen > 0);

    TMP_START;
    GR_TMP_INIT3(acc, c, lcAinv, cctx);

    status |= gr_inv(lcAinv, Acoeffs, cctx);
    if (status != GR_SUCCESS)
        goto unable;

    next_loc = Alen + 4;
    heap = (mpoly_heap_s *) TMP_ALLOC((Alen + 3)*sizeof(mpoly_heap_s));
    chain = (mpoly_heap_t *) TMP_ALLOC((Alen + 2)*sizeof(mpoly_heap_t));
    store = store_base = (slong *) TMP_ALLOC(2*(Alen + 2)*sizeof(slong));
    exps = (ulong *) TMP_ALLOC((Alen + 2)*N*sizeof(ulong));
    exp_list = (ulong **) TMP_ALLOC((Alen + 2)*sizeof(ulong *));
    exp = (ulong *) TMP_ALLOC(N*sizeof(ulong));
    exp_next = 0;
    for (i = 0; i < Alen + 2; i++)
        exp_list[i] = exps + i*N;

    mask = (bits <= FLINT_BITS) ? mpoly_overflow_mask_sp(bits) : 0;

    Qs = 1;
    As = Alen;
    mcmp = 1;
    Qlen = 0;

    x = chain + Alen + 0;
    x->i = -UWORD(1);
    x->j = 0;
    x->next = NULL;
    heap[1].next = x;
    heap[1].exp = exp_list[exp_next++];
    mpoly_monomial_set(heap[1].exp, Bexps, N);

    while (heap_len > 1)
    {
        gr_ptr q;

        if (Qlen + 1 > Q->coeffs_alloc || N * (Qlen + 1) > Q->exps_alloc)
            gr_mpoly_fit_length(Q, Qlen + 1, ctx);
        q = GR_ENTRY(Q->coeffs, Qlen, sz);

        /* exp can overflow, but divisibility and halving check their answers */
        mpoly_monomial_set(exp, heap[1].exp, N);

        if (!gf2)
            status |= gr_zero(acc, cctx);
        count = 0;
        do {
            exp_list[--exp_next] = heap[1].exp;
            x = _mpoly_heap_pop(heap, &heap_len, N, cmpmask);
            do {
                *store++ = x->i;
                *store++ = x->j;

                if (gf2)
                    count++;
                else if (x->i == -UWORD(1))
                    status |= gr_add(acc, acc, GR_ENTRY(Bcoeffs, x->j, sz), cctx);
                else
                    status |= gr_addmul(acc, (x->i == -UWORD(2)) ?
                                GR_ENTRY(Q->coeffs, x->j, sz) : GR_ENTRY(Acoeffs, x->i, sz),
                                GR_ENTRY(Q->coeffs, x->j, sz), cctx);
            } while ((x = x->next) != NULL);
        } while (heap_len > 1 && mpoly_monomial_equal(heap[1].exp, exp, N));

        if (gf2)   /* over GF(2), all nonzero coefficients are 1 */
            status |= (count & 1) ? gr_one(q, cctx) : gr_zero(q, cctx);
        else
            status |= gr_set(q, acc, cctx);

        while (store > store_base)
        {
            j = *--store;
            i = *--store;

            if (i == -WORD(1))
            {
                if (j + 1 < Blen)
                {
                    x = chain + Alen;
                    x->i = i;
                    x->j = j + 1;
                    x->next = NULL;
                    mpoly_monomial_set(exp_list[exp_next], Bexps + N*x->j, N);
                    exp_next += _mpoly_heap_insert(heap, exp_list[exp_next], x,
                                             &next_loc, &heap_len, N, cmpmask);
                }
            }
            else if (i == -WORD(2))
            {
                if (j + 1 < Qlen)
                {
                    x = chain + Alen + 1;
                    x->i = i;
                    x->j = j + 1;
                    x->next = NULL;
                    mpoly_monomial_add_mp(exp_list[exp_next], Q->exps + N*x->j,
                                                          Q->exps + N*x->j, N);
                    exp_next += _mpoly_heap_insert(heap, exp_list[exp_next], x,
                                             &next_loc, &heap_len, N, cmpmask);
                }
                else
                {
                    Qs = 1;
                }
            }
            else
            {
                if (j + 1 < Qlen)
                {
                    x = chain + i;
                    x->i = i;
                    x->j = j + 1;
                    x->next = NULL;
                    mpoly_monomial_add_mp(exp_list[exp_next], Aexps + N*x->i,
                                                          Q->exps + N*x->j, N);
                    exp_next += _mpoly_heap_insert(heap, exp_list[exp_next], x,
                                             &next_loc, &heap_len, N, cmpmask);
                }
                else
                {
                    As++;
                }
            }
        }

        if (status != GR_SUCCESS)
            goto unable;

        if (gf2 && (count & 1) == 0)
            continue;

        switch (gf2 ? T_FALSE : gr_is_zero(q, cctx))
        {
            case T_TRUE: continue;
            case T_FALSE: break;
            default: goto unable;
        }

        if (mcmp <= 0)
            goto try_less;

        if (!mpoly_monomial_halves_any_bits(Q->exps + N*Qlen, exp, N, mask, bits))
            goto try_less;

        if (mpoly_monomial_gt(Q->exps + N*Qlen, Aexps, N, cmpmask))
        {
            /* c^2 = acc */
            status |= (d == 1) ? GR_SUCCESS : gr_fq_frobenius(q, q, d - 1, cctx);
            if (status != GR_SUCCESS)
                goto unable;
            goto mfound;
        }

        /* try equal: c^2 + lc(A) c = acc, c = lc(A) z with z^2 + z = acc/lc(A)^2 */
        if (!mpoly_monomial_equal(Q->exps + N*Qlen, Aexps, N) || d < 2)
            goto try_less;

        status |= gr_mul(c, q, lcAinv, cctx);
        status |= gr_mul(c, c, lcAinv, cctx);
        if (status != GR_SUCCESS)
            goto unable;
        {
            int cstatus = _quadratic_root_const(c, c, u, d, cctx);
            if (cstatus == GR_SUCCESS)
            {
                status |= gr_mul(q, c, Acoeffs, cctx);
                mcmp = 0;
                goto mfound;
            }
            if (cstatus != GR_DOMAIN)
                goto unable;
        }

    try_less:

        mcmp = -1;

        if (!mpoly_monomial_divides_any_bits(Q->exps + N*Qlen, exp, Aexps, N, mask, bits) ||
            !mpoly_monomial_lt(Q->exps + N*Qlen, Aexps, N, cmpmask))
        {
            goto no_solution;
        }

        status |= gr_mul(q, q, lcAinv, cctx);

    mfound:

        if ((mcmp >= 0) < Qs)
        {
            /* the new Q^2 term did not cancel exp */
            x = chain + Alen + 1;
            x->i = -UWORD(2);
            x->j = Qlen;
            x->next = NULL;
            mpoly_monomial_add_mp(exp_list[exp_next], Q->exps + N*x->j,
                                                      Q->exps + N*x->j, N);
            exp_next += _mpoly_heap_insert(heap, exp_list[exp_next], x,
                                     &next_loc, &heap_len, N, cmpmask);
        }
        Qs = FLINT_MIN(Qs, (mcmp >= 0));

        for (i = (mcmp <= 0); i < As; i++)
        {
            /* the new Q*A[i] term did not cancel exp */
            x = chain + i;
            x->i = i;
            x->j = Qlen;
            x->next = NULL;
            mpoly_monomial_add_mp(exp_list[exp_next], Aexps + N*x->i,
                                                     Q->exps + N*x->j, N);
            exp_next += _mpoly_heap_insert(heap, exp_list[exp_next], x,
                                             &next_loc, &heap_len, N, cmpmask);
        }
        As = FLINT_MIN(As, (mcmp <= 0));

        Qlen++;
    }

    _gr_mpoly_set_length(Q, Qlen, ctx);
    status = (status == GR_SUCCESS) ? GR_SUCCESS : GR_UNABLE;

cleanup:
    GR_TMP_CLEAR3(acc, c, lcAinv, cctx);
    TMP_END;
    return status;

no_solution:
    _gr_mpoly_set_length(Q, 0, ctx);
    status = GR_DOMAIN;
    goto cleanup;

unable:
    _gr_mpoly_set_length(Q, 0, ctx);
    status = GR_UNABLE;
    goto cleanup;
}

/* an element of trace 1 in GF(2^d): 1 if d is odd, else a power of the
   generator (these span the field, and the trace is not zero on all of
   them) */
static int
_trace_one(gr_ptr u, slong d, gr_ctx_t cctx)
{
    gr_ptr g, t, w;
    slong k;
    int status = GR_SUCCESS;

    if (d % 2 == 1)
        return gr_one(u, cctx);

    GR_TMP_INIT3(g, t, w, cctx);
    status |= gr_gen(g, cctx);
    status |= gr_set(u, g, cctx);
    for (k = 1; k < d && status == GR_SUCCESS; k++)
    {
        status |= _trace(t, u, d, w, cctx);
        if (status == GR_SUCCESS && gr_is_zero(t, cctx) == T_FALSE)
            break;
        status |= gr_mul(u, u, g, cctx);
    }
    if (status == GR_SUCCESS && k == d)
        status = GR_UNABLE;
    GR_TMP_CLEAR3(g, t, w, cctx);

    return status;
}

int
gr_mpoly_quadratic_root(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_ptr two;
    truth_t two_zero;
    int status;

    if (B->length == 0)
        return gr_mpoly_zero(Q, ctx);

    if (A->length == 0)
        return gr_mpoly_sqrt(Q, B, ctx);

    if (gr_ctx_is_field(cctx) != T_TRUE)
        return GR_UNABLE;

    GR_TMP_INIT(two, cctx);
    status = gr_set_ui(two, 2, cctx);
    two_zero = gr_is_zero(two, cctx);

    if (status == GR_SUCCESS && two_zero == T_FALSE)
    {
        /* Q = s + c A with c = -1/2 and s^2 = B + c^2 A^2 */
        gr_mpoly_t t1, t2;
        gr_ptr c;

        GR_TMP_INIT(c, cctx);
        gr_mpoly_init(t1, ctx);
        gr_mpoly_init(t2, ctx);

        status |= gr_inv(c, two, cctx);
        status |= gr_neg(c, c, cctx);
        status |= gr_mpoly_mul(t1, A, A, ctx);
        status |= gr_sqr(two, c, cctx);
        status |= gr_mpoly_mul_scalar(t1, t1, two, ctx);
        status |= gr_mpoly_add(t2, B, t1, ctx);
        if (status == GR_SUCCESS)
            status = gr_mpoly_sqrt(t1, t2, ctx);
        if (status == GR_SUCCESS)
        {
            status |= gr_mpoly_mul_scalar(t2, A, c, ctx);
            status |= gr_mpoly_add(Q, t1, t2, ctx);
        }

        gr_mpoly_clear(t1, ctx);
        gr_mpoly_clear(t2, ctx);
        GR_TMP_CLEAR(c, cctx);
    }
    else if (status == GR_SUCCESS && two_zero == T_TRUE)
    {
        slong d, N;
        flint_bitcnt_t Qbits;
        ulong * cmpmask, * Aexps = A->exps, * Bexps = B->exps;
        int freeA = 0, freeB = 0;
        mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
        gr_ptr u;

        if (gr_ctx_is_finite(cctx) != T_TRUE || gr_ctx_fq_degree(&d, cctx) != GR_SUCCESS)
        {
            GR_TMP_CLEAR(two, cctx);
            return GR_UNABLE;
        }

        GR_TMP_INIT(u, cctx);
        status = (d >= 2) ? _trace_one(u, d, cctx) : GR_SUCCESS;

        Qbits = FLINT_MAX(A->bits, B->bits);
        Qbits = mpoly_fix_bits(Qbits, mctx);
        N = mpoly_words_per_exp(Qbits, mctx);
        cmpmask = FLINT_ARRAY_ALLOC(N, ulong);
        mpoly_get_cmpmask(cmpmask, N, Qbits, mctx);

        if (Qbits > A->bits)
        {
            freeA = 1;
            Aexps = FLINT_ARRAY_ALLOC(N * A->length, ulong);
            mpoly_repack_monomials(Aexps, Qbits, A->exps, A->bits, A->length, mctx);
        }

        if (Qbits > B->bits)
        {
            freeB = 1;
            Bexps = FLINT_ARRAY_ALLOC(N * B->length, ulong);
            mpoly_repack_monomials(Bexps, Qbits, B->exps, B->bits, B->length, mctx);
        }

        if (status == GR_SUCCESS)
        {
            if (Q == A || Q == B)
            {
                gr_mpoly_t T;
                gr_mpoly_init3(T, B->length/A->length + 1, Qbits, ctx);
                status = _gr_mpoly_quadratic_root_heap(T, A->coeffs, Aexps, A->length,
                        B->coeffs, Bexps, B->length, Qbits, N, cmpmask, d, u, ctx);
                gr_mpoly_swap(T, Q, ctx);
                gr_mpoly_clear(T, ctx);
            }
            else
            {
                gr_mpoly_fit_length_reset_bits(Q, B->length/A->length + 1, Qbits, ctx);
                status = _gr_mpoly_quadratic_root_heap(Q, A->coeffs, Aexps, A->length,
                        B->coeffs, Bexps, B->length, Qbits, N, cmpmask, d, u, ctx);
            }
        }

        if (freeA)
            flint_free(Aexps);
        if (freeB)
            flint_free(Bexps);
        flint_free(cmpmask);
        GR_TMP_CLEAR(u, cctx);
    }
    else
    {
        status = GR_UNABLE;
    }

    GR_TMP_CLEAR(two, cctx);

    if (status != GR_SUCCESS)
        _gr_mpoly_set_length(Q, 0, ctx);

    return status;
}

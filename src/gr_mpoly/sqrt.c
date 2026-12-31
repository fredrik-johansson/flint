/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "ulong_extras.h"
#include "fmpz.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_generic.h"
#include "gr_mpoly.h"

/*
    Square roots by the heap algorithm of Monagan and Pearce, after the typed
    nmod_mpoly_sqrt_heap of Daniel Schultz. With Q = q_0 + q_1 + ... in the
    monomial order, the coefficient of the monomial m in A - (q_0 + ... +
    q_{k-1})^2 is, when m is the largest monomial left, that of 2 q_0 q_k.
    The heap holds the products q_i q_j with 1 <= j <= i in the order of
    their monomials, one node for each row i; a product with i != j counts
    twice, and is taken as (2 q_i) q_j. The factors of the products of one
    monomial are gathered into two shallow vectors and accumulated with one
    _gr_vec_dot, as in the heap multiplication.

    The leading and last terms of Q are known in advance (the square roots of
    those of A), so a term of Q below the last is a proof that A is not a
    square. If Q grows longer than A, random evaluations (in an extension
    field over a small finite field) may prove that A is not a square.

    In an integral domain, the division by 2 q_0 is exact if A is a square;
    over a field it is a multiplication by the inverse. In characteristic 2,
    A is a square if and only if its exponents are even and its coefficients
    squares (the Frobenius is additive).
*/

static void
_shallow(gr_ptr d, gr_srcptr s, slong sz)
{
    switch (sz)
    {
        case 8: memcpy(d, s, 8); break;
        case 16: memcpy(d, s, 16); break;
        case 4: memcpy(d, s, 4); break;
        case 24: memcpy(d, s, 24); break;
        case 32: memcpy(d, s, 32); break;
        default: memcpy(d, s, sz);
    }
}

/* evaluation of A at alpha, variable by variable */
static int
_eval_all(gr_ptr res, const gr_mpoly_t A, gr_srcptr alpha, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, nvars = GR_MPOLY_NVARS(ctx), sz = cctx->sizeof_elem;
    gr_mpoly_t T;
    int status = GR_SUCCESS;

    gr_mpoly_init(T, ctx);
    status |= gr_mpoly_set(T, A, ctx);
    for (i = 0; i < nvars && status == GR_SUCCESS; i++)
        status |= gr_mpoly_evaluate_one(T, T, i, GR_ENTRY(alpha, i, sz), ctx);

    if (status == GR_SUCCESS)
    {
        if (T->length == 0)
            status |= gr_zero(res, cctx);
        else
            status |= gr_set(res, T->coeffs, cctx);
    }

    gr_mpoly_clear(T, ctx);
    return status;
}

/* whether some of 3 count random values of A are not squares */
static int
_is_proved_not_square_eval(const gr_mpoly_t A, slong count,
                                    flint_rand_t state, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, nvars = GR_MPOLY_NVARS(ctx);
    slong tries;
    gr_ptr alpha, v;
    int proved = 0;

    alpha = gr_heap_init_vec(nvars + 1, cctx);
    v = GR_ENTRY(alpha, nvars, cctx->sizeof_elem);

    for (tries = 3 * count; tries > 0 && !proved; tries--)
    {
        int status = GR_SUCCESS;

        for (i = 0; i < nvars; i++)
            status |= gr_randtest(GR_ENTRY(alpha, i, cctx->sizeof_elem), state, cctx);
        if (status != GR_SUCCESS)
            break;

        if (_eval_all(v, A, alpha, ctx) != GR_SUCCESS)
            break;

        proved = (gr_is_square(v, cctx) == T_FALSE);
    }

    gr_heap_clear_vec(alpha, nvars + 1, cctx);
    return proved;
}

/* the typed heuristic: exponents first, then evaluations in the field, then
   in an extension of degree about log_q(10^6)/2 if the field is small */
static int
_is_proved_not_square(const gr_mpoly_t A, slong count, flint_rand_t state,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * F = GR_MPOLY_CCTX(ctx);
    slong N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    int proved = 0;
    fmpz_t q;

    if (count == 1)
    {
        ulong * t = FLINT_ARRAY_ALLOC(N, ulong);
        proved = mpoly_is_proved_not_square(A->exps, A->length, A->bits, N, t);
        flint_free(t);
        if (proved)
            return 1;
    }

    if (_is_proved_not_square_eval(A, count, state, ctx))
        return 1;

    fmpz_init(q);
    if (gr_ctx_is_finite(F) == T_TRUE &&
        gr_ctx_cardinality_fmpz(q, F) == GR_SUCCESS &&
        fmpz_cmp_ui(q, 1000) <= 0)
    {
        slong max_degree, edeg;
        gr_mpoly_ext_struct ext;
        gr_mpoly_ctx_t Ectx;
        gr_mpoly_t AE;

        max_degree = n_flog(1000000, fmpz_get_ui(q));
        edeg = FLINT_MAX(2, (max_degree + count - 2) / 2);

        if (edeg <= max_degree && _gr_mpoly_ext_init(&ext, F, edeg) == GR_SUCCESS)
        {
            _gr_mpoly_ctx_init_same_monomials(Ectx, ext.E, ctx);
            gr_mpoly_init(AE, Ectx);
            if (_gr_mpoly_ext_map(AE, Ectx, A, ctx, &ext, 0) == GR_SUCCESS)
                proved = _is_proved_not_square_eval(AE, count, state, Ectx);
            gr_mpoly_clear(AE, Ectx);
            gr_mpoly_ctx_clear(Ectx);
            _gr_mpoly_ext_clear(&ext, F);
        }
    }
    fmpz_clear(q);

    return proved;
}

/* the work arrays: chains of heap nodes, one per row, the heap, the store
   of popped (i, j), the exponent vectors of the heap entries (N > 1) and the
   two pairs of shallow vectors; grown together */
typedef struct
{
    slong alloc;
    slong nchunks;
    mpoly_heap_t * chunks[64];
    ulong * echunks[64];
    mpoly_heap_t ** chain;
    void * heap;
    slong * store;
    ulong ** exp_list;
    gr_ptr dot;
    gr_ptr Q2;
    slong Q2alloc;
}
_sqrt_work_struct;

static void
_work_init(_sqrt_work_struct * W, slong alloc, slong N, slong sz)
{
    slong i;

    W->alloc = alloc;
    W->nchunks = 1;
    W->heap = flint_malloc((alloc + 1) * (N == 1 ? sizeof(mpoly_heap1_s) : sizeof(mpoly_heap_s)));
    W->chunks[0] = FLINT_ARRAY_ALLOC(alloc, mpoly_heap_t);
    W->chain = FLINT_ARRAY_ALLOC(alloc, mpoly_heap_t *);
    W->store = FLINT_ARRAY_ALLOC(2 * alloc, slong);
    for (i = 0; i < alloc; i++)
        W->chain[i] = W->chunks[0] + i;

    if (N > 1)
    {
        W->echunks[0] = FLINT_ARRAY_ALLOC(alloc * N, ulong);
        W->exp_list = FLINT_ARRAY_ALLOC(alloc, ulong *);
        for (i = 0; i < alloc; i++)
            W->exp_list[i] = W->echunks[0] + i * N;
    }
    else
    {
        W->echunks[0] = NULL;
        W->exp_list = NULL;
    }

    W->dot = flint_malloc(2 * alloc * sz);
    W->Q2 = NULL;
    W->Q2alloc = 0;
}

/* double the allocation; the new exponent vectors go to the end of the list
   of free ones, which holds the old ones at positions >= exp_next */
static void
_work_grow(_sqrt_work_struct * W, slong N, slong sz)
{
    slong i, half = W->alloc;

    W->alloc = 2 * half;
    W->heap = flint_realloc(W->heap, (W->alloc + 1) * (N == 1 ? sizeof(mpoly_heap1_s) : sizeof(mpoly_heap_s)));
    W->chunks[W->nchunks] = FLINT_ARRAY_ALLOC(half, mpoly_heap_t);
    W->chain = FLINT_ARRAY_REALLOC(W->chain, W->alloc, mpoly_heap_t *);
    W->store = FLINT_ARRAY_REALLOC(W->store, 2 * W->alloc, slong);
    for (i = 0; i < half; i++)
        W->chain[half + i] = W->chunks[W->nchunks] + i;

    if (N > 1)
    {
        W->echunks[W->nchunks] = FLINT_ARRAY_ALLOC(half * N, ulong);
        W->exp_list = FLINT_ARRAY_REALLOC(W->exp_list, W->alloc, ulong *);
        for (i = 0; i < half; i++)
            W->exp_list[half + i] = W->echunks[W->nchunks] + i * N;
    }
    else
    {
        W->echunks[W->nchunks] = NULL;
    }

    W->nchunks++;

    flint_free(W->dot);
    W->dot = flint_malloc(2 * W->alloc * sz);
}

static void
_work_clear(_sqrt_work_struct * W, gr_ctx_t cctx)
{
    slong i;

    if (W->Q2alloc > 0)
        _gr_vec_clear(W->Q2, W->Q2alloc, cctx);
    flint_free(W->Q2);

    flint_free(W->heap);
    flint_free(W->chain);
    flint_free(W->store);
    flint_free(W->exp_list);
    flint_free(W->dot);
    for (i = 0; i < W->nchunks; i++)
    {
        flint_free(W->chunks[i]);
        flint_free(W->echunks[i]);
    }
}

/*
    acc = (term of A) - sum of the gathered products, the products off the
    diagonal being taken with 2 q_i (kept in W->Q2), so that one dot product
    gives the whole sum
*/
static int
_accumulate(gr_ptr acc, gr_ptr pp, const _sqrt_work_struct * W, slong len,
                            gr_srcptr Aterm, int fast_dot, gr_ctx_t cctx)
{
    slong sz = cctx->sizeof_elem, i;
    gr_srcptr da = W->dot;
    gr_srcptr db = GR_ENTRY(W->dot, W->alloc, sz);
    int status = GR_SUCCESS;

    if (fast_dot)
        return _gr_vec_dot(acc, Aterm, 1, da, db, len, cctx);

    if (Aterm != NULL)
        status |= gr_set(acc, Aterm, cctx);
    else
        status |= gr_zero(acc, cctx);
    for (i = 0; i < len; i++)
    {
        status |= gr_mul(pp, GR_ENTRY(da, i, sz), GR_ENTRY(db, i, sz), cctx);
        status |= gr_sub(acc, acc, pp, cctx);
    }

    return status;
}

#define GATHER(i, j) \
    do { \
        _shallow(GR_ENTRY(W->dot, dlen, sz), \
            (i) != (j) ? GR_ENTRY(W->Q2, i, sz) : GR_ENTRY(Q->coeffs, i, sz), sz); \
        _shallow(GR_ENTRY(W->dot, W->alloc + dlen, sz), GR_ENTRY(Q->coeffs, j, sz), sz); \
        dlen++; \
    } while (0)

/*
    Q (with Q->bits = A->bits, Q != A) to the square root of A, of odd or
    zero characteristic: GR_SUCCESS, GR_DOMAIN if A is not a square, or
    GR_UNABLE
*/
static int
_gr_mpoly_sqrt_heap(gr_mpoly_t Q, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong sz = cctx->sizeof_elem;
    flint_bitcnt_t bits = A->bits;
    slong N = mpoly_words_per_exp(bits, GR_MPOLY_MCTX(ctx));
    slong Alen = A->length;
    gr_srcptr Acoeffs = A->coeffs;
    const ulong * Aexps = A->exps;
    int fast_dot = (GR_VEC_DOT_OP(cctx, VEC_DOT) != (gr_method_vec_dot_op) gr_generic_vec_dot);
    /* up to this many products of one monomial, gr_submul rather than a dot
       product (measured: faster over nmod, slower over fmpz_mod) */
    slong small_dot = (cctx->which_ring == GR_CTX_NMOD || cctx->which_ring == GR_CTX_FMPZ) ? 2 : 0;
    slong i, j, Qlen, Ai, dlen, store_len, next_loc, heap_len = 1;
    slong exp_next = 0;
    _sqrt_work_struct W[1];
    mpoly_heap_t * x;
    ulong * cmpmask, * exp, * qlast;
    ulong mask, maskhi;
    gr_ptr acc, t, pp, lc;
    gr_srcptr Aterm;
    int lc_unit, status = GR_SUCCESS, cstatus;
    slong heuristic_count = 0;
    flint_rand_t state;
    mpoly_heap1_s * heap1;
    mpoly_heap_s * heap;

    FLINT_ASSERT(Alen > 0);
    FLINT_ASSERT(Q != A);

    cmpmask = FLINT_ARRAY_ALLOC(3 * N, ulong);
    exp = cmpmask + N;
    qlast = exp + N;
    mpoly_get_cmpmask(cmpmask, N, bits, GR_MPOLY_MCTX(ctx));
    maskhi = cmpmask[0];
    mask = (bits <= FLINT_BITS) ? mpoly_overflow_mask_sp(bits) : 0;

    GR_TMP_INIT4(acc, t, pp, lc, cctx);
    flint_rand_init(state);

    next_loc = 2 * n_sqrt(Alen) + 4;
    _work_init(W, next_loc - 3, N, sz);

    gr_mpoly_fit_length_reset_bits(Q, FLINT_MAX(W->alloc, 1), bits, ctx);

    /* the leading term, and the monomial of the last */
    cstatus = gr_sqrt(Q->coeffs, Acoeffs, cctx);
    if (cstatus != GR_SUCCESS)
    {
        status = cstatus;
        goto cleanup;
    }

    if (!mpoly_monomial_halves_any_bits(Q->exps, Aexps, N, mask, bits) ||
        !mpoly_monomial_halves_any_bits(qlast, Aexps + N * (Alen - 1), N, mask, bits))
    {
        status = GR_DOMAIN;
        goto cleanup;
    }

    cstatus = gr_is_square(GR_ENTRY(Acoeffs, Alen - 1, sz), cctx);
    if (cstatus == T_FALSE)
    {
        status = GR_DOMAIN;
        goto cleanup;
    }

    /* lc = 2 q_0, inverted if possible */
    status |= gr_add(lc, Q->coeffs, Q->coeffs, cctx);
    lc_unit = (gr_inv(t, lc, cctx) == GR_SUCCESS);
    if (lc_unit)
        gr_swap(t, lc, cctx);
    else if (gr_is_zero(lc, cctx) != T_FALSE)
    {
        status = GR_UNABLE;
        goto cleanup;
    }

    Qlen = 1;
    Ai = 1;
    heap1 = (mpoly_heap1_s *) W->heap;
    heap = (mpoly_heap_s *) W->heap;

    while (heap_len > 1 || Ai < Alen)
    {
        int from_heap;

        if (Qlen + 1 > Q->coeffs_alloc || N * (Qlen + 1) > Q->exps_alloc)
            gr_mpoly_fit_length(Q, Qlen + 1, ctx);
        heap1 = (mpoly_heap1_s *) W->heap;
        heap = (mpoly_heap_s *) W->heap;

        Aterm = NULL;

        if (N == 1)
        {
            if (heap_len > 1 && Ai < Alen && Aexps[Ai] == heap1[1].exp)
            {
                exp[0] = Aexps[Ai];
                Aterm = GR_ENTRY(Acoeffs, Ai, sz);
                Ai++;
                from_heap = 1;
            }
            else if (heap_len > 1 && (Ai >= Alen ||
                            mpoly_monomial_gt1(heap1[1].exp, Aexps[Ai], maskhi)))
            {
                exp[0] = heap1[1].exp;
                if (mpoly_monomial_overflows1(exp[0], mask))
                {
                    status = GR_DOMAIN;
                    goto cleanup;
                }
                from_heap = 1;
            }
            else
            {
                exp[0] = Aexps[Ai];
                Aterm = GR_ENTRY(Acoeffs, Ai, sz);
                Ai++;
                from_heap = 0;
            }
        }
        else
        {
            if (heap_len > 1 && Ai < Alen &&
                mpoly_monomial_equal(Aexps + N * Ai, heap[1].exp, N))
            {
                mpoly_monomial_set(exp, Aexps + N * Ai, N);
                Aterm = GR_ENTRY(Acoeffs, Ai, sz);
                Ai++;
                from_heap = 1;
            }
            else if (heap_len > 1 && (Ai >= Alen || mpoly_monomial_lt(
                                    Aexps + N * Ai, heap[1].exp, N, cmpmask)))
            {
                mpoly_monomial_set(exp, heap[1].exp, N);
                if (mpoly_monomial_overflows_any_bits(exp, N, mask, bits))
                {
                    status = GR_DOMAIN;
                    goto cleanup;
                }
                from_heap = 1;
            }
            else
            {
                mpoly_monomial_set(exp, Aexps + N * Ai, N);
                Aterm = GR_ENTRY(Acoeffs, Ai, sz);
                Ai++;
                from_heap = 0;
            }
        }

        if (from_heap)
        {
            dlen = 0;
            store_len = 0;

            if (N == 1)
            {
                do {
                    x = _mpoly_heap_pop1(heap1, &heap_len, maskhi);
                    do {
                        W->store[store_len++] = x->i;
                        W->store[store_len++] = x->j;
                    } while ((x = x->next) != NULL);
                } while (heap_len > 1 && heap1[1].exp == exp[0]);
            }
            else
            {
                do {
                    W->exp_list[--exp_next] = heap[1].exp;
                    x = _mpoly_heap_pop(heap, &heap_len, N, cmpmask);
                    do {
                        W->store[store_len++] = x->i;
                        W->store[store_len++] = x->j;
                    } while ((x = x->next) != NULL);
                } while (heap_len > 1 && mpoly_monomial_equal(heap[1].exp, exp, N));
            }

            if (store_len <= 2 * small_dot)
            {
                /* few products: multiply-subtract them directly */
                if (Aterm != NULL)
                    status |= gr_set(acc, Aterm, cctx);
                else
                    status |= gr_zero(acc, cctx);
                for (i = 0; i < store_len; i += 2)
                {
                    slong si = W->store[i], sj = W->store[i + 1];
                    status |= gr_submul(acc, si != sj ? GR_ENTRY(W->Q2, si, sz)
                                                      : GR_ENTRY(Q->coeffs, si, sz),
                                        GR_ENTRY(Q->coeffs, sj, sz), cctx);
                }
            }
            else
            {
                for (i = 0; i < store_len; i += 2)
                    GATHER(W->store[i], W->store[i + 1]);
                status |= _accumulate(acc, pp, W, dlen, Aterm, fast_dot, cctx);
            }

            /* the next product in each row taken */
            while (store_len > 0)
            {
                j = W->store[--store_len];
                i = W->store[--store_len];

                if (j < i)
                {
                    x = W->chain[i];
                    x->i = i;
                    x->j = j + 1;
                    x->next = NULL;

                    if (N == 1)
                        _mpoly_heap_insert1(heap1, Q->exps[i] + Q->exps[j + 1],
                                          x, &next_loc, &heap_len, maskhi);
                    else
                    {
                        mpoly_monomial_add_any_bits(W->exp_list[exp_next],
                                Q->exps + N * i, Q->exps + N * (j + 1), N, bits);
                        exp_next += _mpoly_heap_insert(heap, W->exp_list[exp_next],
                                         x, &next_loc, &heap_len, N, cmpmask);
                    }
                }
            }

            if (status != GR_SUCCESS)
            {
                status = GR_UNABLE;
                goto cleanup;
            }

            cstatus = gr_is_zero(acc, cctx);
            if (cstatus == T_TRUE)
                continue;
            if (cstatus == T_UNKNOWN)
            {
                status = GR_UNABLE;
                goto cleanup;
            }
        }
        else
        {
            status |= gr_set(acc, Aterm, cctx);
        }

        /* the new term q_k = acc / (2 q_0), and 2 q_k */
        if (!mpoly_monomial_divides_any_bits(Q->exps + N * Qlen, exp, Q->exps, N, mask, bits) ||
            mpoly_monomial_lt(Q->exps + N * Qlen, qlast, N, cmpmask))
        {
            status = GR_DOMAIN;
            goto cleanup;
        }

        if (lc_unit)
            cstatus = gr_mul(GR_ENTRY(Q->coeffs, Qlen, sz), acc, lc, cctx);
        else
            cstatus = gr_div(GR_ENTRY(Q->coeffs, Qlen, sz), acc, lc, cctx);
        if (cstatus != GR_SUCCESS)
        {
            status = cstatus;
            goto cleanup;
        }

        if (Qlen >= W->Q2alloc)
        {
            slong new_alloc = FLINT_MAX(2 * W->Q2alloc, W->alloc);
            new_alloc = FLINT_MAX(new_alloc, Qlen + 1);
            W->Q2 = flint_realloc(W->Q2, new_alloc * sz);
            _gr_vec_init(GR_ENTRY(W->Q2, W->Q2alloc, sz), new_alloc - W->Q2alloc, cctx);
            W->Q2alloc = new_alloc;
        }
        status |= gr_add(GR_ENTRY(W->Q2, Qlen, sz), GR_ENTRY(Q->coeffs, Qlen, sz),
                                            GR_ENTRY(Q->coeffs, Qlen, sz), cctx);

        if (Qlen >= W->alloc)
        {
            /* the root is getting long: try to prove A is not a square */
            if (Qlen > Alen && _is_proved_not_square(A, ++heuristic_count, state, ctx))
            {
                status = GR_DOMAIN;
                goto cleanup;
            }

            _work_grow(W, N, sz);
            heap1 = (mpoly_heap1_s *) W->heap;
            heap = (mpoly_heap_s *) W->heap;
        }

        /* the product q_k q_1 into the heap */
        x = W->chain[Qlen];
        x->i = Qlen;
        x->j = 1;
        x->next = NULL;

        if (N == 1)
            _mpoly_heap_insert1(heap1, Q->exps[Qlen] + Q->exps[1], x,
                                            &next_loc, &heap_len, maskhi);
        else
        {
            mpoly_monomial_add_any_bits(W->exp_list[exp_next], Q->exps + N * Qlen,
                                                        Q->exps + N, N, bits);
            exp_next += _mpoly_heap_insert(heap, W->exp_list[exp_next], x,
                                            &next_loc, &heap_len, N, cmpmask);
        }

        Qlen++;
    }

    _gr_mpoly_set_length(Q, Qlen, ctx);

cleanup:
    if (status != GR_SUCCESS)
        _gr_mpoly_set_length(Q, 0, ctx);

    _work_clear(W, cctx);
    flint_rand_clear(state);
    GR_TMP_CLEAR4(acc, t, pp, lc, cctx);
    flint_free(cmpmask);

    return status;
}

/* characteristic 2: halve the exponents (all of them first), square roots of
   the coefficients: over GF(2^d) the Frobenius to the power d - 1 */
static int
_gr_mpoly_sqrt_char2(gr_mpoly_t Q, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong sz = cctx->sizeof_elem;
    flint_bitcnt_t bits = A->bits;
    slong i, d, len = A->length, N = mpoly_words_per_exp(bits, GR_MPOLY_MCTX(ctx));
    ulong mask = (bits <= FLINT_BITS) ? mpoly_overflow_mask_sp(bits) : 0;
    int status = GR_SUCCESS;

    if (Q != A)
        gr_mpoly_fit_length_reset_bits(Q, len, bits, ctx);

    for (i = 0; i < len; i++)
    {
        if (!mpoly_monomial_halves_any_bits(Q->exps + N * i, A->exps + N * i, N, mask, bits))
        {
            _gr_mpoly_set_length(Q, 0, ctx);
            return GR_DOMAIN;
        }
    }

    if (gr_ctx_is_finite(cctx) == T_TRUE && gr_ctx_fq_degree(&d, cctx) == GR_SUCCESS)
    {
        if (d == 1)
        {
            if (Q != A)
                status |= _gr_vec_set(Q->coeffs, A->coeffs, len, cctx);
        }
        else
        {
            for (i = 0; i < len && status == GR_SUCCESS; i++)
                status |= gr_fq_frobenius(GR_ENTRY(Q->coeffs, i, sz),
                                          GR_ENTRY(A->coeffs, i, sz), d - 1, cctx);
        }
    }
    else
    {
        for (i = 0; i < len && status == GR_SUCCESS; i++)
            status = gr_sqrt(GR_ENTRY(Q->coeffs, i, sz), GR_ENTRY(A->coeffs, i, sz), cctx);
    }

    _gr_mpoly_set_length(Q, status == GR_SUCCESS ? len : 0, ctx);
    return status;
}

int
gr_mpoly_sqrt(gr_mpoly_t Q, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    truth_t two_zero;
    int status;
    gr_ptr two;

    if (A->length == 0)
        return gr_mpoly_zero(Q, ctx);

    if (gr_ctx_is_integral_domain(cctx) != T_TRUE)
        return GR_UNABLE;

    GR_TMP_INIT(two, cctx);
    status = gr_set_ui(two, 2, cctx);
    two_zero = gr_is_zero(two, cctx);
    GR_TMP_CLEAR(two, cctx);

    if (status != GR_SUCCESS || two_zero == T_UNKNOWN)
        return GR_UNABLE;

    if (two_zero == T_TRUE)
        return _gr_mpoly_sqrt_char2(Q, A, ctx);

    if (Q == A)
    {
        gr_mpoly_t T;
        gr_mpoly_init(T, ctx);
        status = _gr_mpoly_sqrt_heap(T, A, ctx);
        gr_mpoly_swap(Q, T, ctx);
        gr_mpoly_clear(T, ctx);
    }
    else
    {
        status = _gr_mpoly_sqrt_heap(Q, A, ctx);
    }

    return status;
}

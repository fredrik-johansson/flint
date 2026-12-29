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
#include "fmpz.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_mpoly.h"

/* Powers b^e: b^0, ..., b^(len - 1) are kept, extended on demand up to
   e < limit, and b^(2^i) for larger exponents. The limit grows with the
   length of the polynomial, as a table of that many powers costs no more
   than the products themselves. */
typedef struct
{
    gr_ptr pos;
    slong pos_len;
    slong pos_alloc;
    slong limit;
    int finite;
    gr_ptr tmp;
    gr_ptr bin;
    slong bin_len;
    slong bin_alloc;
}
_gr_pow_cache_struct;

static int
_gr_pow_cache_init(_gr_pow_cache_struct * T, gr_srcptr b, slong limit, gr_ctx_t cctx)
{
    int status = GR_SUCCESS;

    T->finite = (gr_ctx_is_finite(cctx) == T_TRUE);
    T->tmp = gr_heap_init(cctx);
    T->limit = FLINT_MAX(limit, 50);
    T->pos_alloc = 50;
    T->pos = gr_heap_init_vec(T->pos_alloc, cctx);
    status |= gr_one(T->pos, cctx);
    status |= gr_set(GR_ENTRY(T->pos, 1, cctx->sizeof_elem), b, cctx);
    T->pos_len = 2;
    T->bin = NULL;
    T->bin_len = 0;
    T->bin_alloc = 0;
    return status;
}

static void
_gr_pow_cache_clear(_gr_pow_cache_struct * T, gr_ctx_t cctx)
{
    gr_heap_clear_vec(T->pos, T->pos_alloc, cctx);
    gr_heap_clear(T->tmp, cctx);
    if (T->bin_alloc > 0)
        gr_heap_clear_vec(T->bin, T->bin_alloc, cctx);
}

/* b^(2^i), extending the table */
static int
_gr_pow_cache_bin(gr_ptr * res, _gr_pow_cache_struct * T, slong i, gr_ctx_t cctx)
{
    slong sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    if (i >= T->bin_alloc)
    {
        slong j, new_alloc = FLINT_MAX(i + 1, 2 * T->bin_alloc);
        gr_ptr t = gr_heap_init_vec(new_alloc, cctx);
        for (j = 0; j < T->bin_len; j++)
            gr_swap(GR_ENTRY(t, j, sz), GR_ENTRY(T->bin, j, sz), cctx);
        if (T->bin_alloc > 0)
            gr_heap_clear_vec(T->bin, T->bin_alloc, cctx);
        T->bin = t;
        T->bin_alloc = new_alloc;
    }

    if (T->bin_len == 0)
    {
        status |= gr_set(T->bin, GR_ENTRY(T->pos, 1, sz), cctx);
        T->bin_len = 1;
    }

    while (T->bin_len <= i)
    {
        status |= gr_sqr(GR_ENTRY(T->bin, T->bin_len, sz), GR_ENTRY(T->bin, T->bin_len - 1, sz), cctx);
        T->bin_len++;
    }

    *res = GR_ENTRY(T->bin, i, sz);
    return status;
}

/* res = a * b^e */
static int
_gr_pow_cache_mulpow_ui(gr_ptr res, gr_srcptr a, ulong e, _gr_pow_cache_struct * T, gr_ctx_t cctx)
{
    slong sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;
    gr_ptr p;
    slong i;

    if (e < (ulong) T->limit)
    {
        if ((slong) e >= T->pos_alloc)
        {
            slong j, new_alloc = FLINT_MIN(FLINT_MAX(e + 1, 2 * T->pos_alloc), T->limit);
            gr_ptr t = gr_heap_init_vec(new_alloc, cctx);
            for (j = 0; j < T->pos_len; j++)
                gr_swap(GR_ENTRY(t, j, sz), GR_ENTRY(T->pos, j, sz), cctx);
            gr_heap_clear_vec(T->pos, T->pos_alloc, cctx);
            T->pos = t;
            T->pos_alloc = new_alloc;
        }

        while (T->pos_len <= (slong) e)
        {
            status |= gr_mul(GR_ENTRY(T->pos, T->pos_len, sz),
                GR_ENTRY(T->pos, T->pos_len - 1, sz), GR_ENTRY(T->pos, 1, sz), cctx);
            T->pos_len++;
        }

        return status | gr_mul(res, a, GR_ENTRY(T->pos, e, sz), cctx);
    }

    /* products of the b^(2^i) in a finite ring; elsewhere, one power,
       as the intermediate products would only be larger */
    if (!T->finite)
    {
        status |= gr_pow_ui(T->tmp, GR_ENTRY(T->pos, 1, sz), e, cctx);
        return status | gr_mul(res, a, T->tmp, cctx);
    }

    status |= gr_set(res, a, cctx);
    for (i = 0; e != 0; i++, e >>= 1)
    {
        if (e & 1)
        {
            status |= _gr_pow_cache_bin(&p, T, i, cctx);
            status |= gr_mul(res, res, p, cctx);
        }
    }

    return status;
}

static int
_gr_pow_cache_mulpow_fmpz(gr_ptr res, gr_srcptr a, const fmpz_t e, _gr_pow_cache_struct * T, gr_ctx_t cctx)
{
    int status = GR_SUCCESS;

    if (fmpz_abs_fits_ui(e))
        return _gr_pow_cache_mulpow_ui(res, a, fmpz_get_ui(e), T, cctx);

    /* the ring decides whether so large a power can be computed */
    status |= gr_pow_fmpz(T->tmp, GR_ENTRY(T->pos, 1, cctx->sizeof_elem), e, cctx);
    return status | gr_mul(res, a, T->tmp, cctx);
}

/* A may alias B: term i of A is written after term i of B is read. */
static int
_gr_mpoly_evaluate_one(gr_mpoly_t A, const gr_mpoly_t B, slong var,
    _gr_pow_cache_struct * T, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong sz = cctx->sizeof_elem;
    slong i, N, off, shift = 0;
    ulong * cmpmask, * one, * tmp;
    slong Blen = B->length;
    flint_bitcnt_t bits = B->bits;
    int sp = (bits <= FLINT_BITS);
    ulong mask = sp ? (-UWORD(1)) >> (FLINT_BITS - bits) : 0;
    slong Alen;
    gr_ptr Acoeffs;
    ulong * Aexps;
    fmpz_t k;
    int need_sort = 0, cmp;
    int status = GR_SUCCESS;
    int is_fmpz = (cctx->which_ring == GR_CTX_FMPZ);
    TMP_INIT;

    TMP_START;
    fmpz_init(k);

    if (A != B)
        gr_mpoly_fit_length_reset_bits(A, Blen, bits, ctx);

    Acoeffs = A->coeffs;
    Aexps = A->exps;

    N = mpoly_words_per_exp(bits, mctx);
    cmpmask = (ulong *) TMP_ALLOC(3 * N * sizeof(ulong));
    one = cmpmask + N;
    tmp = one + N;

    if (sp)
        mpoly_gen_monomial_offset_shift_sp(one, &off, &shift, var, bits, mctx);
    else
        off = mpoly_gen_monomial_offset_mp(one, var, bits, mctx);

    mpoly_get_cmpmask(cmpmask, N, bits, mctx);

    /* Shallow elements: the powers are gathered into a vector, and one
       vector product makes the coefficients before the exponents are
       compacted; zero is the element with all words zero. */
    if (sp && _gr_ctx_has_shallow_elements(cctx) && sz % sizeof(ulong) == 0)
    {
        slong w = sz / sizeof(ulong), j;
        ulong e, maxe = 0;
        gr_ptr P;
        ulong * Pw;
        int iszero;

        for (i = 0; i < Blen; i++)
        {
            e = (B->exps[N * i + off] >> shift) & mask;
            maxe = FLINT_MAX(maxe, e);
        }

        if (maxe < (ulong) T->limit)
        {
            gr_ptr dummy = gr_heap_init(cctx);

            /* extend the table to maxe; the argument must not point into
               the table, which may move */
            status |= gr_one(dummy, cctx);
            status |= _gr_pow_cache_mulpow_ui(dummy, dummy, maxe, T, cctx);
            gr_heap_clear(dummy, cctx);

            P = flint_malloc(Blen * sz);
            Pw = (ulong *) P;
            for (i = 0; i < Blen; i++)
            {
                const ulong * src;
                e = (B->exps[N * i + off] >> shift) & mask;
                src = (const ulong *) GR_ENTRY(T->pos, e, sz);
                for (j = 0; j < w; j++)
                    Pw[w * i + j] = src[j];
            }

            status |= _gr_vec_mul(Acoeffs, B->coeffs, P, Blen, cctx);
            flint_free(P);

            Alen = 0;
            if (w == 1)
            {
                /* one word per element: plain word moves, and zero tests
                   on the word, valid for shallow elements */
                ulong * Aw = (ulong *) Acoeffs;

                for (i = 0; i < Blen && status == GR_SUCCESS; i++)
                {
                    if (Aw[i] == 0)
                        continue;

                    e = (B->exps[N * i + off] >> shift) & mask;
                    Aw[Alen] = Aw[i];
                    mpoly_monomial_msub(Aexps + N * Alen, B->exps + N * i, e, one, N);

                    if (Alen > 0)
                    {
                        cmp = mpoly_monomial_cmp(Aexps + N * (Alen - 1), Aexps + N * Alen, N, cmpmask);
                        if (cmp == 0)
                        {
                            status |= gr_add(Aw + Alen - 1, Aw + Alen - 1, Aw + Alen, cctx);
                            Alen -= (Aw[Alen - 1] == 0);
                            continue;
                        }
                        need_sort |= (cmp < 0);
                    }
                    Alen++;
                }
            }
            else
            {
                for (i = 0; i < Blen && status == GR_SUCCESS; i++)
                {
                    const ulong * cw = (const ulong *) GR_ENTRY(Acoeffs, i, sz);

                    iszero = 1;
                    for (j = 0; j < w; j++)
                        iszero &= (cw[j] == 0);
                    if (iszero)
                        continue;

                    e = (B->exps[N * i + off] >> shift) & mask;
                    if (Alen != i)
                    {
                        ulong * dw = (ulong *) GR_ENTRY(Acoeffs, Alen, sz);
                        for (j = 0; j < w; j++)
                            dw[j] = cw[j];
                    }
                    mpoly_monomial_msub(Aexps + N * Alen, B->exps + N * i, e, one, N);

                    if (Alen > 0)
                    {
                        cmp = mpoly_monomial_cmp(Aexps + N * (Alen - 1), Aexps + N * Alen, N, cmpmask);
                        if (cmp == 0)
                        {
                            const ulong * aw;
                            status |= gr_add(GR_ENTRY(Acoeffs, Alen - 1, sz), GR_ENTRY(Acoeffs, Alen - 1, sz),
                                                GR_ENTRY(Acoeffs, Alen, sz), cctx);
                            aw = (const ulong *) GR_ENTRY(Acoeffs, Alen - 1, sz);
                            iszero = 1;
                            for (j = 0; j < w; j++)
                                iszero &= (aw[j] == 0);
                            Alen -= iszero;
                            continue;
                        }
                        need_sort |= (cmp < 0);
                    }
                    Alen++;
                }
            }

            goto done;
        }
    }

    Alen = 0;
    for (i = 0; i < Blen; i++)
    {
        gr_ptr c = GR_ENTRY(Acoeffs, Alen, sz);

        if (sp)
        {
            ulong e = (B->exps[N * i + off] >> shift) & mask;

            /* over fmpz, products from the table without the method table */
            if (is_fmpz && e < (ulong) T->pos_len)
            {
                fmpz_mul((fmpz *) c, ((const fmpz *) B->coeffs) + i, ((const fmpz *) T->pos) + e);
                if (fmpz_is_zero((fmpz *) c))
                    continue;
            }
            else
            {
                status |= _gr_pow_cache_mulpow_ui(c, GR_ENTRY(B->coeffs, i, sz), e, T, cctx);
                if (status != GR_SUCCESS)
                    break;
                if (gr_is_zero(c, cctx) == T_TRUE)
                    continue;
            }
            mpoly_monomial_msub(Aexps + N * Alen, B->exps + N * i, e, one, N);
        }
        else
        {
            fmpz_set_ui_array(k, B->exps + N * i + off, bits / FLINT_BITS);
            status |= _gr_pow_cache_mulpow_fmpz(c, GR_ENTRY(B->coeffs, i, sz), k, T, cctx);
            if (status != GR_SUCCESS)
                break;
            if (gr_is_zero(c, cctx) == T_TRUE)
                continue;
            mpoly_monomial_mul_fmpz(tmp, one, N, k);
            mpoly_monomial_sub_mp(Aexps + N * Alen, B->exps + N * i, tmp, N);
        }

        if (Alen < 1)
        {
            Alen = 1;
            continue;
        }

        cmp = mpoly_monomial_cmp(Aexps + N * (Alen - 1), Aexps + N * Alen, N, cmpmask);
        if (cmp != 0)
        {
            need_sort |= (cmp < 0);
            Alen++;
            continue;
        }

        if (is_fmpz)
        {
            fmpz_add(((fmpz *) Acoeffs) + Alen - 1, ((fmpz *) Acoeffs) + Alen - 1, (fmpz *) c);
            Alen -= fmpz_is_zero(((fmpz *) Acoeffs) + Alen - 1);
        }
        else
        {
            status |= gr_add(GR_ENTRY(Acoeffs, Alen - 1, sz), GR_ENTRY(Acoeffs, Alen - 1, sz), c, cctx);
            Alen -= (gr_is_zero(GR_ENTRY(Acoeffs, Alen - 1, sz), cctx) == T_TRUE);
        }
    }

done:
    A->length = Alen;

    fmpz_clear(k);
    TMP_END;

    if (status != GR_SUCCESS)
        return status | gr_mpoly_zero(A, ctx);

    if (need_sort)
    {
        gr_mpoly_sort_terms(A, ctx);
        status |= gr_mpoly_combine_like_terms(A, ctx);
    }

    return status;
}

int
gr_mpoly_evaluate_one(gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_srcptr val, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    _gr_pow_cache_struct T[1];
    int status;

    if (var < 0 || var >= GR_MPOLY_NVARS(ctx))
        return GR_DOMAIN;

    if (B->length == 0)
        return gr_mpoly_zero(A, ctx);

    /* A table of powers growing with the length only pays off when the
       powers do not grow; otherwise powers past 100 are made directly. */
    status = _gr_pow_cache_init(T, val, (gr_ctx_is_finite(cctx) == T_TRUE) ?
                FLINT_MIN(2 * B->length, WORD(1) << 16) : 100, cctx);
    if (status == GR_SUCCESS)
        status = _gr_mpoly_evaluate_one(A, B, var, T, ctx);
    else
        status |= gr_mpoly_zero(A, ctx);
    _gr_pow_cache_clear(T, cctx);

    return status;
}

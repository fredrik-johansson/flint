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
#include "nmod.h"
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
    int pos_owned;      /* pos is on the heap, not the caller's buffer */
}
_gr_pow_cache_struct;

#define POW_CACHE_BUF 8

/* buf is NULL or POW_CACHE_BUF initialized entries, which the caller
   clears */
static int
_gr_pow_cache_init(_gr_pow_cache_struct * T, gr_srcptr b, slong limit, gr_ptr buf, gr_ctx_t cctx)
{
    int status = GR_SUCCESS;

    T->finite = (gr_ctx_is_finite(cctx) == T_TRUE);
    T->tmp = NULL;
    T->limit = FLINT_MAX(limit, 50);
    T->pos_alloc = POW_CACHE_BUF;
    T->pos_owned = (buf == NULL);
    T->pos = (buf == NULL) ? gr_heap_init_vec(T->pos_alloc, cctx) : buf;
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
    if (T->pos_owned)
        gr_heap_clear_vec(T->pos, T->pos_alloc, cctx);
    if (T->tmp != NULL)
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

/* res = a * b^e, or b^e if a is NULL */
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
            if (T->pos_owned)
                gr_heap_clear_vec(T->pos, T->pos_alloc, cctx);
            T->pos_owned = 1;
            T->pos = t;
            T->pos_alloc = new_alloc;
        }

        while (T->pos_len <= (slong) e)
        {
            status |= gr_mul(GR_ENTRY(T->pos, T->pos_len, sz),
                GR_ENTRY(T->pos, T->pos_len - 1, sz), GR_ENTRY(T->pos, 1, sz), cctx);
            T->pos_len++;
        }

        if (a == NULL)
            return status | gr_set(res, GR_ENTRY(T->pos, e, sz), cctx);
        return status | gr_mul(res, a, GR_ENTRY(T->pos, e, sz), cctx);
    }

    /* products of the b^(2^i) in a finite ring; elsewhere, one power,
       as the intermediate products would only be larger */
    if (!T->finite)
    {
        if (a == NULL)
            return gr_pow_ui(res, GR_ENTRY(T->pos, 1, sz), e, cctx);
        if (T->tmp == NULL)
            T->tmp = gr_heap_init(cctx);
        status |= gr_pow_ui(T->tmp, GR_ENTRY(T->pos, 1, sz), e, cctx);
        return status | gr_mul(res, a, T->tmp, cctx);
    }

    /* e >= limit >= 2 here */
    status |= _gr_pow_cache_bin(&p, T, FLINT_BIT_COUNT(e) - 1, cctx);
    i = flint_ctz(e);
    p = GR_ENTRY(T->bin, i, sz);
    e >>= i;
    e >>= 1;
    i++;

    if (a != NULL)
    {
        status |= gr_mul(res, a, p, cctx);
    }
    else if (e == 0)
    {
        return status | gr_set(res, p, cctx);
    }
    else
    {
        /* the first product without copying a power */
        slong k = flint_ctz(e);
        e >>= k;
        i += k;
        status |= gr_mul(res, p, GR_ENTRY(T->bin, i, sz), cctx);
        e >>= 1;
        i++;
    }

    for ( ; e != 0; e >>= 1, i++)
        if (e & 1)
            status |= gr_mul(res, res, GR_ENTRY(T->bin, i, sz), cctx);

    return status;
}

static int
_gr_pow_cache_mulpow_fmpz(gr_ptr res, gr_srcptr a, const fmpz_t e, _gr_pow_cache_struct * T, gr_ctx_t cctx)
{
    int status = GR_SUCCESS;

    if (fmpz_abs_fits_ui(e))
        return _gr_pow_cache_mulpow_ui(res, a, fmpz_get_ui(e), T, cctx);

    /* the ring decides whether so large a power can be computed */
    if (a == NULL)
        return gr_pow_fmpz(res, GR_ENTRY(T->pos, 1, cctx->sizeof_elem), e, cctx);
    if (T->tmp == NULL)
        T->tmp = gr_heap_init(cctx);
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
                FLINT_MIN(2 * B->length, WORD(1) << 16) : 100, NULL, cctx);
    if (status == GR_SUCCESS)
        status = _gr_mpoly_evaluate_one(A, B, var, T, ctx);
    else
        status |= gr_mpoly_zero(A, ctx);
    _gr_pow_cache_clear(T, cctx);

    return status;
}

/* The value of A at x_j = vals[j]: the monomials are evaluated a block at
   a time from tables of powers of each value, skipping zero exponents, and
   combined with the coefficients by one dot product per block. */
#define EVAL_BLOCK 256
#define EVAL_SMALL 4

/* res = b^e for e >= 2, by squaring and multiplying when e is small: some
   rings' pow_ui (such as Z/nZ for multiword n) has a setup cost that
   dominates for small exponents */
static int
_gr_pow_ui_small(gr_ptr res, gr_srcptr b, ulong e, gr_ctx_t cctx)
{
    int i, status = GR_SUCCESS;

    if (e >= 16)
        return gr_pow_ui(res, b, e, cctx);

    i = FLINT_BIT_COUNT(e) - 2;
    status |= gr_sqr(res, b, cctx);
    if ((e >> i) & 1)
        status |= gr_mul(res, res, b, cctx);
    for (i--; i >= 0; i--)
    {
        status |= gr_sqr(res, res, cctx);
        if ((e >> i) & 1)
            status |= gr_mul(res, res, b, cctx);
    }

    return status;
}

/* one variable: Horner's rule with the gaps between the exponents, which
   decrease as the terms are sorted */
static int
_gr_mpoly_evaluate_univar(gr_ptr res, const gr_mpoly_t A, gr_srcptr v, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, len = A->length, sz = cctx->sizeof_elem;
    slong N = mpoly_words_per_exp(A->bits, mctx);
    flint_bitcnt_t bits = A->bits;
    gr_ptr acc, p;
    int status = GR_SUCCESS;

    GR_TMP_INIT2(acc, p, cctx);
    status |= gr_set(acc, A->coeffs, cctx);

    if (bits <= FLINT_BITS)
    {
        slong off, shift;
        ulong mask = (-UWORD(1)) >> (FLINT_BITS - bits), e, f, d;

        mpoly_gen_offset_shift_sp(&off, &shift, 0, bits, mctx);
        e = (A->exps[off] >> shift) & mask;

        for (i = 1; i <= len && status == GR_SUCCESS; i++)
        {
            f = (i < len) ? (A->exps[N * i + off] >> shift) & mask : 0;
            d = e - f;
            if (d == 1)
            {
                status |= gr_mul(acc, acc, v, cctx);
            }
            else if (d != 0)
            {
                status |= _gr_pow_ui_small(p, v, d, cctx);
                status |= gr_mul(acc, acc, p, cctx);
            }
            if (i < len)
                status |= gr_add(acc, acc, GR_ENTRY(A->coeffs, i, sz), cctx);
            e = f;
        }
    }
    else
    {
        slong off = mpoly_gen_offset_mp(0, bits, mctx), wpf = bits / FLINT_BITS;
        fmpz_t e, f, d;

        fmpz_init(e);
        fmpz_init(f);
        fmpz_init(d);
        fmpz_set_ui_array(e, A->exps + off, wpf);

        for (i = 1; i <= len && status == GR_SUCCESS; i++)
        {
            if (i < len)
                fmpz_set_ui_array(f, A->exps + N * i + off, wpf);
            else
                fmpz_zero(f);
            fmpz_sub(d, e, f);
            if (fmpz_is_one(d))
            {
                status |= gr_mul(acc, acc, v, cctx);
            }
            else if (!fmpz_is_zero(d))
            {
                status |= gr_pow_fmpz(p, v, d, cctx);
                status |= gr_mul(acc, acc, p, cctx);
            }
            if (i < len)
                status |= gr_add(acc, acc, GR_ENTRY(A->coeffs, i, sz), cctx);
            fmpz_swap(e, f);
        }

        fmpz_clear(e);
        fmpz_clear(f);
        fmpz_clear(d);
    }

    if (status == GR_SUCCESS)
        gr_swap(res, acc, cctx);

    GR_TMP_CLEAR2(acc, p, cctx);

    return status;
}

/* few terms: powers made directly, without tables */
static int
_gr_mpoly_evaluate_small(gr_ptr res, const gr_mpoly_t A, gr_srcptr vals, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, nvars = mctx->nvars, sz = cctx->sizeof_elem;
    slong N = mpoly_words_per_exp(A->bits, mctx);
    int sp = (A->bits <= FLINT_BITS);
    fmpz * e = NULL;
    ulong * u = NULL;
    gr_ptr acc, t, p;
    gr_srcptr cur, c;
    int status = GR_SUCCESS;
    TMP_INIT;

    TMP_START;
    if (sp)
    {
        u = TMP_ARRAY_ALLOC(nvars, ulong);
    }
    else
    {
        e = TMP_ARRAY_ALLOC(nvars, fmpz);
        for (j = 0; j < nvars; j++)
            fmpz_init(e + j);
    }
    GR_TMP_INIT3(acc, t, p, cctx);

    for (i = 0; i < A->length; i++)
    {
        if (sp)
            mpoly_get_monomial_ui(u, A->exps + N * i, A->bits, mctx);
        else
            mpoly_get_monomial_ffmpz(e, A->exps + N * i, A->bits, mctx);

        /* cur is the monomial value: NULL for 1, a value itself, or t */
        cur = NULL;
        for (j = 0; j < nvars; j++)
        {
            gr_srcptr v = GR_ENTRY(vals, j, sz);
            int one;

            if (sp ? u[j] == 0 : fmpz_is_zero(e + j))
                continue;

            one = sp ? (u[j] == 1) : fmpz_is_one(e + j);

            if (cur == NULL && one)
            {
                cur = v;
                continue;
            }

            if (!one)
                status |= sp ? _gr_pow_ui_small(p, v, u[j], cctx) : gr_pow_fmpz(p, v, e + j, cctx);

            if (cur == NULL)
                gr_swap(t, p, cctx);
            else
                status |= gr_mul(t, cur, one ? v : p, cctx);
            cur = t;
        }

        c = GR_ENTRY(A->coeffs, i, sz);
        if (i == 0)
            status |= (cur == NULL) ? gr_set(acc, c, cctx) : gr_mul(acc, c, cur, cctx);
        else
            status |= (cur == NULL) ? gr_add(acc, acc, c, cctx) : gr_addmul(acc, c, cur, cctx);
    }

    if (status == GR_SUCCESS)
        gr_swap(res, acc, cctx);

    GR_TMP_CLEAR3(acc, t, p, cctx);
    if (!sp)
        for (j = 0; j < nvars; j++)
            fmpz_clear(e + j);
    TMP_END;

    return status;
}


/* The monomial values of a block of terms over Z/nZ with single-word
   exponents: a product of table entries per term, without branches on the
   exponents except to extend a table. */
static int
_eval_monomials_nmod_sp(ulong * m, const ulong * exps, slong N, slong blen,
    slong nvars, const slong * offsets, const slong * shifts, ulong mask,
    _gr_pow_cache_struct * T, nmod_t mod, gr_ctx_t cctx)
{
    slong j, k;
    ulong r, e, t;
    int status = GR_SUCCESS;

    for (k = 0; k < blen; k++)
    {
        const ulong * exp = exps + N * k;

        r = 1;
        for (j = 0; j < nvars; j++)
        {
            e = (exp[offsets[j]] >> shifts[j]) & mask;

            if (e < (ulong) T[j].pos_len)
            {
                t = ((const ulong *) T[j].pos)[e];
            }
            else if (e < (ulong) T[j].limit)
            {
                /* extends the table */
                status |= _gr_pow_cache_mulpow_ui(&t, NULL, e, T + j, cctx);
            }
            else
            {
                /* a product of the cached b^(2^i) */
                slong b = FLINT_BIT_COUNT(e) - 1, l;
                gr_ptr q;

                if (b >= T[j].bin_len)
                    status |= _gr_pow_cache_bin(&q, T + j, b, cctx);
                q = T[j].bin;

                t = ((const ulong *) q)[b];
                for (l = 0; l < b; l++)
                    if ((e >> l) & 1)
                        t = nmod_mul(t, ((const ulong *) q)[l], mod);
            }

            r = (j == 0) ? t : nmod_mul(r, t, mod);
        }

        m[k] = r;
    }

    return status;
}


int
gr_mpoly_evaluate(gr_ptr res, const gr_mpoly_t A, gr_srcptr vals, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, k, nvars = mctx->nvars, sz = cctx->sizeof_elem;
    slong len = A->length, blen, N;
    flint_bitcnt_t bits = A->bits;
    ulong mask;
    slong * offsets, * shifts, * degs;
    _gr_pow_cache_struct * T;
    gr_ptr m, acc, s, buf;
    slong alloc;
    fmpz_t e;
    int status = GR_SUCCESS, finite;
    int is_nmod = (cctx->which_ring == GR_CTX_NMOD);
    nmod_t mod = {0};
    TMP_INIT;

    if (len == 0)
        return gr_zero(res, cctx);

    if (is_nmod)
        mod = NMOD_CTX(cctx);

    if (nvars == 0)
        return gr_set(res, A->coeffs, cctx);

    /* Horner unless the gaps between the exponents are large on average */
    if (nvars == 1 && (A->bits > FLINT_BITS ||
                mpoly_degree_si(A->exps, 1, A->bits, 0, mctx) <= 32 * len))
        return _gr_mpoly_evaluate_univar(res, A, vals, ctx);

    if (len <= EVAL_SMALL)
        return _gr_mpoly_evaluate_small(res, A, vals, ctx);

    TMP_START;

    N = mpoly_words_per_exp(bits, mctx);
    mask = (bits <= FLINT_BITS) ? (-UWORD(1)) >> (FLINT_BITS - bits) : 0;
    finite = (gr_ctx_is_finite(cctx) == T_TRUE);

    T = TMP_ARRAY_ALLOC(nvars, _gr_pow_cache_struct);
    degs = NULL;
    if (bits <= FLINT_BITS)
    {
        degs = TMP_ARRAY_ALLOC(nvars, slong);
        mpoly_degrees_si(degs, A->exps, len, bits, mctx);
    }
    offsets = TMP_ARRAY_ALLOC(2 * nvars, slong);
    shifts = offsets + nvars;

    /* the block of monomial values, two scalars, and the start of each
       table of powers, in one allocation */
    blen = FLINT_MIN(len, EVAL_BLOCK);
    alloc = blen + 2 + nvars * POW_CACHE_BUF;
    GR_TMP_INIT_VEC(m, alloc, cctx);
    acc = GR_ENTRY(m, blen, sz);
    s = GR_ENTRY(m, blen + 1, sz);
    buf = GR_ENTRY(m, blen + 2, sz);

    for (j = 0; j < nvars; j++)
    {
        if (bits <= FLINT_BITS)
            mpoly_gen_offset_shift_sp(offsets + j, shifts + j, j, bits, mctx);
        else
            offsets[j] = mpoly_gen_offset_mp(j, bits, mctx);

        status |= _gr_pow_cache_init(T + j, GR_ENTRY(vals, j, sz), 0,
                            GR_ENTRY(buf, j * POW_CACHE_BUF, sz), cctx);
        /* A table of b^e for e below twice the length (at most 100 entries
           in infinite rings, whose powers grow) costs no more than the
           products, unless the degree is so much larger than the length
           that few exponents fall in it. Above the table, products of the
           cached b^(2^i) beat a fresh power for every term. */
        T[j].limit = FLINT_MIN(2 * len, finite ? (WORD(1) << 16) : 100);
        if (degs != NULL && degs[j] > 8 * len)
            T[j].limit = 2;
        T[j].finite = 1;
    }

    fmpz_init(e);

    for (i = 0; i < len && status == GR_SUCCESS; i += blen)
    {
        blen = FLINT_MIN(len - i, EVAL_BLOCK);

        if (is_nmod && bits <= FLINT_BITS)
        {
            status |= _eval_monomials_nmod_sp(m, A->exps + N * i, N, blen,
                                nvars, offsets, shifts, mask, T, mod, cctx);
        }
        else for (k = 0; k < blen; k++)
        {
            const ulong * exp = A->exps + N * (i + k);
            gr_ptr mk = GR_ENTRY(m, k, sz);
            int started = 0;

            for (j = 0; j < nvars; j++)
            {
                if (bits <= FLINT_BITS)
                {
                    ulong ej = (exp[offsets[j]] >> shifts[j]) & mask;
                    if (ej == 0)
                        continue;
                    status |= _gr_pow_cache_mulpow_ui(mk, started ? mk : NULL,
                                                            ej, T + j, cctx);
                }
                else
                {
                    fmpz_set_ui_array(e, exp + offsets[j], bits / FLINT_BITS);
                    if (fmpz_is_zero(e))
                        continue;
                    status |= _gr_pow_cache_mulpow_fmpz(mk, started ? mk : NULL,
                                                             e, T + j, cctx);
                }
                started = 1;
            }

            if (!started)
                status |= gr_one(mk, cctx);
        }

        if (i == 0)
        {
            status |= _gr_vec_dot(acc, NULL, 0, A->coeffs, m, blen, cctx);
        }
        else
        {
            status |= _gr_vec_dot(s, acc, 0, GR_ENTRY(A->coeffs, i, sz), m, blen, cctx);
            gr_swap(acc, s, cctx);
        }
    }

    if (status == GR_SUCCESS)
        gr_swap(res, acc, cctx);

    fmpz_clear(e);
    for (j = 0; j < nvars; j++)
        _gr_pow_cache_clear(T + j, cctx);
    GR_TMP_CLEAR_VEC(m, alloc, cctx);

    TMP_END;

    return status;
}

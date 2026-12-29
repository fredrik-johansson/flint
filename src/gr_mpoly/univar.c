/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdio.h>
#include <string.h>
#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "gr_mpoly.h"

void
gr_mpoly_univar_init(gr_mpoly_univar_t A, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    A->coeffs = NULL;
    A->exps = NULL;
    A->alloc = 0;
    A->length = 0;
}

void
gr_mpoly_univar_clear(gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
{
    slong i;

    for (i = 0; i < A->alloc; i++)
    {
        gr_mpoly_clear(A->coeffs + i, ctx);
        fmpz_clear(A->exps + i);
    }

    if (A->coeffs)
        flint_free(A->coeffs);

    if (A->exps)
        flint_free(A->exps);
}

void
gr_mpoly_univar_fit_length(gr_mpoly_univar_t A, slong length, gr_mpoly_ctx_t ctx)
{
    slong i;
    slong old_alloc = A->alloc;
    slong new_alloc = FLINT_MAX(length, 2 * A->alloc);

    if (length <= old_alloc)
        return;

    A->exps = flint_realloc(A->exps, new_alloc * sizeof(fmpz));
    A->coeffs = flint_realloc(A->coeffs, new_alloc * sizeof(gr_mpoly_struct));

    for (i = old_alloc; i < new_alloc; i++)
    {
        fmpz_init(A->exps + i);
        gr_mpoly_init(A->coeffs + i, ctx);
    }

    A->alloc = new_alloc;
}

int
gr_mpoly_univar_set(gr_mpoly_univar_t A, const gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx)
{
    slong i;
    int status = GR_SUCCESS;

    if (A == B)
        return GR_SUCCESS;

    gr_mpoly_univar_fit_length(A, B->length, ctx);

    for (i = 0; i < B->length; i++)
    {
        status |= gr_mpoly_set(A->coeffs + i, B->coeffs + i, ctx);
        fmpz_set(A->exps + i, B->exps + i);
    }

    A->length = B->length;
    return status;
}

int
gr_mpoly_univar_set_coeff_ui(gr_mpoly_univar_t A, ulong e, const gr_mpoly_t c, gr_mpoly_ctx_t ctx)
{
    slong i, j;
    int status;

    for (i = A->length; i >= 0; i--)
    {
        int cmp = (i > 0) ? fmpz_cmp_ui(A->exps + i - 1, e) : 1;

        if (cmp > 0)
        {
            if (gr_mpoly_is_zero(c, ctx) == T_TRUE)
                return GR_SUCCESS;

            gr_mpoly_univar_fit_length(A, A->length + 1, ctx);

            /* shift the terms i, ..., length - 1 up by one */
            for (j = A->length; j > i; j--)
            {
                gr_mpoly_swap(A->coeffs + j - 1, A->coeffs + j, ctx);
                fmpz_swap(A->exps + j - 1, A->exps + j);
            }

            A->length++;

            fmpz_set_ui(A->exps + i, e);
            return gr_mpoly_set(A->coeffs + i, c, ctx);
        }
        else if (cmp == 0)
        {
            /* the term with exponent e is at index i - 1 */
            status = gr_mpoly_set(A->coeffs + i - 1, c, ctx);

            if (gr_mpoly_is_zero(A->coeffs + i - 1, ctx) != T_TRUE)
                return status;

            A->length--;

            for (j = i - 1; j < A->length; j++)
            {
                gr_mpoly_swap(A->coeffs + j, A->coeffs + j + 1, ctx);
                fmpz_swap(A->exps + j, A->exps + j + 1);
            }

            return status;
        }
    }

    FLINT_ASSERT(0 && "unreachable");
    return GR_SUCCESS;
}

int
gr_mpoly_univar_degree_fits_si(const gr_mpoly_univar_t A, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    return A->length == 0 || fmpz_fits_si(A->exps + 0);
}

slong
gr_mpoly_univar_get_term_exp_si(gr_mpoly_univar_t A, slong i, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    FLINT_ASSERT((ulong) i < (ulong) A->length);
    return fmpz_get_si(A->exps + i);
}

truth_t
gr_mpoly_univar_is_canonical(const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
{
    slong i;
    truth_t res = T_TRUE, t;

    for (i = 0; i < A->length; i++)
    {
        if (fmpz_sgn(A->exps + i) < 0)
            return T_FALSE;
        if (i + 1 < A->length && fmpz_cmp(A->exps + i, A->exps + i + 1) <= 0)
            return T_FALSE;

        t = gr_mpoly_is_canonical(A->coeffs + i, ctx);
        if (t == T_FALSE)
            return T_FALSE;
        res = truth_and(res, t);

        t = gr_mpoly_is_zero(A->coeffs + i, ctx);
        if (t == T_TRUE)
            return T_FALSE;
        res = truth_and(res, truth_not(t));
    }

    return res;
}

int
gr_mpoly_univar_write_pretty(gr_stream_t out, const gr_mpoly_univar_t A, const char * x, gr_mpoly_ctx_t ctx)
{
    slong i;
    int status = GR_SUCCESS;

    if (A->length == 0)
        return gr_stream_write(out, "0");

    for (i = 0; i < A->length; i++)
    {
        if (i != 0)
            status |= gr_stream_write(out, " + ");
        status |= gr_stream_write(out, "(");
        status |= gr_mpoly_write_pretty(out, A->coeffs + i, ctx);
        status |= gr_stream_write(out, ")*");
        status |= gr_stream_write(out, x);
        status |= gr_stream_write(out, "^");
        status |= gr_stream_write_fmpz(out, A->exps + i);
    }

    return status;
}

int
gr_mpoly_univar_print_pretty(const gr_mpoly_univar_t A, const char * x, gr_mpoly_ctx_t ctx)
{
    gr_stream_t out;
    gr_stream_init_file(out, stdout);
    return gr_mpoly_univar_write_pretty(out, A, x, ctx);
}

/* Conversion to univariate form *********************************************/

static void
_tree_data_clear_sp(gr_mpoly_univar_t A, mpoly_rbtree_ui_t tree, slong idx, gr_mpoly_ctx_t ctx)
{
    mpoly_rbnode_ui_struct * nodes = tree->nodes + 2;
    gr_mpoly_struct * data = (gr_mpoly_struct *) tree->data;

    if (idx < 0)
        return;

    _tree_data_clear_sp(A, tree, nodes[idx].right, ctx);

    FLINT_ASSERT(A->length < A->alloc);

    fmpz_set_ui(A->exps + A->length, nodes[idx].key);
    gr_mpoly_swap(A->coeffs + A->length, data + idx, ctx);
    A->length++;

    gr_mpoly_clear(data + idx, ctx);

    _tree_data_clear_sp(A, tree, nodes[idx].left, ctx);
}

static void
_tree_data_clear_mp(gr_mpoly_univar_t A, mpoly_rbtree_fmpz_t tree, slong idx, gr_mpoly_ctx_t ctx)
{
    mpoly_rbnode_fmpz_struct * nodes = tree->nodes + 2;
    gr_mpoly_struct * data = (gr_mpoly_struct *) tree->data;

    if (idx < 0)
        return;

    _tree_data_clear_mp(A, tree, nodes[idx].right, ctx);

    FLINT_ASSERT(A->length < A->alloc);

    fmpz_set(A->exps + A->length, nodes[idx].key);
    gr_mpoly_swap(A->coeffs + A->length, data + idx, ctx);
    A->length++;

    gr_mpoly_clear(data + idx, ctx);

    _tree_data_clear_mp(A, tree, nodes[idx].left, ctx);
}

/* Copies one coefficient: shallow is 1 for elements of one word, 2 for
   whole words, 3 for other shallow data and 0 for a call to set (or
   fmpz_set over fmpz). */
static inline int
_copy_coeff(gr_ptr dst, gr_srcptr src, slong sz, int shallow, int is_fmpz,
                                    gr_method_unary_op set, gr_ctx_t cctx)
{
    if (shallow == 1)
    {
        *(ulong *) dst = *(const ulong *) src;
    }
    else if (shallow == 2)
    {
        slong w;
        for (w = 0; w < sz / (slong) sizeof(ulong); w++)
            ((ulong *) dst)[w] = ((const ulong *) src)[w];
    }
    else if (shallow == 3)
    {
        memcpy(dst, src, sz);
    }
    else if (is_fmpz)
    {
        fmpz_set((fmpz *) dst, (const fmpz *) src);
    }
    else
    {
        return set(dst, src, cctx);
    }

    return GR_SUCCESS;
}

static int
_shallow_kind(gr_ctx_t cctx)
{
    slong sz = cctx->sizeof_elem;
    return !_gr_ctx_has_shallow_elements(cctx) ? 0 :
                (sz == sizeof(ulong)) ? 1 : (sz % sizeof(ulong) == 0) ? 2 : 3;
}

/* For shallow elements, which need no initialisation, the new storage is
   left as it is: it is written before it is read. */
static void
_fit_length_shallow(gr_mpoly_t A, slong len, slong N, int shallow, gr_mpoly_ctx_t ctx)
{
    if (!shallow)
    {
        gr_mpoly_fit_length(A, len, ctx);
        return;
    }

    if (len > A->coeffs_alloc)
    {
        slong new_alloc = FLINT_MAX(FLINT_MAX(len, 2 * A->coeffs_alloc), 4);
        A->coeffs = flint_realloc(A->coeffs, new_alloc * GR_MPOLY_CCTX(ctx)->sizeof_elem);
        A->coeffs_alloc = new_alloc;
    }

    if (N * len > A->exps_alloc)
    {
        A->exps_alloc = FLINT_MAX(FLINT_MAX(N * len, 2 * A->exps_alloc), 4 * N);
        A->exps = flint_realloc(A->exps, A->exps_alloc * sizeof(ulong));
    }
}

/* The coefficients of A are made with the bits of B. */
int
gr_mpoly_to_univar(gr_mpoly_univar_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_method_unary_op set = GR_UNARY_OP(cctx, SET);
    slong sz = cctx->sizeof_elem;
    flint_bitcnt_t bits = B->bits;
    slong N = mpoly_words_per_exp(bits, mctx);
    slong shift, off;
    slong Blen = B->length;
    const ulong * Bexp = B->exps;
    slong i;
    int its_new;
    int status = GR_SUCCESS;
    int shallow = _shallow_kind(cctx);
    /* fmpz coefficients are copied without going through the method table */
    int is_fmpz = (cctx->which_ring == GR_CTX_FMPZ);
    ulong * one;
#define LUT_limit (48)
    gr_mpoly_struct LUT[LUT_limit];

    if (B->length == 0)
    {
        A->length = 0;
        return GR_SUCCESS;
    }

    one = FLINT_ARRAY_ALLOC(N, ulong);

    if (bits <= FLINT_BITS)
    {
        slong Alen;
        mpoly_rbtree_ui_t tree;
        gr_mpoly_struct * d;
        ulong mask = (-UWORD(1)) >> (FLINT_BITS - bits);

        mpoly_rbtree_ui_init(tree, sizeof(gr_mpoly_struct));

        mpoly_gen_monomial_offset_shift_sp(one, &off, &shift, var, bits, mctx);

        /* allocated when used */
        for (i = 0; i < LUT_limit; i++)
            gr_mpoly_init3(LUT + i, 0, bits, ctx);

        /* fill in tree/LUT from B */
        for (i = 0; i < Blen; i++)
        {
            ulong k = (Bexp[N * i + off] >> shift) & mask;

            if (k < LUT_limit)
            {
                d = LUT + k;
            }
            else
            {
                d = mpoly_rbtree_ui_lookup(tree, &its_new, k);
                if (its_new)
                    gr_mpoly_init3(d, 4, bits, ctx);
            }

            if (d->length >= d->coeffs_alloc || N * (d->length + 1) > d->exps_alloc)
                _fit_length_shallow(d, d->length + 1, N, shallow, ctx);
            status |= _copy_coeff(GR_ENTRY(d->coeffs, d->length, sz),
                        GR_ENTRY(B->coeffs, i, sz), sz, shallow, is_fmpz, set, cctx);
            mpoly_monomial_msub(d->exps + N * d->length, Bexp + N * i, k, one, N);
            d->length++;
        }

        /* clear out tree to A */
        Alen = tree->length;
        for (i = LUT_limit - 1; i >= 0; i--)
            Alen += (LUT[i].length > 0);

        gr_mpoly_univar_fit_length(A, Alen, ctx);
        A->length = 0;

        _tree_data_clear_sp(A, tree, mpoly_rbtree_ui_head(tree), ctx);

        for (i = LUT_limit - 1; i >= 0; i--)
        {
            d = LUT + i;
            if (d->length > 0)
            {
                FLINT_ASSERT(A->length < A->alloc);
                fmpz_set_si(A->exps + A->length, i);
                gr_mpoly_swap(A->coeffs + A->length, d, ctx);
                A->length++;
            }
            gr_mpoly_clear(d, ctx);
        }

        mpoly_rbtree_ui_clear(tree);
    }
    else
    {
        mpoly_rbtree_fmpz_t tree;
        gr_mpoly_struct * d;
        fmpz_t k;

        fmpz_init(k);
        mpoly_rbtree_fmpz_init(tree, sizeof(gr_mpoly_struct));

        off = mpoly_gen_monomial_offset_mp(one, var, bits, mctx);

        /* fill in tree from B */
        for (i = 0; i < Blen; i++)
        {
            fmpz_set_ui_array(k, Bexp + N * i + off, bits / FLINT_BITS);

            d = mpoly_rbtree_fmpz_lookup(tree, &its_new, k);
            if (its_new)
                gr_mpoly_init3(d, 4, bits, ctx);

            gr_mpoly_fit_length(d, d->length + 1, ctx);
            status |= _copy_coeff(GR_ENTRY(d->coeffs, d->length, sz),
                        GR_ENTRY(B->coeffs, i, sz), sz, shallow, is_fmpz, set, cctx);
            mpoly_monomial_msub_ui_array(d->exps + N * d->length, Bexp + N * i,
                                    Bexp + N * i + off, bits / FLINT_BITS, one, N);
            d->length++;
        }

        /* clear out tree to A */
        gr_mpoly_univar_fit_length(A, tree->length, ctx);
        A->length = 0;

        _tree_data_clear_mp(A, tree, mpoly_rbtree_fmpz_head(tree), ctx);

        fmpz_clear(k);
        mpoly_rbtree_fmpz_clear(tree);
    }

    flint_free(one);
    return status;
}

/* Conversion from univariate form ********************************************/

/*
    Currently this function does not work if the coefficients depend on var.
    The assertion x->next == NULL would need to be replaced by a loop.
*/
int
_gr_mpoly_from_univar(gr_mpoly_t A, flint_bitcnt_t Abits,
    const gr_mpoly_univar_t B, slong var, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_method_unary_op set = GR_UNARY_OP(cctx, SET);
    slong sz = cctx->sizeof_elem;
    slong N = mpoly_words_per_exp(Abits, mctx);
    slong i;
    slong next_loc, heap_len = 1;
    ulong * cmpmask;
    slong total_len;
    mpoly_heap_s * heap;
    slong Alen;
    ulong ** Btexp;
    ulong * exp;
    ulong * one;
    mpoly_heap_t * chain, * x;
    int shallow = _shallow_kind(cctx);
    int is_fmpz = (cctx->which_ring == GR_CTX_FMPZ);
    int status = GR_SUCCESS;
    TMP_INIT;

    if (B->length == 0)
    {
        gr_mpoly_fit_length_reset_bits(A, 0, Abits, ctx);
        A->length = 0;
        return GR_SUCCESS;
    }

    TMP_START;

    /* pack everything into Abits */
    one = (ulong *) TMP_ALLOC(N * sizeof(ulong));
    cmpmask = (ulong *) TMP_ALLOC(N * sizeof(ulong));
    Btexp = (ulong **) TMP_ALLOC(B->length * sizeof(ulong *));

    total_len = 0;
    for (i = 0; i < B->length; i++)
    {
        gr_mpoly_struct * Bi = B->coeffs + i;
        total_len += Bi->length;
        Btexp[i] = Bi->exps;
        if (Abits != Bi->bits)
        {
            Btexp[i] = (ulong *) flint_malloc(N * Bi->length * sizeof(ulong));
            if (!mpoly_repack_monomials(Btexp[i], Abits, Bi->exps, Bi->bits, Bi->length, mctx))
            {
                FLINT_ASSERT(0 && "repack does not fit");
            }
        }
    }

    if (shallow)
    {
        /* the coefficients are all written below */
        A->bits = Abits;
        _fit_length_shallow(A, total_len, N, shallow, ctx);
    }
    else
    {
        gr_mpoly_fit_length_reset_bits(A, total_len, Abits, ctx);
    }

    next_loc = B->length + 2;
    heap = (mpoly_heap_s *) TMP_ALLOC((B->length + 1) * sizeof(mpoly_heap_s));
    exp = (ulong *) TMP_ALLOC(B->length * N * sizeof(ulong));
    chain = (mpoly_heap_t *) TMP_ALLOC(B->length * sizeof(mpoly_heap_t));

    mpoly_get_cmpmask(cmpmask, N, Abits, mctx);

    Alen = 0;
    if (Abits <= FLINT_BITS)
    {
        mpoly_gen_monomial_sp(one, var, Abits, mctx);

        for (i = 0; i < B->length; i++)
        {
            FLINT_ASSERT(fmpz_fits_si(B->exps + i));
            x = chain + i;
            x->i = i;
            x->j = 0;
            x->next = NULL;
            mpoly_monomial_madd(exp + N * x->i, Btexp[x->i] + N * x->j,
                                             fmpz_get_si(B->exps + i), one, N);
            _mpoly_heap_insert(heap, exp + N * i, x, &next_loc, &heap_len, N, cmpmask);
        }

        while (heap_len > 1)
        {
            FLINT_ASSERT(Alen < A->coeffs_alloc);
            mpoly_monomial_set(A->exps + N * Alen, heap[1].exp, N);
            x = _mpoly_heap_pop(heap, &heap_len, N, cmpmask);
            status |= _copy_coeff(GR_ENTRY(A->coeffs, Alen, sz),
                    GR_ENTRY((B->coeffs + x->i)->coeffs, x->j, sz), sz, shallow, is_fmpz, set, cctx);
            Alen++;

            FLINT_ASSERT(x->next == NULL);

            if (x->j + 1 < (ulong) (B->coeffs + x->i)->length)
            {
                FLINT_ASSERT(fmpz_fits_si(B->exps + x->i));
                x->j = x->j + 1;
                x->next = NULL;
                mpoly_monomial_madd(exp + N * x->i, Btexp[x->i] + N * x->j,
                                          fmpz_get_si(B->exps + x->i), one, N);
                _mpoly_heap_insert(heap, exp + N * x->i, x, &next_loc, &heap_len, N, cmpmask);
            }
        }
    }
    else
    {
        mpoly_gen_monomial_offset_mp(one, var, Abits, mctx);

        for (i = 0; i < B->length; i++)
        {
            x = chain + i;
            x->i = i;
            x->j = 0;
            x->next = NULL;
            mpoly_monomial_madd_fmpz(exp + N * x->i, Btexp[x->i] + N * x->j, B->exps + i, one, N);
            _mpoly_heap_insert(heap, exp + N * i, x, &next_loc, &heap_len, N, cmpmask);
        }

        while (heap_len > 1)
        {
            FLINT_ASSERT(Alen < A->coeffs_alloc);
            mpoly_monomial_set(A->exps + N * Alen, heap[1].exp, N);
            x = _mpoly_heap_pop(heap, &heap_len, N, cmpmask);
            status |= _copy_coeff(GR_ENTRY(A->coeffs, Alen, sz),
                    GR_ENTRY((B->coeffs + x->i)->coeffs, x->j, sz), sz, shallow, is_fmpz, set, cctx);
            Alen++;

            FLINT_ASSERT(x->next == NULL);

            if (x->j + 1 < (ulong) (B->coeffs + x->i)->length)
            {
                x->j = x->j + 1;
                x->next = NULL;
                mpoly_monomial_madd_fmpz(exp + N * x->i, Btexp[x->i] + N * x->j, B->exps + x->i, one, N);
                _mpoly_heap_insert(heap, exp + N * x->i, x, &next_loc, &heap_len, N, cmpmask);
            }
        }
    }

    A->length = Alen;

    for (i = 0; i < B->length; i++)
    {
        if (Btexp[i] != (B->coeffs + i)->exps)
            flint_free(Btexp[i]);
    }

    TMP_END;
    return status;
}

int
gr_mpoly_from_univar(gr_mpoly_t A, const gr_mpoly_univar_t B, slong var, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong n = mctx->nfields;
    flint_bitcnt_t bits;
    slong i;
    fmpz * gen_fields, * tmp_fields, * max_fields;

    if (B->length == 0)
        return gr_mpoly_zero(A, ctx);

    /* find bits required to represent result */
    gen_fields = _fmpz_vec_init(3 * n);
    tmp_fields = gen_fields + n;
    max_fields = tmp_fields + n;

    mpoly_gen_fields_fmpz(gen_fields, var, mctx);

    for (i = 0; i < B->length; i++)
    {
        gr_mpoly_struct * Bi = B->coeffs + i;
        mpoly_max_fields_fmpz(tmp_fields, Bi->exps, Bi->length, Bi->bits, mctx);
        _fmpz_vec_scalar_addmul_fmpz(tmp_fields, gen_fields, n, B->exps + i);
        _fmpz_vec_max_inplace(max_fields, tmp_fields, n);
    }

    bits = _fmpz_vec_max_bits(max_fields, n);
    bits = FLINT_MAX(MPOLY_MIN_BITS, bits + 1);
    bits = mpoly_fix_bits(bits, mctx);

    _fmpz_vec_clear(gen_fields, 3 * n);

    return _gr_mpoly_from_univar(A, bits, B, var, ctx);
}

/*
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

typedef _gr_mpoly_single_alloc_struct _single_alloc_struct;

/* How many terms the allocation of A can hold in the single-alloc layout. */
static slong
_single_alloc(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    slong N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));

    if (N == 0)
        return A->coeffs_alloc;
    else
        return FLINT_MIN(A->coeffs_alloc, A->exps_alloc / N);
}

void
_gr_mpoly_swap_single_alloc_bounded(gr_mpoly_t A, void * B, slong hi, gr_mpoly_ctx_t ctx)
{
    _single_alloc_struct * S = (_single_alloc_struct *) B;
    _single_alloc_struct T;
    slong alloc, sz = GR_MPOLY_CCTX(ctx)->sizeof_elem;

    /* A in the single-alloc layout. The coefficients past alloc are
       cleared, since the single-alloc layout does not see them; the
       memory stays part of the block. */
    alloc = _single_alloc(A, ctx);
    if (A->coeffs_alloc > alloc)
        _gr_vec_clear(GR_ENTRY(A->coeffs, alloc, sz), A->coeffs_alloc - alloc, GR_MPOLY_CCTX(ctx));

    /* fmpz_mpoly keeps the coefficients past the length demoted, and
       relies on it when it writes small values in place. */
    hi = FLINT_MIN(hi, alloc);
    if (hi > A->length)
        GR_MUST_SUCCEED(_gr_vec_zero(GR_ENTRY(A->coeffs, A->length, sz), hi - A->length, GR_MPOLY_CCTX(ctx)));

    /* The single-alloc layout frees nothing when alloc is zero. */
    if (alloc == 0)
    {
        FLINT_ASSERT(A->length == 0);
        if (A->coeffs_alloc > 0)
            flint_free(A->coeffs);
        if (A->exps_alloc > 0)
            flint_free(A->exps);
        A->coeffs = NULL;
        A->exps = NULL;
    }

    T.coeffs = A->coeffs;
    T.exps = A->exps;
    T.alloc = alloc;
    T.length = A->length;
    T.bits = A->bits;

    /* B in the gr_mpoly layout */
    A->coeffs = S->coeffs;
    A->exps = S->exps;
    A->length = S->length;
    A->bits = S->bits;
    A->coeffs_alloc = S->alloc;
    A->exps_alloc = S->alloc * mpoly_words_per_exp(S->bits, GR_MPOLY_MCTX(ctx));

    *S = T;
}

void
_gr_mpoly_swap_single_alloc(gr_mpoly_t A, void * B, gr_mpoly_ctx_t ctx)
{
    _gr_mpoly_swap_single_alloc_bounded(A, B, WORD_MAX, ctx);
}

void
_gr_mpoly_shallow_from_single_alloc(gr_mpoly_t res, const void * A, gr_mpoly_ctx_t ctx)
{
    const _single_alloc_struct * S = (const _single_alloc_struct *) A;

    res->coeffs = S->coeffs;
    res->exps = S->exps;
    res->length = S->length;
    res->bits = S->bits;
    res->coeffs_alloc = S->alloc;
    res->exps_alloc = S->alloc * mpoly_words_per_exp(S->bits, GR_MPOLY_MCTX(ctx));
}

void
_gr_mpoly_shallow_to_single_alloc(void * res, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    _single_alloc_struct * S = (_single_alloc_struct *) res;

    S->coeffs = A->coeffs;
    S->exps = A->exps;
    S->alloc = _single_alloc(A, ctx);
    S->length = A->length;
    S->bits = A->bits;
}

/* Univariates whose coefficients have the single-alloc layout, as
   fmpz_mpoly_univar_struct and fq_zech_mpoly_univar_struct. */
typedef struct
{
    _single_alloc_struct * coeffs;
    fmpz * exps;
    slong alloc;
    slong length;
}
_single_alloc_univar_struct;

void
_gr_mpoly_univar_swap_single_alloc(gr_mpoly_univar_t A, void * B, gr_mpoly_ctx_t ctx)
{
    _single_alloc_univar_struct * S = (_single_alloc_univar_struct *) B;
    gr_mpoly_struct * Acoeffs = NULL;
    _single_alloc_struct * Scoeffs = NULL;
    slong i;

    if (S->alloc > 0)
    {
        Acoeffs = flint_malloc(S->alloc * sizeof(gr_mpoly_struct));
        for (i = 0; i < S->alloc; i++)
        {
            gr_mpoly_init(Acoeffs + i, ctx);
            _gr_mpoly_swap_single_alloc(Acoeffs + i, S->coeffs + i, ctx);
        }
    }

    if (A->alloc > 0)
    {
        Scoeffs = flint_malloc(A->alloc * sizeof(_single_alloc_struct));
        for (i = 0; i < A->alloc; i++)
        {
            /* an empty single-alloc polynomial */
            Scoeffs[i].coeffs = NULL;
            Scoeffs[i].exps = NULL;
            Scoeffs[i].alloc = 0;
            Scoeffs[i].length = 0;
            Scoeffs[i].bits = MPOLY_MIN_BITS;
            _gr_mpoly_swap_single_alloc(A->coeffs + i, Scoeffs + i, ctx);
        }
    }

    flint_free(A->coeffs);
    flint_free(S->coeffs);

    A->coeffs = Acoeffs;
    S->coeffs = Scoeffs;
    FLINT_SWAP(fmpz *, A->exps, S->exps);
    FLINT_SWAP(slong, A->alloc, S->alloc);
    FLINT_SWAP(slong, A->length, S->length);
}

void
_gr_mpoly_univar_shallow_from_single_alloc(gr_mpoly_univar_t res, const void * B, gr_mpoly_ctx_t ctx)
{
    const _single_alloc_univar_struct * S = (const _single_alloc_univar_struct *) B;
    slong i;

    res->coeffs = (S->length > 0) ? flint_malloc(S->length * sizeof(gr_mpoly_struct)) : NULL;
    for (i = 0; i < S->length; i++)
        _gr_mpoly_shallow_from_single_alloc(res->coeffs + i, S->coeffs + i, ctx);
    res->exps = S->exps;
    res->alloc = S->length;
    res->length = S->length;
}

void
_gr_mpoly_univar_shallow_clear(gr_mpoly_univar_t res, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    flint_free(res->coeffs);
}

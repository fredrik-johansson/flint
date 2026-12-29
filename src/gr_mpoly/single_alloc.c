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

/* The layout of fmpz_mpoly_struct and fq_zech_mpoly_struct: coefficients
   0 to alloc - 1 are initialized, and exps holds alloc * N words, N being
   the words per exponent at the current bits. */
typedef struct
{
    gr_ptr coeffs;
    ulong * exps;
    slong alloc;
    slong length;
    flint_bitcnt_t bits;
}
_single_alloc_struct;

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
_gr_mpoly_swap_single_alloc(gr_mpoly_t A, void * B, gr_mpoly_ctx_t ctx)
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
    if (alloc > A->length)
        GR_MUST_SUCCEED(_gr_vec_zero(GR_ENTRY(A->coeffs, A->length, sz), alloc - A->length, GR_MPOLY_CCTX(ctx)));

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

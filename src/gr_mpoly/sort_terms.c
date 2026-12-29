/*
    Copyright (C) 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "longlong.h"
#include "mpoly.h"
#include "gr_mpoly.h"

/* Swap two coefficients: shallow is 2 for shallow elements of several
   words, 0 for a call to the swap method. (Kind 1, elements of one word,
   is sorted by the word instance below.) */
static inline void
_swap_coeffs(gr_ptr a, gr_ptr b, slong sz, int shallow, gr_method_swap_op swap, gr_ctx_t cctx)
{
    if (shallow == 1)
    {
        FLINT_SWAP(ulong, *(ulong *) a, *(ulong *) b);
    }
    else if (shallow == 2)
    {
        slong i;
        for (i = 0; i < sz / (slong) sizeof(ulong); i++)
            FLINT_SWAP(ulong, ((ulong *) a)[i], ((ulong *) b)[i]);
    }
    else
    {
        swap(a, b, cctx);
    }
}

/* fmpz elements (also of fmpz_mod) are swapped as words too: only
   copying and clearing need fmpz functions. */
static int
_swap_kind(gr_ctx_t cctx)
{
    slong sz = cctx->sizeof_elem;
    if (cctx->which_ring == GR_CTX_FMPZ || cctx->which_ring == GR_CTX_FMPZ_MOD)
        return 1;
    if (!_gr_ctx_has_shallow_elements(cctx) || sz % sizeof(ulong) != 0)
        return 0;
    return (sz == sizeof(ulong)) ? 1 : 2;
}

/* Word coefficients (nmod, fmpz, fmpz_mod, packed elements of one word):
   swapped inline. */
#define RADIX_SORT1 _radix_sort1_word
#define RADIX_SORT _radix_sort_word
#define COEFF_PTR ulong *
#define SWAP_SETUP
#define SWAP_COEFFS(i, j) FLINT_SWAP(ulong, Acoeffs[i], Acoeffs[j])
#include "sort_terms_template.h"
#undef RADIX_SORT1
#undef RADIX_SORT
#undef COEFF_PTR
#undef SWAP_SETUP
#undef SWAP_COEFFS

/* Any other elements: shallow ones of several words swapped as words,
   the others with the swap method. */
#define RADIX_SORT1 _radix_sort1_generic
#define RADIX_SORT _radix_sort_generic
#define COEFF_PTR gr_ptr
#define SWAP_SETUP \
    slong sz = cctx->sizeof_elem; \
    gr_method_swap_op swap = GR_SWAP_OP(cctx, SWAP); \
    int shallow = _swap_kind(cctx);
#define SWAP_COEFFS(i, j) \
    _swap_coeffs(GR_ENTRY(Acoeffs, i, sz), GR_ENTRY(Acoeffs, j, sz), sz, shallow, swap, cctx)
#include "sort_terms_template.h"
#undef RADIX_SORT1
#undef RADIX_SORT
#undef COEFF_PTR
#undef SWAP_SETUP
#undef SWAP_COEFFS

/*
    sort the terms in A by exponent
    assuming that the exponents are valid (other than being in order)
*/
void gr_mpoly_sort_terms(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, N;
    flint_bitcnt_t pos;
    gr_ptr Acoeffs = A->coeffs;
    ulong * Aexps = A->exps;
    ulong himask, * ptempexp;
    TMP_INIT;

    TMP_START;
    MPOLY_GET_CMPMASK_TMP_ALLOC(ptempexp, N, A->bits, mctx);

    himask = 0;
    for (i = 0; i < A->length; i++)
        himask |= (Aexps + N*i)[N - 1];

    pos = FLINT_BIT_COUNT(himask);
    if (_swap_kind(cctx) == 1)
    {
        if (N == 1)
            _radix_sort1_word(Acoeffs, Aexps, 0, A->length,
                                                     pos, ptempexp[0], himask, cctx);
        else
            _radix_sort_word(Acoeffs, Aexps, 0, A->length,
                                        (N - 1)*FLINT_BITS + pos, N, ptempexp, cctx);
    }
    else
    {
        if (N == 1)
            _radix_sort1_generic(Acoeffs, Aexps, 0, A->length,
                                                     pos, ptempexp[0], himask, cctx);
        else
            _radix_sort_generic(Acoeffs, Aexps, 0, A->length,
                                        (N - 1)*FLINT_BITS + pos, N, ptempexp, cctx);
    }

    TMP_END;
}

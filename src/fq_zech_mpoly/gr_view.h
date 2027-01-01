/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Internal: fq_zech_mpoly as gr_mpoly over the fq_zech ring. The structs
   have the single-alloc layout of fmpz_mpoly, and an fq_zech element is
   the gr element. Inputs are shallow views; an output is computed in its
   own memory, or in a fresh polynomial when it aliases an input. */

#ifndef FQ_ZECH_MPOLY_GR_VIEW_H
#define FQ_ZECH_MPOLY_GR_VIEW_H

#include "fq_zech_mpoly.h"
#include "gr_mpoly.h"

static inline void
_fq_zech_mpoly_gr_view(gr_mpoly_ctx_t gctx, gr_ctx_t cctx, const fq_zech_mpoly_ctx_t ctx)
{
    _gr_ctx_init_fq_zech_from_ref(cctx, ctx->fqctx);
    _gr_mpoly_ctx_init_view(gctx, cctx, ctx->minfo);
}

static inline void
_fq_zech_mpoly_gr_in(gr_mpoly_t a, const fq_zech_mpoly_t A, gr_mpoly_ctx_t gctx)
{
    _gr_mpoly_shallow_from_single_alloc(a, A, gctx);
}

/* start computing the output A; alias says whether A is also an input */
static inline slong
_fq_zech_mpoly_gr_out_start(gr_mpoly_t a, fq_zech_mpoly_t A, int alias, gr_mpoly_ctx_t gctx)
{
    if (alias)
    {
        gr_mpoly_init(a, gctx);
        return 0;
    }

    _gr_mpoly_shallow_from_single_alloc(a, A, gctx);
    return A->length;
}

/* past the old length of A its coefficients are zero */
static inline void
_fq_zech_mpoly_gr_out_finish(gr_mpoly_t a, fq_zech_mpoly_t A, int alias, slong oldlen, gr_mpoly_ctx_t gctx)
{
    if (alias)
    {
        _gr_mpoly_swap_single_alloc(a, A, gctx);
        gr_mpoly_clear(a, gctx);
    }
    else
    {
        _gr_mpoly_swap_single_alloc_bounded(a, A, oldlen, gctx);
    }
}

#endif

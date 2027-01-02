/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stddef.h>
#include "gr.h"
#include "gr_mpoly.h"
#include "n_poly_types.h"

/* The views and kernels cast between gr_mpoly_struct and the typed structs
   below (and between gr_poly_struct and n_poly_struct, fmpz_poly_struct):
   compile-time checks that their layouts agree. */
#define SAME_MPOLY_LAYOUT(T) \
    (sizeof(T) == sizeof(gr_mpoly_struct) && \
     offsetof(T, coeffs) == offsetof(gr_mpoly_struct, coeffs) && \
     offsetof(T, exps) == offsetof(gr_mpoly_struct, exps) && \
     offsetof(T, length) == offsetof(gr_mpoly_struct, length) && \
     offsetof(T, bits) == offsetof(gr_mpoly_struct, bits) && \
     offsetof(T, coeffs_alloc) == offsetof(gr_mpoly_struct, coeffs_alloc) && \
     offsetof(T, exps_alloc) == offsetof(gr_mpoly_struct, exps_alloc))

#define SAME_POLY_LAYOUT(T) \
    (sizeof(T) == sizeof(gr_poly_struct) && \
     offsetof(T, coeffs) == offsetof(gr_poly_struct, coeffs) && \
     offsetof(T, alloc) == offsetof(gr_poly_struct, alloc) && \
     offsetof(T, length) == offsetof(gr_poly_struct, length))

typedef char _gr_mpoly_layout_check[
    (SAME_MPOLY_LAYOUT(nmod_mpoly_struct) &&
     SAME_MPOLY_LAYOUT(fmpz_mod_mpoly_struct) &&
     SAME_MPOLY_LAYOUT(fq_nmod_mpoly_struct) &&
     SAME_POLY_LAYOUT(n_poly_struct) &&
     SAME_POLY_LAYOUT(fmpz_poly_struct)) ? 1 : -1];

extern int _gr_mpoly_methods_initialized;
extern gr_static_method_table _gr_mpoly_methods;
extern gr_method_tab_input _gr_mpoly_methods_input[];

void
_gr_mpoly_ctx_init_view(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const mpoly_ctx_struct * mctx)
{
    ctx->which_ring = GR_CTX_GR_MPOLY;
    ctx->sizeof_elem = sizeof(gr_mpoly_struct);
    ctx->size_limit = WORD_MAX;

    GR_MPOLY_CCTX(ctx) = cctx;
    GR_MPOLY_MCTX(ctx) = (mpoly_ctx_struct *) mctx;
    GR_MPOLY_VARS(ctx) = NULL;

    ctx->methods = _gr_mpoly_methods;

    if (!_gr_mpoly_methods_initialized)
    {
        gr_method_tab_init(_gr_mpoly_methods, _gr_mpoly_methods_input);
        _gr_mpoly_methods_initialized = 1;
    }
}

void
_gr_mpoly_ctx_view_nmod_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const nmod_mpoly_ctx_struct * tctx)
{
    _gr_ctx_init_nmod(cctx, (void *) &tctx->mod);
    _gr_mpoly_ctx_init_view(ctx, cctx, tctx->minfo);
}

void
_gr_mpoly_ctx_view_fmpz_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const fmpz_mpoly_ctx_struct * tctx)
{
    gr_ctx_init_fmpz(cctx);
    _gr_mpoly_ctx_init_view(ctx, cctx, tctx->minfo);
}

void
_gr_mpoly_ctx_view_fmpz_mod_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const fmpz_mod_mpoly_ctx_struct * tctx)
{
    _gr_ctx_init_fmpz_mod_from_ref(cctx, tctx->ffinfo);
    _gr_mpoly_ctx_init_view(ctx, cctx, tctx->minfo);
}

void
_gr_mpoly_ctx_view_fq_nmod_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const fq_nmod_mpoly_ctx_struct * tctx)
{
    _gr_ctx_init_fq_nmod_packed_from_ref(cctx, tctx->fqctx);
    _gr_mpoly_ctx_init_view(ctx, cctx, tctx->minfo);
}

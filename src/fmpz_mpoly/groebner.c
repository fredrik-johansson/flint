/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

/* Groebner bases: wrappers of the fraction-free gr_mpoly algorithms */

/* a shallow gr_mpoly vector of the entries of F */
static void
_shallow_vec(gr_mpoly_vec_t V, const fmpz_mpoly_vec_t F, gr_mpoly_ctx_t gctx)
{
    slong i;
    V->entries = flint_malloc(sizeof(gr_mpoly_struct) * FLINT_MAX(F->length, 1));
    V->length = V->alloc = F->length;
    for (i = 0; i < F->length; i++)
        _gr_mpoly_shallow_from_fmpz_mpoly(V->entries + i, F->p + i, gctx);
}

/* G = V, moving the entries (V is cleared) */
static void
_move_vec(fmpz_mpoly_vec_t G, gr_mpoly_vec_t V, gr_mpoly_ctx_t gctx,
                                                const fmpz_mpoly_ctx_t ctx)
{
    slong i;
    fmpz_mpoly_vec_set_length(G, V->length, ctx);
    for (i = 0; i < V->length; i++)
        _gr_mpoly_swap_fmpz_mpoly(V->entries + i, G->p + i, gctx);
    gr_mpoly_vec_clear(V, gctx);
}

#define VIEW \
    gr_ctx_t cctx; \
    gr_mpoly_ctx_t gctx; \
    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);

void
fmpz_mpoly_spoly(fmpz_mpoly_t res, const fmpz_mpoly_t f, const fmpz_mpoly_t g,
                                                const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_t a, b, r;
    VIEW
    _gr_mpoly_shallow_from_fmpz_mpoly(a, f, gctx);
    _gr_mpoly_shallow_from_fmpz_mpoly(b, g, gctx);
    gr_mpoly_init(r, gctx);
    GR_MUST_SUCCEED(gr_mpoly_spoly_fraction_free(r, a, b, gctx));
    _gr_mpoly_swap_fmpz_mpoly(r, res, gctx);
    gr_mpoly_clear(r, gctx);
}

void
fmpz_mpoly_reduction_primitive_part(fmpz_mpoly_t res, const fmpz_mpoly_t f,
                        const fmpz_mpoly_vec_t Iv, const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_t a, r;
    gr_mpoly_vec_t I;
    VIEW
    _gr_mpoly_shallow_from_fmpz_mpoly(a, f, gctx);
    _shallow_vec(I, Iv, gctx);
    gr_mpoly_init(r, gctx);
    GR_MUST_SUCCEED(gr_mpoly_reduction_primitive_part(r, a, I, gctx));
    _gr_mpoly_swap_fmpz_mpoly(r, res, gctx);
    gr_mpoly_clear(r, gctx);
    flint_free(I->entries);
}

void
fmpz_mpoly_vec_set_primitive_unique(fmpz_mpoly_vec_t G, const fmpz_mpoly_vec_t F,
                                                const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t V, R;
    VIEW
    _shallow_vec(V, F, gctx);
    gr_mpoly_vec_init(R, 0, gctx);
    GR_MUST_SUCCEED(gr_mpoly_vec_set_primitive_unique(R, V, gctx));
    flint_free(V->entries);
    _move_vec(G, R, gctx, ctx);
}

int
fmpz_mpoly_vec_is_groebner(const fmpz_mpoly_vec_t G, const fmpz_mpoly_vec_t F,
                                                const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t VG, VF;
    truth_t res;
    VIEW
    _shallow_vec(VG, G, gctx);
    if (F != NULL)
        _shallow_vec(VF, F, gctx);
    res = gr_mpoly_vec_is_groebner(VG, (F != NULL) ? VF : NULL, gctx);
    flint_free(VG->entries);
    if (F != NULL)
        flint_free(VF->entries);
    if (res == T_UNKNOWN)
        flint_throw(FLINT_ERROR, "(%s)\n", __func__);
    return res == T_TRUE;
}

int
fmpz_mpoly_vec_is_autoreduced(const fmpz_mpoly_vec_t G, const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t VG;
    truth_t res;
    VIEW
    _shallow_vec(VG, G, gctx);
    res = gr_mpoly_vec_is_autoreduced(VG, gctx);
    flint_free(VG->entries);
    if (res == T_UNKNOWN)
        flint_throw(FLINT_ERROR, "(%s)\n", __func__);
    return res == T_TRUE;
}

int
fmpz_mpoly_buchberger_naive_with_limits(fmpz_mpoly_vec_t G,
    const fmpz_mpoly_vec_t F,
    slong ideal_len_limit, slong poly_len_limit, slong poly_bits_limit,
    const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t V, R;
    int status;
    VIEW
    _shallow_vec(V, F, gctx);
    gr_mpoly_vec_init(R, 0, gctx);
    status = gr_mpoly_buchberger_naive_fraction_free_with_limits(R, V,
                    ideal_len_limit, poly_len_limit, poly_bits_limit, gctx);
    if (status != GR_SUCCESS && status != GR_UNABLE)
        flint_throw(FLINT_ERROR, "(%s)\n", __func__);
    flint_free(V->entries);
    _move_vec(G, R, gctx, ctx);
    return status == GR_SUCCESS;
}

void
fmpz_mpoly_buchberger_naive(fmpz_mpoly_vec_t G, const fmpz_mpoly_vec_t F,
                                                const fmpz_mpoly_ctx_t ctx)
{
    fmpz_mpoly_buchberger_naive_with_limits(G, F, WORD_MAX, WORD_MAX, WORD_MAX, ctx);
}

void
fmpz_mpoly_vec_autoreduction(fmpz_mpoly_vec_t H, const fmpz_mpoly_vec_t F,
                                                const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t V, R;
    VIEW
    _shallow_vec(V, F, gctx);
    gr_mpoly_vec_init(R, 0, gctx);
    GR_MUST_SUCCEED(gr_mpoly_vec_autoreduction(R, V, gctx));
    flint_free(V->entries);
    _move_vec(H, R, gctx, ctx);
}

void
fmpz_mpoly_vec_autoreduction_groebner(fmpz_mpoly_vec_t H, const fmpz_mpoly_vec_t G,
                                                const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t V, R;
    VIEW
    _shallow_vec(V, G, gctx);
    gr_mpoly_vec_init(R, 0, gctx);
    GR_MUST_SUCCEED(gr_mpoly_vec_autoreduction_groebner(R, V, gctx));
    flint_free(V->entries);
    _move_vec(H, R, gctx, ctx);
}

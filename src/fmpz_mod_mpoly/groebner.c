/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

/* Groebner bases: wrappers of the monic gr_mpoly algorithms, the
   polynomials and vectors having the layout of gr_mpoly_struct and
   gr_mpoly_vec_struct */

#define VIEW \
    gr_ctx_t cctx; \
    gr_mpoly_ctx_t gctx; \
    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx); \
    GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

#define GR(A) ((gr_mpoly_struct *) (A))
#define GRV(V) ((gr_mpoly_vec_struct *) (V))

void
fmpz_mod_mpoly_spoly(fmpz_mod_mpoly_t res, const fmpz_mod_mpoly_t f,
                    const fmpz_mod_mpoly_t g, const fmpz_mod_mpoly_ctx_t ctx)
{
    VIEW
    GR_MUST_SUCCEED(gr_mpoly_spoly(GR(res), GR(f), GR(g), gctx));
}

void
fmpz_mod_mpoly_reduction_monic_part(fmpz_mod_mpoly_t res, const fmpz_mod_mpoly_t f,
                const fmpz_mod_mpoly_vec_t Iv, const fmpz_mod_mpoly_ctx_t ctx)
{
    VIEW
    GR_MUST_SUCCEED(gr_mpoly_reduction_monic_part(GR(res), GR(f), GRV(Iv), gctx));
}

void
fmpz_mod_mpoly_vec_set_monic_unique(fmpz_mod_mpoly_vec_t G,
                const fmpz_mod_mpoly_vec_t F, const fmpz_mod_mpoly_ctx_t ctx)
{
    VIEW
    GR_MUST_SUCCEED(gr_mpoly_vec_set_monic_unique(GRV(G), GRV(F), gctx));
}

int
fmpz_mod_mpoly_vec_is_groebner(const fmpz_mod_mpoly_vec_t G,
                const fmpz_mod_mpoly_vec_t F, const fmpz_mod_mpoly_ctx_t ctx)
{
    truth_t res;
    VIEW
    res = gr_mpoly_vec_is_groebner(GRV(G), (F != NULL) ? GRV(F) : NULL, gctx);
    if (res == T_UNKNOWN)
        flint_throw(FLINT_IMPINV, "(%s)\n", __func__);
    return res == T_TRUE;
}

int
fmpz_mod_mpoly_vec_is_autoreduced(const fmpz_mod_mpoly_vec_t G,
                                            const fmpz_mod_mpoly_ctx_t ctx)
{
    truth_t res;
    VIEW
    res = gr_mpoly_vec_is_autoreduced(GRV(G), gctx);
    if (res == T_UNKNOWN)
        flint_throw(FLINT_IMPINV, "(%s)\n", __func__);
    return res == T_TRUE;
}

int
fmpz_mod_mpoly_buchberger_naive_with_limits(fmpz_mod_mpoly_vec_t G,
    const fmpz_mod_mpoly_vec_t F, slong ideal_len_limit, slong poly_len_limit,
    const fmpz_mod_mpoly_ctx_t ctx)
{
    int status;
    VIEW
    status = gr_mpoly_buchberger_naive_with_limits(GRV(G), GRV(F),
                            ideal_len_limit, poly_len_limit, WORD_MAX, gctx);
    if (status != GR_SUCCESS && status != GR_UNABLE)
        flint_throw(FLINT_IMPINV, "(%s)\n", __func__);
    return status == GR_SUCCESS;
}

void
fmpz_mod_mpoly_buchberger_naive(fmpz_mod_mpoly_vec_t G,
                const fmpz_mod_mpoly_vec_t F, const fmpz_mod_mpoly_ctx_t ctx)
{
    fmpz_mod_mpoly_buchberger_naive_with_limits(G, F, WORD_MAX, WORD_MAX, ctx);
}

void
fmpz_mod_mpoly_vec_autoreduction_groebner(fmpz_mod_mpoly_vec_t H,
                const fmpz_mod_mpoly_vec_t G, const fmpz_mod_mpoly_ctx_t ctx)
{
    VIEW
    GR_MUST_SUCCEED(gr_mpoly_vec_autoreduction_groebner(GRV(H), GRV(G), gctx));
}

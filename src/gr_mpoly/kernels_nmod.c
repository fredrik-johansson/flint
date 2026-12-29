/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Kernel methods of the nmod ring: nmod_mpoly_struct has the gr_mpoly
   layout, and GR_MPOLY_MCTX(ctx) is the minfo of an nmod_mpoly context
   (see gr_mpoly.h), so both cast directly. */

#include "ulong_extras.h"
#include "nmod_mpoly.h"
#include "gr_mpoly.h"

#define NCTX(ctx) ((const nmod_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx))
#define NPOLY(A) ((nmod_mpoly_struct *) (A))
#define NSRC(A) ((const nmod_mpoly_struct *) (A))

int
_gr_nmod_mpoly_add(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    nmod_mpoly_add(NPOLY(A), NSRC(B), NSRC(C), NCTX(ctx));
    return GR_SUCCESS;
}

int
_gr_nmod_mpoly_sub(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    nmod_mpoly_sub(NPOLY(A), NSRC(B), NSRC(C), NCTX(ctx));
    return GR_SUCCESS;
}

int
_gr_nmod_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    /* small squares: the generic squaring, without the typed dispatch */
    if (B == C && B->length < 50)
        return gr_mpoly_mul_generic(A, B, C, ctx);

    nmod_mpoly_mul(NPOLY(A), NSRC(B), NSRC(C), NCTX(ctx));
    return GR_SUCCESS;
}

/* Whether the typed division applies: a nonzero divisor with an invertible
   leading coefficient, in a nonzero ring. */
static int
_lc_invertible(const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    ulong n = NCTX(ctx)->mod.n;
    return B->length > 0 && n > 1 && n_gcd(((const ulong *) B->coeffs)[0], n) == 1;
}

int
_gr_nmod_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    if (!_lc_invertible(B, ctx) || A->length < 16)
        return gr_mpoly_divides_generic(Q, A, B, ctx);

    /* The dense algorithm in nmod_mpoly_divides needs the leading coefficient
       in lex order to be invertible too, which only a field guarantees. */
    if (gr_ctx_is_field(GR_MPOLY_CCTX(ctx)) == T_TRUE)
        return nmod_mpoly_divides(NPOLY(Q), NSRC(A), NSRC(B), NCTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;
    else
        return nmod_mpoly_divides_monagan_pearce(NPOLY(Q), NSRC(A), NSRC(B), NCTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;
}

int
_gr_nmod_mpoly_divrem(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    if (!_lc_invertible(B, ctx))
        return gr_mpoly_divrem_generic(Q, R, A, B, ctx);

    nmod_mpoly_divrem(NPOLY(Q), NPOLY(R), NSRC(A), NSRC(B), NCTX(ctx));
    return GR_SUCCESS;
}

int
_gr_nmod_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    int ok;

    if (gr_ctx_is_field(GR_MPOLY_CCTX(ctx)) != T_TRUE)
        return gr_mpoly_gcd_cofactors_generic(G, Abar, Bbar, A, B, ctx);

    if (Abar == NULL && Bbar == NULL)
    {
        ok = nmod_mpoly_gcd(NPOLY(G), NSRC(A), NSRC(B), NCTX(ctx));
    }
    else
    {
        nmod_mpoly_t T1, T2;
        nmod_mpoly_init(T1, NCTX(ctx));
        nmod_mpoly_init(T2, NCTX(ctx));
        ok = nmod_mpoly_gcd_cofactors(NPOLY(G),
                (Abar != NULL) ? NPOLY(Abar) : T1, (Bbar != NULL) ? NPOLY(Bbar) : T2,
                NSRC(A), NSRC(B), NCTX(ctx));
        nmod_mpoly_clear(T1, NCTX(ctx));
        nmod_mpoly_clear(T2, NCTX(ctx));
    }

    return ok ? GR_SUCCESS : GR_UNABLE;
}

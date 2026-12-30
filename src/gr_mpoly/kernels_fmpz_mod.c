/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Kernel methods of the nmod ring: fmpz_mod_mpoly_struct has the gr_mpoly
   layout, and GR_MPOLY_MCTX(ctx) is the minfo of an fmpz_mod_mpoly context
   (see gr_mpoly.h), so both cast directly. */

#include "fmpz_mod.h"
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

#define NCTX(ctx) ((const fmpz_mod_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx))
#define NPOLY(A) ((fmpz_mod_mpoly_struct *) (A))
#define NSRC(A) ((const fmpz_mod_mpoly_struct *) (A))

int
_gr_fmpz_mod_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    /* squares (whose dense algorithm does not pay off) and small products:
       the generic code, without the typed dispatch */
    if (B == C || B->length * C->length < 100)
        return gr_mpoly_mul_generic(A, B, C, ctx);

    fmpz_mod_mpoly_mul(NPOLY(A), NSRC(B), NSRC(C), NCTX(ctx));
    return GR_SUCCESS;
}

/* Whether the typed division applies: a nonzero divisor with an invertible
   leading coefficient, in a nonzero ring. */
static int
_lc_invertible(const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    const fmpz_mod_ctx_struct * fctx = NCTX(ctx)->ffinfo;
    return B->length > 0 && !fmpz_is_one(fmpz_mod_ctx_modulus(fctx)) &&
        fmpz_mod_is_invertible((const fmpz *) B->coeffs, fctx);
}

int
_gr_fmpz_mod_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    if (!_lc_invertible(B, ctx))
        return gr_mpoly_divides_generic(Q, A, B, ctx);

    /* The dense algorithm in fmpz_mod_mpoly_divides needs the leading coefficient
       in lex order to be invertible too, which only a field guarantees. */
    if (gr_ctx_is_field(GR_MPOLY_CCTX(ctx)) == T_TRUE)
        return fmpz_mod_mpoly_divides(NPOLY(Q), NSRC(A), NSRC(B), NCTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;
    else
        return fmpz_mod_mpoly_divides_monagan_pearce(NPOLY(Q), NSRC(A), NSRC(B), NCTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;
}

int
_gr_fmpz_mod_mpoly_divrem(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    if (!_lc_invertible(B, ctx))
        return gr_mpoly_divrem_generic(Q, R, A, B, ctx);

    fmpz_mod_mpoly_divrem(NPOLY(Q), NPOLY(R), NSRC(A), NSRC(B), NCTX(ctx));
    return GR_SUCCESS;
}

int
_gr_fmpz_mod_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    int ok;

    /* only word-size moduli, which the typed code computes over nmod */
    if (gr_ctx_is_field(GR_MPOLY_CCTX(ctx)) != T_TRUE ||
        !fmpz_abs_fits_ui(fmpz_mod_ctx_modulus(NCTX(ctx)->ffinfo)))
        return gr_mpoly_gcd_cofactors_generic(G, Abar, Bbar, A, B, ctx);

    if (Abar == NULL && Bbar == NULL)
    {
        ok = fmpz_mod_mpoly_gcd(NPOLY(G), NSRC(A), NSRC(B), NCTX(ctx));
    }
    else
    {
        fmpz_mod_mpoly_t T1, T2;
        fmpz_mod_mpoly_init(T1, NCTX(ctx));
        fmpz_mod_mpoly_init(T2, NCTX(ctx));
        ok = fmpz_mod_mpoly_gcd_cofactors(NPOLY(G),
                (Abar != NULL) ? NPOLY(Abar) : T1, (Bbar != NULL) ? NPOLY(Bbar) : T2,
                NSRC(A), NSRC(B), NCTX(ctx));
        fmpz_mod_mpoly_clear(T1, NCTX(ctx));
        fmpz_mod_mpoly_clear(T2, NCTX(ctx));
    }

    return ok ? GR_SUCCESS : GR_UNABLE;
}

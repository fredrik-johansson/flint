/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpq.h"
#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

#define FCTX(ctx) ((const fmpz_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx))

/* Z = A times the lcm L of its denominators */
static void
_fmpz_mpoly_set_gr_fmpq_den(fmpz_mpoly_t Z, fmpz_t L, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    const fmpq * Ac = A->coeffs;
    slong i, N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    fmpz_t t;

    fmpz_one(L);
    fmpz_init(t);

    for (i = 0; i < A->length; i++)
        fmpz_lcm(L, L, fmpq_denref(Ac + i));

    fmpz_mpoly_fit_length_reset_bits(Z, A->length, A->bits, FCTX(ctx));
    for (i = 0; i < A->length; i++)
    {
        fmpz_divexact(t, L, fmpq_denref(Ac + i));
        fmpz_mul(Z->coeffs + i, fmpq_numref(Ac + i), t);
    }
    mpoly_copy_monomials(Z->exps, A->exps, A->length, N);
    _fmpz_mpoly_set_length(Z, A->length, FCTX(ctx));

    fmpz_clear(t);
}

int
gr_mpoly_resultant(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B,
                                        slong var, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    int status = GR_SUCCESS;

    if (var < 0 || var >= GR_MPOLY_NVARS(ctx))
        return GR_DOMAIN;

    if (cctx->which_ring == GR_CTX_FMPZ || cctx->which_ring == GR_CTX_FMPQ)
    {
        fmpz_mpoly_t ZA, ZB, ZR;
        fmpz_t LA, LB, t;
        int ok;

        fmpz_mpoly_init(ZA, FCTX(ctx));
        fmpz_mpoly_init(ZB, FCTX(ctx));
        fmpz_mpoly_init(ZR, FCTX(ctx));
        fmpz_init(LA);
        fmpz_init(LB);
        fmpz_init(t);

        if (cctx->which_ring == GR_CTX_FMPZ)
        {
            fmpz_mpoly_t Av, Bv;
            _gr_mpoly_shallow_to_fmpz_mpoly(Av, A, ctx);
            _gr_mpoly_shallow_to_fmpz_mpoly(Bv, B, ctx);
            ok = fmpz_mpoly_resultant(ZR, Av, Bv, var, FCTX(ctx));
            if (ok)
                _gr_mpoly_swap_fmpz_mpoly(R, ZR, ctx);
        }
        else
        {
            /* res(A, B) = res(LA A, LB B) / (LA^deg B LB^deg A) */
            slong degA, degB;

            _fmpz_mpoly_set_gr_fmpq_den(ZA, LA, A, ctx);
            _fmpz_mpoly_set_gr_fmpq_den(ZB, LB, B, ctx);
            degA = fmpz_mpoly_degree_si(ZA, var, FCTX(ctx));
            degB = fmpz_mpoly_degree_si(ZB, var, FCTX(ctx));
            ok = fmpz_mpoly_resultant(ZR, ZA, ZB, var, FCTX(ctx));

            if (ok)
            {
                slong i, N = mpoly_words_per_exp(ZR->bits, GR_MPOLY_MCTX(ctx));
                fmpq * Rc;

                fmpz_pow_ui(LA, LA, FLINT_MAX(degB, 0));
                fmpz_pow_ui(LB, LB, FLINT_MAX(degA, 0));
                fmpz_mul(t, LA, LB);

                gr_mpoly_fit_length_reset_bits(R, ZR->length, ZR->bits, ctx);
                Rc = R->coeffs;
                for (i = 0; i < ZR->length; i++)
                    fmpq_set_fmpz_frac(Rc + i, ZR->coeffs + i, t);
                mpoly_copy_monomials(R->exps, ZR->exps, ZR->length, N);
                _gr_mpoly_set_length(R, ZR->length, ctx);
            }
        }

        fmpz_mpoly_clear(ZA, FCTX(ctx));
        fmpz_mpoly_clear(ZB, FCTX(ctx));
        fmpz_mpoly_clear(ZR, FCTX(ctx));
        fmpz_clear(LA);
        fmpz_clear(LB);
        fmpz_clear(t);

        return ok ? status : GR_UNABLE;
    }
    else
    {
        gr_mpoly_univar_t Ax, Bx;
        gr_mpoly_t T;

        gr_mpoly_univar_init(Ax, ctx);
        gr_mpoly_univar_init(Bx, ctx);
        gr_mpoly_init(T, ctx);

        status |= gr_mpoly_to_univar(Ax, A, var, ctx);
        status |= gr_mpoly_to_univar(Bx, B, var, ctx);
        if (status == GR_SUCCESS)
            status = gr_mpoly_univar_resultant(T, Ax, Bx, ctx);
        if (status == GR_SUCCESS)
            gr_mpoly_swap(R, T, ctx);

        gr_mpoly_univar_clear(Ax, ctx);
        gr_mpoly_univar_clear(Bx, ctx);
        gr_mpoly_clear(T, ctx);

        return status;
    }
}

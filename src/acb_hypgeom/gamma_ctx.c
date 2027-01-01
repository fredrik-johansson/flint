/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    The context of the incomplete gamma functions for a fixed parameter s:
    Gamma(s) and 1 / Gamma(s), computed when first needed and kept at the
    highest precision asked for (with a quarter more than that when the
    precision is raised, so that a sequence of rising precisions does not
    recompute them each time).  For s in Q(i) given exactly also s as the
    rational q, which the bit-burst kernels take where a ball s would
    have to be dyadic (gamma_incomplete.c), with Gamma(q) from
    acb_hypgeom_gamma_fmpqi.  The evaluation with a context
    (acb_hypgeom_gamma_upper_ctx, gamma_incomplete.c) takes them from here
    where the computation needs them for the parameter s itself.
*/

#include "fmpz.h"
#include "fmpzi.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

void
acb_hypgeom_gamma_ctx_init(acb_hypgeom_gamma_ctx_t ctx, const acb_t s)
{
    acb_init(ctx->s);
    acb_init(ctx->gamma);
    acb_init(ctx->rgamma);
    acb_set(ctx->s, s);
    ctx->gamma_prec = 0;
    ctx->rgamma_prec = 0;
    fmpqi_init(ctx->q);
    ctx->exact_q = 0;
    ctx->s_prec = 0;
    ctx->mid = NULL;
}

/* (the ball s of a non-dyadic q to s_prec bits, set by
   _acb_hypgeom_gamma_ctx_prepare) */
void
acb_hypgeom_gamma_ctx_init_fmpqi(acb_hypgeom_gamma_ctx_t ctx, const fmpqi_t s)
{
    acb_init(ctx->s);
    acb_init(ctx->gamma);
    acb_init(ctx->rgamma);
    ctx->gamma_prec = 0;
    ctx->rgamma_prec = 0;
    fmpqi_init(ctx->q);
    fmpqi_set(ctx->q, s);
    fmpqi_canonicalise(ctx->q);
    ctx->exact_q = 1;
    ctx->s_prec = 0;
    ctx->mid = NULL;
    _acb_hypgeom_gamma_ctx_prepare(ctx, 64);
}

/* the ball s of the context to prec + 64 bits at least (for a q whose
   denominator is not a power of two; else exactly) */
void
_acb_hypgeom_gamma_ctx_prepare(acb_hypgeom_gamma_ctx_struct * ctx, slong prec)
{
    if (!ctx->exact_q || ctx->s_prec == WORD_MAX || ctx->s_prec >= prec + 64)
        return;

    arb_set_fmpz(acb_realref(ctx->s), fmpzi_realref(fmpqi_numref(ctx->q)));
    arb_set_fmpz(acb_imagref(ctx->s), fmpzi_imagref(fmpqi_numref(ctx->q)));

    if (fmpz_is_pm1(fmpqi_denref(ctx->q)) || fmpz_val2(fmpqi_denref(ctx->q)) == fmpz_bits(fmpqi_denref(ctx->q)) - 1)
    {
        acb_mul_2exp_si(ctx->s, ctx->s, -(slong) fmpz_val2(fmpqi_denref(ctx->q)));
        ctx->s_prec = WORD_MAX;
    }
    else
    {
        slong wp = FLINT_MAX(prec + 64, ctx->s_prec + ctx->s_prec / 4);
        acb_div_fmpz(ctx->s, ctx->s, fmpqi_denref(ctx->q), wp);
        ctx->s_prec = wp;
    }
}

void
acb_hypgeom_gamma_ctx_clear(acb_hypgeom_gamma_ctx_t ctx)
{
    acb_clear(ctx->s);
    acb_clear(ctx->gamma);
    acb_clear(ctx->rgamma);
    fmpqi_clear(ctx->q);
    if (ctx->mid != NULL)
    {
        acb_hypgeom_gamma_ctx_clear(ctx->mid);
        flint_free(ctx->mid);
    }
}

/* the context for the midpoint of the inexact s of the context (for the
   evaluation at the midpoint with a bound for the variation), made the
   first time; NULL for an exact s or a rational one */
acb_hypgeom_gamma_ctx_struct *
_acb_hypgeom_gamma_ctx_mid(acb_hypgeom_gamma_ctx_struct * ctx)
{
    if (ctx->exact_q || acb_is_exact(ctx->s))
        return NULL;

    if (ctx->mid == NULL)
    {
        acb_t m;
        acb_init(m);
        acb_get_mid(m, ctx->s);
        ctx->mid = flint_malloc(sizeof(acb_hypgeom_gamma_ctx_struct));
        acb_hypgeom_gamma_ctx_init(ctx->mid, m);
        acb_clear(m);
    }

    return ctx->mid;
}

static slong
ctx_raised_prec(slong have, slong prec)
{
    return (have == 0) ? prec : FLINT_MAX(prec, have + have / 4);
}

void
acb_hypgeom_gamma_ctx_gamma(acb_t res, acb_hypgeom_gamma_ctx_t ctx, slong prec)
{
    if (ctx->gamma_prec < prec)
    {
        slong wp = ctx_raised_prec(ctx->gamma_prec, prec);
        if (ctx->exact_q)
            acb_hypgeom_gamma_fmpqi(ctx->gamma, ctx->q, wp);
        else
            acb_gamma(ctx->gamma, ctx->s, wp);
        ctx->gamma_prec = wp;
    }

    acb_set_round(res, ctx->gamma, prec);
}

void
acb_hypgeom_gamma_ctx_rgamma(acb_t res, acb_hypgeom_gamma_ctx_t ctx, slong prec)
{
    if (ctx->rgamma_prec < prec)
    {
        slong wp = ctx_raised_prec(ctx->rgamma_prec, prec);
        /* (1 / Gamma(q) for a non-integer q; at the integers s is exact) */
        if (ctx->exact_q && !fmpz_is_one(fmpqi_denref(ctx->q)))
        {
            acb_hypgeom_gamma_fmpqi(ctx->rgamma, ctx->q, wp + 2);
            acb_inv(ctx->rgamma, ctx->rgamma, wp);
        }
        else
        {
            _acb_hypgeom_gamma_ctx_prepare(ctx, wp);
            acb_rgamma(ctx->rgamma, ctx->s, wp);
        }
        ctx->rgamma_prec = wp;
    }

    acb_set_round(res, ctx->rgamma, prec);
}

void
_acb_hypgeom_gamma_of_s(acb_t res, const acb_t s, slong prec, acb_hypgeom_gamma_ctx_struct * ctx)
{
    if (ctx != NULL && s == ctx->s)
        acb_hypgeom_gamma_ctx_gamma(res, ctx, prec);
    else
        acb_gamma(res, s, prec);
}

void
_acb_hypgeom_rgamma_of_s(acb_t res, const acb_t s, slong prec, acb_hypgeom_gamma_ctx_struct * ctx)
{
    if (ctx != NULL && s == ctx->s)
        acb_hypgeom_gamma_ctx_rgamma(res, ctx, prec);
    else
        acb_rgamma(res, s, prec);
}

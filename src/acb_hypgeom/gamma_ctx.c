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
    recompute them each time).  The evaluation with a context
    (acb_hypgeom_gamma_upper_ctx, gamma_incomplete.c) takes them from here
    where the computation needs them for the parameter s itself.
*/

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
}

void
acb_hypgeom_gamma_ctx_clear(acb_hypgeom_gamma_ctx_t ctx)
{
    acb_clear(ctx->s);
    acb_clear(ctx->gamma);
    acb_clear(ctx->rgamma);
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
        acb_rgamma(ctx->rgamma, ctx->s, wp);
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

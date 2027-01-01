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
    The context of the Bessel functions for a fixed order nu: the gamma
    function contexts of 1 + nu and 1 - nu (gamma_ctx.c), whose values the
    series of J, I and K (and of Y through J_nu and J_-nu) take from here
    for the orders nu and -nu.  The evaluation with a context
    (acb_hypgeom_bessel_j_ctx and so on, bessel.c) passes it down; the
    dispatcher's reductions to other orders pass it too, and it serves
    them only where the order is +- nu.
*/

#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* 1 +- nu exactly, for an order of moderate exponent (else the context
   keeps nothing) */
#define BESSEL_CTX_MAXEXP 100000

void
acb_hypgeom_bessel_ctx_init(acb_hypgeom_bessel_ctx_t ctx, const acb_t nu)
{
    const arf_struct * m = arb_midref(acb_realref(nu));
    acb_t s;

    acb_init(ctx->nu);
    acb_init(ctx->mnu);
    acb_set(ctx->nu, nu);
    acb_neg(ctx->mnu, nu);

    ctx->ok = acb_is_finite(nu) && (arf_is_zero(m)
        || (arf_cmpabs_2exp_si(m, -BESSEL_CTX_MAXEXP) > 0 && arf_cmpabs_2exp_si(m, BESSEL_CTX_MAXEXP) < 0));

    acb_init(s);
    if (ctx->ok)
        acb_add_ui(s, nu, 1, ARF_PREC_EXACT);
    acb_hypgeom_gamma_ctx_init(ctx->gp, s);
    if (ctx->ok)
        acb_add_ui(s, ctx->mnu, 1, ARF_PREC_EXACT);
    acb_hypgeom_gamma_ctx_init(ctx->gm, s);
    acb_clear(s);
}

void
acb_hypgeom_bessel_ctx_clear(acb_hypgeom_bessel_ctx_t ctx)
{
    acb_clear(ctx->nu);
    acb_clear(ctx->mnu);
    acb_hypgeom_gamma_ctx_clear(ctx->gp);
    acb_hypgeom_gamma_ctx_clear(ctx->gm);
}

/* the gamma contexts of 1 + nu and 1 - nu where nu is +- the order of
   the context, else 0 */
static int
bessel_ctx_side(acb_hypgeom_gamma_ctx_struct ** g, acb_hypgeom_gamma_ctx_struct ** h,
    acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu)
{
    if (ctx == NULL || !ctx->ok)
        return 0;

    if (nu == ctx->nu || acb_equal(nu, ctx->nu))
    {
        *g = ctx->gp;
        *h = ctx->gm;
        return 1;
    }

    if (acb_equal(nu, ctx->mnu))
    {
        *g = ctx->gm;
        *h = ctx->gp;
        return 1;
    }

    return 0;
}

int
_acb_hypgeom_bessel_ctx_rgamma1(acb_t res, acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu, slong wp)
{
    acb_hypgeom_gamma_ctx_struct * g, * h;

    if (!bessel_ctx_side(&g, &h, ctx, nu))
        return 0;

    /* 1/Gamma(1 + nu) = sin(pi nu) / (pi nu / Gamma(1 - nu)), from the
       other side if that is at hand (the Stirling series at a complex
       order costs about as much as the sum of the series: Y_nu(z),
       nu ~ 2^18 (11 + 3i) / 8, z ~ nu + 2 nu^(1/3), at 10^5 bits took
       two) */
    if (g->rgamma_prec < wp && h->rgamma_prec >= wp && acb_is_exact(nu) && !acb_is_zero(nu))
    {
        acb_t u;
        acb_init(u);
        acb_neg(u, nu);
        acb_sin_pi(g->rgamma, u, wp);
        acb_const_pi(u, wp);
        acb_mul(u, u, nu, wp);
        acb_neg(u, u);
        acb_mul(u, u, h->rgamma, wp);
        acb_div(g->rgamma, g->rgamma, u, wp);
        g->rgamma_prec = wp;
        acb_clear(u);
    }

    acb_hypgeom_gamma_ctx_rgamma(res, g, wp);
    return 1;
}

int
_acb_hypgeom_bessel_ctx_gamma1(acb_t res, acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu, slong wp)
{
    acb_hypgeom_gamma_ctx_struct * g, * h;

    if (!bessel_ctx_side(&g, &h, ctx, nu))
        return 0;

    acb_hypgeom_gamma_ctx_gamma(res, g, wp);
    return 1;
}

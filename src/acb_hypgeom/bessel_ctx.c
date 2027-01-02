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

#include <math.h>
#include "fmpq.h"
#include "fmpzi.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* 1 +- nu exactly, for an order of moderate exponent (else the context
   keeps nothing) */
#define BESSEL_CTX_MAXEXP 100000

/* the least precision for the rational kernel of the series (below,
   the series of acb_hypgeom_pfq_direct with its double-word kernels) */
#define BESSEL_CTX_0F1_PREC 128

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
    fmpqi_init(ctx->q);
    ctx->exact_q = 0;
    ctx->nu_prec = WORD_MAX;
}

/* A rational order: the balls nu and -nu are kept to the working
   precision plus 64 bits (exactly for a dyadic order) by
   _acb_hypgeom_bessel_ctx_prepare, and count as exact in the dispatch
   (no propagation in the order); the kernels which can take the
   rational itself (the series for real z, the bit-burst algorithm) take
   it from here, and the gamma function contexts of 1 +- nu are those of
   the rationals. */
void
acb_hypgeom_bessel_ctx_init_fmpqi(acb_hypgeom_bessel_ctx_t ctx, const fmpqi_t nu)
{
    fmpqi_t s;

    acb_init(ctx->nu);
    acb_init(ctx->mnu);
    fmpqi_init(ctx->q);
    fmpqi_set(ctx->q, nu);
    fmpqi_canonicalise(ctx->q);
    ctx->exact_q = 1;
    ctx->nu_prec = 0;
    _acb_hypgeom_bessel_ctx_prepare(ctx, 64);

    ctx->ok = FLINT_MAX(fmpzi_bits(fmpqi_numref(ctx->q)), fmpz_bits(fmpqi_denref(ctx->q))) < BESSEL_CTX_MAXEXP;

    fmpqi_init(s);
    fmpz_add(fmpzi_realref(fmpqi_numref(s)), fmpzi_realref(fmpqi_numref(ctx->q)), fmpqi_denref(ctx->q));
    fmpz_set(fmpzi_imagref(fmpqi_numref(s)), fmpzi_imagref(fmpqi_numref(ctx->q)));
    fmpz_set(fmpqi_denref(s), fmpqi_denref(ctx->q));
    acb_hypgeom_gamma_ctx_init_fmpqi(ctx->gp, s);
    fmpz_sub(fmpzi_realref(fmpqi_numref(s)), fmpqi_denref(ctx->q), fmpzi_realref(fmpqi_numref(ctx->q)));
    fmpz_neg(fmpzi_imagref(fmpqi_numref(s)), fmpzi_imagref(fmpqi_numref(ctx->q)));
    acb_hypgeom_gamma_ctx_init_fmpqi(ctx->gm, s);
    fmpqi_clear(s);
}

void
_acb_hypgeom_bessel_ctx_prepare(acb_hypgeom_bessel_ctx_struct * ctx, slong prec)
{
    if (ctx == NULL || !ctx->exact_q || ctx->nu_prec >= prec + 64)
        return;

    arb_set_fmpz(acb_realref(ctx->nu), fmpzi_realref(fmpqi_numref(ctx->q)));
    arb_set_fmpz(acb_imagref(ctx->nu), fmpzi_imagref(fmpqi_numref(ctx->q)));

    if (fmpz_is_pm1(fmpqi_denref(ctx->q)) || fmpz_val2(fmpqi_denref(ctx->q)) == fmpz_bits(fmpqi_denref(ctx->q)) - 1)
    {
        acb_mul_2exp_si(ctx->nu, ctx->nu, -(slong) fmpz_val2(fmpqi_denref(ctx->q)));
        ctx->nu_prec = WORD_MAX;
    }
    else
    {
        slong wp = FLINT_MAX(prec + 64, ctx->nu_prec + ctx->nu_prec / 4);
        acb_div_fmpz(ctx->nu, ctx->nu, fmpqi_denref(ctx->q), wp);
        ctx->nu_prec = wp;
    }

    acb_neg(ctx->mnu, ctx->nu);
}

/* the rational order q of the context where nu is +- it (sign: +1 or -1),
   else 0 */
int
_acb_hypgeom_bessel_ctx_fmpqi(fmpqi_t q, acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu)
{
    if (ctx == NULL || !ctx->exact_q)
        return 0;
    if (nu == ctx->nu)
    {
        fmpqi_set(q, ctx->q);
        return 1;
    }
    if (nu == ctx->mnu)
    {
        fmpzi_neg(fmpqi_numref(q), fmpqi_numref(ctx->q));
        fmpz_set(fmpqi_denref(q), fmpqi_denref(ctx->q));
        return -1;
    }
    return 0;
}

/* the order of the context opposite to nu (ctx->mnu for ctx->nu and
   conversely) if nu is one of them, else NULL */
acb_srcptr
_acb_hypgeom_bessel_ctx_neg(acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu)
{
    if (ctx == NULL)
        return NULL;
    if (nu == ctx->nu)
        return ctx->mnu;
    if (nu == ctx->mnu)
        return ctx->nu;
    return NULL;
}

void
acb_hypgeom_bessel_ctx_clear(acb_hypgeom_bessel_ctx_t ctx)
{
    acb_clear(ctx->nu);
    acb_clear(ctx->mnu);
    acb_hypgeom_gamma_ctx_clear(ctx->gp);
    acb_hypgeom_gamma_ctx_clear(ctx->gm);
    fmpqi_clear(ctx->q);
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
    if (g->rgamma_prec < wp && h->rgamma_prec >= wp && (acb_is_exact(nu) || ctx->exact_q) && !acb_is_int(nu))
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

/*
    sum_k w^k / ((b)_k k!) for a rational b and real w (a ball), by the
    rational kernels of arb_hypgeom (the terms cost small-integer
    operations, where a ball b of full length costs full-length ones):
    N terms, where the terms decrease beyond the largest by 2^-(prec+4)
    and by a ratio r = |w| / ((N + 1)(b + N)) <= 1/2 from there on, so
    that the tail is at most T / (1 - r), T the bound of the term N.
    The cancellation is the caller's (in prec).  Returns 0 if some b + k
    vanishes or N would exceed 20 prec + 1000.
*/
static int
bessel_0f1_fmpq(arb_t res, const fmpq_t b, const arb_t w, slong prec)
{
    double wd, bd, l, lmax;
    slong N, Nmax;
    fmpq_t bb[2];
    arb_t t, u;
    mag_t T;
    int ok = 0;

    if (arb_is_zero(w))
    {
        arb_one(res);
        return 1;
    }

    /* (b a nonpositive integer: a pole of the terms) */
    if (fmpz_is_one(fmpq_denref(b)) && fmpz_sgn(fmpq_numref(b)) <= 0)
        return 0;

    wd = arf_get_d(arb_midref(w), ARF_RND_UP);
    wd = fabs(wd) + mag_get_d(arb_radref(w));
    bd = fmpq_get_d(b);
    if (!(wd < 1e100) || !(fabs(bd) < 1e15))
        return 0;

    Nmax = 20 * prec + 1000;
    l = lmax = 0.0;
    for (N = 0; N < Nmax; N++)
    {
        if (bd + N > 0.0 && wd <= 0.5 * (N + 1.0) * (bd + N)
            && (l - lmax) * 1.4426950408889634 < -(double) prec - 4.0)
            break;
        l += log(wd) - log(N + 1.0) - log(fabs(bd + N));
        lmax = fmax(lmax, l);
    }
    if (N >= Nmax)
        return 0;

    arb_init(t); arb_init(u); mag_init(T);
    fmpq_init(bb[0]); fmpq_init(bb[1]);

    /* T >= |w|^N / (|(b)_N| N!), r = |w| / ((N + 1)(b + N)) */
    arb_set_fmpq(t, b, 64);
    arb_hypgeom_rising_ui(t, t, N, 64);
    arb_abs(t, t);
    arb_fac_ui(u, N, 64);
    arb_mul(t, t, u, 64);
    arb_abs(u, w);
    arb_pow_ui(u, u, N, 64);
    arb_div(t, u, t, 64);
    arb_set_fmpq(u, b, 64);
    arb_add_ui(u, u, N, 64);
    arb_mul_ui(u, u, N + 1, 64);
    {
        arb_t v;
        arb_init(v);
        arb_abs(v, w);
        arb_div(u, v, u, 64);
        arb_sub_ui(v, u, 1, 64);
        arb_neg(v, v);
        if (arb_is_positive(v))
        {
            arb_div(t, t, v, 64);
            arb_get_mag(T, t);
            ok = mag_is_finite(T);
        }
        arb_clear(v);
    }

    if (ok)
    {
        fmpq_set(bb[0], b);
        fmpq_one(bb[1]);
        arb_hypgeom_sum_fmpq_arb(res, NULL, 0, (const fmpq *) bb, 2, w, 0, N, prec);
        arb_add_error_mag(res, T);
    }

    arb_clear(t); arb_clear(u); mag_clear(T);
    fmpq_clear(bb[0]); fmpq_clear(bb[1]);
    return ok;
}

/* 0F1(; b; w) for b = e nu + 1 (e = +-1), nu +- the rational order of the
   context, real, and real w: the rational kernel (returns 1), else 0 */
int
_acb_hypgeom_bessel_ctx_0f1(acb_t res, acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu,
    int e, const acb_t w, slong prec)
{
    fmpqi_t q;
    fmpq_t b;
    int s, ok = 0;

    if (ctx == NULL || !ctx->exact_q || !acb_is_real(w) || prec < BESSEL_CTX_0F1_PREC)
        return 0;

    fmpqi_init(q);
    fmpq_init(b);
    s = _acb_hypgeom_bessel_ctx_fmpqi(q, ctx, nu);
    if (s != 0 && fmpqi_is_real(q))
    {
        fmpq_set_fmpz_frac(b, fmpzi_realref(fmpqi_numref(q)), fmpqi_denref(q));
        if (e < 0)
            fmpq_neg(b, b);
        fmpq_add_ui(b, b, 1);
        ok = bessel_0f1_fmpq(acb_realref(res), b, acb_realref(w), prec);
        if (ok)
            arb_zero(acb_imagref(res));
    }
    fmpqi_clear(q);
    fmpq_clear(b);
    return ok;
}

/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5.2

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Rigorous evaluation and bounds of the incomplete gamma functions by
    integration along steepest-descent contours (sd_plan.c,
    sd_integrate.c).  In the logarithmic variable w = log t,

        Gamma(s, z) = int_{Log z}^{V+(0)} exp(phi(w)) dw,
        gamma(s, z) = int_{V}^{Log z} exp(phi(w)) dw,

    with phi(w) = -e^w + s w, that is, alpha = -1, beta = 0, nu = -s in
    the notation of sd.h, where V+(0) is the valley Re w -> +inf, Im w
    near 0, and V the valley to the left, w -> inf in a direction along
    which Re(s w) -> -inf: for Re s > 0 this is the defining integral,
    and otherwise (in a direction turned away from the real axis, when
    Im s != 0) its analytic continuation in s.  The principal branch
    Log z gives the principal branches of the functions; a ball z
    crossing the cut (-inf, 0) is split along it.

    The path of steepest descent from Log z runs into one of the two
    valleys (or another one, or a saddle).  The function whose contour
    is found by the planner (directly, or through the saddles) is
    integrated; the other one is obtained from Gamma(s, z) + gamma(s, z)
    = Gamma(s), which is then free from cancellation.  This matters
    when |Im s| is large: the valley V is then separated from V+(0) by
    infinitely many saddles (with contributions in geometric
    progression, summing to Gamma(s)).  If the descent flow leads
    nowhere (s near 0), the upper function is integrated along a fixed
    polygon.

    Where it is expected to be cheaper, the integral is computed by the
    saddle-point series of sd_series.c instead of the quadrature (for
    exact s; the piece from Log z is expanded at the saddle Log s + 2 pi i k
    nearest to it, with incomplete Gaussian moments, when Log z is close
    to the saddle: the transition region z ~ s for large s).
*/

#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "acb_hypgeom/sd.h"

#define BOUND_DROP 24.0
#define BOUND_TAILTOL 16.0
#define QUAD_MAXDROP 16.0
/* from this precision, a series result short of the precision is
   retried on a deeper contour before the quadrature */
#define GAMMA_REPLAN_PREC 2048


/* the extra bits for the starting point Log z for large s and z: the
   integrand varies at the rate |z - s| there (and Log z has up to 10
   bits before the point); for an exact z the rounding of Log z would
   otherwise dominate the bound */
static slong acb_bits_size(const acb_t x);

static slong
gamma_start_bits(const acb_t s, const acb_t z)
{
    slong e = FLINT_MAX(acb_bits_size(s), acb_bits_size(z));
    return (e > 30) ? e - 18 : 0;
}

/* an upper bound for the exponents of the midpoints of the parts of x */
static slong
acb_bits_size(const acb_t x)
{
    slong e = arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(x)));
    slong f = arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(x)));
    e = FLINT_MAX(e, f);
    return FLINT_MIN(e, 4000);
}

/* the number of bits of s if it is large */
static slong
gamma_large_bits(const acb_t s)
{
    slong e = acb_bits_size(s);
    return (e >= 44) ? e : 0;
}

/* The problem with a contour for the upper function or for minus the
   lower function (as flagged by upper) */
typedef struct
{
    sd_problem P;
    sd_work W;
    sd_contour C;
    acb_t alpha, nu, start;
    sd_end a, b;             /* the ends of C */
    int upper;
}
gamma_plan;

static int
gamma_plan_init(gamma_plan * G, const acb_t s, const acb_t z, int side, int upper,
    double drop, double tailtol, double maxdrop, slong wp)
{
    sd_end a = sd_end_make(SD_START, 0), vp = sd_end_make(SD_PLUS, 0), vl = sd_end_make(SD_LINEAR, 0);
    int ok;

    acb_init(G->alpha);
    acb_init(G->nu);
    acb_init(G->start);

    acb_set_si(G->alpha, -1);
    acb_neg(G->nu, s);
    /* Log z, continuous on a ball touching the cut from the given side
       (or on either side, if side = 0): Log z = Log(-z) +- pi i for
       +-Im z >= 0 */
    if (arb_is_negative(acb_realref(z)))
    {
        arb_t pi;
        arb_init(pi);
        arb_const_pi(pi, wp);
        acb_neg(G->start, z);
        acb_log(G->start, G->start, wp);
        if (side > 0 || (side == 0 && arb_is_nonnegative(acb_imagref(z))))
            arb_add(acb_imagref(G->start), acb_imagref(G->start), pi, wp);
        else
            arb_sub(acb_imagref(G->start), acb_imagref(G->start), pi, wp);
        arb_clear(pi);
    }
    else
        acb_log(G->start, z, wp);

    /* (frames from |s| ~ 2^34 rather than 2^44: without them the bounds
       lost some 10 bits at |s| ~ 2^36, 300 at 2^38 and 100 to 4000 at
       2^40 to 2^42, complex s, |z| ~ 2^4 to 2^10 at 128 bits; the
       frames cost some 30 percent more there) */
    if (_acb_hypgeom_sd_problem_init_frames(&G->P, G->alpha, 0, G->nu, G->start, drop, tailtol, maxdrop,
            acb_bits_size(s) >= 35))
    {
        G->P.xzstart = z;
        _acb_hypgeom_sd_work_init(&G->W, &G->P);

        G->a = a;
        G->upper = upper;
        G->b = upper ? vp : vl;
        ok = _acb_hypgeom_sd_plan(&G->C, &G->W, &G->P, a, G->b, 0);
        if (!ok)
        {
            G->upper = !upper;
            G->b = upper ? vl : vp;
            ok = _acb_hypgeom_sd_plan(&G->C, &G->W, &G->P, a, G->b, 0);
        }
        if (!ok)
        {
            G->upper = 1;
            G->b = vp;
            ok = _acb_hypgeom_sd_plan(&G->C, &G->W, &G->P, a, G->b, 1);
        }
        if (ok)
            return 1;

        _acb_hypgeom_sd_work_clear(&G->W);
    }

    acb_clear(G->alpha);
    acb_clear(G->nu);
    acb_clear(G->start);
    return 0;
}

static void
gamma_plan_clear(gamma_plan * G)
{
    _acb_hypgeom_sd_contour_clear(&G->C);
    _acb_hypgeom_sd_work_clear(&G->W);
    acb_clear(G->alpha);
    acb_clear(G->nu);
    acb_clear(G->start);
}

typedef struct
{
    int upper;
    acb_hypgeom_gamma_ctx_struct * ctx;
}
gamma_int_param;

static int
gamma_nosplit(acb_t res, acb_t FLINT_UNUSED(res2), const acb_t s, const acb_t z, int side, slong prec, void * vparam)
{
    gamma_int_param * param = vparam;
    gamma_plan G;
    double tol = prec * SD_LN2 + 12.0;
    int ok, upper = param->upper;
    slong wp = prec + 30 + gamma_start_bits(s, z);

    if (!gamma_plan_init(&G, s, z, side, upper, tol, tol, QUAD_MAXDROP, wp))
        return 0;

    /* by the saddle-point series (sd_series.c: exact s, the piece from
       the start expanded at a nearby saddle) where it is expected to
       cost less than the quadrature, and otherwise by quadrature */
    /* (as for the Bessel functions, _acb_hypgeom_sd_evaluate) */
    {
        sd_policy pol;
        pol.series = 1;
        pol.maxratio = 0.9;
        pol.short_bits = 30;
        pol.replan_prec = GAMMA_REPLAN_PREC;
        pol.maxdrop = QUAD_MAXDROP;
        pol.noquad = 0;
        ok = _acb_hypgeom_sd_evaluate(res, &G.C, &G.P, G.a, G.b, prec, &pol);
    }
    if (!G.upper)
        acb_neg(res, res);

    if (ok && G.upper != upper)
    {
        acb_t g;
        acb_init(g);
        /* (for large complex s, acb_gamma loses the bits of s) */
        _acb_hypgeom_gamma_of_s(g, s, prec + 20 + gamma_large_bits(s), param->ctx);
        acb_sub(res, g, res, prec + 20);
        acb_clear(g);
    }

    gamma_plan_clear(&G);
    return ok;
}

int
_acb_hypgeom_gamma_incomplete_integration(acb_t res, const acb_t s, const acb_t z, int upper, slong prec)
{
    return _acb_hypgeom_gamma_incomplete_integration_ctx(res, s, z, upper, prec, NULL);
}

int
_acb_hypgeom_gamma_incomplete_integration_ctx(acb_t res, const acb_t s, const acb_t z, int upper,
    slong prec, acb_hypgeom_gamma_ctx_struct * ctx)
{
    acb_t t;
    int ok;
    gamma_int_param param;

    param.upper = upper;
    param.ctx = ctx;
    if (ctx != NULL && ctx->exact_q && s == ctx->s)
        _acb_hypgeom_gamma_ctx_prepare(ctx, prec + 20);

    if (!acb_is_finite(s) || !acb_is_finite(z) || acb_contains_zero(z))
        return 0;

    acb_init(t);

    if (ACB_HYPGEOM_CROSSES_CUT(z))
        ok = _acb_hypgeom_split_at_cut(t, NULL, s, z, prec, gamma_nosplit, &param);
    else
        ok = gamma_nosplit(t, NULL, s, z, 0, prec, &param);

    ok = ok && acb_is_finite(t);
    if (ok)
        acb_set_round(res, t, prec);

    acb_clear(t);
    return ok;
}

/* Bounds for sup |F| and sup |dF/ds| over the input balls from the L1
   norms along the contour (dF/ds has the integrand w exp(phi)), with
   bounds for Gamma(s) and Gamma'(s) = Gamma(s) psi(s) added for the
   complementary function. */
int
_acb_hypgeom_gamma_incomplete_integration_bounds(mag_t M, mag_t Ds,
    const acb_t s, const acb_t z, int upper)
{
    gamma_plan G;
    int ok = 1;
    slong wp = 64;

    mag_inf(M);
    mag_inf(Ds);

    if (acb_is_finite(s) && acb_is_finite(z))
        wp += gamma_start_bits(s, z);

    if (!acb_is_finite(s) || !acb_is_finite(z) || acb_contains_zero(z) || ACB_HYPGEOM_CROSSES_CUT(z)
        || !gamma_plan_init(&G, s, z, 0, upper, BOUND_DROP, BOUND_TAILTOL, 1.0, wp))
        return 0;

    /* (the contour is planned heuristically; the bounds along it are
       rigorous) */
    {
        mag_struct L[3];
        int k;

        for (k = 0; k < 3; k++)
            mag_init(L + k);
        ok = _acb_hypgeom_sd_contour_bounds(L, &G.C, &G.P, G.alpha, 0, G.nu, G.start);
        mag_set(M, L);
        mag_set(Ds, L + 2);
        for (k = 0; k < 3; k++)
            mag_clear(L + k);
    }

    if (!ok)
    {
        mag_inf(M);
        mag_inf(Ds);
        gamma_plan_clear(&G);
        return 0;
    }

    if (G.upper != upper)
    {
        acb_t g, d;
        mag_t t;

        acb_init(g);
        acb_init(d);
        mag_init(t);
        acb_gamma(g, s, 32 + gamma_large_bits(s));
        acb_digamma(d, s, 32);
        acb_mul(d, d, g, 32);
        acb_get_mag(t, g);
        mag_add(M, M, t);
        acb_get_mag(t, d);
        mag_add(Ds, Ds, t);
        ok = mag_is_finite(M) && mag_is_finite(Ds);
        acb_clear(g);
        acb_clear(d);
        mag_clear(t);
    }

    gamma_plan_clear(&G);
    return ok;
}

/*
    The jet of Gamma(s + e, z) in e by the saddle-point series (exact s and
    z, z not on the cut): the series of sd_series.c over C[e] / e^len in
    nu = -s - e (_acb_hypgeom_sd_series_jet), with the Cauchy bounds of the
    coefficients from the disk |e| <= r_e; Gamma(s + e) minus the lower
    function where the contour was planned for that.  The radius allows
    for the factor e^(-e w) on the contour, |w| ~ |Log s| near the saddle.
    Returns 0 if this does not apply (the caller falls back to other
    methods); the result may also fall short of the precision.
*/
int
_acb_hypgeom_gamma_incomplete_integration_jet(acb_ptr res, const acb_t s, const acb_t z,
    slong len, slong prec)
{
    gamma_plan G;
    acb_ptr T, U;
    mag_t re;
    double tol, sr, si, L;
    slong jprec, wp, k;
    int ok;

    if (len <= 0)
        return 1;
    if (!acb_is_exact(s) || !acb_is_exact(z) || !acb_is_finite(s) || !acb_is_finite(z)
        || acb_is_zero(z) || ACB_HYPGEOM_CROSSES_CUT(z)
        || (arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z))))
        return 0;

    jprec = prec + 2 * len + 10 + 64 + prec / 256;
    wp = jprec + 30 + gamma_start_bits(s, z);
    tol = jprec * SD_LN2 + 12.0;

    if (!gamma_plan_init(&G, s, z, 0, 1, tol, tol, QUAD_MAXDROP, wp))
        return 0;

    T = _acb_vec_init(len);
    U = _acb_vec_init(len);
    mag_init(re);

    sr = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
    si = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
    L = fabs(0.5 * log(sr * sr + si * si)) + 4.0;
    if (!(L < 1e300) || L != L)
        L = 4.0;
    mag_set_d(re, 1.0 / L);

    /* (failure: 0, or -1 for a piece that needs the quadrature, which
       the series do not allow at high precision) */
    ok = _acb_hypgeom_sd_series_jet(T, len, re, &G.C, &G.P, G.alpha, G.nu, jprec, 1);
    if (ok == 0)
    {
        mag_mul_2exp_si(re, re, -4);
        ok = _acb_hypgeom_sd_series_jet(T, len, re, &G.C, &G.P, G.alpha, G.nu, jprec + 4 * len, 1);
    }
    ok = (ok > 0);

    if (ok)
    {
        /* nu = -s - e */
        for (k = 1; k < len; k += 2)
            acb_neg(T + k, T + k);
        if (!G.upper)
        {
            _acb_vec_neg(T, T, len);
            acb_set(U, s);
            acb_one(U + 1);
            {
                acb_ptr g = _acb_vec_init(len);
                _acb_poly_gamma_series(g, U, 2, len, prec + 20 + gamma_large_bits(s));
                _acb_vec_sub(T, g, T, len, prec + 20);
                _acb_vec_clear(g, len);
            }
        }
        for (k = 0; k < len; k++)
            acb_set_round(res + k, T + k, prec);
        ok = _acb_vec_is_finite(res, len);
    }

    _acb_vec_clear(T, len);
    _acb_vec_clear(U, len);
    mag_clear(re);
    gamma_plan_clear(&G);
    return ok;
}

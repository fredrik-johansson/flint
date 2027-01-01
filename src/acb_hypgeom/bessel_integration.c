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
    Rigorous evaluation and bounds of the Bessel functions from the
    Schlafli integrals along steepest-descent contours (sd_plan.c,
    sd_integrate.c).  With phi(w) = zeta sinh w - nu w, that is,
    alpha = -beta = zeta / 2 in the notation of sd.h, and the valleys
    V+(k): Re w -> +inf, Im w near (2k+1) pi - arg zeta and
    V-(k): Re w -> -inf, Im w near arg zeta + 2 pi k
    (DLMF 10.9.17-18, 10.27.6, 10.32.8),

        J_nu(z)  = (1/2 pi i) int_{V+(-1)}^{V+(0)},         zeta = z
        H1_nu(z) = (1/pi i)   int_{V-(0)}^{V+(0)},          zeta = z
        H2_nu(z) = -(1/pi i)  int_{V-(0)}^{V+(-1)},         zeta = z
        Y_nu(z)  = (H1_nu(z) - H2_nu(z)) / (2 i)
        I_nu(z)  = e^{-+ i pi nu/2} J_nu(+- i z)
        K_nu(z)  = (1/2) e^{- i pi nu/2} int_{V-(0)}^{V+(-1)},  zeta = -i z
                 = (1/2) e^{+ i pi nu/2} int_{V-(0)}^{V+(0)},   zeta = i z

    Since the valleys follow arg zeta in (-pi, pi], this gives the
    principal branches, continuous from above on the cut (-inf, 0).  The
    integrals are analytic in zeta, so for a ball z the enclosures and
    bounds are valid for the continuation from the midpoint: a ball
    crossing the cut is split along it.
*/

#include <math.h>
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"

#define BESSEL_SERIES_PREC 129
#include "acb_hypgeom/impl.h"
#include "acb_hypgeom/sd.h"

#define KIND_J ACB_HYPGEOM_KIND_BESSEL_J
#define KIND_Y ACB_HYPGEOM_KIND_BESSEL_Y
#define KIND_JY ACB_HYPGEOM_KIND_BESSEL_JY
#define KIND_H1 ACB_HYPGEOM_KIND_HANKEL_1
#define KIND_H2 ACB_HYPGEOM_KIND_HANKEL_2
#define KIND_I ACB_HYPGEOM_KIND_BESSEL_I
#define KIND_K ACB_HYPGEOM_KIND_BESSEL_K

/* the bounds: trace until exp(Re phi - top) < e^-24 */
#define BOUND_DROP 24.0
#define BOUND_TAILTOL 16.0
/* the largest drop of Re phi per planner step for the quadrature (the
   chords are chosen from the planned polygon) */
#define QUAD_MAXDROP 16.0

/* from this precision, a series result short of the precision is
   retried on a deeper contour before the quadrature */
#define BESSEL_REPLAN_PREC 2048

/* the rotation zeta = z, i z, -i z (rot = 0, 1, -1) for each function */
static int
bessel_rot(int kind, const acb_t z)
{
    double arg = atan2(arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR),
                       arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR));

    /* I_nu(z) = e^{-i pi nu/2} J_nu(i z) (arg z <= pi/2),
               = e^{+i pi nu/2} J_nu(-i z) (arg z >= -pi/2) */
    if (kind == KIND_I)
        return (arg <= SD_PI / 4) ? 1 : -1;
    /* the first form of K for arg z >= 0 */
    if (kind == KIND_K)
        return (arg >= 0) ? -1 : 1;
    return 0;
}

/* alpha = zeta / 2 */
static void
bessel_alpha(acb_t alpha, const acb_t z, int rot)
{
    if (rot == 0) acb_set(alpha, z);
    else if (rot == 1) acb_mul_onei(alpha, z);
    else acb_div_onei(alpha, z);
    acb_mul_2exp_si(alpha, alpha, -1);
}

/* whether the ball z crosses the branch cut */
static int
crosses_cut(const acb_t z)
{
    return arb_contains_zero(acb_imagref(z)) && !arb_is_exact(acb_imagref(z))
        && !arb_is_positive(acb_realref(z));
}

static double
bessel_abs_d(const acb_t x)
{
    return ACB_HYPGEOM_ABS_D(x);
}

/* (the planning problem is set up when first needed) */
typedef struct
{
    sd_problem P;
    sd_work W;
    acb_t alpha;
    acb_srcptr nu;
    slong prec;
    int ready;
    int quad;       /* jets: the pieces without a series by quadrature */
    int noquad;     /* values: no quadrature (ACB_HYPGEOM_BESSEL_NOQUAD) */
}
bessel_ctx;

static int
bessel_ctx_init(bessel_ctx * B, const acb_t nu, const acb_t z, int rot, slong prec)
{
    B->quad = 0;
    B->noquad = 0;
    acb_init(B->alpha);
    bessel_alpha(B->alpha, z, rot);
    B->nu = nu;
    B->prec = prec;
    B->ready = 0;
    return 1;
}

static int
bessel_ctx_prepare(bessel_ctx * B)
{
    /* (at high precision with some margin: the rigorous bound for the
       rest of the contour beyond the series can exceed the estimate of
       the plan by some hundred bits, see bessel_integral_deeper) */
    double tol = (B->prec + ((B->prec >= BESSEL_REPLAN_PREC) ? B->prec / 256 + 32 : 0)) * SD_LN2 + 12.0;

    if (B->ready)
        return B->ready > 0;
    B->ready = -1;
    if (!_acb_hypgeom_sd_problem_init(&B->P, B->alpha, 1, B->nu, NULL, tol, tol, QUAD_MAXDROP))
        return 0;
    _acb_hypgeom_sd_work_init(&B->W, &B->P);
    B->ready = 1;
    return 1;
}

static void
bessel_ctx_clear(bessel_ctx * B)
{
    if (B->ready > 0)
        _acb_hypgeom_sd_work_clear(&B->W);
    acb_clear(B->alpha);
}

/* (a series result short of the precision by the bound for the rest
   of the contour, beyond the ends W of the series to the valleys: the
   contour once more with the tails acc - prec + 64 bits deeper, before
   the quadrature, whose Gauss-Legendre nodes at such precisions cost
   minutes; the series again at the same precision.  K_nu(z), nu ~
   231904 + 349788i, z ~ 246639 + 124957i, at 10^5 bits: the rest
   164 bits above the tolerance, also at 196 more bits for the sum) */
static int
bessel_integral_deeper(acb_t res, bessel_ctx * B, const sd_problem * P,
    sd_end a, sd_end b, slong acc)
{
    sd_problem P2;
    sd_work W2;
    sd_contour C2;
    acb_t t;
    double tol = (2.0 * B->prec - acc + 64.0) * SD_LN2 + 12.0;
    int ok = 0;

    if (!_acb_hypgeom_sd_problem_init_frames(&P2, B->alpha, 1, B->nu, NULL, tol, tol, QUAD_MAXDROP, P->big))
        return 0;
    P2.pairw = P->pairw;
    _acb_hypgeom_sd_work_init(&W2, &P2);
    if (_acb_hypgeom_sd_plan(&C2, &W2, &P2, a, b, 1))
    {
        acb_init(t);
        if (_acb_hypgeom_sd_series(t, &C2, &P2, B->alpha, B->nu, B->prec, 0.9)
            && acb_rel_accuracy_bits(t) >= B->prec - 30)
        {
            acb_swap(res, t);
            ok = 1;
        }
        acb_clear(t);
        _acb_hypgeom_sd_contour_clear(&C2);
    }
    _acb_hypgeom_sd_work_clear(&W2);
    return ok;
}

/* the integral from the valley a to the valley b along the planned
   contour for the problem P (with the work W): 1 on success, 0 on
   failure, -1 if no contour was found */
static int
bessel_integral_plan(acb_t res, bessel_ctx * B, sd_problem * P, sd_work * W,
    sd_end a, sd_end b)
{
    sd_contour C;
    int ok;

    if (!_acb_hypgeom_sd_plan(&C, W, P, a, b, 1))
        return -1;
    /* by the saddle-point series (sd_series.c) if it applies and is
       expected to cost less than the quadrature (with a margin for the
       accuracy of the estimates), and otherwise by quadrature; not up to
       128 bits, where it seldom wins against the quadrature in double
       arithmetic and its plan (the search for the number of terms, some
       20 us per saddle) costs as much as a quarter to a half of it (J and
       Y of order 100 to 1000 at |z| = 1.1 to 2 |nu|, 30 to 128 bits: 1.2
       to 1.8 times slower); from 129 bits (it was 192, but from 129 to 191
       bits the quadrature costs some ten times more: H and J, Y of order
       ~5000 at z ~ 10^5, 2 ms against 0.1 ms); and for |nu| >= 2^16, where
       the series needs few terms (Y_nu(0.4 nu) below the turning point,
       nu ~ 2^70, 128 bits: 0.9 -> 0.36 ms) */
    /* (the series, falling back to the quadrature if it fails or, for
       exact input, if its result falls short of the precision by more
       than a few bits, as the quadrature does not: a safeguard for the planning in double
       precision, which is heuristic) */
    ok = (B->prec >= BESSEL_SERIES_PREC || bessel_abs_d(B->nu) >= 65536.0)
            && _acb_hypgeom_sd_series(res, &C, P, B->alpha, B->nu, B->prec, 0.9);
    if (ok && acb_is_exact(B->alpha) && acb_is_exact(B->nu))
    {
        slong acc = acb_rel_accuracy_bits(res);

        if (acc < B->prec - 30)
        {
            ok = 0;
            if (B->prec >= BESSEL_REPLAN_PREC && acc >= B->prec / 2)
                ok = bessel_integral_deeper(res, B, P, a, b, acc);
        }
    }
    ok = ok || (!B->noquad && _acb_hypgeom_sd_integrate(res, &C, P, B->alpha, B->nu, B->prec));
    _acb_hypgeom_sd_contour_clear(&C);
    return ok;
}

/* the integral from the valley a to the valley b */
static int
bessel_integral(acb_t res, bessel_ctx * B, sd_end a, sd_end b)
{
    int ok;

    /* by the series along a contour known in advance (real order and
       real or imaginary zeta), without planning */
    if (_acb_hypgeom_sd_series_line(res, B->alpha, B->nu, a, b, B->prec))
        return 1;

    if (!bessel_ctx_prepare(B))
        return 0;
    ok = bessel_integral_plan(res, B, &B->P, &B->W, a, b);
    if (ok > 0)
        return ok;

    /* (if the planning in double precision finds no contour: once more
       with a pair of saddles treated as one only when much closer than
       the width, and then with frames, whose saddles are computed in ball
       arithmetic; with pairs up to 32 widths instead of 8, Y_nu(z), nu =
       2^32 + 1/4, z = nu - 256 2^(32/3) at 33220 bits gave no contour,
       and the result was nan.  Also where the integration along the
       contour fails: J of real order just below the turning point at
       low precision, where the polygon of the pair passes between the
       saddles and the integral is that of the lower one (the parts
       cancel), J_4000.5(0.95 nu) at 64 bits: the 0F1 series at the
       working precision, 6 10^349 +- 10^351 in 5 ms, now 62 bits in
       0.26 ms by the saddles apart; Y_10000.5(0.95 nu) at 256 bits 74
       -> 2.3 ms) */
    {
        sd_problem P2;
        sd_work W2;
        double tol = B->prec * SD_LN2 + 12.0;
        int big;

        ok = 0;
        for (big = 0; big <= 1 && !ok; big++)
        {
            if (_acb_hypgeom_sd_problem_init_frames(&P2, B->alpha, 1, B->nu, NULL, tol, tol, QUAD_MAXDROP, big))
            {
                P2.pairw = 0.5;
                _acb_hypgeom_sd_work_init(&W2, &P2);
                ok = (bessel_integral_plan(res, B, &P2, &W2, a, b) > 0);
                _acb_hypgeom_sd_work_clear(&W2);
            }
        }
        return ok;
    }
}

/* J, Y, H1 or H2, or J and Y together */
static int
bessel_jyh(acb_t res, acb_t res2, int kind, const acb_t nu, const acb_t z, slong prec, int flags)
{
    bessel_ctx B;
    acb_t I1, I2, t;
    sd_end vm = sd_end_make(SD_MINUS, 0), vp0 = sd_end_make(SD_PLUS, 0), vp1 = sd_end_make(SD_PLUS, -1);
    slong wp = prec + 20;
    int ok = 1, need1, need2, real, direct_j, want_j, want_y;

    if (!bessel_ctx_init(&B, nu, z, 0, prec))
        return 0;
    B.noquad = (flags & ACB_HYPGEOM_BESSEL_NOQUAD) != 0;

    acb_init(I1);
    acb_init(I2);
    acb_init(t);

    want_j = (kind == KIND_J || kind == KIND_JY);
    want_y = (kind == KIND_Y || kind == KIND_JY);

    /* For real nu and z > 0, the Hankel integrals int_1 (to V+(0)) and
       int_2 (to V+(-1)) are complex conjugates.  J = (int_1 - int_2) /
       (2 pi i) from these cancels where J is exponentially smaller than
       Y (|z| < |nu|); it is then integrated directly. */
    real = acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z));
    {
        /* (2 |alpha| >= |nu|: for real nu and z exactly, as the doubles
           do not separate z from nu for large nu close to the turning
           point, where J is still exponentially small) */
        int ge;
        if (real)
        {
            arb_t u, v;
            arb_init(u); arb_init(v);
            arb_abs(u, acb_realref(nu));
            arb_abs(v, acb_realref(z));
            ge = !arb_lt(v, u);
            arb_clear(u); arb_clear(v);
        }
        else
            ge = 2.0 * bessel_abs_d(B.alpha) >= bessel_abs_d(nu);
        direct_j = want_j && !((real || want_y) && ge);
    }
    need2 = !real && (kind == KIND_H2 || want_y || (want_j && !direct_j));
    need1 = (kind == KIND_H1 || want_y || (want_j && !direct_j) || (real && kind == KIND_H2));

    if (need1)
        ok = bessel_integral(I1, &B, vm, vp0);
    if (ok && need2)
        ok = bessel_integral(I2, &B, vm, vp1);
    if (ok && real)
        acb_conj(I2, I1);
    if (ok && direct_j)
        ok = bessel_integral(t, &B, vp1, vp0);

    if (ok)
    {
        arb_t pi;
        arb_init(pi);
        arb_const_pi(pi, wp);

        if (kind == KIND_H1)
        {
            acb_div_onei(res, I1);
            acb_div_arb(res, res, pi, wp);
        }
        else if (kind == KIND_H2)
        {
            acb_mul_onei(res, I2);
            acb_div_arb(res, res, pi, wp);
        }

        if (want_j)
        {
            /* (int_1 - int_2) / (2 pi i) */
            if (!direct_j)
                acb_sub(t, I1, I2, wp);
            acb_div_onei(t, t);
            acb_div_arb(t, t, pi, wp);
            acb_mul_2exp_si(res, t, -1);
        }

        if (want_y)
        {
            /* -(int_1 + int_2) / (2 pi) */
            acb_ptr y = (kind == KIND_JY) ? res2 : res;
            acb_add(t, I1, I2, wp);
            acb_div_arb(t, t, pi, wp);
            acb_mul_2exp_si(t, t, -1);
            acb_neg(y, t);
        }

        arb_clear(pi);
    }

    bessel_ctx_clear(&B);
    acb_clear(I1);
    acb_clear(I2);
    acb_clear(t);
    return ok;
}

/* the number of bits lost in exp(pi i nu) through the imaginary part
   of nu */
static slong
bessel_order_bits(const acb_t nu)
{
    slong e;

    if (arf_is_zero(arb_midref(acb_imagref(nu))) || !arf_is_finite(arb_midref(acb_imagref(nu))))
        return 0;
    e = arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(nu)));
    return FLINT_MIN(FLINT_MAX(e, 0), 1100);
}

/* the number of bits of a large z (acb_exp gives up on numbers beyond
   2^(2 prec)) */
static slong
bessel_large_bits(const acb_t z)
{
    slong e, f;

    if (!acb_is_finite(z) || (arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 64) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), 64) < 0))
        return 0;
    e = arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(z)));
    f = arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(z)));
    e = FLINT_MAX(e, f);
    return FLINT_MIN(e, 1100);
}

/* I or K, optionally scaled by exp(-+z) */
static int
bessel_ik(acb_t res, int kind, const acb_t nu, const acb_t z, int scaled, slong prec, int flags)
{
    bessel_ctx B;
    acb_t t, u;
    sd_end ea, eb;
    slong wp = prec + 20;
    int ok, rot = bessel_rot(kind, z);

    if (!bessel_ctx_init(&B, nu, z, rot, prec))
        return 0;
    B.noquad = (flags & ACB_HYPGEOM_BESSEL_NOQUAD) != 0;

    acb_init(t);
    acb_init(u);

    if (kind == KIND_K)
        ea = sd_end_make(SD_MINUS, 0), eb = sd_end_make(SD_PLUS, (rot == -1) ? -1 : 0);
    else
        ea = sd_end_make(SD_PLUS, -1), eb = sd_end_make(SD_PLUS, 0);

    /* real order and argument: the series along the known contour gives
       r i^imag e^(-i pi nu m / 2) with r real, so that the phases cancel
       exactly (in practice: m = -1, imag = (kind == KIND_I)) */
    if (acb_is_real(nu) && acb_is_real(z))
    {
        arb_t r;
        int m, imag, e, q;

        arb_init(r);
        if (_acb_hypgeom_sd_series_line_real(r, &m, &imag, B.alpha, nu, ea, eb, prec))
        {
            /* the result is r i^e e^(i pi nu q / 2) / 2 (/ pi for I) */
            e = imag - (kind == KIND_I);
            q = -m + (((kind == KIND_I) == (rot == 1)) ? -1 : 1);
            if (q == 0 && e == 0)
            {
                arb_mul_2exp_si(r, r, -1);
                if (kind == KIND_I)
                {
                    arb_const_pi(acb_realref(u), wp);
                    arb_div(r, r, acb_realref(u), wp);
                }
                if (scaled)
                {
                    arb_set(acb_realref(u), acb_realref(z));
                    if (kind == KIND_I)
                        arb_neg(acb_realref(u), acb_realref(u));
                    arb_exp(acb_realref(u), acb_realref(u), wp + bessel_large_bits(z));
                    arb_mul(r, r, acb_realref(u), wp);
                }
                acb_set_arb(res, r);
                arb_clear(r);
                bessel_ctx_clear(&B);
                acb_clear(t);
                acb_clear(u);
                return 1;
            }
        }
        arb_clear(r);
    }

    ok = bessel_integral(t, &B, ea, eb);

    if (ok)
    {
        /* the factor 1/2 or 1/(2 pi i), times e^{-+ i pi nu / 2} (and
           e^{-+ z} if scaled) */
        acb_const_pi(u, wp);
        if (kind == KIND_I)
        {
            acb_div(t, t, u, wp);
            acb_div_onei(t, t);
        }
        acb_mul_2exp_si(t, t, -1);

        /* (with the real part of the argument reduced exactly and
           extra precision for its imaginary part: no loss of accuracy
           for large orders) */
        acb_mul_2exp_si(u, nu, -1);
        if ((kind == KIND_I) == (rot == 1))
            acb_neg(u, u);
        acb_exp_pi_i(u, u, wp + bessel_order_bits(nu));
        acb_mul(t, t, u, wp);
        if (scaled)
        {
            if (kind == KIND_I)
                acb_neg(u, z);
            else
                acb_set(u, z);
            acb_exp(u, u, wp + bessel_large_bits(z));
            acb_mul(t, t, u, wp);
        }
        acb_set(res, t);
    }

    bessel_ctx_clear(&B);
    acb_clear(t);
    acb_clear(u);
    return ok;
}

static int
bessel_nosplit(acb_t res, acb_t res2, int kind, const acb_t nu, const acb_t z, int scaled, slong prec, int flags)
{
    if (kind == KIND_I || kind == KIND_K)
        return bessel_ik(res, kind, nu, z, scaled, prec, flags);
    return bessel_jyh(res, res2, kind, nu, z, prec, flags);
}

/* res = the union of f(nu, z+) and f(nu, z-), where z+ and z- are the
   parts Im >= 0 and Im <= 0 of a ball z crossing the cut (-inf, 0); f
   is told which side it is called for (the balls z+ and z- may reach
   slightly across the real axis due to rounding) */
int
_acb_hypgeom_split_at_cut(acb_t res, acb_t res2, const acb_t nu, const acb_t z, slong prec,
    int (*f)(acb_t, acb_t, const acb_t, const acb_t, int, slong, void *), void * param)
{
    arf_t a, b, zero;
    acb_t zz, t, t2;
    int ok;

    arf_init(a);
    arf_init(b);
    arf_init(zero);
    acb_init(zz);
    acb_init(t);
    acb_init(t2);

    /* (rounded outwards) */
    arb_get_interval_arf(a, b, acb_imagref(z), 2 * MAG_BITS);
    arb_set(acb_realref(zz), acb_realref(z));
    arb_set_interval_arf(acb_imagref(zz), zero, b, 2 * MAG_BITS);
    ok = f(res, res2, nu, zz, 1, prec, param);

    /* (points with Im = 0 belong to the upper part) */
    if (ok && arf_sgn(a) < 0)
    {
        arb_set_interval_arf(acb_imagref(zz), a, zero, 2 * MAG_BITS);
        ok = f(t, t2, nu, zz, -1, prec, param);
        if (ok)
        {
            acb_union(res, res, t, prec);
            if (res2 != NULL)
                acb_union(res2, res2, t2, prec);
        }
    }

    arf_clear(a);
    arf_clear(b);
    arf_clear(zero);
    acb_clear(zz);
    acb_clear(t);
    acb_clear(t2);
    return ok;
}

typedef struct { int kind; int scaled; int flags; } bessel_param;

static int
bessel_func(acb_t res, acb_t res2, const acb_t nu, const acb_t z, int FLINT_UNUSED(side), slong prec, void * param)
{
    return bessel_nosplit(res, res2, ((bessel_param *) param)->kind, nu, z,
        ((bessel_param *) param)->scaled, prec, ((bessel_param *) param)->flags);
}

static int
bessel_integration_contour(acb_t res, acb_t res2, int kind, const acb_t nu, const acb_t z, int scaled, slong prec, int flags)
{
    acb_t t, t2;
    int ok;

    if (!acb_is_finite(nu) || !acb_is_finite(z) || acb_contains_zero(z))
        return 0;

    acb_init(t);
    acb_init(t2);

    /* K_{-nu} = K_nu, H1_{-nu} = e^{i pi nu} H1_nu, H2_{-nu} = e^{-i pi nu}
       H2_nu, and for integer n, J_{-n} = (-1)^n J_n, Y_{-n} = (-1)^n Y_n,
       I_{-n} = I_n (where the integrals for J and I would cancel) */
    if (arf_sgn(arb_midref(acb_realref(nu))) < 0
        && (kind == KIND_K || kind == KIND_H1 || kind == KIND_H2 || acb_is_int(nu)))
    {
        int odd = acb_is_int(nu) && !arf_is_int_2exp_si(arb_midref(acb_realref(nu)), 1);

        acb_neg(t, nu);
        ok = bessel_integration_contour(res, res2, kind, t, z, scaled, prec, flags);

        if (ok && (kind == KIND_H1 || kind == KIND_H2))
        {
            acb_exp_pi_i(t, t, prec + 10 + bessel_order_bits(nu));
            if (kind == KIND_H1)
                acb_mul(res, res, t, prec);
            else
                acb_div(res, res, t, prec);
        }
        else if (ok && odd && kind != KIND_K && kind != KIND_I)
        {
            acb_neg(res, res);
            if (kind == KIND_JY)
                acb_neg(res2, res2);
        }

        acb_clear(t);
        acb_clear(t2);
        return ok;
    }

    if (crosses_cut(z))
    {
        bessel_param param;
        param.kind = kind;
        param.scaled = scaled;
        param.flags = flags;
        ok = _acb_hypgeom_split_at_cut(t, t2, nu, z, prec, bessel_func, &param);
    }
    else
        ok = bessel_nosplit(t, t2, kind, nu, z, scaled, prec, flags);

    ok = ok && acb_is_finite(t) && acb_is_finite(t2);

    if (ok)
    {
        acb_set_round(res, t, prec);
        if (kind == KIND_JY)
            acb_set_round(res2, t2, prec);
    }

    acb_clear(t);
    acb_clear(t2);
    return ok;
}

/* |Im nu| < 2^-8, nu exact: the reflections below for an order close to the
   negative real axis (cos(pi nu), sin(pi nu) of size about 1) */
static int
bessel_small_imag(const acb_t nu)
{
    return acb_is_exact(nu) && arf_cmpabs_2exp_si(arb_midref(acb_imagref(nu)), -8) < 0;
}

/* The integration along a contour planned in advance, or known in advance
   (sd_series.c) for real order and argument, and for real negative order
   I from I_-a = I_a + (2/pi) sin(pi a) K_a (and I_-n = I_n), J and Y from
   J_a and Y_a (see below). */
int
_acb_hypgeom_bessel_integration_contour(acb_t res, acb_t res2, int kind, const acb_t nu, const acb_t z, int scaled, slong prec)
{
    return bessel_integration_contour(res, res2, kind, nu, z, scaled, prec, 0);
}

int
_acb_hypgeom_bessel_integration(acb_t res, acb_t res2, int kind, const acb_t nu, const acb_t z, int scaled, slong prec)
{
    return _acb_hypgeom_bessel_integration_flags(res, res2, kind, nu, z, scaled, prec, 0);
}

int
_acb_hypgeom_bessel_integration_flags(acb_t res, acb_t res2, int kind, const acb_t nu, const acb_t z, int scaled, slong prec, int flags)
{
    int ok;

    if (!acb_is_finite(nu) || !acb_is_finite(z) || acb_contains_zero(z))
        return 0;

    if (kind == KIND_I && res2 == NULL && arb_is_negative(acb_realref(nu))
        && (acb_is_real(nu) || bessel_small_imag(nu)))
    {
        if (acb_is_int(nu))
        {
            /* I_-n = I_n */
            acb_t a;
            acb_init(a);
            acb_neg(a, nu);
            ok = _acb_hypgeom_bessel_integration_flags(res, NULL, KIND_I, a, z, scaled, prec, flags);
            acb_clear(a);
            return ok;
        }
        else
        {
            acb_t a, I, K, s;
            slong wp = prec + 10;

            acb_init(a); acb_init(I); acb_init(K); acb_init(s);
            acb_neg(a, nu);
            ok = _acb_hypgeom_bessel_integration_flags(I, NULL, KIND_I, a, z, scaled, wp, flags)
                && _acb_hypgeom_bessel_integration_flags(K, NULL, KIND_K, a, z, scaled, wp, flags);
            if (ok)
            {
                acb_sin_pi(s, a, wp);
                acb_mul(K, K, s, wp);
                acb_const_pi(s, wp);
                acb_div(K, K, s, wp);
                acb_mul_2exp_si(K, K, 1);
                /* scaled: e^-z (2/pi) sin(pi a) K_a = (2/pi) sin(pi a) e^-2z (e^z K_a) */
                if (scaled)
                {
                    acb_mul_2exp_si(s, z, 1);
                    acb_neg(s, s);
                    acb_exp(s, s, wp + bessel_large_bits(z));
                    acb_mul(K, K, s, wp);
                }
                acb_add(res, I, K, prec);
            }
            acb_clear(a); acb_clear(I); acb_clear(K); acb_clear(s);
            if (ok)
                return 1;
        }
    }

    /* J and Y of real negative non-integer order from the order -nu > 0,
       J_nu = cos(pi nu) J_-nu + sin(pi nu) Y_-nu, Y_nu = -sin(pi nu) J_-nu
       + cos(pi nu) Y_-nu (for real order the combination cancels only near
       the zeros of the result); the contour of J_nu directly has the
       saddles of size Y_-nu, which cancel near the negative integers:
       J_nu(5 10^5), nu = -10^6 (1 + 2^-128) at 128 bits, 35 bits */
    if ((kind == KIND_J || kind == KIND_Y || kind == KIND_JY) && !scaled
        && arb_is_negative(acb_realref(nu)) && !acb_is_int(nu)
        && (acb_is_real(nu) || bessel_small_imag(nu)))
    {
        acb_t a, J, Y, c, s, t;
        slong wp = prec + 10;

        acb_init(a); acb_init(J); acb_init(Y); acb_init(c); acb_init(s); acb_init(t);
        acb_neg(a, nu);
        ok = _acb_hypgeom_bessel_integration_flags(J, Y, KIND_JY, a, z, 0, wp, flags);
        if (ok)
        {
            /* (the reduction of the exact argument: no loss near the
               integers) */
            acb_sin_cos_pi(s, c, a, wp);
            if (kind == KIND_J || kind == KIND_JY)
            {
                acb_mul(t, c, J, wp);
                acb_submul(t, s, Y, wp);
                acb_set_round(res, t, prec);
            }
            if (kind == KIND_Y || kind == KIND_JY)
            {
                acb_mul(t, s, J, wp);
                acb_addmul(t, c, Y, wp);
                acb_set_round((kind == KIND_Y) ? res : res2, t, prec);
            }
            ok = acb_is_finite(res) && (kind != KIND_JY || acb_is_finite(res2));
        }
        acb_clear(a); acb_clear(J); acb_clear(Y); acb_clear(c); acb_clear(s); acb_clear(t);
        if (ok)
            return 1;
    }

    return bessel_integration_contour(res, res2, kind, nu, z, scaled, prec, flags);
}

/* Bounds for sup |F|, sup |dF/dz|, sup |dF/dnu| over the input balls
   from the L1 norms along the contour: dF/dzeta has the integrand
   sinh(w) exp(phi), with |sinh w| <= (e^x + e^(-x)) / 2, and dF/dnu the
   integrand -w exp(phi). */
int
_acb_hypgeom_bessel_integration_bounds(mag_t M, mag_t Dz, mag_t Dnu,
    int kind, const acb_t nu, const acb_t z)
{
    sd_problem P;
    sd_work W;
    sd_contour C;
    acb_t alpha;
    arb_t t;
    mag_struct L[3], L2[3];
    mag_t pre;
    sd_end vm = sd_end_make(SD_MINUS, 0), vp0 = sd_end_make(SD_PLUS, 0), vp1 = sd_end_make(SD_PLUS, -1);
    int ok, rot, k;

    mag_inf(M);
    mag_inf(Dz);
    mag_inf(Dnu);

    if (!acb_is_finite(nu) || !acb_is_finite(z) || acb_contains_zero(z) || crosses_cut(z))
        return 0;

    acb_init(alpha);
    rot = bessel_rot(kind, z);
    bessel_alpha(alpha, z, rot);
    if (!_acb_hypgeom_sd_problem_init(&P, alpha, 1, nu, NULL, BOUND_DROP, BOUND_TAILTOL, 1.0))
    {
        acb_clear(alpha);
        return 0;
    }

    arb_init(t);
    mag_init(pre);
    for (k = 0; k < 3; k++)
    {
        mag_init(L + k);
        mag_init(L2 + k);
    }

    _acb_hypgeom_sd_work_init(&W, &P);

    /* the contours are planned heuristically; the bounds along them
       are rigorous */
    if (kind == KIND_K)
        ok = _acb_hypgeom_sd_plan(&C, &W, &P, vm, (rot == -1) ? vp1 : vp0, 1);
    else if (kind == KIND_Y)
        ok = _acb_hypgeom_sd_plan(&C, &W, &P, vm, vp0, 1);
    else
        ok = _acb_hypgeom_sd_plan(&C, &W, &P, vp1, vp0, 1);

    if (ok)
    {
        ok = _acb_hypgeom_sd_contour_bounds(L, &C, &P, alpha, 1, nu, NULL);
        _acb_hypgeom_sd_contour_clear(&C);
    }

    /* Y = (H1 - H2) / (2 i) */
    if (ok && kind == KIND_Y)
    {
        ok = _acb_hypgeom_sd_plan(&C, &W, &P, vm, vp1, 1);
        if (ok)
        {
            ok = _acb_hypgeom_sd_contour_bounds(L2, &C, &P, alpha, 1, nu, NULL);
            for (k = 0; k < 3; k++)
                mag_add(L + k, L + k, L2 + k);
            _acb_hypgeom_sd_contour_clear(&C);
        }
    }

    _acb_hypgeom_sd_work_clear(&W);

    if (ok)
    {
        /* the prefactors 1/2 or 1/(2 pi); for I and K, also
           |e^{-+ i pi nu/2}|, whose nu-derivative adds (pi/2) |F| */
        if (kind == KIND_K)
            mag_set_ui_2exp_si(pre, 1, -1);
        else
        {
            mag_const_pi_lower(pre);
            mag_mul_2exp_si(pre, pre, 1);
            mag_inv(pre, pre);
        }

        if (kind == KIND_I || kind == KIND_K)
        {
            mag_t f;
            mag_init(f);

            arb_const_pi(t, 64);
            arb_mul(t, t, acb_imagref(nu), 64);
            arb_mul_2exp_si(t, t, -1);
            if (((kind == KIND_I) ? rot : -rot) < 0)
                arb_neg(t, t);
            else if (rot == 0)
                arb_zero(t);
            arb_exp(t, t, 64);
            arb_get_mag(f, t);
            mag_mul(pre, pre, f);

            mag_const_pi(f);
            mag_mul_2exp_si(f, f, -1);
            mag_addmul(L + 2, L, f);
            mag_clear(f);
        }

        mag_mul(M, L, pre);
        mag_mul(Dz, L + 1, pre);
        mag_mul_2exp_si(Dz, Dz, -1);
        mag_mul(Dnu, L + 2, pre);
        ok = mag_is_finite(M) && mag_is_finite(Dz) && mag_is_finite(Dnu);
    }

    acb_clear(alpha);
    arb_clear(t);
    mag_clear(pre);
    for (k = 0; k < 3; k++)
    {
        mag_clear(L + k);
        mag_clear(L2 + k);
    }
    return ok;
}

static void
wrap(acb_t res, int kind, const acb_t nu, const acb_t z, slong prec)
{
    if (!_acb_hypgeom_bessel_integration(res, NULL, kind, nu, z, 0, prec))
        acb_indeterminate(res);
}

void acb_hypgeom_bessel_j_integration(acb_t res, const acb_t nu, const acb_t z, slong prec)
{ wrap(res, KIND_J, nu, z, prec); }

void acb_hypgeom_bessel_y_integration(acb_t res, const acb_t nu, const acb_t z, slong prec)
{ wrap(res, KIND_Y, nu, z, prec); }

void acb_hypgeom_bessel_h1_integration(acb_t res, const acb_t nu, const acb_t z, slong prec)
{ wrap(res, KIND_H1, nu, z, prec); }

void acb_hypgeom_bessel_h2_integration(acb_t res, const acb_t nu, const acb_t z, slong prec)
{ wrap(res, KIND_H2, nu, z, prec); }

void acb_hypgeom_bessel_i_integration(acb_t res, const acb_t nu, const acb_t z, slong prec)
{ wrap(res, KIND_I, nu, z, prec); }

void acb_hypgeom_bessel_k_integration(acb_t res, const acb_t nu, const acb_t z, slong prec)
{ wrap(res, KIND_K, nu, z, prec); }

void
acb_hypgeom_bessel_jy_integration(acb_t res1, acb_t res2, const acb_t nu, const acb_t z, slong prec)
{
    if (res1 == NULL)
        wrap(res2, KIND_Y, nu, z, prec);
    else if (!_acb_hypgeom_bessel_integration(res1, res2, KIND_JY, nu, z, 0, prec))
    {
        acb_indeterminate(res1);
        acb_indeterminate(res2);
    }
}

/* Jets in the order ********************************************************/

/*
    The Taylor coefficients of F(nu + e, z), e^0 ... e^(len-1), for exact
    nu and z, by the saddle-point series in series arithmetic
    (_acb_hypgeom_sd_series_jet) on the planned contours; 0 where a piece needs
    another method (the cubic kernel, the quadrature, a start).  The
    radius of the disk in nu for the error bounds follows the scale
    |d/dnu log F| ~ |w_s|, w_s = acosh(nu / (2 alpha)): r_e = 1 / max(1, |w_s|),
    at which the coefficients c_k ~ F (d/dnu log F)^k / k! lose about
    log2 k! bits against the Cauchy bound, and the linear term r_e in the
    bound of the series costs few terms.
*/

/* the jet along the planned contour for the problem P (with the work
   W): 1 on success, 0 on failure, -1 if no contour was found, -2 if a
   piece needs the quadrature where that is not allowed (K_32.25(64.5) at
   128 bits, len 4: six planned attempts, two thirds of the 3.5 ms of the
   jet, before the 0F1 series) */
static int
bessel_integral_jet_plan(acb_ptr res, bessel_ctx * B, sd_problem * P, sd_work * W,
    sd_end a, sd_end b, slong len, const mag_t re)
{
    sd_contour C;
    int ok;

    if (!_acb_hypgeom_sd_plan(&C, W, P, a, b, 1))
        return -1;
    ok = _acb_hypgeom_sd_series_jet(res, len, re, &C, P, B->alpha, B->nu, B->prec, B->quad);
    /* (a piece that needs the quadrature where it is not allowed: no
       retry helps, -2) */
    if (ok < 0)
    {
        _acb_hypgeom_sd_contour_clear(&C);
        return -2;
    }
    /* (near the limit of the Gaussian series, the linear term r_e in its
       bound can make it fail where the values succeed: a smaller disk,
       at the cost of log2(r_e / r) bits per order, which the precision
       allows for) */
    if (!ok)
    {
        mag_t r;
        mag_init(r);
        mag_mul_2exp_si(r, re, -4);
        ok = _acb_hypgeom_sd_series_jet(res, len, r, &C, P, B->alpha, B->nu, B->prec + 4 * len, B->quad);
        ok = FLINT_MAX(ok, 0);
        mag_clear(r);
    }
    _acb_hypgeom_sd_contour_clear(&C);
    return ok;
}

static int
bessel_integral_jet(acb_ptr res, bessel_ctx * B, sd_end a, sd_end b, slong len, const mag_t re)
{
    int ok;

    if (!bessel_ctx_prepare(B))
        return 0;
    ok = bessel_integral_jet_plan(res, B, &B->P, &B->W, a, b, len, re);
    if (ok > 0)
        return ok;
    if (ok == -2)
        return 0;

    /* (no contour: once more with the narrow pair threshold, then with
       frames, as for the values in bessel_integral) */
    {
        sd_problem P2;
        sd_work W2;
        double tol = B->prec * SD_LN2 + 12.0;
        int big;

        ok = 0;
        for (big = 0; big <= 1 && !ok; big++)
        {
            if (_acb_hypgeom_sd_problem_init_frames(&P2, B->alpha, 1, B->nu, NULL, tol, tol, QUAD_MAXDROP, big))
            {
                P2.pairw = 0.5;
                _acb_hypgeom_sd_work_init(&W2, &P2);
                ok = (bessel_integral_jet_plan(res, B, &P2, &W2, a, b, len, re) > 0);
                _acb_hypgeom_sd_work_clear(&W2);
            }
        }
        return ok;
    }
}

static void
bessel_jet_radius(mag_t re, const acb_t alpha, const acb_t nu, slong len)
{
    double xr, xi, ar, ai, L, r;
    cd x, w;

    ar = arf_get_d(arb_midref(acb_realref(alpha)), ARF_RND_NEAR);
    ai = arf_get_d(arb_midref(acb_imagref(alpha)), ARF_RND_NEAR);
    xr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    xi = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    x = cd_div(cd_make(xr, xi), cd_make(2.0 * ar, 2.0 * ai));
    /* w = log(x + sqrt(x^2 - 1)), |Re w| + |Im w| */
    {
        /* principal sqrt of x^2 - 1 */
        cd y = cd_sub(cd_mul(x, x), cd_make(1.0, 0.0));
        double ry = sqrt(cd_abs(y)), ty = 0.5 * atan2(y.im, y.re);
        w = cd_add(x, cd_make(ry * cos(ty), ry * sin(ty)));
    }
    L = fabs(log(cd_abs(w))) + fabs(cd_arg(w));
    if (!(L < 1e300) || L != L)
        L = 1.0;
    (void) len;
    r = 1.0 / fmax(L, 1.0);
    r = fmax(r, 1.0 / 64);
    mag_set_d(re, r);
}

int
_acb_hypgeom_bessel_integration_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec)
{
    return _acb_hypgeom_bessel_integration_jet_quad(res, kind, nu, z, len, prec, 0);
}

int
_acb_hypgeom_bessel_integration_jet_quad(acb_ptr res, int kind, const acb_t nu, const acb_t z,
    slong len, slong prec, int quad)
{
    bessel_ctx B;
    acb_ptr I1, I2, t, u;
    acb_t s;
    arb_t pi;
    mag_t re;
    sd_end vm = sd_end_make(SD_MINUS, 0), vp0 = sd_end_make(SD_PLUS, 0), vp1 = sd_end_make(SD_PLUS, -1);
    slong wp, k, jprec;
    int ok = 1, rot = 0, real;

    if (len <= 0)
        return 1;
    if (!acb_is_exact(nu) || !acb_is_exact(z) || !acb_is_finite(nu) || !acb_is_finite(z)
        || acb_is_zero(z))
        return 0;
    if (kind != KIND_J && kind != KIND_Y && kind != KIND_H1 && kind != KIND_H2
        && kind != KIND_I && kind != KIND_K)
        return 0;
    /* (on the branch cut: not here) */
    if (arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z)))
        return 0;

    /* (the planning tolerance and the precision with the bits for the
       Cauchy bounds of the coefficients; and a margin for the depth of
       the contour, whose tail bound on a short side of the polygon fell
       short of the tolerance by some 190 bits at 170000 bits: J_nu(x),
       nu = 3 2^18, x = 1.5 nu; 64 bits from 768 bits, less below, where
       they cost 10-20 percent and push |A| below the reach of the
       Gaussian series: at 128 bits, len 2-8, the jets of J 12 percent,
       of K 20 percent faster, at the same accuracy) */
    jprec = prec + 2 * len + 10 + FLINT_MIN(64, 16 + prec / 16) + prec / 256;
    wp = jprec + 20;

    if (kind == KIND_I || kind == KIND_K)
        rot = bessel_rot(kind, z);
    if (!bessel_ctx_init(&B, nu, z, rot, jprec))
        return 0;
    B.quad = quad;

    I1 = _acb_vec_init(len);
    I2 = _acb_vec_init(len);
    t = _acb_vec_init(len);
    u = _acb_vec_init(len);
    acb_init(s);
    arb_init(pi);
    mag_init(re);

    bessel_jet_radius(re, B.alpha, nu, len);
    arb_const_pi(pi, wp);

    if (kind == KIND_I || kind == KIND_K)
    {
        sd_end ea, eb;
        if (kind == KIND_K)
            ea = vm, eb = sd_end_make(SD_PLUS, (rot == -1) ? -1 : 0);
        else
            ea = vp1, eb = vp0;

        ok = bessel_integral_jet(t, &B, ea, eb, len, re);
        if (ok)
        {
            /* 1/2 or 1/(2 pi i), times e^(-+ i pi (nu + e) / 2) */
            if (kind == KIND_I)
            {
                _acb_vec_scalar_div_arb(t, t, len, pi, wp);
                for (k = 0; k < len; k++)
                    acb_div_onei(t + k, t + k);
            }
            _acb_vec_scalar_mul_2exp_si(t, t, len, -1);

            acb_mul_2exp_si(s, nu, -1);
            if ((kind == KIND_I) == (rot == 1))
                acb_neg(s, s);
            acb_exp_pi_i(u, s, wp + bessel_order_bits(nu));
            /* u_k = u_0 (+- i pi / 2)^k / k! */
            acb_set_arb(s, pi);
            acb_mul_onei(s, s);
            acb_mul_2exp_si(s, s, -1);
            if ((kind == KIND_I) == (rot == 1))
                acb_neg(s, s);
            for (k = 1; k < len; k++)
            {
                acb_mul(u + k, u + k - 1, s, wp);
                acb_div_ui(u + k, u + k, k, wp);
            }
            _acb_poly_mullow(res, t, len, u, len, len, wp);
        }
    }
    else
    {
        int need1, need2, direct_j, want_j = (kind == KIND_J), want_y = (kind == KIND_Y);

        real = acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z));
        {
            int ge;
            if (real)
                ge = arf_cmpabs(arb_midref(acb_realref(z)), arb_midref(acb_realref(nu))) >= 0;
            else
                ge = 2.0 * bessel_abs_d(B.alpha) >= bessel_abs_d(nu);
            direct_j = want_j && !(real && ge);
        }
        need2 = !real && (kind == KIND_H2 || want_y);
        need1 = (kind == KIND_H1 || want_y || (want_j && !direct_j) || (real && kind == KIND_H2));

        if (need1)
            ok = bessel_integral_jet(I1, &B, vm, vp0, len, re);
        if (ok && need2)
            ok = bessel_integral_jet(I2, &B, vm, vp1, len, re);
        if (ok && real)
            for (k = 0; k < len; k++)
                acb_conj(I2 + k, I1 + k);
        if (ok && direct_j)
            ok = bessel_integral_jet(t, &B, vp1, vp0, len, re);

        if (ok)
        {
            for (k = 0; k < len; k++)
            {
                if (kind == KIND_H1)
                {
                    acb_div_onei(res + k, I1 + k);
                    acb_div_arb(res + k, res + k, pi, wp);
                }
                else if (kind == KIND_H2)
                {
                    acb_mul_onei(res + k, I2 + k);
                    acb_div_arb(res + k, res + k, pi, wp);
                }
                else if (want_j)
                {
                    /* (int_1 - int_2) / (2 pi i) */
                    if (!direct_j)
                        acb_sub(t + k, I1 + k, I2 + k, wp);
                    acb_div_onei(res + k, t + k);
                    acb_div_arb(res + k, res + k, pi, wp);
                    acb_mul_2exp_si(res + k, res + k, -1);
                }
                else
                {
                    /* -(int_1 + int_2) / (2 pi) */
                    acb_add(res + k, I1 + k, I2 + k, wp);
                    acb_div_arb(res + k, res + k, pi, wp);
                    acb_mul_2exp_si(res + k, res + k, -1);
                    acb_neg(res + k, res + k);
                }
            }
        }
    }

    if (ok)
    {
        /* (real for real nu and z > 0, except H1 and H2) */
        int is_real = acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z))
            && kind != KIND_H1 && kind != KIND_H2;

        for (k = 0; k < len; k++)
        {
            acb_set_round(res + k, res + k, prec);
            if (is_real)
                arb_zero(acb_imagref(res + k));
        }
        ok = _acb_vec_is_finite(res, len);
    }

    bessel_ctx_clear(&B);
    _acb_vec_clear(I1, len);
    _acb_vec_clear(I2, len);
    _acb_vec_clear(t, len);
    _acb_vec_clear(u, len);
    acb_clear(s);
    arb_clear(pi);
    mag_clear(re);
    return ok;
}

/* The envelope ***************************************************************/

/*
    log2 E for F = J, Y, H1, H2, I, K: E is the sum of the L1 norms of the
    integrands along the planned contours of the integrals that make up
    F, times the moduli of the factors (estimates from the plan; for large
    parameters the plan keeps them relative to an exact reference value
    of the phase, which is added here in ball arithmetic, so that log2 E
    is accurate to O(1) also when it is huge).  Along a thimble the L1
    norm is the modulus of the integral, so E = sum |c_k T_k| for the
    decomposition into thimbles that the plan follows, and kappa =
    log2(E / |F|) >= 0 (up to the accuracy of the estimates) measures the
    cancellation: O(1) off the anti-Stokes set, and near a zero of F the
    log of the relative condition number there.  Returns 0 if a contour
    cannot be planned.
*/

/* log E of one integral (natural log) */
static int
bessel_integral_log_l1(arb_t logL, bessel_ctx * B, sd_end a, sd_end b)
{
    sd_contour C;
    int ok;

    if (!bessel_ctx_prepare(B) || !_acb_hypgeom_sd_plan(&C, &B->W, &B->P, a, b, 1))
        return 0;
    ok = C.logL[0] > -1e300 && C.logL[0] < 1e300;
    arb_set_d(logL, C.logL[0]);
    if (C.big)
        arb_add(logL, logL, acb_realref(&C.cref), ARF_PREC_EXACT);
    _acb_hypgeom_sd_contour_clear(&C);
    return ok;
}

/* log(e^a + e^b) */
static void
bessel_logaddexp(arb_t res, const arb_t a, const arb_t b)
{
    arb_t d;
    slong lp = 64 + FLINT_MAX(0, FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(a)), arf_abs_bound_lt_2exp_si(arb_midref(b))));
    arb_init(d);
    arb_sub(d, a, b, lp);
    if (arf_sgn(arb_midref(d)) >= 0)
    {
        arb_neg(d, d);
        arb_exp(d, d, 64);
        arb_log1p(d, d, 64);
        arb_add(res, a, d, lp);
    }
    else
    {
        arb_exp(d, d, 64);
        arb_log1p(d, d, 64);
        arb_add(res, b, d, lp);
    }
    arb_clear(d);
}

int
_acb_hypgeom_bessel_log2_envelope(arb_t res, int kind, const acb_t nu, const acb_t z)
{
    bessel_ctx B;
    sd_end vm = sd_end_make(SD_MINUS, 0), vp0 = sd_end_make(SD_PLUS, 0), vp1 = sd_end_make(SD_PLUS, -1);
    arb_t L1, L2, f;
    int ok = 1, rot = 0;
    slong lp;
    acb_t m, mz;

    if (!acb_is_finite(nu) || !acb_is_finite(z) || acb_contains_zero(z))
        return 0;
    if (kind != KIND_J && kind != KIND_Y && kind != KIND_H1 && kind != KIND_H2
        && kind != KIND_I && kind != KIND_K)
        return 0;

    acb_init(m);
    acb_init(mz);
    arb_init(L1); arb_init(L2); arb_init(f);
    acb_get_mid(m, nu);
    acb_get_mid(mz, z);

    if (kind == KIND_I || kind == KIND_K)
        rot = bessel_rot(kind, mz);
    bessel_ctx_init(&B, m, mz, rot, 64);

    if (kind == KIND_I || kind == KIND_K)
    {
        sd_end ea, eb;
        if (kind == KIND_K)
            ea = vm, eb = sd_end_make(SD_PLUS, (rot == -1) ? -1 : 0);
        else
            ea = vp1, eb = vp0;
        ok = bessel_integral_log_l1(L1, &B, ea, eb);
        /* 1/2 or 1/(2 pi), times |e^(-+ i pi nu / 2)| = e^(+- pi Im(nu) / 2) */
        lp = 64 + FLINT_MAX(0, arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(m))));
        arb_const_pi(f, lp);
        arb_mul(f, f, acb_imagref(m), lp);
        arb_mul_2exp_si(f, f, -1);
        if ((kind == KIND_I) != (rot == 1))
            arb_neg(f, f);
        arb_add(L1, L1, f, ARF_PREC_EXACT);
        arb_set_d(f, (kind == KIND_I) ? log(2.0 * SD_PI) : log(2.0));
        arb_sub(L1, L1, f, ARF_PREC_EXACT);
    }
    else
    {
        int real = acb_is_real(m) && acb_is_real(mz) && arb_is_positive(acb_realref(mz));
        int want_j = (kind == KIND_J), want_y = (kind == KIND_Y), direct_j, ge;

        if (real)
            ge = arf_cmpabs(arb_midref(acb_realref(mz)), arb_midref(acb_realref(m))) >= 0;
        else
            ge = 2.0 * bessel_abs_d(B.alpha) >= bessel_abs_d(m);
        direct_j = want_j && !((real || want_y) && ge);

        if (direct_j)
        {
            ok = bessel_integral_log_l1(L1, &B, vp1, vp0);
            arb_set_d(f, log(2.0 * SD_PI));
        }
        else if (kind == KIND_H1 || kind == KIND_H2)
        {
            ok = bessel_integral_log_l1(L1, &B, vm, (kind == KIND_H1 || real) ? vp0 : vp1);
            arb_set_d(f, log(SD_PI));
        }
        else
        {
            /* (I1 -+ I2) / (2 pi (i)) */
            ok = bessel_integral_log_l1(L1, &B, vm, vp0);
            if (ok && real)
                arb_set(L2, L1);
            else if (ok)
                ok = bessel_integral_log_l1(L2, &B, vm, vp1);
            if (ok)
                bessel_logaddexp(L1, L1, L2);
            arb_set_d(f, log(2.0 * SD_PI));
        }
        arb_sub(L1, L1, f, ARF_PREC_EXACT);
    }

    if (ok)
    {
        lp = 64 + FLINT_MAX(0, arf_abs_bound_lt_2exp_si(arb_midref(L1)));
        arb_const_log2(f, lp);
        arb_div(res, L1, f, lp);
        ok = arb_is_finite(res);
    }

    bessel_ctx_clear(&B);
    acb_clear(m);
    acb_clear(mz);
    arb_clear(L1); arb_clear(L2); arb_clear(f);
    return ok;
}

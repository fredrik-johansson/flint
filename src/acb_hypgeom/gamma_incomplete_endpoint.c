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
    The incomplete gamma functions from the expansion at the end point z
    (Watson's lemma), for a start far from the saddle point s - 1 in
    units of its width |s|^(1/2): |z - s| >> (prec |s|)^(1/2), with |z|
    not far beyond |s| (where the 2F0 expansion converges slowly, or not
    at all) nor small.

    With sigma = s - 1 and y = z + x,

        int_z^z1 y^sigma e^(-y) dy = e^(-z) z^sigma int_0^(x1) e^(-mu x) g(x) dx,

    mu = 1 - sigma/z, g(x) = exp(sigma (log(1 + x/z) - x/z)) = sum d_n x^n,
    (n + 1) d_(n+1) = -(n/z) d_n - (sigma/z^2) d_(n-1), d_0 = 1, d_1 = 0.
    The segment x = xi w, 0 <= xi <= rho, runs in the direction w of
    steepest descent at z (w ~ conj(mu)/|mu|, Re(mu w) = kappa > 0).  With
    the complete moments int_0^inf x^n e^(-mu x) dx = n!/mu^(n+1),

        int_0^(x1) e^(-mu x) g(x) dx = (1/mu) sum_(n<N) e_n + eps,

    e_n = d_n n!/mu^n, e_(n+1) = -n (e_n/(z - sigma) + sigma e_(n-1)/(z - sigma)^2),
    where by the Cauchy bound |d_n| <= M r^(-n) on |x| = r = t |z| (t <= 1/2,
    log M <= |sigma| t^2 / (2 (1 - t)) from |log(1+u) - u| <= |u|^2 / (2 (1 - |u|)))
    and rho = r/2:

        |eps| <= 2 M N! / (r^N kappa^(N+1))                        (the remainder of g on [0, rho])
               + e^(-kappa rho)/kappa sum_(n<N) |d_n| rho^n / (1 - n/(kappa rho))
                                                                   (the moments beyond rho).

    The rest of the contour, from z1 = z + rho w, is Gamma(s, z1) (or
    Gamma(s) - gamma(s, z1) when the descent from z1 runs into the
    valley at 0), of the size of the integrand at z1, which is smaller
    than at z by e^(-kappa rho) M: it is bounded rigorously along a
    planned contour (_acb_hypgeom_gamma_incomplete_integration_bounds).

    With |q| = |sigma| / |z - sigma|^2, the terms decrease roughly like
    (n |q|)^(n/2): for |s| ~ |z| ~ 2^300, a few terms at 1024 bits, where
    the 2F0 expansion takes thousands and the quadrature tens of ms.
*/

#include <math.h>
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* z1 = z + x1 with the midpoints added exactly (as the segment [z, z1]
   is bounded from x1); returns 0 if that would need more than prec bits
   (the exponents of z and x1 far apart, which the exact sum would make
   enormous) */
static int
acb_add_exact_bounded(acb_t z1, const acb_t z, const acb_t x1, slong prec)
{
    int inexact;
    inexact = arf_add(arb_midref(acb_realref(z1)), arb_midref(acb_realref(z)),
        arb_midref(acb_realref(x1)), prec, ARF_RND_DOWN);
    inexact |= arf_add(arb_midref(acb_imagref(z1)), arb_midref(acb_imagref(z)),
        arb_midref(acb_imagref(x1)), prec, ARF_RND_DOWN);
    mag_add(arb_radref(acb_realref(z1)), arb_radref(acb_realref(z)), arb_radref(acb_realref(x1)));
    mag_add(arb_radref(acb_imagref(z1)), arb_radref(acb_imagref(z)), arb_radref(acb_imagref(x1)));
    return !inexact;
}

/* max(0, e) with |x| < 2^e (WORD_MAX / 4 if not finite or huge); also
   bessel_j.c */
slong
_acb_hypgeom_abs_exp(const acb_t x)
{
    mag_t m;
    slong e;

    mag_init(m);
    acb_get_mag(m, x);
    if (mag_cmp_2exp_si(m, 0) <= 0)
        e = 0;
    else if (mag_is_inf(m) || mag_cmp_2exp_si(m, WORD_MAX / 8) >= 0)
        e = WORD_MAX / 4;
    else
        e = MAG_EXP(m);
    mag_clear(m);
    return e;
}

/* for N terms: t, log M, log E1 (relative to the leading term) and
   X = kappa rho, with kappa ~ |mu| (in doubles) */
static int
endpoint_terms_eval(double * t, double * logM, double * logE1, double * X,
    slong N, double S, double lam)
{
    *t = (S > 0.0) ? sqrt((double) N / S) : 0.5;
    *t = fmin(*t, 0.5);
    *logM = S * (*t) * (*t) / (2.0 * (1.0 - *t));
    *logE1 = 0.6931471805599453 + *logM + lgamma(N + 1.0) - N * log((*t) * lam);
    *X = 0.5 * (*t) * lam;
    return isfinite(*logE1);
}

/* The number of terms N and the radius factor t for the given data (in
   doubles), or 0 if the expansion does not apply */
slong
_acb_hypgeom_gamma_endpoint_terms(double * tt, double sr, double si,
    double zr, double zi, slong prec)
{
    double sgr = sr - 1.0, sgi = si, S, az, ur, ui, lam, target, t, logM, logE1, X;
    slong N, Nmax;

    az = hypot(zr, zi);
    S = hypot(sgr, sgi);
    ur = zr - sgr;
    ui = zi - sgi;
    lam = hypot(ur, ui);   /* |z - sigma| = |z| |mu| */

    if (!(az > 0.0) || !(lam > 0.0) || !isfinite(az) || !isfinite(S) || az > 1e300 || S > 1e300)
        return 0;

    target = (prec + 12) * 0.6931471805599453;
    Nmax = 4 * prec + 100;

    /* the least N with E1 small enough, by doubling and bisection (log E1
       decreases in N up to N ~ lam^2 / (e S)); then the conditions on
       the moments beyond rho */
    {
        slong lo = 0, hi = 1, mid;
        double prev = INFINITY;

        while (1)
        {
            if (hi > Nmax || !endpoint_terms_eval(&t, &logM, &logE1, &X, hi, S, lam))
                return 0;
            if (logE1 <= -target)
                break;
            if (logE1 >= prev && hi > 8)
                return 0;
            prev = logE1;
            lo = hi;
            hi = 2 * hi;
        }
        while (hi - lo > 1)
        {
            mid = lo + (hi - lo) / 2;
            endpoint_terms_eval(&t, &logM, &logE1, &X, mid, S, lam);
            if (logE1 <= -target)
                hi = mid;
            else
                lo = mid;
        }
        /* (a few more terms if needed for the moments beyond rho: X
           grows like N^(1/2) and log M like N / 2) */
        for (N = hi; N <= FLINT_MIN(Nmax, 4 * hi + 16); N += FLINT_MAX(1, N / 16))
        {
            endpoint_terms_eval(&t, &logM, &logE1, &X, N, S, lam);
            if (logE1 <= -target && X > 2.0 * N + 2.0 && X - logM - 1.4 >= target)
            {
                *tt = t;
                return N;
            }
        }
    }

    return 0;
}

/* The recurrence e_(n+2) = -(n + 1) (e_(n+1) / u + sigma e_n / u^2),
   u = z - sigma, for binary splitting (bb_taylor.c) with exact data:
   |u|^4 e_(n+2) = -(n + 1) (conj(u) |u|^2 e_(n+1) + conj(u)^2 sigma e_n). */
typedef struct
{
    acb_t P0, P1;
    arb_t Q;
}
endpoint_rec;

static void
endpoint_leaf(acb_ptr c, arb_t den, slong n, const void * param)
{
    const endpoint_rec * E = param;

    acb_mul_si(c, E->P0, -(n + 1), ARF_PREC_EXACT);
    acb_mul_si(c + 1, E->P1, -(n + 1), ARF_PREC_EXACT);
    arb_set(den, E->Q);
}

/* sum_(n<N) e_n by binary splitting; returns 0 if the data are not
   short enough */
static int
endpoint_sum_bs(acb_t S, const acb_t u, const acb_t sig, slong N, slong prec)
{
    endpoint_rec E;
    _acb_hypgeom_bbt_rec R;
    acb_t t, S1;
    acb_struct X[2];

    if (!acb_is_exact(u) || !acb_is_exact(sig)
        || acb_bits(u) > prec / 32 || acb_bits(sig) > prec / 32)
        return 0;

    acb_init(E.P0); acb_init(E.P1); arb_init(E.Q);
    acb_init(t); acb_init(S1);
    acb_init(X); acb_init(X + 1);

    /* P0 = conj(u) |u|^2, P1 = conj(u)^2 sigma, Q = |u|^4 */
    acb_conj(t, u);
    acb_mul(E.P0, u, t, ARF_PREC_EXACT);         /* |u|^2 (real) */
    arb_mul(E.Q, acb_realref(E.P0), acb_realref(E.P0), ARF_PREC_EXACT);
    acb_mul(E.P0, E.P0, t, ARF_PREC_EXACT);
    acb_mul(E.P1, t, t, ARF_PREC_EXACT);
    acb_mul(E.P1, E.P1, sig, ARF_PREC_EXACT);

    R.d = 2;
    R.leaf = endpoint_leaf;
    R.param = &E;

    /* X = (e_1, e_0) = (0, 1) */
    acb_zero(X);
    acb_one(X + 1);
    _acb_hypgeom_bbt_sum(X, S, S1, &R, N, prec);

    acb_clear(E.P0); acb_clear(E.P1); arb_clear(E.Q);
    acb_clear(t); acb_clear(S1);
    acb_clear(X); acb_clear(X + 1);
    return acb_is_finite(S);
}

int
_acb_hypgeom_gamma_incomplete_endpoint(acb_t res, const acb_t s, const acb_t z,
    int upper, slong prec)
{
    return _acb_hypgeom_gamma_incomplete_endpoint_ctx(res, s, z, upper, prec, NULL);
}

int
_acb_hypgeom_gamma_incomplete_endpoint_ctx(acb_t res, const acb_t s, const acb_t z,
    int upper, slong prec, acb_hypgeom_gamma_ctx_struct * ctx)
{
    double sr, si, zr, zi, t, mr, mi, am;
    acb_t sig, u, q1, q2, mu, w, x1, z1, e0, e1, e2, S, P, lz;
    arb_t kap, rho, X, c;
    mag_t r, M, err, tmp, tmp2, absmu, zlow, sbig, Mup, Mlo, Ds, dn;
    slong N, n, wp, wpe;
    int ok = 0, caseA;

    if (!acb_is_exact(s) || !acb_is_exact(z) || acb_contains_zero(z)
        || !acb_is_finite(s) || !acb_is_finite(z))
        return 0;

    /* (on the cut, the principal branch is the limit from above, which
       the segment would have to follow) */
    if (arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z)))
        return 0;

    sr = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
    si = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);

    N = _acb_hypgeom_gamma_endpoint_terms(&t, sr, si, zr, zi, prec);
    if (N == 0)
        return 0;

    wp = prec + 30 + FLINT_BIT_COUNT(N);

    acb_init(sig); acb_init(u); acb_init(q1); acb_init(q2); acb_init(mu);
    acb_init(w); acb_init(x1); acb_init(z1); acb_init(e0); acb_init(e1);
    acb_init(e2); acb_init(S); acb_init(P); acb_init(lz);
    arb_init(kap); arb_init(rho); arb_init(X); arb_init(c);
    mag_init(r); mag_init(M); mag_init(err); mag_init(tmp); mag_init(tmp2);
    mag_init(absmu); mag_init(zlow); mag_init(sbig); mag_init(Mup);
    mag_init(Mlo); mag_init(Ds); mag_init(dn);

    acb_sub_ui(sig, s, 1, wp);
    acb_sub(u, z, sig, wp);        /* z - sigma = z mu */
    acb_inv(q1, u, wp);
    acb_mul(q2, q1, q1, wp);
    acb_mul(q2, q2, sig, wp);      /* sigma / (z - sigma)^2 */
    acb_div(mu, u, z, wp);

    /* the direction w ~ conj(mu)/|mu|, exact, |w| <= 1 */
    mr = arf_get_d(arb_midref(acb_realref(mu)), ARF_RND_NEAR);
    mi = arf_get_d(arb_midref(acb_imagref(mu)), ARF_RND_NEAR);
    am = hypot(mr, mi);
    if (!(am > 0.0) || !isfinite(am))
        goto cleanup;
    acb_set_d_d(w, (mr / am) * (1.0 - 1e-9), (-mi / am) * (1.0 - 1e-9));

    /* kappa = Re(mu w) > 0 (a lower bound) */
    acb_mul(e0, mu, w, wp);
    arb_set(kap, acb_realref(e0));
    if (!arb_is_positive(kap))
        goto cleanup;
    arb_get_lbound_arf(arb_midref(kap), kap, MAG_BITS);
    mag_zero(arb_radref(kap));

    /* r = t |z| (with a lower bound for |z|, so that r / |z| <= t), and
       rho = r / 2, exact */
    acb_get_mag_lower(zlow, z);
    mag_set_d_lower(tmp, t);
    mag_mul_lower(r, zlow, tmp);
    arf_set_mag(arb_midref(rho), r);
    arb_mul_2exp_si(rho, rho, -1);
    mag_zero(arb_radref(rho));
    if (!arb_is_positive(rho))
        goto cleanup;

    /* x1 = rho w, z1 = z + x1 exactly */
    acb_mul_arb(x1, w, rho, ARF_PREC_EXACT);
    if (!acb_add_exact_bounded(z1, z, x1, 4 * wp + 256))
        goto cleanup;

    /* the segment [z, z1] must not meet the cut (-inf, 0] */
    {
        const arb_struct * y0 = acb_imagref(z);
        const arb_struct * y1 = acb_imagref(z1);

        if (!((arb_is_positive(y0) && arb_is_positive(y1))
            || (arb_is_negative(y0) && arb_is_negative(y1))
            || (arb_is_positive(acb_realref(z)) && arb_is_positive(acb_realref(z1)))))
        {
            /* the crossing of the real line: Re(z - Im z / Im x1 * x1) > 0 */
            if (arb_is_zero(acb_imagref(x1)))
            {
                if (!(arb_is_nonzero(y0) || arb_is_positive(acb_realref(z))))
                    goto cleanup;
            }
            else
            {
                arb_div(c, y0, acb_imagref(x1), wp);
                arb_mul(c, c, acb_realref(x1), wp);
                arb_sub(c, acb_realref(z), c, wp);
                if (!arb_is_positive(c))
                    goto cleanup;
            }
        }
    }

    /* the sum: e_0 = 1, e_1 = 0, e_(n+1) = -n (q1 e_n + q2 e_(n-1));
       also sum |e_n| (kappa rho)^n / n! ... for the moments beyond rho,
       with |d_n| rho^n = |e_n| (|mu| rho)^n / n! */
    acb_get_mag(absmu, mu);
    arb_mul(X, kap, rho, wp);       /* kappa rho */

    /* M, with log M <= |sigma| t^2 / (2 (1 - t)) */
    acb_get_mag(sbig, sig);
    mag_set_d(tmp, t * t / (2.0 * (1.0 - t)) * (1.0 + 1e-12));
    mag_mul(tmp, tmp, sbig);
    mag_exp(M, tmp);

    /* For short exact data and many terms, by binary splitting; the sum
       for the moments beyond rho then from the Cauchy bound
       |d_n| rho^n <= M 2^(-n): at most 2 M / (1 - N / (kappa rho)) */
    if (N >= 64 && endpoint_sum_bs(S, u, sig, N, wp))
    {
        arb_set_si(c, N);
        arb_div(c, c, X, MAG_BITS);
        arb_sub_ui(c, c, 1, MAG_BITS);
        arb_neg(c, c);
        arb_get_mag_lower(tmp, c);
        if (mag_is_zero(tmp))
            goto cleanup;
        mag_div(err, M, tmp);
        mag_mul_2exp_si(err, err, 1);
    }
    else
    {
        mag_t mr_rho, pw, fac;
        arb_t one;

        mag_init(mr_rho); mag_init(pw); mag_init(fac);
        arb_init(one);

        /* (|mu| rho)^n / n! / (1 - n / (kappa rho)), summed over n < N */
        arf_get_mag(mr_rho, arb_midref(rho));
        mag_mul(mr_rho, mr_rho, absmu);
        mag_one(pw);

        /* e0 = e_(n-2), e1 = e_(n-1), e2 = e_n */
        acb_zero(e0);
        acb_one(e1);
        acb_one(S);
        mag_one(err);   /* the term n = 0 */

        for (n = 1; n < N; n++)
        {
            /* (|mu| rho)^n / n! */
            mag_mul(pw, pw, mr_rho);
            mag_div_ui(pw, pw, n);

            /* e_n = -(n-1) (q1 e_(n-1) + q2 e_(n-2)) (e_1 = 0) */
            acb_mul(e2, q1, e1, wp);
            acb_addmul(e2, q2, e0, wp);
            acb_mul_si(e2, e2, -(n - 1), wp);
            acb_add(S, S, e2, wp);

            /* |e_n| (|mu| rho)^n / n! / (1 - n / (kappa rho)) */
            acb_get_mag(tmp, e2);
            mag_mul(tmp, tmp, pw);
            arb_set_si(c, n);
            arb_div(c, c, X, MAG_BITS);
            arb_sub_ui(c, c, 1, MAG_BITS);
            arb_neg(c, c);
            arb_get_mag_lower(fac, c);
            if (mag_is_zero(fac))
            {
                mag_clear(mr_rho); mag_clear(pw); mag_clear(fac); arb_clear(one);
                goto cleanup;
            }
            mag_div(tmp, tmp, fac);
            mag_add(err, err, tmp);

            acb_swap(e0, e1);
            acb_swap(e1, e2);
        }

        mag_clear(mr_rho); mag_clear(pw); mag_clear(fac);
        arb_clear(one);
    }

    /* E2 |mu| = |mu| e^(-kappa rho) / kappa * (the sum above) */
    arb_neg(c, X);
    arb_exp(c, c, MAG_BITS);
    arb_get_mag(tmp, c);
    mag_mul(err, err, tmp);
    arb_get_mag_lower(tmp, kap);
    mag_div(err, err, tmp);
    mag_mul(err, err, absmu);

    /* E1 |mu| = 2 M N! |mu| / (r^N kappa^(N+1)) */
    mag_fac_ui(tmp, N);
    mag_mul(tmp, tmp, M);
    mag_mul_2exp_si(tmp, tmp, 1);
    mag_mul(tmp, tmp, absmu);
    arb_get_mag_lower(tmp2, kap);
    mag_mul_lower(dn, tmp2, r);
    mag_pow_ui_lower(dn, dn, N);
    mag_div(tmp, tmp, dn);
    mag_div(tmp, tmp, tmp2);
    mag_add(err, err, tmp);

    acb_add_error_mag(S, err);

    /* the piece W = e^(s log z - z) / (z - sigma) * S */
    wpe = wp + FLINT_MIN(_acb_hypgeom_abs_exp(z) + FLINT_BIT_COUNT(_acb_hypgeom_abs_exp(z)) + _acb_hypgeom_abs_exp(s) + 8, 10 * prec + 1000);
    acb_log(lz, z, wpe);
    acb_mul(P, s, lz, wpe);
    acb_sub(P, P, z, wpe);
    acb_exp(P, P, wp + FLINT_MIN(_acb_hypgeom_abs_exp(P), 10 * prec + 1000));
    acb_mul(P, P, q1, wp);
    acb_mul(S, S, P, wp);

    /* the rest of the contour from z1: the smaller of the bounds for
       Gamma(s, z1) and gamma(s, z1) */
    acb_get_mag_lower(tmp, S);
    mag_mul_2exp_si(tmp, tmp, -(prec + 4));

    if (!_acb_hypgeom_gamma_incomplete_integration_bounds(Mup, Ds, s, z1, 1))
        mag_inf(Mup);
    caseA = (mag_cmp(Mup, tmp) <= 0);
    if (!caseA)
    {
        if (!_acb_hypgeom_gamma_incomplete_integration_bounds(Mlo, Ds, s, z1, 0)
            || mag_cmp(Mlo, tmp) > 0)
            goto cleanup;
    }

    /* Gamma(s, z) = W + Gamma(s, z1) (A) or W + Gamma(s) - gamma(s, z1) (B);
       gamma(s, z) = Gamma(s) - Gamma(s, z) */
    if (caseA == upper)
    {
        acb_set(res, S);
        if (!upper)
            acb_neg(res, res);
    }
    else
    {
        acb_t g;
        slong e = _acb_hypgeom_abs_exp(s);

        acb_init(g);
        _acb_hypgeom_gamma_of_s(g, s, wp + ((e >= 44) ? FLINT_MIN(e, 4000) : 0), ctx);
        if (upper)
            acb_add(res, S, g, wp);
        else
            acb_sub(res, g, S, wp);
        acb_clear(g);
    }
    acb_add_error_mag(res, caseA ? Mup : Mlo);
    ok = acb_is_finite(res);

cleanup:
    acb_clear(sig); acb_clear(u); acb_clear(q1); acb_clear(q2); acb_clear(mu);
    acb_clear(w); acb_clear(x1); acb_clear(z1); acb_clear(e0); acb_clear(e1);
    acb_clear(e2); acb_clear(S); acb_clear(P); acb_clear(lz);
    arb_clear(kap); arb_clear(rho); arb_clear(X); arb_clear(c);
    mag_clear(r); mag_clear(M); mag_clear(err); mag_clear(tmp); mag_clear(tmp2);
    mag_clear(absmu); mag_clear(zlow); mag_clear(sbig); mag_clear(Mup);
    mag_clear(Mlo); mag_clear(Ds); mag_clear(dn);

    return ok;
}

/* the recurrence of the jets times u^2 = (u_0 - e)^2: u^2 e_(n+2) =
   -(n+1) (u e_(n+1) + sigma e_n), sigma = sigma_0 + e (exact, short data) */
typedef struct
{
    slong m;
    acb_t u0;
    acb_t sig0;
    acb_t u02;      /* u_0^2 */
}
epj_param;

static void
epj_leaf(acb_ptr c, acb_ptr den, slong n, const void * param)
{
    const epj_param * P = param;
    slong m = P->m;

    _acb_vec_zero(c, 2 * m);
    _acb_vec_zero(den, m);
    acb_mul_si(c, P->u0, -(n + 1), ARF_PREC_EXACT);
    acb_mul_si(c + m, P->sig0, -(n + 1), ARF_PREC_EXACT);
    acb_set(den, P->u02);
    if (m > 1)
    {
        acb_set_si(c + 1, n + 1);
        acb_set_si(c + m + 1, -(n + 1));
        acb_mul_si(den + 1, P->u0, -2, ARF_PREC_EXACT);
    }
    if (m > 2)
        acb_one(den + 2);
}

/*
    The jet of Gamma(s + e, z) in e (length len) by the same expansion, for
    exact s, z: with sigma = s - 1 + e and u = z - sigma = u_0 - e, the
    recurrence e_(n+1) = -n (e_n / u + sigma e_(n-1) / u^2) runs over
    C[e] / e^len, and the piece is e^((s + e) log z - z) S / u.  The
    segment (its direction w, rho, z1) is that of s; the bounds hold for
    e in the disk |e| <= re: kappa >= kappa_0 - re / |z|, |mu| <= |mu_0| +
    re / |z|, |sigma| <= |sigma_0| + re in M, the moments beyond rho by
    the Cauchy bound (2 M / (1 - N / (kappa rho))), and the rest of the
    contour from z1 by the integration bounds with s +- re.  A bound D on
    the disk bounds the error of the k-th coefficient by D / re^k.  The
    radius: re = min(1/8, 1 / (2 |log z|), |u_0| / 4).
*/
/* binary splitting of the jet sums from this precision (short s and z) */
#define EPJ_BS_PREC 2000

int
_acb_hypgeom_gamma_incomplete_endpoint_jet(acb_ptr res, const acb_t s, const acb_t z,
    slong len, slong prec)
{
    double sr, si, zr, zi, t, mr, mi, am, red, lzd;
    acb_t sig, u, mu, w, x1, z1, e0, lz, sb, P0, g;
    acb_ptr Q1, Q2, SG, E0, E1, E2, S, T, P;
    arb_t kap, rho, X, c;
    mag_t r, M, err, tmp, tmp2, absmu, zlow, sbig, Mup, Mlo, Ds, dn, re, D;
    slong N, n, wp, wpe, k;
    int ok = 0, caseA;

    if (len < 1 || !acb_is_exact(s) || !acb_is_exact(z) || acb_contains_zero(z)
        || !acb_is_finite(s) || !acb_is_finite(z))
        return 0;
    if (arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z)))
        return 0;

    sr = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
    si = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);

    /* (the coefficients lose about log2(k! / re^k) bits against the
       scale of the bound: a few more terms) */
    N = _acb_hypgeom_gamma_endpoint_terms(&t, sr, si, zr, zi, prec + 3 * len + 10);
    if (N == 0)
        return 0;

    wp = prec + 3 * len + 30 + FLINT_BIT_COUNT(N);

    acb_init(sig); acb_init(u); acb_init(mu); acb_init(w); acb_init(x1); acb_init(z1);
    acb_init(e0); acb_init(lz); acb_init(sb); acb_init(P0); acb_init(g);
    Q1 = _acb_vec_init(len); Q2 = _acb_vec_init(len); SG = _acb_vec_init(len);
    E0 = _acb_vec_init(len); E1 = _acb_vec_init(len); E2 = _acb_vec_init(len);
    S = _acb_vec_init(len); T = _acb_vec_init(len); P = _acb_vec_init(len);
    arb_init(kap); arb_init(rho); arb_init(X); arb_init(c);
    mag_init(r); mag_init(M); mag_init(err); mag_init(tmp); mag_init(tmp2);
    mag_init(absmu); mag_init(zlow); mag_init(sbig); mag_init(Mup);
    mag_init(Mlo); mag_init(Ds); mag_init(dn); mag_init(re); mag_init(D);

    acb_sub_ui(sig, s, 1, wp);
    acb_sub(u, z, sig, wp);
    acb_div(mu, u, z, wp);

    /* the radius */
    wpe = wp + FLINT_MIN(_acb_hypgeom_abs_exp(z) + FLINT_BIT_COUNT(_acb_hypgeom_abs_exp(z)) + _acb_hypgeom_abs_exp(s) + 8, 10 * prec + 1000);
    acb_log(lz, z, wpe);
    lzd = hypot(log(hypot(zr, zi)), atan2(zi, zr));
    red = fmin(0.125, 0.5 / fmax(1.0, lzd));
    red = fmin(red, 0.25 * hypot(zr - sr + 1.0, zi - si));
    if (!(red > 0.0))
        goto cleanup;
    mag_set_d_lower(re, red);
    /* (a power of two) */
    {
        slong ex = MAG_EXP(re);
        mag_one(re);
        mag_mul_2exp_si(re, re, ex - 2);
    }

    /* the direction w ~ conj(mu)/|mu| */
    mr = arf_get_d(arb_midref(acb_realref(mu)), ARF_RND_NEAR);
    mi = arf_get_d(arb_midref(acb_imagref(mu)), ARF_RND_NEAR);
    am = hypot(mr, mi);
    if (!(am > 0.0) || !isfinite(am))
        goto cleanup;
    acb_set_d_d(w, (mr / am) * (1.0 - 1e-9), (-mi / am) * (1.0 - 1e-9));

    /* kappa >= Re(mu_0 w) - re / |z| on the disk */
    acb_get_mag_lower(zlow, z);
    acb_mul(e0, mu, w, wp);
    arb_set(kap, acb_realref(e0));
    mag_div(tmp, re, zlow);
    {
        arb_t q;
        arb_init(q);
        arf_set_mag(arb_midref(q), tmp);
        arb_sub(kap, kap, q, wp);
        arb_clear(q);
    }
    if (!arb_is_positive(kap))
        goto cleanup;
    arb_get_lbound_arf(arb_midref(kap), kap, MAG_BITS);
    mag_zero(arb_radref(kap));

    /* r = t |z|, rho = r / 2, x1 = rho w, z1 = z + x1 */
    mag_set_d_lower(tmp, t);
    mag_mul_lower(r, zlow, tmp);
    arf_set_mag(arb_midref(rho), r);
    arb_mul_2exp_si(rho, rho, -1);
    mag_zero(arb_radref(rho));
    if (!arb_is_positive(rho))
        goto cleanup;
    acb_mul_arb(x1, w, rho, ARF_PREC_EXACT);
    if (!acb_add_exact_bounded(z1, z, x1, 4 * wp + 256))
        goto cleanup;

    {
        const arb_struct * y0 = acb_imagref(z);
        const arb_struct * y1 = acb_imagref(z1);

        if (!((arb_is_positive(y0) && arb_is_positive(y1))
            || (arb_is_negative(y0) && arb_is_negative(y1))
            || (arb_is_positive(acb_realref(z)) && arb_is_positive(acb_realref(z1)))))
        {
            if (arb_is_zero(acb_imagref(x1)))
            {
                if (!(arb_is_nonzero(y0) || arb_is_positive(acb_realref(z))))
                    goto cleanup;
            }
            else
            {
                arb_div(c, y0, acb_imagref(x1), wp);
                arb_mul(c, c, acb_realref(x1), wp);
                arb_sub(c, acb_realref(z), c, wp);
                if (!arb_is_positive(c))
                    goto cleanup;
            }
        }
    }

    /* the series: sigma = sigma_0 + e, q1 = 1 / (u_0 - e), q2 = sigma q1^2 */
    acb_set(SG, sig);
    if (len > 1)
        acb_one(SG + 1);
    acb_set(T, u);
    if (len > 1)
        acb_set_si(T + 1, -1);
    _acb_poly_inv_series(Q1, T, FLINT_MIN(len, 2), len, wp);
    _acb_poly_mullow(T, Q1, len, Q1, len, len, wp);
    _acb_poly_mullow(Q2, T, len, SG, FLINT_MIN(len, 2), len, wp);

    /* e_0 = 1, e_1 = 0, e_n = -(n - 1) (q1 e_(n-1) + q2 e_(n-2)); for
       short s and z at high precision by binary splitting over
       polynomials in e (the recurrence times u^2); Gamma(10.25 + e, 10^5),
       len 3, 30000 bits: 2.06 s step by step */
    _acb_vec_zero(E0, len);
    _acb_vec_zero(E1, len);
    acb_one(E1);
    _acb_vec_zero(S, len);
    acb_one(S);
    if (prec >= EPJ_BS_PREC && N >= 32 && acb_bits(s) <= 64 && acb_bits(z) <= 64)
    {
        epj_param EP;
        _acb_hypgeom_bbt_rec_jet RJ;
        acb_ptr XE = _acb_vec_init(2 * len);

        EP.m = len;
        acb_init(EP.u0); acb_init(EP.sig0); acb_init(EP.u02);
        acb_sub_ui(EP.sig0, s, 1, ARF_PREC_EXACT);
        acb_sub(EP.u0, z, EP.sig0, ARF_PREC_EXACT);
        acb_sqr(EP.u02, EP.u0, ARF_PREC_EXACT);
        RJ.d = 2;
        RJ.m = len;
        RJ.leaf = epj_leaf;
        RJ.param = &EP;

        /* XE = (e_1, e_0) = (0, 1) */
        acb_one(XE + len);
        _acb_hypgeom_bbt_sum_jet(XE, S, T, &RJ, N, wp);

        acb_clear(EP.u0); acb_clear(EP.sig0); acb_clear(EP.u02);
        _acb_vec_clear(XE, 2 * len);
        n = N;
    }
    else
        n = 1;
    for ( ; n < N; n++)
    {
        _acb_poly_mullow(E2, Q1, len, E1, len, len, wp);
        _acb_poly_mullow(T, Q2, len, E0, len, len, wp);
        _acb_vec_add(E2, E2, T, len, wp);
        _acb_vec_scalar_mul_si(E2, E2, len, -(n - 1), wp);
        _acb_vec_add(S, S, E2, len, wp);
        _acb_vec_swap(E0, E1, len);
        _acb_vec_swap(E1, E2, len);
    }

    /* the bounds on the disk */
    acb_get_mag(absmu, mu);
    mag_div(tmp, re, zlow);
    mag_add(absmu, absmu, tmp);
    arb_mul(X, kap, rho, wp);

    acb_get_mag(sbig, sig);
    mag_add(sbig, sbig, re);
    mag_set_d(tmp, t * t / (2.0 * (1.0 - t)) * (1.0 + 1e-12));
    mag_mul(tmp, tmp, sbig);
    mag_exp(M, tmp);

    /* E2 |mu| <= 2 M / (1 - N / (kappa rho)) e^(-kappa rho) / kappa |mu| */
    arb_set_si(c, N);
    arb_div(c, c, X, MAG_BITS);
    arb_sub_ui(c, c, 1, MAG_BITS);
    arb_neg(c, c);
    arb_get_mag_lower(tmp, c);
    if (mag_is_zero(tmp))
        goto cleanup;
    mag_div(err, M, tmp);
    mag_mul_2exp_si(err, err, 1);
    arb_neg(c, X);
    arb_exp(c, c, MAG_BITS);
    arb_get_mag(tmp, c);
    mag_mul(err, err, tmp);
    arb_get_mag_lower(tmp, kap);
    mag_div(err, err, tmp);
    mag_mul(err, err, absmu);

    /* E1 |mu| = 2 M N! |mu| / (r^N kappa^(N+1)) */
    mag_fac_ui(tmp, N);
    mag_mul(tmp, tmp, M);
    mag_mul_2exp_si(tmp, tmp, 1);
    mag_mul(tmp, tmp, absmu);
    arb_get_mag_lower(tmp2, kap);
    mag_mul_lower(dn, tmp2, r);
    mag_pow_ui_lower(dn, dn, N);
    mag_div(tmp, tmp, dn);
    mag_div(tmp, tmp, tmp2);
    mag_add(err, err, tmp);

    /* the prefactor e^((s + e) log z - z) / (u_0 - e) as a series, and its
       sup on the disk */
    acb_mul(P0, s, lz, wpe);
    acb_sub(P0, P0, z, wpe);
    acb_exp(P0, P0, wp + FLINT_MIN(_acb_hypgeom_abs_exp(P0), 10 * prec + 1000));
    acb_set(P, P0);
    for (k = 1; k < len; k++)
    {
        acb_mul(P + k, P + k - 1, lz, wp);
        acb_div_ui(P + k, P + k, k, wp);
    }
    _acb_poly_mullow(T, P, len, Q1, len, len, wp);
    _acb_vec_swap(P, T, len);
    _acb_poly_mullow(res, P, len, S, len, len, wp);

    acb_set(sb, s);
    mag_add(arb_radref(acb_realref(sb)), arb_radref(acb_realref(sb)), re);
    mag_add(arb_radref(acb_imagref(sb)), arb_radref(acb_imagref(sb)), re);
    {
        acb_t q, v;
        acb_init(q); acb_init(v);
        acb_mul(q, sb, lz, 64 + _acb_hypgeom_abs_exp(sb) + _acb_hypgeom_abs_exp(lz));
        acb_sub(q, q, z, 64 + _acb_hypgeom_abs_exp(z));
        acb_exp(q, q, 64);
        acb_sub_ui(v, sb, 1, 64);
        acb_sub(v, z, v, 64 + _acb_hypgeom_abs_exp(z));
        acb_div(q, q, v, 64);
        acb_get_mag(tmp, q);
        acb_clear(q); acb_clear(v);
    }
    mag_mul(D, err, tmp);

    /* the rest of the contour from z1, for s in the disk */
    acb_get_mag_lower(tmp, res);
    mag_mul_2exp_si(tmp, tmp, -(prec + 4));
    if (!_acb_hypgeom_gamma_incomplete_integration_bounds(Mup, Ds, sb, z1, 1))
        mag_inf(Mup);
    caseA = (mag_cmp(Mup, tmp) <= 0);
    if (!caseA)
    {
        if (!_acb_hypgeom_gamma_incomplete_integration_bounds(Mlo, Ds, sb, z1, 0)
            || mag_cmp(Mlo, tmp) > 0)
            goto cleanup;
        /* + Gamma(s + e) */
        {
            slong e = _acb_hypgeom_abs_exp(s);
            acb_ptr h = _acb_vec_init(2);
            acb_set(h, s);
            acb_one(h + 1);
            if (len > 1)
                _acb_poly_gamma_series(T, h, 2, len, wp + ((e >= 44) ? FLINT_MIN(e, 4000) : 0));
            else
                acb_gamma(T, s, wp + ((e >= 44) ? FLINT_MIN(e, 4000) : 0));
            _acb_vec_add(res, res, T, len, wp);
            _acb_vec_clear(h, 2);
        }
    }
    mag_add(D, D, caseA ? Mup : Mlo);

    /* D / re^k */
    mag_one(tmp);
    for (k = 0; k < len; k++)
    {
        mag_div(tmp2, D, tmp);
        acb_add_error_mag(res + k, tmp2);
        mag_mul_lower(tmp, tmp, re);
    }

    ok = _acb_vec_is_finite(res, len);

cleanup:
    acb_clear(sig); acb_clear(u); acb_clear(mu); acb_clear(w); acb_clear(x1); acb_clear(z1);
    acb_clear(e0); acb_clear(lz); acb_clear(sb); acb_clear(P0); acb_clear(g);
    _acb_vec_clear(Q1, len); _acb_vec_clear(Q2, len); _acb_vec_clear(SG, len);
    _acb_vec_clear(E0, len); _acb_vec_clear(E1, len); _acb_vec_clear(E2, len);
    _acb_vec_clear(S, len); _acb_vec_clear(T, len); _acb_vec_clear(P, len);
    arb_clear(kap); arb_clear(rho); arb_clear(X); arb_clear(c);
    mag_clear(r); mag_clear(M); mag_clear(err); mag_clear(tmp); mag_clear(tmp2);
    mag_clear(absmu); mag_clear(zlow); mag_clear(sbig); mag_clear(Mup);
    mag_clear(Mlo); mag_clear(Ds); mag_clear(dn); mag_clear(re); mag_clear(D);
    return ok;
}

/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include <string.h>
#include <stdint.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "dfloat.h"
#include "acb_hypgeom/impl.h"

/*
    The forward recurrence of the hypergeometric sum in double-double
    arithmetic (the plain d2 format of dfloat), with a priori error bounds.

    The term t_k = z^k prod (a_i)_k / prod (b_j)_k and the partial sum
    S_k = t_0 + ... + t_(k-1) are kept over a common denominator,
    t_k = N_k / D_k and S_k = U_k / D_k, with

        N_(k+1) = N_k u_k,  U_(k+1) = (U_k + N_k) v_k,  D_(k+1) = D_k v_k,
        u_k = z prod (a_i + k),  v_k = prod (b_j + k),

    which takes products and sums only (no division, whose double-double
    kernel has no simple a priori bound); the two quotients are formed at
    the end in ball arithmetic.  The values are rescaled by exact powers
    of two to stay within range: N and U together (U >= 2^-400 N after
    each step: v_k >= 2^-400), D separately (the terms may grow or
    decrease without bound relative to it).

    Every value is a midpoint X (d2 or d2c) with an error bound r, a
    single radius for both parts of a complex number (a disk: products of
    complex boxes would grow by the wrapping effect, up to a factor sqrt(2)
    per multiplication).  The plain d2 product and sum have relative
    errors at most dm = 8 u^2 and da = 3 u^2 (u = 2^-53; relative to |x||y|
    and |x| + |y|, as in dfloat/powsum.c), so that

        |xy - XY| <= rx |Y| + ry |X| + rx ry + mu |X| |Y|,
        |x + y - (X + Y)| <= rx + ry + da (|X|_1 + |Y|_1),

    with mu = dm for real numbers and mu = sqrt(2) (dm + da + dm da) for
    the complex product (a c - b d) + (a d + b c) i, and |.|_1 the sum of
    the absolute values of the parts.  The shifts a_i + k, b_j + k are
    computed with their exact errors (error-free transformations), so
    that a factor which vanishes exactly, where the series terminates,
    is an exact zero.  The radii are computed in double
    precision with round-to-nearest and a final factor 1 + 2^-45 per
    operation (dfloat's radius arithmetic).  The input balls enter as the
    radii of the midpoints rounded to d2.

    The relative bounds hold in the normal range; every radius also gets
    2^-1066 for the roundings in the subnormal range (each at most 2^-1075
    in absolute value), so that small values (the term of a convergent
    series) may underflow.  Against overflow, the factors u_k, v_k must
    stay within 2^(+-400) (or be exactly zero) and the values are
    rescaled when they leave 2^(+-500); otherwise the function
    gives up (returns 0) and the caller uses another algorithm.
*/

#define PFQ_D2_DM (8.0 * 0x1p-106 * (1.0 + 0x1p-40))
#define PFQ_D2_DA (3.0 * 0x1p-106 * (1.0 + 0x1p-40))
#define PFQ_D2_MU (1.4142135623730951 * (1.0 + 0x1p-40) * (PFQ_D2_DM + PFQ_D2_DA + PFQ_D2_DM * PFQ_D2_DA))

/* the exponent e with 2^(e-1) <= |x| < 2^e of a normal double; small for
   zero and subnormals, large for inf and nan */
static inline slong
_d_exp(double x)
{
    uint64_t b;
    memcpy(&b, &x, sizeof(double));
    return (slong) ((b >> 52) & 0x7ff) - 1022;
}

#define EXP_OK(e) ((e) >= -400 && (e) <= 400)

/* an absolute bound for the roundings in the subnormal range in one
   operation (each at most 2^-1075; a d2 operation has fewer than 2^9) */
#define PFQ_D2_TINY 0x1p-1066

/* ------------------------------------------------------------------ */
/* real balls: d2 midpoint and radius                                  */
/* ------------------------------------------------------------------ */

typedef struct
{
    d2_struct m;
    double r;
}
rb_struct;

static inline double
rb_abs(const rb_struct * x)
{
    return fabs(x->m.d[0]) + fabs(x->m.d[1]);
}

static inline int
rb_is_exact_zero(const rb_struct * x)
{
    return x->m.d[0] == 0.0 && x->m.d[1] == 0.0 && x->r == 0.0;
}

static inline void
rb_mul(rb_struct * z, const rb_struct * x, const rb_struct * y)
{
    double ax = rb_abs(x), ay = rb_abs(y), r;

    /* (exact: a terminating series stays terminated, without the
       subnormal allowance, which the next factors would amplify) */
    if (rb_is_exact_zero(x) || rb_is_exact_zero(y))
    {
        d2_zero(&z->m);
        z->r = 0.0;
        return;
    }

    r = _dfloat_rad_mul(x->r, ay) + _dfloat_rad_mul(y->r, ax)
        + _dfloat_rad_mul(x->r, y->r) + _dfloat_rad_mul(PFQ_D2_DM, _dfloat_rad_mul(ax, ay)) + PFQ_D2_TINY;
    d2_mul(&z->m, &x->m, &y->m);
    z->r = _dfloat_rad_finish(r);
}

static inline void
rb_add(rb_struct * z, const rb_struct * x, const rb_struct * y)
{
    double r;

    if (rb_is_exact_zero(y))
    {
        *z = *x;
        return;
    }

    r = x->r + y->r + _dfloat_rad_mul(PFQ_D2_DA, rb_abs(x) + rb_abs(y)) + PFQ_D2_TINY;
    d2_add(&z->m, &x->m, &y->m);
    z->r = _dfloat_rad_finish(r);
}

/* x + k for an integer k < 2^53, with the exact error: x0 + k = s0 + e,
   x1 + e = t0 + t1 and s0 + t0 = h + l by error-free transformations,
   so that x + k = h + l + t1 exactly (an exact sum, as for a parameter
   which is a nonpositive integer, where the series terminates, stays
   exact) */
static inline void
_d2_add_k(d2_struct * z, double * err, const d2_struct * x, double k)
{
    double s0, e, t0, t1, h, l;

    DFLOAT_TWO_SUM(s0, e, x->d[0], k);
    DFLOAT_TWO_SUM(t0, t1, x->d[1], e);
    DFLOAT_TWO_SUM(h, l, s0, t0);
    z->d[0] = h;
    z->d[1] = l;
    *err = fabs(t1);
}

static inline void
rb_add_k(rb_struct * z, const rb_struct * x, double k)
{
    double err;
    _d2_add_k(&z->m, &err, &x->m, k);
    z->r = (x->r == 0.0 && err == 0.0) ? 0.0 : _dfloat_rad_finish(x->r + err);
}

static void
rb_set_arb(rb_struct * z, const arb_t x)
{
    d2b_t t;
    d2b_set_arb(t, x);
    z->m.d[0] = t->d[0];
    z->m.d[1] = t->d[1];
    z->r = t->rad;
}

static void
rb_get_arb(arb_t z, const rb_struct * x, slong e)
{
    d2b_t t;
    t->d[0] = x->m.d[0];
    t->d[1] = x->m.d[1];
    t->rad = x->r;
    d2b_get_arb(z, t);
    arb_mul_2exp_si(z, z, e);
}

/* x 2^-e (exact, except for components which become subnormal when
   e > 0: an absolute bump covers them) */
static inline void
rb_scale(rb_struct * x, slong e)
{
    d2_mul_2exp_si(&x->m, &x->m, -e);
    x->r = ldexp(x->r, -e);
    if (e > 0)
        x->r = _dfloat_rad_finish(x->r + PFQ_D2_TINY);
}

static int
_pfq_sum_d2_real(acb_t s, acb_t t, acb_srcptr a, slong p, acb_srcptr b,
    slong q, const acb_t z, slong n, slong prec)
{
    rb_struct A[_ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX], B[_ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX], Z;
    rb_struct N, U, D, u, v, w;
    slong i, k, e, E1 = 0, E2 = 0;
    arb_t x, y;

    for (i = 0; i < p; i++)
        rb_set_arb(A + i, acb_realref(a + i));
    for (i = 0; i < q; i++)
        rb_set_arb(B + i, acb_realref(b + i));
    rb_set_arb(&Z, acb_realref(z));

    if (!(Z.r <= 1e300) || (Z.m.d[0] != 0.0 && !EXP_OK(_d_exp(Z.m.d[0]))))
        return 0;

    d2_one(&N.m); N.r = 0.0;
    d2_zero(&U.m); U.r = 0.0;
    d2_one(&D.m); D.r = 0.0;

    for (k = 0; k < n; k++)
    {
        double kd = (double) k;

        u = Z;
        for (i = 0; i < p; i++)
        {
            rb_add_k(&w, A + i, kd);
            rb_mul(&u, &u, &w);
        }

        if (q > 0)
        {
            rb_add_k(&v, B + 0, kd);
            for (i = 1; i < q; i++)
            {
                rb_add_k(&w, B + i, kd);
                rb_mul(&v, &v, &w);
            }
        }
        else
        {
            d2_one(&v.m);
            v.r = 0.0;
        }

        if ((u.m.d[0] != 0.0 && !EXP_OK(_d_exp(u.m.d[0])))
            || (v.m.d[0] != 0.0 && !EXP_OK(_d_exp(v.m.d[0]))))
            return 0;

        /* (an exactly vanishing factor terminates the series: the
           remaining terms are zero, and the denominators which might
           vanish later are not taken; as acb_hypgeom_pfq_sum_forward) */
        if (rb_is_exact_zero(&u))
        {
            /* (a denominator vanishing at the same step, as for a = b =
               -m: the forward recurrence gives an indeterminate result;
               declined) */
            if (fabs(v.m.d[0]) + fabs(v.m.d[1]) <= 2.0 * v.r)
                return 0;

            rb_add(&w, &U, &N);
            U = w;
            d2_zero(&N.m);
            N.r = 0.0;
            break;
        }

        rb_add(&w, &U, &N);
        rb_mul(&U, &w, &v);
        rb_mul(&N, &N, &u);
        rb_mul(&D, &D, &v);

        e = FLINT_MAX(_d_exp(U.m.d[0]), _d_exp(N.m.d[0]));
        if (e > 500 || (e < -500 && e > -1022))
        {
            rb_scale(&N, e);
            rb_scale(&U, e);
            E1 += e;
        }

        e = _d_exp(D.m.d[0]);
        if (e > 500 || (e < -500 && e > -1022))
        {
            rb_scale(&D, e);
            E2 += e;
        }

        if (!(N.r <= 1e300) || !(U.r <= 1e300) || !(D.r <= 1e300))
            return 0;
    }

    arb_init(x);
    arb_init(y);

    /* (U and N carry the scale 2^E1, D the scale 2^E2) */
    rb_get_arb(y, &D, 0);
    rb_get_arb(x, &U, 0);
    arb_div(x, x, y, prec);
    arb_mul_2exp_si(x, x, E1 - E2);
    acb_set_arb(s, x);
    rb_get_arb(x, &N, 0);
    arb_div(x, x, y, prec);
    arb_mul_2exp_si(x, x, E1 - E2);
    acb_set_arb(t, x);

    arb_clear(x);
    arb_clear(y);

    return 1;
}

/* ------------------------------------------------------------------ */
/* complex disks: d2c midpoint and radius                              */
/* ------------------------------------------------------------------ */

typedef struct
{
    d2c_struct m;
    double r;
}
cb_struct;

/* |X|_1 */
static inline double
cb_abs1(const cb_struct * x)
{
    return fabs(x->m.re.d[0]) + fabs(x->m.re.d[1]) + fabs(x->m.im.d[0]) + fabs(x->m.im.d[1]);
}

/* sqrt(a^2 + c^2) for a, c >= 0, within a few ulp (covered by the slack
   of the radii), without the underflow of the squares (which would give
   0 for a nonzero value below 2^-538, and so drop terms of the radii) or
   their overflow; subnormal results err by at most 2^-1075 absolutely */
static inline double
_d_norm2(double a, double c)
{
    double m = fmax(a, c), l = fmin(a, c), r;

    if (m == 0.0)
        return 0.0;
    r = l / m;
    return m * sqrt(1.0 + r * r);
}

static inline double
cb_abs(const cb_struct * x)
{
    double a = fabs(x->m.re.d[0]) + fabs(x->m.re.d[1]);
    double c = fabs(x->m.im.d[0]) + fabs(x->m.im.d[1]);
    return _d_norm2(a, c);
}

static inline int
cb_is_exact_zero(const cb_struct * x)
{
    return x->m.re.d[0] == 0.0 && x->m.re.d[1] == 0.0
        && x->m.im.d[0] == 0.0 && x->m.im.d[1] == 0.0 && x->r == 0.0;
}

static inline void
cb_mul(cb_struct * z, const cb_struct * x, const cb_struct * y)
{
    double ax = cb_abs(x), ay = cb_abs(y), r;

    if (cb_is_exact_zero(x) || cb_is_exact_zero(y))
    {
        d2c_zero(&z->m);
        z->r = 0.0;
        return;
    }

    r = _dfloat_rad_mul(x->r, ay) + _dfloat_rad_mul(y->r, ax)
        + _dfloat_rad_mul(x->r, y->r) + _dfloat_rad_mul(PFQ_D2_MU, _dfloat_rad_mul(ax, ay)) + PFQ_D2_TINY;
    d2c_mul(&z->m, &x->m, &y->m);
    z->r = _dfloat_rad_finish(r);
}

static inline void
cb_add(cb_struct * z, const cb_struct * x, const cb_struct * y)
{
    double r;

    if (cb_is_exact_zero(y))
    {
        *z = *x;
        return;
    }

    r = x->r + y->r + _dfloat_rad_mul(PFQ_D2_DA, cb_abs1(x) + cb_abs1(y)) + PFQ_D2_TINY;
    d2c_add(&z->m, &x->m, &y->m);
    z->r = _dfloat_rad_finish(r);
}

static inline void
cb_add_k(cb_struct * z, const cb_struct * x, double k)
{
    double err;
    _d2_add_k(&z->m.re, &err, &x->m.re, k);
    z->m.im = x->m.im;
    z->r = (x->r == 0.0 && err == 0.0) ? 0.0 : _dfloat_rad_finish(x->r + err);
}

/* the disk containing the box x */
static void
cb_set_acb(cb_struct * z, const acb_t x)
{
    d2cb_t t;
    d2cb_set_acb(t, x);
    z->m.re.d[0] = t->re.d[0];
    z->m.re.d[1] = t->re.d[1];
    z->m.im.d[0] = t->im.d[0];
    z->m.im.d[1] = t->im.d[1];
    z->r = _dfloat_rad_finish(_d_norm2(t->re.rad, t->im.rad));
    if (t->re.rad != 0.0 || t->im.rad != 0.0)
        z->r = _dfloat_rad_finish(z->r + 0x1p-1070);
}

static void
cb_get_acb(acb_t z, const cb_struct * x)
{
    d2cb_t t;
    mag_t r;
    t->re.d[0] = x->m.re.d[0];
    t->re.d[1] = x->m.re.d[1];
    t->im.d[0] = x->m.im.d[0];
    t->im.d[1] = x->m.im.d[1];
    t->re.rad = t->im.rad = 0.0;
    d2cb_get_acb(z, t);
    mag_init(r);
    mag_set_d(r, x->r);
    acb_add_error_mag(z, r);
    mag_clear(r);
}

static inline slong
cb_exp(const cb_struct * x)
{
    return FLINT_MAX(_d_exp(x->m.re.d[0]), _d_exp(x->m.im.d[0]));
}

static inline int
cb_head_zero(const cb_struct * x)
{
    return x->m.re.d[0] == 0.0 && x->m.im.d[0] == 0.0;
}

static inline void
cb_scale(cb_struct * x, slong e)
{
    d2c_mul_2exp_si(&x->m, &x->m, -e);
    x->r = ldexp(x->r, -e);
    if (e > 0)
        x->r = _dfloat_rad_finish(x->r + PFQ_D2_TINY);
}

static int
_pfq_sum_d2_complex(acb_t s, acb_t t, acb_srcptr a, slong p, acb_srcptr b,
    slong q, const acb_t z, slong n, slong prec)
{
    cb_struct A[_ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX], B[_ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX], Z;
    cb_struct N, U, D, u, v, w;
    slong i, k, e, E1 = 0, E2 = 0;
    acb_t x, y;

    for (i = 0; i < p; i++)
        cb_set_acb(A + i, a + i);
    for (i = 0; i < q; i++)
        cb_set_acb(B + i, b + i);
    cb_set_acb(&Z, z);

    if (!(Z.r <= 1e300) || (!cb_head_zero(&Z) && !EXP_OK(cb_exp(&Z))))
        return 0;

    d2c_one(&N.m); N.r = 0.0;
    d2c_zero(&U.m); U.r = 0.0;
    d2c_one(&D.m); D.r = 0.0;

    for (k = 0; k < n; k++)
    {
        double kd = (double) k;

        u = Z;
        for (i = 0; i < p; i++)
        {
            cb_add_k(&w, A + i, kd);
            cb_mul(&u, &u, &w);
        }

        if (q > 0)
        {
            cb_add_k(&v, B + 0, kd);
            for (i = 1; i < q; i++)
            {
                cb_add_k(&w, B + i, kd);
                cb_mul(&v, &v, &w);
            }
        }
        else
        {
            d2c_one(&v.m);
            v.r = 0.0;
        }

        if ((!cb_head_zero(&u) && !EXP_OK(cb_exp(&u)))
            || (!cb_head_zero(&v) && !EXP_OK(cb_exp(&v))))
            return 0;

        /* (an exactly vanishing factor terminates the series, as in
           the real case) */
        if (cb_is_exact_zero(&u))
        {
            if (fmax(fabs(v.m.re.d[0]), fabs(v.m.im.d[0])) <= 2.0 * v.r)
                return 0;

            cb_add(&w, &U, &N);
            U = w;
            d2c_zero(&N.m);
            N.r = 0.0;
            break;
        }

        cb_add(&w, &U, &N);
        cb_mul(&U, &w, &v);
        cb_mul(&N, &N, &u);
        cb_mul(&D, &D, &v);

        e = FLINT_MAX(cb_exp(&U), cb_exp(&N));
        if (e > 500 || (e < -500 && e > -1022))
        {
            cb_scale(&N, e);
            cb_scale(&U, e);
            E1 += e;
        }

        e = cb_exp(&D);
        if (e > 500 || (e < -500 && e > -1022))
        {
            cb_scale(&D, e);
            E2 += e;
        }

        if (!(N.r <= 1e300) || !(U.r <= 1e300) || !(D.r <= 1e300))
            return 0;
    }

    acb_init(x);
    acb_init(y);

    cb_get_acb(y, &D);
    cb_get_acb(x, &U);
    acb_div(s, x, y, prec);
    acb_mul_2exp_si(s, s, E1 - E2);
    cb_get_acb(x, &N);
    acb_div(t, x, y, prec);
    acb_mul_2exp_si(t, t, E1 - E2);

    acb_clear(x);
    acb_clear(y);

    return 1;
}

static int
_acb_is_finite_small(const acb_t x, slong emax)
{
    return acb_is_finite(x)
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(x)), emax) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), emax) < 0;
}

int
_acb_hypgeom_pfq_sum_dfloat(acb_t s, acb_t t, acb_srcptr a, slong p,
    acb_srcptr b, slong q, const acb_t z, slong n, slong prec)
{
    slong i;
    int real;

    if (p > _ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX || q > _ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX
        || n < 1 || n > (WORD(1) << 30) || !dfloat_is_supported())
        return 0;

    /* (the parameters below 2^50, so that the factors stay in range) */
    for (i = 0; i < p; i++)
        if (!_acb_is_finite_small(a + i, 50))
            return 0;
    for (i = 0; i < q; i++)
        if (!_acb_is_finite_small(b + i, 50))
            return 0;
    if (!_acb_is_finite_small(z, 300))
        return 0;

    real = acb_is_real(z);
    for (i = 0; real && i < p; i++)
        real = acb_is_real(a + i);
    for (i = 0; real && i < q; i++)
        real = acb_is_real(b + i);

    if (real)
        return _pfq_sum_d2_real(s, t, a, p, b, q, z, n, prec);
    else
        return _pfq_sum_d2_complex(s, t, a, p, b, q, z, n, prec);
}

/* ------------------------------------------------------------------ */
/* the series in e of the integer-order limit formula of Y_n and K_n   */
/* ------------------------------------------------------------------ */

static inline void
rb_neg(rb_struct * z, const rb_struct * x)
{
    z->m.d[0] = -x->m.d[0];
    z->m.d[1] = -x->m.d[1];
    z->r = x->r;
}

static inline void
rb_set_d(rb_struct * z, double c)
{
    z->m.d[0] = c;
    z->m.d[1] = 0.0;
    z->r = 0.0;
}

/*
    P0 = sum_(k<N) T_k, P1 = sum_(k<N) T'_k and T = T_N for real x, with
    T_(k+1) = x T_k / d_k, T'_(k+1) = (x T'_k - c_k T_(k+1)) / d_k,
    d_k = (k+1)(n+k+1), c_k = n+2k+2 (see bessel_int_order.c), in the
    real balls above.  Over the common denominators Q_k = d_0 ... d_(k-1),
    T_k = N_k / Q_k, T'_k = M_k / Q_k^2 and the sums U_k / Q_k, V_k / Q_k^2:

      N' = x N,  M' = x (M d - c N Q),  U' = (U + N) d,
      V' = (V + M) d^2,  Q' = Q d,

    products and sums only.  N and U carry the scale 2^E1, Q the scale
    2^E2, M and V the scale 2^(E1 + E2).  Returns 0 if it does not apply
    (the caller then takes ball arithmetic).
*/
int
_acb_hypgeom_bessel_int_limit_P_d2(acb_t P0, acb_t P1, acb_t T, const acb_t x,
    ulong n, slong N, slong prec)
{
    rb_struct X, Nn, M, U, V, Q, d, c, w, w2;
    slong k, e, E1 = 0, E2 = 0;
    arb_t y, q;

    if (!dfloat_is_supported() || !acb_is_real(x) || N < 1
        || N > (WORD(1) << 20) || n > (UWORD(1) << 20)
        || !_acb_is_finite_small(x, 300))
        return 0;

    rb_set_arb(&X, acb_realref(x));
    if (!(X.r <= 1e300) || X.m.d[0] == 0.0 || !EXP_OK(_d_exp(X.m.d[0])))
        return 0;

    rb_set_d(&Nn, 1.0);
    rb_set_d(&M, 0.0);
    rb_set_d(&U, 0.0);
    rb_set_d(&V, 0.0);
    rb_set_d(&Q, 1.0);

    for (k = 0; k < N; k++)
    {
        /* (exact: below 2^42) */
        rb_set_d(&d, (double) (k + 1) * (double) (n + k + 1));
        rb_set_d(&c, (double) (n + 2 * k + 2));

        /* U' = (U + N) d, V' = (V + M) d^2 */
        rb_add(&w, &U, &Nn);
        rb_mul(&U, &w, &d);
        rb_add(&w, &V, &M);
        rb_mul(&w, &w, &d);
        rb_mul(&V, &w, &d);

        /* M' = x (M d - c N Q), N' = x N, Q' = Q d */
        rb_mul(&w, &M, &d);
        rb_mul(&w2, &Nn, &Q);
        rb_mul(&w2, &w2, &c);
        rb_neg(&w2, &w2);
        rb_add(&w, &w, &w2);
        rb_mul(&M, &w, &X);
        rb_mul(&Nn, &Nn, &X);
        rb_mul(&Q, &Q, &d);

        /* (within 2^(+-250) each, so that M ~ h N Q and V stay in
           range) */
        e = FLINT_MAX(_d_exp(Nn.m.d[0]), _d_exp(U.m.d[0]));
        if (e > 250 || (e < -250 && e > -1022))
        {
            rb_scale(&Nn, e);
            rb_scale(&U, e);
            rb_scale(&M, e);
            rb_scale(&V, e);
            E1 += e;
        }

        e = _d_exp(Q.m.d[0]);
        if (e > 250 || (e < -250 && e > -1022))
        {
            rb_scale(&Q, e);
            rb_scale(&M, e);
            rb_scale(&V, e);
            E2 += e;
        }

        /* (M and V can also leave the range on their own) */
        if (!(Nn.r <= 1e300) || !(U.r <= 1e300) || !(M.r <= 1e300)
            || !(V.r <= 1e300) || !(Q.r <= 1e300)
            || _d_exp(M.m.d[0]) > 900 || _d_exp(V.m.d[0]) > 900)
            return 0;
    }

    arb_init(y);
    arb_init(q);

    rb_get_arb(q, &Q, 0);
    rb_get_arb(y, &U, 0);
    arb_div(y, y, q, prec);
    arb_mul_2exp_si(y, y, E1 - E2);
    acb_set_arb(P0, y);
    rb_get_arb(y, &Nn, 0);
    arb_div(y, y, q, prec);
    arb_mul_2exp_si(y, y, E1 - E2);
    acb_set_arb(T, y);
    rb_get_arb(y, &V, 0);
    arb_div(y, y, q, prec);
    arb_div(y, y, q, prec);
    arb_mul_2exp_si(y, y, E1 - E2);
    acb_set_arb(P1, y);

    arb_clear(y);
    arb_clear(q);

    return 1;
}

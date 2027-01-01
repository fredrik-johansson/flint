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
#include <stdint.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "gr.h"
#include "nfloat.h"
#include "acb_hypgeom/impl.h"

/*
    The forward recurrence of the hypergeometric sum in nfloat arithmetic
    (P bits, a whole number of words) with a priori error bounds, as in
    pfq_sum_dfloat.c: the term and the partial sum over a common
    denominator, t_k = N_k / D_k and S_k = U_k / D_k,

        N_(k+1) = N_k u_k,  U_(k+1) = (U_k + N_k) v_k,  D_(k+1) = D_k v_k,
        u_k = z prod (a_i + k),  v_k = prod (b_j + k),

    by products and sums only, the quotients formed at the end in ball
    arithmetic; no rescaling is needed (the exponent range of nfloat is
    that of a word).

    Every value is a midpoint X (nfloat, or two for a complex number) with
    an error bound r (a disk for a complex number), stored as a double
    times 2^e(X), so that P is limited to 896 bits (the relative radii stay
    in the range of doubles); |X| is bounded from the leading word of the
    mantissa (in relative terms, within 2^-53).  With e(X) the
    exponent of X (|X| < 2^e(X) for a real number, the larger exponent of
    the two parts for a complex number, so that |X| < 2^(e(X)+1)), the
    nfloat product and sum have errors of at most two units in the last
    place (truncation; see the nfloat documentation), so that

        real:     |xy - XY| <= rx 2^e(Y) + ry 2^e(X) + rx ry + 2^(e(X)+e(Y)+2-P),
                  |x + y - (X + Y)| <= rx + ry + 2^(max(e(X), e(Y))+3-P),
        complex:  |xy - XY| <= rx 2^(e(Y)+1) + ry 2^(e(X)+1) + rx ry
                                + 2^(e(X)+e(Y)+6-P),
                  |x + y - (X + Y)| <= rx + ry + 2^(max(e(X), e(Y))+4-P),

    the complex product as (a c - b d) + (a d + b c) i: per part, two
    products within 2^(e(X)+e(Y)+1-P) each and a sum within
    2^(e(X)+e(Y)+3-P), times sqrt(2) < 2 for the disk.  The shifts
    a_i + k stay exact where they vanish exactly (the series terminates
    and stops, as in acb_hypgeom_pfq_sum_forward).
*/

typedef struct
{
    gr_ctx_struct * ctx;
    slong P;
    slong nlimbs;
    int cplx;
}
_pfqn_ctx;

/* a value: midpoint parts re (and im), and the radius rho 2^er; rho is a
   double computed with round-to-nearest, made an upper bound by a factor
   1 + 2^-45 after each operation (as dfloat's radii), and er is the
   exponent of the midpoint when it is nonzero */
typedef struct
{
    nfloat_ptr re;
    nfloat_ptr im;
    double rho;
    slong er;
}
_pfqn_val;

#define RAD_SLACK 0x1.000000000008p+0
#define NFE(x) (NFLOAT_IS_SPECIAL(x) ? WORD_MIN : NFLOAT_EXP(x))

/* 2^s for -1000 <= s <= 1000, exactly */
static inline double
_pow2(slong s)
{
    union { uint64_t u; double d; } b;
    b.u = (uint64_t) (1023 + s) << 52;
    return b.d;
}

/* an upper bound for a 2^s, for 0 <= a < 2^100 (larger a give inf) */
static inline double
_ldexp_up(double a, slong s)
{
    if (a == 0.0)
        return 0.0;
    if (!(a < 0x1p100) || s > 1000)
        return HUGE_VAL;
    if (s < -1000)
        return 0x1p-900;
    a = a * _pow2(s);
    return (a < 0x1p-1000) ? 0x1p-1000 : a;
}

/* an upper bound for |x| / 2^e(x) of a nonzero real part, from the
   leading word (in (1/2, 1]) */
static inline double
_part_hat(nfloat_srcptr x, const _pfqn_ctx * C)
{
    ulong d = NFLOAT_D(x)[C->nlimbs - 1];
#if FLINT_BITS == 64
    return (double) ((d >> 11) + 1) * 0x1p-53;
#else
    return ((double) d + 1.0) * 0x1p-32;
#endif
}

/* the exponent e(X) (largest of the parts) and an upper bound for
   |X| / 2^e(X); WORD_MIN and 0 for zero */
static inline slong
_val_exp_hat(double * hat, const _pfqn_val * x, const _pfqn_ctx * C)
{
    slong er = NFE(x->re), ei;

    if (!C->cplx)
    {
        *hat = (er == WORD_MIN) ? 0.0 : _part_hat(x->re, C);
        return er;
    }

    ei = NFE(x->im);
    if (er == WORD_MIN && ei == WORD_MIN)
    {
        *hat = 0.0;
        return WORD_MIN;
    }
    else
    {
        slong e = FLINT_MAX(er, ei);
        double a, b;

        /* (the smaller part relative to the larger, an upper bound;
           below 2^-1000 it does not matter beside the larger) */
        a = (er == WORD_MIN) ? 0.0 : (er == e) ? _part_hat(x->re, C)
            : (er - e < -1000) ? 0x1p-1000 : _part_hat(x->re, C) * _pow2(er - e);
        b = (ei == WORD_MIN) ? 0.0 : (ei == e) ? _part_hat(x->im, C)
            : (ei - e < -1000) ? 0x1p-1000 : _part_hat(x->im, C) * _pow2(ei - e);
        *hat = sqrt(a * a + b * b) * RAD_SLACK;
        return e;
    }
}

static inline int
_val_is_zero(const _pfqn_val * x, const _pfqn_ctx * C)
{
    return NFLOAT_IS_ZERO(x->re) && (!C->cplx || NFLOAT_IS_ZERO(x->im));
}

static inline int
_val_is_exact_zero(const _pfqn_val * x, const _pfqn_ctx * C)
{
    return x->rho == 0.0 && _val_is_zero(x, C);
}

/* whether the ball x may contain zero (an upper bound for the radius
   against a lower bound 2^(e-1) for the midpoint) */
static inline int
_val_may_contain_zero(const _pfqn_val * x, const _pfqn_ctx * C)
{
    double h;
    slong e = _val_exp_hat(&h, x, C);

    if (e == WORD_MIN)
        return 1;
    if (x->rho == 0.0)
        return 0;
    if (x->er - e > 0)
        return 1;
    return x->er - e >= -1000 && x->rho * _pow2(x->er - e) >= 0.5;
}

/* the exponent of reference for the radius of a result with midpoint z
   (its exponent, or E if it is zero, clamped to the exponent range of
   nfloat, so that the sums of three exponents below do not overflow a
   word) */
static inline slong
_val_ref(const _pfqn_val * z, slong E, const _pfqn_ctx * C)
{
    double h;
    slong e = _val_exp_hat(&h, z, C);
    if (e != WORD_MIN)
        return e;
    return FLINT_MAX(NFLOAT_MIN_EXP, FLINT_MIN(E, NFLOAT_MAX_EXP));
}

static int
_val_mul(_pfqn_val * z, const _pfqn_val * x, const _pfqn_val * y, const _pfqn_ctx * C, nfloat_ptr t1, nfloat_ptr t2)
{
    slong ex, ey, erx = x->er, ery = y->er, E;
    double hx, hy, rx = x->rho, ry = y->rho, rho;
    int status = GR_SUCCESS, c = C->cplx;

    if (_val_is_exact_zero(x, C) || _val_is_exact_zero(y, C))
    {
        status |= nfloat_zero(z->re, C->ctx);
        if (c)
            status |= nfloat_zero(z->im, C->ctx);
        z->rho = 0.0;
        z->er = 0;
        return status;
    }

    ex = _val_exp_hat(&hx, x, C);
    ey = _val_exp_hat(&hy, y, C);

    if (c)
    {
        /* (x and y may alias z) */
        status |= nfloat_mul(t1, x->re, y->re, C->ctx);
        status |= nfloat_mul(t2, x->im, y->im, C->ctx);
        status |= nfloat_sub(t1, t1, t2, C->ctx);
        status |= nfloat_mul(t2, x->re, y->im, C->ctx);
        status |= nfloat_mul(z->im, x->im, y->re, C->ctx);
        status |= nfloat_add(z->im, z->im, t2, C->ctx);
        status |= nfloat_set(z->re, t1, C->ctx);
    }
    else
    {
        status |= nfloat_mul(z->re, x->re, y->re, C->ctx);
    }

    /* r = rx |Y| + ry |X| + rx ry + rounding, relative to 2^E */
    E = _val_ref(z, (ex == WORD_MIN || ey == WORD_MIN) ? erx + ery : ex + ey, C);
    rho = 0.0;
    if (ey != WORD_MIN)
        rho += _ldexp_up(rx * hy, erx + ey - E);
    if (ex != WORD_MIN)
        rho += _ldexp_up(ry * hx, ery + ex - E);
    rho += _ldexp_up(rx * ry, erx + ery - E);
    if (ex != WORD_MIN && ey != WORD_MIN)
        rho += _ldexp_up(1.0, ex + ey + (c ? 6 : 2) - C->P - E);

    z->rho = rho * RAD_SLACK;
    z->er = E;
    return status;
}

static int
_val_add(_pfqn_val * z, const _pfqn_val * x, const _pfqn_val * y, const _pfqn_ctx * C)
{
    slong ex, ey, e, E, erx = x->er, ery = y->er;
    double hx, hy, rx = x->rho, ry = y->rho, rho;
    int status = GR_SUCCESS;

    ex = _val_exp_hat(&hx, x, C);
    ey = _val_exp_hat(&hy, y, C);
    e = FLINT_MAX(ex, ey);

    status |= nfloat_add(z->re, x->re, y->re, C->ctx);
    if (C->cplx)
        status |= nfloat_add(z->im, x->im, y->im, C->ctx);

    E = _val_ref(z, (e == WORD_MIN) ? FLINT_MAX(erx, ery) : e, C);
    rho = _ldexp_up(rx, erx - E) + _ldexp_up(ry, ery - E);
    if (e != WORD_MIN)
        rho += _ldexp_up(1.0, e + (C->cplx ? 4 : 3) - C->P - E);

    z->rho = rho * RAD_SLACK;
    z->er = E;
    return status;
}

/* z = x + k for an integer 0 <= k < 2^62 (in the real part), exact if
   the sum vanishes exactly */
static int
_val_add_k(_pfqn_val * z, const _pfqn_val * x, slong k, const _pfqn_ctx * C, nfloat_ptr t1)
{
    slong e, E;
    double rho;
    int status = GR_SUCCESS;

    status |= nfloat_set_si(t1, k, C->ctx);
    e = FLINT_MAX(NFE(x->re), NFE(t1));
    status |= nfloat_add(z->re, x->re, t1, C->ctx);
    if (C->cplx)
        status |= nfloat_set(z->im, x->im, C->ctx);

    if (NFLOAT_IS_ZERO(z->re) && x->rho == 0.0)
    {
        /* exact if x = -k (as nfloat values) */
        arf_t a;
        int exact;
        arf_init(a);
        status |= nfloat_get_arf(a, x->re, C->ctx);
        exact = arf_equal_si(a, -k);
        arf_clear(a);
        if (exact)
        {
            z->rho = 0.0;
            z->er = x->er;
            return status;
        }
    }

    {
        slong ex = NFE(x->re), ek = NFE(t1), ez = NFE(z->re);
        int exact = (ex == WORD_MIN);

        /* (k alone: exact, with fewer than P bits.)  Where the sum cancels
           (as b + 1 with b close to -1), an error bound relative to the
           operands would lose most of the result: the sum is formed again
           exactly and rounded once, with an error relative to the result
           (0 if it fits in P bits). */
        if (!exact && (ez == WORD_MIN || ez < FLINT_MAX(ex, ek) - 1))
        {
            arf_t a;
            arf_init(a);
            status |= nfloat_get_arf(a, x->re, C->ctx);
            arf_add_si(a, a, k, ARF_PREC_EXACT, ARF_RND_DOWN);
            status |= nfloat_set_arf(z->re, a, C->ctx);
            exact = (arf_bits(a) <= C->P);
            e = (NFE(z->re) == WORD_MIN) ? WORD_MIN : NFE(z->re) - 1;   /* the rounding below 2^(e+3-P) */
            arf_clear(a);
        }

        E = _val_ref(z, (e == WORD_MIN) ? x->er : e, C);
        rho = _ldexp_up(x->rho, x->er - E);
        if (!exact && e != WORD_MIN)
            rho += _ldexp_up(1.0, e + 3 - C->P - E);
        z->rho = rho * RAD_SLACK;
        z->er = E;
    }

    return status;
}

/* the midpoint rounded to P bits, its rounding (at most two units in
   the last place) added to the radius, given in absolute terms as a
   mag */
static int
_val_set_acb(_pfqn_val * z, const acb_t x, const _pfqn_ctx * C)
{
    int status = GR_SUCCESS;
    mag_t r, u;
    slong E;
    double h;

    mag_init(r);
    mag_init(u);

    status |= nfloat_set_arf(z->re, arb_midref(acb_realref(x)), C->ctx);
    if (arf_bits(arb_midref(acb_realref(x))) > C->P && !NFLOAT_IS_SPECIAL(z->re))
    {
        mag_one(u);
        mag_mul_2exp_si(u, u, NFLOAT_EXP(z->re) + 2 - C->P);
        mag_add(r, r, u);
    }

    if (C->cplx)
    {
        status |= nfloat_set_arf(z->im, arb_midref(acb_imagref(x)), C->ctx);
        if (arf_bits(arb_midref(acb_imagref(x))) > C->P && !NFLOAT_IS_SPECIAL(z->im))
        {
            mag_one(u);
            mag_mul_2exp_si(u, u, NFLOAT_EXP(z->im) + 2 - C->P);
            mag_add(r, r, u);
        }
        mag_hypot(u, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
        mag_add(r, r, u);
    }
    else
    {
        mag_add(r, r, arb_radref(acb_realref(x)));
    }

    /* rho 2^E >= r, with E the exponent of the midpoint (or of r) */
    E = _val_exp_hat(&h, z, C);
    if (mag_is_zero(r))
    {
        z->rho = 0.0;
        z->er = (E == WORD_MIN) ? 0 : E;
    }
    else
    {
        if (!fmpz_fits_si(MAG_EXPREF(r)) || MAG_EXP(r) < NFLOAT_MIN_EXP || MAG_EXP(r) > NFLOAT_MAX_EXP)
            status |= GR_UNABLE;
        else
        {
            if (E == WORD_MIN)
                E = MAG_EXP(r);
            if (MAG_EXP(r) - E > 1000)
                status |= GR_UNABLE;
            else if (MAG_EXP(r) - E < -900)
            {
                /* (below the roundings at P <= 896 bits: rounded up) */
                z->rho = 0x1p-900;
                z->er = E;
            }
            else
            {
                /* (a normal double: the exponent is at least -930) */
                z->rho = ldexp((double) MAG_MAN(r) * (1.0 + 0x1p-40), (int) (MAG_EXP(r) - E - MAG_BITS));
                z->er = E;
            }
        }
    }

    mag_clear(r);
    mag_clear(u);
    return status;
}

static int
_val_get_acb(acb_t z, const _pfqn_val * x, const _pfqn_ctx * C)
{
    int status = GR_SUCCESS;
    mag_t r;

    status |= nfloat_get_arf(arb_midref(acb_realref(z)), x->re, C->ctx);
    mag_zero(arb_radref(acb_realref(z)));

    mag_init(r);
    if (!(x->rho <= 1e300))
        mag_inf(r);
    else if (x->rho != 0.0)
    {
        mag_set_d(r, x->rho);
        mag_mul_2exp_si(r, r, x->er);
    }

    if (C->cplx)
    {
        status |= nfloat_get_arf(arb_midref(acb_imagref(z)), x->im, C->ctx);
        mag_zero(arb_radref(acb_imagref(z)));
        acb_add_error_mag(z, r);
    }
    else
    {
        arb_zero(acb_imagref(z));
        arb_add_error_mag(acb_realref(z), r);
    }

    mag_clear(r);
    return status;
}

int
_acb_hypgeom_pfq_sum_nfloat(acb_t s, acb_t t, acb_srcptr a, slong p,
    acb_srcptr b, slong q, const acb_t z, slong n, slong prec)
{
    gr_ctx_t ctx;
    _pfqn_ctx C;
    _pfqn_val * V;
    _pfqn_val *A, *B, *Z, *N, *U, *D, *u, *v, *w;
    nfloat_ptr data, t1, t2;
    slong i, k, nv, P, sz;
    int status = GR_SUCCESS, real, tpole = 0;
    acb_t x, y;

    if (p > _ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX || q > _ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX
        || n < 1 || (double) n > 1e12)
        return 0;

    real = acb_is_real(z);
    for (i = 0; real && i < p; i++)
        real = acb_is_real(a + i);
    for (i = 0; real && i < q; i++)
        real = acb_is_real(b + i);

    if (!acb_is_finite(z))
        return 0;
    for (i = 0; i < p; i++)
        if (!acb_is_finite(a + i))
            return 0;
    for (i = 0; i < q; i++)
        if (!acb_is_finite(b + i))
            return 0;

    /* (the rounding errors grow in proportion to the number of
       operations, as for the ball arithmetic) */
    P = prec + FLINT_BIT_COUNT(n) + 4;
    P = FLINT_BITS * ((P + FLINT_BITS - 1) / FLINT_BITS);
    /* (the relative radii, about 2^-P, are doubles) */
    if (P > 896)
        return 0;

    if (nfloat_ctx_init(ctx, P, 0) != GR_SUCCESS)
        return 0;

    C.ctx = ctx;
    C.P = NFLOAT_CTX_PREC(ctx);
    C.nlimbs = NFLOAT_CTX_NLIMBS(ctx);
    C.cplx = !real;

    nv = p + q + 7;
    sz = ctx->sizeof_elem;
    V = flint_malloc(nv * sizeof(_pfqn_val));
    data = flint_malloc((2 * nv + 2) * sz);

    for (i = 0; i < nv; i++)
    {
        V[i].re = (nfloat_ptr) ((char *) data + (2 * i) * sz);
        V[i].im = (nfloat_ptr) ((char *) data + (2 * i + 1) * sz);
        nfloat_zero(V[i].re, ctx);
        nfloat_zero(V[i].im, ctx);
        V[i].rho = 0.0;
        V[i].er = 0;
    }
    t1 = (nfloat_ptr) ((char *) data + (2 * nv) * sz);
    t2 = (nfloat_ptr) ((char *) data + (2 * nv + 1) * sz);

    A = V;
    B = V + p;
    Z = V + p + q;
    N = Z + 1;
    U = Z + 2;
    D = Z + 3;
    u = Z + 4;
    v = Z + 5;
    w = Z + 6;

    for (i = 0; i < p; i++)
        status |= _val_set_acb(A + i, a + i, &C);
    for (i = 0; i < q; i++)
        status |= _val_set_acb(B + i, b + i, &C);
    status |= _val_set_acb(Z, z, &C);

    status |= nfloat_one(N->re, ctx);
    status |= nfloat_zero(U->re, ctx);
    status |= nfloat_one(D->re, ctx);

    for (k = 0; k < n && status == GR_SUCCESS; k++)
    {
        status |= nfloat_set(u->re, Z->re, ctx);
        status |= nfloat_set(u->im, Z->im, ctx);
        u->rho = Z->rho;
        u->er = Z->er;

        for (i = 0; i < p; i++)
        {
            status |= _val_add_k(w, A + i, k, &C, t1);
            status |= _val_mul(u, u, w, &C, t1, t2);
        }

        if (q > 0)
        {
            status |= _val_add_k(v, B + 0, k, &C, t1);
            for (i = 1; i < q; i++)
            {
                status |= _val_add_k(w, B + i, k, &C, t1);
                status |= _val_mul(v, v, w, &C, t1, t2);
            }
        }
        else
        {
            status |= nfloat_one(v->re, ctx);
            status |= nfloat_zero(v->im, ctx);
            v->rho = 0.0;
            v->er = 0;
        }

        /* (an exactly vanishing factor terminates the series; where a
           denominator vanishes at the same step, as for a = b = -m, the
           forward recurrence gives an indeterminate result: declined) */
        if (_val_is_exact_zero(u, &C))
        {
            if (_val_may_contain_zero(v, &C))
            {
                status = GR_UNABLE;
                break;
            }

            status |= _val_add(w, U, N, &C);
            status |= nfloat_set(U->re, w->re, ctx);
            status |= nfloat_set(U->im, w->im, ctx);
            U->rho = w->rho;
            U->er = w->er;
            status |= nfloat_zero(N->re, ctx);
            status |= nfloat_zero(N->im, ctx);
            N->rho = 0.0;
            N->er = 0;
            break;
        }

        /* (a denominator which may vanish: at the last step only the
           next term has the pole, which is then indeterminate; before,
           declined) */
        if (_val_may_contain_zero(v, &C))
        {
            if (k < n - 1)
            {
                status = GR_UNABLE;
                break;
            }
            status |= _val_add(w, U, N, &C);
            status |= nfloat_set(U->re, w->re, ctx);
            status |= nfloat_set(U->im, w->im, ctx);
            U->rho = w->rho;
            U->er = w->er;
            tpole = 1;
            break;
        }

        status |= _val_add(w, U, N, &C);
        status |= _val_mul(U, w, v, &C, t1, t2);
        status |= _val_mul(N, N, u, &C, t1, t2);
        status |= _val_mul(D, D, v, &C, t1, t2);

        if (!(N->rho <= 1e300) || !(U->rho <= 1e300) || !(D->rho <= 1e300))
            status |= GR_UNABLE;
    }

    if (status == GR_SUCCESS)
    {
        acb_init(x);
        acb_init(y);
        status |= _val_get_acb(y, D, &C);
        status |= _val_get_acb(x, U, &C);
        acb_div(s, x, y, prec);
        status |= _val_get_acb(x, N, &C);
        acb_div(t, x, y, prec);
        if (tpole)
            acb_indeterminate(t);
        acb_clear(x);
        acb_clear(y);
    }

    flint_free(V);
    flint_free(data);
    gr_ctx_clear(ctx);

    return status == GR_SUCCESS;
}

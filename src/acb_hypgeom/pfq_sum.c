/*
    Copyright (C) 2014 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "impl.h"

/* With complex parameters, the products of the factors a_i + k in
   rectangular splitting are balls that are multiplied by complex numbers
   at every step: the error boxes are rotated and grow each time (the
   wrapping effect), by a factor |cos(theta)| + |sin(theta)| for a
   rotation by theta = arg(a_i + k), about 1 + |Im(a_i)| / |Re(a_i) + k|.
   Over n terms this is a loss of about
   sum_i |Im(a_i)| log((|Re(a_i)| + n) / (|Re(a_i)| + 1)) nats, which is
   negligible for small parameters and thousands of bits for large ones.
   The choice is made if this exceeds a tenth of the precision.
   Binary splitting and fast multipoint evaluation, with few
   multiplications in sequence, lose much less. */
static double
_pfq_sum_wrap_bits(acb_srcptr a, slong p, acb_srcptr b, slong q, slong n)
{
    double loss = 0.0, re, im;
    slong i;

    for (i = 0; i < p + q; i++)
    {
        const acb_struct * x = (i < p) ? a + i : b + i - p;

        if (arb_is_zero(acb_imagref(x)))
            continue;

        re = fabs(arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR));
        im = fabs(arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR));

        if (!(re < 1e300) || !(im < 1e300))
            return 0.0;

        loss += im * log((re + n) / (re + 1.0));
    }

    /* (in bits; the estimate is an upper bound, about twice what is
       observed) */
    return 0.5 * loss * 1.4426950408889634;
}

/* The forward recurrence in double-double arithmetic with a priori
   error bounds (pfq_sum_dfloat.c): about 106 bits, as accurate as the
   ball arithmetic up to 96 bits; 4 to 6 times faster per term, with a
   fixed cost of the conversions (0.5 us, 1.5 us for complex numbers)
   which some 5 terms recover.  (Its 106 bits less the rounding errors
   of the n terms: see the accuracy of the sum below.) */
#define PFQ_SUM_DFLOAT(n, prec) ((n) >= 6 && (prec) <= 96 \
    && (prec) + 4.0 + 1.3 * log2((double) (n)) <= 106.0)

/* The same in nfloat arithmetic (pfq_sum_nfloat.c), 2 to 3 times faster
   per term than the ball arithmetic up to 256 bits (1.5 to 2.5 for
   complex numbers), less beyond: up to 192 bits, and up to 640 bits with
   full-precision parameters (against binary splitting: 0.2 to 0.5 of
   its time at 333 and 448 bits, 0.4 to 0.9 at 512 and 576); with short
   parameters, rectangular splitting is faster from 256 bits.  From 65
   bits where the double-double recurrence does not reach the precision
   (at 88 to 96 bits with many terms): 0F1 with 200 terms at 96 bits had
   taken binary splitting, 56 against 21 us.) */
#define PFQ_SUM_NFLOAT(n, prec, shortpar) ((n) >= 6 && (prec) > 64 \
    && ((prec) <= 192 || ((prec) <= 640 && !(shortpar))))

/* Baby-step giant-step in the value domain (pfq_sum_bgs.c), with
   full-precision parameters: faster than the nfloat forward recurrence
   from about 1000 terms at 333 bits and 200 at 640 bits, and than binary
   splitting and pfq_sum_fme from about 70 terms at 1000 bits and 30 from
   2000 bits; against pfq_sum_fme a median 0.62 of the time (except 2F0
   with few terms) and more accurate. pfq_sum_fme remains for the input
   it declines (imprecise input, more than 8 parameters, poles). With
   short parameters, rectangular splitting and binary
   splitting remain about as fast, except where the wrapping effect calls
   for binary splitting or fme. */
static int
_pfq_sum_bgs_ok(slong n, slong q, slong prec)
{
    double r;

    /* (for q = 0, below some 60 terms the fixed costs of the doubling
       do not pay: 2F0 with 30 terms at 10^4 to 10^5 bits takes 1.3 to
       1.7 times as long as pfq_sum_fme) */
    if (prec < 256 || n < ((q == 0) ? 60 : 30))
        return 0;

    r = 640.0 / prec;
    return n >= 30 + 160 * r * r * r;
}

/* where rectangular splitting would lose bits to the wrapping effect:
   against binary splitting with short complex parameters, baby-step
   giant-step takes 0.67 to 0.85 of the time with 100 terms and 0.3 to 0.4
   with 800 for z^k / (b)_k (b = 1 + 31i to 6 + 1001i, complex z ~ 94 to
   940, 256 to 1024 bits), and 0.85 to 0.94 with 200 terms, 0.55 to 0.6
   with 800 for 1F1(s, s + 1, -z) and 0F1(b, 1); binary splitting had
   been taken below the bounds of _pfq_sum_bgs_ok (2530 terms at 256
   bits), and the series of Gamma(1 + 200i, 100 pi e^(1.5i)) at 352 to
   384 bits took 1.5 ms against 0.32 ms at 416 bits */
static int
_pfq_sum_bgs_complex_ok(slong n, slong prec)
{
    if (prec <= 1024)
        return n >= 150;
    if (prec <= 2048)
        return n >= 300;
    return n >= 300 + 0.75 * (prec - 2048);
}


static int
_pfq_sum_bgs_wraps_ok(slong n, slong p, slong q, slong prec)
{
    if (_pfq_sum_bgs_ok(n, q, prec))
        return 1;
    return prec >= 128 && p + q <= 3 && q >= 1 && n >= ((p + q <= 1) ? 100 : 200);
}

static int
_pfq_short_params(acb_srcptr a, slong p, acb_srcptr b, slong q, slong prec)
{
    return _acb_vec_bits(a, p) * p + _acb_vec_bits(b, q) * q + 10 < prec / 2;
}

/* The accuracy of the sum: s and t with an error of at most about
   2^-prec max_k |t_k| (beyond the propagated radii of the input), the
   kernels taking the guard bits they need.  dfloat, nfloat and bgs
   have their own (2 to 3 bits lost, at most about 10); the ball kernels
   lose about 1.3 log2(n) bits to the rounding of the terms and their
   sum (measured over 2800 random 0F1, 1F1, 2F1, 1F2, 2F0 from 64 to
   4096 bits: forward, rectangular and binary splitting with real data,
   median 5 to 13 and at most 22 bits at n = 1000 to 3000),
   rectangular splitting and the forward recurrence also to the
   wrapping effect of complex parameters (see _pfq_sum_wrap_bits; up to
   74 bits at n ~ 3000), and fast multipoint evaluation about sqrt(n) on
   top (64 bits at n ~ 1000, 166 at 10^4).  The guard bits for the ball
   kernels: */
#define PFQ_KERNEL_FORWARD 0
#define PFQ_KERNEL_RS 1
#define PFQ_KERNEL_BS 2
#define PFQ_KERNEL_FME 3

static slong
_pfq_ball_guard(int kernel, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong n, slong prec)
{
    double g = 4.0 + 1.3 * log2((double) n + 1.0);

    if (kernel == PFQ_KERNEL_RS || kernel == PFQ_KERNEL_FORWARD)
    {
        g += fmin(_pfq_sum_wrap_bits(a, p, b, q, n), (double) prec);
        if (!arb_is_zero(acb_imagref(z)))
            g += log2((double) n + 1.0);
    }
    else if (kernel == PFQ_KERNEL_FME)
    {
        g += sqrt((double) n);
    }

    return (slong) g;
}

/* (the guard bits of the kernels with their own: nfloat and bgs lose 2 to
   3 bits as a rule, up to about log2(n) - 1 for thousands of terms) */
#define PFQ_OWN_GUARD(n) FLINT_MAX(0, (slong) log2((double) (n) + 1.0) - 3)

/* The spread log2(max |c + k| / min |c + k|) over 0 <= k < n of the
   factors of the parameters (doubles; a factor vanishing exactly, where
   the series terminates, is not counted).  The value-domain extension of
   bgs carries an error relative to the largest node value, so that a
   factor which comes close to zero inside the range costs it several
   times the spread: sum z^k / (b)_k, b = -530.125 + 3.5625i, z = 49.125,
   n = 624 (spread 7.2 bits) lost 34 bits at 256 to 1024 bits, b = -585.125
   + 1.4375i, z = 13.26, n = 676 (spread 8.7) 62 bits at 512 to 2048. */
static double
_pfq_factor_spread(acb_srcptr a, slong p, acb_srcptr b, slong q, slong n)
{
    double sp = 0.0, re, im, lo, hi, k;
    slong i;

    for (i = 0; i < p + q; i++)
    {
        const acb_struct * x = (i < p) ? a + i : b + i - p;

        re = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
        im = arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR);
        if (!(fabs(re) < 1e15) || !(fabs(im) < 1e15))
            continue;

        k = floor(-re + 0.5);
        k = FLINT_MAX(k, 0.0);
        k = FLINT_MIN(k, (double) (n - 1));
        lo = hypot(re + k, im);
        hi = FLINT_MAX(hypot(re, im), hypot(re + n - 1, im));
        if (lo == 0.0)
            continue;
        if (hi > lo)
            sp += log2(hi / lo);
    }

    return sp;
}

static int
_pfq_bgs(acb_t s, acb_t t, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong n, slong prec)
{
    slong g = PFQ_OWN_GUARD(n);
    double sp = _pfq_factor_spread(a, p, b, q, n);

    /* (see _pfq_factor_spread; declining beyond some spread sent the sum
       to kernels which lost more: fme 85 bits for a factor within 4e-6
       of zero) */
    g += (slong) FLINT_MIN(8.0 * sp, (double) prec);
    if (!_acb_hypgeom_pfq_sum_bgs(s, t, a, p, b, q, z, n, prec + g))
        return 0;
    if (g != 0)
    {
        acb_set_round(s, s, prec);
        acb_set_round(t, t, prec);
    }
    return 1;
}

/* (nfloat takes its guard bits itself: bits(n) + 4, rounded up to a limb) */
static int
_pfq_nfloat(acb_t s, acb_t t, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong n, slong prec)
{
    return _acb_hypgeom_pfq_sum_nfloat(s, t, a, p, b, q, z, n, prec);
}

static void
_pfq_ball_sum(int kernel, acb_t s, acb_t t, acb_srcptr a, slong p,
    acb_srcptr b, slong q, const acb_t z, const acb_t zinv, slong n, slong prec)
{
    slong wp = prec + _pfq_ball_guard(kernel, a, p, b, q, z, n, prec);

    if (kernel == PFQ_KERNEL_FORWARD)
        acb_hypgeom_pfq_sum_forward(s, t, a, p, b, q, z, n, wp);
    else if (kernel == PFQ_KERNEL_RS)
        acb_hypgeom_pfq_sum_rs(s, t, a, p, b, q, z, n, wp);
    else if (kernel == PFQ_KERNEL_FME)
        acb_hypgeom_pfq_sum_fme(s, t, a, p, b, q, z, n, wp);
    else if (zinv != NULL)
        acb_hypgeom_pfq_sum_bs_invz(s, t, a, p, b, q, zinv, n, wp);
    else
        acb_hypgeom_pfq_sum_bs(s, t, a, p, b, q, z, n, wp);

    acb_set_round(s, s, prec);
    acb_set_round(t, t, prec);
}

/* The choice of the kernel, one for both entry points.  The plan holds
   what the choice depends on, computed once; a kernel that declines its
   input (dfloat, nfloat and bgs may) is marked and the choice made again
   without it. */
#define PFQ_KERNEL_DFLOAT 4
#define PFQ_KERNEL_NFLOAT 5
#define PFQ_KERNEL_BGS 6

typedef struct
{
    slong p;
    slong q;
    slong n;
    slong prec;
    int shortpar;       /* short parameters, from 128 bits */
    int zshort;         /* z (1/z for the sum in 1/z) short: binary splitting */
    int b01complex;     /* p = 0, q = 1 with a complex b */
    int invz;           /* the sum in 1/z (acb_hypgeom_pfq_sum_invz) */
    int rsexact_cz;     /* rational parameters for rs, complex z */
    int rsexact_rz;     /* rational parameters for rs, real z (fixed point) */
    double wrap;        /* _pfq_sum_wrap_bits */
    int rsexact;        /* parameters for the rational rectangular splitting */
}
pfq_sum_plan;

/* fast multipoint evaluation, where bgs is not taken */
#define PFQ_FME_OK(n, prec) ((prec) >= 1500 && (n) >= 30 + 100000 / ((prec) - 1000))

static void
_pfq_sum_plan_init(pfq_sum_plan * P, acb_srcptr a, slong p, acb_srcptr b,
    slong q, const acb_t z, const acb_t zinv, slong n, slong prec)
{
    P->p = p;
    P->q = q;
    P->n = n;
    P->prec = prec;
    P->shortpar = (prec >= 128) && _pfq_short_params(a, p, b, q, prec);
    P->zshort = 0;
    P->wrap = 0.0;
    P->b01complex = (p == 0 && q == 1 && !arb_is_zero(acb_imagref(b)));
    P->invz = (zinv != NULL);
    P->rsexact = _acb_hypgeom_pfq_sum_rs_exact_params(a, p, b, q, n);
    P->rsexact_cz = (prec > 96 && prec <= 192 && n >= 6
        && !arb_is_zero(acb_imagref(z)) && P->rsexact);
    P->rsexact_rz = (prec > 64 && prec <= 448 && n > 8
        && arb_is_zero(acb_imagref(z)) && P->rsexact);

    if (n > 4 && P->shortpar)
    {
        P->zshort = prec >= 256 && acb_bits(zinv != NULL ? zinv : z) < prec * 0.01;
        P->wrap = _pfq_sum_wrap_bits(a, p, b, q, n);
    }
}

#define DECLINED(k) (declined & (1 << (k)))

static int
_pfq_sum_choose(const pfq_sum_plan * P, int declined)
{
    slong n = P->n, p = P->p, q = P->q, prec = P->prec;

    if (!DECLINED(PFQ_KERNEL_DFLOAT) && PFQ_SUM_DFLOAT(n, prec))
        return PFQ_KERNEL_DFLOAT;

    if (!DECLINED(PFQ_KERNEL_BGS) && !P->shortpar && _pfq_sum_bgs_ok(n, q, prec))
        return PFQ_KERNEL_BGS;

    /* (rectangular splitting with rational parameters and a complex z,
       _acb_hypgeom_sum_fmpq_acb_rs: 0.45 to 0.7 of the time of nfloat
       at 128 to 192 bits, 0F1 and 1F1 with 60 to 1500 terms) */
    if (P->rsexact_cz)
        return PFQ_KERNEL_RS;

    /* (likewise with a real z, where rectangular splitting takes the
       fixed-point kernel of arb_hypgeom_sum_fmpq_arb_rs up to 1024 bits,
       see sum_fmpq_arb_fxrs.c; also for the sums in 1/z, the asymptotic
       series 2F0 of K, I and U: K_10.25(200.5), I_10.25(300.5) at 96 and
       128 bits 0.7 to 0.8 of the time of nfloat) */
    if (P->rsexact_rz)
        return PFQ_KERNEL_RS;

    if (!DECLINED(PFQ_KERNEL_NFLOAT) && PFQ_SUM_NFLOAT(n, prec, prec > 192 && P->shortpar))
        return PFQ_KERNEL_NFLOAT;

    if (n > 4 && P->shortpar)
    {
        if (P->zshort)
            return PFQ_KERNEL_BS;

        if (P->wrap > 0.1 * prec + 30.0)
        {
            if (!DECLINED(PFQ_KERNEL_BGS) && _pfq_sum_bgs_wraps_ok(n, p, q, prec))
                return PFQ_KERNEL_BGS;
            if (PFQ_FME_OK(n, prec))
                return PFQ_KERNEL_FME;
            return PFQ_KERNEL_BS;
        }

        /* (short parameters which rectangular splitting cannot take as
           rationals, with up to some 300 terms to 384 bits: nfloat before
           the rules for bgs below, which were measured against
           rectangular splitting; 0F1 with b = 11.25 + 3.5i, 200 terms, 193
           bits: 69 against 135 us by bgs) */
        if (!P->rsexact && !DECLINED(PFQ_KERNEL_NFLOAT) && n >= 6 && n <= 300 && prec <= 384)
            return PFQ_KERNEL_NFLOAT;

        /* (sums of z^k / (b)_k with a complex b and a z of full length,
           as for the incomplete gamma function of complex s: baby-step
           giant-step takes 0.45 to 0.9 of the time of rectangular
           splitting from 200 to 2048 bits from some 100 terms (b = 1.25
           + 1.5i to 1.5 + 30i, z ~ 3 to 1000, real of either sign or
           complex), 0.55 to 0.9 from 4096 to 65536 bits (also for an
           alternating sum with cancellation), and loses no bits to the
           wrapping effect, which cost rectangular splitting 29 bits for b
           = 1.25 + 7i, z ~ 94, and made the series of Gamma(s, z) fall
           short and start again.  Not with a real b, where it takes 1.1
           to 1.5 of the time; not with further parameters, as for 0F1 (b,
           1), 0.85 to 1.4, or for 1F2, 0.7 to 1.1) */
        if (!DECLINED(PFQ_KERNEL_BGS) && P->b01complex && n >= 100)
            return PFQ_KERNEL_BGS;

        /* (likewise with up to three parameters, some complex: from 256
           terms 0.7 to 0.93 of the time of rectangular splitting at 256
           to 1024 bits for 1F1(s, s + 1, -z), the series of Gamma(s, z)
           for complex s and Re(z) < 0, 1.0 to 1.17 from 150 to 200 terms,
           0.97 to 0.99 at 2048 bits from 300 terms, 1.0 with 1000 terms
           at 3000 bits, 1.22 and 1.0 with 1000 and 3000 terms at 4096 bits
           (1.23 with 3000 terms at 8192); rectangular splitting
           loses bits to the wrapping effect of the complex parameters and
           z, 20 to 160 bits more than baby-step giant-step with |z| ~ 30
           to 94 at 256 bits (s = 1 + 1.5i to -1/2 + 30i), 9 to 230 with
           arg z = 2.5 and |z| ~ 9 to 314 at 2048 and 4096 bits: Gamma(1/4
           + 7i, 30 pi e^(2.5i)) at 256 bits lost 54 bits there and took a
           second attempt.  Not for the sums in 1/z, the asymptotic
           series 2F0(a, a - b + 1; -1/z) of U: with complex a it took 1.1
           to 1.55 of the time of rectangular splitting at 512 to 2048
           bits, |z| = 300 to 3000, Im(a) = 3, and as much for Im(a) = 30,
           as accurate to the precision) */
        if (!DECLINED(PFQ_KERNEL_BGS) && p + q <= 3 && !P->invz
            && _pfq_sum_bgs_complex_ok(n, prec) && P->wrap > 0.0)
            return PFQ_KERNEL_BGS;

        /* (short parameters which rectangular splitting cannot take as
           rationals (complex, or inexact real: rs up to 2.1 times the time
           of nfloat): nfloat up to 512 bits; 0F1 with b = 11.25 + 3.5i, 60
           terms, 256 to 512 bits 21 to 38 against 42 to 47 us, as
           accurate; at 768 bits 71 against 50) */
        if (!P->rsexact && !DECLINED(PFQ_KERNEL_NFLOAT) && n >= 6 && prec <= 512)
            return PFQ_KERNEL_NFLOAT;

        return PFQ_KERNEL_RS;
    }

    if (PFQ_FME_OK(n, prec))
        return PFQ_KERNEL_FME;

    /* With inexact complex numbers, prefer binary splitting
       as it reduces the wrapping effect. */
    return (n > 8) ? PFQ_KERNEL_BS : PFQ_KERNEL_FORWARD;
}

static void
_pfq_sum_main(acb_t s, acb_t t, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, const acb_t zinv, slong n, slong prec)
{
    pfq_sum_plan P;
    int k, declined = 0;

    _pfq_sum_plan_init(&P, a, p, b, q, z, zinv, n, prec);

    while (1)
    {
        k = _pfq_sum_choose(&P, declined);

        if (k == PFQ_KERNEL_DFLOAT)
        {
            if (_acb_hypgeom_pfq_sum_dfloat(s, t, a, p, b, q, z, n, prec))
                return;
        }
        else if (k == PFQ_KERNEL_NFLOAT)
        {
            if (_pfq_nfloat(s, t, a, p, b, q, z, n, prec))
                return;
        }
        else if (k == PFQ_KERNEL_BGS)
        {
            if (_pfq_bgs(s, t, a, p, b, q, z, n, prec))
                return;
        }
        else
        {
            _pfq_ball_sum(k, s, t, a, p, b, q, z,
                (k == PFQ_KERNEL_BS) ? zinv : NULL, n, prec);
            return;
        }

        declined |= (1 << k);
    }
}

void
acb_hypgeom_pfq_sum(acb_t s, acb_t t, acb_srcptr a, slong p,
    acb_srcptr b, slong q, const acb_t z, slong n, slong prec)
{
    _pfq_sum_main(s, t, a, p, b, q, z, NULL, n, prec);
}

void
acb_hypgeom_pfq_sum_invz(acb_t s, acb_t t, acb_srcptr a, slong p,
    acb_srcptr b, slong q, const acb_t z, const acb_t zinv, slong n, slong prec)
{
    _pfq_sum_main(s, t, a, p, b, q, z, zinv, n, prec);
}

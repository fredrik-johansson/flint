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
static int
_pfq_sum_wraps(acb_srcptr a, slong p, acb_srcptr b, slong q, slong n, slong prec)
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
            return 0;

        loss += im * log((re + n) / (re + 1.0));
    }

    /* (in bits; the estimate is an upper bound, about twice what is
       observed) */
    return 0.5 * loss * 1.4426950408889634 > 0.1 * prec + 30.0;
}

/* The forward recurrence in double-double arithmetic with a priori
   error bounds (pfq_sum_dfloat.c): about 106 bits, as accurate as the
   ball arithmetic up to 96 bits; 4 to 6 times faster per term, with a
   fixed cost of the conversions (0.5 us, 1.5 us for complex numbers)
   which some 5 terms recover. */
#define PFQ_SUM_DFLOAT(n, prec) ((n) >= 6 && (prec) <= 96)

/* The same in nfloat arithmetic (pfq_sum_nfloat.c), 2 to 3 times faster
   per term than the ball arithmetic up to 256 bits (1.5 to 2.5 for
   complex numbers), less beyond: up to 192 bits, and up to 640 bits with
   full-precision parameters (against binary splitting: 0.2 to 0.5 of
   its time at 333 and 448 bits, 0.4 to 0.9 at 512 and 576); with short
   parameters, rectangular splitting is faster from 256 bits. */
#define PFQ_SUM_NFLOAT(n, prec, shortpar) ((n) >= 6 && (prec) > 96 \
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

static int
_pfq_short_params(acb_srcptr a, slong p, acb_srcptr b, slong q, slong prec)
{
    return _acb_vec_bits(a, p) * p + _acb_vec_bits(b, q) * q + 10 < prec / 2;
}

void
acb_hypgeom_pfq_sum(acb_t s, acb_t t, acb_srcptr a, slong p,
    acb_srcptr b, slong q, const acb_t z, slong n, slong prec)
{
    int shortpar;

    if (PFQ_SUM_DFLOAT(n, prec) && acb_hypgeom_pfq_sum_dfloat(s, t, a, p, b, q, z, n, prec))
        return;

    shortpar = (prec >= 128) && _pfq_short_params(a, p, b, q, prec);

    if (!shortpar && _pfq_sum_bgs_ok(n, q, prec)
        && acb_hypgeom_pfq_sum_bgs(s, t, a, p, b, q, z, n, prec))
        return;

    if (PFQ_SUM_NFLOAT(n, prec, prec > 192 && shortpar)
        && acb_hypgeom_pfq_sum_nfloat(s, t, a, p, b, q, z, n, prec))
        return;

    if (n > 4 && shortpar)
    {
        if (prec >= 256 && acb_bits(z) < prec * 0.01)
            acb_hypgeom_pfq_sum_bs(s, t, a, p, b, q, z, n, prec);
        else if (_pfq_sum_wraps(a, p, b, q, n, prec))
        {
            if (_pfq_sum_bgs_ok(n, q, prec) && acb_hypgeom_pfq_sum_bgs(s, t, a, p, b, q, z, n, prec))
                return;
            else if (prec >= 1500 && n >= 30 + 100000 / (prec - 1000))
                acb_hypgeom_pfq_sum_fme(s, t, a, p, b, q, z, n, prec);
            else
                acb_hypgeom_pfq_sum_bs(s, t, a, p, b, q, z, n, prec);
        }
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
        else if (p == 0 && q == 1 && n >= 100
                    && !arb_is_zero(acb_imagref(b))
                    && acb_hypgeom_pfq_sum_bgs(s, t, a, p, b, q, z, n, prec))
            return;
        else
            acb_hypgeom_pfq_sum_rs(s, t, a, p, b, q, z, n, prec);
    }
    else if (prec >= 1500 && n >= 30 + 100000 / (prec - 1000))
    {
        acb_hypgeom_pfq_sum_fme(s, t, a, p, b, q, z, n, prec);
    }
    else
    {
        /* With inexact complex numbers, prefer binary splitting
           as it reduces the wrapping effect. */
        if (n > 8)
            acb_hypgeom_pfq_sum_bs(s, t, a, p, b, q, z, n, prec);
        else
            acb_hypgeom_pfq_sum_forward(s, t, a, p, b, q, z, n, prec);
    }
}

void
acb_hypgeom_pfq_sum_invz(acb_t s, acb_t t, acb_srcptr a, slong p,
    acb_srcptr b, slong q, const acb_t z, const acb_t zinv, slong n, slong prec)
{
    int shortpar;

    if (PFQ_SUM_DFLOAT(n, prec) && acb_hypgeom_pfq_sum_dfloat(s, t, a, p, b, q, z, n, prec))
        return;

    shortpar = (prec >= 128) && _pfq_short_params(a, p, b, q, prec);

    if (!shortpar && _pfq_sum_bgs_ok(n, q, prec)
        && acb_hypgeom_pfq_sum_bgs(s, t, a, p, b, q, z, n, prec))
        return;

    if (PFQ_SUM_NFLOAT(n, prec, prec > 192 && shortpar)
        && acb_hypgeom_pfq_sum_nfloat(s, t, a, p, b, q, z, n, prec))
        return;

    if (n > 4 && shortpar)
    {
        if (prec >= 256 && acb_bits(zinv) < prec * 0.01)
            acb_hypgeom_pfq_sum_bs_invz(s, t, a, p, b, q, zinv, n, prec);
        else if (_pfq_sum_wraps(a, p, b, q, n, prec))
        {
            if (_pfq_sum_bgs_ok(n, q, prec) && acb_hypgeom_pfq_sum_bgs(s, t, a, p, b, q, z, n, prec))
                return;
            else if (prec >= 1500 && n >= 30 + 100000 / (prec - 1000))
                acb_hypgeom_pfq_sum_fme(s, t, a, p, b, q, z, n, prec);
            else
                acb_hypgeom_pfq_sum_bs_invz(s, t, a, p, b, q, zinv, n, prec);
        }
        else
            acb_hypgeom_pfq_sum_rs(s, t, a, p, b, q, z, n, prec);
    }
    else if (prec >= 1500 && n >= 30 + 100000 / (prec - 1000))
    {
        acb_hypgeom_pfq_sum_fme(s, t, a, p, b, q, z, n, prec);
    }
    else
    {
        /* With inexact complex numbers, binary splitting
           as it reduces the wrapping effect. */
        if (n > 8)
            acb_hypgeom_pfq_sum_bs_invz(s, t, a, p, b, q, zinv, n, prec);
        else
            acb_hypgeom_pfq_sum_forward(s, t, a, p, b, q, z, n, prec);
    }
}

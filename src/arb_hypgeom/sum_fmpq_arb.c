/*
    Copyright (C) 2021 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpq.h"
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/* Binary splitting against the rectangular splitting (the fixed-point
   kernel) where the terms add few bits to the numbers of binary
   splitting, t = bits(z) + sum_i log2(den_i (|p_i| + N)) over the
   parameters p_i, against the bits f = log2 max(|A(N)|, |B(N)|) of the
   integer factors of the term ratio (A(k) = prod_i (num_i + k den_i)
   over the a_i, B(k) over the b_j), which shorten the word-size groups
   of the rectangular splitting: t < prec^0.77 f^0.8 / 220.  With the
   number of terms of the convergent series (0F1(45/4; z), z^k (1/3)_k /
   ((7/2)_k k!), z^k / (3/2)_k and z^k (1/4)_k / ((5/6)_k (4/3)_k k!),
   |z| = 2^-10 to 300, z of 8 to 2048 bits, 4096 to 131072 bits, 344
   cases), within 24 % of the faster one and 0.5 % above it on average;
   the former rule, bits(z) <= prec / 1000 from 8192 bits, took up to 2.8
   times as long (binary splitting with z of 134 bits at 131072 bits)
   and 5 % above the faster on average.  (The ratio of the costs
   follows t and f rather than the total N t: both sums grow about
   linearly in N.) */
static int
_arb_hypgeom_sum_fmpq_bs_preferred(const fmpq * a, slong alen, const fmpq * b, slong blen,
    const arb_t z, slong N, slong prec)
{
    double t, fa = 0.0, fb = 0.0, u;
    slong i;

    if (prec < 2048)
        return 0;

    t = (double) arb_bits(z);
    for (i = 0; i < alen + blen; i++)
    {
        const fmpq * c = (i < alen) ? a + i : b + (i - alen);
        t += fmpz_bits(fmpq_denref(c)) + log2(fabs(fmpq_get_d(c)) + (double) N);
        u = log2(fabs(fmpz_get_d(fmpq_numref(c))) + (double) N * fmpz_get_d(fmpq_denref(c)));
        if (i < alen)
            fa += u;
        else
            fb += u;
    }

    return t < pow((double) prec, 0.77) * pow(FLINT_MAX(FLINT_MAX(fa, fb), 1.0), 0.8) / 220.0;
}

void
arb_hypgeom_sum_fmpq_arb(arb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen, const arb_t z, int reciprocal, slong N, slong prec)
{
    if (N <= 2 || (prec <= 1024 && N <= 8) || (prec <= 4096 && N <= 4))
        arb_hypgeom_sum_fmpq_arb_forward(res, a, alen, b, blen, z, reciprocal, N, prec);
    else if (_arb_hypgeom_sum_fmpq_bs_preferred(a, alen, b, blen, z, N, prec))
        arb_hypgeom_sum_fmpq_arb_bs(res, a, alen, b, blen, z, reciprocal, N, prec);
    else
        arb_hypgeom_sum_fmpq_arb_rs(res, a, alen, b, blen, z, reciprocal, N, prec);
}

/* (sums with the same w up to sign, as the pairs of series in the
   Bessel and Airy functions: the powers of w computed once) */
void
_arb_hypgeom_sum_fmpq_arb_multi(arb_ptr res, slong count,
    const fmpq * const * a, const slong * alen, const fmpq * const * b, const slong * blen,
    const int * negs, const arb_t z, int reciprocal, const slong * N, slong prec)
{
    slong c;
    int together = (count >= 2);
    arb_t mz;

    for (c = 0; c < count && together; c++)
        if (N[c] <= 8 || _arb_hypgeom_sum_fmpq_bs_preferred(a[c], alen[c], b[c], blen[c], z, N[c], prec))
            together = 0;

    if (together && _arb_hypgeom_sum_fmpq_arb_fxrs_multi(res, count, a, alen, b, blen, negs, z, reciprocal, N, prec))
        return;

    arb_init(mz);
    arb_neg(mz, z);
    for (c = 0; c < count; c++)
        arb_hypgeom_sum_fmpq_arb(res + c, a[c], alen[c], b[c], blen[c],
            (negs != NULL && negs[c]) ? mz : z, reciprocal, N[c], prec);
    arb_clear(mz);
}

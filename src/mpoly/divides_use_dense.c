/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpoly.h"

/*
    Whether to divide A by B with a dense (Kronecker) algorithm rather
    than with a heap. The dense cost is proportional to the dense size of
    A, the product of its degrees plus one; the heap cost to |Q| |B|. The
    size of the quotient is estimated by giving Q the density of B in its
    own box of degrees, and is at least |A| / |B|. The caller gives the
    cost of a dense coefficient in heap products, dense_cost, which grows
    with the size of the coefficients: timings put it at about 0.3 + 0.04 b
    for nmod_mpoly with a b-bit modulus and 0.3 + 0.06 b for fmpz_mod_mpoly.
*/
int
mpoly_divides_use_dense(const ulong * Adegs, const ulong * Bdegs, slong nvars,
                    slong Alen, slong Blen, double dense_cost, double max_dense_size)
{
    double dA = 1.0, dB = 1.0, dQ = 1.0, Qlen;
    slong i;

    if (nvars < 1 || Alen < 1 || Blen < 1)
        return 0;

    for (i = 0; i < nvars; i++)
    {
        if (Bdegs[i] > Adegs[i])
            return 0;

        dA *= (double) Adegs[i] + 1.0;
        dB *= (double) Bdegs[i] + 1.0;
        dQ *= (double) (Adegs[i] - Bdegs[i]) + 1.0;
    }

    /* memory: the dense algorithm holds dA coefficients, the heap about
       |A| + |Q| terms */
    if (!(dA < max_dense_size) || dA > 16.0 * (double) Alen)
        return 0;

    Qlen = (double) Blen * dQ / dB;
    Qlen = FLINT_MAX(Qlen, (double) Alen / (double) Blen);

    return dense_cost * dA < Qlen * (double) Blen;
}

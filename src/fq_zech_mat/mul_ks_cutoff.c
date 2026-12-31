/*
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "fq_zech.h"
#include "fq_zech_mat.h"

/* The classical product (dot products by Zech logarithms) is faster than
   Kronecker substitution, which packs coefficients of about 2 log2(p) +
   log2(n) bits, below dimensions of about 4 times the packed bits per
   entry; e.g. over GF(2^10) KS was 7 to 13 times slower at 30 to 100,
   and over GF(65521) faster from about 120, Dec 2026. */
int FQ_ZECH_MAT_MUL_KS_CUTOFF(slong r, slong c, const fq_zech_ctx_t ctx)
{
    slong n = FLINT_MIN(r, c);
    slong d = fq_zech_ctx_degree(ctx);
    slong pbits = FLINT_BIT_COUNT(fq_zech_ctx_prime(ctx));

    return n > 4 * d * (2 * pbits + FLINT_BIT_COUNT(n));
}

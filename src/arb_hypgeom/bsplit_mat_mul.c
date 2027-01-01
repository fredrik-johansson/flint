/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_mat.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/* the classical product, skipping zero entries (the leaf matrices of the
   recurrences are sparse, and so are the products low in the tree) */
static void
_fmpz_mat_mul_sparse(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B)
{
    slong i, j, k, n = fmpz_mat_ncols(A);

    for (i = 0; i < fmpz_mat_nrows(A); i++)
        for (j = 0; j < fmpz_mat_ncols(B); j++)
        {
            fmpz * c = fmpz_mat_entry(C, i, j);
            fmpz_zero(c);
            for (k = 0; k < n; k++)
            {
                const fmpz * x = fmpz_mat_entry(A, i, k);
                const fmpz * y = fmpz_mat_entry(B, k, j);
                if (!fmpz_is_zero(x) && !fmpz_is_zero(y))
                    fmpz_addmul(c, x, y);
            }
        }
}

void
_arb_hypgeom_bsplit_mat_mul(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B, int sparse)
{
    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(A)), FLINT_ABS(fmpz_mat_max_bits(B))) >= ARB_HYPGEOM_BSPLIT_FFT_BITS
        && fmpz_mat_mul_fft_small(C, A, B))
        return;

    if (sparse)
        _fmpz_mat_mul_sparse(C, A, B);
    else
        fmpz_mat_mul(C, A, B);
}

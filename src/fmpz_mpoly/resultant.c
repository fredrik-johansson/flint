/*
    Copyright (C) 2021 Daniel Schultz
    Copyright (C) 2026 Mael Hostettler

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpz.h"
#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "nmod_mpoly.h"
#include "gr_mpoly.h"

/* A sparse input expands into a box far larger than itself. Below
   BIVARIATE_FREE_AREA entries that does not matter, the box being small
   whatever the input; above it the box may exceed the input by at most
   BIVARIATE_MAX_EXPANSION, so that a few terms of high degree are left to the
   sparse algorithm rather than materialised. */
#define BIVARIATE_FREE_AREA 8388608.0       /* 2^23 */
#define BIVARIATE_MAX_EXPANSION 64.0

/* Two polynomials of only a few terms each have a resultant the subresultant
   PRS finds almost at once, and at low degree the dense algorithm cannot make
   back the cost of the whole box. Measured over Z at degree 8, four terms
   each: three to a hundred times slower, at every coefficient size from 32 to
   10000 bits. From BIVARIATE_MIN_AREA in the degrees up it wins again, the
   PRS by then paying for the degrees whether or not the coefficients are
   there. */
#define BIVARIATE_MIN_TERMS 5
#define BIVARIATE_MIN_AREA 256

/* With two or more variables packed into t, the subresultant PRS runs over a
   polynomial ring in several variables, where it pays for the terms the
   pseudo-remainders fill in and for the growth of their coefficients.
   Measured on 3 to 5 variables at 32 and 1000 bits, the dense algorithm is
   ahead when both inputs have at least KRONECKER_MIN_TERMS terms and

      (T^2/KRONECKER_TERMS_SCALE)^(L - 2) >= exp(KRONECKER_LOG_BASE),

   T being the smaller number of terms and L the smaller length in y, the
   number of points hardly mattering against the coefficient growth of the
   PRS. Linear inputs in y (L = 2) are a single step and stay with the PRS.

   That was measured on inputs dense in a box, whose resultant fills its own
   box. The resultant of inputs dense in total degree only fills the part of
   its box within the bound on its total degree, about half of it with two
   variables packed and a sixth with three, which the PRS does not pay for
   and the dense algorithm does; as over nmod, the left-hand side is lowered
   by KRONECKER_FILL_POWER log(nterms/npoints), where nterms counts the
   monomials of that part. Over box inputs, and over inputs dense in total
   degree or structured as in implicitisation, integration and composed
   sums, this rule loses at most a factor 4.6 on an input taking a tenth of
   a millisecond and 2.7 above that, where the rule without that term lost
   up to a factor 50. */
#define KRONECKER_MIN_TERMS 4
#define KRONECKER_TERMS_SCALE 6.0
#define KRONECKER_LOG_BASE 8.0
#define KRONECKER_FILL_POWER 16.0

/* Whether the dense algorithm is expected to be faster than the subresultant
   PRS on the univariate forms, for inputs of Alen and Blen terms packed as
   described by K. */
int
_fmpz_mpoly_resultant_kronecker_cutoff(const mpoly_resultant_kronecker_t K,
                                       slong Alen, slong Blen)
{
    double areaA = (double) K->lenA * K->tlenA;
    double areaB = (double) K->lenB * K->tlenB;

    if (areaA > BIVARIATE_FREE_AREA && areaA > BIVARIATE_MAX_EXPANSION * Alen)
        return 0;

    if (areaB > BIVARIATE_FREE_AREA && areaB > BIVARIATE_MAX_EXPANSION * Blen)
        return 0;

    if (K->nused >= 2)
    {
        double T = FLINT_MIN(Alen, Blen);
        slong L = FLINT_MIN(K->lenA, K->lenB);

        if (T < KRONECKER_MIN_TERMS)
            return 0;

        return (L - 2)*log(T*T/KRONECKER_TERMS_SCALE)
                + KRONECKER_FILL_POWER*log(K->nterms/K->npoints) >=
                                                     KRONECKER_LOG_BASE;
    }

    if (FLINT_MIN(Alen, Blen) < BIVARIATE_MIN_TERMS &&
            K->lenA * K->lenB < BIVARIATE_MIN_AREA)
        return 0;

    return n_bpoly_mod_resultant_cutoff(FLINT_MAX(K->lenA, K->lenB),
                            FLINT_MIN(K->lenA, K->lenB), (slong) K->npoints);
}

/* R = the result of op over the ring view, R possibly aliasing an input */
#define FMPZ_WRAP(op) \
    gr_ctx_t cctx; \
    gr_mpoly_ctx_t gctx; \
    gr_mpoly_t a, b, r; \
    int status; \
    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx); \
    _gr_mpoly_shallow_from_fmpz_mpoly(a, A, gctx); \
    _gr_mpoly_shallow_from_fmpz_mpoly(b, B, gctx); \
    gr_mpoly_init(r, gctx); \
    status = op(r, a, b, var, gctx); \
    if (status == GR_SUCCESS) \
        _gr_mpoly_swap_fmpz_mpoly(r, R, gctx); \
    gr_mpoly_clear(r, gctx); \
    return status == GR_SUCCESS;

int fmpz_mpoly_resultant_kronecker(fmpz_mpoly_t R, const fmpz_mpoly_t A,
           const fmpz_mpoly_t B, slong var, const fmpz_mpoly_ctx_t ctx)
{
    FMPZ_WRAP(gr_mpoly_resultant_kronecker)
}

int fmpz_mpoly_resultant(fmpz_mpoly_t R, const fmpz_mpoly_t A,
                   const fmpz_mpoly_t B, slong var, const fmpz_mpoly_ctx_t ctx)
{
    FMPZ_WRAP(gr_mpoly_resultant)
}

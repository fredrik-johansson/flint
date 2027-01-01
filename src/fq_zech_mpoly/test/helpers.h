/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Shared by the fq_zech_mpoly tests: random contexts and polynomials, and
   the same polynomials over fq_nmod_mpoly, whose results are the reference
   (most fq_zech_mpoly functions are wrappers of gr_mpoly, which has its
   own tests, so these need few iterations). */

#ifndef FQ_ZECH_MPOLY_TEST_HELPERS_H
#define FQ_ZECH_MPOLY_TEST_HELPERS_H

#include "test_helpers.h"
#include "fq_nmod.h"
#include "fq_zech.h"
#include "mpoly.h"
#include "fq_nmod_mpoly.h"
#include "fq_zech_mpoly.h"

/* a random field of at most 2^12 elements and 1 to maxvars variables */
static void
_zech_ctx_rand(fq_zech_mpoly_ctx_t ctx, flint_rand_t state, slong maxvars)
{
    ulong primes[] = {2, 3, 5, 7, 11, 101, 257, 4093};
    slong maxdeg[] = {12, 7, 5, 4, 3, 1, 1, 1};
    slong k = n_randint(state, 8);

    fq_zech_mpoly_ctx_init_deg(ctx, 1 + n_randint(state, maxvars),
        mpoly_ordering_randtest(state), primes[k], 1 + n_randint(state, maxdeg[k]));
}

/* the fq_nmod_mpoly context with the same monomials and field, shallow
   (not to be cleared) */
static void
_zech_nctx(fq_nmod_mpoly_ctx_t nctx, const fq_zech_mpoly_ctx_t ctx)
{
    *nctx->minfo = *ctx->minfo;
    *nctx->fqctx = *ctx->fqctx->fq_nmod_ctx;
}

/* up to len terms, exponents below expbound, sometimes with a larger bit
   count than needed */
static void
_zech_rand(fq_zech_mpoly_t A, flint_rand_t state, slong len, ulong expbound,
                                                const fq_zech_mpoly_ctx_t ctx)
{
    fq_nmod_mpoly_ctx_t nctx;
    fq_nmod_mpoly_t T;

    _zech_nctx(nctx, ctx);
    fq_nmod_mpoly_init(T, nctx);
    fq_nmod_mpoly_randtest_bound(T, state, len, expbound, nctx);
    if (n_randint(state, 4) == 0)
        fq_nmod_mpoly_repack_bits_inplace(T, mpoly_fix_bits(T->bits + n_randint(state, FLINT_BITS), nctx->minfo), nctx);
    _fq_zech_mpoly_set_fq_nmod_mpoly(A, ctx, T, nctx);
    fq_nmod_mpoly_clear(T, nctx);
}

static ulong
_zech_expbound(flint_rand_t state)
{
    return n_randint(state, 6) ? 1 + n_randint(state, 8) : 1 + n_randint(state, 1000);
}

/* A over fq_zech equals B over fq_nmod */
static int
_zech_equal_nmod(const fq_zech_mpoly_t A, const fq_zech_mpoly_ctx_t ctx,
                        const fq_nmod_mpoly_t B, const fq_nmod_mpoly_ctx_t nctx)
{
    fq_zech_mpoly_t T;
    int eq;

    fq_zech_mpoly_init(T, ctx);
    _fq_zech_mpoly_set_fq_nmod_mpoly(T, ctx, B, nctx);
    eq = fq_zech_mpoly_equal(A, T, ctx);
    fq_zech_mpoly_clear(T, ctx);

    return eq;
}

#define ZECH_CHECK(cond, what)                                              \
    do {                                                                    \
        if (!(cond))                                                        \
        {                                                                   \
            flint_printf("FAIL: %s\n", what);                               \
            flint_abort();                                                  \
        }                                                                   \
    } while (0)

#endif

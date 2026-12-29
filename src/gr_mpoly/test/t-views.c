/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "fmpz_mod.h"
#include "nmod_mpoly.h"
#include "fmpz_mpoly.h"
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

/* Context views of typed contexts, the typed contexts embedded by
   gr_mpoly_ctx_init, and the fmpz_mpoly layout conversion. */

#define VIEW_FAIL(msg)                          \
    do {                                        \
        flint_printf("FAIL: %s\n", msg);        \
        flint_abort();                          \
    } while (0)

static void
_views_nmod(flint_rand_t state)
{
    nmod_mpoly_ctx_t tctx;
    gr_ctx_t cctx, cctx2;
    gr_mpoly_ctx_t ctx, ctx2;
    nmod_mpoly_t A, B, C, D;
    slong len = n_randint(state, 40);
    flint_bitcnt_t ebits = 1 + n_randint(state, n_randint(state, 8) ? 10 : 200);

    nmod_mpoly_ctx_init_rand(tctx, state, 6, n_randtest_not_zero(state));
    _gr_mpoly_ctx_view_nmod_mpoly(ctx, cctx, tctx);

    if (GR_MPOLY_MCTX(ctx) != tctx->minfo || GR_MPOLY_NVARS(ctx) != tctx->minfo->nvars)
        VIEW_FAIL("nmod view context");

    nmod_mpoly_init(A, tctx);
    nmod_mpoly_init(B, tctx);
    nmod_mpoly_init(C, tctx);
    nmod_mpoly_init(D, tctx);

    nmod_mpoly_randtest_bits(B, state, len, ebits, tctx);
    nmod_mpoly_randtest_bits(C, state, len, ebits, tctx);

    /* generic code on the typed polynomials, cast */
    nmod_mpoly_mul(A, B, C, tctx);
    GR_MUST_SUCCEED(gr_mpoly_mul_heap((gr_mpoly_struct *) D, (gr_mpoly_struct *) B, (gr_mpoly_struct *) C, ctx));
    nmod_mpoly_assert_canonical(D, tctx);
    if (!nmod_mpoly_equal(A, D, tctx))
        VIEW_FAIL("nmod view mul");

    nmod_mpoly_add(A, B, C, tctx);
    GR_MUST_SUCCEED(gr_mpoly_add((gr_mpoly_struct *) D, (gr_mpoly_struct *) B, (gr_mpoly_struct *) C, ctx));
    nmod_mpoly_assert_canonical(D, tctx);
    if (!nmod_mpoly_equal(A, D, tctx))
        VIEW_FAIL("nmod view add");

    /* the context made by gr_mpoly_ctx_init embeds the modulus */
    gr_ctx_init_nmod(cctx2, tctx->mod.n);
    gr_mpoly_ctx_init(ctx2, cctx2, tctx->minfo->nvars, tctx->minfo->ord);
    if (((const nmod_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx2))->mod.n != tctx->mod.n ||
        ((const nmod_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx2))->mod.ninv != tctx->mod.ninv)
        VIEW_FAIL("nmod embedded context");

    /* typed code through the embedded context */
    nmod_mpoly_mul(A, B, C, tctx);
    nmod_mpoly_mul(D, B, C, (const nmod_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx2));
    if (!nmod_mpoly_equal(A, D, tctx))
        VIEW_FAIL("nmod embedded context mul");

    gr_mpoly_ctx_clear(ctx2);
    gr_ctx_clear(cctx2);

    nmod_mpoly_clear(A, tctx);
    nmod_mpoly_clear(B, tctx);
    nmod_mpoly_clear(C, tctx);
    nmod_mpoly_clear(D, tctx);
    nmod_mpoly_ctx_clear(tctx);
}

static void
_views_fmpz_mod(flint_rand_t state)
{
    fmpz_mod_mpoly_ctx_t tctx;
    gr_ctx_t cctx, cctx2;
    gr_mpoly_ctx_t ctx, ctx2;
    fmpz_mod_mpoly_t A, B, C, D;
    slong len = n_randint(state, 40);
    flint_bitcnt_t ebits = 1 + n_randint(state, n_randint(state, 8) ? 10 : 200);

    fmpz_mod_mpoly_ctx_init_rand_bits(tctx, state, 6, 2 + n_randint(state, 200));
    _gr_mpoly_ctx_view_fmpz_mod_mpoly(ctx, cctx, tctx);

    if (GR_MPOLY_MCTX(ctx) != tctx->minfo)
        VIEW_FAIL("fmpz_mod view context");

    fmpz_mod_mpoly_init(A, tctx);
    fmpz_mod_mpoly_init(B, tctx);
    fmpz_mod_mpoly_init(C, tctx);
    fmpz_mod_mpoly_init(D, tctx);

    fmpz_mod_mpoly_randtest_bits(B, state, len, ebits, tctx);
    fmpz_mod_mpoly_randtest_bits(C, state, len, ebits, tctx);

    fmpz_mod_mpoly_mul(A, B, C, tctx);
    GR_MUST_SUCCEED(gr_mpoly_mul_heap((gr_mpoly_struct *) D, (gr_mpoly_struct *) B, (gr_mpoly_struct *) C, ctx));
    fmpz_mod_mpoly_assert_canonical(D, tctx);
    if (!fmpz_mod_mpoly_equal(A, D, tctx))
        VIEW_FAIL("fmpz_mod view mul");

    gr_ctx_init_fmpz_mod(cctx2, fmpz_mod_ctx_modulus(tctx->ffinfo));
    gr_mpoly_ctx_init(ctx2, cctx2, tctx->minfo->nvars, tctx->minfo->ord);
    if (!fmpz_equal(fmpz_mod_ctx_modulus(((const fmpz_mod_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx2))->ffinfo),
                    fmpz_mod_ctx_modulus(tctx->ffinfo)))
        VIEW_FAIL("fmpz_mod embedded context");

    fmpz_mod_mpoly_mul(D, B, C, (const fmpz_mod_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx2));
    if (!fmpz_mod_mpoly_equal(A, D, tctx))
        VIEW_FAIL("fmpz_mod embedded context mul");

    gr_mpoly_ctx_clear(ctx2);
    gr_ctx_clear(cctx2);

    fmpz_mod_mpoly_clear(A, tctx);
    fmpz_mod_mpoly_clear(B, tctx);
    fmpz_mod_mpoly_clear(C, tctx);
    fmpz_mod_mpoly_clear(D, tctx);
    fmpz_mod_mpoly_ctx_clear(tctx);
}

static void
_views_fmpz(flint_rand_t state)
{
    fmpz_mpoly_ctx_t tctx;
    gr_ctx_t cctx;
    gr_mpoly_ctx_t ctx;
    fmpz_mpoly_t A, B, C, D;
    gr_mpoly_t a, b, c;
    slong len = n_randint(state, 40);
    flint_bitcnt_t ebits = 1 + n_randint(state, n_randint(state, 8) ? 10 : 200);
    flint_bitcnt_t cbits = 1 + n_randint(state, 200);

    fmpz_mpoly_ctx_init_rand(tctx, state, 6);
    _gr_mpoly_ctx_view_fmpz_mpoly(ctx, cctx, tctx);

    fmpz_mpoly_init(A, tctx);
    fmpz_mpoly_init(B, tctx);
    fmpz_mpoly_init(C, tctx);
    fmpz_mpoly_init(D, tctx);

    fmpz_mpoly_randtest_bits(B, state, len, cbits, ebits, tctx);
    fmpz_mpoly_randtest_bits(C, state, len, cbits, ebits, tctx);
    /* D has storage of its own, which the result reuses */
    fmpz_mpoly_randtest_bits(D, state, n_randint(state, 40), cbits, ebits, tctx);

    /* the way a typed wrapper calls generic code */
    _gr_mpoly_shallow_from_fmpz_mpoly(b, B, ctx);
    _gr_mpoly_shallow_from_fmpz_mpoly(c, C, ctx);
    gr_mpoly_init(a, ctx);
    _gr_mpoly_swap_fmpz_mpoly(a, D, ctx);
    GR_MUST_SUCCEED(gr_mpoly_mul_heap(a, b, c, ctx));
    _gr_mpoly_swap_fmpz_mpoly(a, D, ctx);
    gr_mpoly_clear(a, ctx);

    fmpz_mpoly_mul(A, B, C, tctx);
    fmpz_mpoly_assert_canonical(D, tctx);
    if (!fmpz_mpoly_equal(A, D, tctx))
        VIEW_FAIL("fmpz view mul");

    /* typed code that grows the storage of a polynomial made by gr_mpoly,
       and the reverse; any mismatch of allocations shows up as a crash or
       a leak under a memory checker */
    gr_mpoly_init(a, ctx);
    GR_MUST_SUCCEED(gr_mpoly_randtest_bits(a, state, n_randint(state, 40), ebits, ctx));
    fmpz_mpoly_zero(D, tctx);
    _gr_mpoly_swap_fmpz_mpoly(a, D, ctx);
    fmpz_mpoly_assert_canonical(D, tctx);
    fmpz_mpoly_mul(D, D, C, tctx);
    fmpz_mpoly_add(D, D, B, tctx);
    _gr_mpoly_swap_fmpz_mpoly(a, D, ctx);
    gr_mpoly_assert_canonical(a, ctx);
    GR_MUST_SUCCEED(gr_mpoly_mul(a, a, b, ctx));
    GR_MUST_SUCCEED(gr_mpoly_add(a, a, c, ctx));
    _gr_mpoly_swap_fmpz_mpoly(a, D, ctx);
    fmpz_mpoly_assert_canonical(D, tctx);
    fmpz_mpoly_sub(D, D, A, tctx);
    _gr_mpoly_swap_fmpz_mpoly(a, D, ctx);
    gr_mpoly_clear(a, ctx);

    /* the kernel method of the fmpz ring */
    gr_mpoly_init(a, ctx);
    GR_MUST_SUCCEED(GR_MPOLY_BINARY_OP(cctx, MPOLY_MUL)(a, b, c, ctx));
    _gr_mpoly_swap_fmpz_mpoly(a, D, ctx);
    gr_mpoly_clear(a, ctx);
    fmpz_mpoly_assert_canonical(D, tctx);
    if (!fmpz_mpoly_equal(A, D, tctx))
        VIEW_FAIL("fmpz kernel method mul");

    fmpz_mpoly_clear(A, tctx);
    fmpz_mpoly_clear(B, tctx);
    fmpz_mpoly_clear(C, tctx);
    fmpz_mpoly_clear(D, tctx);
    fmpz_mpoly_ctx_clear(tctx);
}

TEST_FUNCTION_START(gr_mpoly_views, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        _views_nmod(state);
        _views_fmpz_mod(state);
        _views_fmpz(state);
    }

    TEST_FUNCTION_END(state);
}

#undef VIEW_FAIL

/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "gr_mpoly.h"

/*
    Q with Q^2 = A, term by term in the monomial order: the leading term of
    Q is the square root of that of A, and each later term t is the leading
    term of the remainder R = A - Q^2 divided by twice the leading term of
    Q, after which R -= t (2 Q + t). The leading monomial of R decreases
    strictly, so the monomials of the terms of Q do too; they lie in the box
    of half the degrees of A, so the loop ends. GR_DOMAIN if A is not a
    square, GR_UNABLE if 2 is not invertible or the square roots of the
    coefficients cannot be decided.
*/
int
gr_mpoly_sqrt(gr_mpoly_t Q, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, nvars = GR_MPOLY_NVARS(ctx);
    slong * deg;
    ulong * e, * e0, * m;
    gr_mpoly_t R, S, U, T;
    gr_ptr c, c2;
    int status = GR_SUCCESS;

    if (A->length == 0)
        return gr_mpoly_zero(Q, ctx);

    if (gr_ctx_is_field(cctx) != T_TRUE)
        return GR_UNABLE;

    if (!gr_mpoly_degrees_fit_si(A, ctx))
        return GR_UNABLE;

    deg = FLINT_ARRAY_ALLOC(nvars, slong);
    e = FLINT_ARRAY_ALLOC(3 * nvars, ulong);
    e0 = e + nvars;
    m = e0 + nvars;

    gr_mpoly_degrees_si(deg, A, ctx);
    for (i = 0; i < nvars; i++)
    {
        if (deg[i] % 2 != 0)
        {
            status = GR_DOMAIN;
            goto cleanup_deg;
        }
    }

    gr_mpoly_init(R, ctx);
    gr_mpoly_init(S, ctx);
    gr_mpoly_init(U, ctx);
    gr_mpoly_init(T, ctx);
    GR_TMP_INIT2(c, c2, cctx);

    /* 2 times the leading coefficient of S: 2 must be invertible */
    status |= gr_set_ui(c2, 2, cctx);
    if (gr_is_invertible(c2, cctx) != T_TRUE)
    {
        status = GR_UNABLE;
        goto cleanup;
    }

    status |= gr_mpoly_set(R, A, ctx);

    /* the leading term */
    gr_mpoly_get_term_exp_ui(e, R, 0, ctx);
    for (i = 0; i < nvars; i++)
    {
        if (e[i] % 2 != 0)
        {
            status = GR_DOMAIN;
            goto cleanup;
        }
        e0[i] = e[i] / 2;
    }
    status |= gr_sqrt(c, R->coeffs, cctx);
    if (status != GR_SUCCESS)
        goto cleanup;
    status |= gr_mul_ui(c2, c, 2, cctx);

    status |= gr_mpoly_zero(S, ctx);
    status |= gr_mpoly_push_term_scalar_ui(S, c, e0, ctx);
    /* R -= c^2 x^(2 e0) */
    status |= gr_mpoly_sqr(T, S, ctx);
    status |= gr_mpoly_sub(R, R, T, ctx);

    while (status == GR_SUCCESS && R->length > 0)
    {
        gr_mpoly_get_term_exp_ui(e, R, 0, ctx);
        for (i = 0; i < nvars; i++)
        {
            if (e[i] < e0[i] || 2 * (e[i] - e0[i]) > (ulong) deg[i])
            {
                status = GR_DOMAIN;
                goto cleanup;
            }
            m[i] = e[i] - e0[i];
        }

        status |= gr_div(c, R->coeffs, c2, cctx);

        /* T = c x^m, U = 2 S + T, R -= T U, S += T */
        status |= gr_mpoly_zero(T, ctx);
        status |= gr_mpoly_push_term_scalar_ui(T, c, m, ctx);
        status |= gr_mpoly_mul_ui(U, S, 2, ctx);
        status |= gr_mpoly_add(U, U, T, ctx);
        status |= gr_mpoly_mul_monomial(U, U, T, ctx);
        status |= gr_mpoly_sub(R, R, U, ctx);
        status |= gr_mpoly_add(S, S, T, ctx);
    }

    if (status == GR_SUCCESS)
        gr_mpoly_swap(Q, S, ctx);

cleanup:
    GR_TMP_CLEAR2(c, c2, cctx);
    gr_mpoly_clear(R, ctx);
    gr_mpoly_clear(S, ctx);
    gr_mpoly_clear(U, ctx);
    gr_mpoly_clear(T, ctx);
cleanup_deg:
    flint_free(deg);
    flint_free(e);

    return status;
}

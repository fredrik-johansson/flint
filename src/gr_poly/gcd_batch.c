/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "nmod_poly.h"
#include "gr.h"
#include "gr_vec.h"
#include "gr_poly.h"

/*
    The lockstep over a field other than nmod: the remainder sequences of
    images at random points or modulo random primes run through the same
    lengths; while those of all pairs agree, one inversion serves the
    leading coefficients of all (Montgomery's trick, 3 (n - 1)
    multiplications), where the Euclidean algorithm of each pair would
    invert at every step. Where the lengths part, or an inversion fails,
    each pair goes on alone. Only below BATCH_GCD_MAX_LEN: the lockstep is
    Euclidean, and _gr_poly_gcd may have something better for long ones
    (on 6 pairs over nmod's generic ring with a 62-bit prime it took 0.83
    to 0.93 times the time from length 16 to 128, 1.04 at 8).

    P[i], Q[i] nonzero, len P[i] >= len Q[i], both clobbered; g[i] = the
    monic gcds.
*/
#define BATCH_GCD_MAX_LEN 128

static int
_gcd_lockstep(gr_poly_struct * g, gr_poly_struct * P, gr_poly_struct * Q,
                                                    slong n, gr_ctx_t ctx)
{
    slong i, lenP, lenQ, sz = ctx->sizeof_elem;
    gr_ptr pr, inv, c;
    gr_poly_t quo, rem;
    int status = GR_SUCCESS, together = (n > 1);

    GR_TMP_INIT_VEC(pr, 2 * n, ctx);
    inv = GR_ENTRY(pr, n, sz);
    GR_TMP_INIT(c, ctx);
    gr_poly_init(quo, ctx);
    gr_poly_init(rem, ctx);

    while (together && status == GR_SUCCESS)
    {
        lenP = P[0].length;
        lenQ = Q[0].length;
        for (i = 1; i < n; i++)
            if (P[i].length != lenP || Q[i].length != lenQ)
                together = 0;
        if (!together || lenQ <= 1 || lenQ > BATCH_GCD_MAX_LEN)
            break;

        /* the inverses of the leading coefficients of the Q[i] */
        status |= gr_set(pr, GR_ENTRY(Q[0].coeffs, lenQ - 1, sz), ctx);
        for (i = 1; i < n; i++)
            status |= gr_mul(GR_ENTRY(pr, i, sz), GR_ENTRY(pr, i - 1, sz),
                             GR_ENTRY(Q[i].coeffs, lenQ - 1, sz), ctx);
        if (status != GR_SUCCESS || gr_inv(c, GR_ENTRY(pr, n - 1, sz), ctx) != GR_SUCCESS)
        {
            status = GR_SUCCESS;
            break;
        }
        for (i = n - 1; i > 0; i--)
        {
            status |= gr_mul(GR_ENTRY(inv, i, sz), c, GR_ENTRY(pr, i - 1, sz), ctx);
            status |= gr_mul(c, c, GR_ENTRY(Q[i].coeffs, lenQ - 1, sz), ctx);
        }
        status |= gr_set(inv, c, ctx);

        /* P[i], Q[i] = Q[i], P[i] mod Q[i] */
        gr_poly_fit_length(quo, lenP - lenQ + 1, ctx);
        for (i = 0; i < n && status == GR_SUCCESS; i++)
        {
            gr_poly_fit_length(rem, lenQ - 1, ctx);
            status |= _gr_poly_divrem_basecase_preinv1(quo->coeffs, rem->coeffs,
                    P[i].coeffs, lenP, Q[i].coeffs, lenQ, GR_ENTRY(inv, i, sz), ctx);
            _gr_poly_set_length(rem, lenQ - 1, ctx);
            _gr_poly_normalise(rem, ctx);
            gr_poly_swap(P + i, Q + i, ctx);
            gr_poly_swap(Q + i, rem, ctx);
        }
    }

    /* each pair alone from here (gr_poly_gcd makes them monic) */
    for (i = 0; i < n; i++)
        status |= gr_poly_gcd(g + i, P + i, Q + i, ctx);

    gr_poly_clear(quo, ctx);
    gr_poly_clear(rem, ctx);
    GR_TMP_CLEAR(c, ctx);
    GR_TMP_CLEAR_VEC(pr, 2 * n, ctx);

    return status;
}

int
gr_poly_gcd_batch(gr_poly_struct * G, const gr_poly_struct * A,
                        const gr_poly_struct * B, slong n, gr_ctx_t ctx)
{
    gr_poly_struct * g, * P, * Q;
    slong i, m, * idx;
    int status = GR_SUCCESS;

    if (n <= 1 || gr_ctx_is_field(ctx) != T_TRUE)
    {
        for (i = 0; i < n; i++)
            status |= gr_poly_gcd(G + i, A + i, B + i, ctx);
        return status;
    }

    /* the results apart until all inputs are read (G may be A or B) */
    g = flint_malloc(3 * n * sizeof(gr_poly_struct));
    P = g + n;
    Q = P + n;
    idx = flint_malloc(n * sizeof(slong));
    for (i = 0; i < 3 * n; i++)
        gr_poly_init(g + i, ctx);

    /* the pairs of nonzero polynomials together, the longer first */
    m = 0;
    for (i = 0; i < n; i++)
    {
        const gr_poly_struct * a = A + i, * b = B + i;

        if (a->length == 0 || b->length == 0)
        {
            status |= gr_poly_gcd(g + i, a, b, ctx);
            continue;
        }
        if (a->length < b->length)
            FLINT_SWAP(const gr_poly_struct *, a, b);
        status |= gr_poly_set(P + m, a, ctx);
        status |= gr_poly_set(Q + m, b, ctx);
        idx[m++] = i;
    }

    if (status == GR_SUCCESS && m > 0)
    {
        if (ctx->which_ring == GR_CTX_NMOD)
        {
            /* nmod_poly's own, with one modulus */
            nn_ptr * gp = flint_malloc(m * sizeof(nn_ptr));
            nn_srcptr * ap = flint_malloc(2 * m * sizeof(nn_srcptr)), * bp = ap + m;
            slong * lens = flint_malloc(3 * m * sizeof(slong)), * la = lens + m, * lb = la + m;

            for (i = 0; i < m; i++)
            {
                gr_poly_fit_length(g + idx[i], Q[i].length, ctx);
                gp[i] = g[idx[i]].coeffs;
                ap[i] = P[i].coeffs;
                bp[i] = Q[i].coeffs;
                la[i] = P[i].length;
                lb[i] = Q[i].length;
            }
            _nmod_poly_gcd_batch(gp, lens, ap, la, bp, lb, m, &NMOD_CTX(ctx), 0);
            for (i = 0; i < m; i++)
                _gr_poly_set_length(g + idx[i], lens[i], ctx);

            flint_free(gp);
            flint_free(ap);
            flint_free(lens);
        }
        else
        {
            gr_poly_struct * h = flint_malloc(m * sizeof(gr_poly_struct));
            for (i = 0; i < m; i++)
                gr_poly_init(h + i, ctx);
            status |= _gcd_lockstep(h, P, Q, m, ctx);
            for (i = 0; i < m; i++)
            {
                gr_poly_swap(g + idx[i], h + i, ctx);
                gr_poly_clear(h + i, ctx);
            }
            flint_free(h);
        }
    }

    for (i = 0; i < n; i++)
        gr_poly_swap(G + i, g + i, ctx);

    for (i = 0; i < 3 * n; i++)
        gr_poly_clear(g + i, ctx);
    flint_free(g);
    flint_free(idx);

    return status;
}

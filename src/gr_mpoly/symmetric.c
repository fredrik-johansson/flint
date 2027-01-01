/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_mpoly.h"

/* the elementary symmetric polynomial e_k in the n variables vars[i]: all
   the k-subsets (Knuth's algorithm L), the terms then sorted */
int
gr_mpoly_symmetric_gens(gr_mpoly_t res, ulong k, const slong * vars, slong n,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    ulong * exp;
    slong * c;
    slong nvars = GR_MPOLY_NVARS(ctx), i;
    ulong j;
    gr_ptr one;
    int status = GR_SUCCESS;

    if (k == 0)
        return gr_mpoly_one(res, ctx);

    status |= gr_mpoly_zero(res, ctx);
    if (k > (ulong) n)
        return status;

    c = flint_malloc(sizeof(slong) * (k + 2));
    exp = flint_calloc(FLINT_MAX(nvars, 1), sizeof(ulong));
    GR_TMP_INIT(one, cctx);
    status |= gr_one(one, cctx);

    for (j = 0; j < k; j++)
        c[j] = j;
    c[k] = n;
    c[k + 1] = 0;

    while (status == GR_SUCCESS)
    {
        for (i = 0; i < n; i++)
            exp[vars[i]] = 0;
        for (j = 0; j < k; j++)
            exp[vars[c[j]]] = 1;
        status |= gr_mpoly_push_term_scalar_ui(res, one, exp, ctx);

        j = 1;
        while (c[j - 1] + 1 == c[j])
        {
            c[j - 1] = j - 1;
            j++;
            if (c[j - 1] + 1 != c[j])
                break;
        }
        if (j > k)
            break;
        c[j - 1]++;
    }

    gr_mpoly_sort_terms(res, ctx);
    /* (1 may be 0, in the zero ring) */
    status |= gr_mpoly_combine_like_terms(res, ctx);

    GR_TMP_CLEAR(one, cctx);
    flint_free(c);
    flint_free(exp);
    return status;
}

int
gr_mpoly_symmetric(gr_mpoly_t res, ulong k, gr_mpoly_ctx_t ctx)
{
    slong i, nvars = GR_MPOLY_NVARS(ctx);
    slong * vars;
    int status;

    vars = flint_malloc(sizeof(slong) * FLINT_MAX(nvars, 1));
    for (i = 0; i < nvars; i++)
        vars[i] = i;
    status = gr_mpoly_symmetric_gens(res, k, vars, nvars, ctx);
    flint_free(vars);
    return status;
}

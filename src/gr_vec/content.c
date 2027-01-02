/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "gr.h"
#include "gr_vec.h"

int
_gr_vec_content(gr_ptr res, gr_srcptr vec, slong len, gr_ctx_t ctx)
{
    gr_method_binary_op gcd = GR_BINARY_OP(ctx, GCD);
    int status = GR_SUCCESS;
    slong i, sz = ctx->sizeof_elem;

    if (len == 0)
        return gr_zero(res, ctx);

    if (ctx->which_ring == GR_CTX_FMPZ)
    {
        _fmpz_vec_content(res, vec, len);
        return GR_SUCCESS;
    }

    if (len == 1)
    {
        gr_ptr u;
        GR_TMP_INIT(u, ctx);
        status = gr_canonical_associate(res, u, vec, ctx);
        GR_TMP_CLEAR(u, ctx);
        /* rings with a gcd but no canonical associate: gcd(a, a), with the
           normalisation of the longer vectors */
        if (status == GR_UNABLE)
            status = gcd(res, vec, vec, ctx);
        return status;
    }

    /* todo: parallel computation (as in _gr_vec_product_serial), and
       bidirectional or randomized sampling to reach a trivial gcd faster */
    status |= gcd(res, vec, GR_ENTRY(vec, 1, sz), ctx);
    for (i = 2; i < len && status == GR_SUCCESS; i++)
    {
        if (gr_is_one(res, ctx) == T_TRUE)
            break;
        status |= gcd(res, res, GR_ENTRY(vec, i, sz), ctx);
    }

    return status;
}

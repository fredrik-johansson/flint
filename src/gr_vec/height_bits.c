/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_vec.h"

/* the largest height of the entries, 0 for an empty vector */
int
_gr_vec_height_bits(slong * res, gr_srcptr vec, slong len, gr_ctx_t ctx)
{
    slong i, b, sz = ctx->sizeof_elem;
    int status = GR_SUCCESS;

    *res = 0;
    for (i = 0; i < len && status == GR_SUCCESS; i++)
    {
        status = gr_height_bits(&b, GR_ENTRY(vec, i, sz), ctx);
        *res = FLINT_MAX(*res, b);
    }

    return status;
}

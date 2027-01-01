/*
    Copyright (C) 2022 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr.h"
#include "gr_mat.h"

int
gr_mat_rref(slong * res_rank, gr_mat_t R, const gr_mat_t A, gr_ctx_t ctx)
{
    /* (through the fraction domain the denominator is 1) */
    if (_gr_mat_clear_den_suits(A->r, A->c, 3, ctx))
    {
        gr_ptr den;
        int status;
        GR_TMP_INIT(den, ctx);
        status = gr_mat_rref_den_clear_den(res_rank, R, den, A, ctx);
        GR_TMP_CLEAR(den, ctx);
        return status;
    }

    return gr_mat_rref_lu(res_rank, R, A, ctx);
}

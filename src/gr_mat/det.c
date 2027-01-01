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
gr_mat_det_generic_field(gr_ptr res, const gr_mat_t A, gr_ctx_t ctx)
{
    if (_gr_mat_clear_den_suits(A->r, A->c, 3, ctx))
        return gr_mat_det_clear_den(res, A, ctx);
    else if (A->r <= 4)
        return gr_mat_det_cofactor(res, A, ctx);
    else
        return gr_mat_det_lu(res, A, ctx);
}

int
gr_mat_det_generic_integral_domain(gr_ptr res, const gr_mat_t A, gr_ctx_t ctx)
{
    if (A->r <= 4)
        return gr_mat_det_cofactor(res, A, ctx);
    else
        return gr_mat_det_fflu(res, A, ctx);
}

/* Over a field with a fraction domain, through the domain; over the
   other exact integral domains, fraction-free LU, about twice as fast as
   the division-free Berkowitz algorithm from n = 5 over Z[x], Z[x, y]
   (measured with entries of degree 2) */
int
gr_mat_det_generic(gr_ptr res, const gr_mat_t A, gr_ctx_t ctx)
{
    if (_gr_mat_clear_den_suits(A->r, A->c, 3, ctx))
        return gr_mat_det_clear_den(res, A, ctx);
    else if (A->r <= 4)
        return gr_mat_det_cofactor(res, A, ctx);
    else if (gr_ctx_is_integral_domain(ctx) == T_TRUE && gr_ctx_is_exact(ctx) == T_TRUE)
        return gr_mat_det_fflu(res, A, ctx);
    else
        return gr_mat_det_berkowitz(res, A, ctx);
}

int
gr_mat_det(gr_ptr res, const gr_mat_t x, gr_ctx_t ctx)
{
    return GR_MAT_UNARY_OP_GET_SCALAR(ctx, MAT_DET)(res, x, ctx);
}

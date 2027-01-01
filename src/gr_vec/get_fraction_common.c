/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_vec.h"

/* lcm = lcm(lcm, d) over R */
static int
_lcm_update(gr_ptr lcm, gr_srcptr d, gr_ctx_t R)
{
    gr_ptr g;
    int status;

    if (gr_is_one(d, R) == T_TRUE)
        return GR_SUCCESS;
    if (gr_is_one(lcm, R) == T_TRUE)
        return gr_set(lcm, d, R);

    if (gr_lcm(lcm, lcm, d, R) == GR_SUCCESS)
        return GR_SUCCESS;

    GR_TMP_INIT(g, R);
    status = gr_gcd(g, lcm, d, R);
    status |= gr_divexact(g, d, g, R);
    status |= gr_mul(lcm, lcm, g, R);
    GR_TMP_CLEAR(g, R);
    return status;
}

/* vec = num / den with a common denominator over the fraction domain */
int
_gr_vec_get_fraction_common(gr_ptr num, gr_ptr den, gr_srcptr vec, slong len, gr_ctx_t K)
{
    gr_ctx_struct * R = gr_ctx_fraction_domain(K);
    slong i, szK = K->sizeof_elem, szR;
    gr_ptr d, t;
    int status = GR_SUCCESS;

    if (R == NULL)
        return GR_UNABLE;

    szR = R->sizeof_elem;
    d = gr_heap_init_vec(len, R);
    GR_TMP_INIT(t, R);

    status |= gr_one(den, R);
    for (i = 0; i < len && status == GR_SUCCESS; i++)
    {
        status |= gr_get_fraction(GR_ENTRY(num, i, szR), GR_ENTRY(d, i, szR), GR_ENTRY(vec, i, szK), K);
        status |= _lcm_update(den, GR_ENTRY(d, i, szR), R);
    }

    for (i = 0; i < len && status == GR_SUCCESS; i++)
    {
        if (gr_equal(GR_ENTRY(d, i, szR), den, R) == T_TRUE)
            continue;
        status |= gr_divexact(t, den, GR_ENTRY(d, i, szR), R);
        status |= gr_mul(GR_ENTRY(num, i, szR), GR_ENTRY(num, i, szR), t, R);
    }

    GR_TMP_CLEAR(t, R);
    gr_heap_clear_vec(d, len, R);
    return status;
}


/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Experimental: factoring over GF(2) and GF(3) for degrees below 256 with
    polynomials packed in four words per plane.

    GF(2): one bit per coefficient. GF(3): two bit planes P, M with
    coefficient 1 = (1, 0), 2 = -1 = (0, 1); addition is
    t = ap | bm, rp = t ^ ((bp | bm) & ~am), rm = t ^ ((ap | am) & ~bp),
    negation swaps the planes.

    The p-th power map is linear: h^p = sum h_i x^(p i), so with the rows
    R_i = x^(p i) mod f it costs one row addition per nonzero coefficient.
    Distinct-degree factorisation, the squarefree test and equal-degree
    splitting by traces then only need gcds, done with shifts.

    This is not meant as a general GF(2) backend; it covers the small
    images examined when choosing a prime for factoring over Z.
*/

#include <string.h>
#include "flint.h"
#include "ulong_extras.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"


#include <stdlib.h>
#if defined(__PCLMUL__)
#include <immintrin.h>
#endif

/* carry-less product of two words */
static inline void
_pk_clmul(ulong * lo, ulong * hi, ulong a, ulong b)
{
#if defined(__PCLMUL__) && FLINT_BITS == 64
    __m128i x = _mm_clmulepi64_si128(_mm_cvtsi64_si128((long long) a),
                                     _mm_cvtsi64_si128((long long) b), 0);
    *lo = (ulong) _mm_cvtsi128_si64(x);
    *hi = (ulong) _mm_extract_epi64(x, 1);
#else
    ulong l = 0, h = 0;
    int i;
    for (i = 0; i < 64; i++)
        if ((b >> i) & 1)
        {
            l ^= a << i;
            if (i != 0)
                h ^= a >> (64 - i);
        }
    *lo = l;
    *hi = h;
#endif
}

#define PK_CAT2(a, b) a ## _ ## b
#define PK_CAT(a, b) PK_CAT2(a, b)

#define PK_W 1
#define PK_P3 0
#define PKN(x) PK_CAT(x, w1p2)
#include "packed_small_impl.h"
#undef PK_W
#undef PK_P3
#undef PKN

#define PK_W 2
#define PK_P3 0
#define PKN(x) PK_CAT(x, w2p2)
#include "packed_small_impl.h"
#undef PK_W
#undef PK_P3
#undef PKN

#define PK_W 4
#define PK_P3 0
#define PKN(x) PK_CAT(x, w4p2)
#include "packed_small_impl.h"
#undef PK_W
#undef PK_P3
#undef PKN

#define PK_W 1
#define PK_P3 1
#define PKN(x) PK_CAT(x, w1p3)
#include "packed_small_impl.h"
#undef PK_W
#undef PK_P3
#undef PKN

#define PK_W 2
#define PK_P3 1
#define PKN(x) PK_CAT(x, w2p3)
#include "packed_small_impl.h"
#undef PK_W
#undef PK_P3
#undef PKN

#define PK_W 4
#define PK_P3 1
#define PKN(x) PK_CAT(x, w4p3)
#include "packed_small_impl.h"
#undef PK_W
#undef PK_P3
#undef PKN

#define PK_MAXLEN 256

int
_nmod_poly_factor_packed_is_supported(ulong p, slong len)
{
    return (p == 2 || p == 3) && len >= 1 && len <= PK_MAXLEN;
}

#define PK_DISPATCH(fn, args) \
    do { \
        slong len_ = (len); \
        if (p == 2) { \
            if (len_ <= 64) fn ## _w1p2 args; \
            else if (len_ <= 128) fn ## _w2p2 args; \
            else fn ## _w4p2 args; \
        } else { \
            if (len_ <= 64) fn ## _w1p3 args; \
            else if (len_ <= 128) fn ## _w2p3 args; \
            else fn ## _w4p3 args; \
        } \
    } while (0)

void
_nmod_poly_factor_distinct_deg_packed(nmod_poly_factor_t res, slong * const * degs,
                                      const nmod_poly_t f)
{
    ulong p = f->mod.n;
    slong len = f->length;
    PK_DISPATCH(_pk_ddf, (res, degs, f, 0));
}

int
_nmod_poly_is_squarefree_packed(const nmod_poly_t f)
{
    ulong p = f->mod.n;
    slong len = f->length;
    int r = 0;
    if (p == 2)
        r = (len <= 64) ? _pk_sqfree_w1p2(f, 0) : (len <= 128) ? _pk_sqfree_w2p2(f, 0) : _pk_sqfree_w4p2(f, 0);
    else
        r = (len <= 64) ? _pk_sqfree_w1p3(f, 0) : (len <= 128) ? _pk_sqfree_w2p3(f, 0) : _pk_sqfree_w4p3(f, 0);
    return r;
}

void
_nmod_poly_factor_equal_deg_packed(nmod_poly_factor_t res, const nmod_poly_t g,
                                   slong d, flint_rand_t state)
{
    ulong p = g->mod.n;
    slong len = g->length;
    nmod_poly_t tmp;
    nmod_poly_init_mod(tmp, g->mod);
    if (p == 2)
    {
        if (len <= 64) { pk_t_w1p2 G; pk_set_nmod_poly_w1p2(&G, g); _pk_edf_rec_w1p2(res, &G, d, state, 0, tmp); }
        else if (len <= 128) { pk_t_w2p2 G; pk_set_nmod_poly_w2p2(&G, g); _pk_edf_rec_w2p2(res, &G, d, state, 0, tmp); }
        else { pk_t_w4p2 G; pk_set_nmod_poly_w4p2(&G, g); _pk_edf_rec_w4p2(res, &G, d, state, 0, tmp); }
    }
    else
    {
        if (len <= 64) { pk_t_w1p3 G; pk_set_nmod_poly_w1p3(&G, g); _pk_edf_rec_w1p3(res, &G, d, state, 0, tmp); }
        else if (len <= 128) { pk_t_w2p3 G; pk_set_nmod_poly_w2p3(&G, g); _pk_edf_rec_w2p3(res, &G, d, state, 0, tmp); }
        else { pk_t_w4p3 G; pk_set_nmod_poly_w4p3(&G, g); _pk_edf_rec_w4p3(res, &G, d, state, 0, tmp); }
    }
    nmod_poly_clear(tmp);
}

slong
_nmod_poly_factor_packed_count(const nmod_poly_t f)
{
    ulong p = f->mod.n;
    slong len = f->length;
    if (p == 2)
        return (len <= 64) ? _pk_count_w1p2(f, 0) : (len <= 128) ? _pk_count_w2p2(f, 0) : _pk_count_w4p2(f, 0);
    else
        return (len <= 64) ? _pk_count_w1p3(f, 0) : (len <= 128) ? _pk_count_w2p3(f, 0) : _pk_count_w4p3(f, 0);
}

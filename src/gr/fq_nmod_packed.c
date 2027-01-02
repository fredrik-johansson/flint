/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    GF(p^d) with p < 2^FLINT_BITS, an element being d words: the coefficients
    of its polynomial representative, reduced mod p, zero padded. This is the
    "n_fq" representation of fq_nmod_mpoly and n_fq_poly. Vectors are then
    contiguous arrays of d*len words, so additions are nmod vector additions,
    dot products accumulate without reductions, and polynomial products go
    through one nmod_poly product by Kronecker substitution.
*/

#include <string.h>
#include "longlong.h"
#include "mpn_extras.h"
#include "ulong_extras.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "fmpz.h"
#include "fq_nmod.h"
#include "n_poly.h"
#include "fq_nmod_mpoly.h"
#include "gr.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mat.h"
#include "fmpz_mat.h"
#include "gr_mpoly.h"
#include "gr_generic.h"

#define FQ_CTX(ring_ctx) ((fq_nmod_ctx_struct *) GR_CTX_DATA_AS_PTR(ring_ctx))
#define DEG(ring_ctx) fq_nmod_ctx_degree(FQ_CTX(ring_ctx))
#define MOD(ring_ctx) (FQ_CTX(ring_ctx)->mod)

static const char * default_var = "a";

/* Scratch space of n words; small sizes on the stack. */
#define SCRATCH_INIT(t, n)                                              \
    ulong __stack[64];                                                  \
    slong __n = (n);                                                    \
    ulong * t = (__n <= 64) ? __stack : flint_malloc(sizeof(ulong) * __n)
#define SCRATCH_CLEAR(t)                                                \
    do { if (__n > 64) flint_free(t); } while (0)

/* Context ********************************************************************/

static void
_gr_fq_nmod_packed_ctx_clear(gr_ctx_t ctx)
{
    fq_nmod_ctx_clear(FQ_CTX(ctx));
    flint_free(GR_CTX_DATA_AS_PTR(ctx));
}

static int
_gr_fq_nmod_packed_ctx_write(gr_stream_t out, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    status |= gr_stream_write(out, "GF(");
    status |= gr_stream_write_ui(out, fq_nmod_ctx_prime(FQ_CTX(ctx)));
    status |= gr_stream_write(out, "^");
    status |= gr_stream_write_si(out, DEG(ctx));
    status |= gr_stream_write(out, ") (fq_nmod_packed)");
    return status;
}

static int
_gr_fq_nmod_packed_ctx_set_gen_name(gr_ctx_t ctx, const char * s)
{
    slong len = strlen(s);
    FQ_CTX(ctx)->var = flint_realloc(FQ_CTX(ctx)->var, len + 1);
    memcpy(FQ_CTX(ctx)->var, s, len + 1);
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_ctx_set_gen_names(gr_ctx_t ctx, const char ** s)
{
    return _gr_fq_nmod_packed_ctx_set_gen_name(ctx, s[0]);
}

static int
_gr_fq_nmod_packed_ctx_gen_name(char ** name, slong i, gr_ctx_t ctx)
{
    const char * var;
    size_t len;

    if (i != 0)
        return GR_DOMAIN;

    var = FQ_CTX(ctx)->var;
    len = strlen(var);
    *name = flint_malloc(len + 1);
    memcpy(*name, var, len + 1);
    return GR_SUCCESS;
}

static int
_gr_ctx_fq_nmod_packed_prime(fmpz_t p, gr_ctx_t ctx)
{
    fmpz_set_ui(p, fq_nmod_ctx_prime(FQ_CTX(ctx)));
    return GR_SUCCESS;
}

static int
_gr_ctx_fq_nmod_packed_degree(slong * deg, gr_ctx_t ctx)
{
    *deg = DEG(ctx);
    return GR_SUCCESS;
}

static int
_gr_ctx_fq_nmod_packed_order(fmpz_t q, gr_ctx_t ctx)
{
    fq_nmod_ctx_order(q, FQ_CTX(ctx));
    return GR_SUCCESS;
}

/* Elements *******************************************************************/

static void
_gr_fq_nmod_packed_init(ulong * x, gr_ctx_t ctx)
{
    _n_fq_zero(x, DEG(ctx));
}

static void
_gr_fq_nmod_packed_clear(ulong * FLINT_UNUSED(x), gr_ctx_t FLINT_UNUSED(ctx))
{
}

static void
_gr_fq_nmod_packed_swap(ulong * x, ulong * y, gr_ctx_t ctx)
{
    slong i, d = DEG(ctx);
    for (i = 0; i < d; i++)
        FLINT_SWAP(ulong, x[i], y[i]);
}

static void
_gr_fq_nmod_packed_set_shallow(ulong * res, const ulong * x, gr_ctx_t ctx)
{
    _n_fq_set(res, x, DEG(ctx));
}

static int
_gr_fq_nmod_packed_randtest(ulong * res, flint_rand_t state, gr_ctx_t ctx)
{
    slong i, d = DEG(ctx);
    ulong p = MOD(ctx).n;

    switch (n_randint(state, 8))
    {
        case 0:
            _n_fq_zero(res, d);
            break;
        case 1:
            _n_fq_one(res, d);
            break;
        case 2:
            _n_fq_zero(res, d);
            res[0] = n_randint(state, p);
            break;
        default:
            for (i = 0; i < d; i++)
                res[i] = n_randint(state, p);
    }

    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_write(gr_stream_t out, const ulong * x, gr_ctx_t ctx)
{
    return gr_stream_write_free(out, n_fq_get_str_pretty(x, FQ_CTX(ctx)));
}

static int
_gr_fq_nmod_packed_zero(ulong * x, gr_ctx_t ctx)
{
    _n_fq_zero(x, DEG(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_one(ulong * x, gr_ctx_t ctx)
{
    _n_fq_one(x, DEG(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_gen(ulong * x, gr_ctx_t ctx)
{
    n_fq_gen(x, FQ_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_set_ui(ulong * res, ulong v, gr_ctx_t ctx)
{
    _n_fq_zero(res, DEG(ctx));
    NMOD_RED(res[0], v, MOD(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_set_si(ulong * res, slong v, gr_ctx_t ctx)
{
    _n_fq_zero(res, DEG(ctx));
    res[0] = nmod_set_si(v, MOD(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_set_fmpz(ulong * res, const fmpz_t v, gr_ctx_t ctx)
{
    _n_fq_zero(res, DEG(ctx));
    res[0] = fmpz_get_nmod(v, MOD(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_get_fmpz(fmpz_t res, const ulong * x, gr_ctx_t ctx)
{
    slong d = DEG(ctx);

    if (d > 1 && !_nmod_vec_is_zero(x + 1, d - 1))
        return GR_DOMAIN;

    fmpz_set_ui(res, x[0]);
    return GR_SUCCESS;
}

static truth_t
_gr_fq_nmod_packed_is_zero(const ulong * x, gr_ctx_t ctx)
{
    return _n_fq_is_zero(x, DEG(ctx)) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_fq_nmod_packed_is_one(const ulong * x, gr_ctx_t ctx)
{
    return _n_fq_is_one(x, DEG(ctx)) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_fq_nmod_packed_equal(const ulong * x, const ulong * y, gr_ctx_t ctx)
{
    return _nmod_vec_equal(x, y, DEG(ctx)) ? T_TRUE : T_FALSE;
}

static int
_gr_fq_nmod_packed_set(ulong * res, const ulong * x, gr_ctx_t ctx)
{
    _n_fq_set(res, x, DEG(ctx));
    return GR_SUCCESS;
}

/* Conversions with the fq_nmod ring over the same field, and the prime
   field. */
static int
_gr_fq_nmod_packed_set_other(ulong * res, gr_srcptr x, gr_ctx_t x_ctx, gr_ctx_t ctx)
{
    if (x_ctx->which_ring == GR_CTX_FQ_NMOD_PACKED || x_ctx->which_ring == GR_CTX_FQ_NMOD)
    {
        const fq_nmod_ctx_struct * xfq = (const fq_nmod_ctx_struct *) GR_CTX_DATA_AS_PTR(x_ctx);

        if (xfq == FQ_CTX(ctx) ||
            (xfq->mod.n == MOD(ctx).n && nmod_poly_equal(xfq->modulus, FQ_CTX(ctx)->modulus)))
        {
            if (x_ctx->which_ring == GR_CTX_FQ_NMOD_PACKED)
                _n_fq_set(res, x, DEG(ctx));
            else
                n_fq_set_fq_nmod(res, x, FQ_CTX(ctx));
            return GR_SUCCESS;
        }
    }

    if (x_ctx->which_ring == GR_CTX_NMOD && NMOD_CTX(x_ctx).n == MOD(ctx).n)
    {
        _n_fq_zero(res, DEG(ctx));
        res[0] = *(const ulong *) x;
        return GR_SUCCESS;
    }

    return gr_generic_set_other(res, x, x_ctx, ctx);
}

static int
_gr_fq_nmod_packed_neg(ulong * res, const ulong * x, gr_ctx_t ctx)
{
    _n_fq_neg(res, x, DEG(ctx), MOD(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_add(ulong * res, const ulong * x, const ulong * y, gr_ctx_t ctx)
{
    _n_fq_add(res, x, y, DEG(ctx), MOD(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_sub(ulong * res, const ulong * x, const ulong * y, gr_ctx_t ctx)
{
    _n_fq_sub(res, x, y, DEG(ctx), MOD(ctx));
    return GR_SUCCESS;
}

/* As fq_nmod_mul does: a product of the normalised lengths, then the
   reduction of fq_nmod, which uses a sparse modulus where there is one. */
static int
_gr_fq_nmod_packed_mul(ulong * res, const ulong * x, const ulong * y, gr_ctx_t ctx)
{
    slong d = DEG(ctx);
    slong xlen = d, ylen = d, tlen;
    SCRATCH_INIT(t, 2 * d);

    while (xlen > 0 && x[xlen - 1] == 0)
        xlen--;
    while (ylen > 0 && y[ylen - 1] == 0)
        ylen--;

    if (xlen == 0 || ylen == 0)
    {
        _n_fq_zero(res, d);
    }
    else
    {
        if (xlen >= ylen)
            _nmod_poly_mul(t, x, xlen, y, ylen, MOD(ctx));
        else
            _nmod_poly_mul(t, y, ylen, x, xlen, MOD(ctx));

        tlen = xlen + ylen - 1;
        _fq_nmod_reduce(t, tlen, FQ_CTX(ctx));
        tlen = FLINT_MIN(tlen, d);
        _nmod_vec_set(res, t, tlen);
        _nmod_vec_zero(res + tlen, d - tlen);
    }

    SCRATCH_CLEAR(t);
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_sqr(ulong * res, const ulong * x, gr_ctx_t ctx)
{
    return _gr_fq_nmod_packed_mul(res, x, x, ctx);
}

static int
_gr_fq_nmod_packed_addmul(ulong * res, const ulong * x, const ulong * y, gr_ctx_t ctx)
{
    slong d = DEG(ctx);
    SCRATCH_INIT(t, d);
    _gr_fq_nmod_packed_mul(t, x, y, ctx);
    _n_fq_add(res, res, t, d, MOD(ctx));
    SCRATCH_CLEAR(t);
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_submul(ulong * res, const ulong * x, const ulong * y, gr_ctx_t ctx)
{
    slong d = DEG(ctx);
    SCRATCH_INIT(t, d);
    _gr_fq_nmod_packed_mul(t, x, y, ctx);
    _n_fq_sub(res, res, t, d, MOD(ctx));
    SCRATCH_CLEAR(t);
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_mul_ui(ulong * res, const ulong * x, ulong y, gr_ctx_t ctx)
{
    NMOD_RED(y, y, MOD(ctx));
    _nmod_vec_scalar_mul_nmod(res, x, DEG(ctx), y, MOD(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_mul_si(ulong * res, const ulong * x, slong y, gr_ctx_t ctx)
{
    _nmod_vec_scalar_mul_nmod(res, x, DEG(ctx), nmod_set_si(y, MOD(ctx)), MOD(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_mul_fmpz(ulong * res, const ulong * x, const fmpz_t y, gr_ctx_t ctx)
{
    _nmod_vec_scalar_mul_nmod(res, x, DEG(ctx), fmpz_get_nmod(y, MOD(ctx)), MOD(ctx));
    return GR_SUCCESS;
}

static truth_t
_gr_fq_nmod_packed_is_invertible(const ulong * x, gr_ctx_t ctx)
{
    return _n_fq_is_zero(x, DEG(ctx)) ? T_FALSE : T_TRUE;
}

static int
_gr_fq_nmod_packed_inv(ulong * res, const ulong * x, gr_ctx_t ctx)
{
    if (_n_fq_is_zero(x, DEG(ctx)))
        return GR_DOMAIN;

    {
        /* _n_fq_inv does not allow aliasing */
        slong d = DEG(ctx);
        SCRATCH_INIT(t, 2 * d);
        _n_fq_set(t + d, x, d);
        _n_fq_inv(res, t + d, FQ_CTX(ctx), t);
        SCRATCH_CLEAR(t);
    }
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_div(ulong * res, const ulong * x, const ulong * y, gr_ctx_t ctx)
{
    slong d = DEG(ctx);
    int status;
    SCRATCH_INIT(t, d);

    status = _gr_fq_nmod_packed_inv(t, y, ctx);
    if (status == GR_SUCCESS)
        _gr_fq_nmod_packed_mul(res, x, t, ctx);

    SCRATCH_CLEAR(t);
    return status;
}

static int
_gr_fq_nmod_packed_pow_ui(ulong * res, const ulong * x, ulong e, gr_ctx_t ctx)
{
    n_fq_pow_ui(res, x, e, FQ_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_pow_fmpz(ulong * res, const ulong * x, const fmpz_t e, gr_ctx_t ctx)
{
    if (fmpz_sgn(e) < 0)
        return gr_generic_pow_fmpz(res, x, e, ctx);

    n_fq_pow_fmpz(res, x, e, FQ_CTX(ctx));
    return GR_SUCCESS;
}

/* Functions with no packed version go through fq_nmod_t. */

#define VIA_FQ_UNARY(NAME, BODY)                                            \
static int                                                                  \
_gr_fq_nmod_packed_ ## NAME(ulong * res, const ulong * x, gr_ctx_t ctx)     \
{                                                                           \
    fq_nmod_t a;                                                            \
    int status;                                                             \
    fq_nmod_init(a, FQ_CTX(ctx));                                           \
    n_fq_get_fq_nmod(a, x, FQ_CTX(ctx));                                    \
    BODY                                                                    \
    if (status == GR_SUCCESS)                                               \
        n_fq_set_fq_nmod(res, a, FQ_CTX(ctx));                              \
    fq_nmod_clear(a, FQ_CTX(ctx));                                          \
    return status;                                                          \
}

VIA_FQ_UNARY(sqrt, status = fq_nmod_sqrt(a, a, FQ_CTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;)
VIA_FQ_UNARY(pth_root, fq_nmod_pth_root(a, a, FQ_CTX(ctx)); status = GR_SUCCESS;)

static truth_t
_gr_fq_nmod_packed_is_square(const ulong * x, gr_ctx_t ctx)
{
    fq_nmod_t a;
    int res;
    fq_nmod_init(a, FQ_CTX(ctx));
    n_fq_get_fq_nmod(a, x, FQ_CTX(ctx));
    res = fq_nmod_is_square(a, FQ_CTX(ctx));
    fq_nmod_clear(a, FQ_CTX(ctx));
    return res ? T_TRUE : T_FALSE;
}

static int
_gr_fq_nmod_packed_frobenius(ulong * res, const ulong * x, slong e, gr_ctx_t ctx)
{
    fq_nmod_t a;
    fq_nmod_init(a, FQ_CTX(ctx));
    n_fq_get_fq_nmod(a, x, FQ_CTX(ctx));
    fq_nmod_frobenius(a, a, e, FQ_CTX(ctx));
    n_fq_set_fq_nmod(res, a, FQ_CTX(ctx));
    fq_nmod_clear(a, FQ_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_multiplicative_order(fmpz_t res, const ulong * x, gr_ctx_t ctx)
{
    fq_nmod_t a;
    int ret;
    fq_nmod_init(a, FQ_CTX(ctx));
    n_fq_get_fq_nmod(a, x, FQ_CTX(ctx));
    ret = fq_nmod_multiplicative_order(res, a, FQ_CTX(ctx));
    fq_nmod_clear(a, FQ_CTX(ctx));
    return (ret == 1) ? GR_SUCCESS : GR_DOMAIN;
}

static int
_gr_fq_nmod_packed_norm(fmpz_t res, const ulong * x, gr_ctx_t ctx)
{
    fq_nmod_t a;
    fq_nmod_init(a, FQ_CTX(ctx));
    n_fq_get_fq_nmod(a, x, FQ_CTX(ctx));
    fq_nmod_norm(res, a, FQ_CTX(ctx));
    fq_nmod_clear(a, FQ_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_trace(fmpz_t res, const ulong * x, gr_ctx_t ctx)
{
    fq_nmod_t a;
    fq_nmod_init(a, FQ_CTX(ctx));
    n_fq_get_fq_nmod(a, x, FQ_CTX(ctx));
    fq_nmod_trace(res, a, FQ_CTX(ctx));
    fq_nmod_clear(a, FQ_CTX(ctx));
    return GR_SUCCESS;
}

static truth_t
_gr_fq_nmod_packed_is_primitive(const ulong * x, gr_ctx_t ctx)
{
    fq_nmod_t a;
    int res;
    fq_nmod_init(a, FQ_CTX(ctx));
    n_fq_get_fq_nmod(a, x, FQ_CTX(ctx));
    res = fq_nmod_is_primitive(a, FQ_CTX(ctx));
    fq_nmod_clear(a, FQ_CTX(ctx));
    return res ? T_TRUE : T_FALSE;
}

/* Vectors ********************************************************************/

static void
_gr_fq_nmod_packed_vec_init(ulong * res, slong len, gr_ctx_t ctx)
{
    _nmod_vec_zero(res, DEG(ctx) * len);
}

static void
_gr_fq_nmod_packed_vec_clear(ulong * FLINT_UNUSED(res), slong FLINT_UNUSED(len), gr_ctx_t FLINT_UNUSED(ctx))
{
}

static int
_gr_fq_nmod_packed_vec_zero(ulong * res, slong len, gr_ctx_t ctx)
{
    _nmod_vec_zero(res, DEG(ctx) * len);
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_vec_set(ulong * res, const ulong * vec, slong len, gr_ctx_t ctx)
{
    _nmod_vec_set(res, vec, DEG(ctx) * len);
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_vec_neg(ulong * res, const ulong * vec, slong len, gr_ctx_t ctx)
{
    _nmod_vec_neg(res, vec, DEG(ctx) * len, MOD(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_vec_add(ulong * res, const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    _nmod_vec_add(res, vec1, vec2, DEG(ctx) * len, MOD(ctx));
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_vec_sub(ulong * res, const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    _nmod_vec_sub(res, vec1, vec2, DEG(ctx) * len, MOD(ctx));
    return GR_SUCCESS;
}

static truth_t
_gr_fq_nmod_packed_vec_is_zero(const ulong * vec, slong len, gr_ctx_t ctx)
{
    return _nmod_vec_is_zero(vec, DEG(ctx) * len) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_fq_nmod_packed_vec_equal(const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    return _nmod_vec_equal(vec1, vec2, DEG(ctx) * len) ? T_TRUE : T_FALSE;
}

static int
_gr_fq_nmod_packed_vec_mul_scalar(ulong * res, const ulong * vec, slong len, const ulong * c, gr_ctx_t ctx)
{
    slong i, d = DEG(ctx);
    SCRATCH_INIT(t, (N_FQ_MUL_ITCH + 1) * d);

    /* c may alias an entry of res */
    _n_fq_set(t, c, d);
    for (i = 0; i < len; i++)
        _n_fq_mul(res + d * i, vec + d * i, t, FQ_CTX(ctx), t + d);

    SCRATCH_CLEAR(t);
    return GR_SUCCESS;
}

/* s = sum of vec1[i] * vec2[step*i + offset] for 0 <= i < len, unreduced in
   2d - 1 words (reduced mod p), in t[0 .. 6d) */
static void
_dot_unreduced(ulong * t, const ulong * vec1, const ulong * vec2,
    slong len, slong step, slong offset, const fq_nmod_ctx_t fqctx)
{
    slong i, d = fq_nmod_ctx_degree(fqctx);
    nmod_t mod = fqctx->mod;

    _nmod_vec_zero(t, 6 * d);

    /* for a larger degree, _nmod_poly_mul of the normalised lengths and an
       addition per term beat the lazy schoolbook kernels */
    if (d >= 8)
    {
        ulong * u = t + 2 * d;

        for (i = 0; i < len; i++)
        {
            const ulong * b = vec1 + d * i;
            const ulong * c = vec2 + d * (step * i + offset);
            slong blen = d, clen = d;

            while (blen > 0 && b[blen - 1] == 0)
                blen--;
            while (clen > 0 && c[clen - 1] == 0)
                clen--;
            if (blen == 0 || clen == 0)
                continue;

            if (blen >= clen)
                _nmod_poly_mul(u, b, blen, c, clen, mod);
            else
                _nmod_poly_mul(u, c, clen, b, blen, mod);
            _nmod_vec_add(t, t, u, blen + clen - 1, mod);
        }
        return;
    }

    switch (_n_fq_dot_lazy_size(len, fqctx))
    {
        case 1:
            for (i = 0; i < len; i++)
                _n_fq_madd2_lazy1(t, vec1 + d * i, vec2 + d * (step * i + offset), d);
            _n_fq_reduce2_lazy1(t, d, mod);
            break;
        case 2:
            for (i = 0; i < len; i++)
                _n_fq_madd2_lazy2(t, vec1 + d * i, vec2 + d * (step * i + offset), d);
            _n_fq_reduce2_lazy2(t, d, mod);
            break;
        case 3:
            for (i = 0; i < len; i++)
                _n_fq_madd2_lazy3(t, vec1 + d * i, vec2 + d * (step * i + offset), d);
            _n_fq_reduce2_lazy3(t, d, mod);
            break;
        default:
            for (i = 0; i < len; i++)
                _n_fq_madd2(t, vec1 + d * i, vec2 + d * (step * i + offset), fqctx, t + 2 * d);
            break;
    }
}

static int
__gr_fq_nmod_packed_vec_dot(ulong * res, const ulong * initial, int subtract,
    const ulong * vec1, const ulong * vec2, slong len, slong step, slong offset, gr_ctx_t ctx)
{
    slong d = DEG(ctx);
    nmod_t mod = MOD(ctx);
    SCRATCH_INIT(t, 7 * d);

    if (len <= 0)
    {
        if (initial == NULL)
            _n_fq_zero(res, d);
        else
            _n_fq_set(res, initial, d);
        SCRATCH_CLEAR(t);
        return GR_SUCCESS;
    }

    _dot_unreduced(t, vec1, vec2, len, step, offset, FQ_CTX(ctx));

    if (subtract)
        _nmod_vec_neg(t, t, 2 * d - 1, mod);
    if (initial != NULL)
        _nmod_vec_add(t, t, initial, d, mod);

    _fq_nmod_reduce(t, 2 * d - 1, FQ_CTX(ctx));
    _n_fq_set(res, t, d);

    SCRATCH_CLEAR(t);
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_vec_dot(ulong * res, const ulong * initial, int subtract,
    const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    return __gr_fq_nmod_packed_vec_dot(res, initial, subtract, vec1, vec2, len, 1, 0, ctx);
}

static int
_gr_fq_nmod_packed_vec_dot_rev(ulong * res, const ulong * initial, int subtract,
    const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    return __gr_fq_nmod_packed_vec_dot(res, initial, subtract, vec1, vec2, len, -1, len - 1, ctx);
}

/* Polynomials ****************************************************************/

/* res = (A * B) mod x^n by Kronecker substitution: each coefficient becomes
   a block of 2d - 1 words, which holds a product of two coefficients
   without overlap, and the blocks of the nmod_poly product are reduced. */
static int
_gr_fq_nmod_packed_poly_mullow(ulong * res, const ulong * A, slong lenA,
    const ulong * B, slong lenB, slong n, gr_ctx_t ctx)
{
    slong d = DEG(ctx);
    slong w = 2 * d - 1;
    slong i, m;
    nmod_t mod = MOD(ctx);
    ulong * base, * cA, * cB, * cR;

    if (lenA <= 0 || lenB <= 0 || n <= 0)
    {
        _nmod_vec_zero(res, d * FLINT_MAX(n, 0));
        return GR_SUCCESS;
    }

    lenA = FLINT_MIN(lenA, n);
    lenB = FLINT_MIN(lenB, n);
    m = FLINT_MIN(n, lenA + lenB - 1);

    if (d == 1)
    {
        if (lenA >= lenB)
            _nmod_poly_mullow(res, A, lenA, B, lenB, m, mod);
        else
            _nmod_poly_mullow(res, B, lenB, A, lenA, m, mod);
        _nmod_vec_zero(res + m, n - m);
        return GR_SUCCESS;
    }

    base = flint_malloc(sizeof(ulong) * (w * (lenA + lenB + m) + N_FQ_REDUCE_ITCH * d));
    cA = base;
    cB = cA + w * lenA;
    cR = cB + w * lenB;

    for (i = 0; i < lenA; i++)
    {
        _nmod_vec_set(cA + w * i, A + d * i, d);
        _nmod_vec_zero(cA + w * i + d, d - 1);
    }

    /* The last block of each input is trimmed to its d words, so that a full
       product is a plain _nmod_poly_mul of length exactly w * m. */
    {
        slong cA_len = w * (lenA - 1) + d;
        slong cB_len = w * (lenB - 1) + d;
        int full = (m == lenA + lenB - 1);

        if (A == B && lenA == lenB)
        {
            if (full)
                _nmod_poly_mul(cR, cA, cA_len, cA, cA_len, mod);
            else
                _nmod_poly_mullow(cR, cA, cA_len, cA, cA_len, w * m, mod);
        }
        else
        {
            for (i = 0; i < lenB; i++)
            {
                _nmod_vec_set(cB + w * i, B + d * i, d);
                _nmod_vec_zero(cB + w * i + d, d - 1);
            }

            if (cA_len < cB_len)
            {
                FLINT_SWAP(ulong *, cA, cB);
                FLINT_SWAP(slong, cA_len, cB_len);
            }

            if (full)
                _nmod_poly_mul(cR, cA, cA_len, cB, cB_len, mod);
            else
                _nmod_poly_mullow(cR, cA, cA_len, cB, cB_len, w * m, mod);
        }
    }

    /* block i holds the 2d - 1 coefficients of the i-th product
       coefficient, without overlap */
    for (i = 0; i < m; i++)
    {
        _fq_nmod_reduce(cR + w * i, w, FQ_CTX(ctx));
        _nmod_vec_set(res + d * i, cR + w * i, d);
    }

    _nmod_vec_zero(res + d * m, d * (n - m));

    flint_free(base);
    return GR_SUCCESS;
}

/* Matrices *******************************************************************/

/* res = A * B by Kronecker substitution: each element becomes an integer
   holding its d coefficients in fields of b bits, enough for a coefficient
   of a sum of A->c products, and one fmpz_mat product does the rest. */
static void
_mat_mul_KS(gr_mat_t res, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx)
{
    slong i, j, d = DEG(ctx);
    nmod_t mod = MOD(ctx);
    flint_bitcnt_t b;
    slong nin, nout;
    fmpz_mat_t FA, FB, FC;
    ulong * t, * u;

    b = 2 * FLINT_BIT_COUNT(mod.n - 1) + FLINT_BIT_COUNT((ulong) (A->c * d)) + 1;
    nin = (d * b + FLINT_BITS - 1) / FLINT_BITS;
    nout = ((2 * d - 1) * b + FLINT_BITS - 1) / FLINT_BITS;

    t = flint_malloc(sizeof(ulong) * (nout + 1 + (2 * d - 1) + N_FQ_REDUCE_ITCH * d));
    u = t + nout + 1;

    fmpz_mat_init(FA, A->r, A->c);
    fmpz_mat_init(FB, B->r, B->c);
    fmpz_mat_init(FC, A->r, B->c);

    for (i = 0; i < A->r; i++)
        for (j = 0; j < A->c; j++)
        {
            flint_mpn_zero(t, nin);
            _nmod_poly_bit_pack(t, (const ulong *) A->entries + d * (i * A->stride + j), d, b);
            fmpz_set_ui_array(fmpz_mat_entry(FA, i, j), t, nin);
        }

    for (i = 0; i < B->r; i++)
        for (j = 0; j < B->c; j++)
        {
            flint_mpn_zero(t, nin);
            _nmod_poly_bit_pack(t, (const ulong *) B->entries + d * (i * B->stride + j), d, b);
            fmpz_set_ui_array(fmpz_mat_entry(FB, i, j), t, nin);
        }

    fmpz_mat_mul(FC, FA, FB);

    for (i = 0; i < res->r; i++)
        for (j = 0; j < res->c; j++)
        {
            fmpz_get_ui_array(t, nout + 1, fmpz_mat_entry(FC, i, j));
            _nmod_poly_bit_unpack(u, 0, 2 * d - 1, t, b, mod);
            _n_fq_reduce2((ulong *) res->entries + d * (i * res->stride + j), u, FQ_CTX(ctx), u + 2 * d - 1);
        }

    fmpz_mat_clear(FA);
    fmpz_mat_clear(FB);
    fmpz_mat_clear(FC);
    flint_free(t);
}

/* Kronecker substitution pays off unless the characteristic is large and
   the degree small, where the dot products of the generic algorithm win. */
static int
_gr_fq_nmod_packed_mat_mul(gr_mat_t res, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx)
{
    slong d = DEG(ctx);

    if (A->c != B->r || res->r != A->r || res->c != B->c)
        return GR_DOMAIN;

    if (d == 1 || (FLINT_BIT_COUNT(MOD(ctx).n) >= 30 && d <= 4) ||
        A->r < 4 || A->c < 4 || B->c < 4)
        return gr_mat_mul_generic(res, A, B, ctx);

    /* the result is written only at the end, so it may alias an input */
    _mat_mul_KS(res, A, B, ctx);
    return GR_SUCCESS;
}

/* Multivariate polynomials ***************************************************/

/* fq_nmod_mpoly_struct has the gr_mpoly layout, except that coeffs_alloc
   counts words rather than coefficients; the context of the polynomial ring
   is a temporary fq_nmod_mpoly context sharing the minfo and fqctx. */

#define FQ_MPOLY_VIEW(T, A, d) \
    (T)->coeffs = (A)->coeffs, (T)->exps = (A)->exps, (T)->length = (A)->length, \
    (T)->bits = (A)->bits, (T)->coeffs_alloc = (A)->coeffs_alloc * (d), (T)->exps_alloc = (A)->exps_alloc

#define FQ_MPOLY_UNVIEW(A, T, d) \
    (A)->coeffs = (T)->coeffs, (A)->exps = (T)->exps, (A)->length = (T)->length, \
    (A)->bits = (T)->bits, (A)->coeffs_alloc = (T)->coeffs_alloc / (d), (A)->exps_alloc = (T)->exps_alloc

static void
_fq_mpoly_ctx_view(fq_nmod_mpoly_ctx_t tctx, gr_mpoly_ctx_t ctx)
{
    tctx->minfo[0] = GR_MPOLY_MCTX(ctx)[0];
    tctx->fqctx[0] = FQ_CTX(GR_MPOLY_CCTX(ctx))[0];
}

typedef void (*_fq_mpoly_binary)(fq_nmod_mpoly_t, const fq_nmod_mpoly_t, const fq_nmod_mpoly_t, const fq_nmod_mpoly_ctx_t);
typedef int (*_fq_mpoly_binary_int)(fq_nmod_mpoly_t, const fq_nmod_mpoly_t, const fq_nmod_mpoly_t, const fq_nmod_mpoly_ctx_t);

static int
_fq_mpoly_call(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx,
    _fq_mpoly_binary f, _fq_mpoly_binary_int g)
{
    fq_nmod_mpoly_ctx_t tctx;
    fq_nmod_mpoly_t TA, TB, TC;
    slong d = DEG(GR_MPOLY_CCTX(ctx));
    int res = 1;

    _fq_mpoly_ctx_view(tctx, ctx);
    FQ_MPOLY_VIEW(TA, A, d);
    FQ_MPOLY_VIEW(TB, B, d);
    FQ_MPOLY_VIEW(TC, C, d);

    /* aliased inputs must see the output's struct, and equal inputs the
       same struct (for the squaring paths of the typed functions) */
    {
        fq_nmod_mpoly_struct * PB = (A == B) ? TA : TB;
        fq_nmod_mpoly_struct * PC = (A == C) ? TA : (B == C) ? PB : TC;
        if (f != NULL)
            f(TA, PB, PC, tctx);
        else
            res = g(TA, PB, PC, tctx);
    }

    FQ_MPOLY_UNVIEW(A, TA, d);
    return res;
}

static int
_gr_fq_nmod_packed_mpoly_add(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    _fq_mpoly_call(A, B, C, ctx, fq_nmod_mpoly_add, NULL);
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_mpoly_sub(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    _fq_mpoly_call(A, B, C, ctx, fq_nmod_mpoly_sub, NULL);
    return GR_SUCCESS;
}

/* For d >= 8 the generic heap over this ring, with its dot products, beats
   fq_nmod_mpoly_mul (measured at 101^12: about 1.15x). */
static int
_gr_fq_nmod_packed_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    if (DEG(GR_MPOLY_CCTX(ctx)) >= 8)
        return gr_mpoly_mul_generic(A, B, C, ctx);

    _fq_mpoly_call(A, B, C, ctx, fq_nmod_mpoly_mul, NULL);
    return GR_SUCCESS;
}

static int
_gr_fq_nmod_packed_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    if (B->length == 0)
        return gr_mpoly_divides_generic(Q, A, B, ctx);

    return _fq_mpoly_call(Q, A, B, ctx, NULL, fq_nmod_mpoly_divides) ? GR_SUCCESS : GR_DOMAIN;
}

static void
_fq_mpoly_move_out(gr_mpoly_t A, fq_nmod_mpoly_t T, slong d, fq_nmod_mpoly_ctx_t tctx, gr_mpoly_ctx_t ctx)
{
    if (A != NULL)
    {
        gr_mpoly_t t;
        FQ_MPOLY_UNVIEW(t, T, d);
        gr_mpoly_swap(A, t, ctx);
        gr_mpoly_clear(t, ctx);
    }
    else
    {
        fq_nmod_mpoly_clear(T, tctx);
    }
}

static int
_gr_fq_nmod_packed_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    fq_nmod_mpoly_ctx_t tctx;
    fq_nmod_mpoly_t TG, TAb, TBb, TA, TB;
    slong d = DEG(GR_MPOLY_CCTX(ctx));
    int ok;

    _fq_mpoly_ctx_view(tctx, ctx);
    FQ_MPOLY_VIEW(TA, A, d);
    FQ_MPOLY_VIEW(TB, B, d);
    fq_nmod_mpoly_init(TG, tctx);
    fq_nmod_mpoly_init(TAb, tctx);
    fq_nmod_mpoly_init(TBb, tctx);

    if (Abar == NULL && Bbar == NULL)
        ok = fq_nmod_mpoly_gcd(TG, TA, TB, tctx);
    else
        ok = fq_nmod_mpoly_gcd_cofactors(TG, TAb, TBb, TA, TB, tctx);

    /* the outputs, which may alias the inputs, are written last */
    if (ok)
    {
        _fq_mpoly_move_out(G, TG, d, tctx, ctx);
        _fq_mpoly_move_out(Abar, TAb, d, tctx, ctx);
        _fq_mpoly_move_out(Bbar, TBb, d, tctx, ctx);
    }
    else
    {
        fq_nmod_mpoly_clear(TG, tctx);
        fq_nmod_mpoly_clear(TAb, tctx);
        fq_nmod_mpoly_clear(TBb, tctx);
    }

    return ok ? GR_SUCCESS : GR_UNABLE;
}

static int
_gr_fq_nmod_packed_mpoly_divrem(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    fq_nmod_mpoly_ctx_t tctx;
    fq_nmod_mpoly_t TQ, TR, TA, TB;
    slong d = DEG(GR_MPOLY_CCTX(ctx));

    if (B->length == 0)
        return gr_mpoly_divrem_generic(Q, R, A, B, ctx);

    _fq_mpoly_ctx_view(tctx, ctx);
    FQ_MPOLY_VIEW(TQ, Q, d);
    FQ_MPOLY_VIEW(TR, R, d);
    FQ_MPOLY_VIEW(TA, A, d);
    FQ_MPOLY_VIEW(TB, B, d);

    fq_nmod_mpoly_divrem(TQ, TR,
        (A == Q) ? TQ : (A == R) ? TR : TA,
        (B == Q) ? TQ : (B == R) ? TR : TB, tctx);

    FQ_MPOLY_UNVIEW(Q, TQ, d);
    FQ_MPOLY_UNVIEW(R, TR, d);
    return GR_SUCCESS;
}

/* Method table ***************************************************************/

int _fq_nmod_packed_methods_initialized = 0;

gr_static_method_table _fq_nmod_packed_methods;

gr_method_tab_input _fq_nmod_packed_methods_input[] =
{
    {GR_METHOD_CTX_CLEAR,       (gr_funcptr) _gr_fq_nmod_packed_ctx_clear},
    {GR_METHOD_CTX_WRITE,       (gr_funcptr) _gr_fq_nmod_packed_ctx_write},
    {GR_METHOD_CTX_SET_GEN_NAME,    (gr_funcptr) _gr_fq_nmod_packed_ctx_set_gen_name},
    {GR_METHOD_CTX_SET_GEN_NAMES,   (gr_funcptr) _gr_fq_nmod_packed_ctx_set_gen_names},
    {GR_METHOD_CTX_NGENS,       (gr_funcptr) gr_generic_ctx_ngens_1},
    {GR_METHOD_CTX_GEN_NAME,    (gr_funcptr) _gr_fq_nmod_packed_ctx_gen_name},
    {GR_METHOD_CTX_IS_RING,     (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_COMMUTATIVE_RING, (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_INTEGRAL_DOMAIN,  (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_FIELD,            (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_UNIQUE_FACTORIZATION_DOMAIN, (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_FINITE,   (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_FINITE_CHARACTERISTIC, (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_ALGEBRAICALLY_CLOSED, (gr_funcptr) gr_generic_ctx_predicate_false},
    {GR_METHOD_CTX_IS_ORDERED_RING, (gr_funcptr) gr_generic_ctx_predicate_false},
    {GR_METHOD_CTX_IS_EXACT,    (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_CANONICAL, (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_FQ_PRIME,    (gr_funcptr) _gr_ctx_fq_nmod_packed_prime},
    {GR_METHOD_CTX_FQ_DEGREE,   (gr_funcptr) _gr_ctx_fq_nmod_packed_degree},
    {GR_METHOD_CTX_FQ_ORDER,    (gr_funcptr) _gr_ctx_fq_nmod_packed_order},
    {GR_METHOD_INIT,            (gr_funcptr) _gr_fq_nmod_packed_init},
    {GR_METHOD_CLEAR,           (gr_funcptr) _gr_fq_nmod_packed_clear},
    {GR_METHOD_SWAP,            (gr_funcptr) _gr_fq_nmod_packed_swap},
    {GR_METHOD_SET_SHALLOW,     (gr_funcptr) _gr_fq_nmod_packed_set_shallow},
    {GR_METHOD_RANDTEST,        (gr_funcptr) _gr_fq_nmod_packed_randtest},
    {GR_METHOD_WRITE,           (gr_funcptr) _gr_fq_nmod_packed_write},
    {GR_METHOD_ZERO,            (gr_funcptr) _gr_fq_nmod_packed_zero},
    {GR_METHOD_ONE,             (gr_funcptr) _gr_fq_nmod_packed_one},
    {GR_METHOD_GEN,             (gr_funcptr) _gr_fq_nmod_packed_gen},
    {GR_METHOD_GENS,            (gr_funcptr) gr_generic_gens_single},
    {GR_METHOD_IS_ZERO,         (gr_funcptr) _gr_fq_nmod_packed_is_zero},
    {GR_METHOD_IS_ONE,          (gr_funcptr) _gr_fq_nmod_packed_is_one},
    {GR_METHOD_EQUAL,           (gr_funcptr) _gr_fq_nmod_packed_equal},
    {GR_METHOD_SET,             (gr_funcptr) _gr_fq_nmod_packed_set},
    {GR_METHOD_SET_OTHER,       (gr_funcptr) _gr_fq_nmod_packed_set_other},
    {GR_METHOD_SET_SI,          (gr_funcptr) _gr_fq_nmod_packed_set_si},
    {GR_METHOD_SET_UI,          (gr_funcptr) _gr_fq_nmod_packed_set_ui},
    {GR_METHOD_SET_FMPZ,        (gr_funcptr) _gr_fq_nmod_packed_set_fmpz},
    {GR_METHOD_GET_FMPZ,        (gr_funcptr) _gr_fq_nmod_packed_get_fmpz},
    {GR_METHOD_NEG,             (gr_funcptr) _gr_fq_nmod_packed_neg},
    {GR_METHOD_ADD,             (gr_funcptr) _gr_fq_nmod_packed_add},
    {GR_METHOD_SUB,             (gr_funcptr) _gr_fq_nmod_packed_sub},
    {GR_METHOD_MUL,             (gr_funcptr) _gr_fq_nmod_packed_mul},
    {GR_METHOD_ADDMUL,          (gr_funcptr) _gr_fq_nmod_packed_addmul},
    {GR_METHOD_SUBMUL,          (gr_funcptr) _gr_fq_nmod_packed_submul},
    {GR_METHOD_MUL_UI,          (gr_funcptr) _gr_fq_nmod_packed_mul_ui},
    {GR_METHOD_MUL_SI,          (gr_funcptr) _gr_fq_nmod_packed_mul_si},
    {GR_METHOD_MUL_FMPZ,        (gr_funcptr) _gr_fq_nmod_packed_mul_fmpz},
    {GR_METHOD_SQR,             (gr_funcptr) _gr_fq_nmod_packed_sqr},
    {GR_METHOD_IS_INVERTIBLE,   (gr_funcptr) _gr_fq_nmod_packed_is_invertible},
    {GR_METHOD_INV,             (gr_funcptr) _gr_fq_nmod_packed_inv},
    {GR_METHOD_DIV,             (gr_funcptr) _gr_fq_nmod_packed_div},
    {GR_METHOD_POW_UI,          (gr_funcptr) _gr_fq_nmod_packed_pow_ui},
    {GR_METHOD_POW_FMPZ,        (gr_funcptr) _gr_fq_nmod_packed_pow_fmpz},
    {GR_METHOD_IS_SQUARE,       (gr_funcptr) _gr_fq_nmod_packed_is_square},
    {GR_METHOD_SQRT,            (gr_funcptr) _gr_fq_nmod_packed_sqrt},
    {GR_METHOD_FQ_FROBENIUS,    (gr_funcptr) _gr_fq_nmod_packed_frobenius},
    {GR_METHOD_FQ_MULTIPLICATIVE_ORDER, (gr_funcptr) _gr_fq_nmod_packed_multiplicative_order},
    {GR_METHOD_FQ_NORM,         (gr_funcptr) _gr_fq_nmod_packed_norm},
    {GR_METHOD_FQ_TRACE,        (gr_funcptr) _gr_fq_nmod_packed_trace},
    {GR_METHOD_FQ_IS_PRIMITIVE, (gr_funcptr) _gr_fq_nmod_packed_is_primitive},
    {GR_METHOD_FQ_PTH_ROOT,     (gr_funcptr) _gr_fq_nmod_packed_pth_root},
    {GR_METHOD_VEC_INIT,        (gr_funcptr) _gr_fq_nmod_packed_vec_init},
    {GR_METHOD_VEC_CLEAR,       (gr_funcptr) _gr_fq_nmod_packed_vec_clear},
    {GR_METHOD_VEC_ZERO,        (gr_funcptr) _gr_fq_nmod_packed_vec_zero},
    {GR_METHOD_VEC_SET,         (gr_funcptr) _gr_fq_nmod_packed_vec_set},
    {GR_METHOD_VEC_NEG,         (gr_funcptr) _gr_fq_nmod_packed_vec_neg},
    {GR_METHOD_VEC_ADD,         (gr_funcptr) _gr_fq_nmod_packed_vec_add},
    {GR_METHOD_VEC_SUB,         (gr_funcptr) _gr_fq_nmod_packed_vec_sub},
    {GR_METHOD_VEC_IS_ZERO,     (gr_funcptr) _gr_fq_nmod_packed_vec_is_zero},
    {GR_METHOD_VEC_EQUAL,       (gr_funcptr) _gr_fq_nmod_packed_vec_equal},
    {GR_METHOD_VEC_MUL_SCALAR,  (gr_funcptr) _gr_fq_nmod_packed_vec_mul_scalar},
    {GR_METHOD_VEC_DOT,         (gr_funcptr) _gr_fq_nmod_packed_vec_dot},
    {GR_METHOD_VEC_DOT_REV,     (gr_funcptr) _gr_fq_nmod_packed_vec_dot_rev},
    {GR_METHOD_POLY_MULLOW,     (gr_funcptr) _gr_fq_nmod_packed_poly_mullow},
    {GR_METHOD_MAT_MUL,         (gr_funcptr) _gr_fq_nmod_packed_mat_mul},
    {GR_METHOD_MPOLY_ADD,       (gr_funcptr) _gr_fq_nmod_packed_mpoly_add},
    {GR_METHOD_MPOLY_SUB,       (gr_funcptr) _gr_fq_nmod_packed_mpoly_sub},
    {GR_METHOD_MPOLY_MUL,       (gr_funcptr) _gr_fq_nmod_packed_mpoly_mul},
    {GR_METHOD_MPOLY_DIVIDES,   (gr_funcptr) _gr_fq_nmod_packed_mpoly_divides},
    {GR_METHOD_MPOLY_DIVREM,    (gr_funcptr) _gr_fq_nmod_packed_mpoly_divrem},
    {GR_METHOD_MPOLY_GCD,       (gr_funcptr) _gr_fq_nmod_packed_mpoly_gcd},
    {0,                         (gr_funcptr) NULL},
};

void
_gr_ctx_init_fq_nmod_packed_from_ref(gr_ctx_t ctx, const void * fq_nmod_ctx)
{
    ctx->which_ring = GR_CTX_FQ_NMOD_PACKED;
    ctx->sizeof_elem = sizeof(ulong) * fq_nmod_ctx_degree((const fq_nmod_ctx_struct *) fq_nmod_ctx);
    GR_CTX_DATA_AS_PTR(ctx) = (fq_nmod_ctx_struct *) fq_nmod_ctx;
    ctx->size_limit = WORD_MAX;
    ctx->methods = _fq_nmod_packed_methods;

    if (!_fq_nmod_packed_methods_initialized)
    {
        gr_method_tab_init(_fq_nmod_packed_methods, _fq_nmod_packed_methods_input);
        _fq_nmod_packed_methods_initialized = 1;
    }
}

void
gr_ctx_init_fq_nmod_packed(gr_ctx_t ctx, ulong p, slong d, const char * var)
{
    fq_nmod_ctx_struct * fqctx = flint_malloc(sizeof(fq_nmod_ctx_struct));
    fq_nmod_ctx_init_ui(fqctx, p, d, var == NULL ? default_var : var);
    _gr_ctx_init_fq_nmod_packed_from_ref(ctx, fqctx);
}

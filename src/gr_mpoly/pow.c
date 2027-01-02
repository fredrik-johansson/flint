/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_mod.h"
#include "nmod.h"
#include "mpoly.h"
#include "gr_mpoly.h"

/* A = B^k for a monomial B */
static int
_gr_mpoly_pow_monomial(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t k, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, nfields = mctx->nfields;
    flint_bitcnt_t bits;
    fmpz * fields;
    int status;
    TMP_INIT;

    TMP_START;
    fields = TMP_ALLOC(nfields * sizeof(fmpz));
    for (i = 0; i < nfields; i++)
        fmpz_init(fields + i);

    mpoly_max_fields_fmpz(fields, B->exps, 1, B->bits, mctx);
    _fmpz_vec_scalar_mul_fmpz(fields, fields, nfields, k);
    bits = mpoly_fix_bits(1 + _fmpz_vec_max_bits(fields, nfields), mctx);

    if (A == B)
    {
        /* the coefficient first, then the exponents */
        status = gr_pow_fmpz(A->coeffs, B->coeffs, k, cctx);
        gr_mpoly_fit_length_reset_bits(A, 1, bits, ctx);
    }
    else
    {
        gr_mpoly_fit_length_reset_bits(A, 1, bits, ctx);
        status = gr_pow_fmpz(A->coeffs, B->coeffs, k, cctx);
    }

    mpoly_pack_vec_fmpz(A->exps, fields, bits, nfields, 1);
    _gr_mpoly_set_length(A, gr_is_zero(A->coeffs, cctx) != T_TRUE, ctx);

    for (i = 0; i < nfields; i++)
        fmpz_clear(fields + i);
    TMP_END;

    return status;
}

/* The prime p if the coefficient ring is commutative of prime
   characteristic p as far as is cheaply known, and p <= k (otherwise
   there is nothing to gain), else 0; prime_field is set if the ring is
   Z/pZ, where c^p = c. The characteristic is compared with k before its
   primality is tested. */
static ulong
_gr_ctx_prime_char_le(int * prime_field, const fmpz_t k, gr_ctx_t cctx)
{
    fmpz_t p;
    ulong res = 0;

    *prime_field = 0;

    if (cctx->which_ring == GR_CTX_NMOD)
    {
        ulong n = NMOD_CTX(cctx).n;
        if (fmpz_cmp_ui(k, n) >= 0 && gr_ctx_is_field(cctx) == T_TRUE)
        {
            *prime_field = 1;
            return n;
        }
        return 0;
    }

    if (cctx->which_ring == GR_CTX_FMPZ_MOD)
    {
        const fmpz_mod_ctx_struct * fctx = GR_CTX_DATA_AS_PTR(cctx);
        if (fmpz_cmp(k, fctx->n) >= 0 && fmpz_abs_fits_ui(fctx->n) &&
                gr_ctx_is_field(cctx) == T_TRUE)
        {
            *prime_field = 1;
            return fmpz_get_ui(fctx->n);
        }
        return 0;
    }

    /* the Frobenius identity holds in every commutative ring of prime
       characteristic p; some rings (nmod8, nmod32) report their modulus,
       prime or not */
    fmpz_init(p);
    if (gr_ctx_fq_prime(p, cctx) == GR_SUCCESS && fmpz_abs_fits_ui(p) &&
            fmpz_cmp(k, p) >= 0 && n_is_prime(fmpz_get_ui(p)) &&
            gr_ctx_is_commutative_ring(cctx) == T_TRUE)
        res = fmpz_get_ui(p);
    fmpz_clear(p);

    return res;
}

/* A = B^k by repeated multiplication: B^2 by squaring, then by B; this
   beats repeated squaring for sparse B, and the multiplications use the
   kernels of the ring. */
int
gr_mpoly_pow_rmul(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t T;
    int status = GR_SUCCESS;

    if (k == 0)
        return gr_mpoly_one(A, ctx);

    if (k == 1)
        return gr_mpoly_set(A, B, ctx);

    if (A == B)
    {
        gr_mpoly_init(T, ctx);
        status = gr_mpoly_pow_rmul(T, B, k, ctx);
        gr_mpoly_swap(A, T, ctx);
        gr_mpoly_clear(T, ctx);
        return status;
    }

    status |= gr_mpoly_sqr(A, B, ctx);
    if (k == 2)
        return status;

    gr_mpoly_init(T, ctx);
    for (k -= 2; k > 0 && status == GR_SUCCESS && A->length > 0; k--)
    {
        status |= gr_mpoly_mul(T, A, B, ctx);
        gr_mpoly_swap(A, T, ctx);
    }
    gr_mpoly_clear(T, ctx);

    return status;
}

/*
    A = B^k in characteristic p, for A != B and B of at least two terms.
    Since (sum c x^e)^(p^i) = sum c^(p^i) x^(p^i e), with k = sum k_i p^i,
    B^k is the product of the polynomials (B^(k_i))^(p^i), each B^(k_i)
    with its exponents inflated by p^i and its coefficients raised to the
    p^i-th power (the identity over Z/pZ, a Frobenius power over F_q).
    This makes huge exponents possible, the size of B^k being the product
    of the sizes of the B^(k_i).
*/
static int
_gr_mpoly_pow_char_p(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t k,
                        ulong p, int prime_field, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, e, nvars = GR_MPOLY_NVARS(ctx);
    slong sz = cctx->sizeof_elem;
    gr_mpoly_t S, T;
    fmpz * shift, * stride;
    fmpz_t q, pe;
    ulong ki;
    int status = GR_SUCCESS;

    gr_mpoly_init(S, ctx);
    gr_mpoly_init(T, ctx);
    shift = _fmpz_vec_init(nvars);
    stride = _fmpz_vec_init(nvars);
    fmpz_init_set(q, k);
    fmpz_init_set_ui(pe, 1);

    /* the size of the result is at most the product over the digits of the
       number of monomials of degree k_i in |B| terms */
    {
        double size = 1.0, t;
        slong d;

        while (!fmpz_is_zero(q))
        {
            ki = fmpz_fdiv_ui(q, p);
            fmpz_fdiv_q_ui(q, q, p);
            for (t = 1.0, d = 1; d <= (slong) ki && t < 1e300; d++)
                t = t * (double) (B->length - 1 + d) / (double) d;
            size *= t;
        }

        if (size > (double) ctx->size_limit || size > 1e18)
            status = GR_UNABLE;

        fmpz_set(q, k);
    }

    if (status == GR_SUCCESS)
        status |= gr_mpoly_one(A, ctx);

    for (e = 0; !fmpz_is_zero(q) && status == GR_SUCCESS; e++)
    {
        ki = fmpz_fdiv_ui(q, p);
        fmpz_fdiv_q_ui(q, q, p);

        if (ki != 0)
        {
            /* S = B^(ki) */
            if (ki == 1)
                status |= gr_mpoly_set(S, B, ctx);
            else
                status |= gr_mpoly_pow_rmul(S, B, ki, ctx);

            /* S = S^(p^e) */
            if (e > 0 && status == GR_SUCCESS)
            {
                for (i = 0; i < nvars; i++)
                    fmpz_set(stride + i, pe);
                status |= gr_mpoly_inflate(S, S, shift, stride, ctx);

                if (!prime_field)
                {
                    for (j = 0; j < S->length && status == GR_SUCCESS; j++)
                    {
                        gr_ptr c = GR_ENTRY(S->coeffs, j, sz);
                        if (gr_fq_frobenius(c, c, e, cctx) != GR_SUCCESS)
                            status |= gr_pow_fmpz(c, c, pe, cctx);
                    }
                }
            }

            if (gr_mpoly_is_one(A, ctx) == T_TRUE)
            {
                gr_mpoly_swap(A, S, ctx);
            }
            else
            {
                status |= gr_mpoly_mul(T, A, S, ctx);
                gr_mpoly_swap(A, T, ctx);
            }
        }

        fmpz_mul_ui(pe, pe, p);
    }

    gr_mpoly_clear(S, ctx);
    gr_mpoly_clear(T, ctx);
    _fmpz_vec_clear(shift, nvars);
    _fmpz_vec_clear(stride, nvars);
    fmpz_clear(q);
    fmpz_clear(pe);

    return status;
}

int
gr_mpoly_pow_ui_generic(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx)
{
    ulong p;
    int prime_field, status = GR_SUCCESS;

    if (k == 0)
        return gr_mpoly_one(A, ctx);

    if (B->length == 0)
        return gr_mpoly_zero(A, ctx);

    if (k == 1)
        return gr_mpoly_set(A, B, ctx);

    if (B->length == 1)
    {
        fmpz_t kk;
        fmpz_init_set_ui(kk, k);
        status = _gr_mpoly_pow_monomial(A, B, kk, ctx);
        fmpz_clear(kk);
        return status;
    }

    if (A == B)
    {
        gr_mpoly_t T;
        gr_mpoly_init(T, ctx);
        status = gr_mpoly_pow_ui_generic(T, B, k, ctx);
        gr_mpoly_swap(A, T, ctx);
        gr_mpoly_clear(T, ctx);
        return status;
    }

    {
        fmpz_t kk;
        fmpz_init_set_ui(kk, k);
        p = _gr_ctx_prime_char_le(&prime_field, kk, GR_MPOLY_CCTX(ctx));
        if (p == 0)
            status = gr_mpoly_pow_rmul(A, B, k, ctx);
        else
            status = _gr_mpoly_pow_char_p(A, B, kk, p, prime_field, ctx);
        fmpz_clear(kk);
    }

    return status;
}

/* B^k for k < 0: only units have inverses, which over an integral domain
   are the constants with invertible coefficients */
static int
_gr_mpoly_pow_fmpz_neg(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t k, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong N = mpoly_words_per_exp(B->bits, GR_MPOLY_MCTX(ctx));

    if (B->length == 0)
        return GR_DOMAIN;

    if (B->length == 1 && mpoly_monomial_is_zero(B->exps, N))
    {
        gr_ptr c;
        fmpz_t e;
        int status;

        GR_TMP_INIT(c, cctx);
        fmpz_init(e);
        fmpz_neg(e, k);
        status = gr_inv(c, B->coeffs, cctx);
        if (status == GR_SUCCESS)
            status = gr_pow_fmpz(c, c, e, cctx);
        if (status == GR_SUCCESS)
            status = gr_mpoly_set_scalar(A, c, ctx);
        fmpz_clear(e);
        GR_TMP_CLEAR(c, cctx);
        return status;
    }

    return (gr_ctx_is_integral_domain(cctx) == T_TRUE) ? GR_DOMAIN : GR_UNABLE;
}

int
gr_mpoly_pow_fmpz(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t k, gr_mpoly_ctx_t ctx)
{
    if (fmpz_sgn(k) < 0)
        return _gr_mpoly_pow_fmpz_neg(A, B, k, ctx);

    if (fmpz_abs_fits_ui(k))
        return gr_mpoly_pow_ui(A, B, fmpz_get_ui(k), ctx);

    if (B->length == 0)
        return gr_mpoly_zero(A, ctx);

    if (B->length == 1)
        return _gr_mpoly_pow_monomial(A, B, k, ctx);

    /* in characteristic p the powers of p are cheap; otherwise a power of
       a polynomial of several terms this large does not fit */
    {
        int prime_field, status;
        ulong p = _gr_ctx_prime_char_le(&prime_field, k, GR_MPOLY_CCTX(ctx));

        if (p == 0)
            return GR_UNABLE;

        if (A == B)
        {
            gr_mpoly_t T;
            gr_mpoly_init(T, ctx);
            status = _gr_mpoly_pow_char_p(T, B, k, p, prime_field, ctx);
            gr_mpoly_swap(A, T, ctx);
            gr_mpoly_clear(T, ctx);
            return status;
        }

        return _gr_mpoly_pow_char_p(A, B, k, p, prime_field, ctx);
    }
}

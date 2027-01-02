/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "fmpz.h"
#include "fmpq.h"
#include "fmpz_vec.h"
#include "ulong_extras.h"
#include "nmod.h"
#include "nmod_mat.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mat.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "fq_nmod.h"
#include "gr_mpoly.h"
#include <stdlib.h>
#include "thread_pool.h"
#include "thread_support.h"


/* the dense methods (degree bounds by univariate images, Brown's algorithm)
   decline degrees above EST_MAX_FREE_DEGREE that exceed
   EST_MAX_DEGREE_PER_TERM times the terms of the inputs */
#define EST_MAX_FREE_DEGREE (WORD(1) << 20)
#define EST_MAX_DEGREE_PER_TERM 256

/*
    The GCD dispatch: _gr_mpoly_gcd_cofactors_reduce does the cheap
    reductions that the typed modules shared: a gcd with a single term,
    cofactors that are monomials, essential parts (the polynomials divided
    by their monomial contents) without a common variable, a univariate gcd
    (gr_poly_gcd), and a variable of only one essential part (the gcd is
    then a gcd with the content in that variable). Exponents of more than a
    word are deflated and repacked first. What remains is deflated to the
    essential parts and their common stride and handed to a core: a typed
    module's (Brown, Zippel, Hensel), or the generic one below, which after
    a trial division takes the gcd of the contents with respect to one
    variable (by recursion) times the primitive part of the subresultant
    pseudo-GCD of the primitive parts. The cofactors are carried through
    every reduction.

    The generic version works over any exact coefficient ring that is a
    field or a unique factorization domain with gcds (GR_UNABLE otherwise);
    every result is made canonical as by gr_mpoly_canonical_associate.
*/

static int _gr_mpoly_gcd_rec(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
static int _gcd_core_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data);

/* whether Brown's algorithm and the multimodular GCD take Zippel's images:
   never (Brown's dense algorithm), by the rules of _zip_choose, or wherever
   they can (forced Zippel) */
#define ZIP_NEVER 0
#define ZIP_AUTO 1
#define ZIP_ALWAYS 2

static int _gr_mpoly_gcd_brown_zip(gr_mpoly_t G, gr_mpoly_t Abar,
        gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_gcd_limits_struct * L, int zip, gr_mpoly_ctx_t ctx);

static int _gcd_core_forced(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data);

/* Brown's algorithm alone: GR_UNABLE where it fails (too few points), so
   that its images do not fall back to slower cores; data, if not NULL,
   points to the mode of Zippel's images (ZIP_AUTO otherwise) */
static int
_gcd_core_brown_only(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)
{
    return _gr_mpoly_gcd_brown_zip(G, Abar, Bbar, A, B, L,
                    (data == NULL) ? ZIP_AUTO : *(const int *) data, ctx);
}

static int
_is_field(gr_mpoly_ctx_t ctx)
{
    return gr_ctx_is_field(GR_MPOLY_CCTX(ctx)) == T_TRUE;
}

/* c = the content of the coefficients of A; over a field any nonzero
   constant will do, as the result is made canonical in the end */
static int
_coeff_content(gr_ptr c, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);

    if (_is_field(ctx))
        return gr_one(c, cctx);

    return _gr_vec_content(c, A->coeffs, A->length, cctx);
}

/* c = gcd(c, the coefficients of vec), stopping when it is one: starting
   from a small c this avoids the gcds of the large coefficients of vec */
static int
_content_chained(gr_ptr c, gr_srcptr vec, slong len, gr_ctx_t cctx)
{
    slong i, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    if (cctx->which_ring == GR_CTX_FMPZ)
    {
        _fmpz_vec_content_chained(c, vec, len, c);
        return GR_SUCCESS;
    }

    for (i = 0; i < len && status == GR_SUCCESS; i++)
    {
        if (gr_is_one(c, cctx) == T_TRUE)
            break;
        status |= gr_gcd(c, c, GR_ENTRY(vec, i, sz), cctx);
    }

    return status;
}

/* c = the gcd of the contents of the coefficients of A and B */
static int
_coeff_content2(gr_ptr c, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    int status;

    if (_is_field(ctx))
        return gr_one(c, cctx);

    /* the shorter first, then chained through the other */
    if (A->length > B->length)
    {
        const gr_mpoly_struct * T = A;
        A = B;
        B = T;
    }

    status = _gr_vec_content(c, A->coeffs, A->length, cctx);
    status |= _content_chained(c, B->coeffs, B->length, cctx);

    return status;
}

/* G = u G with the unit u making G canonical, and the cofactors
   (either may be NULL) divided by u */
static int
_canonicalise(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong sz = cctx->sizeof_elem;
    gr_ptr u, v;
    int status;

    if (G->length == 0 || gr_is_one(G->coeffs, cctx) == T_TRUE)
        return GR_SUCCESS;

    GR_TMP_INIT2(u, v, cctx);
    status = gr_canonical_associate(G->coeffs, u, G->coeffs, cctx);
    if (gr_is_one(u, cctx) != T_TRUE)
    {
        status |= _gr_vec_mul_scalar(GR_ENTRY(G->coeffs, 1, sz), GR_ENTRY(G->coeffs, 1, sz),
                                                        G->length - 1, u, cctx);
        /* the cofactors times the inverse of the unit u, inverted once */
        if (Abar != NULL || Bbar != NULL)
            status |= gr_inv(v, u, cctx);
        if (Abar != NULL)
            status |= _gr_vec_mul_scalar(Abar->coeffs, Abar->coeffs, Abar->length, v, cctx);
        if (Bbar != NULL)
            status |= _gr_vec_mul_scalar(Bbar->coeffs, Bbar->coeffs, Bbar->length, v, cctx);
    }
    GR_TMP_CLEAR2(u, v, cctx);

    return status;
}

/* G = the gcd of the coefficients of A with respect to the variable of the
   univariate form, folded into G (which may start as zero) */
static int
_univar_content(gr_mpoly_t G, const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx,
                                gr_mpoly_gcd_core_func core, void * data)
{
    slong i;
    int status = GR_SUCCESS;

    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        if (gr_mpoly_is_one(G, ctx) == T_TRUE)
            break;
        status |= _gr_mpoly_gcd_cofactors_reduce(G, NULL, NULL, G,
                                            A->coeffs + i, ctx, core, data);
    }

    return status;
}

/* Q = c x^e, exponents e as fmpz */
static int
_set_term_ffmpz(gr_mpoly_t Q, gr_srcptr c, const fmpz * e, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_fit_length_reset_bits(Q, 1, bits, ctx);
    mpoly_set_monomial_ffmpz(Q->exps, e, bits, GR_MPOLY_MCTX(ctx));
    _gr_mpoly_set_length(Q, 1, ctx);
    return gr_set(Q->coeffs, c, GR_MPOLY_CCTX(ctx));
}

/* Q = A / T for a single term T dividing every term of A (Q may be A) */
static int
_div_by_term(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t T, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = mctx->nvars;
    fmpz * e;
    int status = GR_SUCCESS;

    FLINT_ASSERT(T->length == 1 && Q != T);

    e = _fmpz_vec_init(nvars);
    mpoly_get_monomial_ffmpz(e, T->exps, T->bits, mctx);

    if (Q != A)
        status |= gr_mpoly_set(Q, A, ctx);
    if (gr_is_one(T->coeffs, cctx) != T_TRUE)
        status |= _gr_vec_divexact_scalar(Q->coeffs, Q->coeffs, Q->length, T->coeffs, cctx);
    mpoly_monomials_shift_right_ffmpz(Q->exps, Q->bits, Q->length, e, mctx);

    _fmpz_vec_clear(e, nvars);

    return status;
}

/* G = c x^e made canonical, for exponents e of at most FLINT_BITS bits */
static int
_set_term_canonical_ui(gr_mpoly_t G, gr_srcptr c, const ulong * e,
                                    flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    int status;

    gr_mpoly_fit_length_reset_bits(G, 1, bits, ctx);
    mpoly_set_monomial_ui(G->exps, e, bits, GR_MPOLY_MCTX(ctx));
    _gr_mpoly_set_length(G, 1, ctx);

    /* over a field the canonical term is monic */
    if (_is_field(ctx))
    {
        status = gr_one(G->coeffs, cctx);
    }
    else
    {
        gr_ptr u;
        GR_TMP_INIT(u, cctx);
        status = gr_canonical_associate(G->coeffs, u, c, cctx);
        GR_TMP_CLEAR(u, cctx);
    }

    return status;
}

/* Q = A / (c x^e) where this term divides every term of A, for exponents
   e of at most FLINT_BITS bits; c = NULL means one */
static int
_div_by_term_ui(gr_mpoly_t Q, const gr_mpoly_t A, gr_srcptr c,
                                        const ulong * e, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    int status = GR_SUCCESS;

    if (Q != A)
        status |= gr_mpoly_set(Q, A, ctx);
    if (c != NULL)
        status |= _gr_vec_divexact_scalar(Q->coeffs, Q->coeffs, Q->length, c, cctx);
    mpoly_monomials_shift_right_ui(Q->exps, Q->bits, Q->length, e, GR_MPOLY_MCTX(ctx));

    return status;
}

/* G = gcd(A, B) = c x^e is a term (exponents of at most FLINT_BITS bits),
   with the cofactors */
static int
_set_gcd_term_ui(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_srcptr c,
            const ulong * e, gr_mpoly_ctx_t ctx)
{
    gr_srcptr g;
    int status;

    status = _set_term_canonical_ui(G, c, e, FLINT_MIN(A->bits, B->bits), ctx);

    g = (gr_is_one(G->coeffs, GR_MPOLY_CCTX(ctx)) == T_TRUE) ? NULL : G->coeffs;
    if (Abar != NULL)
        status |= _div_by_term_ui(Abar, A, g, e, ctx);
    if (Bbar != NULL)
        status |= _div_by_term_ui(Bbar, B, g, e, ctx);

    return status;
}

/* B is a single term: the gcd is a term, its exponents the minima of the
   exponents and its coefficient the gcd of the coefficient contents */
static int
_gcd_term(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = mctx->nvars;
    flint_bitcnt_t bits = FLINT_MIN(A->bits, B->bits);
    fmpz * e;
    gr_ptr c;
    gr_mpoly_t M;
    int status;

    FLINT_ASSERT(A->length > 0);
    FLINT_ASSERT(B->length == 1);

    if (A->bits <= FLINT_BITS && B->bits <= FLINT_BITS)
    {
        ulong * Amin, * Bexp, * fields;
        slong j;
        TMP_INIT;

        TMP_START;
        Amin = TMP_ALLOC((2 * nvars + mctx->nfields) * sizeof(ulong));
        Bexp = Amin + nvars;
        fields = Bexp + nvars;

        /* the minima, word-parallel on the packed exponents */
        mpoly_min_fields_ui_sp(fields, A->exps, A->length, A->bits, mctx);
        mpoly_get_monomial_ui_unpacked_ui(Amin, fields, mctx);
        mpoly_get_monomial_ui(Bexp, B->exps, B->bits, mctx);
        for (j = 0; j < nvars; j++)
            Amin[j] = FLINT_MIN(Amin[j], Bexp[j]);

        GR_TMP_INIT(c, cctx);
        status = GR_SUCCESS;
        if (!_is_field(ctx))
        {
            /* gcd(b, content(A)), from b */
            status |= gr_set(c, B->coeffs, cctx);
            status |= _content_chained(c, A->coeffs, A->length, cctx);
        }
        if (status == GR_SUCCESS)
            status = _set_gcd_term_ui(G, Abar, Bbar, A, B, c, Amin, ctx);
        GR_TMP_CLEAR(c, cctx);

        TMP_END;
        return status;
    }

    GR_TMP_INIT(c, cctx);
    gr_mpoly_init(M, ctx);
    e = _fmpz_vec_init(2 * nvars);

    status = GR_SUCCESS;
    if (_is_field(ctx))
    {
        status |= gr_one(c, cctx);
    }
    else
    {
        status |= gr_set(c, B->coeffs, cctx);
        status |= _content_chained(c, A->coeffs, A->length, cctx);
    }
    status |= gr_mpoly_monomial_content(M, A, ctx);

    if (status == GR_SUCCESS && M->length != 0)
    {
        mpoly_get_monomial_ffmpz(e, M->exps, M->bits, mctx);
        mpoly_get_monomial_ffmpz(e + nvars, B->exps, B->bits, mctx);
        _fmpz_vec_min_inplace(e, e + nvars, nvars);

        status |= _set_term_ffmpz(G, c, e, bits, ctx);
        status |= gr_mpoly_canonical_associate(G, NULL, G, ctx);

        if (Abar != NULL)
            status |= _div_by_term(Abar, A, G, ctx);
        if (Bbar != NULL)
            status |= _div_by_term(Bbar, B, G, ctx);
    }
    else if (status == GR_SUCCESS)
    {
        status = GR_UNABLE;
    }

    _fmpz_vec_clear(e, 2 * nvars);
    gr_mpoly_clear(M, ctx);
    GR_TMP_CLEAR(c, cctx);

    return status;
}

/*
    A and B have the same length and the same spread of exponents. Check
    whether A = a mA P and B = b mB P for monomials mA, mB; if so, G is P
    up to the gcd of the coefficient contents, and the cofactors are terms.
*/
static int
_try_monomial_cofactors(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, int * done,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, nvars = mctx->nvars, sz = cctx->sizeof_elem;
    gr_ptr s, t, cA, g;
    fmpz * Abarexps;
    int status = GR_SUCCESS;

    *done = 0;

    FLINT_ASSERT(A->length == B->length);

    GR_TMP_INIT4(s, t, cA, g, cctx);

    /* the trailing terms first: the most likely to differ */
    for (i = A->length - 1; i > 0; i--)
    {
        status |= gr_mul(s, GR_ENTRY(A->coeffs, i, sz), B->coeffs, cctx);
        status |= gr_mul(t, GR_ENTRY(B->coeffs, i, sz), A->coeffs, cctx);
        if (status != GR_SUCCESS || gr_equal(s, t, cctx) != T_TRUE)
            goto cleanup;
    }

    Abarexps = _fmpz_vec_init(2 * nvars);

    if (mpoly_monomial_cofactors(Abarexps, Abarexps + nvars,
                        A->exps, A->bits, B->exps, B->bits, A->length, mctx))
    {
        status |= gr_mpoly_set(G, A, ctx);
        mpoly_monomials_shift_right_ffmpz(G->exps, G->bits, G->length,
                                                            Abarexps, mctx);

        if (!_is_field(ctx))
        {
            status |= _gr_vec_content(cA, A->coeffs, A->length, cctx);
            status |= _coeff_content2(g, A, B, ctx);
            status |= _gr_vec_divexact_scalar(G->coeffs, G->coeffs, G->length, cA, cctx);
            status |= _gr_vec_mul_scalar(G->coeffs, G->coeffs, G->length, g, cctx);
        }

        status |= gr_mpoly_canonical_associate(G, NULL, G, ctx);

        /* A = (A_0 / G_0) x^Abarexps G */
        if (Abar != NULL)
        {
            status |= gr_divexact(s, A->coeffs, G->coeffs, cctx);
            status |= _set_term_ffmpz(Abar, s, Abarexps, A->bits, ctx);
        }

        if (Bbar != NULL)
        {
            status |= gr_divexact(s, B->coeffs, G->coeffs, cctx);
            status |= _set_term_ffmpz(Bbar, s, Abarexps + nvars, B->bits, ctx);
        }

        *done = (status == GR_SUCCESS);
    }

    _fmpz_vec_clear(Abarexps, 2 * nvars);

cleanup:
    GR_TMP_CLEAR4(s, t, cA, g, cctx);

    return status;
}

/* the exponent of a variable in term i, for bits <= FLINT_BITS */
static ulong
_term_var_exp(const gr_mpoly_t A, slong i, slong off, slong shift, ulong mask, slong N)
{
    return (A->exps[N * i + off] >> shift) & mask;
}

/* a = A deflated in the variable v (A depends on no other variable after
   removing its monomial content): a[k] is the coefficient of x_v^(shift + k s) */
static int
_to_poly(gr_poly_t a, const gr_mpoly_t A, slong v, ulong shift, ulong s,
                                                        gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, off, sh, N = mpoly_words_per_exp(A->bits, mctx), sz = cctx->sizeof_elem;
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - A->bits);
    slong len;
    int status = GR_SUCCESS;

    mpoly_gen_offset_shift_sp(&off, &sh, v, A->bits, mctx);

    len = (_term_var_exp(A, 0, off, sh, mask, N) - shift) / s + 1;
    gr_poly_fit_length(a, len, cctx);
    status |= _gr_vec_zero(a->coeffs, len, cctx);

    if (_gr_ctx_has_shallow_elements(cctx))
    {
        for (i = 0; i < A->length; i++)
        {
            ulong k = (_term_var_exp(A, i, off, sh, mask, N) - shift) / s;
            memcpy(GR_ENTRY(a->coeffs, k, sz), GR_ENTRY(A->coeffs, i, sz), sz);
        }
    }
    else
    {
        for (i = 0; i < A->length; i++)
        {
            ulong k = (_term_var_exp(A, i, off, sh, mask, N) - shift) / s;
            status |= gr_set(GR_ENTRY(a->coeffs, k, sz), GR_ENTRY(A->coeffs, i, sz), cctx);
        }
    }

    _gr_poly_set_length(a, len, cctx);

    return status;
}

/* G = x^e g(x_v^s), e a monomial of bits <= FLINT_BITS */
static int
_from_poly(gr_mpoly_t G, const gr_poly_t g, slong v, const ulong * e,
                        ulong s, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, k, N, nvars = mctx->nvars, sz = cctx->sizeof_elem;
    int shallow = _gr_ctx_has_shallow_elements(cctx);
    ulong * t;
    int status = GR_SUCCESS;
    TMP_INIT;

    TMP_START;
    t = TMP_ALLOC(nvars * sizeof(ulong));
    for (i = 0; i < nvars; i++)
        t[i] = e[i];

    /* the degree may need more bits than the inputs */
    t[v] = e[v] + (g->length - 1) * s;
    bits = FLINT_MAX(bits, mpoly_exp_bits_required_ui(t, mctx));
    bits = mpoly_fix_bits(bits, mctx);
    N = mpoly_words_per_exp(bits, mctx);

    gr_mpoly_fit_length_reset_bits(G, g->length, bits, ctx);

    /* the terms differ only in x_v: higher powers first in every order */
    k = 0;
    for (i = g->length - 1; i >= 0; i--)
    {
        if (gr_is_zero(GR_ENTRY(g->coeffs, i, sz), cctx) == T_TRUE)
            continue;
        t[v] = e[v] + i * s;
        mpoly_set_monomial_ui(G->exps + N * k, t, bits, mctx);
        if (shallow)
            memcpy(GR_ENTRY(G->coeffs, k, sz), GR_ENTRY(g->coeffs, i, sz), sz);
        else
            status |= gr_set(GR_ENTRY(G->coeffs, k, sz), GR_ENTRY(g->coeffs, i, sz), cctx);
        k++;
    }
    _gr_mpoly_set_length(G, k, ctx);

    TMP_END;

    return status;
}

/* t = a / g exactly, lenA >= lenG; with a basecase division without
   inversions when g is monic and the quotient or g is short (the generic
   exact division inverts the leading and trailing coefficients, which
   costs more than the whole division for small polynomials over fmpz_mod) */
static int
_poly_divexact(gr_poly_t t, const gr_poly_t a, const gr_poly_t g, gr_ctx_t cctx)
{
    slong lenQ = a->length - g->length + 1, sz = cctx->sizeof_elem;
    gr_srcptr lc = GR_ENTRY(g->coeffs, g->length - 1, sz);
    int status;

    gr_poly_fit_length(t, lenQ, cctx);
    if (FLINT_MIN(lenQ, g->length) <= 32 && gr_is_one(lc, cctx) == T_TRUE)
        status = _gr_poly_div_basecase_preinv1(t->coeffs, a->coeffs, a->length,
                                                g->coeffs, g->length, lc, cctx);
    else
        status = _gr_poly_divexact(t->coeffs, a->coeffs, a->length,
                                                g->coeffs, g->length, cctx);
    _gr_poly_set_length(t, lenQ, cctx);

    return status;
}

#define UNIVAR_MAX_FREE_LENGTH 16777216.0     /* 2^24 */
#define UNIVAR_MAX_LENGTH_PER_TERM 1024.0

/* ess(A) and ess(B) depend only on x_v: a univariate gcd. Not done (*done
   = 0) where the coefficient ring has no univariate gcd; GR_UNABLE (done)
   where the dense polynomials would be far longer than the inputs. */
static int
_try_univar(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, int * done,
            const gr_mpoly_t A, const gr_mpoly_t B,
            slong v, const ulong * Amax, const ulong * Amin,
            const ulong * Bmax, const ulong * Bmin, const ulong * Gmin,
            ulong s, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong j, nvars = GR_MPOLY_NVARS(ctx), sz = cctx->sizeof_elem;
    slong la = (Amax[v] - Amin[v]) / s + 1, lb = (Bmax[v] - Bmin[v]) / s + 1;
    slong tot = la + lb + FLINT_MIN(la, lb) + FLINT_MAX(la, lb);
    gr_poly_t a, b, g, t;
    gr_ptr block;
    ulong * e;
    int status;
    TMP_INIT;

    *done = 0;

    /* no dense polynomials out of all proportion to the terms (x^(2^36)
       + 1 aborted on the allocation): not computed */
    if ((double) la + lb > UNIVAR_MAX_FREE_LENGTH &&
        (double) la + lb > UNIVAR_MAX_LENGTH_PER_TERM * (double) (A->length + B->length))
    {
        *done = 1;
        return GR_UNABLE;
    }

    TMP_START;

    /* one block for the four polynomials, which never grow */
    GR_TMP_INIT_VEC(block, tot, cctx);
    a->coeffs = block;
    a->alloc = la;
    a->length = 0;
    b->coeffs = GR_ENTRY(block, la, sz);
    b->alloc = lb;
    b->length = 0;
    g->coeffs = GR_ENTRY(block, la + lb, sz);
    g->alloc = FLINT_MIN(la, lb);
    g->length = 0;
    t->coeffs = GR_ENTRY(block, la + lb + FLINT_MIN(la, lb), sz);
    t->alloc = FLINT_MAX(la, lb);
    t->length = 0;
    e = TMP_ALLOC(nvars * sizeof(ulong));

    status = _to_poly(a, A, v, Amin[v], s, ctx);
    status |= _to_poly(b, B, v, Bmin[v], s, ctx);

    /* the underscore functions: the result is made canonical below */
    if (status == GR_SUCCESS)
    {
        const gr_poly_struct * p = (a->length >= b->length) ? a : b;
        const gr_poly_struct * q = (a->length >= b->length) ? b : a;
        slong lenG;

        gr_poly_fit_length(g, q->length, cctx);
        if (_gr_poly_gcd(g->coeffs, &lenG, p->coeffs, p->length,
                                    q->coeffs, q->length, cctx) == GR_SUCCESS && lenG > 0)
        {
            _gr_poly_set_length(g, lenG, cctx);
            /* monic over a field, so that the cofactors need no inverses */
            if (_is_field(ctx) && gr_is_one(GR_ENTRY(g->coeffs, lenG - 1, cctx->sizeof_elem), cctx) != T_TRUE)
                status |= gr_poly_canonical_associate(g, NULL, g, cctx);
            status |= _from_poly(G, g, v, Gmin, s, FLINT_MIN(A->bits, B->bits), ctx);

            if (Abar != NULL)
            {
                for (j = 0; j < nvars; j++)
                    e[j] = Amin[j] - Gmin[j];
                status |= _poly_divexact(t, a, g, cctx);
                status |= _from_poly(Abar, t, v, e, s, A->bits, ctx);
            }

            if (Bbar != NULL)
            {
                for (j = 0; j < nvars; j++)
                    e[j] = Bmin[j] - Gmin[j];
                status |= _poly_divexact(t, b, g, cctx);
                status |= _from_poly(Bbar, t, v, e, s, B->bits, ctx);
            }

            status |= _canonicalise(G, Abar, Bbar, ctx);
            *done = (status == GR_SUCCESS);
        }
    }

    GR_TMP_CLEAR_VEC(block, tot, cctx);
    TMP_END;

    return status;
}

/* the cofactors (either may be NULL) by exact division */
static int
_cofactors_by_division(gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A,
                            const gr_mpoly_t B, const gr_mpoly_t G, gr_mpoly_ctx_t ctx)
{
    int status = GR_SUCCESS;

    if (Abar != NULL)
        status |= gr_mpoly_divides(Abar, A, G, ctx);
    if (Bbar != NULL && status == GR_SUCCESS)
        status |= gr_mpoly_divides(Bbar, B, G, ctx);

    /* the division should have been exact */
    if (status == GR_DOMAIN)
        status = GR_UNABLE;

    return status;
}

/*
    ess(B) depends on x_v only and ess(A) on more variables: B = m b(x_v^s)
    for a monomial m, every divisor of B is a monomial times a divisor of b,
    and a univariate d divides A exactly when it divides each coefficient of
    A as a polynomial in the variables other than x_v, so

        gcd(A, B) = x^Gmin gcd(b, the coefficients of A)(x_v^s),

    all univariate. This densifies, so only for deflated degrees up to
    UNIVAR_DIVISOR_MAX_DEG (about where it stops beating the recursion
    through _gcd_missing_var, measured over fmpz with p-gcd_univar).
*/
#define UNIVAR_DIVISOR_MAX_DEG 100

/* sort perm by the corresponding keys, using tmp as scratch */
static void
_sort_by_key(slong * perm, slong * tmp, slong len, const ulong * keys, slong N)
{
    slong width, i;

    for (width = 1; width < len; width *= 2)
    {
        for (i = 0; i < len; i += 2 * width)
        {
            slong a = i;
            slong b = FLINT_MIN(i + width, len);
            slong mid = b, right = FLINT_MIN(i + 2 * width, len);
            slong k = i;

            while (a < mid && b < right)
                tmp[k++] = mpoly_monomial_lt_nomask(keys + N * perm[b],
                                keys + N * perm[a], N) ? perm[b++] : perm[a++];
            while (a < mid)
                tmp[k++] = perm[a++];
            while (b < right)
                tmp[k++] = perm[b++];
        }

        for (i = 0; i < len; i++)
            perm[i] = tmp[i];
    }
}

/* c = the coefficient of A of the terms perm[i0 .. i1-1] in x_v, deflated */
static int
_group_poly(gr_poly_t c, const gr_mpoly_t A, const slong * perm, slong i0, slong i1,
        slong N, slong off, slong sh, ulong mask, ulong shift, ulong s, gr_ctx_t cctx)
{
    slong i, len = 0, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    for (i = i0; i < i1; i++)
        len = FLINT_MAX(len, (slong) ((((A->exps[N * perm[i] + off] >> sh) & mask) - shift) / s) + 1);

    gr_poly_fit_length(c, len, cctx);
    status |= _gr_vec_zero(c->coeffs, len, cctx);
    for (i = i0; i < i1; i++)
    {
        ulong k = (((A->exps[N * perm[i] + off] >> sh) & mask) - shift) / s;
        status |= gr_set(GR_ENTRY(c->coeffs, k, sz), GR_ENTRY(A->coeffs, perm[i], sz), cctx);
    }
    _gr_poly_set_length(c, len, cctx);
    _gr_poly_normalise(c, cctx);

    return status;
}

/* g = gcd(g, c), not canonical, using t as scratch; both nonzero */
static int
_poly_gcd_inplace(gr_poly_t g, gr_poly_t t, const gr_poly_t c, gr_ctx_t cctx)
{
    const gr_poly_struct * p = (g->length >= c->length) ? g : c;
    const gr_poly_struct * q = (g->length >= c->length) ? c : g;
    slong lenG;
    int status;

    gr_poly_fit_length(t, q->length, cctx);
    status = _gr_poly_gcd(t->coeffs, &lenG, p->coeffs, p->length, q->coeffs, q->length, cctx);
    if (status == GR_SUCCESS && lenG == 0)
        status = GR_UNABLE;
    _gr_poly_set_length(t, (status == GR_SUCCESS) ? lenG : 0, cctx);
    gr_poly_swap(g, t, cctx);

    return status;
}

/* g is a unit */
static int
_poly_is_unit(const gr_poly_t g, gr_ctx_t cctx)
{
    return g->length == 1 && gr_is_invertible(g->coeffs, cctx) == T_TRUE;
}

static int
_try_univar_divisor(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, int * done,
            const gr_mpoly_t A, const gr_mpoly_t B, slong v,
            const ulong * Amin, const ulong * Bmin, const ulong * Gmin,
            ulong s, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, Alen = A->length;
    slong N = mpoly_words_per_exp_sp(A->bits, mctx);
    slong off, sh;
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - A->bits);
    ulong * oneexp, * keys;
    slong * perm, * scratch;
    gr_poly_t g, c, t;
    int status = GR_SUCCESS;
    TMP_INIT;

    *done = 0;

    TMP_START;
    oneexp = TMP_ALLOC(N * sizeof(ulong));
    mpoly_gen_monomial_sp(oneexp, v, A->bits, mctx);
    mpoly_gen_offset_shift_sp(&off, &sh, v, A->bits, mctx);

    gr_poly_init(g, cctx);
    gr_poly_init(c, cctx);
    gr_poly_init(t, cctx);

    keys = flint_malloc(N * Alen * sizeof(ulong));
    perm = flint_malloc(2 * Alen * sizeof(slong));
    scratch = perm + Alen;

    status |= _to_poly(g, B, v, Bmin[v], s, ctx);

    /* the coefficients of A in the other variables are the groups of terms
       with equal keys (exponents without x_v); the running gcd is usually
       trivial after the first group, so take that one before sorting */
    for (i = 0; i < Alen; i++)
    {
        ulong e = (A->exps[N * i + off] >> sh) & mask;
        mpoly_monomial_msub(keys + N * i, A->exps + N * i, e, oneexp, N);
    }

    j = 0;
    for (i = 0; i < Alen; i++)
        if (mpoly_monomial_equal(keys, keys + N * i, N))
            perm[j++] = i;

    status |= _group_poly(c, A, perm, 0, j, N, off, sh, mask, Amin[v], s, cctx);
    if (status == GR_SUCCESS && _poly_gcd_inplace(g, t, c, cctx) != GR_SUCCESS)
        goto cleanup;

    if (!_poly_is_unit(g, cctx))
    {
        for (i = 0; i < Alen; i++)
            perm[i] = i;
        _sort_by_key(perm, scratch, Alen, keys, N);

        for (i = 0; i < Alen && status == GR_SUCCESS && !_poly_is_unit(g, cctx); i = j)
        {
            for (j = i + 1; j < Alen && mpoly_monomial_equal(keys + N * perm[i],
                                                    keys + N * perm[j], N); j++)
                ;
            status |= _group_poly(c, A, perm, i, j, N, off, sh, mask, Amin[v], s, cctx);
            if (status == GR_SUCCESS && _poly_gcd_inplace(g, t, c, cctx) != GR_SUCCESS)
                goto cleanup;
        }
    }

    if (status == GR_SUCCESS)
    {
        status |= _from_poly(G, g, v, Gmin, s, FLINT_MIN(A->bits, B->bits), ctx);
        status |= _canonicalise(G, NULL, NULL, ctx);
        if (status == GR_SUCCESS)
            status |= _cofactors_by_division(Abar, Bbar, A, B, G, ctx);
        *done = (status == GR_SUCCESS);
    }

cleanup:
    flint_free(keys);
    flint_free(perm);
    gr_poly_clear(g, cctx);
    gr_poly_clear(c, cctx);
    gr_poly_clear(t, cctx);
    TMP_END;

    return status;
}


/* x_v is in ess(A) but not in ess(B): gcd(A, B) is gcd(B, the content of A
   with respect to x_v) times x_v^min(Amin_v, Bmin_v) */
static int
_gcd_missing_var(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
                    const gr_mpoly_t A, const gr_mpoly_t B,
                    slong v, ulong Aminv, ulong Bminv, gr_mpoly_ctx_t ctx,
                    gr_mpoly_gcd_core_func core, void * data)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_mpoly_univar_t Au;
    gr_mpoly_t M;
    ulong * e;
    int status;

    gr_mpoly_univar_init(Au, ctx);
    gr_mpoly_init(M, ctx);

    /* gcds of other pairs: not with the data of this one for the generic
       core, where it says that its estimates were run; with it for the
       others (the algorithm, the Zippel mode) */
    status = gr_mpoly_to_univar(Au, A, v, ctx);
    status |= gr_mpoly_set(G, B, ctx);
    if (status == GR_SUCCESS)
        status |= _univar_content(G, Au, ctx, core,
                                  (core == _gcd_core_generic) ? NULL : data);

    /* the coefficients of Au are free of x_v, so is G */
    if (status == GR_SUCCESS && FLINT_MIN(Aminv, Bminv) != 0)
    {
        e = flint_calloc(mctx->nvars, sizeof(ulong));
        e[v] = FLINT_MIN(Aminv, Bminv);
        gr_mpoly_fit_length_reset_bits(M, 1, FLINT_MIN(A->bits, B->bits), ctx);
        mpoly_set_monomial_ui(M->exps, e, M->bits, mctx);
        status |= gr_one(M->coeffs, GR_MPOLY_CCTX(ctx));
        _gr_mpoly_set_length(M, 1, ctx);
        status |= gr_mpoly_mul_monomial(G, G, M, ctx);
        flint_free(e);
    }

    if (status == GR_SUCCESS)
        status |= _cofactors_by_division(Abar, Bbar, A, B, G, ctx);

    gr_mpoly_univar_clear(Au, ctx);
    gr_mpoly_clear(M, ctx);

    return status;
}

/*
    The core: every variable of A and B is in both, and A and B have no
    monomial content. If one primitive part divides the other polynomial,
    that is the gcd up to the coefficient contents; otherwise the gcd is
    taken by contents and a pseudo-GCD with respect to a variable x chosen
    to minimise max(deg_x A, deg_x B) times the total number of terms of
    the leading coefficients with respect to x (Alead[x] + Blead[x]). On
    random inputs in three and four variables this was 2 to 6 times faster
    in total, with fewer instances an order of magnitude slower, than the
    variable of smallest degree, Dec 2026 (src/gr_mpoly/profile/p-gcd.c).
*/
static int
_gcd_core_gcd(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B,
                const slong * Alead, const slong * Blead,
                const slong * Atail, const slong * Btail, gr_mpoly_ctx_t ctx)
{
    slong nvars = GR_MPOLY_NVARS(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, v, *Adeg, *Bdeg;
    int A_le_B, B_le_A;
    gr_mpoly_univar_t Au, Bu, Gu;
    gr_mpoly_t cA, cB, T;
    gr_ptr c, d;
    int status = GR_SUCCESS;

    if (!gr_mpoly_degrees_fit_si(A, ctx) || !gr_mpoly_degrees_fit_si(B, ctx))
        return GR_UNABLE;

    Adeg = flint_malloc(2 * nvars * sizeof(slong));
    Bdeg = Adeg + nvars;
    gr_mpoly_degrees_si(Adeg, A, ctx);
    gr_mpoly_degrees_si(Bdeg, B, ctx);

    gr_mpoly_univar_init(Au, ctx);
    gr_mpoly_univar_init(Bu, ctx);
    gr_mpoly_univar_init(Gu, ctx);
    gr_mpoly_init(cA, ctx);
    gr_mpoly_init(cB, ctx);
    gr_mpoly_init(T, ctx);
    GR_TMP_INIT2(c, d, cctx);

    /* trial division where the degrees allow it */
    A_le_B = B_le_A = 1;
    for (i = 0; i < nvars; i++)
    {
        A_le_B &= (Adeg[i] <= Bdeg[i]);
        B_le_A &= (Bdeg[i] <= Adeg[i]);
    }
    A_le_B &= (A->length <= B->length);
    B_le_A &= (B->length <= A->length);

    if (A_le_B || B_le_A)
    {
        const gr_mpoly_struct * P = A_le_B ? A : B;
        const gr_mpoly_struct * Q = A_le_B ? B : A;

        status |= _coeff_content(c, P, ctx);
        status |= gr_mpoly_set(cA, P, ctx);
        if (!_is_field(ctx))
            status |= _gr_vec_divexact_scalar(cA->coeffs, cA->coeffs, cA->length, c, cctx);
        if (status != GR_SUCCESS)
            goto cleanup;

        if (gr_mpoly_divides(T, Q, cA, ctx) == GR_SUCCESS)
        {
            if (!_is_field(ctx))
            {
                status |= _coeff_content2(d, A, B, ctx);
                status |= _gr_vec_mul_scalar(cA->coeffs, cA->coeffs, cA->length, d, cctx);
            }
            status |= gr_mpoly_canonical_associate(G, NULL, cA, ctx);
            goto cleanup;
        }
    }

    v = -1;
    if (Atail == NULL)
    {
        double m, best = 0;

        for (i = 0; i < nvars; i++)
        {
            if (Adeg[i] <= 0)
                continue;
            m = (double) FLINT_MAX(Adeg[i], Bdeg[i]) * (Alead[i] + Blead[i]);
            if (v < 0 || m < best)
            {
                v = i;
                best = m;
            }
        }
    }
    else
    {
        /* the score of the former typed subresultant GCDs: the sizes of
           the leading and trailing coefficients (bit counts of the term
           counts) times the degrees */
        double m, best = 0;

        for (i = 0; i < nvars; i++)
        {
            if (Adeg[i] <= 0)
                continue;
            m = FLINT_MAX(1, FLINT_BIT_COUNT(Alead[i] - 1) * FLINT_BIT_COUNT(Blead[i] - 1) *
                             FLINT_BIT_COUNT(Atail[i] - 1) * FLINT_BIT_COUNT(Btail[i] - 1));
            m *= (double) Adeg[i] * (double) Bdeg[i];
            if (v < 0 || m < best)
            {
                v = i;
                best = m;
            }
        }
    }

    FLINT_ASSERT(Adeg[v] > 0 && Bdeg[v] > 0);

    status |= gr_mpoly_to_univar(Au, A, v, ctx);
    status |= gr_mpoly_to_univar(Bu, B, v, ctx);

    /* contents and primitive parts */
    status |= gr_mpoly_zero(cA, ctx);
    status |= gr_mpoly_zero(cB, ctx);
    status |= _univar_content(cA, Au, ctx, _gcd_core_generic, NULL);
    status |= _univar_content(cB, Bu, ctx, _gcd_core_generic, NULL);
    if (status != GR_SUCCESS)
        goto cleanup;

    if (gr_mpoly_is_one(cA, ctx) != T_TRUE)
        for (i = 0; i < Au->length && status == GR_SUCCESS; i++)
            status |= gr_mpoly_divides(Au->coeffs + i, Au->coeffs + i, cA, ctx);
    if (gr_mpoly_is_one(cB, ctx) != T_TRUE)
        for (i = 0; i < Bu->length && status == GR_SUCCESS; i++)
            status |= gr_mpoly_divides(Bu->coeffs + i, Bu->coeffs + i, cB, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* the gcd of the contents */
    status |= _gr_mpoly_gcd_rec(cA, cA, cB, ctx);

    /* the primitive part of the pseudo-GCD of the primitive parts */
    status |= gr_mpoly_univar_pseudo_gcd(Gu, Au, Bu, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    status |= gr_mpoly_zero(cB, ctx);
    status |= _univar_content(cB, Gu, ctx, _gcd_core_generic, NULL);
    if (gr_mpoly_is_one(cB, ctx) != T_TRUE)
        for (i = 0; i < Gu->length && status == GR_SUCCESS; i++)
            status |= gr_mpoly_divides(Gu->coeffs + i, Gu->coeffs + i, cB, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;
    status |= gr_mpoly_from_univar(T, Gu, v, ctx);

    status |= gr_mpoly_mul(T, T, cA, ctx);
    status |= gr_mpoly_canonical_associate(G, NULL, T, ctx);

cleanup:
    gr_mpoly_univar_clear(Au, ctx);
    gr_mpoly_univar_clear(Bu, ctx);
    gr_mpoly_univar_clear(Gu, ctx);
    gr_mpoly_clear(cA, ctx);
    gr_mpoly_clear(cB, ctx);
    gr_mpoly_clear(T, ctx);
    GR_TMP_CLEAR2(c, d, cctx);
    flint_free(Adeg);

    return status;
}


/*
    Brown's dense interpolation GCD over a field, generically. A and B (in
    the form a core receives them) are viewed as polynomials in the other
    variables with coefficients in K[x_v], for the variable x_v needing
    the fewest evaluation points. With c = gcd of their contents in K[x_v]
    and gamma = gcd of their leading coefficients (both made monic), the
    images gcd(A(x_v = a), B(x_v = a)), computed by the same dispatch with
    one variable fewer and scaled to leading coefficient gamma(a), are
    interpolated in x_v; an image whose leading monomial is larger than the
    others' comes from an unlucky point and is skipped, a smaller one
    restarts the interpolation. The cofactors of the images are
    interpolated too. When all three interpolants agree with the new images,
    the products are checked; when one does, it is tried by trial division;
    at Brown's bound 1 + deg gamma + max(deg A, deg B) the degrees decide,
    with no division. The evaluation points are 1, 2, 3, ... and
    then (in small characteristic) random elements; GR_UNABLE where the
    field has too few.
*/

/* A = A * c(x_v) */
static int
_mul_by_poly_v(gr_mpoly_t A, const gr_poly_t c, slong v, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t C;
    ulong * e;
    int status;

    if (c->length == 1 && gr_is_one(c->coeffs, GR_MPOLY_CCTX(ctx)) == T_TRUE)
        return GR_SUCCESS;

    e = flint_calloc(GR_MPOLY_NVARS(ctx), sizeof(ulong));
    gr_mpoly_init(C, ctx);
    status = _from_poly(C, c, v, e, 1, A->bits, ctx);
    status |= gr_mpoly_mul(A, A, C, ctx);
    gr_mpoly_clear(C, ctx);
    flint_free(e);

    return status;
}

/* compare the monomials a and b (unpacked) in the order of ctx */
static int
_cmp_monomials_ui(const ulong * a, const ulong * b, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    flint_bitcnt_t bits;
    slong N;
    ulong * pa, * pb, * cmpmask;
    int r;
    TMP_INIT;

    bits = FLINT_MAX(mpoly_exp_bits_required_ui(a, mctx), mpoly_exp_bits_required_ui(b, mctx));
    bits = mpoly_fix_bits(bits, mctx);
    N = mpoly_words_per_exp(bits, mctx);

    TMP_START;
    pa = TMP_ALLOC(3 * N * sizeof(ulong));
    pb = pa + N;
    cmpmask = pb + N;
    mpoly_set_monomial_ui(pa, a, bits, mctx);
    mpoly_set_monomial_ui(pb, b, bits, mctx);
    mpoly_get_cmpmask(cmpmask, N, bits, mctx);
    r = mpoly_monomial_cmp(pa, pb, N, cmpmask);
    TMP_END;

    return r;
}

/* the evaluation points: 1, 2, 3, ... while distinct, then random */
typedef struct
{
    gr_vec_t used;
    slong next;
    int random;
    flint_rand_t state;
}
_points_struct;

static int
_next_point(gr_ptr a, _points_struct * P, gr_ctx_t cctx)
{
    slong i, tries;
    int status = GR_SUCCESS;

    for (tries = 0; tries < 100; tries++)
    {
        if (!P->random)
            status = gr_set_si(a, P->next++, cctx);
        else
            status = gr_randtest(a, P->state, cctx);

        if (status != GR_SUCCESS)
            return GR_UNABLE;

        for (i = 0; i < P->used->length; i++)
            if (gr_equal(a, gr_vec_entry_srcptr(P->used, i, cctx), cctx) == T_TRUE)
                break;

        if (i == P->used->length)
            return gr_vec_append(P->used, a, cctx);

        /* the integers repeat: small characteristic */
        if (!P->random)
        {
            if (gr_ctx_is_finite(cctx) != T_TRUE)
                return GR_UNABLE;
            P->random = 1;
        }
    }

    return GR_UNABLE;
}

/* marks a as used and returns 1 if it was not */
static int
_point_reserve(gr_srcptr a, _points_struct * P, gr_ctx_t cctx)
{
    slong i;

    for (i = 0; i < P->used->length; i++)
        if (gr_equal(a, gr_vec_entry_srcptr(P->used, i, cctx), cctx) != T_FALSE)
            return 0;

    /* should the integers to come reach a, _next_point skips it */
    return gr_vec_append(P->used, a, cctx) == GR_SUCCESS;
}

/* A in K[x_v][other variables]: monomials keys (packed in bits, the
   exponent of x_v zero) in decreasing order, with coefficients in K[x_v] */
typedef struct
{
    slong length;           /* keys */
    slong alloc;            /* keys allocated */
    slong N;
    flint_bitcnt_t bits;
    ulong * keys;
    slong * off;            /* coefficient i: len[i] elements from data +
                               off[i], with room for cap[i] */
    slong * cap;
    slong * len;
    gr_ptr data;            /* all coefficients: data_alloc elements, all
                               initialised, of which used are taken */
    slong used;
    slong data_alloc;
}
_vpoly_struct;

#define _VC(V, i, sz) GR_ENTRY((V)->data, (V)->off[i], sz)

static void
_vpoly_init(_vpoly_struct * V, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    V->length = V->alloc = 0;
    V->bits = bits;
    V->N = mpoly_words_per_exp(bits, GR_MPOLY_MCTX(ctx));
    V->keys = NULL;
    V->off = V->cap = V->len = NULL;
    V->data = NULL;
    V->used = V->data_alloc = 0;
}

static void
_vpoly_fit_keys(_vpoly_struct * V, slong len)
{
    if (len > V->alloc)
    {
        slong n = FLINT_MAX(len, 2 * V->alloc);
        V->keys = flint_realloc(V->keys, n * V->N * sizeof(ulong));
        V->off = flint_realloc(V->off, n * sizeof(slong));
        V->cap = flint_realloc(V->cap, n * sizeof(slong));
        V->len = flint_realloc(V->len, n * sizeof(slong));
        V->alloc = n;
    }
}

/* room for n elements in data (which may move) */
static void
_vpoly_fit_data(_vpoly_struct * V, slong n, gr_ctx_t cctx)
{
    if (n > V->data_alloc)
    {
        slong m = FLINT_MAX(n, 2 * V->data_alloc), sz = cctx->sizeof_elem;
        V->data = flint_realloc(V->data, m * sz);
        _gr_vec_init(GR_ENTRY(V->data, V->data_alloc, sz), m - V->data_alloc, cctx);
        V->data_alloc = m;
    }
}

/* V emptied for keys in bits (the room kept) */
static void
_vpoly_reinit(_vpoly_struct * V, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    slong N = mpoly_words_per_exp(bits, GR_MPOLY_MCTX(ctx));

    V->length = 0;
    V->used = 0;
    V->bits = bits;
    if (N != V->N)
    {
        /* the keys are allocated in words of N */
        V->keys = flint_realloc(V->keys, FLINT_MAX(V->alloc, 1) * N * sizeof(ulong));
        V->N = N;
    }
}

static void
_vpoly_reset(_vpoly_struct * V)
{
    V->length = 0;
    V->used = 0;
}

/* a new last coefficient, of length zero with room for c, and key (if not
   NULL); returns its index */
static slong
_vpoly_push(_vpoly_struct * V, const ulong * key, slong c, gr_ctx_t cctx)
{
    slong i = V->length;

    _vpoly_fit_keys(V, i + 1);
    _vpoly_fit_data(V, V->used + c, cctx);
    if (key != NULL)
        mpoly_monomial_set(V->keys + V->N * i, key, V->N);
    V->off[i] = V->used;
    V->cap[i] = c;
    V->len[i] = 0;
    V->used += c;
    V->length = i + 1;
    return i;
}

/* room for c in coefficient i: moved to the end of data, with at least
   twice the room it had */
static void
_vpoly_fit_coeff(_vpoly_struct * V, slong i, slong c, gr_ctx_t cctx)
{
    slong sz = cctx->sizeof_elem;

    if (c <= V->cap[i])
        return;

    c = FLINT_MAX(c, 2 * V->cap[i]);
    _vpoly_fit_data(V, V->used + c, cctx);
    _gr_vec_swap(GR_ENTRY(V->data, V->used, sz), _VC(V, i, sz), V->len[i], cctx);
    V->off[i] = V->used;
    V->cap[i] = c;
    V->used += c;
}

/* p = coefficient i, read only */
static void
_vpoly_view(gr_poly_struct * p, const _vpoly_struct * V, slong i, gr_ctx_t cctx)
{
    p->coeffs = _VC(V, i, cctx->sizeof_elem);
    p->length = V->len[i];
    p->alloc = V->cap[i];
}

/* the length of coefficient i, from len, without trailing zeros */
static void
_vpoly_normalise_coeff(_vpoly_struct * V, slong i, gr_ctx_t cctx)
{
    slong sz = cctx->sizeof_elem, l = V->len[i];
    gr_srcptr c = _VC(V, i, sz);

    while (l > 0 && gr_is_zero(GR_ENTRY(c, l - 1, sz), cctx) == T_TRUE)
        l--;
    V->len[i] = l;
}



static void
_vpoly_clear(_vpoly_struct * V, gr_ctx_t cctx)
{
    if (V->data != NULL)
    {
        _gr_vec_clear(V->data, V->data_alloc, cctx);
        flint_free(V->data);
    }
    flint_free(V->keys);
    flint_free(V->off);
    flint_free(V->cap);
    flint_free(V->len);
}

/* sort perm (of the keys) in decreasing order */
static void
_sort_keys_desc(slong * perm, slong * tmp, slong len, const ulong * keys,
                                        slong N, const ulong * cmpmask)
{
    slong width, i;

    for (width = 1; width < len; width *= 2)
    {
        for (i = 0; i < len; i += 2 * width)
        {
            slong a = i;
            slong b = FLINT_MIN(i + width, len);
            slong mid = b, right = FLINT_MIN(i + 2 * width, len);
            slong k = i;

            while (a < mid && b < right)
                tmp[k++] = mpoly_monomial_gt(keys + N * perm[b],
                            keys + N * perm[a], N, cmpmask) ? perm[b++] : perm[a++];
            while (a < mid)
                tmp[k++] = perm[a++];
            while (b < right)
                tmp[k++] = perm[b++];
        }

        for (i = 0; i < len; i++)
            perm[i] = tmp[i];
    }
}

#if FLINT_BITS == 64
#define KEY_HASH_MULTIPLIER UWORD(0x9e3779b97f4a7c15)
#else
#define KEY_HASH_MULTIPLIER UWORD(0x9e3779b9)
#endif

static ulong
_key_hash(const ulong * key, slong N)
{
    ulong h = 0;
    slong i;
    for (i = 0; i < N; i++)
        h = (h ^ key[i]) * KEY_HASH_MULTIPLIER;
    return h ^ (h >> (FLINT_BITS / 2 - 3));
}

/* V = A in K[x_v][others], keys in V->bits (enough for A): the terms are
   grouped by key with a hash table, and only the distinct keys sorted */
static int
_vpoly_set_mpoly(_vpoly_struct * V, const gr_mpoly_t A, slong v, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, g, ng, len = A->length, nvars = mctx->nvars;
    slong N = V->N, NA = mpoly_words_per_exp(A->bits, mctx), sz = cctx->sizeof_elem;
    ulong * keys, * cmpmask, * e, * ev, hmask;
    slong * grp, * rep, * deg, * pos, * perm, * tmp, * table, tsize;
    int status = GR_SUCCESS;
    TMP_INIT;

    _vpoly_reset(V);
    if (len == 0)
        return GR_SUCCESS;

    TMP_START;
    for (tsize = 16; tsize < 2 * len; tsize *= 2)
        ;
    hmask = tsize - 1;
    keys = TMP_ALLOC(N * len * sizeof(ulong));
    e = TMP_ALLOC(len * sizeof(ulong));
    grp = TMP_ALLOC((5 * len + tsize) * sizeof(slong));
    rep = grp + len;
    deg = rep + len;
    pos = deg + len;
    tmp = pos + len;
    table = tmp + len;
    cmpmask = TMP_ALLOC(N * sizeof(ulong));
    ev = TMP_ALLOC(nvars * sizeof(ulong));
    mpoly_get_cmpmask(cmpmask, N, V->bits, mctx);

    if (A->bits == V->bits && N == 1)
    {
        /* the key is the exponent word with the field of x_v cleared, and
           in a degree ordering e less in the total degree (field nvars) */
        slong off, shift, dshift = mctx->nvars * A->bits;
        ulong mask = (-UWORD(1)) >> (FLINT_BITS - A->bits);
        mpoly_gen_offset_shift_sp(&off, &shift, v, A->bits, mctx);
        for (i = 0; i < len; i++)
        {
            e[i] = (A->exps[i] >> shift) & mask;
            keys[i] = A->exps[i] & ~(mask << shift);
            if (mctx->deg)
                keys[i] -= e[i] << dshift;
        }
    }
    else
    {
        for (i = 0; i < len; i++)
        {
            mpoly_get_monomial_ui(ev, A->exps + NA * i, A->bits, mctx);
            e[i] = ev[v];
            ev[v] = 0;
            mpoly_set_monomial_ui(keys + N * i, ev, V->bits, mctx);
        }
    }

    /* group the terms by key */
    for (i = 0; i < tsize; i++)
        table[i] = -1;
    ng = 0;
    for (i = 0; i < len; i++)
    {
        ulong h = _key_hash(keys + N * i, N) & hmask;
        while ((g = table[h]) >= 0 &&
                !mpoly_monomial_equal(keys + N * rep[g], keys + N * i, N))
            h = (h + 1) & hmask;
        if (g < 0)
        {
            g = ng++;
            table[h] = g;
            rep[g] = i;
            deg[g] = 0;
        }
        grp[i] = g;
        deg[g] = FLINT_MAX(deg[g], (slong) e[i]);
    }

    /* sort the distinct keys (perm reuses table) */
    perm = table;
    for (g = 0; g < ng; g++)
        perm[g] = rep[g];
    _sort_keys_desc(perm, tmp, ng, keys, N, cmpmask);
    for (g = 0; g < ng; g++)
        tmp[g] = grp[perm[g]];          /* the group at position g */

    /* exact room for each coefficient, in one block */
    {
        slong total = 0;
        for (g = 0; g < ng; g++)
            total += deg[g] + 1;
        _vpoly_reset(V);
        _vpoly_fit_keys(V, ng);
        _vpoly_fit_data(V, total, cctx);
    }
    for (g = 0; g < ng; g++)
    {
        slong d = deg[tmp[g]];

        pos[tmp[g]] = g;
        _vpoly_push(V, keys + N * perm[g], d + 1, cctx);
        V->len[g] = d + 1;
        status |= _gr_vec_zero(_VC(V, g, sz), d + 1, cctx);
    }

    for (i = 0; i < len; i++)
        status |= gr_set(GR_ENTRY(_VC(V, pos[grp[i]], sz), e[i], sz),
                                GR_ENTRY(A->coeffs, i, sz), cctx);

    TMP_END;

    return status;
}

/* Aa = V(x_v = a), with exponents in V->bits */
static int
_vpoly_eval(gr_mpoly_t Aa, const _vpoly_struct * V, gr_srcptr a, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, k, N = V->N, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    gr_mpoly_fit_length_reset_bits(Aa, V->length, V->bits, ctx);
    k = 0;
    for (i = 0; i < V->length; i++)
    {
        status |= _gr_poly_evaluate(GR_ENTRY(Aa->coeffs, k, sz),
                    _VC(V, i, sz), V->len[i], a, cctx);
        if (gr_is_zero(GR_ENTRY(Aa->coeffs, k, sz), cctx) != T_TRUE)
        {
            mpoly_monomial_set(Aa->exps + N * k, V->keys + N * i, N);
            k++;
        }
    }
    _gr_mpoly_set_length(Aa, k, ctx);

    return status;
}

/* H = the constant-coefficient form of G (exponents in H->bits, x_v absent) */
static int
_vpoly_set_image(_vpoly_struct * H, const gr_mpoly_t G, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, N = H->N, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    FLINT_ASSERT(G->bits == H->bits);

    _vpoly_reset(H);
    _vpoly_fit_keys(H, G->length);
    _vpoly_fit_data(H, 2 * G->length, cctx);
    for (i = 0; i < G->length; i++)
    {
        _vpoly_push(H, G->exps + N * i, 2, cctx);
        status |= gr_set(_VC(H, i, sz), GR_ENTRY(G->coeffs, i, sz), cctx);
        H->len[i] = 1;
    }

    return status;
}

/*
    H += (G - H(a)) M / M(a), merging the keys, with minv = 1/M(a).
    Sets *changed to whether G differs from H(a).
*/
static int
_vpoly_interp(_vpoly_struct * H, _vpoly_struct * S, int * changed, const gr_mpoly_t G,
            gr_srcptr a, const gr_poly_t M, gr_srcptr minv, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, k, N = H->N, sz = cctx->sizeof_elem;
    _vpoly_struct T;    /* the scratch S, swapped with H at the end */
    ulong * cmpmask;
    gr_ptr ha, d;
    int status = GR_SUCCESS, cmp, zeros = 0;
    TMP_INIT;

    FLINT_ASSERT(G->bits == H->bits);

    GR_TMP_INIT2(ha, d, cctx);
    *changed = 0;

    /* the same keys (the usual case): in place */
    if (H->length == G->length &&
        memcmp(H->keys, G->exps, N * G->length * sizeof(ulong)) == 0)
    {
        for (i = 0; i < H->length; i++)
        {
            status |= _gr_poly_evaluate(ha, _VC(H, i, sz), H->len[i], a, cctx);
            status |= gr_sub(d, GR_ENTRY(G->coeffs, i, sz), ha, cctx);
            if (gr_is_zero(d, cctx) == T_TRUE)
                continue;
            *changed = 1;
            status |= gr_mul(d, d, minv, cctx);
            if (H->len[i] < M->length)
            {
                _vpoly_fit_coeff(H, i, M->length, cctx);
                status |= _gr_vec_zero(GR_ENTRY(_VC(H, i, sz), H->len[i], sz),
                                            M->length - H->len[i], cctx);
                H->len[i] = M->length;
            }
            status |= _gr_vec_addmul_scalar(_VC(H, i, sz), M->coeffs, M->length, d, cctx);
            _vpoly_normalise_coeff(H, i, cctx);
            zeros |= (H->len[i] == 0);
        }

        /* drop the coefficients that vanished */
        if (zeros)
        {
            for (i = k = 0; i < H->length; i++)
            {
                if (H->len[i] == 0)
                    continue;
                mpoly_monomial_set(H->keys + N * k, H->keys + N * i, N);
                H->off[k] = H->off[i];
                H->cap[k] = H->cap[i];
                H->len[k] = H->len[i];
                k++;
            }
            H->length = k;
        }

        GR_TMP_CLEAR2(ha, d, cctx);
        return status;
    }

    TMP_START;
    cmpmask = TMP_ALLOC(N * sizeof(ulong));
    mpoly_get_cmpmask(cmpmask, N, H->bits, mctx);

    T = *S;
    T.N = N;
    T.bits = H->bits;
    _vpoly_reset(&T);
    _vpoly_fit_keys(&T, H->length + G->length);

    i = j = 0;
    while (i < H->length || j < G->length)
    {
        if (i >= H->length)
            cmp = -1;
        else if (j >= G->length)
            cmp = 1;
        else
            cmp = mpoly_monomial_cmp(H->keys + N * i, G->exps + N * j, N, cmpmask);

        /* d = G's coefficient - H's value at a */
        if (cmp >= 0)
            status |= _gr_poly_evaluate(ha, _VC(H, i, sz), H->len[i], a, cctx);
        else
            status |= gr_zero(ha, cctx);
        if (cmp <= 0)
            status |= gr_sub(d, GR_ENTRY(G->coeffs, j, sz), ha, cctx);
        else
            status |= gr_neg(d, ha, cctx);

        if (cmp >= 0)
        {
            k = _vpoly_push(&T, H->keys + N * i,
                            FLINT_MAX(H->cap[i], M->length), cctx);
            _gr_vec_swap(_VC(&T, k, sz), _VC(H, i, sz), H->len[i], cctx);
            T.len[k] = H->len[i];
        }
        else
        {
            k = _vpoly_push(&T, G->exps + N * j, M->length, cctx);
        }

        if (gr_is_zero(d, cctx) != T_TRUE)
        {
            /* T_k += d / M(a) * M, in place */
            gr_ptr t = _VC(&T, k, sz);
            *changed = 1;
            status |= gr_mul(d, d, minv, cctx);
            if (T.len[k] < M->length)
            {
                status |= _gr_vec_zero(GR_ENTRY(t, T.len[k], sz), M->length - T.len[k], cctx);
                T.len[k] = M->length;
            }
            status |= _gr_vec_addmul_scalar(t, M->coeffs, M->length, d, cctx);
            _vpoly_normalise_coeff(&T, k, cctx);
        }

        /* the new last coefficient vanished: take it back */
        if (T.len[k] == 0)
        {
            T.length--;
            T.used -= T.cap[k];
        }

        if (cmp >= 0) i++;
        if (cmp <= 0) j++;
    }

    /* T into H, the old H into the scratch */
    *S = *H;
    *H = T;

    GR_TMP_CLEAR2(ha, d, cctx);
    TMP_END;

    return status;
}

/* A = H as a polynomial in all variables */
static int
_vpoly_get_mpoly(gr_mpoly_t A, const _vpoly_struct * H, slong v, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, k, len = 0, N = H->N, sz = cctx->sizeof_elem;
    ulong * oneexp;
    int status = GR_SUCCESS;
    TMP_INIT;

    TMP_START;
    oneexp = TMP_ALLOC(N * sizeof(ulong));
    mpoly_gen_monomial_sp(oneexp, v, H->bits, mctx);

    for (i = 0; i < H->length; i++)
        len += H->len[i];

    gr_mpoly_fit_length_reset_bits(A, len, H->bits, ctx);
    k = 0;
    for (i = 0; i < H->length; i++)
    {
        gr_srcptr c = _VC(H, i, sz);
        for (j = H->len[i] - 1; j >= 0; j--)
        {
            if (gr_is_zero(GR_ENTRY(c, j, sz), cctx) == T_TRUE)
                continue;
            mpoly_monomial_madd(A->exps + N * k, H->keys + N * i, j, oneexp, N);
            status |= gr_set(GR_ENTRY(A->coeffs, k, sz), GR_ENTRY(c, j, sz), cctx);
            k++;
        }
    }
    _gr_mpoly_set_length(A, k, ctx);
    gr_mpoly_sort_terms(A, ctx);

    TMP_END;

    return status;
}

/* A = A repacked into bits, if it is not already */
static int
_repack_to(gr_mpoly_t A, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong N = mpoly_words_per_exp(bits, mctx);
    ulong * exps;

    if (A->bits == bits)
        return GR_SUCCESS;

    exps = flint_malloc(N * FLINT_MAX(A->length, 1) * sizeof(ulong));
    if (!mpoly_repack_monomials(exps, bits, A->exps, A->bits, A->length, mctx))
    {
        flint_free(exps);
        return GR_UNABLE;
    }
    flint_free(A->exps);
    A->exps = exps;
    A->exps_alloc = N * FLINT_MAX(A->length, 1);
    A->bits = bits;
    return GR_SUCCESS;
}

/* p = V(x_v = a) as a polynomial in x_w, V depending on x_w only besides */
static int
_vpoly_eval_univar(gr_poly_t p, const _vpoly_struct * V, gr_srcptr a, slong w, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, off, sh, len = 0, N = V->N, sz = cctx->sizeof_elem;
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - V->bits);
    int status = GR_SUCCESS;

    mpoly_gen_offset_shift_sp(&off, &sh, w, V->bits, GR_MPOLY_MCTX(ctx));

    for (i = 0; i < V->length; i++)
        len = FLINT_MAX(len, (slong) ((V->keys[N * i + off] >> sh) & mask) + 1);

    gr_poly_fit_length(p, len, cctx);
    status |= _gr_vec_zero(p->coeffs, len, cctx);
    for (i = 0; i < V->length; i++)
    {
        slong k = (V->keys[N * i + off] >> sh) & mask;
        status |= _gr_poly_evaluate(GR_ENTRY(p->coeffs, k, sz),
                    _VC(V, i, sz), V->len[i], a, cctx);
    }
    _gr_poly_set_length(p, len, cctx);
    _gr_poly_normalise(p, cctx);

    return status;
}

/* the coefficients of V split into their even and odd parts, for the
   evaluation at a and -a together: c(+-a) = c_e(a^2) +- a c_o(a^2) (in
   the layout of a vpoly, without keys) */
typedef struct
{
    slong length;
    _vpoly_struct even;
    _vpoly_struct odd;
}
_vsplit_struct;

static void
_vsplit_init(_vsplit_struct * S, flint_bitcnt_t bits)
{
    _vpoly_struct * E = &S->even, * O = &S->odd;

    S->length = 0;
    E->length = E->alloc = O->length = O->alloc = 0;
    E->N = O->N = 1;
    E->bits = O->bits = bits;
    E->keys = O->keys = NULL;
    E->off = E->cap = E->len = O->off = O->cap = O->len = NULL;
    E->data = O->data = NULL;
    E->used = E->data_alloc = O->used = O->data_alloc = 0;
}

static int
_vsplit_set(_vsplit_struct * S, const _vpoly_struct * V, gr_ctx_t cctx)
{
    slong i, j, sz = cctx->sizeof_elem, tot = 0;
    _vpoly_struct * E = &S->even, * O = &S->odd;
    int status = GR_SUCCESS;

    S->length = V->length;
    for (i = 0; i < V->length; i++)
        tot += V->len[i];
    _vpoly_reset(E);
    _vpoly_reset(O);
    _vpoly_fit_keys(E, V->length);
    _vpoly_fit_keys(O, V->length);
    _vpoly_fit_data(E, (tot + V->length) / 2 + 1, cctx);
    _vpoly_fit_data(O, tot / 2 + 1, cctx);

    for (i = 0; i < V->length; i++)
    {
        gr_srcptr c = _VC(V, i, sz);
        slong le = (V->len[i] + 1) / 2, lo = V->len[i] / 2;

        _vpoly_push(E, NULL, le, cctx);
        _vpoly_push(O, NULL, lo, cctx);
        for (j = 0; j < le; j++)
            status |= gr_set(GR_ENTRY(_VC(E, i, sz), j, sz), GR_ENTRY(c, 2 * j, sz), cctx);
        for (j = 0; j < lo; j++)
            status |= gr_set(GR_ENTRY(_VC(O, i, sz), j, sz), GR_ENTRY(c, 2 * j + 1, sz), cctx);
        E->len[i] = le;
        O->len[i] = lo;
        _vpoly_normalise_coeff(E, i, cctx);
        _vpoly_normalise_coeff(O, i, cctx);
    }

    return status;
}

static void
_vsplit_clear(_vsplit_struct * S, gr_ctx_t cctx)
{
    _vpoly_clear(&S->even, cctx);
    _vpoly_clear(&S->odd, cctx);
}

/* e = c_e(a2), o = a c_o(a2) */
static int
_vsplit_eval(gr_ptr e, gr_ptr o, const _vsplit_struct * S, slong i,
                                gr_srcptr a, gr_srcptr a2, gr_ctx_t cctx)
{
    slong sz = cctx->sizeof_elem;
    int status;
    status = _gr_poly_evaluate(e, _VC(&S->even, i, sz), S->even.len[i], a2, cctx);
    status |= _gr_poly_evaluate(o, _VC(&S->odd, i, sz), S->odd.len[i], a2, cctx);
    status |= gr_mul(o, o, a, cctx);
    return status;
}

/* Ap = V(x_v = a), Am = V(x_v = -a) */
static int
_vpoly_eval2(gr_mpoly_t Ap, gr_mpoly_t Am, const _vpoly_struct * V,
            const _vsplit_struct * S, gr_srcptr a, gr_srcptr a2, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, kp, km, N = V->N, sz = cctx->sizeof_elem;
    gr_ptr e, o;
    int status = GR_SUCCESS;

    GR_TMP_INIT2(e, o, cctx);
    gr_mpoly_fit_length_reset_bits(Ap, V->length, V->bits, ctx);
    gr_mpoly_fit_length_reset_bits(Am, V->length, V->bits, ctx);
    kp = km = 0;
    for (i = 0; i < V->length; i++)
    {
        status |= _vsplit_eval(e, o, S, i, a, a2, cctx);
        status |= gr_add(GR_ENTRY(Ap->coeffs, kp, sz), e, o, cctx);
        status |= gr_sub(GR_ENTRY(Am->coeffs, km, sz), e, o, cctx);
        if (gr_is_zero(GR_ENTRY(Ap->coeffs, kp, sz), cctx) != T_TRUE)
        {
            mpoly_monomial_set(Ap->exps + N * kp, V->keys + N * i, N);
            kp++;
        }
        if (gr_is_zero(GR_ENTRY(Am->coeffs, km, sz), cctx) != T_TRUE)
        {
            mpoly_monomial_set(Am->exps + N * km, V->keys + N * i, N);
            km++;
        }
    }
    _gr_mpoly_set_length(Ap, kp, ctx);
    _gr_mpoly_set_length(Am, km, ctx);
    GR_TMP_CLEAR2(e, o, cctx);

    return status;
}

/* pp = V(x_v = a), pm = V(x_v = -a), as univariate polynomials in x_w */
static int
_vpoly_eval2_univar(gr_poly_t pp, gr_poly_t pm, const _vpoly_struct * V,
                const _vsplit_struct * S, gr_srcptr a, gr_srcptr a2, slong w, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, off, sh, len = 0, N = V->N, sz = cctx->sizeof_elem;
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - V->bits);
    gr_ptr e, o;
    int status = GR_SUCCESS;

    mpoly_gen_offset_shift_sp(&off, &sh, w, V->bits, GR_MPOLY_MCTX(ctx));

    for (i = 0; i < V->length; i++)
        len = FLINT_MAX(len, (slong) ((V->keys[N * i + off] >> sh) & mask) + 1);

    GR_TMP_INIT2(e, o, cctx);
    gr_poly_fit_length(pp, len, cctx);
    gr_poly_fit_length(pm, len, cctx);
    status |= _gr_vec_zero(pp->coeffs, len, cctx);
    status |= _gr_vec_zero(pm->coeffs, len, cctx);
    for (i = 0; i < V->length; i++)
    {
        slong k = (V->keys[N * i + off] >> sh) & mask;
        status |= _vsplit_eval(e, o, S, i, a, a2, cctx);
        status |= gr_add(GR_ENTRY(pp->coeffs, k, sz), e, o, cctx);
        status |= gr_sub(GR_ENTRY(pm->coeffs, k, sz), e, o, cctx);
    }
    _gr_poly_set_length(pp, len, cctx);
    _gr_poly_set_length(pm, len, cctx);
    _gr_poly_normalise(pp, cctx);
    _gr_poly_normalise(pm, cctx);
    GR_TMP_CLEAR2(e, o, cctx);

    return status;
}

/* G = the monic gcd of the univariate images, as a polynomial in x_w in
   bits; GR_UNABLE if an image vanishes */
static int
_univar_image_gcd(gr_mpoly_t G, gr_poly_t pa, gr_poly_t pb, gr_poly_t g,
                    slong w, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, k, N = mpoly_words_per_exp(bits, mctx), sz = cctx->sizeof_elem;
    const gr_poly_struct * p, * q;
    ulong * oneexp;
    slong lenG;
    int status;
    TMP_INIT;

    if (pa->length == 0 || pb->length == 0)
        return GR_UNABLE;

    p = (pa->length >= pb->length) ? pa : pb;
    q = (pa->length >= pb->length) ? pb : pa;
    gr_poly_fit_length(g, q->length, cctx);
    status = _gr_poly_gcd(g->coeffs, &lenG, p->coeffs, p->length, q->coeffs, q->length, cctx);
    if (status != GR_SUCCESS || lenG == 0)
        return GR_UNABLE;
    _gr_poly_set_length(g, lenG, cctx);
    status |= gr_poly_make_monic(g, g, cctx);

    TMP_START;
    oneexp = TMP_ALLOC(N * sizeof(ulong));
    mpoly_gen_monomial_sp(oneexp, w, bits, mctx);

    gr_mpoly_fit_length_reset_bits(G, lenG, bits, ctx);
    k = 0;
    for (i = lenG - 1; i >= 0; i--)
    {
        if (gr_is_zero(GR_ENTRY(g->coeffs, i, sz), cctx) == T_TRUE)
            continue;
        mpoly_monomial_mul_ui(G->exps + N * k, oneexp, N, i);
        status |= gr_set(GR_ENTRY(G->coeffs, k, sz), GR_ENTRY(g->coeffs, i, sz), cctx);
        k++;
    }
    _gr_mpoly_set_length(G, k, ctx);

    TMP_END;
    return status;
}

/* c = the monic gcd of the coefficients of V, from the shortest one */
static int
_vpoly_content(gr_poly_t c, const _vpoly_struct * V, gr_ctx_t cctx)
{
    gr_poly_t t;
    gr_poly_struct p[1];
    slong i, i0 = 0;
    int status;

    for (i = 1; i < V->length; i++)
        if (V->len[i] < V->len[i0])
            i0 = i;

    gr_poly_init(t, cctx);
    _vpoly_view(p, V, i0, cctx);
    status = gr_poly_set(c, p, cctx);
    for (i = 0; i < V->length && status == GR_SUCCESS && !_poly_is_unit(c, cctx); i++)
    {
        if (i == i0)
            continue;
        _vpoly_view(p, V, i, cctx);
        status |= _poly_gcd_inplace(c, t, p, cctx);
    }
    if (status == GR_SUCCESS)
        status |= gr_poly_make_monic(c, c, cctx);
    gr_poly_clear(t, cctx);

    return status;
}

/* the coefficients of V divided (exactly) by c */
static int
_vpoly_divexact_poly(_vpoly_struct * V, const gr_poly_t c, gr_ctx_t cctx)
{
    gr_poly_t t;
    gr_poly_struct p[1];
    slong i, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    if (c->length == 1 && gr_is_one(c->coeffs, cctx) == T_TRUE)
        return GR_SUCCESS;

    gr_poly_init(t, cctx);
    for (i = 0; i < V->length && status == GR_SUCCESS; i++)
    {
        _vpoly_view(p, V, i, cctx);
        status |= gr_poly_divexact(t, p, c, cctx);
        FLINT_ASSERT(t->length <= V->cap[i]);
        _gr_vec_swap(_VC(V, i, sz), t->coeffs, t->length, cctx);
        V->len[i] = t->length;
        _gr_poly_set_length(t, 0, cctx);    /* t now holds the old values */
    }
    gr_poly_clear(t, cctx);

    return status;
}

/* the degree in x_v of V */
static slong
_vpoly_vdeg(const _vpoly_struct * V)
{
    slong i, d = -1;
    for (i = 0; i < V->length; i++)
        d = FLINT_MAX(d, V->len[i] - 1);
    return d;
}

/* Q = q as a polynomial in x_w (in bits) */
static int
_poly_to_image_w(gr_mpoly_t Q, const gr_poly_t q, slong w,
                            flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, k, N = mpoly_words_per_exp(bits, mctx), sz = cctx->sizeof_elem;
    ulong * oneexp;
    int status = GR_SUCCESS;
    TMP_INIT;

    TMP_START;
    oneexp = TMP_ALLOC(N * sizeof(ulong));
    mpoly_gen_monomial_sp(oneexp, w, bits, mctx);

    gr_mpoly_fit_length_reset_bits(Q, q->length, bits, ctx);
    k = 0;
    for (i = q->length - 1; i >= 0; i--)
    {
        if (gr_is_zero(GR_ENTRY(q->coeffs, i, sz), cctx) == T_TRUE)
            continue;
        mpoly_monomial_mul_ui(Q->exps + N * k, oneexp, N, i);
        status |= gr_set(GR_ENTRY(Q->coeffs, k, sz), GR_ENTRY(q->coeffs, i, sz), cctx);
        k++;
    }
    _gr_mpoly_set_length(Q, k, ctx);

    TMP_END;
    return status;
}

/* if the primitive part Hp (in x_v) of H divides A1 and B1, G = c Hp, and
   QA = A1 / Hp, QB = B1 / Hp */
/* A = H / d (in x_v); GR_DOMAIN if d does not divide H */
static int
_vpoly_get_mpoly_divexact(gr_mpoly_t A, const _vpoly_struct * H, const gr_poly_t d,
                                                slong v, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    _vpoly_struct Q;
    gr_poly_t q, r;
    gr_poly_struct p[1];
    slong i, k, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    if (d->length == 1 && gr_is_one(d->coeffs, cctx) == T_TRUE)
        return _vpoly_get_mpoly(A, H, v, ctx);

    _vpoly_init(&Q, H->bits, ctx);
    gr_poly_init(q, cctx);
    gr_poly_init(r, cctx);
    _vpoly_fit_keys(&Q, H->length);
    for (i = 0; i < H->length && status == GR_SUCCESS; i++)
    {
        _vpoly_view(p, H, i, cctx);
        status |= gr_poly_divrem(q, r, p, d, cctx);
        if (status == GR_SUCCESS && r->length != 0)
            status = GR_DOMAIN;
        if (status != GR_SUCCESS || q->length == 0)
            continue;
        k = _vpoly_push(&Q, H->keys + H->N * i, q->length, cctx);
        _gr_vec_swap(_VC(&Q, k, sz), q->coeffs, q->length, cctx);
        Q.len[k] = q->length;
        _gr_poly_set_length(q, 0, cctx);
    }
    if (status == GR_SUCCESS)
        status = _vpoly_get_mpoly(A, &Q, v, ctx);
    _vpoly_clear(&Q, cctx);
    gr_poly_clear(q, cctx);
    gr_poly_clear(r, cctx);

    return status;
}

/* whether the leading monomial of G in the variables other than x_v is
   lm (whose exponent of x_v is zero) */
static int
_lm_except_v_is(const gr_mpoly_t G, const ulong * lm, slong v, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, nvars = mctx->nvars, N = mpoly_words_per_exp(G->bits, mctx);
    ulong * e, * m;
    int r;
    TMP_INIT;

    if (G->length == 0)
        return 0;

    TMP_START;
    e = TMP_ALLOC(2 * nvars * sizeof(ulong));
    m = e + nvars;
    mpoly_get_monomial_ui(m, G->exps, G->bits, mctx);
    m[v] = 0;
    for (i = 1; i < G->length; i++)
    {
        mpoly_get_monomial_ui(e, G->exps + N * i, G->bits, mctx);
        e[v] = 0;
        if (_cmp_monomials_ui(e, m, ctx) > 0)
            FLINT_SWAP(ulong *, e, m);
    }
    r = (_cmp_monomials_ui(m, lm, ctx) == 0);
    TMP_END;
    return r;
}

/* two products or exact divisions of the checks, the second on a thread
   of handles if there is one */
typedef struct
{
    gr_mpoly_struct * Q;
    const gr_mpoly_struct * X;
    const gr_mpoly_struct * Y;
    gr_mpoly_ctx_struct * ctx;
    int divide;
    int status;
}
_brown_pair_struct;

static void
_brown_pair_worker(void * varg)
{
    _brown_pair_struct * J = (_brown_pair_struct *) varg;
    J->status = J->divide ? gr_mpoly_divides(J->Q, J->X, J->Y, J->ctx)
                          : gr_mpoly_mul(J->Q, J->X, J->Y, J->ctx);
}

static void
_brown_pair(_brown_pair_struct * J, thread_pool_handle * handles, slong num_handles)
{
    FLINT_ASSERT(num_handles > 0);
    thread_pool_wake(global_thread_pool, handles[0], 0, _brown_pair_worker, J + 1);
    _brown_pair_worker(J + 0);
    thread_pool_wait(global_thread_pool, handles[0]);
}

/* the gcd and cofactors from the stable interpolants as by _brown_try_mul,
   unchecked (done = 0 if cont(H) does not divide gamma) */
static int
_brown_take(gr_mpoly_t G, gr_mpoly_t QA, gr_mpoly_t QB, int * done,
        const _vpoly_struct * H, const _vpoly_struct * PA, const _vpoly_struct * PB,
        const gr_poly_t gamma, const gr_poly_t c, slong v, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_poly_t h, q, r;
    int status;

    *done = 0;
    gr_poly_init(h, cctx);
    gr_poly_init(q, cctx);
    gr_poly_init(r, cctx);

    status = _vpoly_content(h, H, cctx);
    status |= gr_poly_divrem(q, r, gamma, h, cctx);
    if (status == GR_SUCCESS && r->length == 0 &&
        _vpoly_get_mpoly_divexact(G, H, h, v, ctx) == GR_SUCCESS &&
        _vpoly_get_mpoly_divexact(QA, PA, q, v, ctx) == GR_SUCCESS &&
        _vpoly_get_mpoly_divexact(QB, PB, q, v, ctx) == GR_SUCCESS)
    {
        status |= _mul_by_poly_v(G, c, v, ctx);
        *done = (status == GR_SUCCESS);
    }

    gr_poly_clear(h, cctx);
    gr_poly_clear(q, cctx);
    gr_poly_clear(r, cctx);
    return status;
}

/* if the interpolants of the gcd and both cofactors are complete, then
   with h = cont(H), G = H / h, A1 = G (PA / (gamma / h)) and the same for
   B1: checked by multiplication, which is cheaper than division */
static int
_brown_try_mul(gr_mpoly_t G, gr_mpoly_t QA, gr_mpoly_t QB, int * done,
        const _vpoly_struct * H, const _vpoly_struct * PA, const _vpoly_struct * PB,
        const gr_poly_t gamma, const gr_mpoly_t A1, const gr_mpoly_t B1,
        const gr_poly_t c, slong v, thread_pool_handle * handles,
        slong num_handles, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_poly_t h, q, r;
    gr_mpoly_t Gm, T, T2;
    int status;

    *done = 0;
    gr_poly_init(h, cctx);
    gr_poly_init(q, cctx);
    gr_poly_init(r, cctx);
    gr_mpoly_init(Gm, ctx);
    gr_mpoly_init(T, ctx);
    gr_mpoly_init(T2, ctx);

    status = _vpoly_content(h, H, cctx);
    status |= gr_poly_divrem(q, r, gamma, h, cctx);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (r->length != 0)
        goto cleanup;

    if (_vpoly_get_mpoly_divexact(Gm, H, h, v, ctx) != GR_SUCCESS ||
        _vpoly_get_mpoly_divexact(QA, PA, q, v, ctx) != GR_SUCCESS ||
        _vpoly_get_mpoly_divexact(QB, PB, q, v, ctx) != GR_SUCCESS)
        goto cleanup;

    if (num_handles > 0)
    {
        /* both products at once */
        _brown_pair_struct J[2];
        J[0].Q = T; J[0].X = Gm; J[0].Y = QA;
        J[1].Q = T2; J[1].X = Gm; J[1].Y = QB;
        J[0].ctx = J[1].ctx = ctx;
        J[0].divide = J[1].divide = 0;
        _brown_pair(J, handles, num_handles);
        status |= J[0].status | J[1].status;
        if (status != GR_SUCCESS || gr_mpoly_equal(T, A1, ctx) != T_TRUE ||
                                    gr_mpoly_equal(T2, B1, ctx) != T_TRUE)
            goto cleanup;
    }
    else
    {
        status |= gr_mpoly_mul(T, Gm, QA, ctx);
        if (status != GR_SUCCESS || gr_mpoly_equal(T, A1, ctx) != T_TRUE)
            goto cleanup;
        status |= gr_mpoly_mul(T, Gm, QB, ctx);
        if (status != GR_SUCCESS || gr_mpoly_equal(T, B1, ctx) != T_TRUE)
            goto cleanup;
    }

    status |= _mul_by_poly_v(Gm, c, v, ctx);
    gr_mpoly_swap(G, Gm, ctx);
    *done = (status == GR_SUCCESS);

cleanup:
    gr_poly_clear(h, cctx);
    gr_poly_clear(q, cctx);
    gr_poly_clear(r, cctx);
    gr_mpoly_clear(Gm, ctx);
    gr_mpoly_clear(T, ctx);
    gr_mpoly_clear(T2, ctx);
    return status;
}

/* whether G Q = P, for Q the primitive part (by its content in x_v) of the
   stable interpolant L of the cofactor of P, which is then set in Q */
static int
_brown_check_mul(gr_mpoly_t Q, const gr_mpoly_t G, const _vpoly_struct * L,
            const gr_mpoly_t P, slong v, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_poly_t h;
    gr_mpoly_t T;
    int status, ok;

    gr_poly_init(h, cctx);
    gr_mpoly_init(T, ctx);
    status = _vpoly_content(h, L, cctx);
    status |= _vpoly_get_mpoly_divexact(Q, L, h, v, ctx);
    status |= gr_mpoly_mul(T, G, Q, ctx);
    ok = (status == GR_SUCCESS && gr_mpoly_equal(T, P, ctx) == T_TRUE);
    if (!ok && status == GR_SUCCESS)
    {
        /* G Q = u P for a unit u: rescale Q */
        gr_ptr u;
        GR_TMP_INIT(u, cctx);
        if (T->length == P->length && P->length > 0 &&
            gr_div(u, P->coeffs, T->coeffs, cctx) == GR_SUCCESS &&
            gr_mpoly_mul_scalar(T, T, u, ctx) == GR_SUCCESS &&
            gr_mpoly_equal(T, P, ctx) == T_TRUE)
            ok = (gr_mpoly_mul_scalar(Q, Q, u, ctx) == GR_SUCCESS);
        GR_TMP_CLEAR(u, cctx);
    }
    gr_poly_clear(h, cctx);
    gr_mpoly_clear(T, ctx);
    return ok;
}

/* the trial divisions by the stable interpolant K (which: 0 the gcd, 1 and
   2 the cofactors of A1 and B1); a product check with the other cofactor
   instead of its division where that one is stable too (Lother, or NULL) */
static int
_brown_try(gr_mpoly_t G, gr_mpoly_t QA, gr_mpoly_t QB, int * done, const _vpoly_struct * K,
        int which, const _vpoly_struct * Lother, const gr_mpoly_t A1,
        const gr_mpoly_t B1, const gr_poly_t c, slong v,
        thread_pool_handle * handles, slong num_handles, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_poly_t h;
    gr_mpoly_t Kp, T;
    int status, ok = 0;

    *done = 0;

    gr_poly_init(h, cctx);
    gr_mpoly_init(Kp, ctx);
    gr_mpoly_init(T, ctx);

    status = _vpoly_content(h, K, cctx);
    status |= _vpoly_get_mpoly_divexact(Kp, K, h, v, ctx);

    if (status == GR_SUCCESS)
    {
        if (which == 0)
        {
            /* Kp the gcd (both divisions at once with a thread) */
            if (num_handles > 0)
            {
                _brown_pair_struct J[2];
                J[0].Q = QA; J[0].X = A1; J[0].Y = Kp;
                J[1].Q = QB; J[1].X = B1; J[1].Y = Kp;
                J[0].ctx = J[1].ctx = ctx;
                J[0].divide = J[1].divide = 1;
                _brown_pair(J, handles, num_handles);
                ok = (J[0].status == GR_SUCCESS && J[1].status == GR_SUCCESS);
            }
            else
                ok = gr_mpoly_divides(QA, A1, Kp, ctx) == GR_SUCCESS &&
                     gr_mpoly_divides(QB, B1, Kp, ctx) == GR_SUCCESS;
            if (ok)
                gr_mpoly_swap(G, Kp, ctx);
        }
        else if (which == 1)
        {
            /* Kp the cofactor of A1 */
            ok = gr_mpoly_divides(T, A1, Kp, ctx) == GR_SUCCESS &&
                 (Lother != NULL ? _brown_check_mul(QB, T, Lother, B1, v, ctx) :
                  gr_mpoly_divides(QB, B1, T, ctx) == GR_SUCCESS);
            if (ok)
            {
                gr_mpoly_swap(G, T, ctx);
                gr_mpoly_swap(QA, Kp, ctx);
            }
        }
        else
        {
            /* Kp the cofactor of B1 */
            ok = gr_mpoly_divides(T, B1, Kp, ctx) == GR_SUCCESS &&
                 (Lother != NULL ? _brown_check_mul(QA, T, Lother, A1, v, ctx) :
                  gr_mpoly_divides(QA, A1, T, ctx) == GR_SUCCESS);
            if (ok)
            {
                gr_mpoly_swap(G, T, ctx);
                gr_mpoly_swap(QB, Kp, ctx);
            }
        }
    }

    if (ok)
    {
        status |= _mul_by_poly_v(G, c, v, ctx);
        *done = (status == GR_SUCCESS);
    }

    gr_poly_clear(h, cctx);
    gr_mpoly_clear(Kp, ctx);
    gr_mpoly_clear(T, ctx);

    return status;
}

/*
    Zippel's sparse images. Given the support (form) of an image gcd from
    one point, later images G = gcd(A, B) at other points of the outer
    variable are found from univariate gcds in a main variable x0: with
    the other variables at s^i (i = 1, ..., S) for a random s, each
    coefficient of x0^e of G is sum_j c_j w_j^i with w_j the value at s of
    the j-th monomial of the form with that degree in x0, and the monic
    univariate gcd g_i is G(s^i) / lambda_i. When x0^top of the form has
    one monomial, lambda_i = w^i; otherwise the lambda_i are the nullspace
    of the conditions (for every e) that lambda_i g_i[e] are values of such
    sums. Then transposed Vandermonde systems give the c_j, with one
    equation to spare for each e as a check.
*/

typedef struct
{
    slong length;
    slong ngroups;
    slong * gstart;         /* the group k is gstart[k] <= j < gstart[k + 1] */
    ulong * edeg;           /* the degree in x0 of group k, decreasing */
    ulong * exps;           /* the monomials, N words each, by group */
    slong N;
    flint_bitcnt_t bits;
    slong x0;
}
_form_struct;

static void
_form_init(_form_struct * F)
{
    F->length = F->ngroups = 0;
    F->gstart = NULL;
    F->edeg = NULL;
    F->exps = NULL;
}

static void
_form_clear(_form_struct * F)
{
    flint_free(F->gstart);
    flint_free(F->edeg);
    flint_free(F->exps);
}

/* the degree in x0 of the j-th term of A (packed in bits <= FLINT_BITS) */
static ulong
_deg_x0(const ulong * exps, slong j, slong N, slong off, slong sh, ulong mask)
{
    return (exps[N * j + off] >> sh) & mask;
}

/* F = the support of G grouped by the degree in x0 */
static void
_form_set(_form_struct * F, const gr_mpoly_t G, slong x0, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, k, len = G->length, N = mpoly_words_per_exp(G->bits, mctx);
    slong off, sh;
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - G->bits), * e;
    slong * perm;

    mpoly_gen_offset_shift_sp(&off, &sh, x0, G->bits, mctx);

    _form_clear(F);
    F->length = len;
    F->N = N;
    F->bits = G->bits;
    F->x0 = x0;
    F->exps = flint_malloc(N * FLINT_MAX(len, 1) * sizeof(ulong));
    F->gstart = flint_malloc((len + 1) * sizeof(slong));
    F->edeg = flint_malloc(FLINT_MAX(len, 1) * sizeof(ulong));
    e = flint_malloc(FLINT_MAX(len, 1) * sizeof(ulong));
    perm = flint_malloc(FLINT_MAX(len, 1) * sizeof(slong));

    /* stable insertion by decreasing degree in x0 (counting sort) */
    for (i = 0; i < len; i++)
    {
        e[i] = _deg_x0(G->exps, i, N, off, sh, mask);
        perm[i] = i;
    }
    for (i = 1; i < len; i++)
    {
        slong p = perm[i];
        for (j = i; j > 0 && e[perm[j - 1]] < e[p]; j--)
            perm[j] = perm[j - 1];
        perm[j] = p;
    }

    k = 0;
    for (i = 0; i < len; i++)
    {
        if (i == 0 || e[perm[i]] != e[perm[i - 1]])
        {
            F->gstart[k] = i;
            F->edeg[k] = e[perm[i]];
            k++;
        }
        mpoly_monomial_set(F->exps + N * i, G->exps + N * perm[i], N);
    }
    F->gstart[k] = len;
    F->ngroups = k;

    flint_free(e);
    flint_free(perm);
}

/* u[j] = the value at s of the j-th monomial of exps, x0 left out, with
   pw[l] + k = s_l^k (k <= the degree in x_l) */
static int
_monomial_values(gr_ptr u, const ulong * exps, slong len, flint_bitcnt_t bits,
                    slong x0, gr_ptr const * pw, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, l, nvars = mctx->nvars, N = mpoly_words_per_exp(bits, mctx);
    slong sz = cctx->sizeof_elem;
    ulong * ev;
    int status = GR_SUCCESS;
    TMP_INIT;

    TMP_START;
    ev = TMP_ALLOC(nvars * sizeof(ulong));
    for (i = 0; i < len && status == GR_SUCCESS; i++)
    {
        gr_ptr ui = GR_ENTRY(u, i, sz);
        int first = 1;

        mpoly_get_monomial_ui(ev, exps + N * i, bits, mctx);
        for (l = 0; l < nvars; l++)
        {
            if (l == x0 || ev[l] == 0)
                continue;
            if (first)
                status |= gr_set(ui, GR_ENTRY(pw[l], ev[l], sz), cctx);
            else
                status |= gr_mul(ui, ui, GR_ENTRY(pw[l], ev[l], sz), cctx);
            first = 0;
        }
        if (first)
            status |= gr_one(ui, cctx);
    }
    TMP_END;

    return status;
}

/* p = prod (z - w_j), monic of length n + 1 */
int
_gr_mpoly_zip_master_poly(gr_ptr p, gr_srcptr w, slong n, gr_ctx_t cctx)
{
    slong i, j, sz = cctx->sizeof_elem;
    int status = gr_one(p, cctx);

    for (j = 0; j < n; j++)
    {
        /* p = p (z - w_j), p monic of length j + 1: p_i = p_(i-1) - w_j p_i */
        status |= gr_one(GR_ENTRY(p, j + 1, sz), cctx);
        for (i = j; i > 0; i--)
        {
            status |= gr_mul(GR_ENTRY(p, i, sz), GR_ENTRY(p, i, sz), GR_ENTRY(w, j, sz), cctx);
            status |= gr_sub(GR_ENTRY(p, i, sz), GR_ENTRY(p, i - 1, sz), GR_ENTRY(p, i, sz), cctx);
        }
        status |= gr_mul(GR_ENTRY(p, 0, sz), GR_ENTRY(p, 0, sz), GR_ENTRY(w, j, sz), cctx);
        status |= gr_neg(GR_ENTRY(p, 0, sz), GR_ENTRY(p, 0, sz), cctx);
    }

    return status;
}

/*
    The transposed Vandermonde solve sum_j y_j w_j^(i - 1) = b_i
    (i = 1, ..., n), with p the master polynomial of the w_j: y_j =
    (sum_i q_j[i] b_(i + 1)) / q_j(w_j) with q_j = p / (z - w_j); sets
    x_j = y_j / w_j. GR_DOMAIN if the w_j are not distinct and nonzero.
*/
int
_gr_mpoly_zip_tvand_solve(gr_ptr x, gr_srcptr w, gr_srcptr b, gr_srcptr p, slong n, gr_ctx_t cctx)
{
    slong i, j, sz = cctx->sizeof_elem;
    gr_ptr q, num, den;
    int status = GR_SUCCESS;

    GR_TMP_INIT_VEC(q, n, cctx);
    GR_TMP_INIT2(num, den, cctx);

    for (j = 0; j < n && status == GR_SUCCESS; j++)
    {
        gr_srcptr wj = GR_ENTRY(w, j, sz);

        /* q = p / (z - w_j) by synthetic division, from the top */
        status |= gr_one(GR_ENTRY(q, n - 1, sz), cctx);
        for (i = n - 2; i >= 0; i--)
        {
            status |= gr_mul(GR_ENTRY(q, i, sz), GR_ENTRY(q, i + 1, sz), wj, cctx);
            status |= gr_add(GR_ENTRY(q, i, sz), GR_ENTRY(q, i, sz), GR_ENTRY(p, i + 1, sz), cctx);
        }

        status |= _gr_vec_dot(num, NULL, 0, q, b, n, cctx);
        status |= _gr_poly_evaluate(den, q, n, wj, cctx);
        status |= gr_mul(den, den, wj, cctx);
        if (gr_is_zero(den, cctx) != T_FALSE)
            status |= GR_DOMAIN;
        else
            status |= gr_div(GR_ENTRY(x, j, sz), num, den, cctx);
    }

    GR_TMP_CLEAR2(num, den, cctx);
    GR_TMP_CLEAR_VEC(q, n, cctx);

    return status;
}

/* A(x0; s^i) for i = 1, 2, ...: cur = coefficients times u^i */
static int
_skel_step(gr_poly_t ai, gr_ptr cur, gr_srcptr u, const gr_mpoly_t A,
            slong deg, slong off, slong sh, ulong mask, slong N, gr_ctx_t cctx)
{
    slong t, sz = cctx->sizeof_elem;
    int status;

    status = _gr_vec_mul(cur, cur, u, A->length, cctx);
    gr_poly_fit_length(ai, deg + 1, cctx);
    status |= _gr_vec_zero(ai->coeffs, deg + 1, cctx);
    for (t = 0; t < A->length; t++)
    {
        ulong e = _deg_x0(A->exps, t, N, off, sh, mask);
        status |= gr_add(GR_ENTRY(ai->coeffs, e, sz), GR_ENTRY(ai->coeffs, e, sz),
                                                   GR_ENTRY(cur, t, sz), cctx);
    }
    _gr_poly_set_length(ai, deg + 1, cctx);
    _gr_poly_normalise(ai, cctx);

    return status;
}

/*
    g[i] = the monic gcd of P[i] and Q[i] (nonzero, len P[i] >= len Q[i];
    both clobbered) for i < n, over a field. The remainder sequences of
    images at random points run through the same lengths: while those of
    all pairs agree, one inversion serves the leading coefficients of all
    (Montgomery's trick, 3 (n - 1) multiplications), where the Euclidean
    algorithm of each pair would invert at every step (the inversions took
    most of the univariate gcds of Zippel's images, of degrees 14 and gcds
    of degree 7 at 5 to 8 points); where the lengths part, or an inversion
    fails, each pair goes on alone. Only below BATCH_GCD_MAX_LEN: the
    lockstep is Euclidean, where _gr_poly_gcd alone takes nmod_poly's
    Euclidean algorithm in Montgomery form from length 32 and its HGCD
    from about 700 (on 6 pairs of a 62-bit prime the lockstep took 0.83 to
    0.93 times the time from length 16 to 128, 1.04 at 8). GR_UNABLE only
    as _gr_poly_gcd.
*/
#define BATCH_GCD_MAX_LEN 128

static int
_batch_gcd(gr_poly_struct * g, gr_poly_struct * P, gr_poly_struct * Q,
                                                    slong n, gr_ctx_t cctx)
{
    slong i, lenP, lenQ, sz = cctx->sizeof_elem;
    gr_ptr pr, inv, c;
    gr_poly_t quo, rem;
    int status = GR_SUCCESS, together = (n > 1);

    GR_TMP_INIT_VEC(pr, 2 * n, cctx);
    inv = GR_ENTRY(pr, n, sz);
    GR_TMP_INIT(c, cctx);
    gr_poly_init(quo, cctx);
    gr_poly_init(rem, cctx);

    while (together && status == GR_SUCCESS)
    {
        lenP = P[0].length;
        lenQ = Q[0].length;
        for (i = 1; i < n; i++)
            if (P[i].length != lenP || Q[i].length != lenQ)
                together = 0;
        if (!together || lenQ <= 1)
            break;
        if (lenQ > BATCH_GCD_MAX_LEN)
        {
            together = 0;
            break;
        }

        /* the inverses of the leading coefficients of the Q[i] */
        status |= gr_set(pr, GR_ENTRY(Q[0].coeffs, lenQ - 1, sz), cctx);
        for (i = 1; i < n; i++)
            status |= gr_mul(GR_ENTRY(pr, i, sz), GR_ENTRY(pr, i - 1, sz),
                             GR_ENTRY(Q[i].coeffs, lenQ - 1, sz), cctx);
        if (status != GR_SUCCESS || gr_inv(c, GR_ENTRY(pr, n - 1, sz), cctx) != GR_SUCCESS)
        {
            status = GR_SUCCESS;
            together = 0;
            break;
        }
        for (i = n - 1; i > 0; i--)
        {
            status |= gr_mul(GR_ENTRY(inv, i, sz), c, GR_ENTRY(pr, i - 1, sz), cctx);
            status |= gr_mul(c, c, GR_ENTRY(Q[i].coeffs, lenQ - 1, sz), cctx);
        }
        status |= gr_set(inv, c, cctx);

        /* P[i], Q[i] = Q[i], P[i] mod Q[i] */
        gr_poly_fit_length(quo, lenP - lenQ + 1, cctx);
        for (i = 0; i < n && status == GR_SUCCESS; i++)
        {
            gr_poly_fit_length(rem, lenQ - 1, cctx);
            status |= _gr_poly_divrem_basecase_preinv1(quo->coeffs, rem->coeffs,
                    P[i].coeffs, lenP, Q[i].coeffs, lenQ, GR_ENTRY(inv, i, sz), cctx);
            _gr_poly_set_length(rem, lenQ - 1, cctx);
            _gr_poly_normalise(rem, cctx);
            gr_poly_swap(P + i, Q + i, cctx);
            gr_poly_swap(Q + i, rem, cctx);
        }
    }

    for (i = 0; i < n && status == GR_SUCCESS; i++)
    {
        if (Q[i].length == 0)
        {
            gr_poly_swap(g + i, P + i, cctx);
        }
        else if (Q[i].length == 1)
        {
            status |= gr_poly_one(g + i, cctx);
        }
        else
        {
            slong lenG;
            gr_poly_fit_length(g + i, Q[i].length, cctx);
            status |= _gr_poly_gcd(g[i].coeffs, &lenG, P[i].coeffs, P[i].length,
                                        Q[i].coeffs, Q[i].length, cctx);
            _gr_poly_set_length(g + i, lenG, cctx);
        }
        if (status == GR_SUCCESS && g[i].length > 0)
            status |= gr_poly_make_monic(g + i, g + i, cctx);
    }

    gr_poly_clear(quo, cctx);
    gr_poly_clear(rem, cctx);
    GR_TMP_CLEAR(c, cctx);
    GR_TMP_CLEAR_VEC(pr, 2 * n, cctx);

    return status;
}

#define SKEL_ATTEMPTS 3

/*
    G = the monic gcd of A and B (in F->bits, over a finite field) if it
    has the support F; GR_UNABLE where that does not work out (an unlucky
    point, or the support is wrong), so that the caller computes the image
    in full.
*/
static int
_skel_image(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B,
                const _form_struct * F, flint_rand_t state, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = mctx->nvars, N = F->N, sz = cctx->sizeof_elem;
    slong i, j, k, l, off, sh, S, nmax, top, degA, degB, attempt;
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - F->bits);
    gr_ptr s, uA, uB, w, curA, curB, lambda, p, x, rhs, t, wp;
    gr_ptr * pw;
    slong * maxdeg;
    gr_poly_struct * g, * ia, * ib;
    slong lenG;
    int status = GR_SUCCESS, result = GR_UNABLE;

    FLINT_ASSERT(A->bits == F->bits && B->bits == F->bits);

    if (F->length == 0 || A->length == 0 || B->length == 0)
        return GR_UNABLE;

    mpoly_gen_offset_shift_sp(&off, &sh, F->x0, F->bits, mctx);

    degA = degB = 0;
    for (j = 0; j < A->length; j++)
        degA = FLINT_MAX(degA, (slong) _deg_x0(A->exps, j, N, off, sh, mask));
    for (j = 0; j < B->length; j++)
        degB = FLINT_MAX(degB, (slong) _deg_x0(B->exps, j, N, off, sh, mask));

    nmax = 0;
    for (k = 0; k < F->ngroups; k++)
        nmax = FLINT_MAX(nmax, F->gstart[k + 1] - F->gstart[k]);
    S = nmax + 1;
    top = F->edeg[0];

    /* with several monomials in x0^top, the scales need the conditions of
       all groups, sum_k (S - n_k) = ngroups S - length of them, at least
       S (one to spare); a single group cannot fix them */
    if (F->gstart[1] - F->gstart[0] > 1)
    {
        if (F->ngroups < 2)
            return GR_UNABLE;
        S = FLINT_MAX(S, (F->length + F->ngroups - 2) / (F->ngroups - 1));
    }
    if (top > FLINT_MIN(degA, degB))
        return GR_UNABLE;

    GR_TMP_INIT_VEC(s, nvars, cctx);
    GR_TMP_INIT_VEC(uA, A->length, cctx);
    GR_TMP_INIT_VEC(uB, B->length, cctx);
    GR_TMP_INIT_VEC(curA, A->length, cctx);
    GR_TMP_INIT_VEC(curB, B->length, cctx);
    GR_TMP_INIT_VEC(w, F->length, cctx);
    GR_TMP_INIT_VEC(lambda, S, cctx);
    GR_TMP_INIT_VEC(p, nmax + 1, cctx);
    GR_TMP_INIT_VEC(x, nmax, cctx);
    GR_TMP_INIT_VEC(rhs, S, cctx);
    GR_TMP_INIT_VEC(wp, nmax, cctx);
    GR_TMP_INIT(t, cctx);

    /* the degrees in each variable of A, B and F */
    maxdeg = flint_malloc(2 * nvars * sizeof(slong));
    mpoly_degrees_si(maxdeg, A->exps, A->length, A->bits, mctx);
    mpoly_degrees_si(maxdeg + nvars, B->exps, B->length, B->bits, mctx);
    for (l = 0; l < nvars; l++)
        maxdeg[l] = FLINT_MAX(maxdeg[l], maxdeg[nvars + l]);
    mpoly_degrees_si(maxdeg + nvars, F->exps, F->length, F->bits, mctx);
    for (l = 0; l < nvars; l++)
        maxdeg[l] = FLINT_MAX(maxdeg[l], maxdeg[nvars + l]);
    pw = flint_malloc(nvars * sizeof(gr_ptr));
    for (l = 0; l < nvars; l++)
    {
        pw[l] = NULL;
        if (l != F->x0 && maxdeg[l] > 0)
        {
            pw[l] = flint_malloc((maxdeg[l] + 1) * sz);
            _gr_vec_init(pw[l], maxdeg[l] + 1, cctx);
        }
    }

    g = flint_malloc(3 * S * sizeof(gr_poly_struct));
    ia = g + S;
    ib = ia + S;
    for (i = 0; i < 3 * S; i++)
        gr_poly_init(g + i, cctx);

    for (attempt = 0; attempt < SKEL_ATTEMPTS && result == GR_UNABLE; attempt++)
    {
        int bad = 0;

        /* a random point s, nonzero, spread beyond the prime field */
        for (l = 0; l < nvars && status == GR_SUCCESS; l++)
        {
            gr_ptr sl = GR_ENTRY(s, l, sz);
            do {
                status |= gr_randtest(sl, state, cctx);
                status |= gr_set_ui(t, n_randlimb(state), cctx);
                status |= gr_add(sl, sl, t, cctx);
            } while (status == GR_SUCCESS && gr_is_zero(sl, cctx) != T_FALSE);
        }

        /* the powers of s up to the degrees */
        for (l = 0; l < nvars && status == GR_SUCCESS; l++)
        {
            slong m;
            if (l == F->x0 || maxdeg[l] <= 0)
                continue;
            status |= gr_one(pw[l], cctx);
            for (m = 1; m <= maxdeg[l]; m++)
                status |= gr_mul(GR_ENTRY(pw[l], m, sz), GR_ENTRY(pw[l], m - 1, sz),
                                                    GR_ENTRY(s, l, sz), cctx);
        }

        status |= _monomial_values(uA, A->exps, A->length, A->bits, F->x0, pw, ctx);
        status |= _monomial_values(uB, B->exps, B->length, B->bits, F->x0, pw, ctx);
        status |= _monomial_values(w, F->exps, F->length, F->bits, F->x0, pw, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;

        /* the w nonzero and distinct within each group */
        for (k = 0; k < F->ngroups && !bad; k++)
            for (i = F->gstart[k]; i < F->gstart[k + 1] && !bad; i++)
            {
                if (gr_is_zero(GR_ENTRY(w, i, sz), cctx) != T_FALSE)
                    bad = 1;
                for (j = F->gstart[k]; j < i && !bad; j++)
                    if (gr_equal(GR_ENTRY(w, i, sz), GR_ENTRY(w, j, sz), cctx) != T_FALSE)
                        bad = 1;
            }
        if (bad)
            continue;

        /* the univariate images and their monic gcds (together) */
        status |= _gr_vec_set(curA, A->coeffs, A->length, cctx);
        status |= _gr_vec_set(curB, B->coeffs, B->length, cctx);
        for (i = 0; i < S && !bad && status == GR_SUCCESS; i++)
        {
            status |= _skel_step(ia + i, curA, uA, A, degA, off, sh, mask, N, cctx);
            status |= _skel_step(ib + i, curB, uB, B, degB, off, sh, mask, N, cctx);
            if (status != GR_SUCCESS || ia[i].length != degA + 1 || ib[i].length != degB + 1)
                bad = 1;            /* a leading coefficient vanished */
            else if (degA < degB)
                gr_poly_swap(ia + i, ib + i, cctx);     /* the longer first */
        }
        if (status != GR_SUCCESS)
            goto cleanup;
        if (bad)
            continue;

        if (_batch_gcd(g, ia, ib, S, cctx) != GR_SUCCESS)
        {
            status = GR_SUCCESS;
            continue;
        }
        for (i = 0; i < S && !bad; i++)
        {
            lenG = g[i].length;
            if (lenG == 0 || lenG - 1 > top)
                bad = 1;                /* an unlucky s */
            else if (lenG - 1 < top)
                goto cleanup;           /* the support is wrong */
        }
        if (bad)
            continue;

        /* the scales lambda_i */
        if (F->gstart[1] - F->gstart[0] == 1)
        {
            /* lambda_i = w^i for the one monomial of x0^top, set to 1 */
            status |= gr_set(lambda, w, cctx);
            for (i = 1; i < S; i++)
                status |= gr_mul(GR_ENTRY(lambda, i, sz), GR_ENTRY(lambda, i - 1, sz), w, cctx);
        }
        else
        {
            gr_mat_t L, X;
            slong r, R = 0;

            for (k = 0; k < F->ngroups; k++)
                R += S - (F->gstart[k + 1] - F->gstart[k]);

            gr_mat_init(L, R, S, cctx);
            gr_mat_init(X, 0, 0, cctx);
            status |= gr_mat_zero(L, cctx);

            r = 0;
            for (k = 0; k < F->ngroups; k++)
            {
                slong n = F->gstart[k + 1] - F->gstart[k], q;
                gr_srcptr wk = GR_ENTRY(w, F->gstart[k], sz);

                status |= _gr_mpoly_zip_master_poly(p, wk, n, cctx);
                /* rows: sum_{i} p[i - q] g_i[e] lambda_i = 0, q = 1..S-n,
                   with point i (1-based) in column i - 1 */
                for (q = 1; q <= S - n; q++, r++)
                    for (i = q; i <= q + n; i++)
                    {
                        const gr_poly_struct * gi = g + (i - 1);
                        ulong e = F->edeg[k];
                        if (e < (ulong) gi->length)
                            status |= gr_mul(GR_MAT_ENTRY(L, r, i - 1, sz),
                                GR_ENTRY(p, i - q, sz), GR_ENTRY(gi->coeffs, e, sz), cctx);
                    }
            }

            status |= gr_mat_nullspace(X, L, cctx);
            if (status != GR_SUCCESS || X->c != 1)
            {
                gr_mat_clear(L, cctx);
                gr_mat_clear(X, cctx);
                if (status != GR_SUCCESS)
                    goto cleanup;
                continue;           /* more points needed, or a bad s */
            }
            for (i = 0; i < S; i++)
                status |= gr_set(GR_ENTRY(lambda, i, sz), GR_MAT_ENTRY(X, i, 0, sz), cctx);
            gr_mat_clear(L, cctx);
            gr_mat_clear(X, cctx);
        }

        /* the coefficients, group by group, with one equation to spare */
        gr_mpoly_fit_length_reset_bits(G, F->length, F->bits, ctx);
        for (k = 0; k < F->ngroups && status == GR_SUCCESS && !bad; k++)
        {
            slong n = F->gstart[k + 1] - F->gstart[k], g0 = F->gstart[k];
            ulong e = F->edeg[k];
            gr_srcptr wk = GR_ENTRY(w, g0, sz);

            for (i = 0; i < S; i++)
            {
                const gr_poly_struct * gi = g + i;
                if (e < (ulong) gi->length)
                    status |= gr_mul(GR_ENTRY(rhs, i, sz), GR_ENTRY(lambda, i, sz),
                                            GR_ENTRY(gi->coeffs, e, sz), cctx);
                else
                    status |= gr_zero(GR_ENTRY(rhs, i, sz), cctx);
            }

            status |= _gr_mpoly_zip_master_poly(p, wk, n, cctx);
            status |= _gr_mpoly_zip_tvand_solve(x, wk, rhs, p, n, cctx);
            if (status != GR_SUCCESS)
            {
                status = GR_SUCCESS;
                bad = 1;
                break;
            }

            /* check sum_j x_j w_j^i = rhs_i for i = n + 1 .. S
               (x_j = c_j, the point i being s^i) */
            status |= _gr_vec_set(wp, wk, n, cctx);         /* w^1 */
            for (i = 0; i < n; i++)
                status |= _gr_vec_mul(wp, wp, wk, n, cctx);  /* w^(n+1) */
            for (i = n; i < S && !bad; i++)
            {
                status |= _gr_vec_dot(t, NULL, 0, x, wp, n, cctx);
                if (gr_equal(t, GR_ENTRY(rhs, i, sz), cctx) != T_TRUE)
                    bad = 1;
                status |= _gr_vec_mul(wp, wp, wk, n, cctx);
            }

            for (j = 0; j < n && !bad; j++)
            {
                status |= gr_set(GR_ENTRY(G->coeffs, g0 + j, sz), GR_ENTRY(x, j, sz), cctx);
                mpoly_monomial_set(G->exps + N * (g0 + j), F->exps + N * (g0 + j), N);
            }
        }
        if (status != GR_SUCCESS)
            goto cleanup;
        if (bad)
            goto cleanup;           /* an inconsistent system: the support */

        /* drop zeros, sort, make monic */
        j = 0;
        for (i = 0; i < F->length; i++)
        {
            if (gr_is_zero(GR_ENTRY(G->coeffs, i, sz), cctx) == T_TRUE)
                continue;
            if (i != j)
            {
                gr_swap(GR_ENTRY(G->coeffs, j, sz), GR_ENTRY(G->coeffs, i, sz), cctx);
                mpoly_monomial_set(G->exps + N * j, G->exps + N * i, N);
            }
            j++;
        }
        _gr_mpoly_set_length(G, j, ctx);
        if (j == 0)
            goto cleanup;
        gr_mpoly_sort_terms(G, ctx);
        status |= gr_inv(t, G->coeffs, cctx);
        status |= gr_mpoly_mul_scalar(G, G, t, ctx);
        if (status == GR_SUCCESS)
            result = GR_SUCCESS;
    }

cleanup:
    for (i = 0; i < 3 * S; i++)
        gr_poly_clear(g + i, cctx);
    flint_free(g);
    for (l = 0; l < nvars; l++)
        if (pw[l] != NULL)
        {
            _gr_vec_clear(pw[l], maxdeg[l] + 1, cctx);
            flint_free(pw[l]);
        }
    flint_free(pw);
    flint_free(maxdeg);
    GR_TMP_CLEAR(t, cctx);
    GR_TMP_CLEAR_VEC(wp, nmax, cctx);
    GR_TMP_CLEAR_VEC(rhs, S, cctx);
    GR_TMP_CLEAR_VEC(x, nmax, cctx);
    GR_TMP_CLEAR_VEC(p, nmax + 1, cctx);
    GR_TMP_CLEAR_VEC(lambda, S, cctx);
    GR_TMP_CLEAR_VEC(w, F->length, cctx);
    GR_TMP_CLEAR_VEC(curB, B->length, cctx);
    GR_TMP_CLEAR_VEC(curA, A->length, cctx);
    GR_TMP_CLEAR_VEC(uB, B->length, cctx);
    GR_TMP_CLEAR_VEC(uA, A->length, cctx);
    GR_TMP_CLEAR_VEC(s, nvars, cctx);

    return (status != GR_SUCCESS) ? status : result;
}


/*
    An estimate of the work of Brown's dense recursion for the gcd of A and
    B (of lenAB terms together and degrees dA, dB) with a gcd of degrees
    dG, univariate images in x0 and the variable v left out (or -1): over
    the other variables in turn, the points of each level (those that
    determine G or a cofactor, the smallest, with one to check) times the
    terms of A and B evaluated there, at most their degree boxes in the
    variables left.
*/
static double
_brown_estimate(const slong * dG, const slong * dA, const slong * dB,
                    slong nvars, slong x0, slong v, double lenAB)
{
    slong j, l;
    double brown = 0, pts = 1, boxA, boxB;

    for (j = 0; j < nvars; j++)
    {
        slong dg, dm;
        if (j == v || j == x0 || FLINT_MAX(dA[j], dB[j]) <= 0)
            continue;
        boxA = (x0 >= 0) ? dA[x0] + 1 : 1;
        boxB = (x0 >= 0) ? dB[x0] + 1 : 1;
        for (l = j; l < nvars; l++)
        {
            if (l == v || l == x0)
                continue;
            boxA *= (double) FLINT_MAX(dA[l], 0) + 1;
            boxB *= (double) FLINT_MAX(dB[l], 0) + 1;
        }
        dg = FLINT_MAX(dG[j], 0);
        dm = FLINT_MIN(dg, FLINT_MIN(dA[j] - dg, dB[j] - dg));
        pts *= (double) FLINT_MAX(dm, 0) + 2;
        brown += pts * FLINT_MIN(lenAB, boxA + boxB);
    }

    return brown;
}

/* the number of points of _skel_image for the support G with main
   variable x0, or 0 where it cannot work */
static slong
_skel_points(const gr_mpoly_t G, slong x0, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, N = mpoly_words_per_exp(G->bits, mctx), off, sh;
    slong ngroups = 0, nmax = 0, ntop = 0, S;
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - G->bits);
    ulong * e;
    slong * cnt;
    slong d = 0;

    mpoly_gen_offset_shift_sp(&off, &sh, x0, G->bits, mctx);
    e = flint_malloc(G->length * sizeof(ulong));
    for (i = 0; i < G->length; i++)
    {
        e[i] = (G->exps[N * i + off] >> sh) & mask;
        d = FLINT_MAX(d, (slong) e[i]);
    }
    cnt = flint_calloc(d + 1, sizeof(slong));
    for (i = 0; i < G->length; i++)
        cnt[e[i]]++;
    for (i = 0; i <= d; i++)
    {
        if (cnt[i] == 0)
            continue;
        ngroups++;
        nmax = FLINT_MAX(nmax, cnt[i]);
    }
    ntop = cnt[d];
    flint_free(cnt);
    flint_free(e);

    S = nmax + 1;
    if (ntop > 1)
    {
        if (ngroups < 2)
            return 0;
        S = FLINT_MAX(S, (G->length + ngroups - 2) / (ngroups - 1));
    }
    return S;
}

/*
    Whether to use Zippel's images at this level, judging by the first
    image G (in two or more variables, over a finite field) of the
    gcd of A and B: when G fills less than 1/ZIP_SPARSITY of its degree
    box (2 was 0.88-0.93x the time of 8 on the p-gcd shapes, geometric
    means by ring; below 2 no gain), and the S evaluations of A and B for
    an image cost less than ZIP_COST_RATIO times Brown's recursion for it
    (_brown_estimate, with x0 univariate). The main variable x0 is the one
    of largest degree in G, for the smallest groups.
*/
#define ZIP_SPARSITY 2
#define ZIP_COST_RATIO 1.0


static int
_zip_choose(slong * x0, const gr_mpoly_t G, const gr_mpoly_t A,
                const gr_mpoly_t B, slong v, int mode, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx), present = 0, S;
    slong * deg, * dA, * dB;
    double box = 1, lenAB, skel, brown;
    int r;

    if (mode == ZIP_NEVER ||
        gr_ctx_is_finite(GR_MPOLY_CCTX(ctx)) != T_TRUE || G->bits > FLINT_BITS)
        return 0;

    deg = flint_malloc(3 * nvars * sizeof(slong));
    dA = deg + nvars;
    dB = dA + nvars;
    mpoly_degrees_si(deg, G->exps, G->length, G->bits, GR_MPOLY_MCTX(ctx));
    mpoly_degrees_si(dA, A->exps, A->length, A->bits, GR_MPOLY_MCTX(ctx));
    mpoly_degrees_si(dB, B->exps, B->length, B->bits, GR_MPOLY_MCTX(ctx));

    *x0 = -1;
    for (j = 0; j < nvars; j++)
    {
        if (j == v || deg[j] <= 0)
            continue;
        present++;
        box *= (double) (deg[j] + 1);
        if (*x0 < 0 || deg[j] > deg[*x0])
            *x0 = j;
    }

    r = (present >= 2 && (mode == ZIP_ALWAYS || (double) G->length * ZIP_SPARSITY <= box));

    if (r)
    {
        S = _skel_points(G, *x0, ctx);
        r = (S > 0);
        if (mode == ZIP_ALWAYS)
            goto done;
        lenAB = (double) A->length + (double) B->length;
        skel = (double) S * lenAB;

        brown = _brown_estimate(deg, dA, dB, nvars, *x0, v, lenAB);

        r = r && (skel < ZIP_COST_RATIO * brown);
    }

done:
    flint_free(deg);
    return r;
}

/*
    The storage of one level of Brown's recursion, kept for the whole gcd:
    the images of a level are computed one after another, each with the
    workspace one level down (next), so their storage is allocated once.
*/
typedef struct _brown_ws_struct
{
    _vpoly_struct VA, VB, H, PA, PB, S;
    _vsplit_struct SA, SB;
    gr_poly_t cA, cB, c, lcA, lcB, gamma, M, t, pa, pb, pg, pam, pbm;
    gr_mpoly_t Ca, Cb, A1s, B1s, Aa, Ba, Ga, Hm, QA, QB, Aam, Bam;
    gr_vec_t used;
    ulong * lm;
    int zip;                    /* ZIP_NEVER, ZIP_AUTO or ZIP_ALWAYS */
    struct _brown_ws_struct * next;
}
_brown_ws_struct;

static _brown_ws_struct *
_brown_ws_new(gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    _brown_ws_struct * ws = flint_malloc(sizeof(_brown_ws_struct));
    slong nvars = GR_MPOLY_MCTX(ctx)->nvars;

    _vpoly_init(&ws->VA, MPOLY_MIN_BITS, ctx);
    _vpoly_init(&ws->VB, MPOLY_MIN_BITS, ctx);
    _vpoly_init(&ws->H, MPOLY_MIN_BITS, ctx);
    _vpoly_init(&ws->PA, MPOLY_MIN_BITS, ctx);
    _vpoly_init(&ws->PB, MPOLY_MIN_BITS, ctx);
    _vpoly_init(&ws->S, MPOLY_MIN_BITS, ctx);
    _vsplit_init(&ws->SA, MPOLY_MIN_BITS);
    _vsplit_init(&ws->SB, MPOLY_MIN_BITS);
    gr_poly_init(ws->cA, cctx); gr_poly_init(ws->cB, cctx); gr_poly_init(ws->c, cctx);
    gr_poly_init(ws->lcA, cctx); gr_poly_init(ws->lcB, cctx); gr_poly_init(ws->gamma, cctx);
    gr_poly_init(ws->M, cctx); gr_poly_init(ws->t, cctx);
    gr_poly_init(ws->pa, cctx); gr_poly_init(ws->pb, cctx); gr_poly_init(ws->pg, cctx);
    gr_poly_init(ws->pam, cctx); gr_poly_init(ws->pbm, cctx);
    gr_mpoly_init(ws->Ca, ctx); gr_mpoly_init(ws->Cb, ctx);
    gr_mpoly_init(ws->A1s, ctx); gr_mpoly_init(ws->B1s, ctx);
    gr_mpoly_init(ws->Aa, ctx); gr_mpoly_init(ws->Ba, ctx);
    gr_mpoly_init(ws->Ga, ctx); gr_mpoly_init(ws->Hm, ctx);
    gr_mpoly_init(ws->QA, ctx); gr_mpoly_init(ws->QB, ctx);
    gr_mpoly_init(ws->Aam, ctx); gr_mpoly_init(ws->Bam, ctx);
    gr_vec_init(ws->used, 0, cctx);
    ws->lm = flint_malloc(4 * FLINT_MAX(nvars, 1) * sizeof(ulong));
    ws->zip = ZIP_AUTO;
    ws->next = NULL;

    return ws;
}

/* frees ws and the levels below it */
static void
_brown_ws_free(_brown_ws_struct * ws, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);

    while (ws != NULL)
    {
        _brown_ws_struct * next = ws->next;

        _vpoly_clear(&ws->VA, cctx);
        _vpoly_clear(&ws->VB, cctx);
        _vpoly_clear(&ws->H, cctx);
        _vpoly_clear(&ws->PA, cctx);
        _vpoly_clear(&ws->PB, cctx);
        _vpoly_clear(&ws->S, cctx);
        _vsplit_clear(&ws->SA, cctx);
        _vsplit_clear(&ws->SB, cctx);
        gr_poly_clear(ws->cA, cctx); gr_poly_clear(ws->cB, cctx); gr_poly_clear(ws->c, cctx);
        gr_poly_clear(ws->lcA, cctx); gr_poly_clear(ws->lcB, cctx); gr_poly_clear(ws->gamma, cctx);
        gr_poly_clear(ws->M, cctx); gr_poly_clear(ws->t, cctx);
        gr_poly_clear(ws->pa, cctx); gr_poly_clear(ws->pb, cctx); gr_poly_clear(ws->pg, cctx);
        gr_poly_clear(ws->pam, cctx); gr_poly_clear(ws->pbm, cctx);
        gr_mpoly_clear(ws->Ca, ctx); gr_mpoly_clear(ws->Cb, ctx);
        gr_mpoly_clear(ws->A1s, ctx); gr_mpoly_clear(ws->B1s, ctx);
        gr_mpoly_clear(ws->Aa, ctx); gr_mpoly_clear(ws->Ba, ctx);
        gr_mpoly_clear(ws->Ga, ctx); gr_mpoly_clear(ws->Hm, ctx);
        gr_mpoly_clear(ws->QA, ctx); gr_mpoly_clear(ws->QB, ctx);
        gr_mpoly_clear(ws->Aam, ctx); gr_mpoly_clear(ws->Bam, ctx);
        gr_vec_clear(ws->used, cctx);
        flint_free(ws->lm);
        flint_free(ws);
        ws = next;
    }
}

/* the workspace for the images of the level of ws */
static _brown_ws_struct *
_brown_ws_child(_brown_ws_struct * ws, gr_mpoly_ctx_t ctx)
{
    if (ws->next == NULL)
        ws->next = _brown_ws_new(ctx);
    ws->next->zip = ws->zip;
    return ws->next;
}

static int _gr_mpoly_gcd_brown_mode(gr_mpoly_t G, gr_mpoly_t Abar,
        gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_gcd_limits_struct * L, int prob,
        _brown_ws_struct * ws, gr_mpoly_ctx_t ctx);

/*
    The gcd and cofactors (either may be NULL) of images A and B in Brown's
    algorithm: directly by Brown's algorithm when every variable of either
    is in both with minimum exponent zero and there are two or more of them
    (as the reductions would leave them), else through the reductions. With
    prob, the direct one may stop without checks (_gr_mpoly_gcd_brown_mode).
    Where the direct one is unable (short of points in a small field), the
    reductions could only deflate, so they are tried only where some
    variable has all its exponents divisible by a stride > 1: retrying
    every image at every level would double the work with each variable.
*/
static int
_brown_image(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, int prob,
        _brown_ws_struct * ws, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong j, t, nvars = mctx->nvars, present = 0;
    ulong * Amax, * Amin, * Bmax, * Bmin, * e;
    int deflatable = 0;
    int direct = (A->length > 1 && B->length > 1 && A->bits <= FLINT_BITS &&
                  B->bits <= FLINT_BITS);
    int status;
    TMP_INIT;

    TMP_START;
    Amax = TMP_ALLOC(6 * nvars * sizeof(ulong));
    Amin = Amax + nvars;
    Bmax = Amin + nvars;
    Bmin = Bmax + nvars;
    e = Bmin + nvars;

    if (direct)
    {
        slong NA = mpoly_words_per_exp_sp(A->bits, mctx);
        slong NB = mpoly_words_per_exp_sp(B->bits, mctx);
        ulong * stride = e + nvars;
        for (j = 0; j < nvars; j++)
        {
            Amax[j] = Bmax[j] = 0;
            Amin[j] = Bmin[j] = UWORD_MAX;
            stride[j] = 0;
        }
        for (t = 0; t < A->length; t++)
        {
            mpoly_get_monomial_ui_sp(e, A->exps + NA * t, A->bits, mctx);
            for (j = 0; j < nvars; j++)
            {
                Amax[j] = FLINT_MAX(Amax[j], e[j]);
                Amin[j] = FLINT_MIN(Amin[j], e[j]);
                if (stride[j] != 1)
                    stride[j] = n_gcd(stride[j], e[j]);
            }
        }
        for (t = 0; t < B->length; t++)
        {
            mpoly_get_monomial_ui_sp(e, B->exps + NB * t, B->bits, mctx);
            for (j = 0; j < nvars; j++)
            {
                Bmax[j] = FLINT_MAX(Bmax[j], e[j]);
                Bmin[j] = FLINT_MIN(Bmin[j], e[j]);
                if (stride[j] != 1)
                    stride[j] = n_gcd(stride[j], e[j]);
            }
        }
        for (j = 0; j < nvars && direct; j++)
        {
            if (Amin[j] != 0 || Bmin[j] != 0 || ((Amax[j] > 0) != (Bmax[j] > 0)))
                direct = 0;
            present += (Amax[j] > 0);
            deflatable |= (stride[j] > 1);
        }
        direct = direct && present >= 2;
    }

    if (direct)
    {
        gr_mpoly_gcd_limits_struct L;
        L.Amax = Amax;
        L.Bmax = Bmax;
        L.Alead = L.Atail = L.Blead = L.Btail = NULL;
        status = _gr_mpoly_gcd_brown_mode(G, Abar, Bbar, A, B, &L, prob, ws, ctx);
        if (status != GR_UNABLE || !deflatable)
            goto cleanup;
    }

    status = _gr_mpoly_gcd_cofactors_reduce(G, Abar, Bbar, A, B, ctx,
                                            _gcd_core_brown_only, &ws->zip);

cleanup:
    TMP_END;
    return status;
}

/*
    Brown's images in parallel: a job evaluates A and B at its point and
    computes the image (with the cofactors) with its own workspace.
*/
typedef struct
{
    gr_mpoly_ctx_struct * ctx;
    const _vpoly_struct * VA;
    const _vpoly_struct * VB;
    gr_ptr a;
    gr_mpoly_t Aa, Ba, Ga, Ca, Cb;
    int prob;
    int status;
    _brown_ws_struct * ws;
}
_brown_job_struct;

static void
_brown_job_worker(void * varg)
{
    _brown_job_struct * J = (_brown_job_struct *) varg;

    J->status = _vpoly_eval(J->Aa, J->VA, J->a, J->ctx);
    J->status |= _vpoly_eval(J->Ba, J->VB, J->a, J->ctx);
    /* (an image vanishes only where a leading coefficient does, which
       the caller then skips) */
    if (J->status == GR_SUCCESS && (J->Aa->length == 0 || J->Ba->length == 0))
        J->status = GR_UNABLE;
    if (J->status == GR_SUCCESS)
        J->status = _brown_image(J->Ga, J->Ca, J->Cb, J->Aa, J->Ba, J->prob,
                                                            J->ws, J->ctx);
}

#define BROWN_BIVAR_SWAP_DEG 64
#define BROWN_PAIR_MIN_LEN 16
#define BROWN_PAIR_MIN_POINTS 16

/*
    G = the canonical gcd of A and B, nonzero with every variable in both.

    With prob = 0 the result is proved, with prob = 1 it is only likely (for
    the images of a proved run): then a level stops as soon as the gcd and
    both cofactors are stable, with no check. A proved run over a large
    finite field takes such images, as an image gcd is mostly checked again
    by the final check of the level above: the divisibility by that check,
    which then is a product or division, and the maximality of G (that
    gcd(A1 / G, B1 / G) = 1) by one exact image, the first image of the
    current leading monomial, since G(a) has that leading monomial too, so
    with gcd(A1, B1) = G U, U(a) divides the exact image gcd G(a) and is
    a constant, and U is in K[x_v], which the contents exclude. So the
    images are exact until there is such a reference; a probabilistic
    image of a smaller leading monomial is computed again, exactly; and
    Brown's degree criterion, which needs exact images, is replaced by
    the product check, after which the level starts over with exact images.
*/
#define BROWN_PROB_MIN_BITS 20

static int
_gr_mpoly_gcd_brown_mode(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_gcd_limits_struct * L, int prob,
        _brown_ws_struct * ws, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong j, v, nvars = mctx->nvars, npoints, maxpoints;
    flint_bitcnt_t bits;
    _brown_ws_struct * ws_own = (ws == NULL) ? (ws = _brown_ws_new(ctx)) : NULL;
    _vpoly_struct * VA = &ws->VA, * VB = &ws->VB, * H = &ws->H;
    _vpoly_struct * PA = &ws->PA, * PB = &ws->PB, * S = &ws->S;
    slong degA1, degB1, deggamma, bound2;
    gr_mpoly_struct * Ca = ws->Ca, * Cb = ws->Cb;
    gr_poly_struct * cA = ws->cA, * cB = ws->cB, * c = ws->c;
    gr_poly_struct * lcA = ws->lcA, * lcB = ws->lcB, * gamma = ws->gamma;
    gr_poly_struct * M = ws->M, * t = ws->t;
    gr_poly_struct * pa = ws->pa, * pb = ws->pb, * pg = ws->pg;
    slong w;
    gr_mpoly_struct * A1s = ws->A1s, * B1s = ws->B1s, * Aa = ws->Aa, * Ba = ws->Ba;
    gr_mpoly_struct * Ga = ws->Ga, * QA = ws->QA, * QB = ws->QB;
    const gr_mpoly_struct * A1, * B1;
    gr_ptr a, ga, la, lb, ma;
    ulong * lm, * lmH, * zero, * dmax;
    _points_struct P;
    _vsplit_struct * SA = &ws->SA, * SB = &ws->SB;
    gr_poly_struct * pam = ws->pam, * pbm = ws->pbm;
    gr_mpoly_struct * Aam = ws->Aam, * Bam = ws->Bam;
    gr_ptr am, a2;
    int pairs = 0, have_partner = 0;
    _form_struct F;
    slong x0 = -1;
    int zip_mode = 0, zip_decided = 0, have_form = 0, zip_image = 0;
    int tried_mask = 0, stable;     /* the stable interpolants (of a failed trial) */
    int have_H = 0, status = GR_SUCCESS, cmp, changed;
    /* images by probabilistic runs allowed; one of them in H */
    int prob_images = prob, used_prob = 0;
    /* images computed in parallel, in batches of nbatch (qlen of them
       ready from qpos) */
    thread_pool_handle * handles = NULL;
    slong num_handles = 0, nbatch = 0, qpos = 0, qlen = 0;
    _brown_job_struct * jobs = NULL;

    /* dense in every variable: not for degrees out of proportion to the
       terms (EST_MAX_FREE_DEGREE, EST_MAX_DEGREE_PER_TERM) */
    for (j = 0; j < nvars; j++)
        if (FLINT_MAX(L->Amax[j], L->Bmax[j]) > EST_MAX_FREE_DEGREE &&
            FLINT_MAX(L->Amax[j], L->Bmax[j]) / EST_MAX_DEGREE_PER_TERM >
                                    (ulong) (A->length + B->length))
        {
            if (ws_own != NULL)
                _brown_ws_free(ws_own, ctx);
            return GR_UNABLE;
        }

    /* the variable of smallest degree, for the fewest points */
    v = -1;
    for (j = 0; j < nvars; j++)
        if (L->Amax[j] > 0 && (v < 0 || FLINT_MIN(L->Amax[j], L->Bmax[j]) <
                                        FLINT_MIN(L->Amax[v], L->Bmax[v])))
            v = j;
    FLINT_ASSERT(v >= 0);

    /* w = the other variable, if there is just one */
    w = -1;
    for (j = 0; j < nvars; j++)
    {
        if (j == v || L->Amax[j] == 0)
            continue;
        w = (w == -1) ? j : -2;
    }
    if (w < 0)
        w = -1;

    /* in two variables of large degree over a finite field the images are
       univariate gcds whose cost grows faster with the degree than the
       number of points does: interpolate in the variable of larger degree
       (over Q, or in small degree, the fewer points win) */
    if (w >= 0 && FLINT_MIN(L->Amax[v], L->Bmax[v]) >= BROWN_BIVAR_SWAP_DEG &&
        FLINT_MIN(L->Amax[w], L->Bmax[w]) > FLINT_MIN(L->Amax[v], L->Bmax[v]) &&
        gr_ctx_is_finite(cctx) == T_TRUE)
        FLINT_SWAP(slong, v, w);

    A1 = A1s;
    B1 = B1s;
    GR_TMP_INIT5(a, ga, la, lb, ma, cctx);
    GR_TMP_INIT2(am, a2, cctx);
    _form_init(&F);
    lm = ws->lm;
    lmH = lm + nvars;
    zero = lmH + nvars;
    dmax = zero + nvars;
    for (j = 0; j < nvars; j++)
        zero[j] = 0;
    *P.used = *ws->used;    /* the storage of the workspace, given back */
    P.used->length = 0;
    P.next = 1;
    P.random = 0;
    flint_rand_init(P.state);

    /* bits for the keys and the interpolant (whose degree in x_v is at
       most deg(gamma) + min(deg_v A1, deg_v B1) <= deg_v A + deg_v B) */
    for (j = 0; j < nvars; j++)
        dmax[j] = FLINT_MAX(L->Amax[j], L->Bmax[j]);
    dmax[v] = L->Amax[v] + L->Bmax[v];
    bits = FLINT_MAX(A->bits, B->bits);
    bits = FLINT_MAX(bits, mpoly_exp_bits_required_ui(dmax, mctx));
    bits = mpoly_fix_bits(bits, mctx);

    _vpoly_reinit(VA, bits, ctx);
    _vpoly_reinit(VB, bits, ctx);
    _vpoly_reinit(H, bits, ctx);
    _vpoly_reinit(PA, bits, ctx);
    _vpoly_reinit(PB, bits, ctx);
    _vpoly_reinit(S, bits, ctx);

    /* A and B in K[x_v][others] (the leading coefficients come first);
       their contents in K[x_v] and primitive parts */
    status |= _vpoly_set_mpoly(VA, A, v, ctx);
    status |= _vpoly_set_mpoly(VB, B, v, ctx);
    status |= _vpoly_content(cA, VA, cctx);
    status |= _vpoly_content(cB, VB, cctx);
    status |= gr_poly_gcd(c, cA, cB, cctx);
    status |= _vpoly_divexact_poly(VA, cA, cctx);
    status |= _vpoly_divexact_poly(VB, cB, cctx);
    /* the primitive parts from the divided forms (a division of the
       polynomials by cA(x_v) cost a fifth of some gcds over Z/pZ) */
    {
        /* A and B themselves (read only) unless an output aliases them */
        int alias = (G == A || G == B || Abar == A || Abar == B ||
                     Bbar == A || Bbar == B);
        if (_poly_is_unit(cA, cctx) && !alias)
            A1 = A;
        else if (_poly_is_unit(cA, cctx))
            status |= gr_mpoly_set(A1s, A, ctx);
        else
            status |= _vpoly_get_mpoly(A1s, VA, v, ctx);
        if (_poly_is_unit(cB, cctx) && !alias)
            B1 = B;
        else if (_poly_is_unit(cB, cctx))
            status |= gr_mpoly_set(B1s, B, ctx);
        else
            status |= _vpoly_get_mpoly(B1s, VB, v, ctx);
    }
    if (status != GR_SUCCESS)
        goto cleanup;

    /* gamma = gcd of the leading coefficients in K[x_v] */
    {
        gr_poly_struct p[1];
        _vpoly_view(p, VA, 0, cctx);
        status |= gr_poly_set(lcA, p, cctx);
        _vpoly_view(p, VB, 0, cctx);
        status |= gr_poly_set(lcB, p, cctx);
    }
    status |= gr_poly_gcd(gamma, lcA, lcB, cctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* Brown's bound for the gcd and the cofactors together, which needs no
       trial division */
    degA1 = gr_mpoly_degree_si(A1, v, ctx);
    degB1 = gr_mpoly_degree_si(B1, v, ctx);
    deggamma = gamma->length - 1;
    bound2 = 1 + deggamma + FLINT_MAX(degA1, degB1);
    maxpoints = 4 * bound2 + 100;

    /* a field with fewer elements than points needed */
    {
        fmpz_t q;
        fmpz_init(q);
        if (gr_ctx_cardinality_fmpz(q, cctx) == GR_SUCCESS)
        {
            if (fmpz_cmp_si(q, deggamma + FLINT_MIN(degA1, degB1) + 2) < 0)
                status = GR_UNABLE;
            if (fmpz_bits(q) > BROWN_PROB_MIN_BITS)
                prob_images = 1;
        }
        fmpz_clear(q);
        if (status != GR_SUCCESS)
            goto cleanup;
    }

    status |= gr_poly_one(M, cctx);

    /* the points come in pairs a, -a where 2 != 0, evaluated together */
    {
        gr_ptr two;
        GR_TMP_INIT(two, cctx);
        pairs = (gr_set_ui(two, 2, cctx) == GR_SUCCESS &&
                 gr_is_zero(two, cctx) == T_FALSE);
        GR_TMP_CLEAR(two, cctx);
    }
    if (pairs)
    {
        /* only worth the split copy for long coefficients in x_v and
           many points */
        slong tot = 0;
        for (j = 0; j < VA->length; j++)
            tot += VA->len[j];
        if (tot < BROWN_PAIR_MIN_LEN * VA->length || bound2 < BROWN_PAIR_MIN_POINTS)
            pairs = 0;
    }
    if (pairs)
    {
        status |= _vsplit_set(SA, VA, cctx);
        status |= _vsplit_set(SB, VB, cctx);
    }

    /* at the top level, images in several variables in parallel for large
       inputs (the limits of the typed algorithms) */
    if (ws_own != NULL && w < 0)
    {
        slong thread_limit = FLINT_MIN(L->Amax[v], L->Bmax[v]) / 8;
        thread_limit = FLINT_MIN(thread_limit, (A->length + B->length) / 1024);
        if (thread_limit > 0)
            num_handles = flint_request_threads(&handles, thread_limit);
        if (num_handles > 0)
        {
            nbatch = num_handles + 1;
            jobs = flint_malloc(nbatch * sizeof(_brown_job_struct));
            for (j = 0; j < nbatch; j++)
            {
                _brown_job_struct * J = jobs + j;
                J->ctx = ctx;
                J->VA = VA;
                J->VB = VB;
                J->a = gr_heap_init(cctx);
                gr_mpoly_init(J->Aa, ctx);
                gr_mpoly_init(J->Ba, ctx);
                gr_mpoly_init(J->Ga, ctx);
                gr_mpoly_init(J->Ca, ctx);
                gr_mpoly_init(J->Cb, ctx);
                J->ws = _brown_ws_new(ctx);
                J->ws->zip = ws->zip;
            }
        }
    }

    for (npoints = 0; npoints < maxpoints && status == GR_SUCCESS; npoints++)
    {
        int evaluated = 0, image_prob = 0;

        zip_image = 0;

        /* Brown's images, from the parallel batches (once the first image
           has decided against Zippel's) */
        if (nbatch > 0 && zip_decided && !zip_mode && !have_partner)
        {
            _brown_job_struct * J;

            if (qpos == qlen)
            {
                /* the next points, the first one exact where there is no
                   reference yet (later ones are then checked when taken) */
                for (j = 0; j < nbatch; j++)
                {
                    status = _next_point(jobs[j].a, &P, cctx);
                    if (status != GR_SUCCESS)
                        goto cleanup;
                    jobs[j].prob = prob_images && (prob || have_H || j > 0);
                }
                for (j = 1; j < nbatch; j++)
                    thread_pool_wake(global_thread_pool, handles[j - 1], 0,
                                                    _brown_job_worker, jobs + j);
                _brown_job_worker(jobs + 0);
                for (j = 1; j < nbatch; j++)
                    thread_pool_wait(global_thread_pool, handles[j - 1]);
                qpos = 0;
                qlen = nbatch;
            }

            J = jobs + qpos++;
            status |= gr_set(a, J->a, cctx);
            gr_mpoly_swap(Aa, J->Aa, ctx);
            gr_mpoly_swap(Ba, J->Ba, ctx);
            gr_mpoly_swap(Ga, J->Ga, ctx);
            gr_mpoly_swap(Ca, J->Ca, ctx);
            gr_mpoly_swap(Cb, J->Cb, ctx);
            image_prob = J->prob;

            status |= gr_poly_evaluate(la, lcA, a, cctx);
            status |= gr_poly_evaluate(lb, lcB, a, cctx);
            if (status != GR_SUCCESS)
                goto cleanup;
            if (gr_is_zero(la, cctx) != T_FALSE || gr_is_zero(lb, cctx) != T_FALSE)
                continue;
            status = J->status;
            if (status != GR_SUCCESS)
                goto cleanup;
            goto have_image;
        }

        if (have_partner)
        {
            /* -a, whose images were computed with a */
            have_partner = 0;
            status |= gr_neg(a, a, cctx);
            if (w >= 0)
            {
                gr_poly_swap(pa, pam, cctx);
                gr_poly_swap(pb, pbm, cctx);
            }
            else
            {
                gr_mpoly_swap(Aa, Aam, ctx);
                gr_mpoly_swap(Ba, Bam, ctx);
            }
            evaluated = 1;
        }
        else
        {
            status = _next_point(a, &P, cctx);
            if (status != GR_SUCCESS)
                goto cleanup;

            if (pairs)
            {
                /* pair a with -a, unless -a was used */
                status |= gr_neg(am, a, cctx);
                if (_point_reserve(am, &P, cctx))
                {
                    status |= gr_sqr(a2, a, cctx);
                    if (w >= 0)
                    {
                        status |= _vpoly_eval2_univar(pa, pam, VA, SA, a, a2, w, ctx);
                        status |= _vpoly_eval2_univar(pb, pbm, VB, SB, a, a2, w, ctx);
                    }
                    else
                    {
                        status |= _vpoly_eval2(Aa, Aam, VA, SA, a, a2, ctx);
                        status |= _vpoly_eval2(Ba, Bam, VB, SB, a, a2, ctx);
                    }
                    have_partner = 1;
                    evaluated = 1;
                }
            }
        }
        if (status != GR_SUCCESS)
            goto cleanup;

        status |= gr_poly_evaluate(la, lcA, a, cctx);
        status |= gr_poly_evaluate(lb, lcB, a, cctx);
        if (status != GR_SUCCESS)
            goto cleanup;
        if (gr_is_zero(la, cctx) != T_FALSE || gr_is_zero(lb, cctx) != T_FALSE)
            continue;

        /* the image, by the dispatch in one variable fewer, or directly
           when it is univariate */
        if (w >= 0)
        {
            if (!evaluated)
            {
                status |= _vpoly_eval_univar(pa, VA, a, w, ctx);
                status |= _vpoly_eval_univar(pb, VB, a, w, ctx);
            }
            status |= _univar_image_gcd(Ga, pa, pb, pg, w, bits, ctx);
        }
        else
        {
            if (!evaluated)
            {
                status |= _vpoly_eval(Aa, VA, a, ctx);
                status |= _vpoly_eval(Ba, VB, a, ctx);
            }

            /* Zippel: from the support of an earlier image */
            zip_image = 0;
            if (zip_mode && have_H && have_form && status == GR_SUCCESS)
            {
                int r = _skel_image(Ga, Aa, Ba, &F, P.state, ctx);
                if (r == GR_SUCCESS)
                    zip_image = 1;
                else if (r != GR_UNABLE)
                    status |= r;
            }

            /* a probabilistic image where there is an exact reference
               (an image of a probabilistic run has one) */
            image_prob = (prob_images && !zip_mode && (prob || have_H));
            if (!zip_image)
                status |= _brown_image(Ga, zip_mode ? NULL : Ca,
                        zip_mode ? NULL : Cb, Aa, Ba, image_prob, _brown_ws_child(ws, ctx), ctx);
        }
        if (status != GR_SUCCESS)
            goto cleanup;

have_image:
        FLINT_ASSERT(Ga->length > 0);
        mpoly_get_monomial_ui(lm, Ga->exps, Ga->bits, mctx);

        /* a Zippel image is only known to lie in the support of the form:
           it is used only with the leading monomial of the exact reference
           (a smaller one may be the image of a proper divisor of the gcd,
           e.g. of D with G = D U, U free of x0, when a term of G(a0) that
           fixed the form vanished), else the image is computed in full */
        if (zip_image && _cmp_monomials_ui(lm, lmH, ctx) != 0)
        {
            zip_image = 0;
            status |= _brown_image(Ga, NULL, NULL, Aa, Ba, 0, _brown_ws_child(ws, ctx), ctx);
            if (status != GR_SUCCESS)
                goto cleanup;
            FLINT_ASSERT(Ga->length > 0);
            mpoly_get_monomial_ui(lm, Ga->exps, Ga->bits, mctx);
        }

        /* a smaller leading monomial (or a coprime one), or the first
           image of H, only from exact images in a proved run */
        if (image_prob && !prob && (!have_H ||
                                    _cmp_monomials_ui(lm, zero, ctx) == 0 ||
                                    _cmp_monomials_ui(lm, lmH, ctx) < 0))
        {
            image_prob = 0;
            status |= _brown_image(Ga, Ca, Cb, Aa, Ba, 0, _brown_ws_child(ws, ctx), ctx);
            if (status != GR_SUCCESS)
                goto cleanup;
            FLINT_ASSERT(Ga->length > 0);
            mpoly_get_monomial_ui(lm, Ga->exps, Ga->bits, mctx);
        }

        /* coprime primitive parts */
        if (_cmp_monomials_ui(lm, zero, ctx) == 0)
        {
            status |= gr_mpoly_one(G, ctx);
            status |= _mul_by_poly_v(G, c, v, ctx);
            status |= gr_mpoly_set(QA, A1, ctx);
            status |= gr_mpoly_set(QB, B1, ctx);
            goto success;
        }

        if (have_H)
        {
            cmp = _cmp_monomials_ui(lm, lmH, ctx);
            if (cmp > 0)
                continue;                   /* an unlucky point */
            if (cmp < 0)
            {
                have_H = 0;                 /* the earlier ones were */
                status |= gr_poly_one(M, cctx);
            }
        }

        /* the cofactor images A1(a) / Ga and B1(a) / Ga with Ga monic, and
           Ga scaled to leading coefficient gamma(a), so that the
           interpolants satisfy H PA = gamma A1 and H PB = gamma B1 */
        status |= gr_poly_evaluate(ga, gamma, a, cctx);
        if (w >= 0)
        {
            status |= _poly_divexact(t, pa, pg, cctx);
            status |= _poly_to_image_w(Ca, t, w, bits, ctx);
            status |= _poly_divexact(t, pb, pg, cctx);
            status |= _poly_to_image_w(Cb, t, w, bits, ctx);
        }
        else if (!zip_mode)
        {
            status |= _repack_to(Ca, bits, ctx);
            status |= _repack_to(Cb, bits, ctx);
        }
        status |= gr_mpoly_mul_scalar(Ga, Ga, ga, ctx);
        status |= _repack_to(Ga, bits, ctx);
        if (status != GR_SUCCESS)
            goto cleanup;

        /* Zippel's images for sparse gcds, from the first image of the
           level: then the cofactors are not interpolated */
        if (!zip_decided && w < 0)
        {
            zip_decided = 1;
            zip_mode = _zip_choose(&x0, Ga, Aa, Ba, v, ws->zip, ctx);
        }
        if (zip_mode && !zip_image)
        {
            _form_set(&F, Ga, x0, ctx);
            have_form = 1;
        }

        if (!have_H)
        {
            status |= _vpoly_set_image(H, Ga, ctx);
            if (!zip_mode)
            {
                status |= _vpoly_set_image(PA, Ca, ctx);
                status |= _vpoly_set_image(PB, Cb, ctx);
            }
            for (j = 0; j < nvars; j++)
                lmH[j] = lm[j];
            have_H = 1;
            used_prob = image_prob;
            tried_mask = 0;
        }
        else
        {
            int changedA = 1, changedB = 1;

            used_prob |= image_prob;

            status |= gr_poly_evaluate(ma, M, a, cctx);
            status |= gr_inv(ma, ma, cctx);
            status |= _vpoly_interp(H, S, &changed, Ga, a, M, ma, ctx);
            if (!zip_mode)
            {
                status |= _vpoly_interp(PA, S, &changedA, Ca, a, M, ma, ctx);
                status |= _vpoly_interp(PB, S, &changedB, Cb, a, M, ma, ctx);
            }

            /* one of the three stable before Brown's bound: try it; not
               again with the same stable interpolants, unchanged, as a
               failed trial (a new stable one may allow the product check) */
            stable = zip_mode ? !changed :
                        (!changed) | ((!changedA) << 1) | ((!changedB) << 2);
            if (tried_mask & ~stable)
                tried_mask = 0;
            if (status == GR_SUCCESS && M->length - 1 + 1 < bound2 &&
                stable != tried_mask)
            {
                int done = 0, which, all = 0;
                if (prob && !zip_mode && !changed && !changedA && !changedB)
                {
                    /* no product check: the stable interpolants (the
                       divisions by fewer stable ones give the others) */
                    status |= _brown_take(G, QA, QB, &done, H, PA, PB,
                                            gamma, c, v, ctx);
                    if (status != GR_SUCCESS)
                        goto cleanup;
                    all = 1;
                }
                else if (!changed && !changedA && !changedB)
                {
                    status |= _brown_try_mul(G, QA, QB, &done, H, PA, PB,
                                            gamma, A1, B1, c, v, handles, num_handles, ctx);
                    if (status != GR_SUCCESS)
                        goto cleanup;
                    all = 1;
                }
                /* the divisions, unless the three stable ones failed the
                   products (then they are not right yet, and nor would the
                   divisions succeed) */
                for (which = 0; which < 3 && !done && !all; which++)
                {
                    if ((which == 0 && changed) || (which == 1 && changedA) ||
                        (which == 2 && changedB))
                        continue;
                    status |= _brown_try(G, QA, QB, &done, which == 0 ? H :
                        which == 1 ? PA : PB, which,
                        (which == 1 && !changedB) ? PB :
                        (which == 2 && !changedA) ? PA : NULL,
                        A1, B1, c, v, handles, num_handles, ctx);
                    if (status != GR_SUCCESS)
                        goto cleanup;
                    /* a common divisor from a cofactor interpolant after
                       probabilistic images: the greatest one if it has the
                       leading monomial of the exact reference */
                    if (done && which != 0 && used_prob && !prob &&
                        !_lm_except_v_is(G, lmH, v, ctx))
                        done = 0;
                }
                if (done)
                    goto success;
                tried_mask = stable;
            }
        }

        /* M *= x_v - a */
        status |= gr_poly_mul_scalar(t, M, a, cctx);
        status |= gr_poly_shift_left(M, M, 1, cctx);
        status |= gr_poly_sub(M, M, t, cctx);
        if (status != GR_SUCCESS)
            goto cleanup;

        /* Brown's criterion: with enough points, H PA = A1 and H PB = B1
           exactly if the degrees add up */
        if (M->length - 1 >= bound2 && zip_mode)
        {
            /* no cofactors to decide by the degrees: divide */
            int done;
            status |= _brown_try(G, QA, QB, &done, H, 0, NULL, A1, B1, c, v,
                                                    handles, num_handles, ctx);
            if (status != GR_SUCCESS)
                goto cleanup;
            if (done)
                goto success;
            have_H = 0;
            status |= gr_poly_one(M, cctx);
        }
        else if (M->length - 1 >= bound2 && used_prob && !prob)
        {
            /* not proved by the degrees: check the products, else start
               over with exact images */
            int done;
            status |= _brown_try_mul(G, QA, QB, &done, H, PA, PB,
                                            gamma, A1, B1, c, v, handles, num_handles, ctx);
            if (status != GR_SUCCESS)
                goto cleanup;
            if (done)
                goto success;
            prob_images = 0;
            have_H = 0;
            status |= gr_poly_one(M, cctx);
        }
        else if (M->length - 1 >= bound2)
        {
            slong dH = _vpoly_vdeg(H);

            if (deggamma + degA1 == dH + _vpoly_vdeg(PA) &&
                deggamma + degB1 == dH + _vpoly_vdeg(PB))
            {
                /* H = h pp(H) with h = gamma / lc(pp(H)), so G = c pp(H),
                   A1 / pp(H) = PA / (gamma / h), and the same for B1 */
                gr_poly_t h;
                gr_poly_init(h, cctx);
                status |= _vpoly_content(h, H, cctx);
                status |= _vpoly_divexact_poly(H, h, cctx);
                status |= gr_poly_divexact(h, gamma, h, cctx);
                status |= _vpoly_get_mpoly(G, H, v, ctx);
                status |= _mul_by_poly_v(G, c, v, ctx);
                if (Abar != NULL)
                {
                    status |= _vpoly_divexact_poly(PA, h, cctx);
                    status |= _vpoly_get_mpoly(QA, PA, v, ctx);
                }
                if (Bbar != NULL)
                {
                    status |= _vpoly_divexact_poly(PB, h, cctx);
                    status |= _vpoly_get_mpoly(QB, PB, v, ctx);
                }
                gr_poly_clear(h, cctx);
                if (status != GR_SUCCESS)
                    goto cleanup;
                goto success;
            }

            /* an unlucky point was not recognised: start over */
            have_H = 0;
            status |= gr_poly_one(M, cctx);
        }

    }

    if (status == GR_SUCCESS)
        status = GR_UNABLE;
    goto cleanup;

success:
    /* G = c Hp, Abar = (cA/c) QA, Bbar = (cB/c) QB */
    if (Abar != NULL || Bbar != NULL)
    {
        gr_poly_t q;
        gr_poly_init(q, cctx);
        if (Abar != NULL)
        {
            status |= gr_poly_divexact(q, cA, c, cctx);
            status |= _mul_by_poly_v(QA, q, v, ctx);
            gr_mpoly_swap(Abar, QA, ctx);
        }
        if (Bbar != NULL)
        {
            status |= gr_poly_divexact(q, cB, c, cctx);
            status |= _mul_by_poly_v(QB, q, v, ctx);
            gr_mpoly_swap(Bbar, QB, ctx);
        }
        gr_poly_clear(q, cctx);
    }

cleanup:
    if (nbatch > 0)
    {
        for (j = 0; j < nbatch; j++)
        {
            _brown_job_struct * J = jobs + j;
            gr_heap_clear(J->a, cctx);
            gr_mpoly_clear(J->Aa, ctx);
            gr_mpoly_clear(J->Ba, ctx);
            gr_mpoly_clear(J->Ga, ctx);
            gr_mpoly_clear(J->Ca, ctx);
            gr_mpoly_clear(J->Cb, ctx);
            _brown_ws_free(J->ws, ctx);
        }
        flint_free(jobs);
    }
    flint_give_back_threads(handles, num_handles);
    GR_TMP_CLEAR5(a, ga, la, lb, ma, cctx);
    GR_TMP_CLEAR2(am, a2, cctx);
    _form_clear(&F);
    *ws->used = *P.used;
    flint_rand_clear(P.state);

    if (status == GR_SUCCESS)
        status = _canonicalise(G, Abar, Bbar, ctx);

    if (ws_own != NULL)
        _brown_ws_free(ws_own, ctx);

    return status;
}

int
_gr_mpoly_gcd_brown(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_brown_mode(G, Abar, Bbar, A, B, L, 0, NULL, ctx);
}

/* the same with the given mode of Zippel's images */
static int
_gr_mpoly_gcd_brown_zip(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_gcd_limits_struct * L, int zip, gr_mpoly_ctx_t ctx)
{
    _brown_ws_struct * ws;
    int status;

    if (zip == ZIP_AUTO)
        return _gr_mpoly_gcd_brown_mode(G, Abar, Bbar, A, B, L, 0, NULL, ctx);

    ws = _brown_ws_new(ctx);
    ws->zip = zip;
    status = _gr_mpoly_gcd_brown_mode(G, Abar, Bbar, A, B, L, 0, ws, ctx);
    _brown_ws_free(ws, ctx);
    return status;
}

/*
    Small finite fields: the gcd over an extension E = GF(q^k), large enough
    for the evaluation points of Brown's and Zippel's algorithms, is the gcd
    over F, and in canonical form (monic) its coefficients, like those of
    the cofactors, lie in F. Over a prime field E is GF(p^k) packed, with
    the coefficients mapped as integers; over GF(p^d) with the finite field
    methods, GF(p^(dk)) packed with an embedding (k prime to p, for the
    traces); otherwise E = F[x]/(m) for a random irreducible m. Packed
    extensions get sparse moduli (_ext_packed_init).
*/
#define EXT_SMALL_FIELD 4096            /* q below this: use E ... */
#define EXT_MIN_TERMS 200               /* ... for this many terms; else
                                           only if Brown over F fails */
#define EXT_MIN_CARDINALITY 4096        /* q^k at least this, and ... */
#define EXT_POINTS_PER_DEGREE 16        /* ... this times the degrees */
#define EXT_ZECH_MAX 65536              /* Zech logarithms up to this size */
#define EXT_ZECH_MIN_TERMS 64

static int
_ext_map_mpoly(gr_mpoly_t B, gr_mpoly_ctx_t Bctx, const gr_mpoly_t A,
                        gr_mpoly_ctx_t Actx, int prime, int down)
{
    gr_ctx_struct * Acc = GR_MPOLY_CCTX(Actx), * Bcc = GR_MPOLY_CCTX(Bctx);
    slong i, N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(Actx));
    slong Asz = Acc->sizeof_elem, Bsz = Bcc->sizeof_elem;
    int status = GR_SUCCESS;
    fmpz_t c;
    gr_poly_t t;

    fmpz_init(c);
    if (down && !prime)
        gr_poly_init(t, Bcc);       /* over the base ring of E */

    gr_mpoly_fit_length_reset_bits(B, A->length, A->bits, Bctx);
    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        gr_srcptr a = GR_ENTRY(A->coeffs, i, Asz);
        gr_ptr b = GR_ENTRY(B->coeffs, i, Bsz);

        if (prime)
        {
            /* through the integers */
            status |= gr_get_fmpz(c, a, Acc);
            status |= gr_set_fmpz(b, c, Bcc);
        }
        else if (!down)
        {
            status |= gr_set_other(b, a, Acc, Bcc);
        }
        else
        {
            /* the constant of the representative, which must be one */
            status |= gr_poly_quotient_get_poly(t, a, Acc);
            if (t->length > 1)
                status |= GR_UNABLE;
            else if (t->length == 1)
                status |= gr_set(b, t->coeffs, Bcc);
            else
                status |= gr_zero(b, Bcc);
        }
    }
    mpoly_copy_monomials(B->exps, A->exps, A->length, N);
    _gr_mpoly_set_length(B, A->length, Bctx);

    if (down && !prime)
        gr_poly_clear(t, Bcc);
    fmpz_clear(c);

    return status;
}

/*
    An embedding of F = GF(p^d) (with the finite field methods, generator z)
    into E = GF(p^(dk)) packed, z -> rho a root in E of the minimal
    polynomial of z, with k prime to p. The coordinates c of a in the basis
    1, z, ..., z^(d-1) solve sum_i c_i Tr(z^(i+j)) = Tr(a z^j), and in E those
    of an element of the image in the basis of the powers of rho likewise
    (Tr_E = k Tr on the image, so k prime to p keeps the system regular).
*/
typedef struct
{
    nmod_t mod;
    slong d;
    gr_ptr zpow;            /* z^i in F, i < d */
    gr_ptr rpow;            /* rho^i in E, i < d */
    nmod_mat_t TFinv;
    nmod_mat_t TEinv;
}
_ext_embed_struct;

/* M = (Tr(b^(i+j)))^-1 over GF(p), with bpow = b^i (i < d); 0 if singular */
static int
_trace_matrix_inv(nmod_mat_t M, gr_srcptr bpow, slong d, nmod_t mod, gr_ctx_t K)
{
    slong i, j, sz = K->sizeof_elem;
    gr_ptr t;
    fmpz_t tr;
    nmod_mat_t T;
    int status = GR_SUCCESS, ok;

    GR_TMP_INIT(t, K);
    fmpz_init(tr);
    nmod_mat_init(T, d, d, mod.n);
    for (i = 0; i < d; i++)
        for (j = 0; j < d; j++)
        {
            status |= gr_mul(t, GR_ENTRY(bpow, i, sz), GR_ENTRY(bpow, j, sz), K);
            status |= gr_fq_trace(tr, t, K);
            nmod_mat_set_entry(T, i, j, fmpz_get_nmod(tr, mod));
        }
    ok = (status == GR_SUCCESS) && nmod_mat_inv(M, T);
    nmod_mat_clear(T);
    fmpz_clear(tr);
    GR_TMP_CLEAR(t, K);
    return ok;
}

/* res = sum c_i b^i where c solves the trace system of a in K */
static int
_ext_coords_map(gr_ptr res, gr_srcptr a, gr_srcptr bpow, const nmod_mat_t Tinv,
            gr_srcptr dpow, slong d, nmod_t mod, gr_ctx_t K, gr_ctx_t D)
{
    slong i, j, sz = K->sizeof_elem, dsz = D->sizeof_elem;
    gr_ptr t;
    fmpz_t tr;
    ulong * tv, c;
    int status = GR_SUCCESS;
    TMP_INIT;

    TMP_START;
    tv = TMP_ALLOC(d * sizeof(ulong));
    GR_TMP_INIT(t, K);
    fmpz_init(tr);
    for (j = 0; j < d; j++)
    {
        status |= gr_mul(t, a, GR_ENTRY(bpow, j, sz), K);
        status |= gr_fq_trace(tr, t, K);
        tv[j] = fmpz_get_nmod(tr, mod);
    }
    GR_TMP_CLEAR(t, K);

    GR_TMP_INIT(t, D);
    status |= gr_zero(res, D);
    for (i = 0; i < d; i++)
    {
        c = 0;
        for (j = 0; j < d; j++)
            c = nmod_add(c, nmod_mul(nmod_mat_entry(Tinv, i, j), tv[j], mod), mod);
        if (c != 0)
        {
            fmpz_set_ui(tr, c);
            status |= gr_mul_fmpz(t, GR_ENTRY(dpow, i, dsz), tr, D);
            status |= gr_add(res, res, t, D);
        }
    }
    GR_TMP_CLEAR(t, D);
    fmpz_clear(tr);
    TMP_END;

    return status;
}

static void
_ext_embed_clear(_ext_embed_struct * X, gr_ctx_t E, gr_ctx_t F)
{
    gr_heap_clear_vec(X->zpow, X->d, F);
    gr_heap_clear_vec(X->rpow, X->d, E);
    nmod_mat_clear(X->TFinv);
    nmod_mat_clear(X->TEinv);
}

/* E = GF(p^n) packed, with a sparse modulus (at most 5 terms, which
   fq_nmod reduces by shifts; the dense reduction is a Newton division,
   which took 40% of the GCD time over GF(3^15)): the Conway polynomial
   where it is sparse, else a random sparse irreducible from a fixed seed */
static void
_ext_packed_init(gr_ctx_t E, ulong p, slong n)
{
    fq_nmod_ctx_struct * fctx = flint_malloc(sizeof(fq_nmod_ctx_struct));

    fq_nmod_ctx_init_ui(fctx, p, n, "z");
    if (!fctx->sparse_modulus)
    {
        nmod_poly_t m;
        flint_rand_t state;
        slong tries;

        flint_rand_init(state);
        nmod_poly_init(m, p);
        for (tries = 0; tries < 100; tries++)
        {
            nmod_poly_randtest_sparse_irreducible(m, state, n + 1);
            nmod_poly_make_monic(m, m);
            if (m->length == n + 1)
            {
                slong i, nz = 0;
                for (i = 0; i <= n; i++)
                    nz += (m->coeffs[i] != 0);
                if (nz < 6)
                {
                    fq_nmod_ctx_clear(fctx);
                    fq_nmod_ctx_init_modulus(fctx, m, "z");
                    break;
                }
            }
        }
        nmod_poly_clear(m);
        flint_rand_clear(state);
    }

    _gr_ctx_init_fq_nmod_packed_from_ref(E, fctx);
}

/* E = GF(p^(dk)) packed (or with Zech logarithms) with the embedding, for
   F = GF(p^d) with the finite field methods; GR_UNABLE where that does not
   work */
static int
_ext_embed_init(_ext_embed_struct * X, gr_ctx_t E, gr_ctx_t F, slong k, int zech)
{
    slong i, d, sz = F->sizeof_elem;
    fmpz_t p;
    ulong pu;
    gr_ptr z, t;
    gr_poly_t f, fE, lin;
    gr_vec_t roots;
    fmpz_vec_t mult;
    int status = GR_SUCCESS;

    fmpz_init(p);
    if (gr_ctx_fq_prime(p, F) != GR_SUCCESS || gr_ctx_fq_degree(&d, F) != GR_SUCCESS ||
        !fmpz_abs_fits_ui(p) || d < 1)
    {
        fmpz_clear(p);
        return GR_UNABLE;
    }
    pu = fmpz_get_ui(p);
    fmpz_clear(p);

    nmod_init(&X->mod, pu);
    X->d = d;
    if (zech)
        gr_ctx_init_fq_zech(E, pu, d * k, "z");
    else
        _ext_packed_init(E, pu, d * k);

    X->zpow = gr_heap_init_vec(d, F);
    X->rpow = gr_heap_init_vec(d, E);
    nmod_mat_init(X->TFinv, d, d, pu);
    nmod_mat_init(X->TEinv, d, d, pu);

    GR_TMP_INIT2(z, t, F);
    gr_poly_init(f, F);
    gr_poly_init(lin, F);
    gr_poly_init(fE, E);
    gr_vec_init(roots, 0, E);
    fmpz_vec_init(mult, 0);

    /* the powers of z, and the minimal polynomial prod (x - z^(p^i)) */
    status |= gr_gen(z, F);
    status |= gr_one(X->zpow, F);
    for (i = 1; i < d; i++)
        status |= gr_mul(GR_ENTRY(X->zpow, i, sz), GR_ENTRY(X->zpow, i - 1, sz), z, F);
    status |= gr_poly_one(f, F);
    for (i = 0; i < d; i++)
    {
        status |= gr_fq_frobenius(t, z, i, F);
        status |= gr_neg(t, t, F);
        status |= gr_poly_set_coeff_si(lin, 1, 1, F);
        status |= gr_poly_set_coeff_scalar(lin, 0, t, F);
        status |= gr_poly_mul(f, f, lin, F);
    }

    /* f over E, and a root */
    gr_poly_fit_length(fE, f->length, E);
    for (i = 0; i < f->length && status == GR_SUCCESS; i++)
    {
        fmpz_t c;
        fmpz_init(c);
        status |= gr_get_fmpz(c, GR_ENTRY(f->coeffs, i, sz), F);
        status |= gr_set_fmpz(GR_ENTRY(fE->coeffs, i, E->sizeof_elem), c, E);
        fmpz_clear(c);
    }
    _gr_poly_set_length(fE, f->length, E);
    _gr_poly_normalise(fE, E);
    if (status == GR_SUCCESS)
        status |= gr_poly_roots(roots, mult, fE, 0, E);
    if (status == GR_SUCCESS && roots->length > 0)
    {
        gr_srcptr rho = gr_vec_entry_srcptr(roots, 0, E);
        status |= gr_one(X->rpow, E);
        for (i = 1; i < d; i++)
            status |= gr_mul(GR_ENTRY(X->rpow, i, E->sizeof_elem),
                             GR_ENTRY(X->rpow, i - 1, E->sizeof_elem), rho, E);
    }
    else
        status |= GR_UNABLE;

    if (status == GR_SUCCESS &&
        (!_trace_matrix_inv(X->TFinv, X->zpow, d, X->mod, F) ||
         !_trace_matrix_inv(X->TEinv, X->rpow, d, X->mod, E)))
        status = GR_UNABLE;

    fmpz_vec_clear(mult);
    gr_vec_clear(roots, E);
    gr_poly_clear(fE, E);
    gr_poly_clear(lin, F);
    gr_poly_clear(f, F);
    GR_TMP_CLEAR2(z, t, F);

    if (status != GR_SUCCESS)
    {
        _ext_embed_clear(X, E, F);
        gr_ctx_clear(E);
        status = GR_UNABLE;
    }

    return status;
}


/* B (over E) = A (over F) through the embedding, or back (down) */
static int
_ext_embed_mpoly(gr_mpoly_t B, gr_mpoly_ctx_t Bctx, const gr_mpoly_t A,
            gr_mpoly_ctx_t Actx, const _ext_embed_struct * X, int down)
{
    gr_ctx_struct * Acc = GR_MPOLY_CCTX(Actx), * Bcc = GR_MPOLY_CCTX(Bctx);
    slong i, N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(Actx));
    slong Asz = Acc->sizeof_elem, Bsz = Bcc->sizeof_elem;
    gr_ptr chk;
    int status = GR_SUCCESS;

    GR_TMP_INIT(chk, Acc);
    gr_mpoly_fit_length_reset_bits(B, A->length, A->bits, Bctx);
    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        gr_srcptr a = GR_ENTRY(A->coeffs, i, Asz);
        gr_ptr b = GR_ENTRY(B->coeffs, i, Bsz);

        if (!down)
            status |= _ext_coords_map(b, a, X->zpow, X->TFinv, X->rpow, X->d, X->mod, Acc, Bcc);
        else
        {
            status |= _ext_coords_map(b, a, X->rpow, X->TEinv, X->zpow, X->d, X->mod, Acc, Bcc);
            /* a must be in the image */
            status |= _ext_coords_map(chk, b, X->zpow, X->TFinv, X->rpow, X->d, X->mod, Bcc, Acc);
            if (status == GR_SUCCESS && gr_equal(chk, a, Acc) != T_TRUE)
                status = GR_UNABLE;
        }
    }
    mpoly_copy_monomials(B->exps, A->exps, A->length, N);
    _gr_mpoly_set_length(B, A->length, Bctx);
    GR_TMP_CLEAR(chk, Acc);

    return status;
}

/* the extension GF(q^k) of a finite field F = GF(q) as above, for other
   modules (factoring): over a prime field with Zech logarithms up to
   EXT_ZECH_MAX elements, else packed; over GF(p^d) through the embedding
   (the degree raised to be prime to p) */
int
_gr_mpoly_ext_init(gr_mpoly_ext_struct * ext, gr_ctx_t F, slong k)
{
    fmpz_t q, pp;
    slong d;
    int status = GR_UNABLE;

    ext->prime = 0;
    ext->embed = 0;
    ext->X = NULL;
    ext->k = k;
    ext->d = 1;

    fmpz_init(q);
    fmpz_init(pp);

    if (k < 1 || gr_ctx_is_finite(F) != T_TRUE ||
        gr_ctx_cardinality_fmpz(q, F) != GR_SUCCESS)
        goto cleanup;

    if (fmpz_abs_fits_ui(q) && n_is_prime(fmpz_get_ui(q)))
    {
        ulong p = fmpz_get_ui(q), size = 1;
        slong i;
        for (i = 0; i < k && size <= EXT_ZECH_MAX; i++)
            size *= p;
        if (size <= EXT_ZECH_MAX)
            gr_ctx_init_fq_zech(ext->E, p, k, "z");
        else
            _ext_packed_init(ext->E, p, k);
        ext->prime = 1;
        status = GR_SUCCESS;
    }
    else if (gr_ctx_fq_degree(&d, F) == GR_SUCCESS && d > 1 &&
             gr_ctx_fq_prime(pp, F) == GR_SUCCESS && fmpz_abs_fits_ui(pp))
    {
        ulong pu = fmpz_get_ui(pp), size = 1;
        slong i, ke = k;
        _ext_embed_struct * X;

        while (ke % pu == 0)
            ke++;
        for (i = 0; i < d * ke && size <= EXT_ZECH_MAX; i++)
            size *= pu;

        X = flint_malloc(sizeof(_ext_embed_struct));
        if (_ext_embed_init(X, ext->E, F, ke, size <= EXT_ZECH_MAX) == GR_SUCCESS)
        {
            ext->embed = 1;
            ext->X = X;
            ext->k = ke;
            ext->d = d;
            status = GR_SUCCESS;
        }
        else
        {
            flint_free(X);
        }
    }

cleanup:
    fmpz_clear(q);
    fmpz_clear(pp);
    return status;
}

/* B over E = A over F, or back (down; GR_UNABLE for coefficients not in F) */
int
_gr_mpoly_ext_map(gr_mpoly_t B, gr_mpoly_ctx_t Bctx, const gr_mpoly_t A,
            gr_mpoly_ctx_t Actx, const gr_mpoly_ext_struct * ext, int down)
{
    if (ext->embed)
        return _ext_embed_mpoly(B, Bctx, A, Actx, ext->X, down);
    else
        return _ext_map_mpoly(B, Bctx, A, Actx, 1, down);
}

void
_gr_mpoly_ext_clear(gr_mpoly_ext_struct * ext, gr_ctx_t F)
{
    if (ext->embed)
    {
        _ext_embed_clear(ext->X, ext->E, F);
        flint_free(ext->X);
    }
    gr_ctx_clear(ext->E);
}

/* Zippel2 needs fewer points than the other algorithms: through the
   smallest extension with Zech logarithms of at least Z2_EXT_MIN elements
   and Z2_EXT_POINTS_PER_DEGREE times the degrees */
#define Z2_EXT_MIN 512
#define Z2_EXT_POINTS_PER_DEGREE 8

/* the degree k of the extension GF(q^k) for A and B with at least need
   elements and ppd times the degrees, and in qk its size */
static slong
_ext_degree(fmpz_t qk, const fmpz_t q, const gr_mpoly_t A, const gr_mpoly_t B,
                        ulong need, ulong ppd, gr_mpoly_ctx_t ctx)
{
    slong j, k, nvars = GR_MPOLY_NVARS(ctx), * dA, * dB;
    dA = flint_malloc(2 * nvars * sizeof(slong));
    dB = dA + nvars;
    gr_mpoly_degrees_si(dA, A, ctx);
    gr_mpoly_degrees_si(dB, B, ctx);
    for (j = 0; j < nvars; j++)
        need = FLINT_MAX(need, ppd * (ulong) (dA[j] + dB[j] + 1));
    flint_free(dA);
    fmpz_set(qk, q);
    for (k = 1; fmpz_cmp_ui(qk, need) < 0; k++)
        fmpz_mul(qk, qk, q);
    return k;
}

/* whether Zech logarithms pay for their table of qk elements (at most
   EXT_ZECH_MAX) for the gcd of A and B: for EXT_ZECH_MIN_TERMS terms or
   more, or where the degree box times the largest degree (the products of
   Brown's univariate gcds, about) reaches qk. On sparse bivariate inputs of
   degrees 150 over GF(2), with 30 terms, the packed arithmetic took 10 to
   30 times as long. */
static int
_ext_zech_pays(const fmpz_t qk, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx), * dA, * dB;
    double w = 1, mx = 1;

    if (fmpz_cmp_ui(qk, EXT_ZECH_MAX) > 0)
        return 0;
    if (A->length + B->length >= EXT_ZECH_MIN_TERMS)
        return 1;

    dA = flint_malloc(2 * nvars * sizeof(slong));
    dB = dA + nvars;
    gr_mpoly_degrees_si(dA, A, ctx);
    gr_mpoly_degrees_si(dB, B, ctx);
    for (j = 0; j < nvars; j++)
    {
        double m = (double) FLINT_MAX(FLINT_MAX(dA[j], dB[j]), 0) + 1;
        w *= m;
        mx = FLINT_MAX(mx, m);
    }
    flint_free(dA);

    return w * mx >= fmpz_get_d(qk);
}

/* whether the extension for A and B without zippel2 has Zech logarithms */
static int
_ext_plain_zech(const fmpz_t q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    fmpz_t qk, pp;
    slong k, d;
    int r;

    fmpz_init(qk);
    fmpz_init(pp);
    k = _ext_degree(qk, q, A, B, EXT_MIN_CARDINALITY, EXT_POINTS_PER_DEGREE, ctx);
    r = _ext_zech_pays(qk, A, B, ctx);
    /* GF(p^d), d > 1: embedded in GF(p^(dk)) with k prime to p */
    if (r && !(fmpz_abs_fits_ui(q) && n_is_prime(fmpz_get_ui(q))) &&
        gr_ctx_fq_degree(&d, cctx) == GR_SUCCESS && d > 1 &&
        gr_ctx_fq_prime(pp, cctx) == GR_SUCCESS && fmpz_abs_fits_ui(pp))
    {
        ulong pu = fmpz_get_ui(pp);
        while (k % pu == 0)
            k++;
        r = n_pow(pu, d * k) <= EXT_ZECH_MAX;
    }
    fmpz_clear(qk);
    fmpz_clear(pp);
    return r;
}

/* the gcd and cofactors of A and B, over a finite field F with q elements,
   through an extension; GR_UNABLE if q is too large to need one. With
   zippel2, by _gr_mpoly_gcd_zippel2 in a small extension with Zech
   logarithms, where the plain extension would have none (GR_UNABLE if
   it has them, or there is no small one) */
static int _gcd_extension_algo(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t q, int zippel2,
        unsigned int algo, gr_mpoly_ctx_t ctx);

int
_gr_mpoly_gcd_extension(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t q, int zippel2,
        gr_mpoly_ctx_t ctx)
{
    return _gcd_extension_algo(G, Abar, Bbar, A, B, q, zippel2, MPOLY_GCD_USE_ALL, ctx);
}

/* the same, in the extension with the algorithm algo (as in
   _gr_mpoly_gcd_cofactors_algo) unless zippel2 */
static int
_gcd_extension_algo(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t q, int zippel2,
        unsigned int algo, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_ctx_t E;
    gr_mpoly_ctx_t Ectx;
    gr_mpoly_t AE, BE, GE, AbE, BbE;
    slong k, d;
    fmpz_t qk;
    _ext_embed_struct X;
    int prime, embed = 0, zech, status = GR_SUCCESS;
    /* Zippel2 alone (gr_mpoly_gcd_zippel2), which failed in F itself: in
       a proper extension, with or without Zech logarithms */
    int force = (zippel2 && algo == MPOLY_GCD_USE_ZIPPEL2);

    if (zippel2 && !force && _ext_plain_zech(q, A, B, ctx))
        return GR_UNABLE;

    /* k minimal with q^k >= EXT_MIN_CARDINALITY and enough points for the
       degrees (fewer for zippel2) */
    fmpz_init(qk);
    if (zippel2)
        k = _ext_degree(qk, q, A, B, Z2_EXT_MIN, Z2_EXT_POINTS_PER_DEGREE, ctx);
    else
        k = _ext_degree(qk, q, A, B, EXT_MIN_CARDINALITY, EXT_POINTS_PER_DEGREE, ctx);
    /* Zech logarithms where they pay for their tables (_ext_zech_pays) */
    if (force && k == 1)
    {
        k = 2;
        fmpz_mul(qk, q, q);
    }
    zech = (fmpz_cmp_ui(qk, EXT_ZECH_MAX) <= 0 &&
            (zippel2 || _ext_zech_pays(qk, A, B, ctx)));
    fmpz_clear(qk);
    if ((k == 1 && !zippel2) || (zippel2 && !zech && !force))
        return GR_UNABLE;

    prime = fmpz_abs_fits_ui(q) && n_is_prime(fmpz_get_ui(q));

    /* F itself has enough points: in F, unless its arithmetic is packed
       (then in a copy of F with Zech logarithms) */
    if (k == 1 && (prime || cctx->which_ring == GR_CTX_FQ_ZECH))
        return _gr_mpoly_gcd_zippel2(G, Abar, Bbar, A, B, ctx);

    if (prime)
    {
        if (zech)
            gr_ctx_init_fq_zech(E, fmpz_get_ui(q), k, "z");
        else
            _ext_packed_init(E, fmpz_get_ui(q), k);
    }
    else
    {
        /* F = GF(p^d) with the finite field methods: embedded in a packed
           GF(p^(dk)), with k prime to p; except with Zech logarithms, whose
           arithmetic makes F[x]/(m) the cheaper extension */
        fmpz_t pp;
        fmpz_init(pp);
        if (gr_ctx_fq_degree(&d, cctx) == GR_SUCCESS && d > 1 &&
            gr_ctx_fq_prime(pp, cctx) == GR_SUCCESS && fmpz_abs_fits_ui(pp))
        {
            ulong pu = fmpz_get_ui(pp);
            slong ke = k;
            int ezech;

            while (ke % pu == 0)
                ke++;
            ezech = zech && n_pow(pu, d * ke) <= EXT_ZECH_MAX;
            if (zippel2 && !ezech && !force)
            {
                fmpz_clear(pp);
                return GR_UNABLE;
            }

            if (ezech || cctx->which_ring != GR_CTX_FQ_ZECH)
                embed = (_ext_embed_init(&X, E, cctx, ke, ezech) == GR_SUCCESS);
        }
        fmpz_clear(pp);
    }

    if (zippel2 && !prime && !embed && !force)
        return GR_UNABLE;

    if (!prime && !embed)
    {
        gr_poly_t m;
        flint_rand_t state;
        slong tries;

        flint_rand_init(state);
        gr_poly_init(m, cctx);
        for (tries = 0; ; tries++)
        {
            status = gr_poly_randtest(m, state, k, cctx);
            status |= gr_poly_set_coeff_si(m, k, 1, cctx);
            if (status != GR_SUCCESS || tries > 1000)
            {
                gr_poly_clear(m, cctx);
                flint_rand_clear(state);
                return GR_UNABLE;
            }
            if (gr_poly_is_irreducible(m, cctx) == T_TRUE)
                break;
        }
        gr_ctx_init_gr_poly_quotient(E, cctx, m);
        status |= gr_ctx_set_is_field(E, T_TRUE);
        gr_poly_clear(m, cctx);
        flint_rand_clear(state);
    }

    _gr_mpoly_ctx_init_same_monomials(Ectx, E, ctx);
    gr_mpoly_init(AE, Ectx);
    gr_mpoly_init(BE, Ectx);
    gr_mpoly_init(GE, Ectx);
    gr_mpoly_init(AbE, Ectx);
    gr_mpoly_init(BbE, Ectx);

    if (embed)
    {
        status |= _ext_embed_mpoly(AE, Ectx, A, ctx, &X, 0);
        status |= _ext_embed_mpoly(BE, Ectx, B, ctx, &X, 0);
    }
    else
    {
        status |= _ext_map_mpoly(AE, Ectx, A, ctx, prime, 0);
        status |= _ext_map_mpoly(BE, Ectx, B, ctx, prime, 0);
    }
    if (status == GR_SUCCESS)
        status = zippel2 ? _gr_mpoly_gcd_zippel2(GE, AbE, BbE, AE, BE, Ectx)
                         : _gr_mpoly_gcd_cofactors_algo(GE, AbE, BbE, AE, BE, algo, Ectx);
    if (status == GR_SUCCESS)
    {
        if (embed)
        {
            status |= _ext_embed_mpoly(G, ctx, GE, Ectx, &X, 1);
            if (Abar != NULL)
                status |= _ext_embed_mpoly(Abar, ctx, AbE, Ectx, &X, 1);
            if (Bbar != NULL)
                status |= _ext_embed_mpoly(Bbar, ctx, BbE, Ectx, &X, 1);
        }
        else
        {
            status |= _ext_map_mpoly(G, ctx, GE, Ectx, prime, 1);
            if (Abar != NULL)
                status |= _ext_map_mpoly(Abar, ctx, AbE, Ectx, prime, 1);
            if (Bbar != NULL)
                status |= _ext_map_mpoly(Bbar, ctx, BbE, Ectx, prime, 1);
        }
    }

    gr_mpoly_clear(AE, Ectx);
    gr_mpoly_clear(BE, Ectx);
    gr_mpoly_clear(GE, Ectx);
    gr_mpoly_clear(AbE, Ectx);
    gr_mpoly_clear(BbE, Ectx);
    gr_mpoly_ctx_clear(Ectx);
    if (embed)
        _ext_embed_clear(&X, E, cctx);
    gr_ctx_clear(E);

    return status;
}

/*
    Degree bounds for the gcd by evaluation, over finite fields with at least
    EST_MIN_CARDINALITY elements: with every variable but x_j at a random
    point where the degrees of A and B in x_j are kept, the degree of the
    univariate gcd bounds that of G in x_j. Then a gcd 1, and A | B or
    B | A where the degrees of A or B meet the bounds, are found at once.
*/
#define EST_MIN_CARDINALITY 16
#define EST_ATTEMPTS 4

/* a = A with every variable but x_j at the point whose powers are pw (as in
   _monomial_values), for e the unpacked exponents of A (nvars per term),
   dA = deg_j A and dmax[l] = deg_l A: the terms sorted by their degree in
   x_j, the values by one vector product per variable and the coefficients
   of a by sums of runs. The sorted coefficients and powers are read-only
   aliases (raw copies), in sc and sg of A->length entries; u has as many
   initialised entries, perm and cnt A->length and dA + 2 slongs. */
static int
_eval_except(gr_poly_t a, const gr_mpoly_t A, const ulong * e, slong j,
        slong dA, const ulong * dmax, gr_ptr const * pw, gr_ptr u, void * sc,
        void * sg, slong * perm, slong * cnt, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = GR_MPOLY_NVARS(ctx), sz = cctx->sizeof_elem;
    slong t, l, d, len = A->length;
    int status = GR_SUCCESS, first = 1;

    /* counting sort by the degree in x_j */
    for (d = 0; d <= dA + 1; d++)
        cnt[d] = 0;
    for (t = 0; t < len; t++)
        cnt[e[nvars * t + j] + 1]++;
    for (d = 1; d <= dA + 1; d++)
        cnt[d] += cnt[d - 1];
    for (t = 0; t < len; t++)
        perm[cnt[e[nvars * t + j]]++] = t;
    /* now cnt[d] is the end of the run of degree d */

    for (t = 0; t < len; t++)
        memcpy((char *) sc + sz * t, GR_ENTRY(A->coeffs, perm[t], sz), sz);

    for (l = 0; l < nvars && status == GR_SUCCESS; l++)
    {
        if (l == j || dmax[l] == 0)
            continue;
        for (t = 0; t < len; t++)
            memcpy((char *) sg + sz * t, GR_ENTRY(pw[l], e[nvars * perm[t] + l], sz), sz);
        status |= _gr_vec_mul(u, first ? (gr_srcptr) sc : u, sg, len, cctx);
        first = 0;
    }
    if (first)
        status |= _gr_vec_set(u, sc, len, cctx);

    gr_poly_fit_length(a, dA + 1, cctx);
    for (d = 0; d <= dA; d++)
    {
        slong lo = (d == 0) ? 0 : cnt[d - 1];
        status |= _gr_vec_sum(GR_ENTRY(a->coeffs, d, sz),
                                GR_ENTRY(u, lo, sz), cnt[d] - lo, cctx);
    }
    _gr_poly_set_length(a, dA + 1, cctx);
    _gr_poly_normalise(a, cctx);

    return status;
}

/* in one pass for every variable j not done (with dmax[j] > 0), out[j] =
   A with the other variables at the point whose powers are pw: the values
   of the terms (u, by one vector product per variable) added at their
   degrees d in x_j, each sum times the inverse power ipw[j][d] of the
   point in x_j. For e the unpacked exponents of A (nvars per term); sg has
   room for A->length raw entries, u as many initialised ones. */
static int
_eval_except_all(gr_poly_struct * out, const gr_mpoly_t A, const ulong * e,
        const ulong * dmax, const char * done, gr_ptr const * pw,
        gr_ptr const * ipw, gr_ptr u, void * sg, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = GR_MPOLY_NVARS(ctx), sz = cctx->sizeof_elem;
    slong t, l, j, len = A->length;
    int status = GR_SUCCESS, first = 1;

    for (l = 0; l < nvars; l++)
    {
        if (dmax[l] == 0)
            continue;
        for (t = 0; t < len; t++)
            memcpy((char *) sg + sz * t, GR_ENTRY(pw[l], e[nvars * t + l], sz), sz);
        status |= _gr_vec_mul(u, first ? (gr_srcptr) A->coeffs : u, sg, len, cctx);
        first = 0;
    }
    if (first)
        status |= _gr_vec_set(u, A->coeffs, len, cctx);

    for (j = 0; j < nvars && status == GR_SUCCESS; j++)
    {
        gr_ptr c;

        if (done[j] || dmax[j] == 0)
            continue;

        gr_poly_fit_length(out + j, dmax[j] + 1, cctx);
        c = out[j].coeffs;
        status |= _gr_vec_zero(c, dmax[j] + 1, cctx);
        for (t = 0; t < len; t++)
        {
            gr_ptr ct = GR_ENTRY(c, e[nvars * t + j], sz);
            status |= gr_add(ct, ct, GR_ENTRY(u, t, sz), cctx);
        }
        status |= _gr_vec_mul(c, c, ipw[j], dmax[j] + 1, cctx);
        _gr_poly_set_length(out + j, dmax[j] + 1, cctx);
        _gr_poly_normalise(out + j, cctx);
    }

    return status;
}

/* over nmod: in one pass, for every variable j not done (with degree
   dmax[j] in A), the coefficients of A with the other variables at the
   point s (powers pw, inverse powers ipw): the values of the terms added
   at their degrees d in x_j, each sum times the inverse power of s_j^d,
   reading the packed exponents (at most one word); out[j] has room for
   dmax[j] + 1 coefficients */
static void
_eval_except_all_nmod(ulong ** out, const gr_mpoly_t A, const ulong * dmax,
        const char * done, ulong * const * pw, ulong * const * ipw,
        slong nvars, nmod_t mod, const mpoly_ctx_struct * mctx)
{
    slong t, j, l, N = mpoly_words_per_exp_sp(A->bits, mctx);
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - A->bits);
    const ulong * c = (const ulong *) A->coeffs;
    slong * off = flint_malloc(2 * nvars * sizeof(slong));
    slong * sh = off + nvars;
    ulong * et = flint_malloc(nvars * sizeof(ulong));

    for (j = 0; j < nvars; j++)
    {
        mpoly_gen_offset_shift_sp(off + j, sh + j, j, A->bits, mctx);
        if (!done[j])
            _nmod_vec_zero(out[j], dmax[j] + 1);
    }

    for (t = 0; t < A->length; t++)
    {
        const ulong * ex = A->exps + N * t;
        ulong m = c[t];
        for (l = 0; l < nvars; l++)
        {
            et[l] = (ex[off[l]] >> sh[l]) & mask;
            if (dmax[l] > 0)
                m = nmod_mul(m, pw[l][et[l]], mod);
        }
        for (j = 0; j < nvars; j++)
            if (!done[j])
                out[j][et[j]] = nmod_add(out[j][et[j]], m, mod);
    }

    for (j = 0; j < nvars; j++)
        if (!done[j])
            _nmod_vec_mul(out[j], out[j], ipw[j], dmax[j] + 1, mod);

    flint_free(off);
    flint_free(et);
}

/* sets bound[j] for the variables in both (the rest 0); returns 0 if it
   gave up on some variable, whose bound is then min(Amax, Bmax). Unless
   full, it stops (returning 1, with min(Amax, Bmax) for the variables
   left) as soon as the bounds rule out a gcd 1, A | B and B | A alike,
   the only uses of the bounds then. The variables share the random
   points: one per round, EST_ATTEMPTS rounds at most. */
static int
_gcd_degree_bounds_full(slong * bound, const gr_mpoly_t A, const gr_mpoly_t B,
          const gr_mpoly_gcd_limits_struct * L, int full, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = mctx->nvars, sz = cctx->sizeof_elem, j, l, t, maxd = 0;
    slong NA = mpoly_words_per_exp(A->bits, mctx), NB = mpoly_words_per_exp(B->bits, mctx);
    slong n = FLINT_MAX(A->length, B->length), attempt, left;
    gr_ptr s, u, tmp;
    gr_ptr * pw;
    gr_poly_t a, b, g;
    ulong * eA, * eB, * dmaxA, * dmaxB;
    slong * perm, * cnt;
    char * done;
    void * sc, * sg;
    flint_rand_t state;
    int status = GR_SUCCESS, maybe_one = 1, maybe_a = 1, maybe_b = 1;
    /* over nmod, the images in all variables at once */
    slong glen = 0;
    int fast = (cctx->which_ring == GR_CTX_NMOD &&
                A->bits <= FLINT_BITS && B->bits <= FLINT_BITS);
    ulong ** fa = NULL, ** fb = NULL, ** ipw = NULL;
    /* otherwise, where the bounds of three or more variables are all
       wanted, the images of each input in one pass (_eval_except_all) */
    gr_poly_struct * oa = NULL, * ob = NULL;
    gr_ptr * gipw = NULL;

    for (j = 0; j < nvars; j++)
        maxd = FLINT_MAX(maxd, FLINT_MAX(L->Amax[j], L->Bmax[j]));

    /* the univariate images are dense: none for degrees out of proportion
       to the terms (the bounds are then the degrees) */
    if (maxd > EST_MAX_FREE_DEGREE &&
        (ulong) maxd / EST_MAX_DEGREE_PER_TERM > (ulong) (A->length + B->length))
    {
        for (j = 0; j < nvars; j++)
            bound[j] = (L->Amax[j] == 0 || L->Bmax[j] == 0) ? 0 :
                                    FLINT_MIN(L->Amax[j], L->Bmax[j]);
        return 0;
    }

    if (fast)
    {
        fa = flint_malloc(3 * nvars * sizeof(ulong *));
        fb = fa + nvars;
        ipw = fb + nvars;
        for (j = 0; j < nvars; j++)
        {
            fa[j] = flint_malloc((L->Amax[j] + L->Bmax[j] + 2 + maxd + 1) * sizeof(ulong));
            fb[j] = fa[j] + L->Amax[j] + 1;
            ipw[j] = fb[j] + L->Bmax[j] + 1;
        }
    }

    flint_rand_init(state);
    GR_TMP_INIT_VEC(s, nvars, cctx);
    GR_TMP_INIT_VEC(u, n, cctx);
    GR_TMP_INIT(tmp, cctx);
    gr_poly_init(a, cctx);
    gr_poly_init(b, cctx);
    gr_poly_init(g, cctx);
    eA = flint_malloc((nvars * (A->length + B->length) + 2 * nvars) * sizeof(ulong));
    eB = eA + nvars * A->length;
    dmaxA = eB + nvars * B->length;
    dmaxB = dmaxA + nvars;
    perm = flint_malloc((n + maxd + 2) * sizeof(slong));
    cnt = perm + n;
    done = flint_malloc(nvars);
    sc = flint_malloc(2 * n * sz);
    sg = (char *) sc + n * sz;
    pw = flint_malloc(nvars * sizeof(gr_ptr));
    for (l = 0; l < nvars; l++)
    {
        pw[l] = flint_malloc((maxd + 1) * sz);
        _gr_vec_init(pw[l], maxd + 1, cctx);
    }

    /* the unpacked exponents, except for the one-pass evaluation */
    if (!fast)
    {
        for (t = 0; t < A->length; t++)
            mpoly_get_monomial_ui(eA + nvars * t, A->exps + NA * t, A->bits, mctx);
        for (t = 0; t < B->length; t++)
            mpoly_get_monomial_ui(eB + nvars * t, B->exps + NB * t, B->bits, mctx);
    }

    left = 0;
    for (j = 0; j < nvars; j++)
        left += (L->Amax[j] > 0 && L->Bmax[j] > 0);
    if (!fast && left >= 3)
    {
        oa = flint_malloc(2 * nvars * sizeof(gr_poly_struct));
        ob = oa + nvars;
        gipw = flint_malloc(nvars * sizeof(gr_ptr));
        for (l = 0; l < nvars; l++)
        {
            gr_poly_init(oa + l, cctx);
            gr_poly_init(ob + l, cctx);
            gipw[l] = flint_malloc((maxd + 1) * sz);
            _gr_vec_init(gipw[l], maxd + 1, cctx);
        }
    }

    left = 0;
    for (j = 0; j < nvars; j++)
    {
        dmaxA[j] = L->Amax[j];
        dmaxB[j] = L->Bmax[j];
        bound[j] = 0;
        done[j] = 1;
        if (L->Amax[j] <= 0 || L->Bmax[j] <= 0)
            continue;
        bound[j] = FLINT_MIN(L->Amax[j], L->Bmax[j]);
        done[j] = 0;
        left++;
    }

    for (attempt = 0; attempt < EST_ATTEMPTS && left > 0 && status == GR_SUCCESS; attempt++)
    {
        int all;

        for (l = 0; l < nvars; l++)
        {
            slong m;
            gr_ptr sl = GR_ENTRY(s, l, sz);
            if (L->Amax[l] == 0 && L->Bmax[l] == 0)
                continue;
            status |= gr_randtest_not_zero(sl, state, cctx);
            status |= gr_set_ui(tmp, n_randlimb(state), cctx);
            status |= gr_add(sl, sl, tmp, cctx);
            status |= gr_one(pw[l], cctx);
            for (m = 1; m <= FLINT_MAX(L->Amax[l], L->Bmax[l]); m++)
                status |= gr_mul(GR_ENTRY(pw[l], m, sz), GR_ENTRY(pw[l], m - 1, sz), sl, cctx);
        }

        /* over nmod, all the images; a zero coordinate (no inverse powers)
           wastes the round */
        if (fast && status == GR_SUCCESS)
        {
            nmod_t mod = NMOD_CTX(cctx);
            int zero = 0;
            for (l = 0; l < nvars && !zero; l++)
            {
                slong m;
                ulong inv, * il = ipw[l];
                if (L->Amax[l] == 0 && L->Bmax[l] == 0)
                    continue;
                if (((ulong *) s)[l] == 0)
                {
                    zero = 1;
                    break;
                }
                inv = nmod_inv(((ulong *) s)[l], mod);
                il[0] = 1;
                for (m = 1; m <= FLINT_MAX(L->Amax[l], L->Bmax[l]); m++)
                    il[m] = nmod_mul(il[m - 1], inv, mod);
            }
            if (zero)
                continue;
            _eval_except_all_nmod(fa, A, dmaxA, done, (ulong * const *) pw, ipw, nvars, mod, mctx);
            _eval_except_all_nmod(fb, B, dmaxB, done, (ulong * const *) pw, ipw, nvars, mod, mctx);
        }

        /* otherwise in one pass, if every coordinate is invertible */
        all = (oa != NULL && status == GR_SUCCESS);
        for (l = 0; l < nvars && all; l++)
        {
            slong m;
            if (L->Amax[l] == 0 && L->Bmax[l] == 0)
                continue;
            if (gr_inv(tmp, GR_ENTRY(s, l, sz), cctx) != GR_SUCCESS)
            {
                all = 0;
                break;
            }
            status |= gr_one(gipw[l], cctx);
            for (m = 1; m <= FLINT_MAX(L->Amax[l], L->Bmax[l]); m++)
                status |= gr_mul(GR_ENTRY(gipw[l], m, sz), GR_ENTRY(gipw[l], m - 1, sz), tmp, cctx);
        }
        if (all && status == GR_SUCCESS)
        {
            status |= _eval_except_all(oa, A, eA, dmaxA, done, pw, gipw, u, sc, ctx);
            status |= _eval_except_all(ob, B, eB, dmaxB, done, pw, gipw, u, sc, ctx);
        }

        for (j = 0; j < nvars && status == GR_SUCCESS; j++)
        {
            slong dA = L->Amax[j], dB = L->Bmax[j];

            if (done[j])
                continue;

            if (fast)
            {
                /* only the degree of the gcd, by the nmod Euclid */
                const ulong * P = (dA >= dB) ? fa[j] : fb[j];
                const ulong * Q = (dA >= dB) ? fb[j] : fa[j];
                slong lP = FLINT_MAX(dA, dB) + 1, lQ = FLINT_MIN(dA, dB) + 1;
                if (fa[j][dA] == 0 || fb[j][dB] == 0)
                    continue;   /* a leading coefficient vanished */
                gr_poly_fit_length(g, lQ, cctx);
                glen = _nmod_poly_gcd(g->coeffs, P, lP, Q, lQ, NMOD_CTX(cctx));
            }
            else if (all)
            {
                if (oa[j].length != dA + 1 || ob[j].length != dB + 1)
                    continue;       /* a leading coefficient vanished */
                status |= gr_poly_gcd(g, oa + j, ob + j, cctx);
                glen = g->length;
            }
            else
            {
                status |= _eval_except(a, A, eA, j, dA, dmaxA, pw, u, sc, sg, perm, cnt, ctx);
                if (status != GR_SUCCESS || a->length != dA + 1)
                    continue;       /* a leading coefficient vanished */
                status |= _eval_except(b, B, eB, j, dB, dmaxB, pw, u, sc, sg, perm, cnt, ctx);
                if (status != GR_SUCCESS || b->length != dB + 1)
                    continue;
                status |= gr_poly_gcd(g, a, b, cctx);
                glen = g->length;
            }

            if (status == GR_SUCCESS)
            {
                bound[j] = glen - 1;
                done[j] = 1;
                left--;
                maybe_one = maybe_one && bound[j] == 0;
                maybe_a = maybe_a && bound[j] == dA;
                maybe_b = maybe_b && bound[j] == dB;
                if (!full && !maybe_one && !maybe_a && !maybe_b)
                    break;
            }
        }

        if (!full && !maybe_one && !maybe_a && !maybe_b)
            break;
    }

    for (l = 0; l < nvars; l++)
    {
        _gr_vec_clear(pw[l], maxd + 1, cctx);
        flint_free(pw[l]);
    }
    flint_free(pw);
    if (fast)
    {
        for (j = 0; j < nvars; j++)
            flint_free(fa[j]);
        flint_free(fa);
    }
    if (oa != NULL)
    {
        for (l = 0; l < nvars; l++)
        {
            gr_poly_clear(oa + l, cctx);
            gr_poly_clear(ob + l, cctx);
            _gr_vec_clear(gipw[l], maxd + 1, cctx);
            flint_free(gipw[l]);
        }
        flint_free(oa);
        flint_free(gipw);
    }
    flint_free(sc);
    flint_free(done);
    flint_free(perm);
    flint_free(eA);
    gr_poly_clear(a, cctx);
    gr_poly_clear(b, cctx);
    gr_poly_clear(g, cctx);
    GR_TMP_CLEAR(tmp, cctx);
    GR_TMP_CLEAR_VEC(u, n, cctx);
    GR_TMP_CLEAR_VEC(s, nvars, cctx);
    flint_rand_clear(state);

    return status == GR_SUCCESS &&
            (left == 0 || (!maybe_one && !maybe_a && !maybe_b));
}

static int
_gcd_degree_bounds(slong * bound, const gr_mpoly_t A, const gr_mpoly_t B,
                    const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx)
{
    return _gcd_degree_bounds_full(bound, A, B, L, 0, ctx);
}

/*
    The bounds over a small prime field GF(p): by evaluation in GF(p^k), for
    the least k with p^k >= EST_EXT_CARDINALITY (the field itself has too
    few points to keep the degrees).
*/
#define EST_EXT_CARDINALITY 1024
#define EST_ZECH_MIN_TERMS 256

/* or where the univariate gcds of a round (about nvars maxdeg^2 products)
   reach twice the table size */
static int
_est_zech_pays(ulong pk, const gr_mpoly_gcd_limits_struct * L, slong nvars)
{
    slong j;
    double m = 0;
    for (j = 0; j < nvars; j++)
        m = FLINT_MAX(m, (double) FLINT_MAX(L->Amax[j], L->Bmax[j]));
    return (double) nvars * m * m >= 2.0 * (double) pk;
}

static int
_gcd_degree_bounds_small(slong * bound, const gr_mpoly_t A, const gr_mpoly_t B,
                    const gr_mpoly_gcd_limits_struct * L, int full, gr_mpoly_ctx_t ctx)
{
    ulong p, pk;
    slong k;
    gr_ctx_t E;
    gr_mpoly_ctx_t Ectx;
    gr_mpoly_t AE, BE;
    int ok = 0;

    {
        fmpz_t q;
        fmpz_init(q);
        if (GR_MPOLY_CCTX(ctx)->which_ring != GR_CTX_NMOD ||
            gr_ctx_cardinality_fmpz(q, GR_MPOLY_CCTX(ctx)) != GR_SUCCESS ||
            !fmpz_abs_fits_ui(q) || !n_is_prime(fmpz_get_ui(q)))
        {
            fmpz_clear(q);
            return 0;
        }
        p = fmpz_get_ui(q);
        fmpz_clear(q);
    }
    for (k = 1, pk = p; pk < EST_EXT_CARDINALITY; k++)
        pk *= p;

    /* with Zech logarithms (products by addition, as the typed modules)
       for inputs of EST_ZECH_MIN_TERMS terms or more (their tables cost
       more for small ones) */
    if (A->length + B->length >= EST_ZECH_MIN_TERMS ||
            _est_zech_pays(pk, L, GR_MPOLY_NVARS(ctx)))
        gr_ctx_init_fq_zech(E, p, k, "z");
    else
        gr_ctx_init_fq_nmod_packed(E, p, k, "z");
    _gr_mpoly_ctx_init_same_monomials(Ectx, E, ctx);
    gr_mpoly_init(AE, Ectx);
    gr_mpoly_init(BE, Ectx);

    if (_ext_map_mpoly(AE, Ectx, A, ctx, 1, 0) == GR_SUCCESS &&
        _ext_map_mpoly(BE, Ectx, B, ctx, 1, 0) == GR_SUCCESS)
        ok = _gcd_degree_bounds_full(bound, AE, BE, L, full, Ectx);

    gr_mpoly_clear(AE, Ectx);
    gr_mpoly_clear(BE, Ectx);
    gr_mpoly_ctx_clear(Ectx);
    gr_ctx_clear(E);

    return ok;
}

/*
    With the degree bounds: GR_SUCCESS with the gcd 1, or A or B when it
    divides the other; GR_UNABLE otherwise (nothing is changed then). With
    small, the bounds come from _gcd_degree_bounds_small.
*/
/* the prime of an nmod field, or 0 */
static ulong
_small_prime(gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    return (cctx->which_ring == GR_CTX_NMOD) ? NMOD_CTX(cctx).n : 0;
}

static int
_gcd_by_estimates(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, int small, slong * gbound,
            int * have_gbound, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx);
    slong * bound;
    int trivial = 1, try_a = 1, try_b = 1, status = GR_UNABLE;
    gr_mpoly_t Q;

    bound = flint_malloc(nvars * sizeof(slong));
    /* over a small prime field, first in the field itself (as the typed
       modules do: the bounds are valid wherever the leading coefficients
       do not vanish), in GF(p^k) where that gives up or p < 8 - nvars */
    if (!(small ? ((nvars + (slong) _small_prime(ctx) >= 8 &&
                    _gcd_degree_bounds_full(bound, A, B, L, gbound != NULL, ctx)) ||
                   _gcd_degree_bounds_small(bound, A, B, L, gbound != NULL, ctx))
                : _gcd_degree_bounds_full(bound, A, B, L, gbound != NULL, ctx)))
    {
        flint_free(bound);
        return GR_UNABLE;
    }
    if (gbound != NULL)
    {
        for (j = 0; j < nvars; j++)
            gbound[j] = bound[j];
        *have_gbound = 1;
    }

    for (j = 0; j < nvars; j++)
    {
        if (bound[j] != 0)
            trivial = 0;
        if (L->Amax[j] != bound[j])
            try_a = 0;
        if (L->Bmax[j] != bound[j])
            try_b = 0;
    }
    flint_free(bound);

    if (trivial)
    {
        status = GR_SUCCESS;
        if (Abar != NULL)
            status |= gr_mpoly_set(Abar, A, ctx);
        if (Bbar != NULL)
            status |= gr_mpoly_set(Bbar, B, ctx);
        status |= gr_mpoly_one(G, ctx);
        return status;
    }

    gr_mpoly_init(Q, ctx);
    if (try_a && gr_mpoly_divides(Q, B, A, ctx) == GR_SUCCESS)
    {
        status = GR_SUCCESS;
        if (Bbar != NULL)
            gr_mpoly_swap(Bbar, Q, ctx);
        if (Abar != NULL)
            status |= gr_mpoly_one(Abar, ctx);
        status |= gr_mpoly_set(G, A, ctx);
    }
    else if (try_b && gr_mpoly_divides(Q, A, B, ctx) == GR_SUCCESS)
    {
        status = GR_SUCCESS;
        if (Abar != NULL)
            gr_mpoly_swap(Abar, Q, ctx);
        if (Bbar != NULL)
            status |= gr_mpoly_one(Bbar, ctx);
        status |= gr_mpoly_set(G, B, ctx);
    }
    gr_mpoly_clear(Q, ctx);

    if (status == GR_SUCCESS)
        status |= _canonicalise(G, Abar, Bbar, ctx);

    return status;
}

/*
    Hensel lifting suits inputs filling less than 1/HENSEL_SPARSITY of their
    degree boxes (in two or more variables), over fields of at least
    HENSEL_MIN_CARDINALITY elements (q as set by the caller, finite fields
    only).
*/
#define HENSEL_SPARSITY 16

/*
    Brown's algorithm instead where its dense recursion by the degree bounds
    of the gcd (_brown_estimate) costs less than HENSEL_BROWN_RATIO times
    the terms of the inputs: on the fmpz_mpoly power benchmarks Brown took
    0.5-0.75x the time of Hensel lifting at ratios 23-36 (boldsparse4), and
    Hensel 0.13x the time of Brown at 170 (the nmod_mpoly set d); at 56
    (sparse3) they split.
*/
#define HENSEL_BROWN_RATIO 48
#define HENSEL_MIN_CARDINALITY 65536

/* whether A has the term X^d (d = deg_X A), i.e. its leading coefficient
   in X has a constant term */
static int
_lc_has_constant(const gr_mpoly_t A, slong X, ulong d, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, nvars = mctx->nvars, N = mpoly_words_per_exp(A->bits, mctx);
    ulong * e;
    int r = 0;

    e = flint_malloc(nvars * sizeof(ulong));
    for (i = 0; i < A->length && !r; i++)
    {
        mpoly_get_monomial_ui(e, A->exps + N * i, A->bits, mctx);
        r = (e[X] == d);
        for (j = 0; j < nvars && r; j++)
            if (j != X && e[j] != 0)
                r = 0;
    }
    flint_free(e);
    return r;
}

static int
_hensel_suits(const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_gcd_limits_struct * L, const fmpz_t q, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx), present = 0;
    double boxA = 1, boxB = 1;

    if (gr_ctx_is_finite(GR_MPOLY_CCTX(ctx)) != T_TRUE ||
        gr_ctx_cardinality_fmpz((fmpz *) q, GR_MPOLY_CCTX(ctx)) != GR_SUCCESS ||
        fmpz_cmp_ui(q, HENSEL_MIN_CARDINALITY) < 0)
        return 0;

    for (j = 0; j < nvars; j++)
    {
        if (L->Amax[j] == 0 && L->Bmax[j] == 0)
            continue;
        present++;
        boxA *= (double) L->Amax[j] + 1;
        boxB *= (double) L->Bmax[j] + 1;
    }

    if (present < 2 ||
        (double) A->length * HENSEL_SPARSITY >= boxA ||
        (double) B->length * HENSEL_SPARSITY >= boxB)
        return 0;

    /* the point zero must keep the degrees in the main variable X of
       _gr_mpoly_gcd_hensel (smallest min(deg A, deg B)): the leading
       coefficients in X need constant terms */
    {
        slong X = -1;
        for (j = 0; j < nvars; j++)
            if (L->Amax[j] > 0 && L->Bmax[j] > 0 &&
                (X < 0 || FLINT_MIN(L->Amax[j], L->Bmax[j]) < FLINT_MIN(L->Amax[X], L->Bmax[X])))
                X = j;
        if (X < 0)
            return 0;
        return _lc_has_constant(A, X, L->Amax[X], ctx) &&
               _lc_has_constant(B, X, L->Bmax[X], ctx);
    }
}

/*
    As the typed GCDs decide: over small finite fields, Hensel lifting at a
    random point first when some degree exceeds q/2 (Brown's algorithm in
    the field itself has too few points then) and the inputs are not too
    sparse: A, B fill more than HENSEL_SMALL_DENSITY of their degree boxes,
    or of their total-degree simplices. Only for fewer than EXT_MIN_TERMS
    terms; larger inputs go to the extension directly.
*/
#define HENSEL_SMALL_DENSITY 0.001

static double
_simplex_fill(const gr_mpoly_t A, slong present, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, nvars = mctx->nvars, N = mpoly_words_per_exp(A->bits, mctx);
    ulong * e, t, tdeg = 0;
    double v;

    e = flint_malloc(nvars * sizeof(ulong));
    for (i = 0; i < A->length; i++)
    {
        mpoly_get_monomial_ui(e, A->exps + N * i, A->bits, mctx);
        for (t = 0, j = 0; j < nvars; j++)
            t += e[j];
        tdeg = FLINT_MAX(tdeg, t);
    }
    flint_free(e);

    /* binomial(tdeg + present, present) */
    for (v = 1, j = 1; j <= present; j++)
        v = v * (double) (tdeg + j) / (double) j;

    return (double) A->length / v;
}

static int
_hensel_small_suits(const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx), present = 0;
    double boxA = 1, boxB = 1, density;
    int big_degree = 0;
    fmpz_t q;
    ulong qq;

    if (A->length + B->length >= EXT_MIN_TERMS ||
            A->bits > FLINT_BITS || B->bits > FLINT_BITS ||
            gr_ctx_is_finite(GR_MPOLY_CCTX(ctx)) != T_TRUE)
        return 0;

    fmpz_init(q);
    if (gr_ctx_cardinality_fmpz(q, GR_MPOLY_CCTX(ctx)) != GR_SUCCESS ||
        fmpz_cmp_ui(q, HENSEL_MIN_CARDINALITY) >= 0)
    {
        fmpz_clear(q);
        return 0;
    }
    qq = fmpz_get_ui(q);
    fmpz_clear(q);

    for (j = 0; j < nvars; j++)
    {
        if (L->Amax[j] == 0 && L->Bmax[j] == 0)
            continue;
        present++;
        boxA *= (double) L->Amax[j] + 1;
        boxB *= (double) L->Bmax[j] + 1;
        if (FLINT_MAX(L->Amax[j], L->Bmax[j]) > qq / 2)
            big_degree = 1;
    }

    if (present < 2 || !big_degree)
        return 0;

    density = A->length / boxA + B->length / boxB;
    if (density > HENSEL_SMALL_DENSITY)
        return 1;

    density = FLINT_MAX(density, _simplex_fill(A, present, ctx) +
                                 _simplex_fill(B, present, ctx));
    return density > HENSEL_SMALL_DENSITY;
}

/*
    The GCD over Z by images modulo word-size primes (Brown's modular
    algorithm, with the coefficients by the Chinese remainder theorem):
    with A, B primitive and gamma = gcd(lc(A), lc(B)), the generic GCD over
    Z/pZ gives the monic image of G; scaled to leading coefficient gamma
    and combined by CRT over the primes whose images have the smallest
    leading monomial, it is G up to a constant once the coefficients are
    stable, which division over Z confirms.
*/

#define MULTIMOD_MAX_PRIMES 2000

/* the primes after 2^(FLINT_BITS - 2), the first ones from a table (the
   primality tests of n_nextprime cost as much as a small gcd) */
#if FLINT_BITS == 64
static const ulong _multimod_primes[] = {
    UWORD(4611686018427388039), UWORD(4611686018427388073), UWORD(4611686018427388081),
    UWORD(4611686018427388091), UWORD(4611686018427388093), UWORD(4611686018427388097),
    UWORD(4611686018427388157), UWORD(4611686018427388181), UWORD(4611686018427388207),
    UWORD(4611686018427388247), UWORD(4611686018427388273), UWORD(4611686018427388279),
    UWORD(4611686018427388289), UWORD(4611686018427388291), UWORD(4611686018427388319),
    UWORD(4611686018427388331)};
#define MULTIMOD_NUM_TABLE 16
#else
#define MULTIMOD_NUM_TABLE 0
#endif

static ulong
_multimod_prime(slong i, ulong prev)
{
#if FLINT_BITS == 64
    if (i < MULTIMOD_NUM_TABLE)
        return _multimod_primes[i];
#endif
    if (i == 0)
        prev = UWORD(1) << (FLINT_BITS - 2);
    return n_nextprime(prev, 1);
}
#define ZC(A) ((fmpz *) (A)->coeffs)

/* Ap = A mod p (zero terms dropped), in the bits of A */
static void
_reduce_mod(gr_mpoly_t Ap, gr_mpoly_ctx_t pctx, const gr_mpoly_t A,
                                        nmod_t mod, gr_mpoly_ctx_t ctx)
{
    slong i, k, N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    const fmpz * c = A->coeffs;
    ulong * d;

    gr_mpoly_fit_length_reset_bits(Ap, A->length, A->bits, pctx);
    d = Ap->coeffs;
    k = 0;
    for (i = 0; i < A->length; i++)
    {
        d[k] = fmpz_get_nmod(c + i, mod);
        if (d[k] == 0)
            continue;
        mpoly_monomial_set(Ap->exps + N * k, A->exps + N * i, N);
        k++;
    }
    _gr_mpoly_set_length(Ap, k, pctx);
}

/*
    The residues of the coefficients of A and B (and gamma) modulo batches
    of consecutive primes of _multimod_prime, for inputs with coefficients
    of more than one word, by _fmpz_vec_multi_mod_ui_batch (shared with
    fmpz_poly_gcd_modular): a coefficient is reduced modulo all primes of a
    batch at once by a remainder tree where that pays (at most two words
    per prime, or 16 primes or more, reduced first modulo their product),
    else by one reduction per prime. The first two primes come alone, the
    image and the one that checks it (a small gcd needs no more); the
    batches then double from 2 up to MULTIMOD_BATCH_MAX primes and
    MULTIMOD_BATCH_WORDS words of residues per input, not beyond the
    estimate est of the primes the heights of the inputs need while it
    lasts, then by a quarter of the primes so far.
*/
#define MULTIMOD_BATCH_MAX 256
#define MULTIMOD_BATCH_WORDS (WORD(1) << 20)

typedef struct
{
    slong first, num;       /* the primes of indices first, ..., first + num - 1 */
    slong est;              /* the estimate of the primes needed */
    ulong last;             /* the last of them (0 before the first batch) */
    ulong * primes;
    ulong * ra, * rb;       /* num rows of A->length and B->length residues */
    ulong * rg;             /* those of gamma */
}
_mm_batch_struct;

static int
_mm_batch_wanted(const gr_mpoly_t A, const gr_mpoly_t B)
{
    /* (negative where some coefficient is) */
    return FLINT_ABS(_fmpz_vec_max_bits(ZC(A), A->length)) > FLINT_BITS - 2 ||
           FLINT_ABS(_fmpz_vec_max_bits(ZC(B), B->length)) > FLINT_BITS - 2;
}

static void
_mm_batch_init(_mm_batch_struct * Bt)
{
    Bt->first = Bt->num = Bt->est = 0;
    Bt->last = 0;
    Bt->primes = Bt->ra = Bt->rb = Bt->rg = NULL;
}

static void
_mm_batch_clear(_mm_batch_struct * Bt)
{
    flint_free(Bt->primes);
    flint_free(Bt->ra);
    flint_free(Bt->rb);
    flint_free(Bt->rg);
}

/* the batch starting at the prime of index first, after the previous one */
static void
_mm_batch_fill(_mm_batch_struct * Bt, slong first, const gr_mpoly_t A,
                                const gr_mpoly_t B, const fmpz_t gamma)
{
    slong j, num, len = FLINT_MAX(FLINT_MAX(A->length, B->length), 1);
    nmod_t * mods;
    ulong prev;

    if (first < 2)
        num = 1;
    else
    {
        num = FLINT_MAX(2, FLINT_MIN(2 * Bt->num, MULTIMOD_BATCH_MAX));
        if (first < Bt->est)
            num = FLINT_MIN(num, FLINT_MAX(2, Bt->est - first));
        else
            num = FLINT_MIN(num, FLINT_MAX(2, first / 4));
    }
    num = FLINT_MAX(1, FLINT_MIN(num, MULTIMOD_BATCH_WORDS / len));

    prev = (Bt->num == 0) ? UWORD(1) << (FLINT_BITS - 2) : Bt->last;
    Bt->primes = flint_realloc(Bt->primes, num * sizeof(ulong));
    for (j = 0; j < num; j++)
        Bt->primes[j] = prev = _multimod_prime(first + j, prev);
    Bt->first = first;
    Bt->num = num;
    Bt->last = prev;

    Bt->ra = flint_realloc(Bt->ra, num * FLINT_MAX(A->length, 1) * sizeof(ulong));
    Bt->rb = flint_realloc(Bt->rb, num * FLINT_MAX(B->length, 1) * sizeof(ulong));
    Bt->rg = flint_realloc(Bt->rg, num * sizeof(ulong));

    mods = flint_malloc(num * sizeof(nmod_t));
    for (j = 0; j < num; j++)
        nmod_init(mods + j, Bt->primes[j]);

    _fmpz_vec_multi_mod_ui_batch(Bt->ra, A->length, ZC(A), A->length,
                                 Bt->rb, B->length, ZC(B), B->length,
                                 Bt->rg, 1, gamma, 1, Bt->primes, mods, num);
    flint_free(mods);
}

/* Ap = A mod p from the residues r of its coefficients (zero terms
   dropped), in the bits of A */
static void
_reduce_mod_residues(gr_mpoly_t Ap, gr_mpoly_ctx_t pctx, const gr_mpoly_t A,
                                        const ulong * r, gr_mpoly_ctx_t ctx)
{
    slong i, k, N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    ulong * d;

    gr_mpoly_fit_length_reset_bits(Ap, A->length, A->bits, pctx);
    d = Ap->coeffs;
    k = 0;
    for (i = 0; i < A->length; i++)
    {
        if (r[i] == 0)
            continue;
        d[k] = r[i];
        mpoly_monomial_set(Ap->exps + N * k, A->exps + N * i, N);
        k++;
    }
    _gr_mpoly_set_length(Ap, k, pctx);
}

/*
    H = the combination by CRT of H (mod m) and Gp (mod p, exponents in
    H->bits), symmetric; m *= p. With the
    inverse of m mod p computed once: a coefficient h becomes h + m s, s
    in (-p/2, p/2] the residue of (g - h) / m mod p (where s = 0, as for
    every coefficient of a stable H, h itself). For h in the symmetric
    range of m (as the images lifted by _lift_image and the merges keep
    it), |h + m s| <= (m - 1)/2 + m (p - 1)/2 = (m p - 1)/2, in the
    symmetric range of m p.
*/
static void
_crt_merge(gr_mpoly_t H, fmpz_t m, const gr_mpoly_t Gp, ulong p,
                            gr_mpoly_t T, const ulong * cmpmask, slong N,
                            gr_mpoly_ctx_t ctx)
{
    slong i = 0, j = 0, k = 0;
    fmpz * hc = H->coeffs;
    const ulong * gc = Gp->coeffs;
    fmpz * tc;
    nmod_t mod;
    ulong minv, hp, gv, sres;
    int cmp, have_h;

    nmod_init(&mod, p);
    minv = n_invmod(fmpz_get_nmod(m, mod), p);

    gr_mpoly_fit_length_reset_bits(T, H->length + Gp->length, H->bits, ctx);
    tc = T->coeffs;

    while (i < H->length || j < Gp->length)
    {
        if (i >= H->length)
            cmp = -1;
        else if (j >= Gp->length)
            cmp = 1;
        else
            cmp = mpoly_monomial_cmp(H->exps + N * i, Gp->exps + N * j, N, cmpmask);

        have_h = (cmp >= 0);
        gv = (cmp <= 0) ? gc[j] : 0;
        hp = have_h ? fmpz_get_nmod(hc + i, mod) : 0;
        sres = nmod_mul(nmod_sub(gv, hp, mod), minv, mod);

        if (have_h)
            fmpz_swap(tc + k, hc + i);
        else
            fmpz_zero(tc + k);

        if (sres != 0)
        {
            if (sres > p / 2)
                fmpz_submul_ui(tc + k, m, p - sres);
            else
                fmpz_addmul_ui(tc + k, m, sres);
#if FLINT_WANT_ASSERT
            {
                fmpz_t h2;
                fmpz_init(h2);
                fmpz_mul_2exp(h2, tc + k, 1);
                fmpz_abs(h2, h2);
                fmpz_submul_ui(h2, m, p);
                FLINT_ASSERT(fmpz_sgn(h2) < 0);
                fmpz_clear(h2);
            }
#endif
        }

        mpoly_monomial_set(T->exps + N * k, (cmp >= 0) ? H->exps + N * i : Gp->exps + N * j, N);
        if (cmp >= 0)
            i++;
        if (cmp <= 0)
            j++;

        if (!fmpz_is_zero(tc + k))
            k++;
    }
    _gr_mpoly_set_length(T, k, ctx);
    gr_mpoly_swap(H, T, ctx);
    fmpz_mul_ui(m, m, p);
}

static int _gcd_core_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data);

/*
    Whether to divide by the primitive part of the stable interpolant H
    rather than add the primes the heights need, about (bits(bound) -
    bits(m)) / 62 + 1: the divisions by H cost about len(H) words(H) per
    term of the inputs, each prime at least a reduction and an image of
    them (MULTIMOD_DIV_RATIO operations per term, as fitted on the
    fmpz_mpoly_q benchmarks, where H of 3 terms needed 30 more primes and
    one of 3512 terms one more).
*/
#define MULTIMOD_DIV_RATIO 4

/*
    An interpolant H whose coefficients are all at least
    MULTIMOD_EARLY_MARGIN bits below the modulus m (which the symmetric
    lift of an H not yet determined gives with probability about
    2^-MARGIN per coefficient) is tried by division, after any prime: a
    gcd then needs the primes its coefficients need, a small one a single
    image, rather than one more to show H unchanged (which the margin
    test subsumes: 0.87 to 0.98 times the instructions for gcds of 10 to
    1500 bits of inputs of 2000 bits). After a failed try, the next waits
    for MULTIMOD_EARLY_MARGIN more bits of m.
*/
#define MULTIMOD_EARLY_MARGIN 8

/* the prime of the degree estimates before the images (the first prime
   after 2^20), for degrees below 2^12 */
#define MULTIMOD_EST_SMALL_PRIME UWORD(1048583)
#define MULTIMOD_EST_SMALL_DEGREE (WORD(1) << 12)

static int
_multimod_early(const gr_mpoly_t H, const fmpz_t m)
{
    slong hbits = FLINT_ABS(_fmpz_vec_max_bits((const fmpz *) H->coeffs, H->length));
    return hbits + MULTIMOD_EARLY_MARGIN <= (slong) fmpz_bits(m) - 1;
}

static int
_multimod_divide_first(const gr_mpoly_t H, const fmpz_t m, const fmpz_t bound)
{
    slong hbits = FLINT_ABS(_fmpz_vec_max_bits((const fmpz *) H->coeffs, H->length));
    slong more = (slong) fmpz_bits(bound) - (slong) fmpz_bits(m);
    double primes = FLINT_MAX(more, 0) / 62.0 + 1;
    double cost = (double) H->length * (hbits / FLINT_BITS + 1);

    return cost < MULTIMOD_DIV_RATIO * primes;
}

/* H = Gm (mod p) lifted symmetrically, in the bits of Gm (N words) */
static void
_lift_image(gr_mpoly_t H, const gr_mpoly_t Gm, ulong p, slong N, gr_mpoly_ctx_t ctx)
{
    fmpz * hc;
    slong i;
    gr_mpoly_fit_length_reset_bits(H, Gm->length, Gm->bits, ctx);
    hc = H->coeffs;
    for (i = 0; i < Gm->length; i++)
        fmpz_set_ui_smod(hc + i, ((const ulong *) Gm->coeffs)[i], p);
    mpoly_copy_monomials(H->exps, Gm->exps, Gm->length, N);
    _gr_mpoly_set_length(H, Gm->length, ctx);
}

/* l1 = the sum and linf = the maximum of the absolute values of the
   coefficients of A */
static void
_norms(fmpz_t l1, fmpz_t linf, const gr_mpoly_t A)
{
    slong i;
    const fmpz * c = A->coeffs;
    fmpz_zero(l1);
    fmpz_zero(linf);
    for (i = 0; i < A->length; i++)
    {
        if (fmpz_cmpabs(linf, c + i) < 0)
            fmpz_abs(linf, c + i);
        if (fmpz_sgn(c + i) >= 0)
            fmpz_add(l1, l1, c + i);
        else
            fmpz_sub(l1, l1, c + i);
    }
}

/* whether H HA = gamma A follows from the congruence mod m: with
   2 min(|H|_1 |HA|_inf, |H|_inf |HA|_1) < m */
static int
_height_ok(const gr_mpoly_t H, const gr_mpoly_t HA, const fmpz_t m)
{
    fmpz_t a1, ai, h1, hi, t, u;
    int r;
    fmpz_init(a1); fmpz_init(ai); fmpz_init(h1); fmpz_init(hi);
    fmpz_init(t); fmpz_init(u);
    _norms(h1, hi, H);
    _norms(a1, ai, HA);
    fmpz_mul(t, h1, ai);
    fmpz_mul(u, hi, a1);
    if (fmpz_cmp(u, t) < 0)
        fmpz_swap(t, u);
    fmpz_mul_2exp(t, t, 1);
    r = fmpz_cmp(t, m) < 0;
    fmpz_clear(a1); fmpz_clear(ai); fmpz_clear(h1); fmpz_clear(hi);
    fmpz_clear(t); fmpz_clear(u);
    return r;
}

/*
    G = gcd(A, B) over Z with the cofactors (either may be NULL), for A, B
    nonzero with exponents of at most FLINT_BITS bits; G canonical
    (positive leading coefficient). GR_UNABLE if no good primes are found.
*/
static int _gcd_multimod_algo(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, unsigned int algo,
            gr_mpoly_ctx_t ctx);

int
_gr_mpoly_gcd_multimod(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gcd_multimod_algo(G, Abar, Bbar, A, B, MPOLY_GCD_USE_ALL, ctx);
}

/* the same with the images of one algorithm if algo is one of
   MPOLY_GCD_USE_BROWN (dense), _ZIPPEL (Zippel's images after the first)
   and _HENSEL, else (MPOLY_GCD_USE_ALL) those of the generic GCD */
static int
_gcd_multimod_algo(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, unsigned int algo,
            gr_mpoly_ctx_t ctx)
{
    int zip = (algo == MPOLY_GCD_USE_ZIPPEL) ? ZIP_ALWAYS :
              (algo == MPOLY_GCD_USE_ALL) ? ZIP_AUTO : ZIP_NEVER;
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    flint_bitcnt_t bits = FLINT_MAX(A->bits, B->bits);
    slong N = mpoly_words_per_exp(bits, mctx), nprimes;
    gr_mpoly_t Ap, Bp, H, T, Gt, Qa, Qb;
    gr_mpoly_t Am, Bm, Gm;
    gr_ctx_t pcctx;
    gr_mpoly_ctx_t pctx;
    fmpz_t cA, cB, g, gamma, m, t;
    ulong p, * cmpmask, * lmH;
    int status = GR_SUCCESS, have_H = 0, done = 0, have_form = 0;
    int tried_est = 0, tried_a = 0, tried_b = 0, alias_A, alias_B;
    int est_ok = 0, pre_ta = 1, pre_tb = 1, coprime = 0;
    slong next_try_bits = 0;
    gr_mpoly_t HA, HB, Abm, Bbm;
    fmpz_t bound;
    slong nimages = 0, x0, * dG, * dA, * dB;
    _form_struct F;
    flint_rand_t state;
    nmod_t mod;
    _mm_batch_struct batch;
    int use_batch = 0;

    if (A->bits > FLINT_BITS || B->bits > FLINT_BITS)
        return GR_UNABLE;

    _mm_batch_init(&batch);

    fmpz_init(cA); fmpz_init(cB); fmpz_init(g); fmpz_init(gamma);
    fmpz_init(m); fmpz_init(t);
    gr_mpoly_init(H, ctx);
    gr_mpoly_init(T, ctx); gr_mpoly_init(Gt, ctx); gr_mpoly_init(Qa, ctx);
    gr_mpoly_init(Qb, ctx);
    gr_mpoly_init(HA, ctx); gr_mpoly_init(HB, ctx);
    fmpz_init(bound);
    cmpmask = flint_malloc(2 * N * sizeof(ulong));
    lmH = cmpmask + N;
    mpoly_get_cmpmask(cmpmask, N, bits, mctx);

    /* the degree estimates first, on A and B themselves (their contents
       cost more on large coefficients): a gcd 1 needs only the content
       gcd g, for which the coefficients of A stop at 1. Modulo a 20-bit
       prime (the estimates are not reused as images), whose univariate
       gcds cost less (12 to 16% fewer instructions on trivial gcds of
       20 to 8000-bit coefficients), unless the degrees reach
       MULTIMOD_EST_SMALL_DEGREE, where a point is unlucky too often */
    {
        ulong p0;
        nmod_t mod0;
        slong j, maxdeg = 0;
        slong * degA = flint_malloc(2 * mctx->nvars * sizeof(slong));
        slong * degB = degA + mctx->nvars;

        mpoly_degrees_si(degA, A->exps, A->length, A->bits, mctx);
        mpoly_degrees_si(degB, B->exps, B->length, B->bits, mctx);
        for (j = 0; j < mctx->nvars; j++)
            maxdeg = FLINT_MAX(maxdeg, FLINT_MAX(degA[j], degB[j]));

        p0 = (maxdeg < MULTIMOD_EST_SMALL_DEGREE) ? MULTIMOD_EST_SMALL_PRIME
                        : _multimod_prime(0, UWORD(1) << (FLINT_BITS - 2));
        nmod_init(&mod0, p0);
        if (fmpz_get_nmod(ZC(A) + 0, mod0) != 0 && fmpz_get_nmod(ZC(B) + 0, mod0) != 0)
        {
            slong nvars = mctx->nvars;
            gr_ctx_t c0;
            gr_mpoly_ctx_t ctx0;
            gr_mpoly_t A0, B0;
            gr_mpoly_gcd_limits_struct Lp;
            ulong * mx = flint_malloc(2 * nvars * sizeof(ulong));
            slong * bnd = flint_malloc(nvars * sizeof(slong));
            int one = 1;

            gr_ctx_init_nmod(c0, p0);
            GR_MUST_SUCCEED(gr_ctx_set_is_field(c0, T_TRUE));
            _gr_mpoly_ctx_init_same_monomials(ctx0, c0, ctx);
            gr_mpoly_init(A0, ctx0);
            gr_mpoly_init(B0, ctx0);
            _reduce_mod(A0, ctx0, A, mod0, ctx);
            _reduce_mod(B0, ctx0, B, mod0, ctx);
            for (j = 0; j < nvars; j++)
            {
                mx[j] = degA[j];
                mx[nvars + j] = degB[j];
            }
            Lp.Amax = mx;
            Lp.Bmax = mx + nvars;
            if (_gcd_degree_bounds(bnd, A0, B0, &Lp, ctx0))
            {
                tried_est = 1;
                est_ok = 1;
                for (j = 0; j < nvars; j++)
                {
                    one &= (bnd[j] == 0);
                    pre_ta &= (bnd[j] == degA[j]);
                    pre_tb &= (bnd[j] == degB[j]);
                }
                if (one)
                {
                    slong i;
                    _fmpz_vec_content(g, ZC(B), B->length);
                    for (i = 0; i < A->length && !fmpz_is_one(g); i++)
                        fmpz_gcd(g, g, ZC(A) + i);
                    status |= gr_mpoly_set_fmpz(Gt, g, ctx);
                    if (Abar != NULL)
                    {
                        status |= gr_mpoly_set(Qa, A, ctx);
                        _fmpz_vec_scalar_divexact_fmpz(ZC(Qa), ZC(Qa), Qa->length, g);
                    }
                    if (Bbar != NULL)
                    {
                        status |= gr_mpoly_set(Qb, B, ctx);
                        _fmpz_vec_scalar_divexact_fmpz(ZC(Qb), ZC(Qb), Qb->length, g);
                    }
                    coprime = 1;
                }
            }
            else
                pre_ta = pre_tb = 0;
            gr_mpoly_clear(A0, ctx0);
            gr_mpoly_clear(B0, ctx0);
            gr_mpoly_ctx_clear(ctx0);
            gr_ctx_clear(c0);
            flint_free(mx);
            flint_free(bnd);
        }
        else
            pre_ta = pre_tb = 0;

        flint_free(degA);

        if (coprime)
        {
            alias_A = alias_B = 1;
            if (status == GR_SUCCESS)
            {
                gr_mpoly_swap(G, Gt, ctx);
                if (Abar != NULL)
                    gr_mpoly_swap(Abar, Qa, ctx);
                if (Bbar != NULL)
                    gr_mpoly_swap(Bbar, Qb, ctx);
            }
            goto cleanup;
        }
    }

    /* the primitive parts (read-only aliases of A and B where those are
       primitive in the bits used), and gamma */
    _fmpz_vec_content(cA, ZC(A), A->length);
    _fmpz_vec_content(cB, ZC(B), B->length);
    fmpz_gcd(g, cA, cB);
    alias_A = fmpz_is_one(cA) && A->bits == bits;
    alias_B = fmpz_is_one(cB) && B->bits == bits;
    if (alias_A)
        *Ap = *A;
    else
    {
        gr_mpoly_init(Ap, ctx);
        status |= gr_mpoly_set(Ap, A, ctx);
        _fmpz_vec_scalar_divexact_fmpz(ZC(Ap), ZC(Ap), Ap->length, cA);
        status |= _repack_to(Ap, bits, ctx);
    }
    if (alias_B)
        *Bp = *B;
    else
    {
        gr_mpoly_init(Bp, ctx);
        status |= gr_mpoly_set(Bp, B, ctx);
        _fmpz_vec_scalar_divexact_fmpz(ZC(Bp), ZC(Bp), Bp->length, cB);
        status |= _repack_to(Bp, bits, ctx);
    }
    fmpz_gcd(gamma, ZC(Ap) + 0, ZC(Bp) + 0);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* the modulus must exceed 2 gamma max(|A|_inf, |B|_inf) */
    _fmpz_vec_height(bound, ZC(Ap), Ap->length);
    _fmpz_vec_height(t, ZC(Bp), Bp->length);
    if (fmpz_cmp(bound, t) < 0)
        fmpz_swap(bound, t);
    fmpz_mul(bound, bound, gamma);
    fmpz_mul_2exp(bound, bound, 1);

    /* one input dividing the other, by the estimates above */
    if (pre_ta && (tried_a = 1) && gr_mpoly_divides(Qb, Bp, Ap, ctx) == GR_SUCCESS)
    {
        status |= gr_mpoly_set(Gt, Ap, ctx);
        status |= gr_mpoly_one(Qa, ctx);
        done = (status == GR_SUCCESS);
    }
    else if (pre_tb && (tried_b = 1) && gr_mpoly_divides(Qa, Ap, Bp, ctx) == GR_SUCCESS)
    {
        status |= gr_mpoly_set(Gt, Bp, ctx);
        status |= gr_mpoly_one(Qb, ctx);
        done = (status == GR_SUCCESS);
    }

    gr_ctx_init_nmod(pcctx, 2);
    /* one context for all primes: the base ring is set in place */
    _gr_mpoly_ctx_init_same_monomials(pctx, pcctx, ctx);
    p = UWORD(1) << (FLINT_BITS - 2);
    flint_rand_init(state);
    _form_init(&F);
    dG = flint_malloc(3 * mctx->nvars * sizeof(slong));
    dA = dG + mctx->nvars;
    dB = dA + mctx->nvars;

    /* the primes for a modulus of the heights of the inputs (bound without
       the factor gamma), about those the cofactors need */
    batch.est = (fmpz_bits(bound) - fmpz_bits(gamma)) / (FLINT_BITS - 2) + 1;
    use_batch = _mm_batch_wanted(Ap, Bp);

    for (nprimes = 0; nprimes < MULTIMOD_MAX_PRIMES && !done && status == GR_SUCCESS; nprimes++)
    {
        ulong gp;
        int cmp;
        const ulong * ra = NULL, * rb = NULL;

        if (use_batch)
        {
            slong j;
            if (nprimes >= batch.first + batch.num)
                _mm_batch_fill(&batch, nprimes, Ap, Bp, gamma);
            j = nprimes - batch.first;
            p = batch.primes[j];
            nmod_init(&mod, p);
            ra = batch.ra + j * Ap->length;
            rb = batch.rb + j * Bp->length;
            gp = batch.rg[j];
            if (gp == 0 || ra[0] == 0 || rb[0] == 0)
                continue;
        }
        else
        {
            p = _multimod_prime(nprimes, p);
            nmod_init(&mod, p);

            gp = fmpz_get_nmod(gamma, mod);
            if (gp == 0 || fmpz_get_nmod(ZC(Ap) + 0, mod) == 0 ||
                           fmpz_get_nmod(ZC(Bp) + 0, mod) == 0)
                continue;
        }

        gr_ctx_clear(pcctx);
        gr_ctx_init_nmod(pcctx, p);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(pcctx, T_TRUE));
        _gr_mpoly_ctx_update_base(pctx);
        gr_mpoly_init(Am, pctx);
        gr_mpoly_init(Bm, pctx);
        gr_mpoly_init(Gm, pctx);
        gr_mpoly_init(Abm, pctx);
        gr_mpoly_init(Bbm, pctx);

        if (use_batch)
        {
            _reduce_mod_residues(Am, pctx, Ap, ra, ctx);
            _reduce_mod_residues(Bm, pctx, Bp, rb, ctx);
        }
        else
        {
            _reduce_mod(Am, pctx, Ap, mod, ctx);
            _reduce_mod(Bm, pctx, Bp, mod, ctx);
        }

        /* before the first image, the degree bounds by evaluation: a gcd 1
           or one input dividing the other at once */
        if (nimages == 0 && !tried_est)
        {
            slong j, nvars = mctx->nvars;
            gr_mpoly_gcd_limits_struct Lp;
            ulong * mx;
            slong * bnd;
            int one = 1, ta = 1, tb = 1;

            tried_est = 1;
            mx = flint_malloc(2 * nvars * sizeof(ulong));
            bnd = flint_malloc(nvars * sizeof(slong));
            mpoly_degrees_si(dA, Ap->exps, Ap->length, bits, mctx);
            mpoly_degrees_si(dB, Bp->exps, Bp->length, bits, mctx);
            for (j = 0; j < nvars; j++)
            {
                mx[j] = dA[j];
                mx[nvars + j] = dB[j];
            }
            Lp.Amax = mx;
            Lp.Bmax = mx + nvars;
            if (_gcd_degree_bounds(bnd, Am, Bm, &Lp, pctx))
            {
                est_ok = 1;
                for (j = 0; j < nvars; j++)
                {
                    one &= (bnd[j] == 0);
                    ta &= (bnd[j] == dA[j]);
                    tb &= (bnd[j] == dB[j]);
                }
                if (one)
                {
                    status |= gr_mpoly_one(Gt, ctx);
                    status |= gr_mpoly_set(Qa, Ap, ctx);
                    status |= gr_mpoly_set(Qb, Bp, ctx);
                    done = (status == GR_SUCCESS);
                }
                else if (ta && (tried_a = 1) && gr_mpoly_divides(Qb, Bp, Ap, ctx) == GR_SUCCESS)
                {
                    status |= gr_mpoly_set(Gt, Ap, ctx);
                    status |= gr_mpoly_one(Qa, ctx);
                    done = (status == GR_SUCCESS);
                }
                else if (tb && (tried_b = 1) && gr_mpoly_divides(Qa, Ap, Bp, ctx) == GR_SUCCESS)
                {
                    status |= gr_mpoly_set(Gt, Bp, ctx);
                    status |= gr_mpoly_one(Qb, ctx);
                    done = (status == GR_SUCCESS);
                }
            }
            flint_free(mx);
            flint_free(bnd);
            if (done)
                goto next;
        }

        /* the image from the support of the first one (Zippel), else in
           full */
        status = GR_UNABLE;
        if (have_form)
        {
            status = _skel_image(Gm, Am, Bm, &F, state, pctx);
            if (status != GR_SUCCESS && status != GR_UNABLE)
                goto next;
            /* only with the leading monomial of the exact reference (see
               the same test in _gr_mpoly_gcd_brown_mode) */
            if (status == GR_SUCCESS)
                status = _repack_to(Gm, bits, pctx);
            if (status == GR_SUCCESS && (!have_H ||
                    mpoly_monomial_cmp(Gm->exps, lmH, N, cmpmask) != 0))
                status = GR_UNABLE;
            /* the cofactors by exact division mod p, which also checks the
               image (else it is computed in full) */
            if (status == GR_SUCCESS &&
                (gr_mpoly_divides(Abm, Am, Gm, pctx) != GR_SUCCESS ||
                 gr_mpoly_divides(Bbm, Bm, Gm, pctx) != GR_SUCCESS))
                status = GR_UNABLE;
        }
        if (status == GR_UNABLE)
        {
            /* the estimates have ruled out a gcd 1, A | B and B | A */
            int skip = (nimages == 0 && est_ok);
            if (algo != MPOLY_GCD_USE_ALL)
                status = _gr_mpoly_gcd_cofactors_reduce(Gm, Abm,
                                        Bbm, Am, Bm, pctx,
                                        _gcd_core_forced, &algo);
            else
                status = _gr_mpoly_gcd_cofactors_reduce(Gm, Abm,
                                        Bbm, Am, Bm, pctx,
                                        _gcd_core_generic, skip ? &skip : NULL);
        }
        if (status == GR_SUCCESS)
            status = _repack_to(Gm, bits, pctx);
        if (status == GR_SUCCESS)
        {
            status |= _repack_to(Abm, bits, pctx);
            status |= _repack_to(Bbm, bits, pctx);
        }
        if (status != GR_SUCCESS)
        {
            /* an unlucky prime for the modular algorithm: try another */
            status = GR_SUCCESS;
            goto next;
        }

        /* the leading monomial decides between the images */
        if (have_H)
        {
            cmp = mpoly_monomial_cmp(Gm->exps, lmH, N, cmpmask);
            if (cmp > 0)
                goto next;              /* an unlucky prime */
            if (cmp < 0)
                have_H = 0;             /* the earlier ones were */
        }

        /* the first image: a gcd 1, or a divisor, at once; the support
           for the later images */
        if (nimages == 0)
        {
            slong j, nvars = mctx->nvars;
            int a_divides = 1, b_divides = 1;

            if (Gm->length == 1 && mpoly_monomial_is_zero(Gm->exps, N))
            {
                status |= gr_mpoly_one(Gt, ctx);
                status |= gr_mpoly_set(Qa, Ap, ctx);
                status |= gr_mpoly_set(Qb, Bp, ctx);
                done = (status == GR_SUCCESS);
                goto next;
            }

            mpoly_degrees_si(dG, Gm->exps, Gm->length, bits, mctx);
            mpoly_degrees_si(dA, Ap->exps, Ap->length, bits, mctx);
            mpoly_degrees_si(dB, Bp->exps, Bp->length, bits, mctx);
            for (j = 0; j < nvars; j++)
            {
                a_divides &= (dG[j] == dA[j]);
                b_divides &= (dG[j] == dB[j]);
            }
            if (a_divides && !tried_a && gr_mpoly_divides(Qb, Bp, Ap, ctx) == GR_SUCCESS)
            {
                status |= gr_mpoly_set(Gt, Ap, ctx);
                status |= gr_mpoly_one(Qa, ctx);
                done = (status == GR_SUCCESS);
                goto next;
            }
            if (b_divides && !tried_b && gr_mpoly_divides(Qa, Ap, Bp, ctx) == GR_SUCCESS)
            {
                status |= gr_mpoly_set(Gt, Bp, ctx);
                status |= gr_mpoly_one(Qb, ctx);
                done = (status == GR_SUCCESS);
                goto next;
            }

            if (_zip_choose(&x0, Gm, Am, Bm, -1, zip, pctx))
            {
                _form_set(&F, Gm, x0, pctx);
                have_form = 1;
            }
        }
        nimages++;

        /* the image of gamma G / lc(G): Gm monic times gamma */
        _nmod_vec_scalar_mul_nmod(Gm->coeffs, Gm->coeffs, Gm->length, gp, mod);

        if (!have_H)
        {
            _lift_image(H, Gm, p, N, ctx);
            _lift_image(HA, Abm, p, N, ctx);
            _lift_image(HB, Bbm, p, N, ctx);
            fmpz_set_ui(m, p);
            mpoly_monomial_set(lmH, Gm->exps, N);
            have_H = 1;
        }
        else
        {
            fmpz_set(t, m);
            _crt_merge(HA, t, Abm, p, T, cmpmask, N, ctx);
            fmpz_set(t, m);
            _crt_merge(HB, t, Bbm, p, T, cmpmask, N, ctx);
            _crt_merge(H, m, Gm, p, T, cmpmask, N, ctx);
        }

        /* with the cofactors: done, without a division, once the modulus
           exceeds the bound and the heights rule out a wrapped product
           (as the typed fmpz_mpolyl_gcd_brown does) */
        if (fmpz_cmp(m, bound) > 0 && _height_ok(H, HA, m) &&
                                             _height_ok(H, HB, m))
        {
            /* H HA = gamma Ap; with c = cont(H), Gt = H / c and
               Qa = c HA / gamma */
            status |= gr_mpoly_set(Gt, H, ctx);
            _fmpz_vec_content(t, ZC(Gt), Gt->length);
            _fmpz_vec_scalar_divexact_fmpz(ZC(Gt), ZC(Gt), Gt->length, t);
            status |= gr_mpoly_set(Qa, HA, ctx);
            status |= gr_mpoly_set(Qb, HB, ctx);
            _fmpz_vec_scalar_mul_fmpz(ZC(Qa), ZC(Qa), Qa->length, t);
            _fmpz_vec_scalar_mul_fmpz(ZC(Qb), ZC(Qb), Qb->length, t);
            _fmpz_vec_scalar_divexact_fmpz(ZC(Qa), ZC(Qa), Qa->length, gamma);
            _fmpz_vec_scalar_divexact_fmpz(ZC(Qb), ZC(Qb), Qb->length, gamma);
            done = (status == GR_SUCCESS);
            goto next;
        }

        /* once H is well below the modulus: its primitive part, if it
           divides both; with the cofactors only where these divisions, by
           an H of few terms and words, cost less than the primes the
           heights still need */
        if ((slong) fmpz_bits(m) >= next_try_bits && _multimod_early(H, m) &&
                _multimod_divide_first(H, m, bound))
        {
            next_try_bits = fmpz_bits(m) + MULTIMOD_EARLY_MARGIN;
            status |= gr_mpoly_set(Gt, H, ctx);
            _fmpz_vec_content(t, ZC(Gt), Gt->length);
            if (fmpz_sgn(ZC(Gt) + 0) < 0)
                fmpz_neg(t, t);
            _fmpz_vec_scalar_divexact_fmpz(ZC(Gt), ZC(Gt), Gt->length, t);
            if (status == GR_SUCCESS &&
                gr_mpoly_divides(Qa, Ap, Gt, ctx) == GR_SUCCESS &&
                gr_mpoly_divides(Qb, Bp, Gt, ctx) == GR_SUCCESS)
                done = 1;
        }

    next:
        gr_mpoly_clear(Am, pctx);
        gr_mpoly_clear(Bm, pctx);
        gr_mpoly_clear(Gm, pctx);
        gr_mpoly_clear(Abm, pctx);
        gr_mpoly_clear(Bbm, pctx);
    }
    gr_mpoly_ctx_clear(pctx);
    gr_ctx_clear(pcctx);
    flint_rand_clear(state);
    _form_clear(&F);
    flint_free(dG);

    if (status == GR_SUCCESS && !done)
        status = GR_UNABLE;

    if (status == GR_SUCCESS && fmpz_sgn(ZC(Gt) + 0) < 0)
    {
        status |= gr_mpoly_neg(Gt, Gt, ctx);
        status |= gr_mpoly_neg(Qa, Qa, ctx);
        status |= gr_mpoly_neg(Qb, Qb, ctx);
    }

    if (status == GR_SUCCESS)
    {
        /* G = g Gt, Abar = (cA / g) Qa, Bbar = (cB / g) Qb */
        if (Abar != NULL)
        {
            fmpz_divexact(t, cA, g);
            _fmpz_vec_scalar_mul_fmpz(ZC(Qa), ZC(Qa), Qa->length, t);
            gr_mpoly_swap(Abar, Qa, ctx);
        }
        if (Bbar != NULL)
        {
            fmpz_divexact(t, cB, g);
            _fmpz_vec_scalar_mul_fmpz(ZC(Qb), ZC(Qb), Qb->length, t);
            gr_mpoly_swap(Bbar, Qb, ctx);
        }
        _fmpz_vec_scalar_mul_fmpz(ZC(Gt), ZC(Gt), Gt->length, g);
        gr_mpoly_swap(G, Gt, ctx);
    }

cleanup:
    _mm_batch_clear(&batch);
    flint_free(cmpmask);
    fmpz_clear(cA); fmpz_clear(cB); fmpz_clear(g); fmpz_clear(gamma);
    fmpz_clear(m); fmpz_clear(t);
    if (!alias_A)
        gr_mpoly_clear(Ap, ctx);
    if (!alias_B)
        gr_mpoly_clear(Bp, ctx);
    gr_mpoly_clear(H, ctx);
    gr_mpoly_clear(T, ctx); gr_mpoly_clear(Gt, ctx); gr_mpoly_clear(Qa, ctx);
    gr_mpoly_clear(Qb, ctx);
    gr_mpoly_clear(HA, ctx); gr_mpoly_clear(HB, ctx);
    fmpz_clear(bound);

    return status;
}

/*
    The Berlekamp-Massey GCD over Z (_gr_mpoly_gcd_bma) for inputs in at
    least BMA_MIN_VARS variables that are sparse in their degree boxes
    (fill times the number of variables below 1, as the typed fmpz_mpoly
    decides): from 5 variables it took 0.07-0.8x the time of the
    multimodular Brown on sparse shapes, and its setup costs more than the
    whole GCD in fewer variables.
*/
#define BMA_MIN_VARS 5

static int
_bma_suits(const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx), present = 0;
    double boxA = 1, boxB = 1;

    if (A->bits > FLINT_BITS || B->bits > FLINT_BITS)
        return 0;

    for (j = 0; j < nvars; j++)
    {
        if (L->Amax[j] == 0 && L->Bmax[j] == 0)
            continue;
        present++;
        boxA *= (double) L->Amax[j] + 1;
        boxB *= (double) L->Bmax[j] + 1;
    }

    return present >= BMA_MIN_VARS &&
        present * (A->length / boxA + B->length / boxB) < 1;
}

/* _gr_mpoly_gcd_bma, whose outputs may not alias its inputs */
static int
_gcd_bma_noalias(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t T, TA, TB;
    int status;

    gr_mpoly_init(T, ctx);
    gr_mpoly_init(TA, ctx);
    gr_mpoly_init(TB, ctx);
    status = _gr_mpoly_gcd_bma(T, Abar == NULL ? NULL : TA,
                                  Bbar == NULL ? NULL : TB, A, B, ctx);
    if (status == GR_SUCCESS)
    {
        gr_mpoly_swap(G, T, ctx);
        if (Abar != NULL)
            gr_mpoly_swap(Abar, TA, ctx);
        if (Bbar != NULL)
            gr_mpoly_swap(Bbar, TB, ctx);
    }
    gr_mpoly_clear(T, ctx);
    gr_mpoly_clear(TA, ctx);
    gr_mpoly_clear(TB, ctx);
    return status;
}

/*
    The GCD by separating terms (_gr_mpoly_gcd_separate) over finite
    fields of at least 2^16 elements, for inputs in at least SEP_MIN_VARS
    variables of at least SEP_MIN_TERMS terms each, when the univariate
    image of a cofactor has SEP_RATIO times fewer terms than that of the
    GCD (terms of the GCD collide in that image, so this means some five
    times fewer terms): it then interpolates the cofactor, and took
    0.1-0.7x the time of the other methods on such shapes (5 to 24
    variables), while it is slower, up to 3x, when the cofactors are as
    large as the GCD. The test costs 2-7% of the GCD where it fails.
*/
#define SEP_MIN_VARS 5
#define SEP_MIN_TERMS 1000
#define SEP_RATIO 3.0

static int
_separate_suits(const gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t q,
        const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx)
{
    slong j, present = 0;

    if (A->bits > FLINT_BITS || B->bits > FLINT_BITS ||
        A->length < SEP_MIN_TERMS || B->length < SEP_MIN_TERMS ||
        fmpz_cmp_ui(q, 65536) < 0)
        return 0;

    for (j = 0; j < GR_MPOLY_NVARS(ctx); j++)
        present += (L->Amax[j] != 0 || L->Bmax[j] != 0);

    return present >= SEP_MIN_VARS;
}

/* _gr_mpoly_gcd_separate_ratio with SEP_RATIO, whose outputs may not
   alias its inputs */
static int
_gcd_separate_noalias(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t T, TA, TB;
    int status;

    gr_mpoly_init(T, ctx);
    gr_mpoly_init(TA, ctx);
    gr_mpoly_init(TB, ctx);
    status = _gr_mpoly_gcd_separate_ratio(T, Abar == NULL ? NULL : TA,
                          Bbar == NULL ? NULL : TB, A, B, SEP_RATIO, ctx);
    if (status == GR_SUCCESS)
    {
        gr_mpoly_swap(G, T, ctx);
        if (Abar != NULL)
            gr_mpoly_swap(Abar, TA, ctx);
        if (Bbar != NULL)
            gr_mpoly_swap(Bbar, TB, ctx);
    }
    gr_mpoly_clear(T, ctx);
    gr_mpoly_clear(TA, ctx);
    gr_mpoly_clear(TB, ctx);
    return status;
}

/* over Q: a = A d with d the lcm of the denominators, in Zctx (the same
   monomials over Z) */
static void
_fmpq_clear_denominators(gr_mpoly_t a, fmpz_t d, gr_mpoly_ctx_t Zctx,
                            const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    slong i, N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    const fmpq * c = (const fmpq *) A->coeffs;
    fmpz * ac;
    fmpz_t t;

    fmpz_init(t);
    fmpz_one(d);
    for (i = 0; i < A->length; i++)
        fmpz_lcm(d, d, fmpq_denref(c + i));

    gr_mpoly_fit_length_reset_bits(a, A->length, A->bits, Zctx);
    ac = (fmpz *) a->coeffs;
    for (i = 0; i < A->length; i++)
    {
        fmpz_divexact(t, d, fmpq_denref(c + i));
        fmpz_mul(ac + i, fmpq_numref(c + i), t);
    }
    mpoly_copy_monomials(a->exps, A->exps, A->length, N);
    _gr_mpoly_set_length(a, A->length, Zctx);
    fmpz_clear(t);
}

/* G = g num / den over Q, from g over Z (Zctx) */
static void
_fmpq_from_fmpz_scaled(gr_mpoly_t G, gr_mpoly_ctx_t ctx, const gr_mpoly_t g,
            gr_mpoly_ctx_t Zctx, const fmpz_t num, const fmpz_t den)
{
    slong i, N = mpoly_words_per_exp(g->bits, GR_MPOLY_MCTX(ctx));
    const fmpz * gc = (const fmpz *) g->coeffs;
    fmpq * c;
    fmpz_t t;

    fmpz_init(t);
    gr_mpoly_fit_length_reset_bits(G, g->length, g->bits, ctx);
    c = (fmpq *) G->coeffs;
    for (i = 0; i < g->length; i++)
    {
        fmpz_mul(t, gc + i, num);
        fmpq_set_fmpz_frac(c + i, t, den);
    }
    mpoly_copy_monomials(G->exps, g->exps, g->length, N);
    _gr_mpoly_set_length(G, g->length, ctx);
    fmpz_clear(t);
    (void) Zctx;
}

/*
    Over Q, as the typed fmpq_mpoly: the gcd g of A dA and B dB over Z
    (dA, dB the lcm of the denominators), then G = g / lc(g) (monic, the
    canonical form over a field), Abar = (A dA / g) lc(g) / dA and the same
    for Bbar.
*/
static int
_gcd_fmpq_via_fmpz(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, unsigned int algo,
            gr_mpoly_ctx_t ctx)
{
    gr_ctx_t zc;
    gr_mpoly_ctx_t Zctx;
    gr_mpoly_t a, b, g, ab, bb;
    fmpz_t dA, dB, one;
    int status;

    gr_ctx_init_fmpz(zc);
    _gr_mpoly_ctx_init_same_monomials(Zctx, zc, ctx);
    gr_mpoly_init(a, Zctx);
    gr_mpoly_init(b, Zctx);
    gr_mpoly_init(g, Zctx);
    gr_mpoly_init(ab, Zctx);
    gr_mpoly_init(bb, Zctx);
    fmpz_init(dA);
    fmpz_init(dB);
    fmpz_init(one);
    fmpz_one(one);

    _fmpq_clear_denominators(a, dA, Zctx, A, ctx);
    _fmpq_clear_denominators(b, dB, Zctx, B, ctx);

    status = _gr_mpoly_gcd_cofactors_algo(g, (Abar != NULL) ? ab : NULL,
                                (Bbar != NULL) ? bb : NULL, a, b, algo, Zctx);

    if (status == GR_SUCCESS)
    {
        fmpz_t lc;
        fmpz_init(lc);
        fmpz_set(lc, (const fmpz *) g->coeffs + 0);
        if (Abar != NULL)
            _fmpq_from_fmpz_scaled(Abar, ctx, ab, Zctx, lc, dA);
        if (Bbar != NULL)
            _fmpq_from_fmpz_scaled(Bbar, ctx, bb, Zctx, lc, dB);
        _fmpq_from_fmpz_scaled(G, ctx, g, Zctx, one, lc);
        fmpz_clear(lc);
    }

    gr_mpoly_clear(a, Zctx);
    gr_mpoly_clear(b, Zctx);
    gr_mpoly_clear(g, Zctx);
    gr_mpoly_clear(ab, Zctx);
    gr_mpoly_clear(bb, Zctx);
    gr_mpoly_ctx_clear(Zctx);
    gr_ctx_clear(zc);
    fmpz_clear(dA);
    fmpz_clear(dB);
    fmpz_clear(one);

    return status;
}

/*
    Zippel's algorithm with bivariate images (as the Zippel2 of the typed
    modules, after Monagan and Hu), over a field with enough elements.

    The variables x_0, ..., x_{n-1} of A and B (all in both, in the order
    of var[]) are taken with x_0, x_1 as main variables: with gamma the gcd
    of the leading coefficients of A and B in K[x_2, ...][x_0, x_1], the
    images G(x_0, x_1) = gamma(a) gcd(A(a), B(a)) at points a for the other
    variables are bivariate gcds. First x_2 is interpolated densely from
    such images, the others at x_3, ... fixed at random alpha_i; then for
    m = 3, ..., n - 1, x_m densely, each image (at x_m = c) by sparse
    interpolation in x_2, ..., x_{m-1}: with the support of the result of
    the previous level, bivariate images at x_i = beta_i^k (k = 1, 2, ...)
    give, for each monomial x_0^e0 x_1^e1, transposed Vandermonde systems
    for the coefficients. The cofactors are interpolated alongside, and a
    level ends when one of the three is stable and the divisions it allows
    (of gamma A and gamma B at the points of the later variables) succeed.

    The result is proved: it divides A and B (by the final divisions), is
    primitive in x_0, x_1, and has the smallest leading monomial in x_0, x_1
    of the exact image gcds, which is at least that of gcd(A, B) since
    gamma does not vanish at the points; so it is the gcd.

    GR_UNABLE when the field has too few points (or the tries run out).
*/

#define Z2_MAIN_TRIES 4
#define Z2_BETA_TRIES 4

typedef struct
{
    slong n;                /* the variables, main ones first */
    slong * var;
    slong * off;            /* the offsets and shifts of var[i] in bits */
    slong * sh;
    ulong mask;
    slong N;
    flint_bitcnt_t bits;
}
_z2_vars_struct;

#define Z2_HALF (FLINT_BITS / 2)
#define Z2_KEY(e0, e1) (((e0) << Z2_HALF) | (e1))

static ulong
_z2_exp(const gr_mpoly_t A, slong t, slong i, const _z2_vars_struct * Z)
{
    return (A->exps[Z->N * t + Z->off[i]] >> Z->sh[i]) & Z->mask;
}

static ulong
_z2_key(const gr_mpoly_t A, slong t, const _z2_vars_struct * Z)
{
    return Z2_KEY(_z2_exp(A, t, 0, Z), _z2_exp(A, t, 1, Z));
}

/* the largest (x_0, x_1) exponent, lexicographically */
static ulong
_z2_bideg(const gr_mpoly_t A, const _z2_vars_struct * Z)
{
    slong t;
    ulong k, m = 0;
    for (t = 0; t < A->length; t++)
    {
        k = _z2_key(A, t, Z);
        m = FLINT_MAX(m, k);
    }
    return m;
}

/* R = A(x_var[i] = a), R != A, with the scratch V */
static int
_z2_eval(gr_mpoly_t R, const gr_mpoly_t A, slong i, gr_srcptr a,
            _vpoly_struct * V, const _z2_vars_struct * Z, gr_mpoly_ctx_t ctx)
{
    int status;
    if (A->length == 0)
    {
        gr_mpoly_fit_length_reset_bits(R, 0, A->bits, ctx);
        R->length = 0;
        return GR_SUCCESS;
    }
    _vpoly_reinit(V, A->bits, ctx);
    status = _vpoly_set_mpoly(V, A, Z->var[i], ctx);
    status |= _vpoly_eval(R, V, a, ctx);
    return status;
}

/* the terms of A sorted by their (x_0, x_1) exponent (stably): perm[],
   with the groups of equal ones */
typedef struct
{
    ulong key;
    slong t;
}
_z2_kt_struct;

static int
_z2_kt_cmp(const void * a, const void * b)
{
    const _z2_kt_struct * x = a, * y = b;
    if (x->key != y->key)
        return (x->key > y->key) ? -1 : 1;
    return (x->t < y->t) ? -1 : (x->t > y->t);
}

/* the number of groups; perm the terms by group (decreasing key), gstart
   (ngroups + 1 entries) and gkey filled (allocated by the caller to
   A->length + 1 entries) */
static slong
_z2_groups(slong * perm, slong * gstart, ulong * gkey, const gr_mpoly_t A,
                                                    const _z2_vars_struct * Z)
{
    slong t, ng = 0;
    _z2_kt_struct * kt = flint_malloc(FLINT_MAX(A->length, 1) * sizeof(_z2_kt_struct));

    for (t = 0; t < A->length; t++)
    {
        kt[t].key = _z2_key(A, t, Z);
        kt[t].t = t;
    }
    qsort(kt, A->length, sizeof(_z2_kt_struct), _z2_kt_cmp);
    for (t = 0; t < A->length; t++)
    {
        perm[t] = kt[t].t;
        if (t == 0 || kt[t].key != kt[t - 1].key)
        {
            gstart[ng] = t;
            gkey[ng] = kt[t].key;
            ng++;
        }
    }
    gstart[ng] = A->length;
    flint_free(kt);
    return ng;
}

/* the group of key in gkey (decreasing), or -1 */
static slong
_z2_find(const ulong * gkey, slong ng, ulong key)
{
    slong lo = 0, hi = ng - 1;
    while (lo <= hi)
    {
        slong mid = (lo + hi) / 2;
        if (gkey[mid] == key)
            return mid;
        if (gkey[mid] > key)
            lo = mid + 1;
        else
            hi = mid - 1;
    }
    return -1;
}

/* C = the coefficient of x_0^e0 x_1^e1 (the terms perm[s..e-1] of A) as
   a polynomial in the other variables */
static void
_z2_group_coeff(gr_mpoly_t C, const gr_mpoly_t A, const slong * perm,
            slong s, slong e, ulong key, const _z2_vars_struct * Z,
            gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong j, N = Z->N, sz = cctx->sizeof_elem;
    ulong * g0, * g1;
    ulong e0 = key >> Z2_HALF, e1 = key & ((UWORD(1) << Z2_HALF) - 1);
    TMP_INIT;

    TMP_START;
    g0 = TMP_ALLOC(2 * N * sizeof(ulong));
    g1 = g0 + N;
    mpoly_gen_monomial_sp(g0, Z->var[0], Z->bits, mctx);
    mpoly_gen_monomial_sp(g1, Z->var[1], Z->bits, mctx);

    gr_mpoly_fit_length_reset_bits(C, e - s, Z->bits, ctx);
    /* the terms of one group stay in order without x_0^e0 x_1^e1 */
    for (j = s; j < e; j++)
    {
        slong t = perm[j];
        mpoly_monomial_msub(C->exps + N * (j - s), A->exps + N * t, e0, g0, N);
        mpoly_monomial_msub(C->exps + N * (j - s), C->exps + N * (j - s), e1, g1, N);
        GR_MUST_SUCCEED(gr_set(GR_ENTRY(C->coeffs, j - s, sz), GR_ENTRY(A->coeffs, t, sz), cctx));
    }
    C->length = e - s;
    TMP_END;
}

/* c = the content of A in K[others][x_0, x_1], monic: a monomial when one
   coefficient is a monomial, else the gcd of the coefficients */
static int
_z2_content(gr_mpoly_t c, const gr_mpoly_t A, const _z2_vars_struct * Z,
                                                        gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong nvars = mctx->nvars, i, k, t, ng, smallest;
    slong * perm, * gstart;
    ulong * gkey;
    gr_mpoly_t C, D;
    int status = GR_SUCCESS, mono = 0;

    perm = flint_malloc((2 * A->length + 2) * sizeof(slong));
    gstart = perm + A->length;
    gkey = flint_malloc((A->length + 1) * sizeof(ulong));
    ng = _z2_groups(perm, gstart, gkey, A, Z);

    smallest = 0;
    for (k = 0; k < ng; k++)
    {
        if (gstart[k + 1] - gstart[k] < gstart[smallest + 1] - gstart[smallest])
            smallest = k;
        if (gstart[k + 1] - gstart[k] == 1)
            mono = 1;
    }

    if (mono)
    {
        /* the monomial of the smallest exponents of the other variables */
        ulong * emin = flint_malloc(2 * nvars * sizeof(ulong));
        ulong * e = emin + nvars;
        for (i = 0; i < nvars; i++)
            emin[i] = UWORD_MAX;
        for (t = 0; t < A->length; t++)
        {
            mpoly_get_monomial_ui(e, A->exps + Z->N * t, A->bits, mctx);
            for (i = 0; i < nvars; i++)
                emin[i] = FLINT_MIN(emin[i], e[i]);
        }
        emin[Z->var[0]] = emin[Z->var[1]] = 0;
        {
            gr_ptr one;
            GR_TMP_INIT(one, GR_MPOLY_CCTX(ctx));
            status |= gr_one(one, GR_MPOLY_CCTX(ctx));
            status |= gr_mpoly_zero(c, ctx);
            status |= gr_mpoly_set_coeff_scalar_ui(c, one, emin, ctx);
            GR_TMP_CLEAR(one, GR_MPOLY_CCTX(ctx));
        }
        flint_free(emin);
    }
    else
    {
        gr_mpoly_init(C, ctx);
        gr_mpoly_init(D, ctx);
        _z2_group_coeff(c, A, perm, gstart[smallest], gstart[smallest + 1],
                                                    gkey[smallest], Z, ctx);
        for (k = 0; k < ng && status == GR_SUCCESS; k++)
        {
            if (k == smallest)
                continue;
            /* (a constant is the content; a monomial still divides by the
               others) */
            if (c->length == 1 && mpoly_monomial_is_zero(c->exps,
                            mpoly_words_per_exp(c->bits, mctx)))
                break;
            _z2_group_coeff(C, A, perm, gstart[k], gstart[k + 1], gkey[k], Z, ctx);
            status |= gr_mpoly_gcd_cofactors_generic(D, NULL, NULL, c, C, ctx);
            gr_mpoly_swap(c, D, ctx);
        }
        if (status == GR_SUCCESS && c->length > 0)
        {
            gr_ptr inv;
            GR_TMP_INIT(inv, GR_MPOLY_CCTX(ctx));
            status |= gr_inv(inv, c->coeffs, GR_MPOLY_CCTX(ctx));
            status |= gr_mpoly_mul_scalar(c, c, inv, ctx);
            GR_TMP_CLEAR(inv, GR_MPOLY_CCTX(ctx));
        }
        gr_mpoly_clear(C, ctx);
        gr_mpoly_clear(D, ctx);
    }

    flint_free(perm);
    flint_free(gkey);
    return status;
}

/* lc = the leading coefficient of A in K[others][x_0, x_1] */
static void
_z2_lead(gr_mpoly_t lc, const gr_mpoly_t A, const _z2_vars_struct * Z, gr_mpoly_ctx_t ctx)
{
    slong t, len = 0;
    ulong top = _z2_bideg(A, Z);
    slong * perm = flint_malloc((A->length + 1) * sizeof(slong));

    for (t = 0; t < A->length; t++)
        if (_z2_key(A, t, Z) == top)
            perm[len++] = t;
    _z2_group_coeff(lc, A, perm, 0, len, top, Z, ctx);
    flint_free(perm);
}

/*
    The evaluations of A (in x_0, ..., x_{m-1}) at x_i = beta_i^k for
    2 <= i < m: the monomial values h (cur = h^k), and the distinct
    (x_0, x_1) monomials of the images, in the monomial order.
*/
typedef struct
{
    slong len;
    gr_ptr inc;             /* the monomial values, by term */
    gr_ptr cur;
    slong * idx;            /* term -> its (x_0, x_1) monomial */
    slong nu;
    ulong * uexps;          /* the monomials, N words each, in order */
    gr_ptr acc;
}
_z2_evals_struct;

static int
_z2_monomial_value(gr_ptr h, const gr_mpoly_t A, slong t, slong m,
            gr_srcptr betas, const _z2_vars_struct * Z, gr_ptr tmp, gr_ctx_t cctx)
{
    slong i, sz = cctx->sizeof_elem;
    int status = gr_one(h, cctx);
    for (i = 2; i < m; i++)
    {
        ulong e = _z2_exp(A, t, i, Z);
        if (e == 0)
            continue;
        status |= gr_pow_ui(tmp, GR_ENTRY(betas, i, sz), e, cctx);
        status |= gr_mul(h, h, tmp, cctx);
    }
    return status;
}

static int
_z2_evals_init(_z2_evals_struct * E, const gr_mpoly_t A, slong m, gr_srcptr betas,
                    int bivar, const _z2_vars_struct * Z, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong t, u, N = Z->N, sz = cctx->sizeof_elem, nvars = mctx->nvars;
    gr_ptr tmp;
    int status = GR_SUCCESS;

    E->len = A->length;
    E->inc = flint_malloc(FLINT_MAX(A->length, 1) * sz);
    E->cur = flint_malloc(FLINT_MAX(A->length, 1) * sz);
    _gr_vec_init(E->inc, A->length, cctx);
    _gr_vec_init(E->cur, A->length, cctx);
    E->idx = NULL;
    E->uexps = NULL;
    E->acc = NULL;
    E->nu = 0;

    GR_TMP_INIT(tmp, cctx);
    for (t = 0; t < A->length; t++)
        status |= _z2_monomial_value(GR_ENTRY(E->inc, t, sz), A, t, m, betas, Z, tmp, cctx);
    GR_TMP_CLEAR(tmp, cctx);
    status |= _gr_vec_set(E->cur, E->inc, A->length, cctx);

    if (bivar)
    {
        /* the distinct (x_0, x_1) monomials: by key, then in the monomial
           order of the context */
        slong * perm = flint_malloc((2 * A->length + 2) * sizeof(slong));
        slong * gstart = perm + A->length;
        ulong * gkey = flint_malloc((A->length + 1) * sizeof(ulong));
        ulong * e = flint_calloc(nvars, sizeof(ulong));
        slong ng = _z2_groups(perm, gstart, gkey, A, Z);
        ulong * cmpmask = flint_malloc(N * sizeof(ulong));
        slong * ord = flint_malloc(FLINT_MAX(ng, 1) * sizeof(slong));
        ulong * kexps = flint_malloc(N * FLINT_MAX(ng, 1) * sizeof(ulong));
        slong * rank = flint_malloc(FLINT_MAX(ng, 1) * sizeof(slong));

        mpoly_get_cmpmask(cmpmask, N, Z->bits, mctx);
        for (u = 0; u < ng; u++)
        {
            e[Z->var[0]] = gkey[u] >> Z2_HALF;
            e[Z->var[1]] = gkey[u] & ((UWORD(1) << Z2_HALF) - 1);
            mpoly_set_monomial_ui(kexps + N * u, e, Z->bits, mctx);
            ord[u] = u;
        }
        /* insertion sort of the few monomials, decreasing */
        for (u = 1; u < ng; u++)
        {
            slong j = u, x = ord[u];
            while (j > 0 && mpoly_monomial_cmp(kexps + N * ord[j - 1],
                                    kexps + N * x, N, cmpmask) < 0)
            {
                ord[j] = ord[j - 1];
                j--;
            }
            ord[j] = x;
        }
        for (u = 0; u < ng; u++)
            rank[ord[u]] = u;

        E->nu = ng;
        E->uexps = flint_malloc(N * FLINT_MAX(ng, 1) * sizeof(ulong));
        for (u = 0; u < ng; u++)
            mpoly_monomial_set(E->uexps + N * u, kexps + N * ord[u], N);
        E->idx = flint_malloc(FLINT_MAX(A->length, 1) * sizeof(slong));
        for (u = 0; u < ng; u++)
            for (t = gstart[u]; t < gstart[u + 1]; t++)
                E->idx[perm[t]] = rank[u];
        E->acc = flint_malloc(FLINT_MAX(ng, 1) * sz);
        _gr_vec_init(E->acc, ng, cctx);

        flint_free(perm);
        flint_free(gkey);
        flint_free(e);
        flint_free(cmpmask);
        flint_free(ord);
        flint_free(kexps);
        flint_free(rank);
    }

    return status;
}

static void
_z2_evals_clear(_z2_evals_struct * E, gr_ctx_t cctx)
{
    _gr_vec_clear(E->inc, E->len, cctx);
    _gr_vec_clear(E->cur, E->len, cctx);
    flint_free(E->inc);
    flint_free(E->cur);
    if (E->acc != NULL)
    {
        _gr_vec_clear(E->acc, E->nu, cctx);
        flint_free(E->acc);
    }
    flint_free(E->idx);
    flint_free(E->uexps);
}

/* R = the next bivariate image of A (at the current powers), then the
   powers one step on */
static int
_z2_evals_step(gr_mpoly_t R, _z2_evals_struct * E, const gr_mpoly_t A,
                        const _z2_vars_struct * Z, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong t, u, k, N = Z->N, sz = cctx->sizeof_elem;
    gr_ptr tmp;
    int status;

    status = _gr_vec_zero(E->acc, E->nu, cctx);
    GR_TMP_INIT(tmp, cctx);
    for (t = 0; t < E->len; t++)
    {
        status |= gr_mul(tmp, GR_ENTRY(A->coeffs, t, sz), GR_ENTRY(E->cur, t, sz), cctx);
        status |= gr_add(GR_ENTRY(E->acc, E->idx[t], sz), GR_ENTRY(E->acc, E->idx[t], sz), tmp, cctx);
    }
    GR_TMP_CLEAR(tmp, cctx);
    status |= _gr_vec_mul(E->cur, E->cur, E->inc, E->len, cctx);

    gr_mpoly_fit_length_reset_bits(R, E->nu, Z->bits, ctx);
    k = 0;
    for (u = 0; u < E->nu; u++)
    {
        if (gr_is_zero(GR_ENTRY(E->acc, u, sz), cctx) == T_TRUE)
            continue;
        gr_swap(GR_ENTRY(R->coeffs, k, sz), GR_ENTRY(E->acc, u, sz), cctx);
        mpoly_monomial_set(R->exps + N * k, E->uexps + N * u, N);
        k++;
    }
    R->length = k;
    return status;
}

/* v = the next value of gamma (no x_0, x_1), then the powers on */
static int
_z2_evals_value(gr_ptr v, _z2_evals_struct * E, const gr_mpoly_t A, gr_ctx_t cctx)
{
    int status = _gr_vec_dot(v, NULL, 0, A->coeffs, E->cur, E->len, cctx);
    status |= _gr_vec_mul(E->cur, E->cur, E->inc, E->len, cctx);
    return status;
}

/*
    The support of X (in x_0, ..., x_{m-1}) for sparse interpolation: its
    terms by (x_0, x_1) monomial, the values h of their monomials in x_2,
    ..., x_{m-1} at beta, and the images Z (req per group).
*/
typedef struct
{
    slong len;
    slong ng;
    slong * perm;
    slong * gstart;
    ulong * gkey;
    gr_ptr h;               /* by perm */
    gr_ptr Zv;              /* ng x req */
    slong req;
    gr_ptr sol;             /* by perm */
}
_z2_skel_struct;

static int
_z2_skel_init(_z2_skel_struct * S, const gr_mpoly_t X, slong m, gr_srcptr betas,
                        const _z2_vars_struct * Z, gr_ctx_t cctx)
{
    slong j, sz = cctx->sizeof_elem, maxg = 0;
    gr_ptr tmp;
    int status = GR_SUCCESS;

    S->len = X->length;
    S->perm = flint_malloc((2 * X->length + 2) * sizeof(slong));
    S->gstart = S->perm + X->length;
    S->gkey = flint_malloc((X->length + 1) * sizeof(ulong));
    S->ng = _z2_groups(S->perm, S->gstart, S->gkey, X, Z);
    S->h = flint_malloc(FLINT_MAX(X->length, 1) * sz);
    _gr_vec_init(S->h, X->length, cctx);
    S->sol = flint_malloc(FLINT_MAX(X->length, 1) * sz);
    _gr_vec_init(S->sol, X->length, cctx);
    S->Zv = NULL;
    S->req = 0;

    GR_TMP_INIT(tmp, cctx);
    for (j = 0; j < X->length; j++)
        status |= _z2_monomial_value(GR_ENTRY(S->h, j, sz), X, S->perm[j], m, betas, Z, tmp, cctx);
    GR_TMP_CLEAR(tmp, cctx);

    for (j = 0; j < S->ng; j++)
        maxg = FLINT_MAX(maxg, S->gstart[j + 1] - S->gstart[j]);
    S->req = maxg;

    return status;
}

/* room for req images, all zero */
static int
_z2_skel_start(_z2_skel_struct * S, slong req, gr_ctx_t cctx)
{
    slong sz = cctx->sizeof_elem;
    if (S->Zv != NULL)
    {
        _gr_vec_clear(S->Zv, S->ng * S->req, cctx);
        flint_free(S->Zv);
    }
    S->req = req;
    S->Zv = flint_malloc(FLINT_MAX(S->ng * req, 1) * sz);
    _gr_vec_init(S->Zv, S->ng * req, cctx);
    return GR_SUCCESS;
}

static void
_z2_skel_clear(_z2_skel_struct * S, gr_ctx_t cctx)
{
    _gr_vec_clear(S->h, S->len, cctx);
    _gr_vec_clear(S->sol, S->len, cctx);
    flint_free(S->h);
    flint_free(S->sol);
    if (S->Zv != NULL)
    {
        _gr_vec_clear(S->Zv, S->ng * S->req, cctx);
        flint_free(S->Zv);
    }
    flint_free(S->perm);
    flint_free(S->gkey);
}

/* image k of the support: 0 if the image has a monomial outside it */
static int
_z2_skel_add(_z2_skel_struct * S, const gr_mpoly_t I, slong k,
                    const _z2_vars_struct * Z, gr_ctx_t cctx)
{
    slong t, g, sz = cctx->sizeof_elem;
    for (t = 0; t < I->length; t++)
    {
        g = _z2_find(S->gkey, S->ng, _z2_key(I, t, Z));
        if (g < 0)
            return 0;
        GR_MUST_SUCCEED(gr_set(GR_ENTRY(S->Zv, g * S->req + k, sz),
                                GR_ENTRY(I->coeffs, t, sz), cctx));
    }
    return 1;
}

/*
    The coefficients from the images: R = X with them (zeros dropped).
    GR_DOMAIN if the monomial values of a group are not distinct (other
    betas), GR_UNABLE if an equation to spare fails (the support or a
    point was wrong).
*/
static int
_z2_skel_solve(gr_mpoly_t R, _z2_skel_struct * S, const gr_mpoly_t X,
                    const _z2_vars_struct * Z, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong g, j, k, n, s, N = Z->N, sz = cctx->sizeof_elem;
    gr_ptr p, pw, acc, tmp;
    slong * pos;
    int status = GR_SUCCESS;

    GR_TMP_INIT2(acc, tmp, cctx);
    p = flint_malloc((S->req + 2) * sz);
    pw = flint_malloc((S->req + 1) * sz);
    _gr_vec_init(p, S->req + 2, cctx);
    _gr_vec_init(pw, S->req + 1, cctx);

    for (g = 0; g < S->ng && status == GR_SUCCESS; g++)
    {
        s = S->gstart[g];
        n = S->gstart[g + 1] - s;
        status |= _gr_mpoly_zip_master_poly(p, GR_ENTRY(S->h, s, sz), n, cctx);
        status |= _gr_mpoly_zip_tvand_solve(GR_ENTRY(S->sol, s, sz), GR_ENTRY(S->h, s, sz),
                    GR_ENTRY(S->Zv, g * S->req, sz), p, n, cctx);
        if (status != GR_SUCCESS)
            break;

        /* the equations to spare: sum_j x_j h_j^(k+1) = Z_k */
        if (n < S->req)
        {
            status |= _gr_vec_set(pw, GR_ENTRY(S->h, s, sz), n, cctx);
            for (j = 0; j < n; j++)
                status |= gr_pow_ui(GR_ENTRY(pw, j, sz), GR_ENTRY(S->h, s + j, sz), n + 1, cctx);
            for (k = n; k < S->req && status == GR_SUCCESS; k++)
            {
                status |= _gr_vec_dot(acc, NULL, 0, GR_ENTRY(S->sol, s, sz), pw, n, cctx);
                if (gr_equal(acc, GR_ENTRY(S->Zv, g * S->req + k, sz), cctx) != T_TRUE)
                    status = GR_UNABLE;
                status |= _gr_vec_mul(pw, pw, GR_ENTRY(S->h, s, sz), n, cctx);
            }
        }
    }

    if (status == GR_SUCCESS)
    {
        /* R in the order of the terms of X */
        pos = flint_malloc(FLINT_MAX(X->length, 1) * sizeof(slong));
        for (j = 0; j < X->length; j++)
            pos[S->perm[j]] = j;
        gr_mpoly_fit_length_reset_bits(R, X->length, X->bits, ctx);
        k = 0;
        for (j = 0; j < X->length; j++)
        {
            gr_srcptr c = GR_ENTRY(S->sol, pos[j], sz);
            if (gr_is_zero(c, cctx) == T_TRUE)
                continue;
            status |= gr_set(GR_ENTRY(R->coeffs, k, sz), c, cctx);
            mpoly_monomial_set(R->exps + N * k, X->exps + N * j, N);
            k++;
        }
        R->length = k;
        flint_free(pos);
    }

    _gr_vec_clear(p, S->req + 2, cctx);
    _gr_vec_clear(pw, S->req + 1, cctx);
    flint_free(p);
    flint_free(pw);
    GR_TMP_CLEAR2(acc, tmp, cctx);

    return status;
}

/* the image gcd of the bivariate A, B with the cofactors, normalised to
   G = gamma A / Abar with the leading coefficient gam in x_0, x_1 */
static int
_z2_image(gr_mpoly_t G, gr_mpoly_t Ab, gr_mpoly_t Bb, const gr_mpoly_t A,
            const gr_mpoly_t B, gr_srcptr gam, _brown_ws_struct * ws,
            const _z2_vars_struct * Z, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong t, top = 0, sz = cctx->sizeof_elem;
    ulong k, best = 0;
    gr_ptr lc, s;
    int status;

    status = _brown_image(G, Ab, Bb, A, B, 0, ws, ctx);
    if (status != GR_SUCCESS)
        return status;

    for (t = 0; t < G->length; t++)
    {
        k = _z2_key(G, t, Z);
        if (t == 0 || k > best)
        {
            best = k;
            top = t;
        }
    }

    /* G / lc monic in x_0, x_1, the cofactors times lc; then G gam */
    GR_TMP_INIT2(lc, s, cctx);
    status |= gr_set(lc, GR_ENTRY(G->coeffs, top, sz), cctx);
    status |= gr_div(s, gam, lc, cctx);
    status |= gr_mpoly_mul_scalar(G, G, s, ctx);
    status |= gr_mpoly_mul_scalar(Ab, Ab, lc, ctx);
    status |= gr_mpoly_mul_scalar(Bb, Bb, lc, ctx);
    GR_TMP_CLEAR2(lc, s, cctx);

    status |= _repack_to(G, Z->bits, ctx);
    status |= _repack_to(Ab, Z->bits, ctx);
    status |= _repack_to(Bb, Z->bits, ctx);
    return status;
}

/* the outcome of a level */
#define Z2_DONE 0
#define Z2_RESTART 1        /* new alphas */
#define Z2_TRIVIAL 2        /* the gcd is 1 */

/* the end of a level by a stable interpolant: X (which: 0 the gcd, 1 the
   cofactor of A, 2 of B) and the divisions of TA = gamma A, TB = gamma B
   (at the points of the later variables); at the last level, the
   primitive part of X and the divisions of A, B. 1 if they succeed, with
   the three in G, Ab, Bb. */
static int
_z2_finish(gr_mpoly_t G, gr_mpoly_t Ab, gr_mpoly_t Bb, gr_mpoly_t X, int which,
            const gr_mpoly_t TA, const gr_mpoly_t TB, int last,
            const _z2_vars_struct * Z, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t c, Q, Q1, Q2;
    int ok = 0, status = GR_SUCCESS;

    gr_mpoly_init(c, ctx);
    gr_mpoly_init(Q, ctx);
    gr_mpoly_init(Q1, ctx);
    gr_mpoly_init(Q2, ctx);

    if (last)
    {
        status |= _z2_content(c, X, Z, ctx);
        if (status == GR_SUCCESS && !(c->length == 1 && mpoly_monomial_is_zero(c->exps,
                    mpoly_words_per_exp(c->bits, GR_MPOLY_MCTX(ctx)))))
        {
            if (gr_mpoly_divides(X, X, c, ctx) != GR_SUCCESS)
                goto cleanup;
        }
    }
    if (status != GR_SUCCESS)
        goto cleanup;

    /* (in temporaries: G, Ab, Bb are the support of the level) */
    if (which == 0)
    {
        ok = gr_mpoly_divides(Q1, TA, X, ctx) == GR_SUCCESS &&
             gr_mpoly_divides(Q2, TB, X, ctx) == GR_SUCCESS;
        if (ok)
            gr_mpoly_swap(Q, X, ctx);
    }
    else if (which == 1)
    {
        ok = gr_mpoly_divides(Q, TA, X, ctx) == GR_SUCCESS &&
             gr_mpoly_divides(Q2, TB, Q, ctx) == GR_SUCCESS;
        if (ok)
            gr_mpoly_swap(Q1, X, ctx);
    }
    else
    {
        ok = gr_mpoly_divides(Q, TB, X, ctx) == GR_SUCCESS &&
             gr_mpoly_divides(Q1, TA, Q, ctx) == GR_SUCCESS;
        if (ok)
            gr_mpoly_swap(Q2, X, ctx);
    }

    if (ok)
        ok = (_repack_to(Q, Z->bits, ctx) == GR_SUCCESS &&
              _repack_to(Q1, Z->bits, ctx) == GR_SUCCESS &&
              _repack_to(Q2, Z->bits, ctx) == GR_SUCCESS);
    if (ok)
    {
        gr_mpoly_swap(G, Q, ctx);
        gr_mpoly_swap(Ab, Q1, ctx);
        gr_mpoly_swap(Bb, Q2, ctx);
    }

cleanup:
    gr_mpoly_clear(c, ctx);
    gr_mpoly_clear(Q, ctx);
    gr_mpoly_clear(Q1, ctx);
    gr_mpoly_clear(Q2, ctx);
    return ok;
}

int
_gr_mpoly_gcd_zippel2(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A0, const gr_mpoly_t B0, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = mctx->nvars, sz = cctx->sizeof_elem;
    slong i, j, m, n, tries;
    slong * dA, * dB, * dg, * Ad, * Bd, * gd;
    _z2_vars_struct Z[1];
    gr_mpoly_t A, B, cA, cB, Gc, Abc, Bbc, lcA, lcB, gam, T, TA, TB;
    gr_mpoly_t Gl, Al, Bl, Gi, Ai, Bi, Ae, Be, X;
    gr_mpoly_struct * Aev, * Bev, * gev;
    gr_ptr alphas, betas, a, ma, gv;
    gr_poly_t M;
    _vpoly_struct VS[1], HX[3], HS[1];
    _brown_ws_struct * ws = NULL;
    flint_rand_t state;
    ulong Abideg, Bbideg, bound, nd;
    int status = GR_SUCCESS, result = GR_UNABLE, changed, lvl;
    flint_bitcnt_t bits;

    /* the variables present (in both, by the reductions), at least three,
       with the main degrees in half words */
    dA = flint_malloc(6 * nvars * sizeof(slong));
    dB = dA + nvars;
    dg = dB + nvars;
    Ad = dg + nvars;
    Bd = Ad + nvars;
    gd = Bd + nvars;
    gr_mpoly_degrees_si(dA, A0, ctx);
    gr_mpoly_degrees_si(dB, B0, ctx);

    Z->var = flint_malloc(3 * nvars * sizeof(slong));
    Z->off = Z->var + nvars;
    Z->sh = Z->off + nvars;
    n = 0;
    for (i = 0; i < nvars; i++)
        if (dA[i] > 0 || dB[i] > 0)
        {
            if (dA[i] <= 0 || dB[i] <= 0)
            {
                flint_free(dA);
                flint_free(Z->var);
                return GR_UNABLE;
            }
            Z->var[n++] = i;
        }
    Z->n = n;
    if (n < 3 || A0->bits > FLINT_BITS || B0->bits > FLINT_BITS)
    {
        flint_free(dA);
        flint_free(Z->var);
        return GR_UNABLE;
    }

    /* the order of the typed algorithm: by min(deg A, deg B), smallest first */
    for (i = 1; i < n; i++)
        for (j = i; j > 0 && FLINT_MIN(dA[Z->var[j]], dB[Z->var[j]]) <
                             FLINT_MIN(dA[Z->var[j - 1]], dB[Z->var[j - 1]]); j--)
            FLINT_SWAP(slong, Z->var[j], Z->var[j - 1]);

    if (FLINT_BIT_COUNT(FLINT_MAX(FLINT_MAX(dA[Z->var[0]], dB[Z->var[0]]),
                          FLINT_MAX(dA[Z->var[1]], dB[Z->var[1]]))) >= Z2_HALF - 1)
    {
        flint_free(dA);
        flint_free(Z->var);
        return GR_UNABLE;
    }

    bits = FLINT_MAX(A0->bits, B0->bits);
    Z->bits = bits;
    Z->N = mpoly_words_per_exp_sp(bits, mctx);
    Z->mask = (-UWORD(1)) >> (FLINT_BITS - bits);
    for (i = 0; i < n; i++)
        mpoly_gen_offset_shift_sp(Z->off + i, Z->sh + i, Z->var[i], bits, mctx);

    gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx);
    gr_mpoly_init(cA, ctx); gr_mpoly_init(cB, ctx);
    gr_mpoly_init(Gc, ctx); gr_mpoly_init(Abc, ctx); gr_mpoly_init(Bbc, ctx);
    gr_mpoly_init(lcA, ctx); gr_mpoly_init(lcB, ctx); gr_mpoly_init(gam, ctx);
    gr_mpoly_init(T, ctx); gr_mpoly_init(TA, ctx); gr_mpoly_init(TB, ctx);
    gr_mpoly_init(Gl, ctx); gr_mpoly_init(Al, ctx); gr_mpoly_init(Bl, ctx);
    gr_mpoly_init(Gi, ctx); gr_mpoly_init(Ai, ctx); gr_mpoly_init(Bi, ctx);
    gr_mpoly_init(Ae, ctx); gr_mpoly_init(Be, ctx); gr_mpoly_init(X, ctx);
    gr_poly_init(M, cctx);
    _vpoly_init(VS, bits, ctx);
    _vpoly_init(HS, bits, ctx);
    for (i = 0; i < 3; i++)
        _vpoly_init(HX + i, bits, ctx);
    Aev = flint_malloc(3 * (n + 1) * sizeof(gr_mpoly_struct));
    Bev = Aev + (n + 1);
    gev = Bev + (n + 1);
    for (i = 0; i < 3 * (n + 1); i++)
        gr_mpoly_init(Aev + i, ctx);
    alphas = flint_malloc(n * sz);
    betas = flint_malloc(n * sz);
    _gr_vec_init(alphas, n, cctx);
    _gr_vec_init(betas, n, cctx);
    GR_TMP_INIT3(a, ma, gv, cctx);
    flint_rand_init(state);

    /* A and B in the same bits */
    status |= gr_mpoly_set(A, A0, ctx);
    status |= gr_mpoly_set(B, B0, ctx);
    status |= _repack_to(A, bits, ctx);
    status |= _repack_to(B, bits, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* the contents in K[others][x_0, x_1] and their gcd */
    status |= _z2_content(cA, A, Z, ctx);
    status |= _z2_content(cB, B, Z, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (gr_mpoly_is_one(cA, ctx) != T_TRUE)
        status |= gr_mpoly_divides(A, A, cA, ctx);
    if (gr_mpoly_is_one(cB, ctx) != T_TRUE)
        status |= gr_mpoly_divides(B, B, cB, ctx);
    status |= gr_mpoly_gcd_cofactors_generic(Gc, Abc, Bbc, cA, cB, ctx);
    status |= _repack_to(A, bits, ctx);
    status |= _repack_to(B, bits, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* gamma, and the degrees */
    _z2_lead(lcA, A, Z, ctx);
    _z2_lead(lcB, B, Z, ctx);
    status |= gr_mpoly_gcd_cofactors_generic(gam, NULL, NULL, lcA, lcB, ctx);
    status |= _repack_to(gam, bits, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;
    gr_mpoly_degrees_si(dA, A, ctx);
    gr_mpoly_degrees_si(dB, B, ctx);
    gr_mpoly_degrees_si(dg, gam, ctx);
    for (i = 0; i < n; i++)
    {
        Ad[i] = dA[Z->var[i]];
        Bd[i] = dB[Z->var[i]];
        gd[i] = FLINT_MAX(dg[Z->var[i]], 0);
    }

    Abideg = _z2_bideg(A, Z);
    Bbideg = _z2_bideg(B, Z);
    bound = Z2_KEY((ulong) FLINT_MIN(Ad[0], Bd[0]), (ulong) FLINT_MIN(Ad[1], Bd[1]));
    if (bound == 0)
        goto trivial;

    ws = _brown_ws_new(ctx);
    gr_mpoly_swap(Aev + n, A, ctx);
    gr_mpoly_swap(Bev + n, B, ctx);
    gr_mpoly_swap(gev + n, gam, ctx);

    for (tries = 0; tries < Z2_MAIN_TRIES; tries++)
    {
        int ok = 1;

        /* the other variables at random nonzero alpha_i */
        for (i = n - 1; i >= 2 && ok; i--)
        {
            status |= gr_randtest_not_zero(GR_ENTRY(alphas, i, sz), state, cctx);
            status |= _z2_eval(Aev + i, Aev + i + 1, i, GR_ENTRY(alphas, i, sz), VS, Z, ctx);
            status |= _z2_eval(Bev + i, Bev + i + 1, i, GR_ENTRY(alphas, i, sz), VS, Z, ctx);
            status |= _z2_eval(gev + i, gev + i + 1, i, GR_ENTRY(alphas, i, sz), VS, Z, ctx);
            if (status != GR_SUCCESS)
                goto cleanup;
            ok = (gev[i].length > 0 && Aev[i].length > 0 && Bev[i].length > 0 &&
                  _z2_bideg(Aev + i, Z) == Abideg && _z2_bideg(Bev + i, Z) == Bbideg);
        }
        if (!ok)
            continue;

        lvl = Z2_RESTART;

        for (m = 2; m < n; m++)
        {
            _z2_skel_struct S[3];
            _z2_evals_struct EA, EB, Eg;
            _points_struct P;
            int have_skel = 0, have_evals = 0, last = (m == n - 1), beta_tries = 0;
            slong req = 0, which;

            lvl = Z2_RESTART;
            P.next = 1;
            P.random = 0;
            flint_rand_init(P.state);
            gr_vec_init(P.used, 0, cctx);

            for (i = 0; i < 3; i++)
                _vpoly_reinit(HX + i, bits, ctx);
            _vpoly_reinit(HS, bits, ctx);
            status |= gr_poly_one(M, cctx);

            /* the first image: at x_m = alpha_m, from the level below (for
               m = 2 the bivariate gcd itself) */
            if (m == 2)
            {
                /* (gamma is a constant here) */
                status |= _z2_image(Gl, Al, Bl, Aev + 2, Bev + 2, gev[2].coeffs, ws, Z, ctx);
                if (status != GR_SUCCESS)
                    goto level_cleanup;
                nd = _z2_bideg(Gl, Z);
                if (nd > bound)
                    goto level_cleanup;   /* unlucky alphas */
                if (nd < bound)
                {
                    bound = nd;
                    if (bound == 0)
                    {
                        lvl = Z2_TRIVIAL;
                        goto level_cleanup;
                    }
                }
            }
            status |= _vpoly_set_image(HX + 0, Gl, ctx);
            status |= _vpoly_set_image(HX + 1, Al, ctx);
            status |= _vpoly_set_image(HX + 2, Bl, ctx);
            status |= gr_poly_set_coeff_si(M, 1, 1, cctx);
            status |= gr_neg(M->coeffs, GR_ENTRY(alphas, m, sz), cctx);
            if (!_point_reserve(GR_ENTRY(alphas, m, sz), &P, cctx))
                status |= GR_UNABLE;

            /* gamma A, gamma B at the points of the later variables */
            if (!last)
            {
                status |= gr_mpoly_mul(TA, Aev + m + 1, gev + m + 1, ctx);
                status |= gr_mpoly_mul(TB, Bev + m + 1, gev + m + 1, ctx);
            }
            else
            {
                status |= gr_mpoly_set(TA, Aev + n, ctx);
                status |= gr_mpoly_set(TB, Bev + n, ctx);
            }
            if (status != GR_SUCCESS)
                goto level_cleanup;

        new_betas:
            if (m >= 3)
            {
                if (have_skel)
                    for (i = 0; i < 3; i++)
                        _z2_skel_clear(S + i, cctx);
                have_skel = 0;
                if (++beta_tries > Z2_BETA_TRIES)
                    goto level_cleanup;
                for (i = 2; i < m; i++)
                    status |= gr_randtest_not_zero(GR_ENTRY(betas, i, sz), state, cctx);
                status |= _z2_skel_init(S + 0, Gl, m, betas, Z, cctx);
                status |= _z2_skel_init(S + 1, Al, m, betas, Z, cctx);
                status |= _z2_skel_init(S + 2, Bl, m, betas, Z, cctx);
                have_skel = 1;
                req = FLINT_MAX(FLINT_MAX(S[0].req, S[1].req), S[2].req);
                if (status != GR_SUCCESS)
                    goto level_cleanup;
            }

            while (1)
            {
                status |= _next_point(a, &P, cctx);
                if (status != GR_SUCCESS)
                    goto level_cleanup;

                status |= _z2_eval(Aev + m, Aev + m + 1, m, a, VS, Z, ctx);
                status |= _z2_eval(Bev + m, Bev + m + 1, m, a, VS, Z, ctx);
                status |= _z2_eval(gev + m, gev + m + 1, m, a, VS, Z, ctx);
                if (status != GR_SUCCESS)
                    goto level_cleanup;
                if (gev[m].length == 0 || Aev[m].length == 0 || Bev[m].length == 0 ||
                    _z2_bideg(Aev + m, Z) != Abideg || _z2_bideg(Bev + m, Z) != Bbideg)
                    continue;

                if (m == 2)
                {
                    status |= _z2_image(Gi, Ai, Bi, Aev + 2, Bev + 2, gev[2].coeffs, ws, Z, ctx);
                    if (status != GR_SUCCESS)
                        goto level_cleanup;
                    nd = _z2_bideg(Gi, Z);
                    if (nd > bound)
                        continue;
                    if (nd < bound)
                    {
                        bound = nd;
                        if (bound == 0)
                            lvl = Z2_TRIVIAL;
                        goto level_cleanup;
                    }
                }
                else
                {
                    slong k;

                    /* the images at x_i = beta_i^k, 2 <= i < m */
                    if (have_evals)
                    {
                        _z2_evals_clear(&EA, cctx);
                        _z2_evals_clear(&EB, cctx);
                        _z2_evals_clear(&Eg, cctx);
                    }
                    status |= _z2_evals_init(&EA, Aev + m, m, betas, 1, Z, ctx);
                    status |= _z2_evals_init(&EB, Bev + m, m, betas, 1, Z, ctx);
                    status |= _z2_evals_init(&Eg, gev + m, m, betas, 0, Z, ctx);
                    have_evals = 1;
                    for (i = 0; i < 3; i++)
                        status |= _z2_skel_start(S + i, req, cctx);
                    if (status != GR_SUCCESS)
                        goto level_cleanup;

                    for (k = 0; k < req; k++)
                    {
                        status |= _z2_evals_step(Ae, &EA, Aev + m, Z, ctx);
                        status |= _z2_evals_step(Be, &EB, Bev + m, Z, ctx);
                        status |= _z2_evals_value(gv, &Eg, gev + m, cctx);
                        if (status != GR_SUCCESS)
                            goto level_cleanup;
                        if (gr_is_zero(gv, cctx) == T_TRUE || Ae->length == 0 ||
                            Be->length == 0 || _z2_bideg(Ae, Z) != Abideg ||
                            _z2_bideg(Be, Z) != Bbideg)
                            goto new_betas;
                        status |= _z2_image(Gi, Ai, Bi, Ae, Be, gv, ws, Z, ctx);
                        if (status != GR_SUCCESS)
                            goto level_cleanup;
                        nd = _z2_bideg(Gi, Z);
                        if (nd > bound)
                            goto new_betas;
                        if (nd < bound)
                        {
                            bound = nd;
                            if (bound == 0)
                                lvl = Z2_TRIVIAL;
                            goto level_cleanup;
                        }
                        if (!_z2_skel_add(S + 0, Gi, k, Z, cctx) ||
                            !_z2_skel_add(S + 1, Ai, k, Z, cctx) ||
                            !_z2_skel_add(S + 2, Bi, k, Z, cctx))
                            goto level_cleanup;
                    }

                    status = _z2_skel_solve(Gi, S + 0, Gl, Z, ctx);
                    if (status == GR_SUCCESS)
                        status = _z2_skel_solve(Ai, S + 1, Al, Z, ctx);
                    if (status == GR_SUCCESS)
                        status = _z2_skel_solve(Bi, S + 2, Bl, Z, ctx);
                    if (status == GR_DOMAIN)
                    {
                        status = GR_SUCCESS;
                        goto new_betas;
                    }
                    if (status == GR_UNABLE)
                    {
                        status = GR_SUCCESS;
                        goto level_cleanup;
                    }
                    if (status != GR_SUCCESS)
                        goto level_cleanup;
                }

                /* the interpolation at a, and the end of the level */
                status |= gr_poly_evaluate(ma, M, a, cctx);
                status |= gr_inv(ma, ma, cctx);
                if (status != GR_SUCCESS)
                    goto level_cleanup;

                for (which = 0; which < 3; which++)
                {
                    const gr_mpoly_struct * img = (which == 0) ? Gi : (which == 1) ? Ai : Bi;
                    status |= _vpoly_interp(HX + which, HS, &changed, img, a, M, ma, ctx);
                    if (status != GR_SUCCESS)
                        goto level_cleanup;
                    if (!changed && lvl != Z2_DONE)
                    {
                        status |= _vpoly_get_mpoly(X, HX + which, Z->var[m], ctx);
                        if (status != GR_SUCCESS)
                            goto level_cleanup;
                        if (_z2_finish(Gl, Al, Bl, X, which, TA, TB, last, Z, ctx))
                            lvl = Z2_DONE;
                    }
                }
                if (lvl == Z2_DONE)
                    break;

                /* M = M (x - a) */
                {
                    gr_poly_t t1;
                    gr_poly_init(t1, cctx);
                    status |= gr_poly_mul_scalar(t1, M, a, cctx);
                    status |= gr_poly_shift_left(M, M, 1, cctx);
                    status |= gr_poly_sub(M, M, t1, cctx);
                    gr_poly_clear(t1, cctx);
                }
                if (status != GR_SUCCESS)
                    goto level_cleanup;

                if (M->length - 1 > gd[m] + Ad[m] && M->length - 1 > gd[m] + Bd[m])
                    goto level_cleanup;
            }

        level_cleanup:
            if (have_skel)
                for (i = 0; i < 3; i++)
                    _z2_skel_clear(S + i, cctx);
            if (have_evals)
            {
                _z2_evals_clear(&EA, cctx);
                _z2_evals_clear(&EB, cctx);
                _z2_evals_clear(&Eg, cctx);
            }
            gr_vec_clear(P.used, cctx);
            flint_rand_clear(P.state);

            if (status != GR_SUCCESS || lvl != Z2_DONE)
                break;
        }

        if (status != GR_SUCCESS)
            goto cleanup;
        if (lvl == Z2_TRIVIAL)
        {
            gr_mpoly_swap(Aev + n, A, ctx);
            gr_mpoly_swap(Bev + n, B, ctx);
            gr_mpoly_swap(gev + n, gam, ctx);
            goto trivial;
        }
        if (lvl == Z2_DONE)
        {
            /* the greatest one: the leading monomial in x_0, x_1 of the
               images */
            if (_z2_bideg(Gl, Z) != bound)
                continue;
            result = GR_SUCCESS;
            break;
        }
    }

    if (result == GR_SUCCESS)
    {
        status |= gr_mpoly_mul(G, Gl, Gc, ctx);
        if (Abar != NULL)
            status |= gr_mpoly_mul(Abar, Al, Abc, ctx);
        if (Bbar != NULL)
            status |= gr_mpoly_mul(Bbar, Bl, Bbc, ctx);
        if (status == GR_SUCCESS)
            status = _canonicalise(G, Abar, Bbar, ctx);
    }
    else if (status == GR_SUCCESS)
        status = GR_UNABLE;
    goto outbits;

trivial:
    /* the gcd is the gcd of the contents */
    if (Abar != NULL)
        status |= gr_mpoly_mul(Abar, A, Abc, ctx);
    if (Bbar != NULL)
        status |= gr_mpoly_mul(Bbar, B, Bbc, ctx);
    status |= gr_mpoly_set(G, Gc, ctx);
    if (status == GR_SUCCESS)
        status = _canonicalise(G, Abar, Bbar, ctx);

outbits:
    /* the bits of the inputs (G in the smaller), as the reductions expect */
    if (status == GR_SUCCESS)
    {
        status |= _repack_to(G, FLINT_MIN(A0->bits, B0->bits), ctx);
        if (Abar != NULL)
            status |= _repack_to(Abar, A0->bits, ctx);
        if (Bbar != NULL)
            status |= _repack_to(Bbar, B0->bits, ctx);
    }

cleanup:
    if (ws != NULL)
        _brown_ws_free(ws, ctx);
    gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx);
    gr_mpoly_clear(cA, ctx); gr_mpoly_clear(cB, ctx);
    gr_mpoly_clear(Gc, ctx); gr_mpoly_clear(Abc, ctx); gr_mpoly_clear(Bbc, ctx);
    gr_mpoly_clear(lcA, ctx); gr_mpoly_clear(lcB, ctx); gr_mpoly_clear(gam, ctx);
    gr_mpoly_clear(T, ctx); gr_mpoly_clear(TA, ctx); gr_mpoly_clear(TB, ctx);
    gr_mpoly_clear(Gl, ctx); gr_mpoly_clear(Al, ctx); gr_mpoly_clear(Bl, ctx);
    gr_mpoly_clear(Gi, ctx); gr_mpoly_clear(Ai, ctx); gr_mpoly_clear(Bi, ctx);
    gr_mpoly_clear(Ae, ctx); gr_mpoly_clear(Be, ctx); gr_mpoly_clear(X, ctx);
    gr_poly_clear(M, cctx);
    _vpoly_clear(VS, cctx);
    _vpoly_clear(HS, cctx);
    for (i = 0; i < 3; i++)
        _vpoly_clear(HX + i, cctx);
    for (i = 0; i < 3 * (n + 1); i++)
        gr_mpoly_clear(Aev + i, ctx);
    flint_free(Aev);
    _gr_vec_clear(alphas, n, cctx);
    _gr_vec_clear(betas, n, cctx);
    flint_free(alphas);
    flint_free(betas);
    GR_TMP_CLEAR3(a, ma, gv, cctx);
    flint_rand_clear(state);
    flint_free(dA);
    flint_free(Z->var);

    return status;
}

/* Zippel2 for sparse inputs in three or more variables (by the density in
   the box of degrees) */
#define Z2_MAX_DENSITY 0.05

static int
_z2_suits(const gr_mpoly_t A, const gr_mpoly_t B,
        const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx), present = 0;
    double boxA = 1, boxB = 1;

    if (A->bits > FLINT_BITS || B->bits > FLINT_BITS)
        return 0;

    for (j = 0; j < nvars; j++)
    {
        if (L->Amax[j] == 0 && L->Bmax[j] == 0)
            continue;
        present++;
        boxA *= (double) L->Amax[j] + 1;
        boxB *= (double) L->Bmax[j] + 1;
    }

    return present >= 3 && A->length / boxA + B->length / boxB < Z2_MAX_DENSITY;
}

/* Whether to use Brown's algorithm over a small field F of q elements
   before an extension: in at most BROWN_SMALL_MAX_VARS variables, where
   it likely has enough points, q odd and above 1 + max(deg A, deg B) in
   each variable (the bound on the points, but for the degree of the gcd
   of the leading coefficients, usually small) with some to spare for
   unlucky ones; where it runs out, the extension follows. On random
   inputs over GF(101) it was then 1.1 to 3.6 times faster than the
   extension in two to five variables, and mostly slower in more, Dec
   2026. */
#define BROWN_SMALL_SPARE 8
#define BROWN_SMALL_MAX_VARS 5

static int
_brown_points_suffice(const gr_mpoly_gcd_limits_struct * L, const fmpz_t q,
                                                        gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx), present = 0;
    ulong need = 0;

    if (!fmpz_abs_fits_ui(q) || fmpz_is_even(q))
        return 0;

    for (j = 0; j < nvars; j++)
    {
        ulong a = L->Amax[j], b = L->Bmax[j];
        if (a > WORD(1) << (FLINT_BITS / 2 - 2) || b > WORD(1) << (FLINT_BITS / 2 - 2))
            return 0;
        present += (a != 0 || b != 0);
        need = FLINT_MAX(need, 1 + FLINT_MAX(a, b));
    }

    return present <= BROWN_SMALL_MAX_VARS &&
           need + BROWN_SMALL_SPARE < fmpz_get_ui(q);
}

/* the generic core, with the cofactors by division */
static int
_gcd_core_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)
{
    /* data, if not NULL, points to a nonzero int when the degree estimates
       are known not to find a gcd 1 or a divisor (the caller ran them) */
    int status, skip_est = (data != NULL && *(const int *) data);

    /* over Z, images modulo primes: for sparse inputs in many variables
       with Berlekamp-Massey (no first image in full), else Brown's
       multimodular algorithm */
    if (GR_MPOLY_CCTX(ctx)->which_ring == GR_CTX_FMPZ)
    {
        if (_bma_suits(A, B, L, ctx))
        {
            status = _gcd_bma_noalias(G, Abar, Bbar, A, B, ctx);
            if (status != GR_UNABLE)
                return status;
        }
        status = _gr_mpoly_gcd_multimod(G, Abar, Bbar, A, B, ctx);
        if (status != GR_UNABLE)
            return status;
    }

    /* over Q, over Z with the denominators cleared */
    if (GR_MPOLY_CCTX(ctx)->which_ring == GR_CTX_FMPQ)
    {
        status = _gcd_fmpq_via_fmpz(G, Abar, Bbar, A, B, MPOLY_GCD_USE_ALL, ctx);
        if (status != GR_UNABLE)
            return status;
    }

    /* Brown's algorithm over fields (unless they have too few points),
       over small finite fields through an extension, else the
       subresultants */
    if (_is_field(ctx))
    {
        fmpz_t q;
        int small, hensel, hensel_small, have_gbound = 0;
        slong * gbound;

        fmpz_init(q);

        hensel = _hensel_suits(A, B, L, q, ctx);
        hensel_small = !hensel && _hensel_small_suits(A, B, L, ctx);
        gbound = (hensel || hensel_small) ?
                    flint_malloc(GR_MPOLY_NVARS(ctx) * sizeof(slong)) : NULL;

        /* the gcd 1, or a divisor, by the degree estimates */
        if ((!skip_est || hensel || hensel_small) && gr_ctx_is_finite(GR_MPOLY_CCTX(ctx)) == T_TRUE &&
            gr_ctx_cardinality_fmpz(q, GR_MPOLY_CCTX(ctx)) == GR_SUCCESS &&
            (fmpz_cmp_ui(q, EST_MIN_CARDINALITY) >= 0 ||
                GR_MPOLY_CCTX(ctx)->which_ring == GR_CTX_NMOD) &&
            A->bits <= FLINT_BITS && B->bits <= FLINT_BITS)
        {
            status = _gcd_by_estimates(G, Abar, Bbar, A, B, L,
                            fmpz_cmp_ui(q, EST_MIN_CARDINALITY) < 0,
                            gbound, &have_gbound, ctx);
            if (status != GR_UNABLE)
            {
                flint_free(gbound);
                fmpz_clear(q);
                return status;
            }
        }

        /* separating terms, for a gcd with many more terms than a
           cofactor */
        if (gr_ctx_is_finite(GR_MPOLY_CCTX(ctx)) == T_TRUE &&
            gr_ctx_cardinality_fmpz(q, GR_MPOLY_CCTX(ctx)) == GR_SUCCESS &&
            _separate_suits(A, B, q, L, ctx))
        {
            status = _gcd_separate_noalias(G, Abar, Bbar, A, B, ctx);
            if (status != GR_UNABLE)
            {
                flint_free(gbound);
                fmpz_clear(q);
                return status;
            }
        }

        /* Brown's algorithm instead where its dense recursion, by the
           degrees of the gcd, is cheap enough */
        if (hensel && have_gbound)
        {
            slong j, nvars = GR_MPOLY_NVARS(ctx), x0 = -1;
            slong * dA = flint_malloc(2 * nvars * sizeof(slong));
            slong * dB = dA + nvars;
            double lenAB = (double) A->length + (double) B->length, br;
            for (j = 0; j < nvars; j++)
            {
                dA[j] = L->Amax[j];
                dB[j] = L->Bmax[j];
                if (gbound[j] > 0 && (x0 < 0 || gbound[j] > gbound[x0]))
                    x0 = j;
            }
            br = _brown_estimate(gbound, dA, dB, nvars, x0, -1, lenAB);
            if (br < HENSEL_BROWN_RATIO * lenAB)
                hensel = 0;
            flint_free(dA);
        }

        /* Hensel lifting for sparse inputs over large enough fields */
        if (hensel)
        {
            status = _gr_mpoly_gcd_hensel(G, Abar, Bbar, A, B, 1, ctx);
            if (status == GR_SUCCESS)
            {
                flint_free(gbound);
                fmpz_clear(q);
                return _canonicalise(G, Abar, Bbar, ctx);
            }
            if (status != GR_UNABLE)
            {
                flint_free(gbound);
                fmpz_clear(q);
                return status;
            }
        }

        /* Hensel lifting at a random point over small fields, skipping
           the points the degree bounds show unlucky */
        if (hensel_small)
        {
            status = _gr_mpoly_gcd_hensel_bounded(G, Abar, Bbar, A, B, 0,
                                    have_gbound ? gbound : NULL, ctx);
            flint_free(gbound);
            gbound = NULL;
            if (status == GR_SUCCESS)
            {
                fmpz_clear(q);
                return _canonicalise(G, Abar, Bbar, ctx);
            }
            if (status != GR_UNABLE)
            {
                fmpz_clear(q);
                return status;
            }
        }
        flint_free(gbound);

        small = (A->length + B->length >= EXT_MIN_TERMS &&
                 gr_ctx_is_finite(GR_MPOLY_CCTX(ctx)) == T_TRUE &&
                 gr_ctx_cardinality_fmpz(q, GR_MPOLY_CCTX(ctx)) == GR_SUCCESS &&
                 fmpz_cmp_ui(q, EXT_SMALL_FIELD) < 0);

        /* over small fields, sparse inputs in three or more variables by
           Zippel2 in a small extension with Zech logarithms */
        status = GR_UNABLE;
        if (small && _z2_suits(A, B, L, ctx))
            status = _gr_mpoly_gcd_extension(G, Abar, Bbar, A, B, q, 1, ctx);
        if (status == GR_UNABLE)
            status = (small && !_brown_points_suffice(L, q, ctx)) ? GR_UNABLE :
                            _gr_mpoly_gcd_brown(G, Abar, Bbar, A, B, L, ctx);
        if (status == GR_UNABLE && gr_ctx_is_finite(GR_MPOLY_CCTX(ctx)) == T_TRUE &&
            gr_ctx_cardinality_fmpz(q, GR_MPOLY_CCTX(ctx)) == GR_SUCCESS)
            status = _gr_mpoly_gcd_extension(G, Abar, Bbar, A, B, q, 0, ctx);
        fmpz_clear(q);
        if (status != GR_UNABLE)
            return status;
    }

    status = _gcd_core_gcd(G, A, B, L->Alead, L->Blead, NULL, NULL, ctx);
    if (status == GR_SUCCESS)
        status = _cofactors_by_division(Abar, Bbar, A, B, G, ctx);

    return status;
}

/* Q = A with exponents (e - shift) / stride (stride nonzero), for
   exponents of at most FLINT_BITS bits; Q != A */
static int
_deflate_ui(gr_mpoly_t Q, const gr_mpoly_t A, const ulong * shift,
                            const ulong * stride, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, nvars = mctx->nvars, N = mpoly_words_per_exp(A->bits, mctx);
    ulong * t;
    int status;
    TMP_INIT;

    TMP_START;
    t = TMP_ALLOC(nvars * sizeof(ulong));

    gr_mpoly_fit_length_reset_bits(Q, A->length, A->bits, ctx);
    status = _gr_vec_set(Q->coeffs, A->coeffs, A->length, GR_MPOLY_CCTX(ctx));

    for (j = 0; j < nvars && stride[j] == 1; j++)
        ;

    if (j == nvars)
    {
        /* a shift only: subtract the packed monomial (the order stays) */
        ulong * m = TMP_ALLOC(N * sizeof(ulong));
        mpoly_set_monomial_ui(m, shift, A->bits, mctx);
        for (i = 0; i < A->length; i++)
            mpoly_monomial_sub_mp(Q->exps + N * i, A->exps + N * i, m, N);
        _gr_mpoly_set_length(Q, A->length, ctx);
    }
    else
    {
        for (i = 0; i < A->length; i++)
        {
            mpoly_get_monomial_ui(t, A->exps + N * i, A->bits, mctx);
            for (j = 0; j < nvars; j++)
                t[j] = (t[j] - shift[j]) / stride[j];
            mpoly_set_monomial_ui(Q->exps + N * i, t, A->bits, mctx);
        }
        _gr_mpoly_set_length(Q, A->length, ctx);

        if (mctx->ord != ORD_LEX)
            gr_mpoly_sort_terms(Q, ctx);
    }

    TMP_END;
    return status;
}

/* Q = A with exponents shift + stride e, for exponents of at most
   FLINT_BITS bits; returns 0 (and does nothing) if they overflow a word */
static int
_inflate_ui(int * ok, gr_mpoly_t Q, const gr_mpoly_t A, const ulong * shift,
                            const ulong * stride, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, nvars = mctx->nvars, N, NA = mpoly_words_per_exp(A->bits, mctx);
    flint_bitcnt_t bits;
    ulong * t, * deg;
    int status = GR_SUCCESS;
    TMP_INIT;

    *ok = 0;
    if (A->length == 0)
    {
        *ok = 1;
        return gr_mpoly_zero(Q, ctx);
    }

    TMP_START;
    t = TMP_ALLOC(2 * nvars * sizeof(ulong));
    deg = t + nvars;

    /* the degrees (A is nonzero, with exponents below 2^(FLINT_BITS - 1)) */
    mpoly_degrees_si((slong *) deg, A->exps, A->length, A->bits, mctx);
    for (j = 0; j < nvars; j++)
    {
        if (stride[j] != 0 && deg[j] > (UWORD_MAX / 2 - shift[j]) / stride[j])
            goto cleanup;
        deg[j] = shift[j] + stride[j] * deg[j];
    }

    bits = mpoly_fix_bits(FLINT_MAX(A->bits, mpoly_exp_bits_required_ui(deg, mctx)), mctx);
    if (bits > FLINT_BITS)
        goto cleanup;
    N = mpoly_words_per_exp(bits, mctx);

    gr_mpoly_fit_length_reset_bits(Q, A->length, bits, ctx);
    status = _gr_vec_set(Q->coeffs, A->coeffs, A->length, GR_MPOLY_CCTX(ctx));

    for (j = 0; j < nvars && stride[j] == 1; j++)
        ;

    if (j == nvars && bits == A->bits)
    {
        /* a shift only: add the packed monomial (the order stays) */
        ulong * m = TMP_ALLOC(N * sizeof(ulong));
        mpoly_set_monomial_ui(m, shift, bits, mctx);
        for (i = 0; i < A->length; i++)
            mpoly_monomial_add_mp(Q->exps + N * i, A->exps + N * i, m, N);
        _gr_mpoly_set_length(Q, A->length, ctx);
    }
    else
    {
        for (i = 0; i < A->length; i++)
        {
            mpoly_get_monomial_ui(t, A->exps + NA * i, A->bits, mctx);
            for (j = 0; j < nvars; j++)
                t[j] = shift[j] + stride[j] * t[j];
            mpoly_set_monomial_ui(Q->exps + N * i, t, bits, mctx);
        }
        _gr_mpoly_set_length(Q, A->length, ctx);

        if (mctx->ord != ORD_LEX)
            gr_mpoly_sort_terms(Q, ctx);
    }

    *ok = 1;

cleanup:
    TMP_END;
    return status;
}

/* inflate G, Abar, Bbar (deflated by the common stride and shifts Gshift,
   Ashift, Bshift) back, made canonical */
static int
_inflate3(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t G2, const gr_mpoly_t Abar2, const gr_mpoly_t Bbar2,
        const fmpz * Gshift, const fmpz * Ashift, const fmpz * Bshift,
        const fmpz * stride, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx);
    fmpz * s;
    int status;

    s = _fmpz_vec_init(nvars);

    status = gr_mpoly_inflate(G, G2, Gshift, stride, ctx);

    if (Abar != NULL)
    {
        for (j = 0; j < nvars; j++)
            fmpz_sub(s + j, Ashift + j, Gshift + j);
        status |= gr_mpoly_inflate(Abar, Abar2, s, stride, ctx);
    }

    if (Bbar != NULL)
    {
        for (j = 0; j < nvars; j++)
            fmpz_sub(s + j, Bshift + j, Gshift + j);
        status |= gr_mpoly_inflate(Bbar, Bbar2, s, stride, ctx);
    }

    /* the leading term may change in a degree order */
    if (GR_MPOLY_MCTX(ctx)->ord != ORD_LEX)
        status |= _canonicalise(G, Abar, Bbar, ctx);

    _fmpz_vec_clear(s, nvars);

    return status;
}

/* exponents of at most FLINT_BITS bits, lengths at least two */
static int
_gcd_small(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong j, nvars = mctx->nvars;
    ulong * Amax, * Amin, * Bmax, * Bmin, * stride, * Gmin;
    slong * Alead, * Atail, * Blead, * Btail;
    gr_mpoly_gcd_limits_struct L;
    slong v_both, v_other, v_A_only, v_B_only;
    int done, need_deflate;
    gr_ptr c;
    int status = GR_SUCCESS;
    TMP_INIT;

    FLINT_ASSERT(A->bits <= FLINT_BITS && B->bits <= FLINT_BITS);
    FLINT_ASSERT(A->length > 1 && B->length > 1);

    TMP_START;
    Amax = TMP_ALLOC(6 * nvars * sizeof(ulong));
    Amin = Amax + nvars;
    Bmax = Amin + nvars;
    Bmin = Bmax + nvars;
    stride = Bmin + nvars;
    Gmin = stride + nvars;
    Alead = TMP_ALLOC(4 * nvars * sizeof(slong));
    Atail = Alead + nvars;
    Blead = Atail + nvars;
    Btail = Blead + nvars;

    mpoly_gcd_info_limits(Amax, Amin, Alead, Atail,
                                    A->exps, A->bits, A->length, mctx);
    mpoly_gcd_info_limits(Bmax, Bmin, Blead, Btail,
                                    B->exps, B->bits, B->length, mctx);

    /* the cofactors may be monomials */
    if (A->length == B->length)
    {
        for (j = 0; j < nvars; j++)
            if (Amax[j] - Amin[j] != Bmax[j] - Bmin[j])
                break;

        if (j == nvars)
        {
            status = _try_monomial_cofactors(G, Abar, Bbar, &done, A, B, ctx);
            if (status != GR_SUCCESS || done)
                goto cleanup;
        }
    }

    for (j = 0; j < nvars; j++)
        Gmin[j] = FLINT_MIN(Amin[j], Bmin[j]);

    /* a variable of both ess(A) and ess(B) */
    v_both = -1;
    for (j = 0; j < nvars && v_both < 0; j++)
        if (Amax[j] > Amin[j] && Bmax[j] > Bmin[j])
            v_both = j;

    if (v_both < 0)
    {
        /* gcd(ess(A), ess(B)) is a constant: G is a term */
        GR_TMP_INIT(c, cctx);
        status = _coeff_content2(c, A, B, ctx);
        if (status == GR_SUCCESS)
            status = _set_gcd_term_ui(G, Abar, Bbar, A, B, c, Gmin, ctx);
        GR_TMP_CLEAR(c, cctx);

        goto cleanup;
    }

    mpoly_gcd_info_stride(stride, A->exps, A->bits, A->length, Amax, Amin,
                                  B->exps, B->bits, B->length, Bmax, Bmin, mctx);

    /* another variable of ess(A) or ess(B) */
    v_other = -1;
    for (j = 0; j < nvars && v_other < 0; j++)
        if (j != v_both && (Amax[j] > Amin[j] || Bmax[j] > Bmin[j]))
            v_other = j;

    if (v_other < 0)
    {
        status = _try_univar(G, Abar, Bbar, &done, A, B, v_both, Amax, Amin,
                                      Bmax, Bmin, Gmin, stride[v_both], ctx);
        if (status != GR_SUCCESS || done)
            goto cleanup;
    }

    /* ess(B) (or ess(A)) depends on x_v only, the other on more variables */
    {
        slong Aess = 0, Bess = 0;

        for (j = 0; j < nvars; j++)
        {
            Aess += (Amax[j] > Amin[j]);
            Bess += (Bmax[j] > Bmin[j]);
        }

        if ((Aess == 1 || Bess == 1) &&
            (Amax[v_both] - Amin[v_both]) / stride[v_both] <= UNIVAR_DIVISOR_MAX_DEG &&
            (Bmax[v_both] - Bmin[v_both]) / stride[v_both] <= UNIVAR_DIVISOR_MAX_DEG)
        {
            if (Bess == 1)
                status = _try_univar_divisor(G, Abar, Bbar, &done, A, B,
                            v_both, Amin, Bmin, Gmin, stride[v_both], ctx);
            else
                status = _try_univar_divisor(G, Bbar, Abar, &done, B, A,
                            v_both, Bmin, Amin, Gmin, stride[v_both], ctx);
            if (status != GR_SUCCESS || done)
                goto cleanup;
        }
    }

    /* a variable of only one of ess(A) and ess(B) */
    v_A_only = v_B_only = -1;
    for (j = 0; j < nvars && v_A_only < 0 && v_B_only < 0; j++)
    {
        if (Amax[j] > Amin[j] && Bmax[j] == Bmin[j])
            v_A_only = j;
        else if (Bmax[j] > Bmin[j] && Amax[j] == Amin[j])
            v_B_only = j;
    }

    if (v_A_only >= 0)
    {
        status = _gcd_missing_var(G, Abar, Bbar, A, B, v_A_only,
                                    Amin[v_A_only], Bmin[v_A_only], ctx, core, data);
        goto cleanup;
    }

    if (v_B_only >= 0)
    {
        status = _gcd_missing_var(G, Bbar, Abar, B, A, v_B_only,
                                    Bmin[v_B_only], Amin[v_B_only], ctx, core, data);
        goto cleanup;
    }

    /* every variable of ess(A) and ess(B) is in both: deflate to them */
    need_deflate = 0;
    for (j = 0; j < nvars; j++)
    {
        if (stride[j] == 0)
            stride[j] = 1;
        need_deflate |= (Amin[j] != 0 || Bmin[j] != 0 || stride[j] != 1);
    }

    /* the limits of the deflated polynomials, for the core */
    L.Alead = Alead;
    L.Atail = Atail;
    L.Blead = Blead;
    L.Btail = Btail;
    if (!need_deflate)
    {
        L.Amax = Amax;
        L.Bmax = Bmax;
        status = core(G, Abar, Bbar, A, B, &L, ctx, data);
    }
    else
    {
        gr_mpoly_t A2, B2, G2, Abar2, Bbar2;
        ulong * s2 = TMP_ALLOC(3 * nvars * sizeof(ulong));
        ulong * Amax2 = s2 + nvars, * Bmax2 = Amax2 + nvars;
        int ok = 1;

        for (j = 0; j < nvars; j++)
        {
            Amax2[j] = (Amax[j] - Amin[j]) / stride[j];
            Bmax2[j] = (Bmax[j] - Bmin[j]) / stride[j];
        }
        L.Amax = Amax2;
        L.Bmax = Bmax2;

        gr_mpoly_init(A2, ctx);
        gr_mpoly_init(B2, ctx);
        gr_mpoly_init(G2, ctx);
        gr_mpoly_init(Abar2, ctx);
        gr_mpoly_init(Bbar2, ctx);

        status |= _deflate_ui(A2, A, Amin, stride, ctx);
        status |= _deflate_ui(B2, B, Bmin, stride, ctx);
        if (status == GR_SUCCESS)
            status |= core(G2, (Abar != NULL) ? Abar2 : NULL,
                               (Bbar != NULL) ? Bbar2 : NULL, A2, B2, &L, ctx, data);

        /* inflate back: the exponents fit, as G and the cofactors divide
           A and B */
        if (status == GR_SUCCESS)
        {
            int ok1 = 1, ok2 = 1;

            status |= _inflate_ui(&ok, G, G2, Gmin, stride, ctx);
            if (Abar != NULL)
            {
                for (j = 0; j < nvars; j++)
                    s2[j] = Amin[j] - Gmin[j];
                status |= _inflate_ui(&ok1, Abar, Abar2, s2, stride, ctx);
            }
            if (Bbar != NULL)
            {
                for (j = 0; j < nvars; j++)
                    s2[j] = Bmin[j] - Gmin[j];
                status |= _inflate_ui(&ok2, Bbar, Bbar2, s2, stride, ctx);
            }
            FLINT_ASSERT(ok && ok1 && ok2);
            if (!(ok && ok1 && ok2))
                status |= GR_UNABLE;

            /* the leading term may change in a degree order */
            if (mctx->ord != ORD_LEX)
                status |= _canonicalise(G, Abar, Bbar, ctx);
        }

        gr_mpoly_clear(A2, ctx);
        gr_mpoly_clear(B2, ctx);
        gr_mpoly_clear(G2, ctx);
        gr_mpoly_clear(Abar2, ctx);
        gr_mpoly_clear(Bbar2, ctx);
    }

cleanup:
    TMP_END;

    return status;
}

/* repack A into FLINT_BITS, or fail */
static int
_repack_small(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong N = mpoly_words_per_exp(FLINT_BITS, mctx);
    ulong * exps;

    if (A->bits <= FLINT_BITS)
        return 1;

    exps = flint_malloc(N * A->length * sizeof(ulong));
    if (!mpoly_repack_monomials(exps, FLINT_BITS, A->exps, A->bits, A->length, mctx))
    {
        flint_free(exps);
        return 0;
    }

    flint_free(A->exps);
    A->exps = exps;
    A->exps_alloc = N * A->length;
    A->bits = FLINT_BITS;
    return 1;
}

static int _reduce(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data);

/* exponents of more than FLINT_BITS bits: deflate by the common stride
   and each shift, and see whether the results fit */
static int
_gcd_large(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx);
    fmpz * Ashift, * stride, * Bshift, * Bstride, * Gshift;
    gr_mpoly_t A2, B2, G2, Abar2, Bbar2;
    int status = GR_SUCCESS;

    /* the cofactors may be monomials, whatever the exponents */
    if (A->length == B->length)
    {
        int done;

        status = _try_monomial_cofactors(G, Abar, Bbar, &done, A, B, ctx);
        if (status != GR_SUCCESS || done)
            return status;
    }

    Ashift = _fmpz_vec_init(5 * nvars);
    stride = Ashift + nvars;
    Bshift = stride + nvars;
    Bstride = Bshift + nvars;
    Gshift = Bstride + nvars;

    gr_mpoly_init(A2, ctx);
    gr_mpoly_init(B2, ctx);
    gr_mpoly_init(G2, ctx);
    gr_mpoly_init(Abar2, ctx);
    gr_mpoly_init(Bbar2, ctx);

    gr_mpoly_deflation(Ashift, stride, A, ctx);
    gr_mpoly_deflation(Bshift, Bstride, B, ctx);
    for (j = 0; j < nvars; j++)
    {
        fmpz_gcd(stride + j, stride + j, Bstride + j);
        if (fmpz_is_zero(stride + j))
            fmpz_one(stride + j);
        fmpz_set(Gshift + j, fmpz_cmp(Ashift + j, Bshift + j) <= 0 ? Ashift + j : Bshift + j);
    }

    status |= gr_mpoly_deflate(A2, A, Ashift, stride, ctx);
    status |= gr_mpoly_deflate(B2, B, Bshift, stride, ctx);

    if (status == GR_SUCCESS && _repack_small(A2, ctx) && _repack_small(B2, ctx))
        status |= _reduce(G2, (Abar != NULL) ? Abar2 : NULL,
                    (Bbar != NULL) ? Bbar2 : NULL, A2, B2, ctx, core, data);
    else
        status |= GR_UNABLE;

    if (status == GR_SUCCESS)
        status |= _inflate3(G, Abar, Bbar, G2, Abar2, Bbar2,
                                        Gshift, Ashift, Bshift, stride, ctx);

    gr_mpoly_clear(A2, ctx);
    gr_mpoly_clear(B2, ctx);
    gr_mpoly_clear(G2, ctx);
    gr_mpoly_clear(Abar2, ctx);
    gr_mpoly_clear(Bbar2, ctx);
    _fmpz_vec_clear(Ashift, 5 * nvars);

    return status;
}

/* A and B nonzero; no output aliases an input */
static int
_reduce(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data)
{
    if (B->length == 1)
        return _gcd_term(G, Abar, Bbar, A, B, ctx);
    else if (A->length == 1)
        return _gcd_term(G, Bbar, Abar, B, A, ctx);
    else if (A->bits <= FLINT_BITS && B->bits <= FLINT_BITS)
        return _gcd_small(G, Abar, Bbar, A, B, ctx, core, data);
    else
        return _gcd_large(G, Abar, Bbar, A, B, ctx, core, data);
}

/* G = the canonical associate u B, and Bbar = 1/u */
static int
_gcd_with_zero(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
                                    const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_ptr u;
    int status = GR_SUCCESS;

    if (Abar != NULL)
        status |= gr_mpoly_zero(Abar, ctx);

    GR_TMP_INIT(u, cctx);
    status |= gr_mpoly_set(G, B, ctx);
    status |= _canonicalise(G, NULL, NULL, ctx);
    if (Bbar != NULL)
    {
        /* B = G Bbar with Bbar the constant B_0 / G_0 */
        status |= gr_divexact(u, B->coeffs, G->coeffs, cctx);
        status |= gr_mpoly_set_scalar(Bbar, u, ctx);
    }
    GR_TMP_CLEAR(u, cctx);

    return status;
}

int
_gr_mpoly_gcd_cofactors_reduce(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data)
{
    gr_mpoly_t T, TA, TB;
    gr_mpoly_struct * g, * abar, * bbar;
    int alias, status;

    alias = (G == A || G == B || Abar == A || Abar == B || Bbar == A || Bbar == B);

    g = alias ? T : G;
    abar = (Abar == NULL) ? NULL : alias ? TA : Abar;
    bbar = (Bbar == NULL) ? NULL : alias ? TB : Bbar;

    if (alias)
    {
        gr_mpoly_init(T, ctx);
        gr_mpoly_init(TA, ctx);
        gr_mpoly_init(TB, ctx);
    }

    if (A->length == 0 && B->length == 0)
    {
        status = gr_mpoly_zero(g, ctx);
        if (abar != NULL)
            status |= gr_mpoly_zero(abar, ctx);
        if (bbar != NULL)
            status |= gr_mpoly_zero(bbar, ctx);
    }
    else if (A->length == 0)
    {
        status = _gcd_with_zero(g, abar, bbar, B, ctx);
    }
    else if (B->length == 0)
    {
        status = _gcd_with_zero(g, bbar, abar, A, ctx);
    }
    else
    {
        status = _reduce(g, abar, bbar, A, B, ctx, core, data);
    }

    /* a division that should be exact was not: the ring is not what
       the algorithm needs */
    if (status == GR_DOMAIN)
        status = GR_UNABLE;

    if (alias)
    {
        if (status == GR_SUCCESS)
        {
            gr_mpoly_swap(G, T, ctx);
            if (Abar != NULL)
                gr_mpoly_swap(Abar, TA, ctx);
            if (Bbar != NULL)
                gr_mpoly_swap(Bbar, TB, ctx);
        }
        gr_mpoly_clear(T, ctx);
        gr_mpoly_clear(TA, ctx);
        gr_mpoly_clear(TB, ctx);
    }

    return status;
}

/* The subresultant core, for the subresultant functions of the typed
   modules */
static int
_gcd_core_prs(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)
{
    int status;

    (void) data;

    /* the variable as in the former typed subresultant GCDs */
    status = _gcd_core_gcd(G, A, B, L->Alead, L->Blead, L->Atail, L->Btail, ctx);
    if (status == GR_SUCCESS)
        status = _cofactors_by_division(Abar, Bbar, A, B, G, ctx);
    if (status == GR_SUCCESS)
        status = _canonicalise(G, Abar, Bbar, ctx);
    return status;
}

/*
    The core of one algorithm (data points to algo, one of the
    MPOLY_GCD_USE_* bits), with no other algorithm to fall back on:
    GR_UNABLE where it fails.

    - MPOLY_GCD_USE_BROWN: over a field, Brown's dense algorithm (no
      Zippel images); over a finite field with too few points, the same in
      an extension. Over Z, the multimodular algorithm with these images
      modulo each prime.
    - MPOLY_GCD_USE_ZIPPEL: the same with Zippel's images wherever they
      can be taken (after the first image of each level).
    - MPOLY_GCD_USE_ZIPPEL2: over a finite field, Zippel's algorithm with
      bivariate images (in an extension if the field is small); over Z,
      the Berlekamp-Massey algorithm (as fmpz_mpoly_gcd_zippel2 was). In
      two variables, where the images would be the inputs, Brown's.
    - MPOLY_GCD_USE_HENSEL: over a finite field, Hensel lifting from a
      random point (in an extension if the field is small); over Z, the
      multimodular algorithm with such images.
    - MPOLY_GCD_USE_PRS: the subresultants.

    Over Q, the same over Z after clearing denominators.
*/
static int
_gcd_core_forced(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)
{
    unsigned int algo = *(const unsigned int *) data;
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    int status = GR_UNABLE;
    slong j, present = 0;

    if (algo == MPOLY_GCD_USE_PRS)
        return _gcd_core_prs(G, Abar, Bbar, A, B, L, ctx, NULL);

    /* in two variables the bivariate images of Zippel2 would be the
       inputs: Brown's algorithm instead */
    for (j = 0; j < GR_MPOLY_NVARS(ctx); j++)
        present += (L->Amax[j] != 0);
    if (algo == MPOLY_GCD_USE_ZIPPEL2 && present < 3)
        algo = MPOLY_GCD_USE_BROWN;

    if (cctx->which_ring == GR_CTX_FMPZ)
    {
        if (algo == MPOLY_GCD_USE_ZIPPEL2)
            return _gcd_bma_noalias(G, Abar, Bbar, A, B, ctx);
        if (A->bits > FLINT_BITS || B->bits > FLINT_BITS)
            return GR_UNABLE;
        return _gcd_multimod_algo(G, Abar, Bbar, A, B, algo, ctx);
    }

    if (cctx->which_ring == GR_CTX_FMPQ)
        return _gcd_fmpq_via_fmpz(G, Abar, Bbar, A, B, algo, ctx);

    if (!_is_field(ctx))
        return GR_UNABLE;

    if (algo == MPOLY_GCD_USE_BROWN || algo == MPOLY_GCD_USE_ZIPPEL)
    {
        status = _gr_mpoly_gcd_brown_zip(G, Abar, Bbar, A, B, L,
                (algo == MPOLY_GCD_USE_BROWN) ? ZIP_NEVER : ZIP_ALWAYS, ctx);
    }
    else if (algo == MPOLY_GCD_USE_ZIPPEL2)
    {
        if (gr_ctx_is_finite(cctx) != T_TRUE)
            return GR_UNABLE;
        status = _gr_mpoly_gcd_zippel2(G, Abar, Bbar, A, B, ctx);
    }
    else if (algo == MPOLY_GCD_USE_HENSEL)
    {
        if (gr_ctx_is_finite(cctx) != T_TRUE)
            return GR_UNABLE;
        status = _gr_mpoly_gcd_hensel(G, Abar, Bbar, A, B, 0, ctx);
        if (status == GR_SUCCESS)
            status = _canonicalise(G, Abar, Bbar, ctx);
    }
    else
    {
        return GR_UNABLE;
    }

    /* a finite field with too few points: the same in an extension */
    if (status == GR_UNABLE && gr_ctx_is_finite(cctx) == T_TRUE)
    {
        fmpz_t q;
        fmpz_init(q);
        if (gr_ctx_cardinality_fmpz(q, cctx) == GR_SUCCESS)
            status = _gcd_extension_algo(G, Abar, Bbar, A, B, q,
                            algo == MPOLY_GCD_USE_ZIPPEL2, algo, ctx);
        fmpz_clear(q);
    }

    return status;
}

/*
    The GCD by one algorithm, for the algorithm-specific functions: algo a
    single MPOLY_GCD_USE_* bit, as in _gcd_core_forced, after the same
    reductions as the generic GCD; GR_UNABLE where that algorithm fails.
    Any other algo (several bits, MPOLY_GCD_USE_ALL) is the generic GCD.
*/
int
_gr_mpoly_gcd_cofactors_algo(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, unsigned int algo,
        gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);

    if (algo == 0 || (algo & (algo - 1)) != 0)
        return gr_mpoly_gcd_cofactors_generic(G, Abar, Bbar, A, B, ctx);

    if (gr_ctx_is_exact(cctx) != T_TRUE ||
        (gr_ctx_is_field(cctx) != T_TRUE &&
         gr_ctx_is_unique_factorization_domain(cctx) != T_TRUE))
        return GR_UNABLE;

    return _gr_mpoly_gcd_cofactors_reduce(G, Abar, Bbar, A, B, ctx,
                                                _gcd_core_forced, &algo);
}

int
gr_mpoly_gcd_brown(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_cofactors_algo(G, Abar, Bbar, A, B, MPOLY_GCD_USE_BROWN, ctx);
}

int
gr_mpoly_gcd_zippel(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_cofactors_algo(G, Abar, Bbar, A, B, MPOLY_GCD_USE_ZIPPEL, ctx);
}

int
gr_mpoly_gcd_zippel2(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_cofactors_algo(G, Abar, Bbar, A, B, MPOLY_GCD_USE_ZIPPEL2, ctx);
}

int
gr_mpoly_gcd_hensel(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_cofactors_algo(G, Abar, Bbar, A, B, MPOLY_GCD_USE_HENSEL, ctx);
}

int
gr_mpoly_gcd_subresultant(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_cofactors_algo(G, Abar, Bbar, A, B, MPOLY_GCD_USE_PRS, ctx);
}

/* the generic core, for the cores of other modules to fall back on */
int
_gr_mpoly_gcd_core_default(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)
{
    return _gcd_core_generic(G, Abar, Bbar, A, B, L, ctx, data);
}

static int
_gr_mpoly_gcd_rec(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_cofactors_reduce(G, NULL, NULL, A, B, ctx, _gcd_core_generic, NULL);
}

int
gr_mpoly_gcd_cofactors_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);

    /* an exact integral domain with gcds */
    if (gr_ctx_is_exact(cctx) != T_TRUE ||
        (gr_ctx_is_field(cctx) != T_TRUE &&
         gr_ctx_is_unique_factorization_domain(cctx) != T_TRUE))
        return GR_UNABLE;

    return _gr_mpoly_gcd_cofactors_reduce(G, Abar, Bbar, A, B, ctx, _gcd_core_generic, NULL);
}

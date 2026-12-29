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
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/*
    The generic GCD, by recursion on the variables. Each call first does
    the cheap reductions of the typed modules: a gcd with a single term,
    cofactors that are monomials, essential parts (the polynomials divided
    by their monomial contents) without a common variable, a univariate gcd
    (gr_poly_gcd), and a variable of only one essential part (the gcd is
    then a gcd with the content in that variable). What remains is deflated
    to the essential parts and their common stride; after a trial division,
    the gcd is the gcd of the contents with respect to a variable x of
    smallest degree (by recursion) times the primitive part of the
    subresultant pseudo-GCD of the primitive parts with respect to x.

    It works over any exact coefficient ring that is a field or a unique
    factorization domain with gcds (GR_UNABLE otherwise); every result is
    made canonical with gr_mpoly_canonical_associate.
*/

static int _gr_mpoly_gcd_rec(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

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

/* c = the gcd of the contents of the coefficients of A and B */
static int
_coeff_content2(gr_ptr c, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_ptr t;
    int status;

    if (_is_field(ctx))
        return gr_one(c, cctx);

    GR_TMP_INIT(t, cctx);
    status = _gr_vec_content(c, A->coeffs, A->length, cctx);
    if (gr_is_one(c, cctx) != T_TRUE)
    {
        status |= _gr_vec_content(t, B->coeffs, B->length, cctx);
        status |= gr_gcd(c, c, t, cctx);
    }
    GR_TMP_CLEAR(t, cctx);

    return status;
}

/* G = the gcd of the coefficients of A with respect to the variable of the
   univariate form, folded into G (which may start as zero) */
static int
_univar_content(gr_mpoly_t G, const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
{
    slong i;
    int status = GR_SUCCESS;

    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        if (gr_mpoly_is_one(G, ctx) == T_TRUE)
            break;
        status |= _gr_mpoly_gcd_rec(G, G, A->coeffs + i, ctx);
    }

    return status;
}

/* G = c times the monomial with exponents e, made canonical */
static int
_set_term_canonical_ui(gr_mpoly_t G, gr_srcptr c, const ulong * e,
                        flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    int status;

    gr_mpoly_fit_length_reset_bits(G, 1, bits, ctx);
    mpoly_set_monomial_ui(G->exps, e, bits, GR_MPOLY_MCTX(ctx));
    status = gr_set(G->coeffs, c, GR_MPOLY_CCTX(ctx));
    _gr_mpoly_set_length(G, 1, ctx);
    status |= gr_mpoly_canonical_associate(G, NULL, G, ctx);

    return status;
}

/* B is a single term: the gcd is a term, its exponents the minima of the
   exponents and its coefficient the gcd of the coefficient contents */
static int
_gcd_term(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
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

    GR_TMP_INIT(c, cctx);
    gr_mpoly_init(M, ctx);
    e = _fmpz_vec_init(2 * nvars);

    status = _coeff_content(c, A, ctx);
    if (!_is_field(ctx))
        status |= gr_gcd(c, c, B->coeffs, cctx);
    status |= gr_mpoly_monomial_content(M, A, ctx);

    if (status == GR_SUCCESS && M->length != 0)
    {
        mpoly_get_monomial_ffmpz(e, M->exps, M->bits, mctx);
        mpoly_get_monomial_ffmpz(e + nvars, B->exps, B->bits, mctx);
        _fmpz_vec_min_inplace(e, e + nvars, nvars);

        gr_mpoly_fit_length_reset_bits(G, 1, bits, ctx);
        mpoly_set_monomial_ffmpz(G->exps, e, bits, mctx);
        status |= gr_set(G->coeffs, c, cctx);
        _gr_mpoly_set_length(G, 1, ctx);
        status |= gr_mpoly_canonical_associate(G, NULL, G, ctx);
    }
    else if (status == GR_SUCCESS)
    {
        status |= gr_mpoly_zero(G, ctx);
    }

    _fmpz_vec_clear(e, 2 * nvars);
    gr_mpoly_clear(M, ctx);
    GR_TMP_CLEAR(c, cctx);

    return status;
}

/*
    A and B have the same length and the same spread of exponents. Check
    whether A = mA P and B = mB P' for monomials mA, mB and proportional
    P, P'; if so, G is P up to the gcd of the coefficient contents.
*/
static int
_try_monomial_cofactors(gr_mpoly_t G, int * done,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, nvars = mctx->nvars, sz = cctx->sizeof_elem;
    gr_ptr s, t, cA, g;
    fmpz * Abarexps;
    gr_mpoly_t T;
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
        gr_mpoly_init(T, ctx);
        status |= gr_mpoly_set(T, A, ctx);
        mpoly_monomials_shift_right_ffmpz(T->exps, T->bits, T->length,
                                                            Abarexps, mctx);

        if (!_is_field(ctx))
        {
            status |= _gr_vec_content(cA, A->coeffs, A->length, cctx);
            status |= _coeff_content2(g, A, B, ctx);
            status |= _gr_vec_divexact_scalar(T->coeffs, T->coeffs, T->length, cA, cctx);
            status |= _gr_vec_mul_scalar(T->coeffs, T->coeffs, T->length, g, cctx);
        }

        status |= gr_mpoly_canonical_associate(G, NULL, T, ctx);
        gr_mpoly_clear(T, ctx);

        *done = (status == GR_SUCCESS);
    }

    _fmpz_vec_clear(Abarexps, 2 * nvars);

cleanup:
    GR_TMP_CLEAR4(s, t, cA, g, cctx);

    return status;
}

/* the exponent of variable v in each term, for bits <= FLINT_BITS */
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

    for (i = 0; i < A->length; i++)
    {
        ulong k = (_term_var_exp(A, i, off, sh, mask, N) - shift) / s;
        status |= gr_set(GR_ENTRY(a->coeffs, k, sz), GR_ENTRY(A->coeffs, i, sz), cctx);
    }

    _gr_poly_set_length(a, len, cctx);

    return status;
}

/* G = x^e g(x_v^s), e a monomial of bits <= FLINT_BITS, made canonical */
static int
_from_poly(gr_mpoly_t G, const gr_poly_t g, slong v, const ulong * e,
                        ulong s, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, k, N, nvars = mctx->nvars, sz = cctx->sizeof_elem;
    ulong * t;
    int status = GR_SUCCESS;

    t = flint_malloc(nvars * sizeof(ulong));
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
        status |= gr_set(GR_ENTRY(G->coeffs, k, sz), GR_ENTRY(g->coeffs, i, sz), cctx);
        k++;
    }
    _gr_mpoly_set_length(G, k, ctx);

    flint_free(t);

    status |= gr_mpoly_canonical_associate(G, NULL, G, ctx);

    return status;
}

/* ess(A) and ess(B) depend only on x_v: a univariate gcd. Not done (*done
   = 0) where the coefficient ring has no univariate gcd. */
static int
_try_univar(gr_mpoly_t G, int * done, const gr_mpoly_t A, const gr_mpoly_t B,
            slong v, const ulong * Amin, const ulong * Bmin, const ulong * Gmin,
            ulong s, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_poly_t a, b, g;
    int status;

    gr_poly_init(a, cctx);
    gr_poly_init(b, cctx);
    gr_poly_init(g, cctx);

    status = _to_poly(a, A, v, Amin[v], s, ctx);
    status |= _to_poly(b, B, v, Bmin[v], s, ctx);

    if (status == GR_SUCCESS && gr_poly_gcd(g, a, b, cctx) == GR_SUCCESS)
    {
        status |= _from_poly(G, g, v, Gmin, s, FLINT_MIN(A->bits, B->bits), ctx);
        *done = (status == GR_SUCCESS);
    }
    else
    {
        *done = 0;
    }

    gr_poly_clear(a, cctx);
    gr_poly_clear(b, cctx);
    gr_poly_clear(g, cctx);

    return status;
}

/* x_v is in ess(A) but not in ess(B): gcd(A, B) is gcd(B, the content of A
   with respect to x_v) times x_v^min(Amin_v, Bmin_v) */
static int
_gcd_missing_var(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B,
                    slong v, ulong Aminv, ulong Bminv, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_mpoly_univar_t Au;
    gr_mpoly_t T, M;
    ulong * e;
    int status;

    gr_mpoly_univar_init(Au, ctx);
    gr_mpoly_init(T, ctx);
    gr_mpoly_init(M, ctx);

    status = gr_mpoly_to_univar(Au, A, v, ctx);
    status |= gr_mpoly_set(T, B, ctx);
    if (status == GR_SUCCESS)
        status |= _univar_content(T, Au, ctx);

    /* the coefficients of Au are free of x_v, so is T */
    if (status == GR_SUCCESS && FLINT_MIN(Aminv, Bminv) != 0)
    {
        e = flint_calloc(mctx->nvars, sizeof(ulong));
        e[v] = FLINT_MIN(Aminv, Bminv);
        gr_mpoly_fit_length_reset_bits(M, 1, FLINT_MIN(A->bits, B->bits), ctx);
        mpoly_set_monomial_ui(M->exps, e, M->bits, mctx);
        status |= gr_one(M->coeffs, GR_MPOLY_CCTX(ctx));
        _gr_mpoly_set_length(M, 1, ctx);
        status |= gr_mpoly_mul_monomial(T, T, M, ctx);
        flint_free(e);
    }

    if (status == GR_SUCCESS)
        gr_mpoly_swap(G, T, ctx);

    gr_mpoly_univar_clear(Au, ctx);
    gr_mpoly_clear(T, ctx);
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
_gcd_core(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B,
                const slong * Alead, const slong * Blead, gr_mpoly_ctx_t ctx)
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

    FLINT_ASSERT(Adeg[v] > 0 && Bdeg[v] > 0);

    status |= gr_mpoly_to_univar(Au, A, v, ctx);
    status |= gr_mpoly_to_univar(Bu, B, v, ctx);

    /* contents and primitive parts */
    status |= gr_mpoly_zero(cA, ctx);
    status |= gr_mpoly_zero(cB, ctx);
    status |= _univar_content(cA, Au, ctx);
    status |= _univar_content(cB, Bu, ctx);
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
    status |= _univar_content(cB, Gu, ctx);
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

/* exponents of at most FLINT_BITS bits, lengths at least two */
static int
_gcd_small(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong j, nvars = mctx->nvars;
    ulong * Amax, * Amin, * Bmax, * Bmin, * stride, * Gmin;
    slong * Alead, * Blead, * tail;
    slong v_both, v_other, v_A_only, v_B_only;
    int done, need_deflate;
    gr_ptr c;
    int status = GR_SUCCESS;

    FLINT_ASSERT(A->bits <= FLINT_BITS && B->bits <= FLINT_BITS);
    FLINT_ASSERT(A->length > 1 && B->length > 1);

    Amax = flint_malloc(6 * nvars * sizeof(ulong));
    Amin = Amax + nvars;
    Bmax = Amin + nvars;
    Bmin = Bmax + nvars;
    stride = Bmin + nvars;
    Gmin = stride + nvars;
    /* the lead counts are the lengths of the leading coefficients */
    Alead = flint_malloc(3 * nvars * sizeof(slong));
    Blead = Alead + nvars;
    tail = Blead + nvars;

    mpoly_gcd_info_limits(Amax, Amin, Alead, tail,
                                    A->exps, A->bits, A->length, mctx);
    mpoly_gcd_info_limits(Bmax, Bmin, Blead, tail,
                                    B->exps, B->bits, B->length, mctx);

    /* the cofactors may be monomials */
    if (A->length == B->length)
    {
        for (j = 0; j < nvars; j++)
            if (Amax[j] - Amin[j] != Bmax[j] - Bmin[j])
                break;

        if (j == nvars)
        {
            status = _try_monomial_cofactors(G, &done, A, B, ctx);
            if (status != GR_SUCCESS || done)
                goto cleanup;
        }
    }

    mpoly_gcd_info_stride(stride, A->exps, A->bits, A->length, Amax, Amin,
                                  B->exps, B->bits, B->length, Bmax, Bmin, mctx);

    for (j = 0; j < nvars; j++)
        Gmin[j] = FLINT_MIN(Amin[j], Bmin[j]);

    /* a variable of both ess(A) and ess(B) */
    v_both = -1;
    for (j = 0; j < nvars && v_both < 0; j++)
        if (Amax[j] > Amin[j] && Bmax[j] > Bmin[j])
            v_both = j;

    if (v_both < 0)
    {
        /* gcd(ess(A), ess(B)) is a constant */
        GR_TMP_INIT(c, cctx);
        status = _coeff_content2(c, A, B, ctx);
        if (status == GR_SUCCESS)
            status = _set_term_canonical_ui(G, c, Gmin, FLINT_MIN(A->bits, B->bits), ctx);
        GR_TMP_CLEAR(c, cctx);
        goto cleanup;
    }

    /* another variable of ess(A) or ess(B) */
    v_other = -1;
    for (j = 0; j < nvars && v_other < 0; j++)
        if (j != v_both && (Amax[j] > Amin[j] || Bmax[j] > Bmin[j]))
            v_other = j;

    if (v_other < 0)
    {
        status = _try_univar(G, &done, A, B, v_both, Amin, Bmin, Gmin,
                                                        stride[v_both], ctx);
        if (status != GR_SUCCESS || done)
            goto cleanup;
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
        status = _gcd_missing_var(G, A, B, v_A_only, Amin[v_A_only], Bmin[v_A_only], ctx);
        goto cleanup;
    }

    if (v_B_only >= 0)
    {
        status = _gcd_missing_var(G, B, A, v_B_only, Bmin[v_B_only], Amin[v_B_only], ctx);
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

    if (!need_deflate)
    {
        status = _gcd_core(G, A, B, Alead, Blead, ctx);
    }
    else
    {
        fmpz * fs = _fmpz_vec_init(3 * nvars);
        gr_mpoly_t A2, B2, G2;

        gr_mpoly_init(A2, ctx);
        gr_mpoly_init(B2, ctx);
        gr_mpoly_init(G2, ctx);

        for (j = 0; j < nvars; j++)
        {
            fmpz_set_ui(fs + j, stride[j]);
            fmpz_set_ui(fs + nvars + j, Amin[j]);
            fmpz_set_ui(fs + 2 * nvars + j, Bmin[j]);
        }

        status |= gr_mpoly_deflate(A2, A, fs + nvars, fs, ctx);
        status |= gr_mpoly_deflate(B2, B, fs + 2 * nvars, fs, ctx);
        if (status == GR_SUCCESS)
            status |= _gcd_core(G2, A2, B2, Alead, Blead, ctx);

        if (status == GR_SUCCESS)
        {
            for (j = 0; j < nvars; j++)
                fmpz_set_ui(fs + nvars + j, Gmin[j]);
            status |= gr_mpoly_inflate(G, G2, fs + nvars, fs, ctx);
            /* the leading term may change in a degree order */
            if (mctx->ord != ORD_LEX)
                status |= gr_mpoly_canonical_associate(G, NULL, G, ctx);
        }

        gr_mpoly_clear(A2, ctx);
        gr_mpoly_clear(B2, ctx);
        gr_mpoly_clear(G2, ctx);
        _fmpz_vec_clear(fs, 3 * nvars);
    }

cleanup:
    flint_free(Amax);
    flint_free(Alead);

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

/* exponents of more than FLINT_BITS bits: deflate by the common stride
   and each shift, and see whether the results fit */
static int
_gcd_large(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx);
    fmpz * Ashift, * Astride, * Bshift, * Bstride;
    gr_mpoly_t A2, B2, G2;
    int status = GR_SUCCESS;

    Ashift = _fmpz_vec_init(4 * nvars);
    Astride = Ashift + nvars;
    Bshift = Astride + nvars;
    Bstride = Bshift + nvars;

    gr_mpoly_init(A2, ctx);
    gr_mpoly_init(B2, ctx);
    gr_mpoly_init(G2, ctx);

    gr_mpoly_deflation(Ashift, Astride, A, ctx);
    gr_mpoly_deflation(Bshift, Bstride, B, ctx);
    for (j = 0; j < nvars; j++)
    {
        fmpz_gcd(Astride + j, Astride + j, Bstride + j);
        if (fmpz_is_zero(Astride + j))
            fmpz_one(Astride + j);
    }

    status |= gr_mpoly_deflate(A2, A, Ashift, Astride, ctx);
    status |= gr_mpoly_deflate(B2, B, Bshift, Astride, ctx);

    if (status == GR_SUCCESS && _repack_small(A2, ctx) && _repack_small(B2, ctx))
        status |= _gr_mpoly_gcd_rec(G2, A2, B2, ctx);
    else
        status |= GR_UNABLE;

    if (status == GR_SUCCESS)
    {
        _fmpz_vec_min_inplace(Ashift, Bshift, nvars);
        status |= gr_mpoly_inflate(G, G2, Ashift, Astride, ctx);
        if (GR_MPOLY_MCTX(ctx)->ord != ORD_LEX)
            status |= gr_mpoly_canonical_associate(G, NULL, G, ctx);
    }

    gr_mpoly_clear(A2, ctx);
    gr_mpoly_clear(B2, ctx);
    gr_mpoly_clear(G2, ctx);
    _fmpz_vec_clear(Ashift, 4 * nvars);

    return status;
}

static int
_gr_mpoly_gcd_rec(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    int status;

    if (A->length == 0)
        return gr_mpoly_canonical_associate(G, NULL, B, ctx);

    if (B->length == 0)
        return gr_mpoly_canonical_associate(G, NULL, A, ctx);

    if (B->length == 1)
        status = _gcd_term(G, A, B, ctx);
    else if (A->length == 1)
        status = _gcd_term(G, B, A, ctx);
    else if (A->bits <= FLINT_BITS && B->bits <= FLINT_BITS)
        status = _gcd_small(G, A, B, ctx);
    else
        status = _gcd_large(G, A, B, ctx);

    /* a division that should be exact was not: the ring is not what
       the algorithm needs */
    if (status == GR_DOMAIN)
        status = GR_UNABLE;

    return status;
}

int
gr_mpoly_gcd_cofactors_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_mpoly_t T;
    int status;

    /* an exact integral domain with gcds */
    if (gr_ctx_is_exact(cctx) != T_TRUE ||
        (gr_ctx_is_field(cctx) != T_TRUE &&
         gr_ctx_is_unique_factorization_domain(cctx) != T_TRUE))
        return GR_UNABLE;

    gr_mpoly_init(T, ctx);

    status = _gr_mpoly_gcd_rec(T, A, B, ctx);

    if (status == GR_SUCCESS && (Abar != NULL || Bbar != NULL))
    {
        if (T->length == 0)
        {
            /* both zero */
            if (Abar != NULL)
                status |= gr_mpoly_zero(Abar, ctx);
            if (Bbar != NULL)
                status |= gr_mpoly_zero(Bbar, ctx);
        }
        else
        {
            if (Abar != NULL)
                status |= gr_mpoly_divides(Abar, A, T, ctx);
            if (Bbar != NULL)
                status |= gr_mpoly_divides(Bbar, B, T, ctx);
            if (status == GR_DOMAIN)
                status = GR_UNABLE;
        }
    }

    if (status == GR_SUCCESS)
        gr_mpoly_swap(G, T, ctx);

    gr_mpoly_clear(T, ctx);

    return status;
}

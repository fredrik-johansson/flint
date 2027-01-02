/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdlib.h>
#include "ulong_extras.h"
#include "mpn_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_mod.h"
#include "fmpz_mod_poly.h"
#include "fmpz_mod_mpoly_factor.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "n_poly.h"
#include "mpoly.h"
#include "gr_mpoly.h"

/*
    The sparse GCD over Z with Berlekamp-Massey (Hu and Monagan 2016), as
    the typed fmpz_mpolyl_gcd_zippel2: two main variables X, Y (of least
    degree), the others (minor, z) replaced by a Kronecker substitution
    z_k -> y^(K_k) and evaluated at powers of a primitive root w modulo a
    smooth prime p > the Kronecker range.

    With A and B primitive with respect to X, Y (their contents, gcds of
    the coefficients in Z[z], are removed first: cheap when a coefficient
    is a single term) and gamma = gcd(lc_XY(A), lc_XY(B)), the bivariate
    images gcd(A(X, Y, w^(jK)), B(X, Y, w^(jK))) mod p (the generic GCD over
    nmod), made monic and scaled by gamma(w^(jK)), are images of
    H = gamma G / lc(G); the cofactor images (leading coefficients lc(A),
    lc(B)) of lc(G) Abar and lc(G) Bbar. The sequence of each coefficient
    in X, Y is a sum of terms c r^j with r = w^E, E the Kronecker exponent
    of a term: Berlekamp-Massey gives the minimal polynomial, its roots,
    discrete logarithms (Pohlig-Hellman, p - 1 smooth) the exponents, and
    a transposed Vandermonde system the coefficients. The first of H,
    lc(G) Abar, lc(G) Bbar whose sequences stabilise with a leading
    coefficient of the right number of terms, and which agrees with the
    images at a random point, gives the support. Then images modulo
    word-size primes at powers of random points, transposed Vandermonde
    systems on that support (Zippel), and the Chinese remainder theorem
    until the coefficients are stable; the primitive part is checked by
    division, and its leading monomial in X, Y must be the bound from the
    images, which proves it is the GCD of the primitive parts.

    When the Kronecker range for the degrees of A and B does not fit in a
    word, only H is recovered, with its degrees from trivariate images
    (deg G and deg lc(G)); when that does not fit either, the
    Berlekamp-Massey phase is done modulo a larger smooth prime (fmpz_mod),
    the rest stays modulo word-size primes.
*/

#define BMA_MAX_PRIMES 16
#define BMA_MIN_PRIME_BITS (FLINT_BITS == 64 ? 40 : 28)

/* the key of X^i Y^j: (i << half a word) | j, increasing in the lex order
   for i, j <= BMA_KEY_MASK (larger degrees: GR_UNABLE) */
#define BMA_KEY_BITS (FLINT_BITS / 2)
#define BMA_KEY_MASK ((UWORD(1) << BMA_KEY_BITS) - 1)
#define BMA_KEY(i, j) ((((ulong) (i)) << BMA_KEY_BITS) | ((ulong) (j)))
#define BMA_KEY_X(k) (((ulong) (k)) >> BMA_KEY_BITS)
#define BMA_KEY_Y(k) (((ulong) (k)) & BMA_KEY_MASK)
#define BMA_MAX_ZIP_PRIMES 400
#define BMA_MAX_FINAL_FAILS 3
#define ZC(A) ((fmpz *) (A)->coeffs)

/* the leading XY keys expected for the targets G, A / G, B / G (the keys
   subtract componentwise, as lm(A) = lm(G) lm(A / G)) */
#define _SET_EXPECT(expect, bnd, SA, SB) \
    do { \
        (expect)[0] = (bnd); \
        (expect)[1] = (SA)->gkey[0] - (bnd); \
        (expect)[2] = (SB)->gkey[0] - (bnd); \
    } while (0)

static int
_key_cmp(const void * a, const void * b)
{
    ulong x = ((const ulong *) a)[0], y = ((const ulong *) b)[0];
    return (x < y) ? 1 : (x > y) ? -1 : 0;
}

/* a polynomial over Z split into the coefficients in X, Y (groups, keys
   X^i Y^j -> BMA_KEY(i, j) decreasing), minor exponents unpacked */
typedef struct
{
    slong length;
    fmpz * coeffs;
    ulong * minor;      /* length x m */
    ulong * key;
    slong ngroups;
    slong * gstart;     /* ngroups + 1 */
    ulong * gkey;
    ulong * gexp;       /* the bivariate monomial of each group, N2 words */
    /* modulo the current prime */
    ulong * cmod;
    ulong * cur;
    ulong * inc;
}
_bpoly_struct;

typedef struct
{
    slong n, m, X, Y;
    slong * mv;         /* the minor variables */
    ulong * degbound;   /* bounds for the minor degrees of H */
    ulong * maxdeg;     /* the minor degrees of A and B (power tables) */
    ulong * subdeg;     /* Kronecker bases, > degbound */
    ulong * K;          /* Kronecker weights */
    int ntargets;       /* 3: G and the cofactors, 1: G only */
    flint_bitcnt_t bits2;
    slong N2;
    mpoly_ctx_t mctx2;  /* for packing the bivariate monomials */
}
_bma_info_struct;

/* returns 0 if a main degree is too large */
static int
_bpoly_init(_bpoly_struct * S, const gr_mpoly_t A, const _bma_info_struct * I,
                                                        gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, k, n = I->n, m = I->m, N = mpoly_words_per_exp(A->bits, mctx);
    ulong * e, * pairs, ex[2];
    int ok = 1;

    S->length = A->length;
    S->coeffs = _fmpz_vec_init(A->length);
    S->minor = flint_malloc((A->length * m + 1) * sizeof(ulong));
    S->key = flint_malloc(A->length * sizeof(ulong));
    S->gstart = flint_malloc((A->length + 1) * sizeof(slong));
    S->gkey = flint_malloc(A->length * sizeof(ulong));
    S->gexp = flint_malloc(A->length * I->N2 * sizeof(ulong));
    S->cmod = flint_malloc(3 * A->length * sizeof(ulong));
    S->cur = S->cmod + A->length;
    S->inc = S->cur + A->length;

    e = flint_malloc(n * sizeof(ulong));
    pairs = flint_malloc(2 * A->length * sizeof(ulong));
    for (i = 0; i < A->length; i++)
    {
        mpoly_get_monomial_ui(e, A->exps + N * i, A->bits, mctx);
        if (e[I->X] > BMA_KEY_MASK || e[I->Y] > BMA_KEY_MASK)
            ok = 0;
        pairs[2 * i] = BMA_KEY(e[I->X], e[I->Y]);
        pairs[2 * i + 1] = i;
    }
    qsort(pairs, A->length, 2 * sizeof(ulong), _key_cmp);

    S->ngroups = 0;
    for (i = 0; i < A->length; i++)
    {
        slong t = pairs[2 * i + 1];
        mpoly_get_monomial_ui(e, A->exps + N * t, A->bits, mctx);
        fmpz_set(S->coeffs + i, ZC(A) + t);
        for (k = 0; k < m; k++)
            S->minor[m * i + k] = e[I->mv[k]];
        S->key[i] = pairs[2 * i];
        if (i == 0 || S->key[i] != S->key[i - 1])
        {
            S->gstart[S->ngroups] = i;
            S->gkey[S->ngroups] = S->key[i];
            ex[0] = BMA_KEY_X(S->key[i]);
            ex[1] = BMA_KEY_Y(S->key[i]);
            if (ok)
                mpoly_set_monomial_ui(S->gexp + I->N2 * S->ngroups, ex, I->bits2, I->mctx2);
            S->ngroups++;
        }
    }
    S->gstart[S->ngroups] = A->length;

    flint_free(pairs);
    flint_free(e);
    return ok;
}

static void
_bpoly_clear(_bpoly_struct * S)
{
    _fmpz_vec_clear(S->coeffs, S->length);
    flint_free(S->minor);
    flint_free(S->key);
    flint_free(S->gstart);
    flint_free(S->gkey);
    flint_free(S->gexp);
    flint_free(S->cmod);
}

static void
_bpoly_set_prime(_bpoly_struct * S, nmod_t mod)
{
    slong i;
    for (i = 0; i < S->length; i++)
        S->cmod[i] = fmpz_get_nmod(S->coeffs + i, mod);
}

/* out[t] = prod_k pw[k][e_tk] */
static void
_monomials(ulong * out, const ulong * minor, slong len, slong m,
                                        ulong * const * pw, nmod_t mod)
{
    slong i, k;
    for (i = 0; i < len; i++)
    {
        ulong r = 1;
        for (k = 0; k < m; k++)
        {
            ulong d = minor[m * i + k];
            if (d != 0)
                r = nmod_mul(r, pw[k][d], mod);
        }
        out[i] = r;
    }
}

/* cur = inc = the monomials at the powers pw */
static void
_bpoly_start(_bpoly_struct * S, slong m, ulong * const * pw, nmod_t mod)
{
    _monomials(S->inc, S->minor, S->length, m, pw, mod);
    flint_mpn_copyi(S->cur, S->inc, S->length);
}

static void
_bpoly_step(_bpoly_struct * S, nmod_t mod)
{
    _nmod_vec_mul(S->cur, S->cur, S->inc, S->length, mod);
}

/* sum_t c_t val_t over the terms i0 <= t < i1 */
static ulong
_dot(const ulong * c, const ulong * val, slong i0, slong i1, nmod_t mod)
{
    ulong p1, p0, V0 = 0, V1 = 0, V2 = 0, V;
    slong t;
    for (t = i0; t < i1; t++)
    {
        umul_ppmm(p1, p0, c[t], val[t]);
        add_sssaaaaaa(V2, V1, V0, V2, V1, V0, 0, p1, p0);
    }
    NMOD_RED3(V, V2, V1, V0, mod);
    return V;
}

/* P = the bivariate image (zero coefficients dropped) for the values val */
static void
_bpoly_image(gr_mpoly_t P, const _bpoly_struct * S, const ulong * val,
                        nmod_t mod, const _bma_info_struct * I, gr_mpoly_ctx_t ctx2)
{
    slong g, k = 0, N2 = I->N2;
    ulong * c;

    gr_mpoly_fit_length_reset_bits(P, S->ngroups, I->bits2, ctx2);
    c = P->coeffs;
    for (g = 0; g < S->ngroups; g++)
    {
        ulong v = _dot(S->cmod, val, S->gstart[g], S->gstart[g + 1], mod);
        if (v == 0)
            continue;
        c[k] = v;
        mpoly_monomial_set(P->exps + N2 * k, S->gexp + N2 * g, N2);
        k++;
    }
    _gr_mpoly_set_length(P, k, ctx2);
}

static ulong
_lead_key(const gr_mpoly_t P, const _bma_info_struct * I)
{
    ulong e[2];
    if (P->length == 0)
        return UWORD_MAX;
    mpoly_get_monomial_ui(e, P->exps, P->bits, I->mctx2);
    return BMA_KEY(e[0], e[1]);
}

/* Berlekamp-Massey for each coefficient in X, Y */
typedef struct
{
    slong length;
    slong alloc;
    ulong * keys;
    nmod_berlekamp_massey_struct * bma;
    slong pointcount;
    ulong p;
}
_bma_list_struct;

static void
_bma_list_init(_bma_list_struct * L, ulong p)
{
    L->length = L->alloc = L->pointcount = 0;
    L->keys = NULL;
    L->bma = NULL;
    L->p = p;
}

static void
_bma_list_clear(_bma_list_struct * L)
{
    slong i;
    for (i = 0; i < L->alloc; i++)
        nmod_berlekamp_massey_clear(L->bma + i);
    flint_free(L->keys);
    flint_free(L->bma);
}

static void
_bma_list_reset(_bma_list_struct * L, ulong p)
{
    slong i;
    if (p != L->p)
        for (i = 0; i < L->alloc; i++)
            nmod_berlekamp_massey_set_prime(L->bma + i, p);
    L->p = p;
    L->length = L->pointcount = 0;
}

static void
_bma_list_fit(_bma_list_struct * L, slong len)
{
    slong i, new_alloc = FLINT_MAX(len, L->alloc + L->alloc / 2 + 4);
    if (len <= L->alloc)
        return;
    L->keys = flint_realloc(L->keys, new_alloc * sizeof(ulong));
    L->bma = flint_realloc(L->bma, new_alloc * sizeof(nmod_berlekamp_massey_struct));
    for (i = L->alloc; i < new_alloc; i++)
        nmod_berlekamp_massey_init(L->bma + i, L->p);
    L->alloc = new_alloc;
}

/* the point P (bivariate, keys decreasing) added to the sequences */
static void
_bma_list_add(_bma_list_struct * L, const gr_mpoly_t P, const _bma_info_struct * I)
{
    slong i = 0, j = 0, l;
    ulong e[2], key = 0;
    const ulong * c = P->coeffs;

    _bma_list_fit(L, L->length + P->length + 1);

    if (j < P->length)
    {
        mpoly_get_monomial_ui(e, P->exps, P->bits, I->mctx2);
        key = BMA_KEY(e[0], e[1]);
    }

    while (i < L->length || j < P->length)
    {
        if (i < L->length && j < P->length && L->keys[i] == key)
        {
            nmod_berlekamp_massey_add_point(L->bma + i, c[j]);
            i++;
            j++;
        }
        else if (i < L->length && (j >= P->length || L->keys[i] > key))
        {
            nmod_berlekamp_massey_add_zeros(L->bma + i, 1);
            i++;
            continue;
        }
        else
        {
            /* a new sequence, zero at the earlier points */
            nmod_berlekamp_massey_struct t = L->bma[L->length];
            for (l = L->length; l > i; l--)
            {
                L->bma[l] = L->bma[l - 1];
                L->keys[l] = L->keys[l - 1];
            }
            L->bma[i] = t;
            L->keys[i] = key;
            L->length++;
            nmod_berlekamp_massey_start_over(L->bma + i);
            nmod_berlekamp_massey_add_zeros(L->bma + i, L->pointcount);
            nmod_berlekamp_massey_add_point(L->bma + i, c[j]);
            i++;
            j++;
        }

        if (j < P->length)
        {
            mpoly_get_monomial_ui(e, P->exps + mpoly_words_per_exp(P->bits, I->mctx2) * j, P->bits, I->mctx2);
            key = BMA_KEY(e[0], e[1]);
        }
    }

    L->pointcount++;
}

/* whether the sequences can give the polynomial: the leading one of the
   right key and length, each determined by the points (2 t + 2 <= count) */
static int
_bma_list_plausible(const _bma_list_struct * L, ulong key, slong lclen)
{
    slong i;
    if (L->length == 0 || L->keys[0] != key ||
        nmod_poly_degree(L->bma[0].V1) != lclen)
        return 0;
    for (i = 0; i < L->length; i++)
        if (2 * nmod_poly_degree(L->bma[i].V1) + 2 > L->pointcount)
            return 0;
    return 1;
}

/* whether some sequence changed */
static int
_bma_list_reduce(_bma_list_struct * L)
{
    slong i;
    int changed = 0;
    for (i = 0; i < L->length; i++)
        changed |= nmod_berlekamp_massey_reduce(L->bma + i);
    return changed;
}

/* a polynomial over Z/p (or Z) on a known support: groups by key */
typedef struct
{
    slong length;
    slong alloc;
    ulong * minor;      /* length x m */
    ulong * cmod;       /* coefficients modulo p */
    fmpz * coeffs;      /* by CRT */
    slong ngroups;
    slong * gstart;
    ulong * gkey;
}
_hpoly_struct;

static void
_hpoly_init(_hpoly_struct * H)
{
    H->length = H->alloc = H->ngroups = 0;
    H->minor = NULL;
    H->cmod = NULL;
    H->coeffs = NULL;
    H->gstart = flint_malloc(sizeof(slong));
    H->gkey = NULL;
}

static void
_hpoly_clear(_hpoly_struct * H)
{
    if (H->coeffs != NULL)
        _fmpz_vec_clear(H->coeffs, H->alloc);
    flint_free(H->minor);
    flint_free(H->cmod);
    flint_free(H->gstart);
    flint_free(H->gkey);
}

/*
    H = the polynomial modulo p from the sequences of L (the points
    w^(shift + j)), exponents by the discrete logarithms (dlog) and the
    Kronecker bases; returns 0 if some sequence does not give one.
*/
static int
_bma_get(_hpoly_struct * H, _bma_list_struct * L, ulong shift,
            const nmod_discrete_log_pohlig_hellman_t dlog,
            const _bma_info_struct * I, nmod_t mod)
{
    slong i, j, k, m = I->m, total = 0;
    ulong * roots, * scratch;
    int ok = 1;

    for (i = 0; i < L->length; i++)
        total += nmod_poly_degree(L->bma[i].V1);

    if (H->coeffs != NULL)
        _fmpz_vec_clear(H->coeffs, H->alloc);
    H->alloc = FLINT_MAX(total, 1);
    H->coeffs = _fmpz_vec_init(H->alloc);
    H->minor = flint_realloc(H->minor, (H->alloc * m + 1) * sizeof(ulong));
    H->cmod = flint_realloc(H->cmod, H->alloc * sizeof(ulong));
    H->gstart = flint_realloc(H->gstart, (L->length + 1) * sizeof(slong));
    H->gkey = flint_realloc(H->gkey, (L->length + 1) * sizeof(ulong));
    H->length = 0;
    H->ngroups = 0;

    roots = flint_malloc((total + 1) * sizeof(ulong));
    scratch = flint_malloc((total + 1) * sizeof(ulong));

    for (i = 0; i < L->length && ok; i++)
    {
        nmod_berlekamp_massey_struct * B = L->bma + i;
        slong t = nmod_poly_degree(B->V1);
        ulong * c = H->cmod + H->length;

        if (t < 1 || nmod_berlekamp_massey_point_count(B) < t ||
            !nmod_poly_find_distinct_nonzero_roots(roots, B->V1))
        {
            ok = 0;
            break;
        }

        /* the values are sum c r^(shift + j) = sum (c r^(shift - 1)) r^(j + 1) */
        if (_nmod_zip_vand_solve(c, roots, t, nmod_berlekamp_massey_points(B),
                nmod_berlekamp_massey_point_count(B), B->V1->coeffs, scratch, mod) < 1)
        {
            ok = 0;
            break;
        }

        H->gstart[H->ngroups] = H->length;
        H->gkey[H->ngroups] = L->keys[i];
        H->ngroups++;

        for (j = 0; j < t && ok; j++)
        {
            ulong E, r;

            r = nmod_pow_ui(nmod_inv(roots[j], mod), shift - 1, mod);
            c[j] = nmod_mul(c[j], r, mod);
            if (c[j] == 0)
            {
                ok = 0;
                break;
            }

            E = nmod_discrete_log_pohlig_hellman_run(dlog, roots[j]);
            for (k = m - 1; k >= 0; k--)
            {
                ulong d = E % I->subdeg[k];
                E = E / I->subdeg[k];
                if (d > I->degbound[k])
                    ok = 0;
                H->minor[m * (H->length + j) + k] = d;
            }
            if (E != 0)
                ok = 0;
        }
        H->length += t;
    }
    H->gstart[H->ngroups] = H->length;

    flint_free(roots);
    flint_free(scratch);
    return ok;
}

/* P = H modulo p at the monomial values val (for H->cmod) */
static void
_hpoly_image(gr_mpoly_t P, const _hpoly_struct * H, const ulong * val,
                        nmod_t mod, const _bma_info_struct * I, gr_mpoly_ctx_t ctx2)
{
    slong g, k = 0, N2 = I->N2;
    ulong ex[2], * c;

    gr_mpoly_fit_length_reset_bits(P, H->ngroups, I->bits2, ctx2);
    c = P->coeffs;
    for (g = 0; g < H->ngroups; g++)
    {
        ulong v = _dot(H->cmod, val, H->gstart[g], H->gstart[g + 1], mod);
        if (v == 0)
            continue;
        c[k] = v;
        ex[0] = BMA_KEY_X(H->gkey[g]);
        ex[1] = BMA_KEY_Y(H->gkey[g]);
        mpoly_set_monomial_ui(P->exps + N2 * k, ex, I->bits2, I->mctx2);
        k++;
    }
    _gr_mpoly_set_length(P, k, ctx2);
}

/* the images at one point (values in the cur of A, B, the sigmas): G
   scaled by sigma[0], or the cofactors; returns 0 if a leading
   coefficient vanished or the gcd failed */
static int
_images(gr_mpoly_t Ai, gr_mpoly_t Bi, gr_mpoly_t Gi, gr_mpoly_t Abi, gr_mpoly_t Bbi,
            const _bpoly_struct * SA, const _bpoly_struct * SB,
            const ulong * Aval, const ulong * Bval, ulong gamma_val,
            nmod_t mod, const _bma_info_struct * I, gr_mpoly_ctx_t ctx2)
{
    _bpoly_image(Ai, SA, Aval, mod, I, ctx2);
    _bpoly_image(Bi, SB, Bval, mod, I, ctx2);
    if (Ai->length == 0 || Bi->length == 0 ||
        _lead_key(Ai, I) != SA->gkey[0] || _lead_key(Bi, I) != SB->gkey[0] ||
        gamma_val == 0)
        return 0;
    if (gr_mpoly_gcd_cofactors_generic(Gi, Abi, Bbi, Ai, Bi, ctx2) != GR_SUCCESS)
        return 0;
    _nmod_vec_scalar_mul_nmod(Gi->coeffs, Gi->coeffs, Gi->length, gamma_val, mod);
    return 1;
}

/* the sum of the coefficients times the values, all terms */
static ulong
_bpoly_value(const _bpoly_struct * S, const ulong * val, nmod_t mod)
{
    return _dot(S->cmod, val, 0, S->length, mod);
}

/* the XY-content of the polynomial split as S (a gcd of polynomials in z, canonical): of a single
   term with the monomial content when a coefficient is a term */
static int
_xy_content(gr_mpoly_t c, const _bpoly_struct * S,
                            const _bma_info_struct * I, gr_mpoly_ctx_t ctx)
{
    slong g, i, k, n = I->n, m = I->m;
    int single = 0, status = GR_SUCCESS;
    ulong * e;

    for (g = 0; g < S->ngroups && !single; g++)
        single = (S->gstart[g + 1] - S->gstart[g] == 1);

    e = flint_calloc(n, sizeof(ulong));

    if (single)
    {
        fmpz_t d;
        fmpz_init(d);
        _fmpz_vec_content(d, S->coeffs, S->length);
        for (k = 0; k < m; k++)
        {
            ulong mn = UWORD_MAX;
            for (i = 0; i < S->length; i++)
                mn = FLINT_MIN(mn, S->minor[m * i + k]);
            e[I->mv[k]] = mn;
        }
        status |= gr_mpoly_zero(c, ctx);
        status |= gr_mpoly_push_term_scalar_ui(c, d, e, ctx);
        fmpz_clear(d);
    }
    else
    {
        /* chained gcds of the coefficients, the shortest first */
        gr_mpoly_t T;
        slong * order = flint_malloc(S->ngroups * sizeof(slong));
        slong j;

        for (g = 0; g < S->ngroups; g++)
            order[g] = g;
        for (g = 1; g < S->ngroups; g++)
            for (j = g; j > 0 && S->gstart[order[j] + 1] - S->gstart[order[j]] <
                    S->gstart[order[j - 1] + 1] - S->gstart[order[j - 1]]; j--)
                FLINT_SWAP(slong, order[j], order[j - 1]);

        gr_mpoly_init(T, ctx);
        status |= gr_mpoly_zero(c, ctx);
        for (j = 0; j < S->ngroups && status == GR_SUCCESS; j++)
        {
            g = order[j];
            status |= gr_mpoly_zero(T, ctx);
            for (i = S->gstart[g]; i < S->gstart[g + 1]; i++)
            {
                for (k = 0; k < m; k++)
                    e[I->mv[k]] = S->minor[m * i + k];
                status |= gr_mpoly_push_term_scalar_ui(T, S->coeffs + i, e, ctx);
            }
            gr_mpoly_sort_terms(T, ctx);
            status |= gr_mpoly_gcd_cofactors_generic(c, NULL, NULL, c, T, ctx);
            if (gr_mpoly_is_one(c, ctx) == T_TRUE)
                break;
        }
        gr_mpoly_clear(T, ctx);
        flint_free(order);
    }

    flint_free(e);
    return status;
}

/* L = the coefficient of the leading XY monomial (a polynomial in z) */
static int
_lead_coeff(gr_mpoly_t L, const _bpoly_struct * S, const _bma_info_struct * I,
                                                            gr_mpoly_ctx_t ctx)
{
    slong i, k, m = I->m;
    ulong * e = flint_calloc(I->n, sizeof(ulong));
    int status = gr_mpoly_zero(L, ctx);

    for (i = S->gstart[0]; i < S->gstart[1]; i++)
    {
        for (k = 0; k < m; k++)
            e[I->mv[k]] = S->minor[m * i + k];
        status |= gr_mpoly_push_term_scalar_ui(L, S->coeffs + i, e, ctx);
    }
    gr_mpoly_sort_terms(L, ctx);
    flint_free(e);
    return status;
}

/* the gcd of two polynomials in z (the generic version, which is quick
   when one is a term) */
static int
_z_gcd(gr_mpoly_t g, const gr_mpoly_t a, const gr_mpoly_t b, gr_mpoly_ctx_t ctx)
{
    return gr_mpoly_gcd_cofactors_generic(g, NULL, NULL, a, b, ctx);
}

/* the largest XY key of a polynomial of ctx */
static ulong
_max_key(const gr_mpoly_t P, const _bma_info_struct * I, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, N = mpoly_words_per_exp(P->bits, mctx);
    ulong * e = flint_malloc(I->n * sizeof(ulong)), r = 0;

    for (i = 0; i < P->length; i++)
    {
        mpoly_get_monomial_ui(e, P->exps + N * i, P->bits, mctx);
        r = FLINT_MAX(r, BMA_KEY(e[I->X], e[I->Y]));
    }
    flint_free(e);
    return r;
}

/* the power tables pw[k][d] = x_k^d, d <= maxdeg[k] */
static void
_powers(ulong ** pw, const ulong * x, const _bma_info_struct * I, nmod_t mod)
{
    slong k, d;
    for (k = 0; k < I->m; k++)
    {
        pw[k][0] = 1;
        for (d = 1; d <= (slong) I->maxdeg[k]; d++)
            pw[k][d] = nmod_mul(pw[k][d - 1], x[k], mod);
    }
}

/*
    From H (with CRT coefficients, support known): the GCD of the
    primitive parts Ap, Bp. Returns 1 with Gp and the cofactors if it is
    proven, else 0.
*/
static int
_finalize(gr_mpoly_t Gp, gr_mpoly_t QA, gr_mpoly_t QB, const _hpoly_struct * H,
            int target, const gr_mpoly_t sigma, ulong bound,
            const gr_mpoly_t Ap, const gr_mpoly_t Bp, const _bma_info_struct * I,
            gr_mpoly_ctx_t ctx)
{
    slong g, i, k, m = I->m;
    ulong * e = flint_calloc(I->n, sizeof(ulong));
    gr_mpoly_t T, c, Z;
    int ok = 0, status = GR_SUCCESS;

    gr_mpoly_init(T, ctx);
    gr_mpoly_init(c, ctx);
    gr_mpoly_init(Z, ctx);

    for (g = 0; g < H->ngroups; g++)
    {
        for (i = H->gstart[g]; i < H->gstart[g + 1]; i++)
        {
            if (fmpz_is_zero(H->coeffs + i))
                continue;
            for (k = 0; k < m; k++)
                e[I->mv[k]] = H->minor[m * i + k];
            e[I->X] = BMA_KEY_X(H->gkey[g]);
            e[I->Y] = BMA_KEY_Y(H->gkey[g]);
            status |= gr_mpoly_push_term_scalar_ui(T, H->coeffs + i, e, ctx);
        }
    }
    gr_mpoly_sort_terms(T, ctx);
    if (status != GR_SUCCESS || T->length == 0)
        goto cleanup;

    /* the content in Z[z], a divisor of sigma (the leading coefficient) */
    if (gr_mpoly_is_one(sigma, ctx) != T_TRUE)
    {
        status |= gr_mpoly_set(c, sigma, ctx);
        for (g = 0; g < H->ngroups && status == GR_SUCCESS &&
                    gr_mpoly_is_one(c, ctx) != T_TRUE; g++)
        {
            status |= gr_mpoly_zero(Z, ctx);
            for (k = 0; k < I->n; k++)
                e[k] = 0;
            for (i = H->gstart[g]; i < H->gstart[g + 1]; i++)
            {
                if (fmpz_is_zero(H->coeffs + i))
                    continue;
                for (k = 0; k < m; k++)
                    e[I->mv[k]] = H->minor[m * i + k];
                status |= gr_mpoly_push_term_scalar_ui(Z, H->coeffs + i, e, ctx);
            }
            gr_mpoly_sort_terms(Z, ctx);
            if (Z->length > 0)
                status |= _z_gcd(c, c, Z, ctx);
        }
        if (status != GR_SUCCESS)
            goto cleanup;
        if (gr_mpoly_is_one(c, ctx) != T_TRUE &&
            gr_mpoly_divides(T, T, c, ctx) != GR_SUCCESS)
            goto cleanup;
    }
    else
    {
        /* the integer content */
        fmpz_t d;
        fmpz_init(d);
        _fmpz_vec_content(d, ZC(T), T->length);
        if (!fmpz_is_one(d))
            _fmpz_vec_scalar_divexact_fmpz(ZC(T), ZC(T), T->length, d);
        fmpz_clear(d);
    }

    if (target == 0)
    {
        if (gr_mpoly_divides(QA, Ap, T, ctx) != GR_SUCCESS ||
            gr_mpoly_divides(QB, Bp, T, ctx) != GR_SUCCESS)
            goto cleanup;
        gr_mpoly_swap(Gp, T, ctx);
    }
    else
    {
        if (gr_mpoly_divides(Gp, (target == 1) ? Ap : Bp, T, ctx) != GR_SUCCESS ||
            gr_mpoly_divides((target == 1) ? QB : QA, (target == 1) ? Bp : Ap, Gp, ctx) != GR_SUCCESS)
            goto cleanup;
        gr_mpoly_swap((target == 1) ? QA : QB, T, ctx);
    }

    /* the leading monomial in X, Y is the bound: Gp is the gcd */
    ok = (_max_key(Gp, I, ctx) == bound);

cleanup:
    gr_mpoly_clear(T, ctx);
    gr_mpoly_clear(c, ctx);
    gr_mpoly_clear(Z, ctx);
    flint_free(e);
    return ok;
}

/* the multiprecision path: a smooth prime beyond a word */

typedef struct
{
    slong length;
    slong alloc;
    ulong * keys;
    fmpz_mod_berlekamp_massey_struct * bma;
    slong pointcount;
}
_bma_list_mp_struct;

static void
_bma_list_mp_clear(_bma_list_mp_struct * L, const fmpz_mod_ctx_t fctx)
{
    slong i;
    for (i = 0; i < L->alloc; i++)
        fmpz_mod_berlekamp_massey_clear(L->bma + i, fctx);
    flint_free(L->keys);
    flint_free(L->bma);
}

static void
_bma_list_mp_add(_bma_list_mp_struct * L, const gr_mpoly_t P,
                    const _bma_info_struct * I, const fmpz_mod_ctx_t fctx)
{
    slong i = 0, j = 0, l, NP = mpoly_words_per_exp(P->bits, I->mctx2);
    ulong e[2], key = 0;
    const fmpz * c = P->coeffs;

    if (L->length + P->length + 1 > L->alloc)
    {
        slong new_alloc = FLINT_MAX(L->length + P->length + 1, 2 * L->alloc);
        L->keys = flint_realloc(L->keys, new_alloc * sizeof(ulong));
        L->bma = flint_realloc(L->bma, new_alloc * sizeof(fmpz_mod_berlekamp_massey_struct));
        for (l = L->alloc; l < new_alloc; l++)
            fmpz_mod_berlekamp_massey_init(L->bma + l, fctx);
        L->alloc = new_alloc;
    }

    if (j < P->length)
    {
        mpoly_get_monomial_ui(e, P->exps, P->bits, I->mctx2);
        key = BMA_KEY(e[0], e[1]);
    }

    while (i < L->length || j < P->length)
    {
        if (i < L->length && j < P->length && L->keys[i] == key)
        {
            fmpz_mod_berlekamp_massey_add_point(L->bma + i, c + j, fctx);
            i++;
            j++;
        }
        else if (i < L->length && (j >= P->length || L->keys[i] > key))
        {
            fmpz_mod_berlekamp_massey_add_zeros(L->bma + i, 1, fctx);
            i++;
            continue;
        }
        else
        {
            fmpz_mod_berlekamp_massey_struct t = L->bma[L->length];
            for (l = L->length; l > i; l--)
            {
                L->bma[l] = L->bma[l - 1];
                L->keys[l] = L->keys[l - 1];
            }
            L->bma[i] = t;
            L->keys[i] = key;
            L->length++;
            fmpz_mod_berlekamp_massey_start_over(L->bma + i, fctx);
            fmpz_mod_berlekamp_massey_add_zeros(L->bma + i, L->pointcount, fctx);
            fmpz_mod_berlekamp_massey_add_point(L->bma + i, c + j, fctx);
            i++;
            j++;
        }

        if (j < P->length)
        {
            mpoly_get_monomial_ui(e, P->exps + NP * j, P->bits, I->mctx2);
            key = BMA_KEY(e[0], e[1]);
        }
    }

    L->pointcount++;
}

/* out[t] = prod_k pw[k][e_tk] mod p */
static void
_monomials_mp(fmpz * out, const ulong * minor, slong len, slong m,
                                fmpz * const * pw, const fmpz_mod_ctx_t fctx)
{
    slong i, k;
    for (i = 0; i < len; i++)
    {
        fmpz_one(out + i);
        for (k = 0; k < m; k++)
            if (minor[m * i + k] != 0)
                fmpz_mod_mul(out + i, out + i, pw[k] + minor[m * i + k], fctx);
    }
}

static void
_powers_mp(fmpz ** pw, const fmpz * x, const _bma_info_struct * I,
                                                const fmpz_mod_ctx_t fctx)
{
    slong k, d;
    for (k = 0; k < I->m; k++)
    {
        fmpz_one(pw[k]);
        for (d = 1; d <= (slong) I->maxdeg[k]; d++)
            fmpz_mod_mul(pw[k] + d, pw[k] + d - 1, x + k, fctx);
    }
}

/* the image of S (coefficients cm mod p) at the values val, groups by key
   (ngroups, gstart, gkey as in the structures) */
static void
_image_mp(gr_mpoly_t P, const fmpz * cm, const fmpz * val, slong ngroups,
            const slong * gstart, const ulong * gkey, const _bma_info_struct * I,
            const fmpz_mod_ctx_t fctx, gr_mpoly_ctx_t ctx2)
{
    slong g, t, k = 0, N2 = I->N2;
    ulong ex[2];
    fmpz * c;
    fmpz_t v, u;

    fmpz_init(v);
    fmpz_init(u);
    gr_mpoly_fit_length_reset_bits(P, ngroups, I->bits2, ctx2);
    c = P->coeffs;
    for (g = 0; g < ngroups; g++)
    {
        fmpz_zero(v);
        for (t = gstart[g]; t < gstart[g + 1]; t++)
        {
            fmpz_mod_mul(u, cm + t, val + t, fctx);
            fmpz_mod_add(v, v, u, fctx);
        }
        if (fmpz_is_zero(v))
            continue;
        fmpz_swap(c + k, v);
        ex[0] = BMA_KEY_X(gkey[g]);
        ex[1] = BMA_KEY_Y(gkey[g]);
        mpoly_set_monomial_ui(P->exps + N2 * k, ex, I->bits2, I->mctx2);
        k++;
    }
    _gr_mpoly_set_length(P, k, ctx2);
    fmpz_clear(v);
    fmpz_clear(u);
}

/* the images at a point (values aval, bval, gamma value gv): 0 if a
   leading coefficient vanished or the gcd failed */
static int
_images_mp(gr_mpoly_t Ai, gr_mpoly_t Bi, gr_mpoly_t Gi, gr_mpoly_t Abi, gr_mpoly_t Bbi,
            const _bpoly_struct * SA, const _bpoly_struct * SB,
            const fmpz * acm, const fmpz * bcm, const fmpz * aval, const fmpz * bval,
            const fmpz_t gv, const _bma_info_struct * I, const fmpz_mod_ctx_t fctx,
            gr_mpoly_ctx_t ctx2)
{
    slong i;
    _image_mp(Ai, acm, aval, SA->ngroups, SA->gstart, SA->gkey, I, fctx, ctx2);
    _image_mp(Bi, bcm, bval, SB->ngroups, SB->gstart, SB->gkey, I, fctx, ctx2);
    if (Ai->length == 0 || Bi->length == 0 || fmpz_is_zero(gv) ||
        _lead_key(Ai, I) != SA->gkey[0] || _lead_key(Bi, I) != SB->gkey[0])
        return 0;
    if (gr_mpoly_gcd_cofactors_generic(Gi, Abi, Bbi, Ai, Bi, ctx2) != GR_SUCCESS)
        return 0;
    for (i = 0; i < Gi->length; i++)
        fmpz_mod_mul(((fmpz *) Gi->coeffs) + i, ((fmpz *) Gi->coeffs) + i, gv, fctx);
    return 1;
}

static void
_value_mp(fmpz_t r, const fmpz * cm, const fmpz * val, slong len, const fmpz_mod_ctx_t fctx)
{
    slong i;
    fmpz_t u;
    fmpz_init(u);
    fmpz_zero(r);
    for (i = 0; i < len; i++)
    {
        fmpz_mod_mul(u, cm + i, val + i, fctx);
        fmpz_mod_add(r, r, u, fctx);
    }
    fmpz_clear(u);
}

/* H from the sequences (points w^(shift + j)); coefficients symmetric */
static int
_bma_get_mp(_hpoly_struct * H, _bma_list_mp_struct * L, ulong shift,
            const fmpz_mod_discrete_log_pohlig_hellman_t dlog,
            const _bma_info_struct * I, const fmpz_mod_ctx_t fctx)
{
    slong i, j, k, m = I->m, total = 0;
    fmpz * roots, * scratch, * c;
    fmpz_t E, r, half;
    int ok = 1;

    for (i = 0; i < L->length; i++)
        total += fmpz_mod_poly_degree(L->bma[i].V1, fctx);

    if (H->coeffs != NULL)
        _fmpz_vec_clear(H->coeffs, H->alloc);
    H->alloc = FLINT_MAX(total, 1);
    H->coeffs = _fmpz_vec_init(H->alloc);
    H->minor = flint_realloc(H->minor, (H->alloc * m + 1) * sizeof(ulong));
    H->cmod = flint_realloc(H->cmod, H->alloc * sizeof(ulong));
    H->gstart = flint_realloc(H->gstart, (L->length + 1) * sizeof(slong));
    H->gkey = flint_realloc(H->gkey, (L->length + 1) * sizeof(ulong));
    H->length = 0;
    H->ngroups = 0;

    roots = _fmpz_vec_init(total + 1);
    scratch = _fmpz_vec_init(total + 1);
    fmpz_init(E);
    fmpz_init(r);
    fmpz_init(half);
    fmpz_fdiv_q_2exp(half, fmpz_mod_ctx_modulus(fctx), 1);

    for (i = 0; i < L->length && ok; i++)
    {
        fmpz_mod_berlekamp_massey_struct * B = L->bma + i;
        slong t = fmpz_mod_poly_degree(B->V1, fctx);
        c = H->coeffs + H->length;

        if (t < 1 || fmpz_mod_berlekamp_massey_point_count(B) < t ||
            !fmpz_mod_poly_find_distinct_nonzero_roots(roots, B->V1, fctx) ||
            _fmpz_mod_zip_vand_solve(c, roots, t, fmpz_mod_berlekamp_massey_points(B),
                fmpz_mod_berlekamp_massey_point_count(B), B->V1->coeffs, scratch, fctx) < 1)
        {
            ok = 0;
            break;
        }

        H->gstart[H->ngroups] = H->length;
        H->gkey[H->ngroups] = L->keys[i];
        H->ngroups++;

        for (j = 0; j < t && ok; j++)
        {
            fmpz_mod_inv(r, roots + j, fctx);
            fmpz_mod_pow_ui(r, r, shift - 1, fctx);
            fmpz_mod_mul(c + j, c + j, r, fctx);
            if (fmpz_is_zero(c + j))
            {
                ok = 0;
                break;
            }
            if (fmpz_cmp(c + j, half) > 0)
                fmpz_sub(c + j, c + j, fmpz_mod_ctx_modulus(fctx));

            fmpz_mod_discrete_log_pohlig_hellman_run(E, dlog, roots + j);
            for (k = m - 1; k >= 0; k--)
            {
                ulong d = fmpz_fdiv_ui(E, I->subdeg[k]);
                fmpz_fdiv_q_ui(E, E, I->subdeg[k]);
                if (d > I->degbound[k])
                    ok = 0;
                H->minor[m * (H->length + j) + k] = d;
            }
            if (!fmpz_is_zero(E))
                ok = 0;
        }
        H->length += t;
    }
    H->gstart[H->ngroups] = H->length;

    _fmpz_vec_clear(roots, total + 1);
    _fmpz_vec_clear(scratch, total + 1);
    fmpz_clear(E);
    fmpz_clear(r);
    fmpz_clear(half);
    return ok;
}

/*
    The Berlekamp-Massey phase modulo a smooth prime p beyond a word:
    returns 1 with H (support, coefficients modulo p symmetric) and its
    target, 0 to try another prime (the Kronecker bases may have grown),
    -1 if the bound for the leading monomial became 0 (the gcd is 1).
*/
static int
_bma_phase_mp(_hpoly_struct * H, int * target, ulong * bound, ulong * expect,
            const fmpz_t p, const _bpoly_struct * SA, const _bpoly_struct * SB,
            const _bpoly_struct * SG, const slong * siglen, _bma_info_struct * I,
            flint_rand_t state, gr_mpoly_ctx_t FLINT_UNUSED(ctx), slong abtotal)
{
    slong m = I->m, k, i, img, len[3];
    fmpz_mod_ctx_t fctx;
    fmpz_mod_discrete_log_pohlig_hellman_t dlog;
    gr_ctx_t pcctx;
    gr_mpoly_ctx_t ctx2;
    gr_mpoly_t Ai, Bi, Gi, Abi, Bbi, Ti;
    _bma_list_mp_struct L[3];
    const _bpoly_struct * S[3];
    fmpz * cm[3], * cur[3], * inc[3], * x, ** pw;
    fmpz_t w, gv, pm1;
    ulong shift;
    slong unlucky = 0, last_unlucky = -2;
    int res = 0;

    S[0] = SA; S[1] = SB; S[2] = SG;
    fmpz_mod_ctx_init(fctx, p);
    fmpz_mod_discrete_log_pohlig_hellman_init(dlog);
    fmpz_mod_discrete_log_pohlig_hellman_precompute_prime(dlog, p);
    fmpz_init_set(w, fmpz_mod_discrete_log_pohlig_hellman_primitive_root(dlog));
    fmpz_init(gv);
    fmpz_init(pm1);
    fmpz_sub_ui(pm1, p, 1);
    gr_ctx_init_fmpz_mod(pcctx, p);
    GR_MUST_SUCCEED(gr_ctx_set_is_field(pcctx, T_TRUE));
    gr_mpoly_ctx_init(ctx2, pcctx, 2, ORD_LEX);
    gr_mpoly_init(Ai, ctx2); gr_mpoly_init(Bi, ctx2); gr_mpoly_init(Gi, ctx2);
    gr_mpoly_init(Abi, ctx2); gr_mpoly_init(Bbi, ctx2); gr_mpoly_init(Ti, ctx2);
    for (k = 0; k < 3; k++)
    {
        L[k].length = L[k].alloc = L[k].pointcount = 0;
        L[k].keys = NULL;
        L[k].bma = NULL;
        len[k] = S[k]->length;
        cm[k] = _fmpz_vec_init(len[k]);
        cur[k] = _fmpz_vec_init(len[k]);
        inc[k] = _fmpz_vec_init(len[k]);
        for (i = 0; i < len[k]; i++)
            fmpz_mod_set_fmpz(cm[k] + i, S[k]->coeffs + i, fctx);
    }
    x = _fmpz_vec_init(m + 1);
    pw = flint_malloc(m * sizeof(fmpz *));
    for (k = 0; k < m; k++)
        pw[k] = _fmpz_vec_init(I->maxdeg[k] + 1);

    /* z_k = w^(j K_k): x_(m-1) = w, x_k = x_(k+1)^subdeg[k+1] */
    if (m > 0)
        fmpz_set(x + m - 1, w);
    for (k = m - 2; k >= 0; k--)
        fmpz_mod_pow_ui(x + k, x + k + 1, I->subdeg[k + 1], fctx);
    _powers_mp(pw, x, I, fctx);
    for (k = 0; k < 3; k++)
    {
        _monomials_mp(inc[k], S[k]->minor, len[k], m, pw, fctx);
        _fmpz_vec_set(cur[k], inc[k], len[k]);
    }

    shift = 1;
    for (img = 1; img < 8 * abtotal + 100 && fmpz_cmp_ui(pm1, img) > 0; img++)
    {
        ulong gk;

        if (img > 1)
            for (k = 0; k < 3; k++)
                for (i = 0; i < len[k]; i++)
                    fmpz_mod_mul(cur[k] + i, cur[k] + i, inc[k] + i, fctx);

        _value_mp(gv, cm[2], cur[2], len[2], fctx);
        if (!_images_mp(Ai, Bi, Gi, Abi, Bbi, SA, SB, cm[0], cm[1], cur[0], cur[1],
                                                        gv, I, fctx, ctx2))
        {
            for (k = 0; k < 3; k++)
                L[k].length = L[k].pointcount = 0;
            shift = img + 1;
            continue;
        }

        gk = _lead_key(Gi, I);
        if (gk > *bound)
        {
            if (img == last_unlucky + 1)
            {
                /* the substitution is unlucky: larger bases, a new prime */
                for (k = 0; k < m; k++)
                    I->subdeg[k]++;
                goto cleanup;
            }
            if (++unlucky > 2)
                goto cleanup;
            last_unlucky = img;
            for (k = 0; k < 3; k++)
                L[k].length = L[k].pointcount = 0;
            shift = img + 1;
            continue;
        }
        else if (gk < *bound)
        {
            *bound = gk;
            _SET_EXPECT(expect, gk, SA, SB);
            if (gk == 0)
            {
                res = -1;
                goto cleanup;
            }
            for (k = 0; k < 3; k++)
                L[k].length = L[k].pointcount = 0;
            shift = img;
        }

        _bma_list_mp_add(L + 0, Gi, I, fctx);
        if (I->ntargets > 1)
        {
            _bma_list_mp_add(L + 1, Abi, I, fctx);
            _bma_list_mp_add(L + 2, Bbi, I, fctx);
        }

        if ((L[0].pointcount & 1) != 0 ||
            (L[0].pointcount > 32 && (L[0].pointcount & 7) != 0))
            continue;

        for (k = 0; k < I->ntargets; k++)
        {
            int changed = 0, ok;
            slong tries;

            if (L[k].pointcount / 2 < siglen[k])
                continue;
            for (i = 0; i < L[k].length; i++)
                changed |= fmpz_mod_berlekamp_massey_reduce(L[k].bma + i, fctx);
            if (!changed)
            {
                if (L[k].length == 0 || L[k].keys[0] != expect[k] ||
                    fmpz_mod_poly_degree(L[k].bma[0].V1, fctx) != siglen[k])
                    changed = 1;
                for (i = 0; i < L[k].length && !changed; i++)
                    if (2 * fmpz_mod_poly_degree(L[k].bma[i].V1, fctx) + 2 > L[k].pointcount)
                        changed = 1;
            }
            if (changed || !_bma_get_mp(H, L + k, shift, dlog, I, fctx) ||
                H->ngroups == 0 || H->gkey[0] != expect[k] ||
                H->gstart[1] - H->gstart[0] != siglen[k])
                continue;

            /* check at a random point */
            ok = 1;
            {
                fmpz * y = _fmpz_vec_init(m + 1);
                fmpz ** qw = flint_malloc(m * sizeof(fmpz *));
                fmpz * av = _fmpz_vec_init(len[0] + 1), * bv = _fmpz_vec_init(len[1] + 1);
                fmpz * gvv = _fmpz_vec_init(len[2] + 1), * hv = _fmpz_vec_init(H->length + 1);
                fmpz * hc = _fmpz_vec_init(H->length + 1);

                for (i = 0; i < m; i++)
                    qw[i] = _fmpz_vec_init(I->maxdeg[i] + 1);
                for (i = 0; i < H->length; i++)
                    fmpz_mod_set_fmpz(hc + i, H->coeffs + i, fctx);

                for (tries = 0; tries < 10; tries++)
                {
                    for (i = 0; i < m; i++)
                        fmpz_mod_rand_not_zero(y + i, state, fctx);
                    _powers_mp(qw, y, I, fctx);
                    _monomials_mp(av, SA->minor, len[0], m, qw, fctx);
                    _monomials_mp(bv, SB->minor, len[1], m, qw, fctx);
                    _monomials_mp(gvv, SG->minor, len[2], m, qw, fctx);
                    _value_mp(gv, cm[2], gvv, len[2], fctx);
                    if (!_images_mp(Ai, Bi, Gi, Abi, Bbi, SA, SB, cm[0], cm[1], av, bv,
                                                            gv, I, fctx, ctx2))
                        continue;
                    gk = _lead_key(Gi, I);
                    if (gk > *bound)
                        continue;
                    if (gk < *bound)
                    {
                        ok = -1;
                        *bound = gk;
                        _SET_EXPECT(expect, gk, SA, SB);
                        break;
                    }
                    _monomials_mp(hv, H->minor, H->length, m, qw, fctx);
                    _image_mp(Ti, hc, hv, H->ngroups, H->gstart, H->gkey, I, fctx, ctx2);
                    ok = (gr_mpoly_equal(Ti, (k == 0) ? Gi : (k == 1) ? Abi : Bbi, ctx2) == T_TRUE);
                    break;
                }

                for (i = 0; i < m; i++)
                    _fmpz_vec_clear(qw[i], I->maxdeg[i] + 1);
                flint_free(qw);
                _fmpz_vec_clear(y, m + 1);
                _fmpz_vec_clear(av, len[0] + 1);
                _fmpz_vec_clear(bv, len[1] + 1);
                _fmpz_vec_clear(gvv, len[2] + 1);
                _fmpz_vec_clear(hv, H->length + 1);
                _fmpz_vec_clear(hc, H->length + 1);
            }

            if (ok == 1)
            {
                *target = k;
                res = 1;
                goto cleanup;
            }
            if (ok == -1)
            {
                if (*bound == 0)
                {
                    res = -1;
                    goto cleanup;
                }
                for (i = 0; i < 3; i++)
                    L[i].length = L[i].pointcount = 0;
                shift = img + 1;
                break;
            }
        }

        if (L[0].pointcount / 2 > abtotal)
            break;
    }

cleanup:
    for (k = 0; k < m; k++)
        _fmpz_vec_clear(pw[k], I->maxdeg[k] + 1);
    flint_free(pw);
    _fmpz_vec_clear(x, m + 1);
    for (k = 0; k < 3; k++)
    {
        _bma_list_mp_clear(L + k, fctx);
        _fmpz_vec_clear(cm[k], len[k]);
        _fmpz_vec_clear(cur[k], len[k]);
        _fmpz_vec_clear(inc[k], len[k]);
    }
    gr_mpoly_clear(Ai, ctx2); gr_mpoly_clear(Bi, ctx2); gr_mpoly_clear(Gi, ctx2);
    gr_mpoly_clear(Abi, ctx2); gr_mpoly_clear(Bbi, ctx2); gr_mpoly_clear(Ti, ctx2);
    gr_mpoly_ctx_clear(ctx2);
    gr_ctx_clear(pcctx);
    fmpz_clear(w);
    fmpz_clear(gv);
    fmpz_clear(pm1);
    fmpz_mod_discrete_log_pohlig_hellman_clear(dlog);
    fmpz_mod_ctx_clear(fctx);
    return res;
}

/*
    The core over Z on the primitive parts Ap, Bp with lc_XY(Ap) = lcA,
    lc_XY(Bp) = lcB, gamma = gcd(lcA, lcB): Gp = gcd(Ap, Bp) (up to sign)
    with QA = Ap / Gp, QB = Bp / Gp. Returns GR_SUCCESS or GR_UNABLE.
*/
static int
_bma_core(gr_mpoly_t Gp, gr_mpoly_t QA, gr_mpoly_t QB,
            const gr_mpoly_t Ap, const gr_mpoly_t Bp, const gr_mpoly_t lcA,
            const gr_mpoly_t lcB, const gr_mpoly_t gamma,
            _bma_info_struct * I, gr_mpoly_ctx_t ctx)
{
    slong m = I->m, k, i, g, nprime, zp, abtotal;
    _bpoly_struct SA[1], SB[1], SG[1];
    _bma_list_struct L[3];
    _hpoly_struct H[1];
    nmod_discrete_log_pohlig_hellman_t dlog;
    gr_ctx_t pcctx;
    gr_mpoly_ctx_t ctx2;
    gr_mpoly_t Ai, Bi, Gi, Abi, Bbi, Ti;
    ulong ** pw, * x, bound, p = 0, q;
    ulong * Gamma_val;
    const gr_mpoly_struct * sig[3];
    slong siglen[3];
    ulong expect[3];
    fmpz_t pf, Mod;
    flint_rand_t state;
    int status = GR_UNABLE, done = 0, ok;

    abtotal = FLINT_MAX(Ap->length + Bp->length, 100);

    ok = _bpoly_init(SA, Ap, I, ctx) & _bpoly_init(SB, Bp, I, ctx) &
         _bpoly_init(SG, gamma, I, ctx);
    _hpoly_init(H);
    flint_rand_init(state);
    fmpz_init(pf);
    fmpz_init(Mod);
    nmod_discrete_log_pohlig_hellman_init(dlog);
    for (k = 0; k < 3; k++)
        _bma_list_init(L + k, 2);
    pw = flint_malloc(m * sizeof(ulong *));
    for (k = 0; k < m; k++)
        pw[k] = flint_malloc((I->maxdeg[k] + 1) * sizeof(ulong));
    x = flint_malloc((m + 1) * sizeof(ulong));
    Gamma_val = SG->cur;

    sig[0] = gamma; sig[1] = lcA; sig[2] = lcB;
    for (k = 0; k < 3; k++)
        siglen[k] = sig[k]->length;

    gr_ctx_init_nmod(pcctx, 2);
    gr_mpoly_ctx_init(ctx2, pcctx, 2, ORD_LEX);
    gr_mpoly_init(Ai, ctx2); gr_mpoly_init(Bi, ctx2); gr_mpoly_init(Gi, ctx2);
    gr_mpoly_init(Abi, ctx2); gr_mpoly_init(Bbi, ctx2); gr_mpoly_init(Ti, ctx2);

    if (!ok)
        goto cleanup;

    /* the bound for the leading monomial in X, Y from an image at a random
       point modulo a word-size prime */
    bound = FLINT_MIN(SA->gkey[0], SB->gkey[0]);
    {
        nmod_t mod;
        slong tries;
        q = n_nextprime(UWORD(1) << (FLINT_BITS - 2), 1);
        nmod_init(&mod, q);
        gr_mpoly_clear(Ai, ctx2); gr_mpoly_clear(Bi, ctx2); gr_mpoly_clear(Gi, ctx2);
        gr_mpoly_clear(Abi, ctx2); gr_mpoly_clear(Bbi, ctx2); gr_mpoly_clear(Ti, ctx2);
        gr_mpoly_ctx_clear(ctx2);
        gr_ctx_clear(pcctx);
        gr_ctx_init_nmod(pcctx, q);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(pcctx, T_TRUE));
        gr_mpoly_ctx_init(ctx2, pcctx, 2, ORD_LEX);
        gr_mpoly_init(Ai, ctx2); gr_mpoly_init(Bi, ctx2); gr_mpoly_init(Gi, ctx2);
        gr_mpoly_init(Abi, ctx2); gr_mpoly_init(Bbi, ctx2); gr_mpoly_init(Ti, ctx2);
        _bpoly_set_prime(SA, mod);
        _bpoly_set_prime(SB, mod);
        _bpoly_set_prime(SG, mod);
        for (tries = 0; tries < 10; tries++)
        {
            for (k = 0; k < m; k++)
                x[k] = n_urandint(state, q - 2) + 1;
            _powers(pw, x, I, mod);
            _bpoly_start(SA, m, pw, mod);
            _bpoly_start(SB, m, pw, mod);
            _bpoly_start(SG, m, pw, mod);
            if (_images(Ai, Bi, Gi, Abi, Bbi, SA, SB, SA->cur, SB->cur,
                        _bpoly_value(SG, SG->cur, mod), mod, I, ctx2))
            {
                bound = _lead_key(Gi, I);
                break;
            }
        }
    }

    if (bound == 0)
    {
        /* the gcd of the primitive parts is 1 */
        status = gr_mpoly_one(Gp, ctx);
        status |= gr_mpoly_set(QA, Ap, ctx);
        status |= gr_mpoly_set(QB, Bp, ctx);
        goto cleanup;
    }
    _SET_EXPECT(expect, bound, SA, SB);

    fmpz_zero(pf);
    for (nprime = 0; nprime < BMA_MAX_PRIMES && !done; nprime++)
    {
        nmod_t mod;
        ulong w, shift, img;
        slong unlucky = 0, last_unlucky = -2, final_fails = 0;
        int target = -1;
        fmpz_t sub;

        /* the Kronecker range and the prime */
        fmpz_init(sub);
        fmpz_one(sub);
        for (k = 0; k < m; k++)
            fmpz_mul_ui(sub, sub, I->subdeg[k]);
        if (fmpz_cmp(pf, sub) < 0)
            fmpz_set(pf, sub);
        if (fmpz_cmp_ui(pf, abtotal) < 0)
            fmpz_set_ui(pf, abtotal);
        /* not too small: fewer unlucky points and cheaper image gcds */
        if (fmpz_cmp_ui(pf, UWORD(1) << BMA_MIN_PRIME_BITS) < 0)
            fmpz_set_ui(pf, UWORD(1) << BMA_MIN_PRIME_BITS);
        fmpz_clear(sub);
        if (!fmpz_next_smooth_prime(pf, pf))
            goto cleanup;

        if (!fmpz_abs_fits_ui(pf))
        {
            /* the multiprecision path */
            int r, bad = 0;
            for (k = 0; k < 3 && !bad; k++)
                for (i = 0; i < sig[k]->length && !bad; i++)
                    bad = fmpz_divisible(ZC(sig[k]) + i, pf);
            if (bad)
                continue;
            r = _bma_phase_mp(H, &target, &bound, expect, pf, SA, SB, SG,
                                            siglen, I, state, ctx, abtotal);
            if (r < 0)
            {
                status = gr_mpoly_one(Gp, ctx);
                status |= gr_mpoly_set(QA, Ap, ctx);
                status |= gr_mpoly_set(QB, Bp, ctx);
                goto cleanup;
            }
            if (r == 0)
                continue;
            fmpz_set(Mod, pf);
            p = 0;
            goto zip;
        }
        p = fmpz_get_ui(pf);

        /* the leading coefficients must keep their terms */
        {
            int bad = 0;
            for (k = 0; k < 3 && !bad; k++)
                for (i = 0; i < sig[k]->length && !bad; i++)
                    bad = (fmpz_fdiv_ui(ZC(sig[k]) + i, p) == 0);
            if (bad)
                continue;
        }
        nmod_init(&mod, p);

        nmod_discrete_log_pohlig_hellman_precompute_prime(dlog, p);
        w = nmod_discrete_log_pohlig_hellman_primitive_root(dlog);

        gr_mpoly_clear(Ai, ctx2); gr_mpoly_clear(Bi, ctx2); gr_mpoly_clear(Gi, ctx2);
        gr_mpoly_clear(Abi, ctx2); gr_mpoly_clear(Bbi, ctx2); gr_mpoly_clear(Ti, ctx2);
        gr_mpoly_ctx_clear(ctx2);
        gr_ctx_clear(pcctx);
        gr_ctx_init_nmod(pcctx, p);
        GR_MUST_SUCCEED(gr_ctx_set_is_field(pcctx, T_TRUE));
        gr_mpoly_ctx_init(ctx2, pcctx, 2, ORD_LEX);
        gr_mpoly_init(Ai, ctx2); gr_mpoly_init(Bi, ctx2); gr_mpoly_init(Gi, ctx2);
        gr_mpoly_init(Abi, ctx2); gr_mpoly_init(Bbi, ctx2); gr_mpoly_init(Ti, ctx2);

        _bpoly_set_prime(SA, mod);
        _bpoly_set_prime(SB, mod);
        _bpoly_set_prime(SG, mod);

    new_ksub:
        /* the points z_k = w^(j K_k) */
        I->K[m - 1] = 1;
        for (k = m - 2; k >= 0; k--)
            I->K[k] = I->K[k + 1] * I->subdeg[k + 1];
        for (k = 0; k < m; k++)
            x[k] = nmod_pow_ui(w, I->K[k], mod);
        _powers(pw, x, I, mod);
        _bpoly_start(SA, m, pw, mod);
        _bpoly_start(SB, m, pw, mod);
        _bpoly_start(SG, m, pw, mod);
        for (k = 0; k < 3; k++)
            _bma_list_reset(L + k, p);
        shift = 1;
        target = -1;

        for (img = 1; img < p - 1 && target < 0; img++)
        {
            ulong gk;

            if (img > (ulong) (8 * abtotal + 100))
                break;      /* too many bad points: a new prime */

            if (img > 1)
            {
                _bpoly_step(SA, mod);
                _bpoly_step(SB, mod);
                _bpoly_step(SG, mod);
            }

            if (!_images(Ai, Bi, Gi, Abi, Bbi, SA, SB, SA->cur, SB->cur,
                        _bpoly_value(SG, Gamma_val, mod), mod, I, ctx2))
            {
                for (k = 0; k < 3; k++)
                    _bma_list_reset(L + k, p);
                shift = img + 1;
                continue;
            }

            gk = _lead_key(Gi, I);
            if (gk > bound)
            {
                /* unlucky; twice in a row: the substitution is */
                if ((slong) img == last_unlucky + 1)
                {
                    int over = 0;
                    fmpz_t sub;
                    /* the points of the last minor variable are w^j
                       whatever the bases (K[m - 1] = 1): with one minor
                       variable the bases change nothing, a prime does */
                    if (m <= 1)
                        break;
                    fmpz_init(sub);
                    fmpz_one(sub);
                    for (k = 0; k < m; k++)
                    {
                        I->subdeg[k]++;
                        fmpz_mul_ui(sub, sub, I->subdeg[k]);
                    }
                    over = (fmpz_cmp_ui(sub, p - 1) >= 0);
                    fmpz_clear(sub);
                    if (over)
                        break;      /* a larger prime */
                    last_unlucky = -2;
                    goto new_ksub;
                }
                if (++unlucky > 2)
                    break;
                last_unlucky = img;
                for (k = 0; k < 3; k++)
                    _bma_list_reset(L + k, p);
                shift = img + 1;
                continue;
            }
            else if (gk < bound)
            {
                bound = gk;
                _SET_EXPECT(expect, bound, SA, SB);
                if (bound == 0)
                {
                    status = gr_mpoly_one(Gp, ctx);
                    status |= gr_mpoly_set(QA, Ap, ctx);
                    status |= gr_mpoly_set(QB, Bp, ctx);
                    goto cleanup;
                }
                for (k = 0; k < 3; k++)
                    _bma_list_reset(L + k, p);
                shift = img;
            }

            _bma_list_add(L + 0, Gi, I);
            if (I->ntargets > 1)
            {
                _bma_list_add(L + 1, Abi, I);
                _bma_list_add(L + 2, Bbi, I);
            }

            /* try the sequences every other point, then every eighth */
            if ((L[0].pointcount & 1) != 0 ||
                (L[0].pointcount > 32 && (L[0].pointcount & 7) != 0))
                continue;

            for (k = 0; k < I->ntargets && target < 0; k++)
            {
                if (L[k].pointcount / 2 < siglen[k] || _bma_list_reduce(L + k) ||
                    !_bma_list_plausible(L + k, expect[k], siglen[k]) ||
                    !_bma_get(H, L + k, shift, dlog, I, mod) ||
                    H->ngroups == 0 || H->gkey[0] != expect[k] ||
                    H->gstart[1] - H->gstart[0] != siglen[k])
                    continue;

                /* check at a random point */
                {
                    slong tries;
                    int res = 1;
                    ulong * y = flint_malloc((m + 1) * sizeof(ulong));
                    ulong ** qw = flint_malloc(m * sizeof(ulong *));
                    ulong * av = flint_malloc((SA->length + SB->length + SG->length + H->length + 1) * sizeof(ulong));
                    ulong * bv = av + SA->length, * gv = bv + SB->length, * hv = gv + SG->length;

                    for (i = 0; i < m; i++)
                        qw[i] = flint_malloc((I->maxdeg[i] + 1) * sizeof(ulong));

                    for (tries = 0; tries < 10; tries++)
                    {
                        for (i = 0; i < m; i++)
                            y[i] = n_urandint(state, p - 1) + 1;
                        _powers(qw, y, I, mod);
                        _monomials(av, SA->minor, SA->length, m, qw, mod);
                        _monomials(bv, SB->minor, SB->length, m, qw, mod);
                        _monomials(gv, SG->minor, SG->length, m, qw, mod);
                        if (!_images(Ai, Bi, Gi, Abi, Bbi, SA, SB, av, bv,
                                _bpoly_value(SG, gv, mod), mod, I, ctx2))
                            continue;
                        gk = _lead_key(Gi, I);
                        if (gk > bound)
                            continue;
                        if (gk < bound)
                        {
                            res = -1;
                            bound = gk;
                            _SET_EXPECT(expect, bound, SA, SB);
                            break;
                        }
                        _monomials(hv, H->minor, H->length, m, qw, mod);
                        _hpoly_image(Ti, H, hv, mod, I, ctx2);
                        res = (gr_mpoly_equal(Ti, (k == 0) ? Gi : (k == 1) ? Abi : Bbi, ctx2) == T_TRUE);
                        break;
                    }

                    for (i = 0; i < m; i++)
                        flint_free(qw[i]);
                    flint_free(qw);
                    flint_free(av);
                    flint_free(y);

                    if (res == 1)
                        target = k;
                    else if (res == -1)
                    {
                        if (bound == 0)
                        {
                            status = gr_mpoly_one(Gp, ctx);
                            status |= gr_mpoly_set(QA, Ap, ctx);
                            status |= gr_mpoly_set(QB, Bp, ctx);
                            goto cleanup;
                        }
                        for (i = 0; i < 3; i++)
                            _bma_list_reset(L + i, p);
                        shift = img + 1;
                        break;
                    }
                }
            }

            if (target < 0 && L[0].pointcount / 2 > abtotal)
                goto cleanup;
        }

        if (target < 0)
            continue;   /* a new prime */

        /* H modulo p: the coefficients to the symmetric range */
        for (i = 0; i < H->length; i++)
        {
            if (H->cmod[i] > p / 2)
                fmpz_neg_ui(H->coeffs + i, p - H->cmod[i]);
            else
                fmpz_set_ui(H->coeffs + i, H->cmod[i]);
        }
        fmpz_set_ui(Mod, p);

    zip:
        /* the images modulo word-size primes on the support of H */
        q = UWORD(1) << (FLINT_BITS - 2);
        for (zp = 0; zp < BMA_MAX_ZIP_PRIMES; zp++)
        {
            nmod_t qmod;
            slong req = 0, j, nt = H->length;
            ulong * hm, * Z, * master, * scratch, * cq;
            int good = 1, changed = 0, back = 0;
            slong * moff;

            q = n_nextprime(q, 1);
            if (q == p)
                q = n_nextprime(q, 1);
            nmod_init(&qmod, q);

            gr_mpoly_clear(Ai, ctx2); gr_mpoly_clear(Bi, ctx2); gr_mpoly_clear(Gi, ctx2);
            gr_mpoly_clear(Abi, ctx2); gr_mpoly_clear(Bbi, ctx2); gr_mpoly_clear(Ti, ctx2);
            gr_mpoly_ctx_clear(ctx2);
            gr_ctx_clear(pcctx);
            gr_ctx_init_nmod(pcctx, q);
            GR_MUST_SUCCEED(gr_ctx_set_is_field(pcctx, T_TRUE));
            gr_mpoly_ctx_init(ctx2, pcctx, 2, ORD_LEX);
            gr_mpoly_init(Ai, ctx2); gr_mpoly_init(Bi, ctx2); gr_mpoly_init(Gi, ctx2);
            gr_mpoly_init(Abi, ctx2); gr_mpoly_init(Bbi, ctx2); gr_mpoly_init(Ti, ctx2);

            _bpoly_set_prime(SA, qmod);
            _bpoly_set_prime(SB, qmod);
            _bpoly_set_prime(SG, qmod);

            for (k = 0; k < m; k++)
                x[k] = n_urandint(state, q - 3) + 2;
            _powers(pw, x, I, qmod);
            _bpoly_start(SA, m, pw, qmod);
            _bpoly_start(SB, m, pw, qmod);
            _bpoly_start(SG, m, pw, qmod);

            for (g = 0; g < H->ngroups; g++)
                req = FLINT_MAX(req, H->gstart[g + 1] - H->gstart[g]);
            req++;

            hm = flint_malloc((nt + 1) * sizeof(ulong));
            cq = flint_malloc((nt + 1) * sizeof(ulong));
            scratch = flint_malloc((nt + 1) * sizeof(ulong));
            Z = flint_calloc(H->ngroups * req + 1, sizeof(ulong));
            moff = flint_malloc((H->ngroups + 1) * sizeof(slong));
            master = flint_malloc((nt + H->ngroups + 1) * sizeof(ulong));
            _monomials(hm, H->minor, nt, m, pw, qmod);

            /* the master polynomials prod (x - m_t) of the groups */
            for (g = 0; g < H->ngroups; g++)
            {
                n_poly_t M;
                slong len = H->gstart[g + 1] - H->gstart[g];
                moff[g] = H->gstart[g] + g;
                n_poly_init(M);
                n_poly_mod_product_roots_nmod_vec(M, hm + H->gstart[g], len, qmod);
                flint_mpn_copyi(master + moff[g], M->coeffs, len + 1);
                n_poly_clear(M);
            }

            for (j = 0; j < req && good; j++)
            {
                const gr_mpoly_struct * Tg;
                ulong ek[2];
                slong t;

                if (j > 0)
                {
                    _bpoly_step(SA, qmod);
                    _bpoly_step(SB, qmod);
                    _bpoly_step(SG, qmod);
                }
                if (!_images(Ai, Bi, Gi, Abi, Bbi, SA, SB, SA->cur, SB->cur,
                        _bpoly_value(SG, SG->cur, qmod), qmod, I, ctx2))
                {
                    good = 0;
                    break;
                }
                if (_lead_key(Gi, I) != bound)
                {
                    good = 0;
                    if (_lead_key(Gi, I) < bound)
                    {
                        bound = _lead_key(Gi, I);
                        _SET_EXPECT(expect, bound, SA, SB);
                        back = 1;
                    }
                    break;
                }
                Tg = (target == 0) ? Gi : (target == 1) ? Abi : Bbi;

                /* the values on the groups of H (a key outside them: the
                   support is wrong) */
                g = 0;
                for (t = 0; t < Tg->length; t++)
                {
                    ulong key;
                    mpoly_get_monomial_ui(ek, Tg->exps + mpoly_words_per_exp(Tg->bits, I->mctx2) * t, Tg->bits, I->mctx2);
                    key = BMA_KEY(ek[0], ek[1]);
                    while (g < H->ngroups && H->gkey[g] > key)
                        g++;
                    if (g >= H->ngroups || H->gkey[g] != key)
                    {
                        good = 0;
                        back = 1;
                        break;
                    }
                    Z[g * req + j] = ((const ulong *) Tg->coeffs)[t];
                }
            }

            for (g = 0; g < H->ngroups && good; g++)
            {
                slong len = H->gstart[g + 1] - H->gstart[g];
                int r = _nmod_zip_vand_solve(cq + H->gstart[g], hm + H->gstart[g], len,
                            Z + g * req, req, master + moff[g], scratch, qmod);
                if (r < 1)
                {
                    good = 0;
                    back = (r == 0);
                }
            }

            if (good)
            {
                fmpz_t t, Mq;
                ulong cinv = n_invmod(fmpz_fdiv_ui(Mod, q), q);
                fmpz_init(t);
                fmpz_init(Mq);
                fmpz_mul_ui(Mq, Mod, q);
                for (i = 0; i < nt; i++)
                {
                    _fmpz_CRT_ui_precomp(t, H->coeffs + i, Mod, cq[i], q,
                                                qmod.ninv, Mq, cinv, 1);
                    changed |= !fmpz_equal(t, H->coeffs + i);
                    fmpz_swap(t, H->coeffs + i);
                }
                fmpz_swap(Mod, Mq);
                fmpz_clear(t);
                fmpz_clear(Mq);
            }

            flint_free(hm);
            flint_free(cq);
            flint_free(scratch);
            flint_free(Z);
            flint_free(moff);
            flint_free(master);

            if (back)
                break;          /* a new BMA prime */
            if (!good || changed)
                continue;

            if (_finalize(Gp, QA, QB, H, target, sig[target], bound, Ap, Bp, I, ctx))
            {
                done = 1;
                status = GR_SUCCESS;
                break;
            }
            if (++final_fails >= BMA_MAX_FINAL_FAILS)
                break;
        }
    }

cleanup:
    gr_mpoly_clear(Ai, ctx2); gr_mpoly_clear(Bi, ctx2); gr_mpoly_clear(Gi, ctx2);
    gr_mpoly_clear(Abi, ctx2); gr_mpoly_clear(Bbi, ctx2); gr_mpoly_clear(Ti, ctx2);
    gr_mpoly_ctx_clear(ctx2);
    gr_ctx_clear(pcctx);
    for (k = 0; k < m; k++)
        flint_free(pw[k]);
    flint_free(pw);
    flint_free(x);
    for (k = 0; k < 3; k++)
        _bma_list_clear(L + k);
    nmod_discrete_log_pohlig_hellman_clear(dlog);
    fmpz_clear(pf);
    fmpz_clear(Mod);
    flint_rand_clear(state);
    _hpoly_clear(H);
    _bpoly_clear(SA);
    _bpoly_clear(SB);
    _bpoly_clear(SG);

    return status;
}

/*
    For each minor variable v = mv[k]: bound[k] = an upper bound for
    deg_v gcd(A, B) and lcdeg[k] = deg_v of the leading coefficient in X, Y
    of the gcd (with high probability), from the trivariate image gcds in
    X, Y, v at random values of the other variables modulo a word-size
    prime, keeping the degrees in v of A and B (the image of the gcd
    divides that gcd). The values of the other variables are those of a
    common point, the products over all minor variables divided by the
    powers of v. min(dA, dB) and 0 if no image keeps the degrees. Without
    trivariate, from univariate images in v (X, Y evaluated too), and
    lcdeg is not set.
*/
static void
_var_bounds(slong * bound, slong * lcdeg, const gr_mpoly_t A, const gr_mpoly_t B,
            const slong * dA, const slong * dB, const _bma_info_struct * I,
            int trivariate, flint_rand_t state, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong n = mctx->nvars, m = I->m, i, k, l, tries;
    ulong * e, e3[3], p, * x, * xinv, ** pw, ** pwinv, * val[2];
    ulong ** ex[2];
    const gr_mpoly_struct * P[2];
    int * done;
    nmod_t mod;
    gr_ctx_t pcctx;
    gr_mpoly_ctx_t ctx3;
    gr_mpoly_t a3, b3, g3;
    flint_bitcnt_t bits3;
    slong N3;

    P[0] = A;
    P[1] = B;
    done = flint_calloc(m, sizeof(int));
    for (k = 0; k < m; k++)
    {
        slong v = I->mv[k];
        bound[k] = FLINT_MAX(FLINT_MIN(dA[v], dB[v]), 0);
        lcdeg[k] = 0;
        done[k] = (bound[k] == 0);
    }

    p = n_nextprime(UWORD(1) << (FLINT_BITS - 2), 1);
    nmod_init(&mod, p);
    gr_ctx_init_nmod(pcctx, p);
    GR_MUST_SUCCEED(gr_ctx_set_is_field(pcctx, T_TRUE));
    gr_mpoly_ctx_init(ctx3, pcctx, 3, ORD_LEX);
    gr_mpoly_init(a3, ctx3);
    gr_mpoly_init(b3, ctx3);
    gr_mpoly_init(g3, ctx3);
    bits3 = FLINT_MAX(A->bits, B->bits);
    N3 = mpoly_words_per_exp(bits3, GR_MPOLY_MCTX(ctx3));
    e = flint_malloc(n * sizeof(ulong));
    x = flint_malloc(2 * (m + 1) * sizeof(ulong));
    xinv = x + m + 1;
    pw = flint_malloc(2 * m * sizeof(ulong *));
    pwinv = pw + m;
    for (k = 0; k < m; k++)
    {
        pw[k] = flint_malloc((I->maxdeg[k] + 1) * sizeof(ulong));
        pwinv[k] = flint_malloc((I->maxdeg[k] + 1) * sizeof(ulong));
    }

    /* the unpacked exponents (X, Y, then the minor variables) */
    for (l = 0; l < 2; l++)
    {
        slong N = mpoly_words_per_exp(P[l]->bits, mctx);
        ex[l] = flint_malloc(P[l]->length * sizeof(ulong *));
        val[l] = flint_malloc(P[l]->length * sizeof(ulong));
        for (i = 0; i < P[l]->length; i++)
        {
            ex[l][i] = flint_malloc((m + 2) * sizeof(ulong));
            mpoly_get_monomial_ui(e, P[l]->exps + N * i, P[l]->bits, mctx);
            ex[l][i][0] = e[I->X];
            ex[l][i][1] = e[I->Y];
            for (k = 0; k < m; k++)
                ex[l][i][2 + k] = e[I->mv[k]];
        }
    }

    for (tries = 0; tries < 4; tries++)
    {
        int left = 0;

        for (k = 0; k < m; k++)
            left |= !done[k];
        if (!left)
            break;

        for (k = 0; k < m; k++)
        {
            x[k] = n_urandint(state, mod.n - 1) + 1;
            xinv[k] = nmod_inv(x[k], mod);
        }
        _powers(pw, x, I, mod);
        _powers(pwinv, xinv, I, mod);
        x[m] = n_urandint(state, mod.n - 1) + 1;
        xinv[m] = n_urandint(state, mod.n - 1) + 1;
        for (l = 0; l < 2; l++)
            for (i = 0; i < P[l]->length; i++)
            {
                ulong c = fmpz_get_nmod(ZC(P[l]) + i, mod);
                for (k = 0; k < m; k++)
                    if (ex[l][i][2 + k] != 0)
                        c = nmod_mul(c, pw[k][ex[l][i][2 + k]], mod);
                if (!trivariate)
                {
                    c = nmod_mul(c, nmod_pow_ui(x[m], ex[l][i][0], mod), mod);
                    c = nmod_mul(c, nmod_pow_ui(xinv[m], ex[l][i][1], mod), mod);
                }
                val[l][i] = c;
            }

        if (!trivariate)
        {
            nmod_poly_t ua, ub, ug;
            nmod_poly_init_mod(ua, mod);
            nmod_poly_init_mod(ub, mod);
            nmod_poly_init_mod(ug, mod);
            for (k = 0; k < m; k++)
            {
                slong v = I->mv[k];
                if (done[k])
                    continue;
                for (l = 0; l < 2; l++)
                {
                    nmod_poly_struct * r = (l == 0) ? ua : ub;
                    slong dv = (l == 0) ? dA[v] : dB[v];
                    nmod_poly_fit_length(r, dv + 1);
                    _nmod_vec_zero(r->coeffs, dv + 1);
                    for (i = 0; i < P[l]->length; i++)
                    {
                        ulong d = ex[l][i][2 + k];
                        ulong c = (d == 0) ? val[l][i] : nmod_mul(val[l][i], pwinv[k][d], mod);
                        r->coeffs[d] = nmod_add(r->coeffs[d], c, mod);
                    }
                    r->length = dv + 1;
                    _nmod_poly_normalise(r);
                }
                if (nmod_poly_degree(ua) != dA[v] || nmod_poly_degree(ub) != dB[v])
                    continue;
                nmod_poly_gcd(ug, ua, ub);
                bound[k] = FLINT_MIN(bound[k], nmod_poly_degree(ug));
                done[k] = 1;
            }
            nmod_poly_clear(ua);
            nmod_poly_clear(ub);
            nmod_poly_clear(ug);
            continue;
        }

        for (k = 0; k < m; k++)
        {
            slong v = I->mv[k], dd[3];
            ulong lead[3];
            int ok = 1;

            if (done[k])
                continue;

            for (l = 0; l < 2 && ok; l++)
            {
                gr_mpoly_struct * r = (l == 0) ? a3 : b3;
                gr_mpoly_fit_length_reset_bits(r, P[l]->length, bits3, ctx3);
                for (i = 0; i < P[l]->length; i++)
                {
                    ulong d = ex[l][i][2 + k];
                    e3[0] = ex[l][i][0];
                    e3[1] = ex[l][i][1];
                    e3[2] = d;
                    mpoly_set_monomial_ui(r->exps + N3 * i, e3, bits3, GR_MPOLY_MCTX(ctx3));
                    ((ulong *) r->coeffs)[i] = (d == 0) ? val[l][i] :
                                        nmod_mul(val[l][i], pwinv[k][d], mod);
                }
                _gr_mpoly_set_length(r, P[l]->length, ctx3);
                gr_mpoly_sort_terms(r, ctx3);
                if (gr_mpoly_combine_like_terms(r, ctx3) != GR_SUCCESS || r->length == 0)
                    ok = 0;
            }
            if (!ok)
                continue;

            /* the degrees in v must stay */
            mpoly_degrees_si(dd, a3->exps, a3->length, a3->bits, GR_MPOLY_MCTX(ctx3));
            if (dd[2] != dA[v])
                continue;
            mpoly_degrees_si(dd, b3->exps, b3->length, b3->bits, GR_MPOLY_MCTX(ctx3));
            if (dd[2] != dB[v])
                continue;

            if (gr_mpoly_gcd(g3, a3, b3, ctx3) != GR_SUCCESS || g3->length == 0)
                continue;

            mpoly_degrees_si(dd, g3->exps, g3->length, g3->bits, GR_MPOLY_MCTX(ctx3));
            bound[k] = FLINT_MIN(bound[k], FLINT_MAX(dd[2], 0));
            /* the leading coefficient in X, Y: the first terms */
            mpoly_get_monomial_ui(lead, g3->exps, g3->bits, GR_MPOLY_MCTX(ctx3));
            lcdeg[k] = lead[2];
            done[k] = 1;
        }
    }

    for (l = 0; l < 2; l++)
    {
        for (i = 0; i < P[l]->length; i++)
            flint_free(ex[l][i]);
        flint_free(ex[l]);
        flint_free(val[l]);
    }
    for (k = 0; k < m; k++)
    {
        flint_free(pw[k]);
        flint_free(pwinv[k]);
    }
    flint_free(pw);
    flint_free(x);
    flint_free(e);
    flint_free(done);
    gr_mpoly_clear(a3, ctx3);
    gr_mpoly_clear(b3, ctx3);
    gr_mpoly_clear(g3, ctx3);
    gr_mpoly_ctx_clear(ctx3);
    gr_ctx_clear(pcctx);
}

/* whether prod (d_k + 1) < 2^(FLINT_BITS - 1) */
static int
_range_fits(const ulong * d, slong m)
{
    slong k;
    ulong r = 1, hi, lo;
    for (k = 0; k < m; k++)
    {
        umul_ppmm(hi, lo, r, d[k] + 1);
        if (hi != 0 || lo >= (UWORD(1) << (FLINT_BITS - 1)))
            return 0;
        r = lo;
    }
    return 1;
}

int
_gr_mpoly_gcd_bma(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong n = mctx->nvars, i, k, j;
    slong * dA, * dB;
    _bma_info_struct I[1];
    _bpoly_struct SA[1], SB[1];
    gr_mpoly_t cA, cB, cG, Ap, Bp, lcA, lcB, gamma, Gp, QA, QB;
    int status = GR_SUCCESS, okA, okB;

    if (cctx->which_ring != GR_CTX_FMPZ || n < 3 ||
        A->length == 0 || B->length == 0 ||
        A->bits > FLINT_BITS || B->bits > FLINT_BITS)
        return GR_UNABLE;

    dA = flint_malloc(2 * n * sizeof(slong));
    dB = dA + n;
    mpoly_degrees_si(dA, A->exps, A->length, A->bits, mctx);
    mpoly_degrees_si(dB, B->exps, B->length, B->bits, mctx);

    /* the main variables: of least degree among those of both */
    I->n = n;
    I->m = n - 2;
    I->X = I->Y = -1;
    for (k = 0; k < 2; k++)
    {
        slong best = -1;
        for (i = 0; i < n; i++)
        {
            if (i == I->X || dA[i] <= 0 || dB[i] <= 0)
                continue;
            if (best < 0 || FLINT_MAX(dA[i], dB[i]) < FLINT_MAX(dA[best], dB[best]))
                best = i;
        }
        if (best < 0)
        {
            flint_free(dA);
            return GR_UNABLE;
        }
        if (k == 0)
            I->X = best;
        else
            I->Y = best;
    }
    if (I->X > I->Y)
        FLINT_SWAP(slong, I->X, I->Y);

    I->mv = flint_malloc(I->m * sizeof(slong));
    I->degbound = flint_malloc(4 * I->m * sizeof(ulong) + 1);
    I->subdeg = I->degbound + I->m;
    I->K = I->subdeg + I->m;
    I->maxdeg = I->K + I->m;
    for (i = 0, j = 0; i < n; i++)
        if (i != I->X && i != I->Y)
            I->mv[j++] = i;
    for (k = 0; k < I->m; k++)
    {
        I->degbound[k] = FLINT_MAX(dA[I->mv[k]], dB[I->mv[k]]);
        I->maxdeg[k] = I->degbound[k];
        I->subdeg[k] = I->degbound[k] + 1;
    }
    {
        ulong md = FLINT_MAX(FLINT_MAX(dA[I->X], dB[I->X]), FLINT_MAX(dA[I->Y], dB[I->Y]));
        mpoly_ctx_init(I->mctx2, 2, ORD_LEX);
        I->bits2 = mpoly_fix_bits(FLINT_MAX(MPOLY_MIN_BITS, 1 + FLINT_BIT_COUNT(md)), I->mctx2);
        I->N2 = mpoly_words_per_exp(I->bits2, I->mctx2);
    }

    gr_mpoly_init(cA, ctx); gr_mpoly_init(cB, ctx); gr_mpoly_init(cG, ctx);
    gr_mpoly_init(Ap, ctx); gr_mpoly_init(Bp, ctx); gr_mpoly_init(lcA, ctx);
    gr_mpoly_init(lcB, ctx); gr_mpoly_init(gamma, ctx); gr_mpoly_init(Gp, ctx);
    gr_mpoly_init(QA, ctx); gr_mpoly_init(QB, ctx);

    /* the contents with respect to X, Y and the primitive parts */
    okA = _bpoly_init(SA, A, I, ctx);
    okB = _bpoly_init(SB, B, I, ctx);
    if (!okA || !okB)
    {
        status = GR_UNABLE;
        _bpoly_clear(SA);
        _bpoly_clear(SB);
        goto cleanup;
    }
    status |= _xy_content(cA, SA, I, ctx);
    status |= _xy_content(cB, SB, I, ctx);
    _bpoly_clear(SA);
    _bpoly_clear(SB);
    if (status != GR_SUCCESS)
        goto cleanup;

    if (gr_mpoly_is_one(cA, ctx) == T_TRUE)
        status |= gr_mpoly_set(Ap, A, ctx);
    else if (gr_mpoly_divides(Ap, A, cA, ctx) != GR_SUCCESS)
        status = GR_UNABLE;
    if (gr_mpoly_is_one(cB, ctx) == T_TRUE)
        status |= gr_mpoly_set(Bp, B, ctx);
    else if (gr_mpoly_divides(Bp, B, cB, ctx) != GR_SUCCESS)
        status = GR_UNABLE;
    if (status != GR_SUCCESS)
        goto cleanup;

    /* the leading coefficients in X, Y and gamma */
    okA = _bpoly_init(SA, Ap, I, ctx);
    okB = _bpoly_init(SB, Bp, I, ctx);
    status |= _lead_coeff(lcA, SA, I, ctx);
    status |= _lead_coeff(lcB, SB, I, ctx);
    _bpoly_clear(SA);
    _bpoly_clear(SB);
    if (!okA || !okB)
        status = GR_UNABLE;
    status |= _z_gcd(gamma, lcA, lcB, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* the Kronecker range: for G and the cofactors (bounded by the
       degrees of A and B) if it fits in a word, else for G alone with
       deg H <= min(deg A, deg B, deg gamma + deg G), else (optimistic,
       H = G up to a factor free of that variable; checked in the end)
       deg G */
    I->ntargets = 3;
    if (!_range_fits(I->degbound, I->m))
    {
        slong * dgam = flint_malloc(n * sizeof(slong));
        slong * bG = flint_malloc(2 * I->m * sizeof(slong) + 1), * lG = bG + I->m;
        flint_rand_t state;
        ulong * full;

        /* deg H = deg G + deg gamma - deg lc(G), the degrees of G and of
           its leading coefficient from trivariate images */
        flint_rand_init(state);
        mpoly_degrees_si(dgam, gamma->exps, gamma->length, gamma->bits, mctx);
        full = flint_malloc(I->m * sizeof(ulong) + 1);

        for (k = 0; k < I->m; k++)
            full[k] = I->degbound[k];

        /* deg G from univariate images: if its range is beyond a word, the
           multiprecision path for all targets (the cofactors may be
           sparser) */
        _var_bounds(bG, lG, Ap, Bp, dA, dB, I, 0, state, ctx);
        for (k = 0; k < I->m; k++)
            I->degbound[k] = bG[k];
        if (_range_fits(I->degbound, I->m))
        {
            I->ntargets = 1;
            _var_bounds(bG, lG, Ap, Bp, dA, dB, I, 1, state, ctx);
            for (k = 0; k < I->m; k++)
            {
                slong v = I->mv[k];
                I->degbound[k] = FLINT_MIN(FLINT_MIN(dA[v], dB[v]),
                            bG[k] + FLINT_MAX(FLINT_MAX(dgam[v], 0) - lG[k], 0));
            }
        }
        if (!_range_fits(I->degbound, I->m))
        {
            I->ntargets = 3;
            for (k = 0; k < I->m; k++)
                I->degbound[k] = full[k];
        }
        for (k = 0; k < I->m; k++)
            I->subdeg[k] = I->degbound[k] + 1;
        flint_free(full);
        flint_rand_clear(state);
        flint_free(bG);
        flint_free(dgam);
        /* beyond a word: the multiprecision path */
    }

    status = _bma_core(Gp, QA, QB, Ap, Bp, lcA, lcB, gamma, I, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* G = gcd(cA, cB) Gp, canonical, the cofactors by division */
    if (gr_mpoly_is_one(cA, ctx) == T_TRUE || gr_mpoly_is_one(cB, ctx) == T_TRUE)
        status |= gr_mpoly_one(cG, ctx);
    else
        status |= _z_gcd(cG, cA, cB, ctx);
    if (gr_mpoly_is_one(cG, ctx) != T_TRUE)
        status |= gr_mpoly_mul(Gp, Gp, cG, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    if (fmpz_sgn(ZC(Gp) + 0) < 0)
    {
        status |= gr_mpoly_neg(Gp, Gp, ctx);
        status |= gr_mpoly_neg(QA, QA, ctx);
        status |= gr_mpoly_neg(QB, QB, ctx);
    }

    if (gr_mpoly_is_one(cA, ctx) == T_TRUE && gr_mpoly_is_one(cB, ctx) == T_TRUE)
    {
        if (Abar != NULL)
            gr_mpoly_swap(Abar, QA, ctx);
        if (Bbar != NULL)
            gr_mpoly_swap(Bbar, QB, ctx);
    }
    else
    {
        if (Abar != NULL && gr_mpoly_divides(QA, A, Gp, ctx) != GR_SUCCESS)
            status = GR_UNABLE;
        if (Bbar != NULL && gr_mpoly_divides(QB, B, Gp, ctx) != GR_SUCCESS)
            status = GR_UNABLE;
        if (status == GR_SUCCESS)
        {
            if (Abar != NULL)
                gr_mpoly_swap(Abar, QA, ctx);
            if (Bbar != NULL)
                gr_mpoly_swap(Bbar, QB, ctx);
        }
    }
    if (status == GR_SUCCESS)
        gr_mpoly_swap(G, Gp, ctx);

cleanup:
    gr_mpoly_clear(cA, ctx); gr_mpoly_clear(cB, ctx); gr_mpoly_clear(cG, ctx);
    gr_mpoly_clear(Ap, ctx); gr_mpoly_clear(Bp, ctx); gr_mpoly_clear(lcA, ctx);
    gr_mpoly_clear(lcB, ctx); gr_mpoly_clear(gamma, ctx); gr_mpoly_clear(Gp, ctx);
    gr_mpoly_clear(QA, ctx); gr_mpoly_clear(QB, ctx);
    mpoly_ctx_clear(I->mctx2);
    flint_free(I->mv);
    flint_free(I->degbound);
    flint_free(dA);

    return status;
}

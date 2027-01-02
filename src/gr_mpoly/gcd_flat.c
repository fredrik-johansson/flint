/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Modular gcds over algebraic function fields and number fields.

    L = K_0[a_1, ..., a_k] / (M_1, ..., M_k), K_0 = Q or Q(t_1, ..., t_r),
    is described by a flat field (gr_mpoly_flat_field_struct): polynomials
    over L in x_1, ..., x_n are, with denominators cleared, polynomials
    over Z in x, a, t (the layout of factor_tower.c), and the moduli M_j
    are polynomials over Z in a_1, ..., a_j, t of degree d_j in a_j with
    leading coefficient in Z[t] (a unit of L).

    The gcd over L of A and B, normalized to be monic with respect to lex
    in x (the coefficient of its lex-leading monomial in x is 1), is found
    from images (in the style of Monagan-van Hoeij and Encarnacion):

    - modulo a prime p (of 62 bits) and at a random point t = tau of
      F_p^r, the algebra R = F_p[a] / (M(tau)) has dimension D = d_1 ... d_k
      when the leading coefficients do not vanish; a random combination
      theta = a_k + c_{k-1} a_{k-1} + ... + c_1 a_1 is a primitive element
      of R if its powers 1, theta, ..., theta^(D-1) are a basis of R (the
      matrix V of their coordinates, computed by dense arithmetic in the
      triangular algebra, is invertible), and R is reduced (a product of
      fields) if moreover the minimal polynomial mu of theta (from V) is
      squarefree; then R = prod F_p[theta] / (f_i) for the irreducible
      factors f_i of mu;

    - the gcds of the images of A and B over the finite fields
      F_p[theta] / (f_i) (nmod/fq_nmod poly or mpoly gcds), made monic,
      are combined by the Chinese remainder theorem in F_p[theta] / (mu)
      and brought back to the coordinates in the monomials of a;

    - an image is unlucky if its lex-leading monomial in x differs
      between the factors or is larger than that of another image (the
      true gcd divides the image of every prime at which the leading
      coefficient of A does not vanish, which is checked: the lex-leading
      monomial of the image gcd is then a multiple of that of the true
      gcd); images of a lex-leading monomial 1 prove the gcd 1;

    - the coefficients of the monic gcd (elements of L, with coordinates
      in K_0 on the monomials a^e, e_j < d_j) are reconstructed: in t
      (r = 1) by rational function reconstruction from images at points
      tau (all having one common denominator, made monic, which is found
      first and is the coefficient of the leading monomial), then over Q by
      the Chinese remainder theorem and rational reconstruction. A
      reconstruction which predicts the image of the next prime is
      verified by the caller (trial division over L): the result is exact,
      and when no verified result is found within the bounds, GR_UNABLE is
      returned.

    Only r <= 1 is handled (GR_UNABLE for more transcendental generators).
*/

#include <string.h>
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpq.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"
#include "nmod_mat.h"
#include "nmod_mpoly.h"
#include "fq_nmod.h"
#include "fq_nmod_poly.h"
#include "fq_nmod_mpoly.h"
#include "fmpz_vec.h"
#include "fmpz_mpoly.h"
#include "fmpz_mpoly_q.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

#define AVAR(FF, j) ((FF)->n + (FF)->k - (j))
#define TVAR(FF, i) ((FF)->n + (FF)->k + (i))

#define FLAT_GCD_THETA_TRIES 4
#define FLAT_GCD_POINT_TRIES 8        /* consecutive bad points before giving up a prime */
#define FLAT_GCD_MAX_POINTS 4096
#define FLAT_GCD_VERIFY_FAILURES 4

/* the size of the primes (0: the default of FLINT_BITS - 2 bits); small
   primes for testing, where unlucky primes and points and factorizations
   of the moduli are frequent */
FLINT_TLS_PREFIX slong _gr_mpoly_flat_gcd_prime_bits = 0;
/* (0: no size cutoffs, for testing) */
FLINT_TLS_PREFIX int _gr_mpoly_flat_gcd_cutoffs = 1;

/* ------------------------------------------------------------------------ */
/* the algebra R = F_p[a] / (m_1, ..., m_k) and its factorization           */
/* ------------------------------------------------------------------------ */

typedef struct
{
    nmod_t mod;
    slong k;
    slong D;
    slong * deg;        /* d_1, ..., d_k */
    slong * Dl;         /* Dl[j] = d_1 ... d_j (Dl[0] = 1) */
    nn_ptr * mcoef;     /* mcoef[j - 1]: the d_j lower coefficients of the monic m_j, vectors of length Dl[j - 1] */
    int identity;       /* theta = a_1 (k <= 1): V = identity */
    nmod_mat_t V;       /* column i: the coordinates of theta^i */
    nmod_mat_t Vinv;
    nmod_poly_t mu;
    slong nfac;
    nmod_poly_struct * fac;
    fq_nmod_ctx_struct * fq;      /* (for the factors of degree >= 2) */
    nmod_poly_struct * idem;      /* idempotents modulo mu */
}
_rp_struct;

static void
_rp_init(_rp_struct * R, ulong p, slong k, const slong * deg)
{
    slong j;
    nmod_init(&R->mod, p);
    R->k = k;
    R->deg = flint_malloc(FLINT_MAX(k, 1) * sizeof(slong));
    R->Dl = flint_malloc((k + 1) * sizeof(slong));
    R->mcoef = flint_calloc(FLINT_MAX(k, 1), sizeof(nn_ptr));
    R->Dl[0] = 1;
    for (j = 1; j <= k; j++)
    {
        R->deg[j - 1] = deg[j - 1];
        R->Dl[j] = R->Dl[j - 1] * deg[j - 1];
    }
    R->D = R->Dl[k];
    R->identity = (k <= 1);
    nmod_mat_init(R->V, 0, 0, p);
    nmod_mat_init(R->Vinv, 0, 0, p);
    nmod_poly_init(R->mu, p);
    R->nfac = 0;
    R->fac = NULL;
    R->fq = NULL;
    R->idem = NULL;
}

static void
_rp_clear(_rp_struct * R)
{
    slong j;
    for (j = 0; j < R->k; j++)
        flint_free(R->mcoef[j]);
    flint_free(R->mcoef);
    flint_free(R->deg);
    flint_free(R->Dl);
    nmod_mat_clear(R->V);
    nmod_mat_clear(R->Vinv);
    nmod_poly_clear(R->mu);
    for (j = 0; j < R->nfac; j++)
    {
        if (R->fac[j].length > 2)
            fq_nmod_ctx_clear(R->fq + j);
        nmod_poly_clear(R->fac + j);
        nmod_poly_clear(R->idem + j);
    }
    flint_free(R->fac);
    flint_free(R->idem);
    flint_free(R->fq);
}

/* res = u v in R_j (vectors of length Dl[j]); res may alias neither */
static void
_rp_mul(nn_ptr res, nn_srcptr u, nn_srcptr v, slong j, const _rp_struct * R)
{
    slong d, B, a, b, i, l;
    nn_ptr w, t;
    nmod_t mod = R->mod;

    if (j == 0)
    {
        res[0] = nmod_mul(u[0], v[0], mod);
        return;
    }

    d = R->deg[j - 1];
    B = R->Dl[j - 1];

    w = flint_calloc((2 * d - 1) * B + B, sizeof(ulong));
    t = w + (2 * d - 1) * B;

    for (a = 0; a < d; a++)
    {
        if (_nmod_vec_is_zero(u + a * B, B))
            continue;
        for (b = 0; b < d; b++)
        {
            if (_nmod_vec_is_zero(v + b * B, B))
                continue;
            _rp_mul(t, u + a * B, v + b * B, j - 1, R);
            _nmod_vec_add(w + (a + b) * B, w + (a + b) * B, t, B, mod);
        }
    }

    /* a_j^d = -sum_i m_{j,i} a_j^i */
    for (l = 2 * d - 2; l >= d; l--)
    {
        if (_nmod_vec_is_zero(w + l * B, B))
            continue;
        for (i = 0; i < d; i++)
        {
            nn_srcptr m = R->mcoef[j - 1] + i * B;
            if (_nmod_vec_is_zero(m, B))
                continue;
            _rp_mul(t, w + l * B, m, j - 1, R);
            _nmod_vec_sub(w + (l - d + i) * B, w + (l - d + i) * B, t, B, mod);
        }
    }

    _nmod_vec_set(res, w, d * B);
    flint_free(w);
}

/* index of a monomial with reduced exponents e (e[j - 1] the exponent of a_j), or -1 */
static slong
_rp_index(const ulong * e, slong j, const _rp_struct * R)
{
    slong i, idx = 0;
    for (i = j; i >= 1; i--)
    {
        if (e[i - 1] >= (ulong) R->deg[i - 1])
            return -1;
        idx = idx * R->deg[i - 1] + e[i - 1];
    }
    return idx;
}

/* vec += c a^e in R_j, e arbitrary (the levels below j set up) */
static void
_rp_add_term(nn_ptr vec, const ulong * e, ulong c, slong j, const _rp_struct * R)
{
    slong idx = _rp_index(e, j, R), i, len = R->Dl[j];
    nn_ptr m, g, t;
    ulong q;

    if (idx >= 0)
    {
        vec[idx] = nmod_add(vec[idx], c, R->mod);
        return;
    }

    /* (unreduced: the product of the powers of the generators) */
    m = flint_calloc(3 * len, sizeof(ulong));
    g = m + len;
    t = g + len;
    m[0] = 1;
    for (i = 1; i <= j; i++)
    {
        slong gi;
        /* g = a_i in R_j */
        _nmod_vec_zero(g, len);
        if (R->deg[i - 1] >= 2)
            gi = R->Dl[i - 1];
        else
            gi = -1;
        if (gi >= 0)
            g[gi] = 1;
        else
        {
            /* a_i = -m_{i,0} (linear modulus) */
            _nmod_vec_neg(g, R->mcoef[i - 1], R->Dl[i - 1], R->mod);
        }
        for (q = 0; q < e[i - 1]; q++)
        {
            _rp_mul(t, m, g, j, R);
            _nmod_vec_set(m, t, len);
        }
    }
    _nmod_vec_scalar_addmul_nmod(vec, m, len, c, R->mod);
    flint_free(m);
}

/* the power table of tau: tpow[i][e] = tau_i^e, for e <= maxdeg[i] */
typedef struct
{
    slong r;
    nn_ptr * pow;
    slong * len;
}
_tpow_struct;

static void
_tpow_init(_tpow_struct * P, const ulong * tau, slong r, const slong * maxdeg, nmod_t mod)
{
    slong i, e;
    P->r = r;
    P->pow = flint_malloc(FLINT_MAX(r, 1) * sizeof(nn_ptr));
    P->len = flint_malloc(FLINT_MAX(r, 1) * sizeof(slong));
    for (i = 0; i < r; i++)
    {
        P->len[i] = maxdeg[i] + 1;
        P->pow[i] = flint_malloc(P->len[i] * sizeof(ulong));
        P->pow[i][0] = 1;
        for (e = 1; e <= maxdeg[i]; e++)
            P->pow[i][e] = nmod_mul(P->pow[i][e - 1], tau[i], mod);
    }
}

static void
_tpow_clear(_tpow_struct * P)
{
    slong i;
    for (i = 0; i < P->r; i++)
        flint_free(P->pow[i]);
    flint_free(P->pow);
    flint_free(P->len);
}

/* c tau^f modulo p for a term with coefficient c and exponents f (Z layout) */
static ulong
_term_value(const fmpz_t c, const ulong * f, const gr_mpoly_flat_field_struct * FF, const _tpow_struct * P, nmod_t mod)
{
    ulong v = fmpz_get_nmod(c, mod);
    slong i;
    for (i = 0; i < FF->r; i++)
    {
        ulong e = f[TVAR(FF, i)];
        if (e != 0)
            v = nmod_mul(v, P->pow[i][e], mod);
    }
    return v;
}

/*
    Sets up R at (p, tau): the moduli, then (k >= 2) a primitive element
    theta with squarefree minimal polynomial, the factors and the
    idempotents. Returns 0 if (p, tau) is not usable.
*/
static int
_rp_setup(_rp_struct * R, const gr_mpoly_flat_field_struct * FF, const _tpow_struct * P, flint_rand_t state)
{
    slong k = FF->k, nz = FF->n + FF->k + FF->r, j, i, D;
    ulong * f = flint_malloc(nz * sizeof(ulong));
    ulong * e = flint_malloc(FLINT_MAX(k, 1) * sizeof(ulong));
    nmod_t mod = R->mod;
    int ok = 1;

    /* the moduli, monic */
    for (j = 1; j <= k && ok; j++)
    {
        const fmpz_mpoly_struct * M = FF->M + j - 1;
        slong d = R->deg[j - 1], B = R->Dl[j - 1];
        nn_ptr full = flint_calloc((d + 1) * B, sizeof(ulong));
        ulong lc, lcinv;

        for (i = 0; i < M->length; i++)
        {
            slong l;
            ulong v;
            fmpz_mpoly_get_term_exp_ui(f, M, i, FF->Z);
            v = _term_value(M->coeffs + i, f, FF, P, mod);
            if (v == 0)
                continue;
            for (l = 1; l < j; l++)
                e[l - 1] = f[AVAR(FF, l)];
            if (f[AVAR(FF, j)] > (ulong) d)
            {
                ok = 0;
                break;
            }
            _rp_add_term(full + f[AVAR(FF, j)] * B, e, v, j - 1, R);
        }

        /* the leading coefficient must be a nonzero constant of R_{j-1} */
        if (ok)
        {
            lc = full[d * B];
            if (lc == 0 || !_nmod_vec_is_zero(full + d * B + 1, B - 1))
                ok = 0;
        }

        if (ok)
        {
            lcinv = nmod_inv(lc, mod);
            R->mcoef[j - 1] = flint_malloc(d * B * sizeof(ulong));
            _nmod_vec_scalar_mul_nmod(R->mcoef[j - 1], full, d * B, lcinv, mod);
        }

        flint_free(full);
    }

    flint_free(f);
    flint_free(e);

    if (!ok)
        return 0;

    D = R->D;

    if (k == 0)
    {
        nmod_poly_set_coeff_ui(R->mu, 1, 1);
    }
    else if (k == 1)
    {
        nmod_poly_fit_length(R->mu, D + 1);
        for (i = 0; i < D; i++)
            nmod_poly_set_coeff_ui(R->mu, i, R->mcoef[0][i]);
        nmod_poly_set_coeff_ui(R->mu, D, 1);
        if (!nmod_poly_is_squarefree(R->mu))
            return 0;
    }
    else
    {
        slong attempt;
        nn_ptr theta, cur, nxt;
        nmod_mat_t rhs, sol;

        theta = flint_malloc(3 * D * sizeof(ulong));
        cur = theta + D;
        nxt = cur + D;
        nmod_mat_init(R->V, D, D, mod.n);
        nmod_mat_init(R->Vinv, D, D, mod.n);
        nmod_mat_init(rhs, D, 1, mod.n);
        nmod_mat_init(sol, D, 1, mod.n);

        ok = 0;
        for (attempt = 0; attempt < FLAT_GCD_THETA_TRIES && !ok; attempt++)
        {
            /* theta = a_k + sum_{j<k} c_j a_j */
            _nmod_vec_zero(theta, D);
            for (j = 1; j <= k; j++)
            {
                ulong c = (j == k) ? 1 : n_randint(state, mod.n);
                if (R->deg[j - 1] >= 2)
                    theta[R->Dl[j - 1]] = nmod_add(theta[R->Dl[j - 1]], c, mod);
                else
                    _nmod_vec_scalar_addmul_nmod(theta, R->mcoef[j - 1], R->Dl[j - 1], nmod_neg(c, mod), mod);
            }

            _nmod_vec_zero(cur, D);
            cur[0] = 1;
            for (i = 0; i <= D; i++)
            {
                slong l;
                if (i < D)
                    for (l = 0; l < D; l++)
                        nmod_mat_entry(R->V, l, i) = cur[l];
                else
                    for (l = 0; l < D; l++)
                        nmod_mat_entry(rhs, l, 0) = nmod_neg(cur[l], mod);
                _rp_mul(nxt, cur, theta, k, R);
                FLINT_SWAP(nn_ptr, cur, nxt);
            }

            if (!nmod_mat_inv(R->Vinv, R->V))
                continue;

            /* mu = x^D + sum sol_i x^i with V sol = -theta^D */
            nmod_mat_mul(sol, R->Vinv, rhs);
            nmod_poly_zero(R->mu);
            for (i = 0; i < D; i++)
                nmod_poly_set_coeff_ui(R->mu, i, nmod_mat_entry(sol, i, 0));
            nmod_poly_set_coeff_ui(R->mu, D, 1);

            if (!nmod_poly_is_squarefree(R->mu))
                break;   /* (R is not reduced: whatever theta) */

            ok = 1;
        }

        nmod_mat_clear(rhs);
        nmod_mat_clear(sol);
        flint_free(theta);
        R->identity = 0;

        if (!ok)
            return 0;
    }

    /* the factors of mu, their fields and the idempotents */
    {
        nmod_poly_factor_t fac;
        nmod_poly_t c, g, s, t;

        nmod_poly_factor_init(fac);
        if (D == 2 && mod.n > 2)
        {
            /* (a quadratic: by the discriminant) */
            ulong b = R->mu->coeffs[1], c0 = R->mu->coeffs[0], disc, sq;
            disc = nmod_sub(nmod_mul(b, b, mod), nmod_mul(4 % mod.n, c0, mod), mod);
            sq = n_sqrtmod(disc, mod.n);
            if (sq == 0)
                nmod_poly_factor_insert(fac, R->mu, 1);
            else
            {
                ulong h = nmod_inv(2, mod), r0, r1;
                nmod_poly_t lin;
                nmod_poly_init_mod(lin, mod);
                r0 = nmod_mul(nmod_sub(sq, b, mod), h, mod);
                r1 = nmod_mul(nmod_sub(nmod_neg(sq, mod), b, mod), h, mod);
                nmod_poly_set_coeff_ui(lin, 1, 1);
                nmod_poly_set_coeff_ui(lin, 0, nmod_neg(r0, mod));
                nmod_poly_factor_insert(fac, lin, 1);
                nmod_poly_set_coeff_ui(lin, 0, nmod_neg(r1, mod));
                nmod_poly_factor_insert(fac, lin, 1);
                nmod_poly_clear(lin);
            }
        }
        else
            nmod_poly_factor(fac, R->mu);
        R->nfac = fac->num;
        R->fac = flint_malloc(fac->num * sizeof(nmod_poly_struct));
        R->idem = flint_malloc(fac->num * sizeof(nmod_poly_struct));
        R->fq = flint_malloc(fac->num * sizeof(fq_nmod_ctx_struct));
        nmod_poly_init_mod(c, mod);
        nmod_poly_init_mod(g, mod);
        nmod_poly_init_mod(s, mod);
        nmod_poly_init_mod(t, mod);

        for (i = 0; i < fac->num; i++)
        {
            nmod_poly_init_mod(R->fac + i, mod);
            nmod_poly_init_mod(R->idem + i, mod);
            nmod_poly_make_monic(R->fac + i, fac->p + i);
            if (R->fac[i].length > 2)
                fq_nmod_ctx_init_modulus(R->fq + i, R->fac + i, "z");

            if (fac->num == 1)
            {
                nmod_poly_one(R->idem + i);
            }
            else
            {
                /* e_i = c (c^(-1) mod f_i), c = mu / f_i */
                nmod_poly_div(c, R->mu, R->fac + i);
                nmod_poly_xgcd(g, s, t, c, R->fac + i);
                nmod_poly_mulmod(R->idem + i, c, s, R->mu);
            }
        }

        nmod_poly_clear(c);
        nmod_poly_clear(g);
        nmod_poly_clear(s);
        nmod_poly_clear(t);
        nmod_poly_factor_clear(fac);
    }

    return 1;
}

/* theta-coordinates (length D) of the element with a-coordinates w */
static void
_rp_to_theta(nn_ptr res, nn_srcptr w, const _rp_struct * R)
{
    slong i, D = R->D;

    if (R->identity)
    {
        _nmod_vec_set(res, w, D);
        return;
    }

    for (i = 0; i < D; i++)
        res[i] = _nmod_vec_dot(nmod_mat_entry_ptr(R->Vinv, i, 0), w, D, R->mod, _nmod_vec_dot_params(D, R->mod));
}

static void
_rp_from_theta(nn_ptr res, nn_srcptr w, const _rp_struct * R)
{
    slong i, D = R->D;

    if (R->identity)
    {
        _nmod_vec_set(res, w, D);
        return;
    }

    for (i = 0; i < D; i++)
        res[i] = _nmod_vec_dot(nmod_mat_entry_ptr(R->V, i, 0), w, D, R->mod, _nmod_vec_dot_params(D, R->mod));
}

/* ------------------------------------------------------------------------ */
/* images of polynomials                                                    */
/* ------------------------------------------------------------------------ */

/* a polynomial over R in x: its monomials (n exponents each, lex
   decreasing) with coefficient vectors of length D (a-coordinates) */
typedef struct
{
    slong length;
    slong alloc;
    slong n;
    slong D;
    ulong * exps;
    ulong * vals;
}
_rpoly_struct;

static void
_rpoly_init(_rpoly_struct * A, slong n, slong D)
{
    A->length = 0;
    A->alloc = 0;
    A->n = n;
    A->D = D;
    A->exps = NULL;
    A->vals = NULL;
}

static void
_rpoly_clear(_rpoly_struct * A)
{
    flint_free(A->exps);
    flint_free(A->vals);
}

static void
_rpoly_fit_length(_rpoly_struct * A, slong len)
{
    if (len > A->alloc)
    {
        slong a = FLINT_MAX(len, 2 * A->alloc);
        A->exps = flint_realloc(A->exps, a * FLINT_MAX(A->n, 1) * sizeof(ulong));
        A->vals = flint_realloc(A->vals, a * A->D * sizeof(ulong));
        A->alloc = a;
    }
}

/* lex comparison of exponent vectors */
static int
_exp_cmp(const ulong * a, const ulong * b, slong n)
{
    slong i;
    for (i = 0; i < n; i++)
        if (a[i] != b[i])
            return (a[i] > b[i]) ? 1 : -1;
    return 0;
}

/* the image of the flat polynomial P at (p, tau) (the terms of P are in
   lex order with the x first, so those of one monomial in x are
   consecutive) */
static void
_rpoly_image(_rpoly_struct * A, const fmpz_mpoly_t P, const gr_mpoly_flat_field_struct * FF,
                const _tpow_struct * T, const _rp_struct * R)
{
    slong n = FF->n, k = FF->k, nz = n + k + FF->r, D = R->D, i, l;
    ulong * f = flint_malloc(nz * sizeof(ulong));
    ulong * e = flint_malloc(FLINT_MAX(k, 1) * sizeof(ulong));

    A->length = 0;

    for (i = 0; i < P->length; i++)
    {
        ulong v;
        fmpz_mpoly_get_term_exp_ui(f, P, i, FF->Z);
        v = _term_value(P->coeffs + i, f, FF, T, R->mod);
        if (v == 0)
            continue;

        if (A->length == 0 || _exp_cmp(A->exps + (A->length - 1) * n, f, n) != 0)
        {
            _rpoly_fit_length(A, A->length + 1);
            for (l = 0; l < n; l++)
                A->exps[A->length * n + l] = f[l];
            _nmod_vec_zero(A->vals + A->length * D, D);
            A->length++;
        }

        for (l = 1; l <= k; l++)
            e[l - 1] = f[AVAR(FF, l)];
        _rp_add_term(A->vals + (A->length - 1) * D, e, v, k, R);
    }

    /* (drop the monomials whose coefficients vanish) */
    for (i = l = 0; i < A->length; i++)
    {
        if (_nmod_vec_is_zero(A->vals + i * D, D))
            continue;
        if (i != l)
        {
            memcpy(A->exps + l * n, A->exps + i * n, n * sizeof(ulong));
            _nmod_vec_set(A->vals + l * D, A->vals + i * D, D);
        }
        l++;
    }
    A->length = l;

    flint_free(f);
    flint_free(e);
}

/* the component i (an element of F_p[theta]/(f_i), as a polynomial) of the
   element with theta-coordinates w */
static void
_component(nmod_poly_t res, nn_srcptr w, slong i, const _rp_struct * R)
{
    nmod_poly_t u;
    u->coeffs = (nn_ptr) w;
    u->length = R->D;
    u->alloc = R->D;
    u->mod = R->mod;
    _nmod_poly_normalise(u);
    nmod_poly_rem(res, u, R->fac + i);
}

/*
    G = the gcd over R of A and B (images, nonzero), monic in lex in
    each factor. Returns 1 on success, 0 if the image is unusable: the
    leading coefficient of A or B vanishes in some factor, or the
    lex-leading monomials of the gcds differ between the factors.
*/
static int
_rpoly_gcd(_rpoly_struct * G, const _rpoly_struct * A, const _rpoly_struct * B, const _rp_struct * R)
{
    slong n = A->n, D = R->D, nf = R->nfac, i, j, l;
    nn_ptr wt = flint_malloc(D * sizeof(ulong));
    nmod_poly_t c;
    /* the gcd of each factor: monomials and values */
    slong * glen = flint_malloc(nf * sizeof(slong));
    ulong ** gexp = flint_calloc(nf, sizeof(ulong *));
    nmod_poly_struct ** gval = flint_calloc(nf, sizeof(nmod_poly_struct *));
    int ok = 1;

    nmod_poly_init_mod(c, R->mod);

    for (i = 0; i < nf && ok; i++)
    {
        slong di = R->fac[i].length - 1;
        const _rpoly_struct * AB[2];
        AB[0] = A;
        AB[1] = B;

        if (n == 1 && di == 1)
        {
            nmod_poly_t P[2], g;
            slong s;
            for (s = 0; s < 2; s++)
            {
                const _rpoly_struct * X = AB[s];
                nmod_poly_init_mod(P[s], R->mod);
                for (l = 0; l < X->length; l++)
                {
                    _rp_to_theta(wt, X->vals + l * D, R);
                    _component(c, wt, i, R);
                    nmod_poly_set_coeff_ui(P[s], X->exps[l], (c->length == 0) ? 0 : c->coeffs[0]);
                }
                if (nmod_poly_degree(P[s]) != (slong) X->exps[0])
                    ok = 0;
            }
            if (ok)
            {
                nmod_poly_init_mod(g, R->mod);
                nmod_poly_gcd(g, P[0], P[1]);
                nmod_poly_make_monic(g, g);
                glen[i] = 0;
                gexp[i] = flint_malloc(g->length * sizeof(ulong));
                gval[i] = flint_malloc(g->length * sizeof(nmod_poly_struct));
                for (l = g->length - 1; l >= 0; l--)
                {
                    if (g->coeffs[l] == 0)
                        continue;
                    gexp[i][glen[i]] = l;
                    nmod_poly_init_mod(gval[i] + glen[i], R->mod);
                    nmod_poly_set_coeff_ui(gval[i] + glen[i], 0, g->coeffs[l]);
                    glen[i]++;
                }
                nmod_poly_clear(g);
            }
            nmod_poly_clear(P[0]);
            nmod_poly_clear(P[1]);
        }
        else if (n == 1)
        {
            fq_nmod_ctx_struct * fq = R->fq + i;
            fq_nmod_poly_t P[2], g;
            fq_nmod_t u;
            slong s;
            fq_nmod_init(u, fq);
            for (s = 0; s < 2; s++)
            {
                const _rpoly_struct * X = AB[s];
                fq_nmod_poly_init(P[s], fq);
                for (l = 0; l < X->length; l++)
                {
                    _rp_to_theta(wt, X->vals + l * D, R);
                    _component(u, wt, i, R);
                    fq_nmod_poly_set_coeff(P[s], X->exps[l], u, fq);
                }
                if (fq_nmod_poly_degree(P[s], fq) != (slong) X->exps[0])
                    ok = 0;
            }
            if (ok)
            {
                fq_nmod_poly_init(g, fq);
                fq_nmod_poly_gcd(g, P[0], P[1], fq);
                glen[i] = 0;
                gexp[i] = flint_malloc(g->length * sizeof(ulong));
                gval[i] = flint_malloc(g->length * sizeof(nmod_poly_struct));
                for (l = g->length - 1; l >= 0; l--)
                {
                    if (fq_nmod_is_zero(g->coeffs + l, fq))
                        continue;
                    gexp[i][glen[i]] = l;
                    nmod_poly_init_mod(gval[i] + glen[i], R->mod);
                    nmod_poly_set(gval[i] + glen[i], g->coeffs + l);
                    glen[i]++;
                }
                fq_nmod_poly_clear(g, fq);
            }
            fq_nmod_poly_clear(P[0], fq);
            fq_nmod_poly_clear(P[1], fq);
            fq_nmod_clear(u, fq);
        }
        else if (di == 1)
        {
            nmod_mpoly_ctx_t mctx;
            nmod_mpoly_t P[2], g;
            slong s;
            nmod_mpoly_ctx_init(mctx, n, ORD_LEX, R->mod.n);
            for (s = 0; s < 2; s++)
            {
                const _rpoly_struct * X = AB[s];
                nmod_mpoly_init(P[s], mctx);
                for (l = 0; l < X->length; l++)
                {
                    _rp_to_theta(wt, X->vals + l * D, R);
                    _component(c, wt, i, R);
                    if (c->length != 0)
                        nmod_mpoly_push_term_ui_ui(P[s], c->coeffs[0], X->exps + l * n, mctx);
                    else if (l == 0)
                        ok = 0;
                }
            }
            nmod_mpoly_init(g, mctx);
            if (ok && !nmod_mpoly_gcd(g, P[0], P[1], mctx))
                ok = 0;
            if (ok)
            {
                glen[i] = g->length;
                gexp[i] = flint_malloc(FLINT_MAX(g->length, 1) * n * sizeof(ulong));
                gval[i] = flint_malloc(FLINT_MAX(g->length, 1) * sizeof(nmod_poly_struct));
                for (l = 0; l < g->length; l++)
                {
                    nmod_mpoly_get_term_exp_ui(gexp[i] + l * n, g, l, mctx);
                    nmod_poly_init_mod(gval[i] + l, R->mod);
                    nmod_poly_set_coeff_ui(gval[i] + l, 0, g->coeffs[l]);
                }
            }
            nmod_mpoly_clear(g, mctx);
            nmod_mpoly_clear(P[0], mctx);
            nmod_mpoly_clear(P[1], mctx);
            nmod_mpoly_ctx_clear(mctx);
        }
        else
        {
            fq_nmod_ctx_struct * fq = R->fq + i;
            fq_nmod_mpoly_ctx_t mctx;
            fq_nmod_mpoly_t P[2], g;
            fq_nmod_t u;
            slong s;
            fq_nmod_mpoly_ctx_init(mctx, n, ORD_LEX, fq);
            fq_nmod_init(u, fq);
            for (s = 0; s < 2; s++)
            {
                const _rpoly_struct * X = AB[s];
                fq_nmod_mpoly_init(P[s], mctx);
                for (l = 0; l < X->length; l++)
                {
                    _rp_to_theta(wt, X->vals + l * D, R);
                    _component(u, wt, i, R);
                    if (!fq_nmod_is_zero(u, fq))
                        fq_nmod_mpoly_push_term_fq_nmod_ui(P[s], u, X->exps + l * n, mctx);
                    else if (l == 0)
                        ok = 0;
                }
            }
            fq_nmod_mpoly_init(g, mctx);
            if (ok && !fq_nmod_mpoly_gcd(g, P[0], P[1], mctx))
                ok = 0;
            if (ok)
            {
                glen[i] = g->length;
                gexp[i] = flint_malloc(FLINT_MAX(g->length, 1) * n * sizeof(ulong));
                gval[i] = flint_malloc(FLINT_MAX(g->length, 1) * sizeof(nmod_poly_struct));
                for (l = 0; l < g->length; l++)
                {
                    fq_nmod_mpoly_get_term_exp_ui(gexp[i] + l * n, g, l, mctx);
                    fq_nmod_mpoly_get_term_coeff_fq_nmod(u, g, l, mctx);
                    nmod_poly_init_mod(gval[i] + l, R->mod);
                    nmod_poly_set(gval[i] + l, u);
                }
            }
            fq_nmod_mpoly_clear(g, mctx);
            fq_nmod_mpoly_clear(P[0], mctx);
            fq_nmod_mpoly_clear(P[1], mctx);
            fq_nmod_clear(u, fq);
            fq_nmod_mpoly_ctx_clear(mctx);
        }

        if (!ok)
        {
            /* (factor i has no gcd allocated) */
            glen[i] = 0;
            nf = i + 1;
            break;
        }

        /* the leading monomials must agree */
        if (glen[i] == 0 || (i > 0 && _exp_cmp(gexp[i], gexp[0], n) != 0))
        {
            ok = 0;
            nf = i + 1;
            break;
        }
    }

    if (ok)
    {
        /* the union of the monomials (the gcds are sorted, lex decreasing),
           combined by the idempotents */
        slong * pos = flint_calloc(nf, sizeof(slong));
        nn_ptr acc = flint_malloc(D * sizeof(ulong));
        nmod_poly_t s, tt;
        nmod_poly_init_mod(s, R->mod);
        nmod_poly_init_mod(tt, R->mod);

        G->length = 0;
        while (1)
        {
            const ulong * best = NULL;
            for (i = 0; i < nf; i++)
                if (pos[i] < glen[i] && (best == NULL || _exp_cmp(gexp[i] + pos[i] * n, best, n) > 0))
                    best = gexp[i] + pos[i] * n;
            if (best == NULL)
                break;

            _rpoly_fit_length(G, G->length + 1);
            memcpy(G->exps + G->length * n, best, n * sizeof(ulong));

            nmod_poly_zero(s);
            for (i = 0; i < nf; i++)
            {
                if (pos[i] < glen[i] && _exp_cmp(gexp[i] + pos[i] * n, G->exps + G->length * n, n) == 0)
                {
                    if (nf == 1)
                        nmod_poly_set(s, gval[i] + pos[i]);
                    else
                    {
                        nmod_poly_mulmod(tt, gval[i] + pos[i], R->idem + i, R->mu);
                        nmod_poly_add(s, s, tt);
                    }
                    pos[i]++;
                }
            }

            _nmod_vec_zero(acc, D);
            for (l = 0; l < s->length; l++)
                acc[l] = s->coeffs[l];
            _rp_from_theta(G->vals + G->length * D, acc, R);
            G->length++;
        }

        nmod_poly_clear(s);
        nmod_poly_clear(tt);
        flint_free(pos);
        flint_free(acc);
    }

    for (i = 0; i < nf; i++)
    {
        if (gval[i] != NULL)
        {
            for (j = 0; j < glen[i]; j++)
                nmod_poly_clear(gval[i] + j);
        }
        flint_free(gval[i]);
        flint_free(gexp[i]);
    }
    flint_free(gval);
    flint_free(gexp);
    flint_free(glen);
    flint_free(wt);
    nmod_poly_clear(c);
    return ok;
}

/* ------------------------------------------------------------------------ */
/* reconstruction                                                           */
/* ------------------------------------------------------------------------ */

/* the images at the points of one prime, on a common skeleton */
typedef struct
{
    slong n;
    slong D;
    slong len;          /* monomials in x of the skeleton */
    ulong * exps;
    slong npts;
    slong alloc_pts;
    ulong * pts;        /* the points tau */
    nn_ptr * vals;      /* vals[i]: len * D values at point i */
}
_pimg_struct;

static void
_pimg_init(_pimg_struct * S, slong n, slong D)
{
    S->n = n;
    S->D = D;
    S->len = 0;
    S->exps = NULL;
    S->npts = 0;
    S->alloc_pts = 0;
    S->pts = NULL;
    S->vals = NULL;
}

static void
_pimg_reset(_pimg_struct * S)
{
    slong i;
    for (i = 0; i < S->npts; i++)
        flint_free(S->vals[i]);
    S->npts = 0;
    S->len = 0;
    flint_free(S->exps);
    S->exps = NULL;
}

static void
_pimg_clear(_pimg_struct * S)
{
    _pimg_reset(S);
    flint_free(S->pts);
    flint_free(S->vals);
}

/* adds the image G at the point tau, merging the skeletons */
static void
_pimg_add(_pimg_struct * S, const _rpoly_struct * G, ulong tau)
{
    slong n = S->n, D = S->D, i, a, b, m;
    ulong * exps;
    slong * mapS, * mapG;

    /* the merged skeleton */
    exps = flint_malloc((S->len + G->length) * FLINT_MAX(n, 1) * sizeof(ulong));
    mapS = flint_malloc(FLINT_MAX(S->len, 1) * sizeof(slong));
    mapG = flint_malloc(FLINT_MAX(G->length, 1) * sizeof(slong));
    a = b = m = 0;
    while (a < S->len || b < G->length)
    {
        int c;
        if (a == S->len)
            c = -1;
        else if (b == G->length)
            c = 1;
        else
            c = _exp_cmp(S->exps + a * n, G->exps + b * n, n);
        if (c >= 0)
        {
            memcpy(exps + m * n, S->exps + a * n, n * sizeof(ulong));
            mapS[a++] = m;
            if (c == 0)
                mapG[b++] = m;
        }
        else
        {
            memcpy(exps + m * n, G->exps + b * n, n * sizeof(ulong));
            mapG[b++] = m;
        }
        m++;
    }

    if (m != S->len)
    {
        for (i = 0; i < S->npts; i++)
        {
            nn_ptr v = flint_calloc(m * D, sizeof(ulong));
            for (a = 0; a < S->len; a++)
                _nmod_vec_set(v + mapS[a] * D, S->vals[i] + a * D, D);
            flint_free(S->vals[i]);
            S->vals[i] = v;
        }
    }
    flint_free(S->exps);
    S->exps = exps;
    S->len = m;

    if (S->npts == S->alloc_pts)
    {
        S->alloc_pts = FLINT_MAX(8, 2 * S->alloc_pts);
        S->pts = flint_realloc(S->pts, S->alloc_pts * sizeof(ulong));
        S->vals = flint_realloc(S->vals, S->alloc_pts * sizeof(nn_ptr));
    }
    S->pts[S->npts] = tau;
    S->vals[S->npts] = flint_calloc(m * D, sizeof(ulong));
    for (b = 0; b < G->length; b++)
        _nmod_vec_set(S->vals[S->npts] + mapG[b] * D, G->vals + b * D, D);
    S->npts++;

    flint_free(mapS);
    flint_free(mapG);
}

/*
    Maximal quotient rational reconstruction: n / d = u modulo m
    (deg u < deg m = N), with deg n + deg d < N, d(0) arbitrary; returns
    0 if none is found with gcd(d, m) = 1.
*/
static int
_nmod_poly_ratrecon(nmod_poly_t num, nmod_poly_t den, const nmod_poly_t u, const nmod_poly_t m)
{
    nmod_poly_t r0, r1, s0, s1, q, t;
    slong N = nmod_poly_degree(m), bestq = -1;
    int found = 0;

    if (u->length == 0)
    {
        nmod_poly_zero(num);
        nmod_poly_one(den);
        return 1;
    }

    nmod_poly_init_mod(r0, m->mod);
    nmod_poly_init_mod(r1, m->mod);
    nmod_poly_init_mod(s0, m->mod);
    nmod_poly_init_mod(s1, m->mod);
    nmod_poly_init_mod(q, m->mod);
    nmod_poly_init_mod(t, m->mod);

    nmod_poly_set(r0, m);
    nmod_poly_set(r1, u);
    nmod_poly_zero(s0);
    nmod_poly_one(s1);

    /* invariant r_i = s_i u mod m; the candidate (r1, s1) before the
       division with the largest quotient */
    while (r1->length > 0)
    {
        nmod_poly_divrem(q, t, r0, r1);
        if (nmod_poly_degree(r1) + nmod_poly_degree(s1) < N && nmod_poly_degree(q) > bestq)
        {
            bestq = nmod_poly_degree(q);
            nmod_poly_set(num, r1);
            nmod_poly_set(den, s1);
            found = 1;
        }
        nmod_poly_swap(r0, r1);
        nmod_poly_swap(r1, t);
        nmod_poly_mul(t, q, s1);
        nmod_poly_sub(t, s0, t);
        nmod_poly_swap(s0, s1);
        nmod_poly_swap(s1, t);
    }

    if (found)
    {
        nmod_poly_gcd(t, den, m);
        if (nmod_poly_degree(t) != 0)
            found = 0;
    }

    if (found)
    {
        ulong c = nmod_inv(den->coeffs[den->length - 1], m->mod);
        nmod_poly_scalar_mul_nmod(num, num, c);
        nmod_poly_scalar_mul_nmod(den, den, c);
    }

    nmod_poly_clear(r0);
    nmod_poly_clear(r1);
    nmod_poly_clear(s0);
    nmod_poly_clear(s1);
    nmod_poly_clear(q);
    nmod_poly_clear(t);
    return found;
}

/*
    Reconstructs in t (r = 1) the slots of S from its first N - 1 points,
    checked at the last one: Gp = sum num_s(t) a^e x^m over Z with
    coefficients in [0, p), num_s = den c_s, den the common denominator
    (monic). Returns 0 if the reconstruction fails (more points are needed).
*/
static int
_pimg_reconstruct(fmpz_mpoly_t Gp, slong * dden, const _pimg_struct * S,
                    const gr_mpoly_flat_field_struct * FF, const _rp_struct * R)
{
    slong N = S->npts, D = S->D, n = S->n, nslots = S->len * D, s, i, nz = FF->n + FF->k + FF->r;
    nmod_t mod = R->mod;
    nmod_poly_t m, u, num, den, Den;
    nn_ptr ys, xs;
    ulong * f;
    ulong check_x;
    int ok = 1;

    if (N < 2)
        return 0;

    nmod_poly_init_mod(m, mod);
    nmod_poly_init_mod(u, mod);
    nmod_poly_init_mod(num, mod);
    nmod_poly_init_mod(den, mod);
    nmod_poly_init_mod(Den, mod);
    ys = flint_malloc(N * sizeof(ulong));
    xs = (nn_ptr) S->pts;
    f = flint_calloc(nz, sizeof(ulong));
    check_x = xs[N - 1];

    nmod_poly_product_roots_nmod_vec(m, xs, N - 1);
    nmod_poly_one(Den);

    /* pass 1: the common denominator */
    for (s = 0; s < nslots && ok; s++)
    {
        ulong chk;
        for (i = 0; i < N; i++)
            ys[i] = nmod_mul(S->vals[i][s], nmod_poly_evaluate_nmod(Den, xs[i]), mod);

        nmod_poly_interpolate_nmod_vec(u, xs, ys, N - 1);
        if (nmod_poly_evaluate_nmod(u, check_x) == ys[N - 1])
            continue;

        if (!_nmod_poly_ratrecon(num, den, u, m))
        {
            ok = 0;
            break;
        }
        /* check: num(x) = den(x) y at the last point */
        chk = nmod_mul(nmod_poly_evaluate_nmod(den, check_x), ys[N - 1], mod);
        if (chk != nmod_poly_evaluate_nmod(num, check_x))
        {
            ok = 0;
            break;
        }
        nmod_poly_mul(Den, Den, den);
        if (nmod_poly_degree(Den) >= N - 1)
            ok = 0;
    }

    /* pass 2: the numerators */
    if (ok)
    {
        fmpz_mpoly_zero(Gp, FF->Z);
        *dden = nmod_poly_degree(Den);

        for (s = 0; s < nslots && ok; s++)
        {
            slong mi = s / D, ai = s % D, l, rem;

            for (i = 0; i < N; i++)
                ys[i] = nmod_mul(S->vals[i][s], nmod_poly_evaluate_nmod(Den, xs[i]), mod);
            nmod_poly_interpolate_nmod_vec(u, xs, ys, N - 1);
            if (nmod_poly_evaluate_nmod(u, check_x) != ys[N - 1])
            {
                ok = 0;
                break;
            }

            if (u->length == 0)
                continue;

            for (l = 0; l < nz; l++)
                f[l] = 0;
            for (l = 0; l < n; l++)
                f[l] = S->exps[mi * n + l];
            rem = ai;
            for (l = 1; l <= FF->k; l++)
            {
                f[AVAR(FF, l)] = rem % R->deg[l - 1];
                rem /= R->deg[l - 1];
            }
            for (l = u->length - 1; l >= 0; l--)
            {
                if (u->coeffs[l] == 0)
                    continue;
                f[TVAR(FF, 0)] = l;
                fmpz_mpoly_push_term_ui_ui(Gp, u->coeffs[l], f, FF->Z);
            }
        }

        if (ok)
        {
            fmpz_mpoly_sort_terms(Gp, FF->Z);
            fmpz_mpoly_combine_like_terms(Gp, FF->Z);
        }
    }

    nmod_poly_clear(m);
    nmod_poly_clear(u);
    nmod_poly_clear(num);
    nmod_poly_clear(den);
    nmod_poly_clear(Den);
    flint_free(ys);
    flint_free(f);
    return ok;
}

/* Gp = the image G (r = 0) as a polynomial over Z with coefficients in [0, p) */
static void
_rpoly_get_flat(fmpz_mpoly_t Gp, const _rpoly_struct * G, const gr_mpoly_flat_field_struct * FF, const _rp_struct * R)
{
    slong n = FF->n, nz = n + FF->k + FF->r, D = R->D, i, a, l;
    ulong * f = flint_calloc(nz, sizeof(ulong));

    fmpz_mpoly_zero(Gp, FF->Z);
    for (i = 0; i < G->length; i++)
    {
        for (a = 0; a < D; a++)
        {
            slong rem = a;
            ulong v = G->vals[i * D + a];
            if (v == 0)
                continue;
            for (l = 0; l < n; l++)
                f[l] = G->exps[i * n + l];
            for (l = 1; l <= FF->k; l++)
            {
                f[AVAR(FF, l)] = rem % R->deg[l - 1];
                rem /= R->deg[l - 1];
            }
            fmpz_mpoly_push_term_ui_ui(Gp, v, f, FF->Z);
        }
    }
    fmpz_mpoly_sort_terms(Gp, FF->Z);
    fmpz_mpoly_combine_like_terms(Gp, FF->Z);
    flint_free(f);
}

/* H = the CRT of H (modulo m, coefficients in [0, m)) and Gp (modulo p),
   on the union of the monomials; m is not updated */
static void
_crt_merge(fmpz_mpoly_t H, const fmpz_t m, const fmpz_mpoly_t Gp, ulong p, const fmpz_mpoly_ctx_t Z)
{
    slong nz = Z->minfo->nvars, a = 0, b = 0;
    ulong * ea = flint_malloc(nz * sizeof(ulong));
    ulong * eb = flint_malloc(nz * sizeof(ulong));
    fmpz_mpoly_t R;
    fmpz_t c, zero;
    fmpz_init(c);
    fmpz_init(zero);
    fmpz_mpoly_init(R, Z);

    while (a < H->length || b < Gp->length)
    {
        int cmp;
        if (a < H->length)
            fmpz_mpoly_get_term_exp_ui(ea, H, a, Z);
        if (b < Gp->length)
            fmpz_mpoly_get_term_exp_ui(eb, Gp, b, Z);
        if (a == H->length)
            cmp = -1;
        else if (b == Gp->length)
            cmp = 1;
        else
            cmp = _exp_cmp(ea, eb, nz);

        if (cmp > 0)
        {
            fmpz_CRT_ui(c, H->coeffs + a, m, 0, p, 0);
            if (!fmpz_is_zero(c))
                fmpz_mpoly_push_term_fmpz_ui(R, c, ea, Z);
            a++;
        }
        else if (cmp < 0)
        {
            fmpz_CRT_ui(c, zero, m, fmpz_get_ui(Gp->coeffs + b), p, 0);
            if (!fmpz_is_zero(c))
                fmpz_mpoly_push_term_fmpz_ui(R, c, eb, Z);
            b++;
        }
        else
        {
            fmpz_CRT_ui(c, H->coeffs + a, m, fmpz_get_ui(Gp->coeffs + b), p, 0);
            if (!fmpz_is_zero(c))
                fmpz_mpoly_push_term_fmpz_ui(R, c, ea, Z);
            a++;
            b++;
        }
    }

    fmpz_mpoly_swap(H, R, Z);
    fmpz_mpoly_clear(R, Z);
    fmpz_clear(c);
    fmpz_clear(zero);
    flint_free(ea);
    flint_free(eb);
}

/* rational reconstruction of the coefficients of H modulo m; C = the
   result with the denominators cleared (over Z, content removed), Q the
   rational coefficients (in the order of the terms of H) */
static int
_ratrecon(fmpz_mpoly_t C, fmpq * Q, const fmpz_mpoly_t H, const fmpz_t m, const fmpz_mpoly_ctx_t Z)
{
    slong i;
    fmpz_t L, t;
    int ok = 1;

    fmpz_init(L);
    fmpz_init(t);
    fmpz_one(L);

    for (i = 0; i < H->length && ok; i++)
    {
        ok = fmpq_reconstruct_fmpz(Q + i, H->coeffs + i, m);
        if (ok)
            fmpz_lcm(L, L, fmpq_denref(Q + i));
    }

    if (ok)
    {
        fmpz_mpoly_set(C, H, Z);
        for (i = 0; i < H->length; i++)
        {
            fmpz_divexact(t, L, fmpq_denref(Q + i));
            fmpz_mul(C->coeffs + i, t, fmpq_numref(Q + i));
        }
        _fmpz_vec_content(t, C->coeffs, C->length);
        if (!fmpz_is_one(t) && !fmpz_is_zero(t))
            _fmpz_vec_scalar_divexact_fmpz(C->coeffs, C->coeffs, C->length, t);
    }

    fmpz_clear(L);
    fmpz_clear(t);
    return ok;
}

/* whether the rational polynomial (H's monomials with the coefficients Q)
   reduces to Gp modulo p */
static int
_matches(const fmpz_mpoly_t H, const fmpq * Q, const fmpz_mpoly_t Gp, ulong p, const fmpz_mpoly_ctx_t Z)
{
    slong nz = Z->minfo->nvars, a = 0, b = 0;
    ulong * ea = flint_malloc(nz * sizeof(ulong));
    ulong * eb = flint_malloc(nz * sizeof(ulong));
    nmod_t mod;
    int ok = 1;

    nmod_init(&mod, p);

    while (ok && (a < H->length || b < Gp->length))
    {
        int cmp;
        ulong va = 0, vb = 0;
        if (a < H->length)
            fmpz_mpoly_get_term_exp_ui(ea, H, a, Z);
        if (b < Gp->length)
            fmpz_mpoly_get_term_exp_ui(eb, Gp, b, Z);
        if (a == H->length)
            cmp = -1;
        else if (b == Gp->length)
            cmp = 1;
        else
            cmp = _exp_cmp(ea, eb, nz);

        if (cmp >= 0)
        {
            ulong d = fmpz_get_nmod(fmpq_denref(Q + a), mod);
            if (d == 0)
            {
                ok = 0;
                break;
            }
            va = nmod_mul(fmpz_get_nmod(fmpq_numref(Q + a), mod), nmod_inv(d, mod), mod);
            a++;
        }
        if (cmp <= 0)
        {
            vb = fmpz_get_ui(Gp->coeffs + b);
            b++;
        }
        ok = (va == vb);
    }

    flint_free(ea);
    flint_free(eb);
    return ok;
}

/* the lex-leading monomial of G (n exponents), compared with the current one */
static int
_lm_cmp(const _rpoly_struct * G, const ulong * lm, slong n)
{
    return _exp_cmp(G->exps, lm, n);
}

/* ------------------------------------------------------------------------ */
/* the algorithm                                                            */
/* ------------------------------------------------------------------------ */

static int
_has_x(const fmpz_mpoly_t P, const gr_mpoly_flat_field_struct * FF)
{
    slong i, n = FF->n;
    int res = 0;
    int * used = flint_malloc(FLINT_MAX(FF->n + FF->k + FF->r, 1) * sizeof(int));
    fmpz_mpoly_used_vars(used, P, FF->Z);
    for (i = 0; i < n; i++)
        res |= used[i];
    flint_free(used);
    return res;
}

/* the degrees of the t in the inputs and the moduli (for the power tables) */
static void
_t_degrees(slong * tdeg, const fmpz_mpoly_t A, const fmpz_mpoly_t B, const gr_mpoly_flat_field_struct * FF)
{
    slong i, j, nz = FF->n + FF->k + FF->r;
    slong * d = flint_malloc(nz * sizeof(slong));
    for (i = 0; i < FF->r; i++)
        tdeg[i] = 0;
    for (j = -2; j < FF->k; j++)
    {
        const fmpz_mpoly_struct * P = (j == -2) ? A : ((j == -1) ? B : FF->M + j);
        if (P->length == 0)
            continue;
        fmpz_mpoly_degrees_si(d, P, FF->Z);
        for (i = 0; i < FF->r; i++)
            tdeg[i] = FLINT_MAX(tdeg[i], d[TVAR(FF, i)]);
    }
    flint_free(d);
}

/* the image of the gcd at (p, tau): 1 on success (G set), 0 if unusable */
static int
_image_gcd(_rpoly_struct * G, _rp_struct ** Rp, ulong p, const ulong * tau,
    const fmpz_mpoly_t A, const fmpz_mpoly_t B, const ulong * lmA, const ulong * lmB,
    const gr_mpoly_flat_field_struct * FF,
    const slong * deg, const slong * tdeg, int moduli_have_t, _rp_struct * cache, flint_rand_t state)
{
    _tpow_struct T;
    _rpoly_struct Ai, Bi;
    nmod_t mod;
    int ok;
    _rp_struct * R;

    nmod_init(&mod, p);
    _tpow_init(&T, tau, FF->r, tdeg, mod);

    if (!moduli_have_t && cache != NULL && cache->mod.n == p)
    {
        R = cache;
    }
    else
    {
        R = cache;
        _rp_clear(R);
        _rp_init(R, p, FF->k, deg);
        if (!_rp_setup(R, FF, &T, state))
        {
            /* an empty cache, marked invalid by the modulus 0 */
            _rp_clear(R);
            _rp_init(R, 2, FF->k, deg);
            R->mod.n = 0;
            _tpow_clear(&T);
            return 0;
        }
    }
    *Rp = R;

    _rpoly_init(&Ai, FF->n, R->D);
    _rpoly_init(&Bi, FF->n, R->D);
    _rpoly_image(&Ai, A, FF, &T, R);
    _rpoly_image(&Bi, B, FF, &T, R);

    /* (the leading coefficients must not vanish in R; in each factor of R,
       checked by _rpoly_gcd) */
    ok = (Ai.length > 0 && Bi.length > 0 &&
          _exp_cmp(Ai.exps, lmA, FF->n) == 0 && _exp_cmp(Bi.exps, lmB, FF->n) == 0);
    if (ok)
        ok = _rpoly_gcd(G, &Ai, &Bi, R);

    _rpoly_clear(&Ai);
    _rpoly_clear(&Bi);
    _tpow_clear(&T);
    return ok;
}

int
_gr_mpoly_flat_gcd_modular(fmpz_mpoly_t G, const fmpz_mpoly_t A, const fmpz_mpoly_t B,
    const gr_mpoly_flat_field_struct * FF, int (*verify)(const fmpz_mpoly_t G, void * arg), void * arg)
{
    slong n = FF->n, k = FF->k, r = FF->r, j, nz = n + k + r;
    slong * deg, * tdeg;
    int moduli_have_t = 0, status = GR_UNABLE, have_lm = 0, have_cand = 0;
    slong maxprimes, nprimes = 0, failures = 0, bits, pbits;
    ulong * lm, * tau, * lmA, * lmB;
    slong dden_cur = -1, npts_needed = 0;
    flint_rand_t state;
    _rp_struct cache;
    _rpoly_struct Gi;
    _pimg_struct S;
    fmpz_mpoly_t H, Gp, C;
    fmpz_t m;
    fmpq * Q = NULL;
    slong Qalloc = 0;
    ulong p;

    if (n < 1 || A->length == 0 || B->length == 0)
        return GR_UNABLE;

    /* over K_0: the gcd over Z (up to a factor in Z[t], a unit) */
    if (k == 0)
    {
        if (!fmpz_mpoly_gcd(G, A, B, FF->Z))
            return GR_UNABLE;
        if (!_has_x(G, FF))
            fmpz_mpoly_one(G, FF->Z);
        return GR_SUCCESS;
    }

    if (r > 1)
        return GR_UNABLE;

    /* a gcd with an element of L (no x): 1 */
    if (!_has_x(A, FF) || !_has_x(B, FF))
    {
        fmpz_mpoly_one(G, FF->Z);
        return GR_SUCCESS;
    }

    deg = flint_malloc(FLINT_MAX(k, 1) * sizeof(slong));
    tdeg = flint_malloc(FLINT_MAX(r, 1) * sizeof(slong));
    for (j = 1; j <= k; j++)
    {
        deg[j - 1] = fmpz_mpoly_degree_si(FF->M + j - 1, AVAR(FF, j), FF->Z);
        if (deg[j - 1] < 1)
        {
            flint_free(deg);
            flint_free(tdeg);
            return GR_UNABLE;
        }
        if (r > 0 && fmpz_mpoly_degree_si(FF->M + j - 1, TVAR(FF, 0), FF->Z) > 0)
            moduli_have_t = 1;
    }
    _t_degrees(tdeg, A, B, FF);

    /* a heuristic bound for the number of primes */
    bits = FLINT_MAX(FLINT_ABS(fmpz_mpoly_max_bits(A)), FLINT_ABS(fmpz_mpoly_max_bits(B)));
    for (j = 0; j < k; j++)
        bits = FLINT_MAX(bits, FLINT_ABS(fmpz_mpoly_max_bits(FF->M + j)));
    maxprimes = 16 + 4 * (bits + 1) * (1 + FLINT_BIT_COUNT(FLINT_MAX(1, n + k))) / 30;
    {
        slong D = 1;
        for (j = 0; j < k; j++)
            D *= deg[j];
        maxprimes += 2 * D;
    }

    flint_rand_init(state);
    flint_rand_set_seed(state, 1 + A->length, 3 + B->length);
    _rp_init(&cache, 2, k, deg);
    cache.mod.n = 0;        /* invalid: no prime matches */
    lm = flint_calloc(FLINT_MAX(n, 1), sizeof(ulong));
    tau = flint_calloc(FLINT_MAX(r, 1), sizeof(ulong));
    lmA = flint_malloc(nz * sizeof(ulong));
    lmB = flint_malloc(nz * sizeof(ulong));
    fmpz_mpoly_get_term_exp_ui(lmA, A, 0, FF->Z);
    fmpz_mpoly_get_term_exp_ui(lmB, B, 0, FF->Z);
    fmpz_mpoly_init(H, FF->Z);
    fmpz_mpoly_init(Gp, FF->Z);
    fmpz_mpoly_init(C, FF->Z);
    fmpz_init(m);
    fmpz_one(m);
    _rpoly_init(&Gi, n, cache.D);
    _pimg_init(&S, n, cache.D);

    pbits = (_gr_mpoly_flat_gcd_prime_bits > 0) ? _gr_mpoly_flat_gcd_prime_bits : FLINT_BITS - 2;
    if (_gr_mpoly_flat_gcd_prime_bits > 0)
        maxprimes *= 4;
    p = UWORD(1) << (pbits - 1);

    for (nprimes = 0; nprimes < maxprimes; )
    {
        _rp_struct * R;
        int prime_ok = 0;
        slong dden = 0;

        p = n_nextprime(p + n_randint(state, UWORD(1) << (pbits - 8)), 1);
        if (p >= (UWORD(1) << pbits))
            p = n_nextprime(UWORD(1) << (pbits - 1), 1);
        nprimes++;

        if (r == 0)
        {
            if (!_image_gcd(&Gi, &R, p, tau, A, B, lmA, lmB, FF, deg, tdeg, 0, &cache, state))
                continue;

            if (Gi.length == 0)
                continue;

            if (have_lm)
            {
                int c = _lm_cmp(&Gi, lm, n);
                if (c > 0)
                    continue;   /* (unlucky) */
                if (c < 0)
                    have_lm = 0;
            }

            if (!have_lm)
            {
                memcpy(lm, Gi.exps, n * sizeof(ulong));
                have_lm = 1;
                fmpz_mpoly_zero(H, FF->Z);
                fmpz_one(m);
                have_cand = 0;
            }

            _rpoly_get_flat(Gp, &Gi, FF, R);
            prime_ok = 1;
        }
        else
        {
            /* the images at the points of this prime */
            slong bad = 0, target;
            int restart, gcd_one = 0;

            _pimg_reset(&S);
            target = (npts_needed > 0) ? npts_needed : 4;

            while (S.npts < FLAT_GCD_MAX_POINTS && bad < FLAT_GCD_POINT_TRIES)
            {
                int c;

                tau[0] = n_randint(state, p);

                /* (distinct points) */
                for (j = 0; j < S.npts; j++)
                    if (S.pts[j] == tau[0])
                        break;
                if (j < S.npts)
                {
                    bad++;
                    continue;
                }

                if (!_image_gcd(&Gi, &R, p, tau, A, B, lmA, lmB, FF, deg, tdeg, moduli_have_t, &cache, state) || Gi.length == 0)
                {
                    bad++;
                    continue;
                }

                restart = 0;
                if (have_lm)
                {
                    c = _lm_cmp(&Gi, lm, n);
                    if (c > 0)
                    {
                        bad++;
                        continue;
                    }
                    if (c < 0)
                    {
                        have_lm = 0;
                        restart = 1;
                    }
                }
                if (!have_lm)
                {
                    memcpy(lm, Gi.exps, n * sizeof(ulong));
                    have_lm = 1;
                    fmpz_mpoly_zero(H, FF->Z);
                    fmpz_one(m);
                    have_cand = 0;
                    npts_needed = 0;
                    dden_cur = -1;
                    if (restart)
                    {
                        _pimg_reset(&S);
                        target = 4;
                    }
                }

                /* the gcd 1 */
                {
                    slong l;
                    for (l = 0; l < n && lm[l] == 0; l++) ;
                    if (l == n)
                    {
                        gcd_one = 1;
                        break;
                    }
                }

                bad = 0;
                _pimg_add(&S, &Gi, tau[0]);

                if (S.npts >= target)
                {
                    if (_pimg_reconstruct(Gp, &dden, &S, FF, R))
                    {
                        prime_ok = 1;
                        break;
                    }
                    if (npts_needed > 0)
                    {
                        /* (the degrees of the first prime do not suffice:
                           an unlucky first prime) */
                        npts_needed = 0;
                    }
                    target = FLINT_MAX(target + 1, (target * 3) / 2);
                }
            }

            /* the gcd 1, proven by an image */
            if (gcd_one)
            {
                fmpz_mpoly_one(G, FF->Z);
                status = GR_SUCCESS;
                goto cleanup;
            }

            if (!prime_ok)
                continue;

            /* the degree of the common denominator */
            if (dden_cur >= 0 && dden != dden_cur)
            {
                if (dden < dden_cur)
                    continue;   /* (unlucky) */
                fmpz_mpoly_zero(H, FF->Z);
                fmpz_one(m);
                have_cand = 0;
            }
            dden_cur = dden;
            if (npts_needed == 0)
                npts_needed = S.npts;
        }

        /* the gcd 1 */
        {
            slong l;
            for (l = 0; l < n && lm[l] == 0; l++) ;
            if (l == n)
            {
                fmpz_mpoly_one(G, FF->Z);
                status = GR_SUCCESS;
                goto cleanup;
            }
        }

        if (!prime_ok)
            continue;

        /* a candidate predicting this image is verified */
        if (have_cand && _matches(H, Q, Gp, p, FF->Z))
        {
            if (verify(C, arg))
            {
                fmpz_mpoly_swap(G, C, FF->Z);
                status = GR_SUCCESS;
                goto cleanup;
            }
            failures++;
            if (failures >= FLAT_GCD_VERIFY_FAILURES)
                break;
        }

        _crt_merge(H, m, Gp, p, FF->Z);
        fmpz_mul_ui(m, m, p);

        if (H->length > Qalloc)
        {
            slong i;
            Q = flint_realloc(Q, H->length * sizeof(fmpq));
            for (i = Qalloc; i < H->length; i++)
                fmpq_init(Q + i);
            Qalloc = H->length;
        }
        have_cand = _ratrecon(C, Q, H, m, FF->Z);
    }

cleanup:
    if (Q != NULL)
    {
        slong i;
        for (i = 0; i < Qalloc; i++)
            fmpq_clear(Q + i);
        flint_free(Q);
    }
    _rpoly_clear(&Gi);
    _pimg_clear(&S);
    _rp_clear(&cache);
    fmpz_mpoly_clear(H, FF->Z);
    fmpz_mpoly_clear(Gp, FF->Z);
    fmpz_mpoly_clear(C, FF->Z);
    fmpz_clear(m);
    flint_free(lm);
    flint_free(tau);
    flint_free(lmA);
    flint_free(lmB);
    flint_free(deg);
    flint_free(tdeg);
    flint_rand_clear(state);
    return status;
}

/* ------------------------------------------------------------------------ */
/* gcds of gr_mpoly and gr_poly over a flat field                          */
/* ------------------------------------------------------------------------ */

/* below these sizes (the degree of the field over K_0 times the length of
   the shorter input, respectively the sum of the lengths), the caller's
   algorithms (Euclid, Brown) are used over number fields: measured
   crossovers over nf and towers of degrees 2 to 4 */
#define FLAT_GCD_POLY_CUTOFF 12
#define FLAT_GCD_MPOLY_CUTOFF 80

/* [L : K_0] (saturating) */
slong
_gr_mpoly_flat_field_degree(const gr_mpoly_flat_field_struct * FF)
{
    slong j, D = 1;
    for (j = 1; j <= FF->k; j++)
    {
        slong d = fmpz_mpoly_degree_si(FF->M + j - 1, AVAR(FF, j), FF->Z);
        if (d > 1 && D > WORD_MAX / 4 / d)
            return WORD_MAX / 4;
        D *= FLINT_MAX(d, 1);
    }
    return D;
}

typedef struct
{
    gr_mpoly_flat_field_struct * FF;
    const gr_mpoly_struct * A;
    const gr_mpoly_struct * B;
    gr_mpoly_struct * G;
    gr_mpoly_struct * Abar;
    gr_mpoly_struct * Bbar;
    gr_mpoly_ctx_struct * ctx;
    int done;
}
_mverify_struct;

/* whether the candidate (over Z) divides A and B over L: the canonical
   G and the cofactors are set */
static int
_mverify(const fmpz_mpoly_t Gz, void * varg)
{
    _mverify_struct * V = varg;
    gr_mpoly_ctx_struct * ctx = V->ctx;
    int status;

    status = V->FF->unflat(V->G, ctx, Gz, V->FF);
    if (status == GR_SUCCESS)
        status = gr_mpoly_canonical_associate(V->G, NULL, V->G, ctx);
    if (status != GR_SUCCESS)
        return 0;

    /* the smaller one first */
    if (V->A->length <= V->B->length)
    {
        if (gr_mpoly_divides(V->Abar, V->A, V->G, ctx) != GR_SUCCESS)
            return 0;
        if (gr_mpoly_divides(V->Bbar, V->B, V->G, ctx) != GR_SUCCESS)
            return 0;
    }
    else
    {
        if (gr_mpoly_divides(V->Bbar, V->B, V->G, ctx) != GR_SUCCESS)
            return 0;
        if (gr_mpoly_divides(V->Abar, V->A, V->G, ctx) != GR_SUCCESS)
            return 0;
    }

    V->done = 1;
    return 1;
}

/* X = s unflat(Pz / Gz) with the scalar s making G X = A (the exact
   quotient over Z, up to a unit) */
static int
_k0_cofactor(gr_mpoly_t X, const gr_mpoly_t A, const fmpz_mpoly_t Pz, const fmpz_mpoly_t Gz, _mverify_struct * V)
{
    gr_mpoly_ctx_struct * ctx = V->ctx;
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    fmpz_mpoly_t Qz;
    gr_ptr s;
    int status;

    fmpz_mpoly_init(Qz, V->FF->Z);
    if (!fmpz_mpoly_divides(Qz, Pz, Gz, V->FF->Z))
        status = GR_UNABLE;
    else
        status = V->FF->unflat(X, ctx, Qz, V->FF);
    if (status == GR_SUCCESS && X->length == 0)
        status = GR_UNABLE;
    if (status == GR_SUCCESS)
    {
        GR_TMP_INIT(s, K);
        status = gr_div(s, A->coeffs, X->coeffs, K);
        if (status == GR_SUCCESS)
            status = gr_mpoly_mul_scalar(X, X, s, ctx);
        GR_TMP_CLEAR(s, K);
    }
    fmpz_mpoly_clear(Qz, V->FF->Z);
    return status;
}

/* the canonical G and the cofactors for the exact gcd Gz over K_0 (of the
   flat P and Q of A and B) */
static int
_k0_cofactors(_mverify_struct * V, const fmpz_mpoly_t Gz, const fmpz_mpoly_t P, const fmpz_mpoly_t Q)
{
    int status;

    status = V->FF->unflat(V->G, V->ctx, Gz, V->FF);
    if (status == GR_SUCCESS)
        status = gr_mpoly_canonical_associate(V->G, NULL, V->G, V->ctx);
    if (status == GR_SUCCESS)
        status = _k0_cofactor(V->Abar, V->A, P, Gz, V);
    if (status == GR_SUCCESS)
        status = _k0_cofactor(V->Bbar, V->B, Q, Gz, V);
    return status;
}

int
_gr_mpoly_gcd_flat(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_flat_field_struct * FF)
{
    fmpz_mpoly_t P, Q, Gz;
    gr_mpoly_t g, abar, bbar;
    _mverify_struct V;
    int status;

    if (A->length == 0 || B->length == 0)
        return GR_UNABLE;

    if (_gr_mpoly_flat_gcd_cutoffs && FF->r == 0 && (double) _gr_mpoly_flat_field_degree(FF) * (A->length + B->length) <= FLAT_GCD_MPOLY_CUTOFF)
        return GR_UNABLE;

    fmpz_mpoly_init(P, FF->Z);
    fmpz_mpoly_init(Q, FF->Z);
    fmpz_mpoly_init(Gz, FF->Z);
    gr_mpoly_init(g, ctx);
    gr_mpoly_init(abar, ctx);
    gr_mpoly_init(bbar, ctx);

    status = FF->flat(P, A, ctx, FF);
    if (status == GR_SUCCESS)
        status = FF->flat(Q, B, ctx, FF);

    if (status == GR_SUCCESS)
    {
        V.FF = FF;
        V.A = A;
        V.B = B;
        V.G = g;
        V.Abar = abar;
        V.Bbar = bbar;
        V.ctx = ctx;
        V.done = 0;
        status = _gr_mpoly_flat_gcd_modular(Gz, P, Q, FF, _mverify, &V);
        /* (a gcd found without a check, over K_0: exact; the cofactors
           from the quotients over Z) */
        if (status == GR_SUCCESS && !V.done && !fmpz_mpoly_is_one(Gz, FF->Z))
            status = _k0_cofactors(&V, Gz, P, Q);
    }

    if (status == GR_SUCCESS)
    {
        if (fmpz_mpoly_is_one(Gz, FF->Z))
        {
            /* (the gcd 1 is proven by an image: no division was done) */
            status = gr_mpoly_one(G, ctx);
            if (Abar != NULL)
                status |= gr_mpoly_set(Abar, A, ctx);
            if (Bbar != NULL)
                status |= gr_mpoly_set(Bbar, B, ctx);
        }
        else
        {
            gr_mpoly_swap(G, g, ctx);
            if (Abar != NULL)
                gr_mpoly_swap(Abar, abar, ctx);
            if (Bbar != NULL)
                gr_mpoly_swap(Bbar, bbar, ctx);
        }
    }

    fmpz_mpoly_clear(P, FF->Z);
    fmpz_mpoly_clear(Q, FF->Z);
    fmpz_mpoly_clear(Gz, FF->Z);
    gr_mpoly_clear(g, ctx);
    gr_mpoly_clear(abar, ctx);
    gr_mpoly_clear(bbar, ctx);
    return status;
}

/* univariate: through gr_mpoly in one variable */
typedef struct
{
    gr_mpoly_flat_field_struct * FF;
    const gr_poly_struct * A;
    const gr_poly_struct * B;
    gr_poly_struct * G;
    gr_mpoly_ctx_struct * mctx;
    gr_ctx_struct * ctx;
    int done;
}
_pverify_struct;

static int
_poly_to_mpoly(gr_mpoly_t A, gr_srcptr a, slong len, gr_mpoly_ctx_t mctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(mctx);
    slong i, sz = K->sizeof_elem;
    int status = gr_mpoly_zero(A, mctx);
    for (i = len - 1; i >= 0 && status == GR_SUCCESS; i--)
    {
        ulong e = i;
        gr_srcptr c = GR_ENTRY(a, i, sz);
        if (gr_is_zero(c, K) == T_TRUE)
            continue;
        status |= gr_mpoly_push_term_scalar_ui(A, c, &e, mctx);
    }
    return status;
}

static int
_mpoly_to_poly(gr_poly_t a, const gr_mpoly_t A, gr_mpoly_ctx_t mctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(mctx);
    slong i, sz = K->sizeof_elem;
    int status = gr_poly_zero(a, K);
    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        ulong e;
        gr_mpoly_get_term_exp_ui(&e, A, i, mctx);
        status |= gr_poly_set_coeff_scalar(a, e, GR_ENTRY(A->coeffs, i, sz), K);
    }
    return status;
}

static int
_pverify(const fmpz_mpoly_t Gz, void * varg)
{
    _pverify_struct * V = varg;
    gr_ctx_struct * K = V->ctx;
    gr_mpoly_t g;
    gr_poly_t q, r;
    int status, ok;

    gr_mpoly_init(g, V->mctx);
    status = V->FF->unflat(g, V->mctx, Gz, V->FF);
    if (status == GR_SUCCESS)
        status = _mpoly_to_poly(V->G, g, V->mctx);
    gr_mpoly_clear(g, V->mctx);
    if (status == GR_SUCCESS)
        status = gr_poly_make_monic(V->G, V->G, K);
    if (status != GR_SUCCESS)
        return 0;

    gr_poly_init(q, K);
    gr_poly_init(r, K);
    /* (G is monic: the basecase division needs no inversion, and is
       faster than Newton's for the sizes that matter here) */
    ok = (gr_poly_divrem_basecase(q, r, V->A, V->G, K) == GR_SUCCESS && gr_poly_is_zero(r, K) == T_TRUE) &&
         (gr_poly_divrem_basecase(q, r, V->B, V->G, K) == GR_SUCCESS && gr_poly_is_zero(r, K) == T_TRUE);
    gr_poly_clear(q, K);
    gr_poly_clear(r, K);
    V->done = ok;
    return ok;
}

/* the monic gcd of the nonzero A and B over the field of FF (polynomials
   in one variable: FF->n = 1) */
int
_gr_poly_gcd_flat(gr_poly_t G, const gr_poly_t A, const gr_poly_t B, gr_ctx_t K,
        gr_mpoly_flat_field_struct * FF)
{
    gr_mpoly_ctx_t mctx;
    gr_mpoly_t MA, MB;
    fmpz_mpoly_t P, Q, Gz;
    gr_poly_t g;
    _pverify_struct V;
    int status;

    if (A->length == 0 || B->length == 0 || FF->n != 1)
        return GR_UNABLE;

    /* (small inputs over number fields: the Euclidean algorithm is faster) */
    if (_gr_mpoly_flat_gcd_cutoffs && FF->r == 0 && (double) _gr_mpoly_flat_field_degree(FF) * FLINT_MIN(A->length, B->length) <= FLAT_GCD_POLY_CUTOFF)
        return GR_UNABLE;

    gr_mpoly_ctx_init(mctx, K, 1, ORD_LEX);
    gr_mpoly_init(MA, mctx);
    gr_mpoly_init(MB, mctx);
    fmpz_mpoly_init(P, FF->Z);
    fmpz_mpoly_init(Q, FF->Z);
    fmpz_mpoly_init(Gz, FF->Z);
    gr_poly_init(g, K);

    status = _poly_to_mpoly(MA, A->coeffs, A->length, mctx);
    status |= _poly_to_mpoly(MB, B->coeffs, B->length, mctx);
    if (status == GR_SUCCESS)
        status = FF->flat(P, MA, mctx, FF);
    if (status == GR_SUCCESS)
        status = FF->flat(Q, MB, mctx, FF);

    if (status == GR_SUCCESS)
    {
        V.FF = FF;
        V.A = A;
        V.B = B;
        V.G = g;
        V.mctx = mctx;
        V.ctx = K;
        V.done = 0;
        status = _gr_mpoly_flat_gcd_modular(Gz, P, Q, FF, _pverify, &V);
        /* (a gcd found without a check, over K_0: exact) */
        if (status == GR_SUCCESS && !V.done && !fmpz_mpoly_is_one(Gz, FF->Z))
        {
            gr_mpoly_t g1;
            gr_mpoly_init(g1, mctx);
            status = FF->unflat(g1, mctx, Gz, FF);
            if (status == GR_SUCCESS)
                status = _mpoly_to_poly(g, g1, mctx);
            if (status == GR_SUCCESS)
                status = gr_poly_make_monic(g, g, K);
            gr_mpoly_clear(g1, mctx);
        }
    }

    if (status == GR_SUCCESS)
    {
        if (fmpz_mpoly_is_one(Gz, FF->Z))
            status = gr_poly_one(G, K);
        else
            gr_poly_swap(G, g, K);
    }

    gr_poly_clear(g, K);
    fmpz_mpoly_clear(P, FF->Z);
    fmpz_mpoly_clear(Q, FF->Z);
    fmpz_mpoly_clear(Gz, FF->Z);
    gr_mpoly_clear(MA, mctx);
    gr_mpoly_clear(MB, mctx);
    gr_mpoly_ctx_clear(mctx);
    return status;
}

/* whether the univariate modular gcd is worth trying over a number field
   of degree D (inputs of the lengths lenA >= lenB) */
int
_gr_poly_gcd_flat_suits(slong D, slong lenA, slong lenB)
{
    (void) lenA;
    return !_gr_mpoly_flat_gcd_cutoffs || (double) D * lenB > FLAT_GCD_POLY_CUTOFF;
}

int
_gr_mpoly_gcd_flat_suits(slong D, slong lenA, slong lenB)
{
    return !_gr_mpoly_flat_gcd_cutoffs || (double) D * (lenA + lenB) > FLAT_GCD_MPOLY_CUTOFF;
}

/* ------------------------------------------------------------------------ */
/* rational function fields Q(t_1, ..., t_r): through the gcds over Z       */
/* ------------------------------------------------------------------------ */

static int
_gcd_core_fmpz_mpoly_q(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)
{
    gr_mpoly_flat_field_struct FF;
    int status;

    status = _gr_mpoly_flat_field_init(&FF, GR_MPOLY_CCTX(ctx), GR_MPOLY_NVARS(ctx));
    if (status == GR_SUCCESS)
    {
        status = _gr_mpoly_gcd_flat(G, Abar, Bbar, A, B, ctx, &FF);
        _gr_mpoly_flat_field_clear(&FF);
    }

    if (status == GR_UNABLE)
        status = _gr_mpoly_gcd_core_default(G, Abar, Bbar, A, B, L, ctx, data);

    return status;
}

int
_gr_fmpz_mpoly_q_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_cofactors_reduce(G, Abar, Bbar, A, B, ctx, _gcd_core_fmpz_mpoly_q, NULL);
}

int
_gr_fmpz_mpoly_q_poly_gcd(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA,
        gr_srcptr B, slong lenB, gr_ctx_t K)
{
    int status = GR_UNABLE;

    if (lenB >= 2)
    {
        gr_mpoly_flat_field_struct FF;

        if (_gr_mpoly_flat_field_init(&FF, K, 1) == GR_SUCCESS)
        {
            gr_poly_t a, b, g;

            a->coeffs = (gr_ptr) A;
            a->length = a->alloc = lenA;
            b->coeffs = (gr_ptr) B;
            b->length = b->alloc = lenB;
            gr_poly_init(g, K);
            status = _gr_poly_gcd_flat(g, a, b, K, &FF);
            if (status == GR_SUCCESS)
            {
                _gr_vec_swap(G, g->coeffs, g->length, K);
                *lenG = g->length;
                /* (g now holds the old entries of G) */
                g->length = 0;
            }
            gr_poly_clear(g, K);
            _gr_mpoly_flat_field_clear(&FF);
        }
    }

    if (status == GR_UNABLE)
        status = _gr_poly_gcd_generic(G, lenG, A, lenA, B, lenB, K);

    return status;
}

/* ------------------------------------------------------------------------ */
/* towers of gr_poly_quotient fields over Q and Q(t)                        */
/* ------------------------------------------------------------------------ */

/*
    Towers of several steps: the setup of the images (the powers of a
    primitive element, D^3 operations per prime and point) does not pay
    for small polynomials, whose Euclidean algorithm over the tower needs
    few operations (the refinements of towers of degree 240 by gcds of
    quadratics and linears were found among the tests): the modular
    algorithm is used when len(A) len(B) >= D (or k = 1) and len(B) >= 3.
*/
int
_gr_mpoly_flat_gcd_tower_suits(slong k, slong D, slong lenA, slong lenB)
{
    if (!_gr_mpoly_flat_gcd_cutoffs)
        return 1;
    if (FLINT_MIN(lenA, lenB) <= 2)
        return 0;
    if (k <= 1)
        return 1;
    return (double) lenA * (double) lenB >= (double) D;
}

/* the degree and the number of steps of the gr_poly_quotient tower K */
static slong
_tower_degree(slong * k, gr_ctx_t K)
{
    gr_ctx_struct * L = K;
    slong D = 1;
    *k = 0;
    while (L->which_ring == GR_CTX_GR_POLY_QUOTIENT)
    {
        if (D < WORD_MAX / 1024)
            D *= FLINT_MAX(gr_poly_quotient_ctx_degree(L), 1);
        (*k)++;
        L = gr_poly_quotient_ctx_base(L);
    }
    return D;
}

/* the degree of the gr_poly_quotient tower K over Q, or -1 if its base
   field is not Q */
static slong
_tower_degree_over_Q(gr_ctx_t K)
{
    gr_ctx_struct * L = K;
    slong D = 1;
    while (L->which_ring == GR_CTX_GR_POLY_QUOTIENT)
    {
        if (D < WORD_MAX / 1024)
            D *= FLINT_MAX(gr_poly_quotient_ctx_degree(L), 1);
        L = gr_poly_quotient_ctx_base(L);
    }
    return (L->which_ring == GR_CTX_FMPQ) ? D : -1;
}

static int
_gcd_core_tower(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)
{
    gr_mpoly_flat_field_struct FF;
    slong D = _tower_degree_over_Q(GR_MPOLY_CCTX(ctx));
    slong k, Dk = _tower_degree(&k, GR_MPOLY_CCTX(ctx));
    int status = GR_UNABLE;

    if ((D < 0 || _gr_mpoly_gcd_flat_suits(D, A->length, B->length)) &&
        _gr_mpoly_flat_gcd_tower_suits(k, Dk, A->length, B->length))
    {
        status = _gr_mpoly_flat_field_init(&FF, GR_MPOLY_CCTX(ctx), GR_MPOLY_NVARS(ctx));
        if (status == GR_SUCCESS)
        {
            status = _gr_mpoly_gcd_flat(G, Abar, Bbar, A, B, ctx, &FF);
            _gr_mpoly_flat_field_clear(&FF);
        }
    }

    if (status == GR_UNABLE)
        status = _gr_mpoly_gcd_core_default(G, Abar, Bbar, A, B, L, ctx, data);

    return status;
}

/* whether the modular algorithm applies to the gr_poly_quotient ring K:
   a tower over Q or Q(t) with at most one t, a field */
static int
_tower_modular_applies(gr_ctx_t K)
{
    gr_ctx_struct * L = K;
    while (L->which_ring == GR_CTX_GR_POLY_QUOTIENT)
        L = gr_poly_quotient_ctx_base(L);
    if (L->which_ring == GR_CTX_FMPZ_MPOLY_Q && gr_ctx_fmpz_mpoly_q_mctx(L)->minfo->nvars > 1)
        return 0;
    return _gr_mpoly_tower_depth(K) >= 1 && gr_ctx_is_field(K) == T_TRUE;
}

/* (the size cutoff of _gr_poly_gcd_flat, checked before the flat field is
   made) */
static int
_tower_poly_gcd_suits(gr_ctx_t K, slong lenA, slong lenB)
{
    slong D = _tower_degree_over_Q(K), k, Dk;
    Dk = _tower_degree(&k, K);
    if (!_gr_mpoly_flat_gcd_tower_suits(k, Dk, lenA, lenB))
        return 0;
    return D < 0 || _gr_poly_gcd_flat_suits(D, lenA, lenB);
}

int
_gr_poly_quotient_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    if (!_tower_modular_applies(GR_MPOLY_CCTX(ctx)))
        return gr_mpoly_gcd_cofactors_generic(G, Abar, Bbar, A, B, ctx);

    return _gr_mpoly_gcd_cofactors_reduce(G, Abar, Bbar, A, B, ctx, _gcd_core_tower, NULL);
}

int
_gr_poly_quotient_poly_gcd(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA,
        gr_srcptr B, slong lenB, gr_ctx_t K)
{
    int status = GR_UNABLE;

    /* (degree 0: the generic algorithm) */
    if (lenB >= 2 && _tower_modular_applies(K) && _tower_poly_gcd_suits(K, lenA, lenB))
    {
        gr_mpoly_flat_field_struct FF;

        if (_gr_mpoly_flat_field_init(&FF, K, 1) == GR_SUCCESS)
        {
            gr_poly_t a, b, g;

            /* (shallow copies of the inputs) */
            a->coeffs = (gr_ptr) A;
            a->length = a->alloc = lenA;
            b->coeffs = (gr_ptr) B;
            b->length = b->alloc = lenB;
            gr_poly_init(g, K);
            status = _gr_poly_gcd_flat(g, a, b, K, &FF);
            if (status == GR_SUCCESS)
            {
                _gr_vec_swap(G, g->coeffs, g->length, K);
                *lenG = g->length;
                /* (g now holds the old entries of G) */
                g->length = 0;
            }
            gr_poly_clear(g, K);
            _gr_mpoly_flat_field_clear(&FF);
        }
    }

    if (status == GR_UNABLE)
        status = _gr_poly_gcd_generic(G, lenG, A, lenA, B, lenB, K);

    return status;
}

/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "mpn_extras.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"

/*
    The monic gcds of n pairs in lockstep (see the documentation). The
    remainder sequences of pairs at random points or modulo random primes
    run through the same lengths; the lanes of equal lengths go together,
    and a lane whose remainder length parts from the most finishes alone.

    Each lane stays contiguous. With one modulus, one inversion
    (Montgomery's trick) serves the leading coefficients of all lanes at
    each step; with odd moduli of half a word to FLINT_BITS - 1 bits the
    divisions run in Montgomery arithmetic, two products and one reduction
    per coefficient. A structure of arrays (the lanes innermost, for the
    overlap of their latencies) with Shoup's multiplication was tried and
    lost to this at every length.
*/

#define MOD(l) (mods[(l) * ms])

/* G (with space for len1, or len0 if len1 = 0) = the monic gcd of (a,
   len0) and (b, len1), len0 >= len1 >= 0, len0 >= 1 */
static slong
_gcd_alone(nn_ptr G, nn_srcptr a, slong len0, nn_srcptr b, slong len1, nmod_t mod)
{
    slong lg;

    if (len1 == 0)
    {
        flint_mpn_copyi(G, a, len0);
        lg = len0;
    }
    else
    {
        lg = _nmod_poly_gcd(G, a, len0, b, len1, mod);
    }

    if (lg > 0 && G[lg - 1] != 1)
        _nmod_vec_scalar_mul_nmod(G, G, lg, n_invmod(G[lg - 1], mod.n), mod);

    return lg;
}

/* inv[l] = scale[l] / c[l] for the n lanes (scale NULL for 1, else with
   stride ms), with Montgomery's trick for one modulus */
static void
_inverses(nn_ptr inv, nn_ptr pr, nn_srcptr c, slong n, const nmod_t * mods,
                                            slong ms, nn_srcptr scale)
{
    slong l;

    if (ms == 0)
    {
        nmod_t mod = mods[0];
        ulong t;
        pr[0] = c[0];
        for (l = 1; l < n; l++)
            pr[l] = nmod_mul(pr[l - 1], c[l], mod);
        t = n_invmod(pr[n - 1], mod.n);
        if (scale != NULL)
            t = nmod_mul(t, scale[0], mod);
        for (l = n - 1; l > 0; l--)
        {
            inv[l] = nmod_mul(t, pr[l - 1], mod);
            t = nmod_mul(t, c[l], mod);
        }
        inv[0] = t;
    }
    else
    {
        for (l = 0; l < n; l++)
        {
            inv[l] = n_invmod(c[l], mods[l].n);
            if (scale != NULL)
                inv[l] = nmod_mul(inv[l], scale[l], mods[l]);
        }
    }
}

/* a + b mod n for a, b < n < 2^(FLINT_BITS - 1), without a branch (the
   compiler made n_addmod a branch here, mispredicted half the time) */
FLINT_FORCE_INLINE ulong
_addmod_nobranch(ulong a, ulong b, ulong n)
{
    ulong r = a + b - n;
    return r + (n & (ulong) (((slong) r) >> (FLINT_BITS - 1)));
}

/*
    R = A mod B, lenA = lenB + 1 >= 3, in Montgomery arithmetic: a residue x
    stands for x / 2^FLINT_BITS, which scales every coefficient of the
    remainder sequence by the same constant, so the monic gcd is unchanged
    (as in _nmod_poly_gcd_euclidean_redc_fast). Each coefficient of R takes
    two products and one reduction. invL = 2^(2 FLINT_BITS) / lc(B) mod n
    (the inverse in this arithmetic); everything in [0, n), n < 2^(FLINT_BITS
    - 1) odd.
*/
FLINT_STATIC_NOINLINE void
_divrem_q1_redc(nn_ptr R, nn_srcptr A, slong lenA, nn_srcptr B, slong lenB,
                                        ulong invL, ulong n, ulong nred)
{
    slong i;
    ulong t, q0, q1;

    FLINT_ASSERT(lenA == lenB + 1 && lenB >= 2);

    q1 = n_mulmod_redc(A[lenA - 1], invL, n, nred);
    t = n_mulmod_redc(q1, B[lenB - 2], n, nred);
    t = n_submod(t, A[lenA - 2], n);
    q0 = n_mulmod_redc(t, invL, n, nred);
    /* A - (q1 x - q0) B */
    q1 = n_negmod(q1, n);
    R[0] = _addmod_nobranch(A[0], n_mulmod_redc(q0, B[0], n, nred), n);

    for (i = 1; i < lenB - 1; i++)
    {
        ull_t s = ull_add(ull_u_mul_u(q1, B[i - 1]), ull_u_mul_u(q0, B[i]));
        R[i] = _addmod_nobranch(A[i], n_ll_redc(s, n, nred), n);
    }
}

/* the remainder length of the most lanes */
static slong
_common_length(const slong * rl, slong n)
{
    slong l, k, best = rl[0], count = 0, c;

    for (l = 0; l < n && 2 * count <= n; l++)
    {
        c = 0;
        for (k = 0; k < n; k++)
            c += (rl[k] == rl[l]);
        if (c > count || (c == count && rl[l] > best))
        {
            count = c;
            best = rl[l];
        }
    }

    return best;
}

void
_nmod_poly_gcd_batch(nn_ptr * G, slong * lenG, nn_srcptr * A, const slong * lenA,
                nn_srcptr * B, const slong * lenB, slong n,
                const nmod_t * mods_in, slong ms_in)
{
    slong i, j, l, m, len0, len1, ms, * lane, * rl;
    nmod_t * mods;
    nn_ptr * P, * Q, * Rm, buf, inv, pr, lc, quo, nred, r2;
    int redc;
    TMP_INIT;

    if (n <= 0)
        return;

    TMP_START;

    /* the lanes with the lengths of the first pair (of more than one term
       in B, below the HGCD cutoff) go together, the others alone */
    len0 = lenA[0];
    len1 = lenB[0];
    lane = TMP_ALLOC(2 * n * sizeof(slong));
    rl = lane + n;
    m = 0;
    for (i = 0; i < n; i++)
    {
        nmod_t mod = mods_in[i * ms_in];

        FLINT_ASSERT(lenA[i] >= lenB[i] && lenB[i] >= 1);

        if (lenA[i] == len0 && lenB[i] == len1 && len1 > 1 &&
                len1 < nmod_poly_gcd_hgcd_cutoff(mod))
            lane[m++] = i;
        else
            lenG[i] = _gcd_alone(G[i], A[i], lenA[i], B[i], lenB[i], mod);
    }

    if (m <= 1)
    {
        if (m == 1)
        {
            i = lane[0];
            lenG[i] = _gcd_alone(G[i], A[i], lenA[i], B[i], lenB[i], mods_in[i * ms_in]);
        }
        TMP_END;
        return;
    }

    n = m;
    ms = (ms_in == 0) ? 0 : 1;
    mods = TMP_ALLOC(n * sizeof(nmod_t));
    for (l = 0; l < n; l++)
        mods[l] = mods_in[lane[l] * ms_in];

    /* Montgomery arithmetic for odd moduli of half a word to FLINT_BITS - 1
       bits (the reductions are full, so one bit more than the lazy ones of
       _nmod_poly_gcd_euclidean_redc_fast allow) */
    redc = 1;
    for (l = 0; l < (ms == 0 ? 1 : n); l++)
        redc &= (NMOD_BITS(mods[l]) >= FLINT_BITS / 2 &&
                    NMOD_BITS(mods[l]) <= FLINT_BITS - 1 && (mods[l].n & 1));

    /* P the longer, Q, the remainders Rm, rotating through the space of
       each lane; the space stays when its lane leaves */
    P = TMP_ALLOC(3 * n * sizeof(nn_ptr));
    Q = P + n;
    Rm = Q + n;
    buf = flint_malloc(((len0 + 2 * len1) * n + 5 * n + len0) * sizeof(ulong));
    for (l = 0; l < n; l++)
    {
        P[l] = buf + l * (len0 + 2 * len1);
        Q[l] = P[l] + len0;
        Rm[l] = Q[l] + len1;
        flint_mpn_copyi(P[l], A[lane[l]], len0);
        flint_mpn_copyi(Q[l], B[lane[l]], len1);
    }
    inv = buf + (len0 + 2 * len1) * n;
    pr = inv + n;
    lc = pr + n;
    nred = lc + n;
    r2 = nred + n;
    quo = r2 + n;
    if (redc)
    {
        for (l = 0; l < (ms == 0 ? 1 : n); l++)
        {
            ulong r1 = (-mods[l].n) % mods[l].n;   /* 2^FLINT_BITS mod n */
            nred[l] = n_binvert(-mods[l].n);
            r2[l] = nmod_mul(r1, r1, mods[l]);
        }
    }

    while (n > 0)
    {
        slong lenr;

        if (len1 <= 1)
        {
            /* the gcds 1 (Q nonzero constants) */
            for (l = 0; l < n; l++)
            {
                G[lane[l]][0] = 1;
                lenG[lane[l]] = 1;
            }
            break;
        }

        /* the leading coefficients of the Q, inverted */
        for (l = 0; l < n; l++)
            lc[l] = Q[l][len1 - 1];
        _inverses(inv, pr, lc, n, mods, ms, redc ? r2 : NULL);

        /* Rm = P mod Q */
        for (l = 0; l < n; l++)
        {
            nmod_t mod = MOD(l);
            slong r;

            if (len0 == len1 + 1 && redc)
                _divrem_q1_redc(Rm[l], P[l], len0, Q[l], len1, inv[l], mod.n, nred[l * ms]);
            else if (len0 == len1 + 1)
                _nmod_poly_divrem_q1_preinv1(quo, Rm[l], P[l], len0, Q[l], len1, inv[l], mod);
            else
            {
                /* the remainder of the scaled values is the same scaled
                   (the nmod kernel needs the plain inverse) */
                ulong il = redc ? n_invmod(Q[l][len1 - 1], mod.n) : inv[l];
                _nmod_poly_divrem_basecase_preinv1(quo, Rm[l], P[l], len0, Q[l], len1, il, mod);
            }

            r = len1 - 1;
            while (r > 0 && Rm[l][r - 1] == 0)
                r--;
            rl[l] = r;
        }
        lenr = _common_length(rl, n);

        /* the lanes of another length alone */
        for (l = 0; l < n; )
        {
            nn_ptr t;

            if (rl[l] == lenr)
            {
                l++;
                continue;
            }
            lenG[lane[l]] = _gcd_alone(G[lane[l]], Q[l], len1, Rm[l], rl[l], MOD(l));
            n--;
            t = P[l]; P[l] = P[n]; P[n] = t;
            t = Q[l]; Q[l] = Q[n]; Q[n] = t;
            t = Rm[l]; Rm[l] = Rm[n]; Rm[n] = t;
            j = lane[l]; lane[l] = lane[n]; lane[n] = j;
            j = rl[l]; rl[l] = rl[n]; rl[n] = j;
            if (ms != 0)
            {
                nmod_t tm = mods[l]; mods[l] = mods[n]; mods[n] = tm;
                if (redc)
                {
                    ulong u;
                    u = nred[l]; nred[l] = nred[n]; nred[n] = u;
                    u = r2[l]; r2[l] = r2[n]; r2[n] = u;
                }
            }
        }

        if (n > 0 && lenr == 0)
        {
            /* the gcds are the Q */
            for (l = 0; l < n; l++)
                lenG[lane[l]] = _gcd_alone(G[lane[l]], Q[l], len1, NULL, 0, MOD(l));
            break;
        }

        /* P, Q, Rm = Q, Rm, P */
        for (l = 0; l < n; l++)
        {
            nn_ptr t = P[l];
            P[l] = Q[l];
            Q[l] = Rm[l];
            Rm[l] = t;
        }
        len0 = len1;
        len1 = lenr;
    }

    flint_free(buf);
    TMP_END;
}

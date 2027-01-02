/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "nmod_vec.h"
#include "nmod_poly.h"

/* _nmod_poly_gcd_batch agrees with nmod_poly_gcd on each pair: one modulus
   or one per pair, of all sizes; pairs of equal lengths (which go in
   lockstep, some with gcds of other degrees, so that their remainder
   lengths part), of other lengths, long enough for the contiguous phase
   and the HGCD cutoff, with B of length 1 */
TEST_FUNCTION_START(nmod_poly_gcd_batch, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong n = 1 + n_randint(state, 12), i, j, len, glen;
        int many = n_randint(state, 2), same = n_randint(state, 4) != 0;
        nmod_t * mods = flint_malloc(n * sizeof(nmod_t));
        nn_ptr * A = flint_malloc(3 * n * sizeof(nn_ptr)), * B = A + n, * G = B + n;
        slong * lenA = flint_malloc(3 * n * sizeof(slong)), * lenB = lenA + n, * lenG = lenB + n;
        ulong p;

        switch (n_randint(state, 4))
        {
            case 0: len = 2 + n_randint(state, 8); break;
            case 1: len = 2 + n_randint(state, 40); break;
            case 2: len = 2 + n_randint(state, 200); break;
            default: len = 600 + n_randint(state, 500);
        }
        glen = 1 + n_randint(state, len);

        p = n_randprime(state, 2 + n_randint(state, FLINT_BITS - 1), 1);
        for (i = 0; i < n; i++)
        {
            nmod_poly_t a, b, c;

            if (many && i > 0)
                p = n_randprime(state, 2 + n_randint(state, FLINT_BITS - 1), 1);
            nmod_init(mods + i, p);

            nmod_poly_init(a, p);
            nmod_poly_init(b, p);
            nmod_poly_init(c, p);

            /* a common factor of length glen (sometimes another one), the
               lengths len + glen - 1 and len - 1 + glen - 1 */
            {
                slong gl = (same || n_randint(state, 2)) ? glen : 1 + n_randint(state, len);
                slong la = same ? len : 1 + n_randint(state, len);
                slong lb = same ? len - 1 : 1 + n_randint(state, la);

                do nmod_poly_randtest_monic(c, state, gl); while (c->length != gl);
                do nmod_poly_randtest(a, state, la); while (a->length != la);
                do nmod_poly_randtest(b, state, lb); while (b->length != lb);
                nmod_poly_mul(a, a, c);
                nmod_poly_mul(b, b, c);
                if (same && gl != glen)
                {
                    /* the lengths of the others, another gcd */
                    nmod_poly_t d;
                    nmod_poly_init(d, p);
                    do nmod_poly_randtest_monic(d, state, glen - gl + 1); while (d->length != glen - gl + 1);
                    nmod_poly_mul(a, a, d);
                    do nmod_poly_randtest_monic(d, state, glen - gl + 1); while (d->length != glen - gl + 1);
                    nmod_poly_mul(b, b, d);
                    nmod_poly_clear(d);
                }
            }
            if (a->length < b->length)
                nmod_poly_swap(a, b);
            if (b->length == 0)
                nmod_poly_set_coeff_ui(b, 0, 1);
            if (a->length == 0)
                nmod_poly_set_coeff_ui(a, 0, 1);

            lenA[i] = a->length;
            lenB[i] = b->length;
            A[i] = flint_malloc(lenA[i] * sizeof(ulong));
            B[i] = flint_malloc(lenB[i] * sizeof(ulong));
            G[i] = flint_malloc(lenA[i] * sizeof(ulong));
            flint_mpn_copyi(A[i], a->coeffs, lenA[i]);
            flint_mpn_copyi(B[i], b->coeffs, lenB[i]);

            nmod_poly_clear(a);
            nmod_poly_clear(b);
            nmod_poly_clear(c);
        }

        _nmod_poly_gcd_batch(G, lenG, (nn_srcptr *) A, lenA, (nn_srcptr *) B, lenB, n,
                                                    mods, many ? 1 : 0);

        for (i = 0; i < n; i++)
        {
            nmod_poly_t a, b, g;
            nmod_poly_init(a, mods[i].n);
            nmod_poly_init(b, mods[i].n);
            nmod_poly_init(g, mods[i].n);
            for (j = 0; j < lenA[i]; j++)
                nmod_poly_set_coeff_ui(a, j, A[i][j]);
            for (j = 0; j < lenB[i]; j++)
                nmod_poly_set_coeff_ui(b, j, B[i][j]);
            nmod_poly_gcd(g, a, b);

            if (g->length != lenG[i] || !_nmod_vec_equal(g->coeffs, G[i], lenG[i]))
            {
                flint_printf("FAIL: pair %wd of %wd (modulus %wu, lengths %wd, %wd): length %wd, expected %wd\n",
                    i, n, mods[i].n, lenA[i], lenB[i], lenG[i], g->length);
                fflush(stdout);
                flint_abort();
            }

            nmod_poly_clear(a);
            nmod_poly_clear(b);
            nmod_poly_clear(g);
            flint_free(A[i]);
            flint_free(B[i]);
            flint_free(G[i]);
        }

        flint_free(mods);
        flint_free(A);
        flint_free(lenA);
    }

    TEST_FUNCTION_END(state);
}

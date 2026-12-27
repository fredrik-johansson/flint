/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* an exact number of about bits bits near x (in absolute terms) */
static void
long_near(acb_t z, double xr, double xi, flint_rand_t state, slong bits)
{
    acb_t t;
    acb_init(t);
    acb_set_d_d(z, xr, xi);
    arb_urandom(acb_realref(t), state, bits);
    if (xi != 0.0)
        arb_urandom(acb_imagref(t), state, bits);
    acb_mul_2exp_si(t, t, -4);
    acb_add(z, z, t, bits);
    acb_get_mid(z, z);
    acb_clear(t);
}

/* The jets by the rectangular splitting with exact short block
   numerators against acb_hypgeom_pfq_series_direct; the jets of J, Y, I,
   K by the bit-burst algorithm against acb_hypgeom_bessel_*_jet; the
   endpoint jets of Gamma(s, z) by binary splitting against the recurrence
   step by step. */
TEST_FUNCTION_START(acb_hypgeom_jet_rs_bb, state)
{
    slong iter, nsucc = 0;

    for (iter = 0; iter < 400 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr a, al, b, be, R;
        acb_poly_struct A[2], B[3];
        acb_poly_t W, F;
        acb_t w;
        slong p, q, m, prec, i, k;
        int terminating;

        p = n_randint(state, 2);
        q = p + 1 + n_randint(state, 2);
        m = 1 + n_randint(state, 5);
        prec = 32 + n_randint(state, 600);

        a = _acb_vec_init(p + 1);
        al = _acb_vec_init(p + 1);
        b = _acb_vec_init(q);
        be = _acb_vec_init(q);
        R = _acb_vec_init(m);
        acb_poly_init(W);
        acb_poly_init(F);
        acb_init(w);
        for (i = 0; i < 2; i++)
            acb_poly_init(A + i);
        for (i = 0; i < 3; i++)
            acb_poly_init(B + i);

        for (i = 0; i < p; i++)
        {
            acb_set_d_d(a + i, (double) ((slong) n_randint(state, 200) - 100) / 8.0,
                n_randint(state, 3) ? 0.0 : (double) ((slong) n_randint(state, 40) - 20) / 4.0);
            acb_set_si(al + i, (slong) n_randint(state, 5) - 2);
            acb_poly_set_coeff_acb(A + i, 0, a + i);
            acb_poly_set_coeff_acb(A + i, 1, al + i);
        }
        for (i = 0; i < q; i++)
        {
            if (i == q - 1 && n_randint(state, 2))
            {
                acb_one(b + i);
                acb_zero(be + i);
            }
            else
            {
                acb_set_d_d(b + i, (double) ((slong) n_randint(state, 200) - 60) / 8.0,
                    n_randint(state, 3) ? 0.0 : (double) ((slong) n_randint(state, 40) - 20) / 4.0);
                acb_set_si(be + i, (slong) n_randint(state, 5) - 2);
            }
            acb_poly_set_coeff_acb(B + i, 0, b + i);
            acb_poly_set_coeff_acb(B + i, 1, be + i);
        }

        if (n_randint(state, 2))
            long_near(w, (double) ((slong) n_randint(state, 400) - 200) / 4.0,
                n_randint(state, 2) ? 0.0 : (double) ((slong) n_randint(state, 400) - 200) / 4.0,
                state, prec + 20);
        else
            acb_set_d_d(w, (double) ((slong) n_randint(state, 400) - 200) / 4.0,
                n_randint(state, 2) ? 0.0 : (double) ((slong) n_randint(state, 40) - 20) / 4.0);
        acb_poly_set_acb(W, w);

        if (_acb_hypgeom_pfq_jet_rs(R, a, al, p, b, be, q, w, m, prec))
        {
            acb_hypgeom_pfq_series_direct(F, A, p, B, q, W, 0, -1, m, prec);
            acb_poly_fit_length(F, m);
            for (k = F->length; k < m; k++)
                acb_zero(F->coeffs + k);

            for (k = 0; k < m; k++)
            {
                if (!acb_overlaps(R + k, F->coeffs + k))
                {
                    flint_printf("FAIL: overlap (rs)\n\n");
                    flint_printf("p = %wd, q = %wd, m = %wd, prec = %wd, k = %wd\n", p, q, m, prec, k);
                    for (i = 0; i < p; i++)
                    {
                        flint_printf("a = "); acb_printd(a + i, 20); flint_printf("  alpha = "); acb_printd(al + i, 5); flint_printf("\n");
                    }
                    for (i = 0; i < q; i++)
                    {
                        flint_printf("b = "); acb_printd(b + i, 20); flint_printf("  beta = "); acb_printd(be + i, 5); flint_printf("\n");
                    }
                    flint_printf("w = "); acb_printd(w, 20); flint_printf("\n");
                    flint_printf("R = "); acb_printd(R + k, 30); flint_printf("\n");
                    flint_printf("F = "); acb_printd(F->coeffs + k, 30); flint_printf("\n");
                    flint_abort();
                }
            }

            /* (no great loss in the constant term, except where the
               series terminates at e = 0 and its coefficients in e do
               not: all coefficients share the error of the largest) */
            terminating = 0;
            for (i = 0; i < p; i++)
                if (acb_is_int(a + i) && arb_is_nonpositive(acb_realref(a + i)))
                    terminating = 1;
            if (!terminating && acb_rel_accuracy_bits(F->coeffs) > prec - 10
                && acb_rel_accuracy_bits(R) < prec - 40 && acb_bits(w) < 64)
            {
                flint_printf("FAIL: accuracy (rs)\n\n");
                flint_printf("p = %wd, q = %wd, m = %wd, prec = %wd\n", p, q, m, prec);
                for (i = 0; i < p; i++)
                {
                    flint_printf("a = "); acb_printd(a + i, 20); flint_printf("  alpha = "); acb_printd(al + i, 5); flint_printf("\n");
                }
                for (i = 0; i < q; i++)
                {
                    flint_printf("b = "); acb_printd(b + i, 20); flint_printf("  beta = "); acb_printd(be + i, 5); flint_printf("\n");
                }
                flint_printf("w = "); acb_printd(w, 20); flint_printf("\n");
                flint_printf("R = "); acb_printd(R, 30); flint_printf("\n");
                flint_printf("F = "); acb_printd(F->coeffs, 30); flint_printf("\n");
                flint_abort();
            }
            nsucc++;
        }

        _acb_vec_clear(a, p + 1);
        _acb_vec_clear(al, p + 1);
        _acb_vec_clear(b, q);
        _acb_vec_clear(be, q);
        _acb_vec_clear(R, m);
        acb_poly_clear(W);
        acb_poly_clear(F);
        acb_clear(w);
        for (i = 0; i < 2; i++)
            acb_poly_clear(A + i);
        for (i = 0; i < 3; i++)
            acb_poly_clear(B + i);
    }

    if (nsucc < 10 * 0.1 * flint_test_multiplier())
    {
        flint_printf("FAIL: too few successes (rs): %wd\n", nsucc);
        flint_abort();
    }

    nsucc = 0;
    for (iter = 0; iter < 60 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, z;
        acb_ptr A, B;
        slong len, prec, k;
        int kind;

        kind = n_randint(state, 4);
        len = 1 + n_randint(state, 4);
        prec = 64 + n_randint(state, 700);

        acb_init(nu);
        acb_init(z);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        acb_set_d(nu, (double) ((slong) n_randint(state, 200) - (kind == 1 || kind == 3 ? 100 : 0)) / 4.0);
        long_near(z, 1.0 + n_randint(state, 120), n_randint(state, 2) ? 0.0 : (double) ((slong) n_randint(state, 60) - 30),
            state, 64 + n_randint(state, 2 * prec));

        if (_acb_hypgeom_bessel_bb_jet(A, kind, nu, z, len, prec))
        {
            if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
                acb_hypgeom_bessel_j_jet(B, nu, z, len, 1, prec);
            else if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
                acb_hypgeom_bessel_y_jet(B, nu, z, len, 1, prec);
            else if (kind == ACB_HYPGEOM_KIND_BESSEL_I)
                acb_hypgeom_bessel_i_jet(B, nu, z, len, 1, prec);
            else
                acb_hypgeom_bessel_k_jet(B, nu, z, len, 1, prec);

            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(A + k, B + k))
                {
                    flint_printf("FAIL: overlap (bb)\n\n");
                    flint_printf("kind = %d, len = %wd, prec = %wd, k = %wd\n", kind, len, prec, k);
                    flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    flint_printf("A = "); acb_printd(A + k, 30); flint_printf("\n");
                    flint_printf("B = "); acb_printd(B + k, 30); flint_printf("\n");
                    flint_abort();
                }
            }
            nsucc++;
        }

        acb_clear(nu);
        acb_clear(z);
        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
    }

    if (nsucc < 10 * 0.1 * flint_test_multiplier())
    {
        flint_printf("FAIL: too few successes (bb): %wd\n", nsucc);
        flint_abort();
    }

    /* the first n terms (any p, q) against pfq_series_direct with the
       same n */
    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr a, al, b, be, R;
        acb_poly_struct A[2], B[2];
        acb_poly_t W, F;
        acb_t w;
        slong p, q, m, prec, n, i, k;

        p = n_randint(state, 3);
        q = n_randint(state, 3);
        m = 1 + n_randint(state, 5);
        n = n_randint(state, 60);
        prec = 32 + n_randint(state, 400);

        a = _acb_vec_init(3);
        al = _acb_vec_init(3);
        b = _acb_vec_init(3);
        be = _acb_vec_init(3);
        R = _acb_vec_init(m);
        acb_poly_init(W);
        acb_poly_init(F);
        acb_init(w);
        for (i = 0; i < 2; i++)
        {
            acb_poly_init(A + i);
            acb_poly_init(B + i);
        }

        for (i = 0; i < p; i++)
        {
            acb_set_d_d(a + i, (double) ((slong) n_randint(state, 200) - 100) / 8.0,
                n_randint(state, 3) ? 0.0 : (double) ((slong) n_randint(state, 40) - 20) / 4.0);
            acb_set_si(al + i, (slong) n_randint(state, 5) - 2);
            acb_poly_set_coeff_acb(A + i, 0, a + i);
            acb_poly_set_coeff_acb(A + i, 1, al + i);
        }
        for (i = 0; i < q; i++)
        {
            acb_set_d_d(b + i, (double) ((slong) n_randint(state, 200) - 60) / 8.0,
                n_randint(state, 3) ? 0.0 : (double) ((slong) n_randint(state, 40) - 20) / 4.0);
            acb_set_si(be + i, (slong) n_randint(state, 5) - 2);
            acb_poly_set_coeff_acb(B + i, 0, b + i);
            acb_poly_set_coeff_acb(B + i, 1, be + i);
        }
        long_near(w, (double) ((slong) n_randint(state, 400) - 200) / 64.0,
            n_randint(state, 2) ? 0.0 : (double) ((slong) n_randint(state, 400) - 200) / 64.0,
            state, 2 + n_randint(state, prec + 20));
        acb_poly_set_acb(W, w);

        if (_acb_hypgeom_pfq_jet_rs_sum(R, a, al, p, b, be, q, w, n, m, prec))
        {
            acb_hypgeom_pfq_series_direct(F, A, p, B, q, W, 0, n, m, prec);
            acb_poly_fit_length(F, m);
            for (k = F->length; k < m; k++)
                acb_zero(F->coeffs + k);

            for (k = 0; k < m; k++)
            {
                if (!acb_overlaps(R + k, F->coeffs + k))
                {
                    flint_printf("FAIL: overlap (rs_sum)\n\n");
                    flint_printf("p = %wd, q = %wd, n = %wd, m = %wd, prec = %wd, k = %wd\n", p, q, n, m, prec, k);
                    flint_printf("w = "); acb_printd(w, 20); flint_printf("\n");
                    flint_printf("R = "); acb_printd(R + k, 30); flint_printf("\n");
                    flint_printf("F = "); acb_printd(F->coeffs + k, 30); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        _acb_vec_clear(a, 3);
        _acb_vec_clear(al, 3);
        _acb_vec_clear(b, 3);
        _acb_vec_clear(be, 3);
        _acb_vec_clear(R, m);
        acb_poly_clear(W);
        acb_poly_clear(F);
        acb_clear(w);
        for (i = 0; i < 2; i++)
        {
            acb_poly_clear(A + i);
            acb_poly_clear(B + i);
        }
    }

    /* (at multipliers from 10) the jets at a turning point at high
       precision, where the cubic series is summed by binary splitting over
       Z[e] / e^m (from 20000 bits), against the sum step by step below */
    if (flint_test_multiplier() >= 10)
    {
        acb_t nu, z;
        acb_ptr A, B;
        slong k;

        acb_init(nu);
        acb_init(z);
        A = _acb_vec_init(2);
        B = _acb_vec_init(2);
        acb_set_si(nu, 786432);
        acb_set_si(z, 786478);
        acb_hypgeom_bessel_j_jet(A, nu, z, 2, 1, 20500);
        acb_hypgeom_bessel_j_jet(B, nu, z, 2, 1, 19500);
        for (k = 0; k < 2; k++)
        {
            if (!acb_overlaps(A + k, B + k) || acb_rel_accuracy_bits(A + k) < 20400)
            {
                flint_printf("FAIL: turning point (cubic binary splitting)\n\n");
                flint_printf("k = %wd\n", k);
                flint_printf("A = "); acb_printd(A + k, 30); flint_printf("\n");
                flint_printf("B = "); acb_printd(B + k, 30); flint_printf("\n");
                flint_abort();
            }
        }
        acb_clear(nu);
        acb_clear(z);
        _acb_vec_clear(A, 2);
        _acb_vec_clear(B, 2);
    }

    /* the jets of Gamma(s, z) where the asymptotic series applies (z of
       few or many bits) against the expansion at the end point */
    nsucc = 0;
    for (iter = 0; iter < 60 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z;
        acb_ptr A, B;
        slong len, prec, k;

        len = 1 + n_randint(state, 4);
        prec = 64 + n_randint(state, 500);

        acb_init(s);
        acb_init(z);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        acb_set_d_d(s, (double) ((slong) n_randint(state, 200) - 50) / 4.0,
            n_randint(state, 2) ? 0.0 : (double) ((slong) n_randint(state, 40) - 20) / 4.0);
        if (n_randint(state, 2))
            long_near(z, (double) prec * (2.0 + n_randint(state, 6)), n_randint(state, 2) ? 0.0 :
                (double) ((slong) n_randint(state, 4 * prec)) - 2.0 * prec, state, 200 + n_randint(state, prec));
        else
            acb_set_d_d(z, (double) prec * (2.0 + n_randint(state, 6)), n_randint(state, 2) ? 0.0 :
                (double) ((slong) n_randint(state, 4 * prec)) - 2.0 * prec);

        if (_acb_hypgeom_gamma_incomplete_endpoint_jet(B, s, z, len, prec))
        {
            acb_hypgeom_gamma_upper_jet(A, s, z, len, 1, 0, prec);

            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(A + k, B + k))
                {
                    flint_printf("FAIL: overlap (gamma asymp)\n\n");
                    flint_printf("len = %wd, prec = %wd, k = %wd\n", len, prec, k);
                    flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    flint_printf("A = "); acb_printd(A + k, 30); flint_printf("\n");
                    flint_printf("B = "); acb_printd(B + k, 30); flint_printf("\n");
                    flint_abort();
                }
            }
            nsucc++;
        }

        acb_clear(s);
        acb_clear(z);
        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
    }

    if (nsucc < 5 * 0.1 * flint_test_multiplier())
    {
        flint_printf("FAIL: too few successes (gamma asymp): %wd\n", nsucc);
        flint_abort();
    }

    /* the jets of Gamma(s, z) by the bit-burst algorithm */
    nsucc = 0;
    for (iter = 0; iter < 30 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z;
        acb_ptr A, B;
        slong len, prec, k;

        len = 1 + n_randint(state, 4);
        prec = 64 + n_randint(state, 700);

        acb_init(s);
        acb_init(z);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        acb_set_d_d(s, (double) ((slong) n_randint(state, 200) - 50) / 4.0,
            n_randint(state, 2) ? 0.0 : (double) ((slong) n_randint(state, 40) - 20) / 4.0);
        long_near(z, 1.0 + n_randint(state, 200), n_randint(state, 2) ? 0.0 : (double) ((slong) n_randint(state, 60) - 30),
            state, 64 + n_randint(state, 2 * prec));

        if (_acb_hypgeom_gamma_upper_bb_jet(A, s, z, len, prec))
        {
            acb_hypgeom_gamma_upper_jet(B, s, z, len, 1, 0, prec);

            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(A + k, B + k))
                {
                    flint_printf("FAIL: overlap (gamma bb)\n\n");
                    flint_printf("len = %wd, prec = %wd, k = %wd\n", len, prec, k);
                    flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    flint_printf("A = "); acb_printd(A + k, 30); flint_printf("\n");
                    flint_printf("B = "); acb_printd(B + k, 30); flint_printf("\n");
                    flint_abort();
                }
            }
            nsucc++;
        }

        acb_clear(s);
        acb_clear(z);
        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
    }

    if (nsucc < 5 * 0.1 * flint_test_multiplier())
    {
        flint_printf("FAIL: too few successes (gamma bb): %wd\n", nsucc);
        flint_abort();
    }

    /* the endpoint jets of Gamma(s, z) by binary splitting (from 2000
       bits) against the recurrence step by step (below) */
    nsucc = 0;
    for (iter = 0; iter < 20 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z;
        acb_ptr A, B;
        slong len, prec, k;
        int ok1, ok2;

        len = 1 + n_randint(state, 4);
        prec = 2000 + n_randint(state, 600);

        acb_init(s);
        acb_init(z);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        acb_set_d_d(s, (double) ((slong) n_randint(state, 400) - 100) / 8.0,
            n_randint(state, 2) ? 0.0 : (double) ((slong) n_randint(state, 80) - 40) / 4.0);
        acb_set_d_d(z, 3000.0 + n_randint(state, 20000),
            n_randint(state, 2) ? 0.0 : (double) ((slong) n_randint(state, 4000) - 2000));

        ok1 = _acb_hypgeom_gamma_incomplete_endpoint_jet(A, s, z, len, prec);
        ok2 = _acb_hypgeom_gamma_incomplete_endpoint_jet(B, s, z, len, 1999);

        if (ok1 && ok2)
        {
            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(A + k, B + k))
                {
                    flint_printf("FAIL: overlap (endpoint)\n\n");
                    flint_printf("len = %wd, prec = %wd, k = %wd\n", len, prec, k);
                    flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    flint_printf("A = "); acb_printd(A + k, 30); flint_printf("\n");
                    flint_printf("B = "); acb_printd(B + k, 30); flint_printf("\n");
                    flint_abort();
                }
            }
            nsucc++;
        }

        acb_clear(s);
        acb_clear(z);
        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
    }

    if (nsucc < 5 * 0.1 * flint_test_multiplier())
    {
        flint_printf("FAIL: too few successes (endpoint): %wd\n", nsucc);
        flint_abort();
    }

    /* the rectangular splitting of 0F1~(nu + 1 + e; w) for complex w of
       full precision: as accurate as the direct sum (the bound of the tail
       and the error of the blocks by magnitudes, not by boxes, which grew
       by sqrt(2) a step: some 1000 bits lost for |w| ~ 2.5 10^5) */
    for (iter = 0; iter < 10 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, w, S;
        acb_ptr bb, E;
        arb_t t;
        slong prec = 1000 + n_randint(state, 2000), m = 1 + n_randint(state, 3);

        acb_init(nu); acb_init(w); acb_init(S); arb_init(t);
        bb = _acb_vec_init(4);
        E = _acb_vec_init(m);

        acb_set_si(nu, n_randint(state, 2000));
        arb_set_si(acb_imagref(nu), (slong) n_randint(state, 1001) - 500);
        acb_mul_2exp_si(nu, nu, -2);
        /* w = -z^2 / 4, z ~ 10 to 1000 (1 + i/3), times 1 + pi 2^-10 */
        acb_set_si(w, 10 + n_randint(state, 990));
        arb_set_si(acb_imagref(w), (slong) n_randint(state, 400) - 200);
        arb_const_pi(t, prec + 20);
        arb_mul_2exp_si(t, t, -10);
        arb_add_ui(t, t, 1, prec + 20);
        acb_mul_arb(w, w, t, prec);
        acb_sqr(w, w, prec);
        acb_mul_2exp_si(w, w, -2);
        acb_neg(w, w);
        acb_get_mid(w, w);

        acb_add_ui(bb, nu, 1, ARF_PREC_EXACT);
        acb_one(bb + 1);
        acb_one(bb + 2);
        if (_acb_hypgeom_pfq_jet_rs(E, NULL, NULL, 0, bb, bb + 2, 2, w, m, prec))
        {
            acb_hypgeom_pfq_direct(S, NULL, 0, bb, 2, w, -1, prec);
            if (!acb_overlaps(E, S) || acb_rel_accuracy_bits(E) < acb_rel_accuracy_bits(S) - 20)
            {
                flint_printf("FAIL: rs for complex w\n\n");
                flint_printf("prec = %wd, m = %wd\n", prec, m);
                flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                flint_printf("E = "); acb_printd(E, 30); flint_printf("\n");
                flint_printf("S = "); acb_printd(S, 30); flint_printf("\n");
                flint_abort();
            }
        }

        acb_clear(nu); acb_clear(w); acb_clear(S); arb_clear(t);
        _acb_vec_clear(bb, 4);
        _acb_vec_clear(E, m);
    }

    /* (at multipliers from 10) Y of a large integer order below the turning
       point, beyond the depth of the lower saddle: the jet with the two
       pieces merged (it went to the DFT, 56 s at 8000 bits) */
    if (flint_test_multiplier() >= 10)
    {
        acb_t nu, z;
        acb_ptr A, B;
        slong k;

        acb_init(nu);
        acb_init(z);
        A = _acb_vec_init(3);
        B = _acb_vec_init(3);
        acb_set_si(nu, 786432);
        acb_set_si(z, 780544);
        acb_hypgeom_bessel_y_jet(A, nu, z, 3, 1, 4000);
        acb_hypgeom_bessel_y_jet(B, nu, z, 3, 1, 3000);
        for (k = 0; k < 3; k++)
        {
            if (!acb_overlaps(A + k, B + k) || acb_rel_accuracy_bits(A + k) < 3980)
            {
                flint_printf("FAIL: Y below the turning point (merged pieces)\n\n");
                flint_printf("k = %wd\n", k);
                flint_printf("A = "); acb_printd(A + k, 30); flint_printf("\n");
                flint_printf("B = "); acb_printd(B + k, 30); flint_printf("\n");
                flint_abort();
            }
        }
        acb_clear(nu);
        acb_clear(z);
        _acb_vec_clear(A, 3);
        _acb_vec_clear(B, 3);
    }

    /* sum_k w^k / ((1 - nu + e)_k k!) for nu ~ 2^k (11/8 + 3i/8): b far
       left of the origin, the tail bounded through Im b (the bound by
       Re b needed about -Re b terms and failed); against the direct
       sum */
    for (iter = 0; iter < 10 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, w, S;
        acb_ptr bb, E;
        slong prec = 64 + n_randint(state, 1000), m = 1 + n_randint(state, 3);

        acb_init(nu); acb_init(w); acb_init(S);
        bb = _acb_vec_init(4);
        E = _acb_vec_init(m);

        acb_set_si_si(nu, 11, 3);
        acb_mul_2exp_si(nu, nu, 7 + n_randint(state, 30));
        acb_set_si_si(w, (slong) n_randint(state, 41) - 20, (slong) n_randint(state, 41) - 20);
        acb_mul_2exp_si(w, w, -2);

        acb_sub_ui(bb, nu, 1, ARF_PREC_EXACT);
        acb_neg(bb, bb);
        acb_one(bb + 1);
        acb_one(bb + 2);
        if (!_acb_hypgeom_pfq_jet_rs(E, NULL, NULL, 0, bb, bb + 2, 2, w, m, prec))
        {
            flint_printf("FAIL: rs with b far left of the origin\n\n");
            flint_printf("prec = %wd, m = %wd\n", prec, m);
            flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
            flint_abort();
        }
        acb_hypgeom_pfq_direct(S, NULL, 0, bb, 2, w, -1, prec);
        if (!acb_overlaps(E, S) || acb_rel_accuracy_bits(E) < acb_rel_accuracy_bits(S) - 20)
        {
            flint_printf("FAIL: rs with b far left of the origin (value)\n\n");
            flint_printf("prec = %wd, m = %wd\n", prec, m);
            flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
            flint_printf("E = "); acb_printd(E, 30); flint_printf("\n");
            flint_printf("S = "); acb_printd(S, 30); flint_printf("\n");
            flint_abort();
        }

        acb_clear(nu); acb_clear(w); acb_clear(S);
        _acb_vec_clear(bb, 4);
        _acb_vec_clear(E, m);
    }

    /* Y of a large order below the turning point by the finite sums:
       the P part and N cancel (by some 50 bits at 4096 bits), which the
       precision did not include for Y, and the jet went to the DFT */
    {
        acb_t nu, z;
        acb_ptr A, B;
        slong k;

        acb_init(nu);
        acb_init(z);
        A = _acb_vec_init(2);
        B = _acb_vec_init(2);
        acb_set_d(nu, 11264.25);
        acb_set_si(z, 9152);
        acb_hypgeom_bessel_y_jet(A, nu, z, 2, 1, 4096);
        acb_hypgeom_bessel_y_jet(B, nu, z, 2, 1, 2048);
        for (k = 0; k < 2; k++)
        {
            if (!acb_overlaps(A + k, B + k) || acb_rel_accuracy_bits(A + k) < 4076)
            {
                flint_printf("FAIL: Y of large order, finite sums\n\n");
                flint_printf("k = %wd\n", k);
                flint_printf("A = "); acb_printd(A + k, 30); flint_printf("\n");
                flint_printf("B = "); acb_printd(B + k, 30); flint_printf("\n");
                flint_abort();
            }
        }
        acb_clear(nu);
        acb_clear(z);
        _acb_vec_clear(A, 2);
        _acb_vec_clear(B, 2);
    }

    /* the same for real b = 1 - nu far left of the origin (the tail by
       the walk through the poles of 1 / (b + k), where the terms are
       tiny), z << nu */
    for (iter = 0; iter < 10 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, w, S;
        acb_ptr bb, E;
        slong prec = 64 + n_randint(state, 1000), m = 1 + n_randint(state, 3);

        acb_init(nu); acb_init(w); acb_init(S);
        bb = _acb_vec_init(4);
        E = _acb_vec_init(m);

        acb_set_si(nu, 11);
        acb_mul_2exp_si(nu, nu, 7 + n_randint(state, 10));
        acb_set_d(w, 0.25);
        acb_add(nu, nu, w, ARF_PREC_EXACT);
        /* w = -z^2 / 4, z ~ nu / 32 (exact) */
        acb_mul_2exp_si(w, nu, -5);
        acb_set_round(w, w, 10);
        acb_get_mid(w, w);
        acb_sqr(w, w, ARF_PREC_EXACT);
        acb_mul_2exp_si(w, w, -2);
        acb_neg(w, w);

        acb_sub_ui(bb, nu, 1, ARF_PREC_EXACT);
        acb_neg(bb, bb);
        acb_one(bb + 1);
        acb_one(bb + 2);
        if (!_acb_hypgeom_pfq_jet_rs(E, NULL, NULL, 0, bb, bb + 2, 2, w, m, prec))
        {
            flint_printf("FAIL: rs with real b far left of the origin\n\n");
            flint_printf("prec = %wd, m = %wd\n", prec, m);
            flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
            flint_abort();
        }
        acb_hypgeom_pfq_direct(S, NULL, 0, bb, 2, w, -1, prec);
        if (!acb_overlaps(E, S) || acb_rel_accuracy_bits(E) < acb_rel_accuracy_bits(S) - 20)
        {
            flint_printf("FAIL: rs with real b far left of the origin (value)\n\n");
            flint_printf("prec = %wd, m = %wd\n", prec, m);
            flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
            flint_printf("E = "); acb_printd(E, 30); flint_printf("\n");
            flint_printf("S = "); acb_printd(S, 30); flint_printf("\n");
            flint_abort();
        }

        acb_clear(nu); acb_clear(w); acb_clear(S);
        _acb_vec_clear(bb, 4);
        _acb_vec_clear(E, m);
    }

    TEST_FUNCTION_END(state);
}

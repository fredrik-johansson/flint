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
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* The routes of the Bessel dispatcher (the method attempts of the
   outermost evaluation, see _acb_hypgeom_bessel_trace_set in impl.h) for a
   table of cases, pinned: a change of route shows up here, to be
   checked against the cost it was made for and the table updated.  The
   routes are compared on x86-64 only, where they were recorded (the
   choices are made in double precision, and libm may differ in the last
   place elsewhere); everywhere the results must overlap a reference at
   a higher precision and reach the recorded accuracy within 4 bits.
   The input is exact unless radexp != 0, which gives nu and z radii of
   2^radexp. */

typedef struct
{
    char F;
    int scaled;
    double nr, ni, zr, zi;
    slong prec;
    slong radexp;
    const char * route;
    slong acc;
}
bessel_route_case;

static const bessel_route_case bessel_route_cases[] = {
    { 'J', 0, 0, 0, 1, 0, 53, 0, "n", 51 },
    { 'J', 0, 10.25, 0, 13.75, 0, 53, 0, "n", 51 },
    { 'J', 0, 10.25, 0, 13.75, 0, 128, 0, "n", 126 },
    { 'J', 0, 10.25, 0, 13.75, 0, 1024, 0, "n", 1022 },
    { 'J', 0, 10.25, 0, 13.75, 7.5, 128, 0, "n", 126 },
    { 'J', 0, 100.25, 0, 130.5, 0, 512, 0, "n", 510 },
    { 'J', 0, 1000.25, 0, 500, 0, 128, 0, "i", 126 },
    { 'J', 0, 1000.25, 0, 900, 0, 128, 0, "is", 126 },
    { 'J', 0, 1000.25, 0, 1000.5, 0, 128, 0, "i", 126 },
    { 'J', 0, 1000.25, 0, 3000, 0, 128, 0, "i", 126 },
    { 'J', 0, 0.25, 0, 1000.5, 0, 53, 0, "n", 51 },
    { 'J', 0, 10, 0, 1000.5, 0, 128, 0, "n", 126 },
    { 'J', 0, -10.75, 0, 20, 0, 128, 0, "n", 126 },
    { 'J', 0, 3, 4, 5, -2, 256, 0, "n", 254 },
    { 'J', 0, 1e6, 0, 1.05e6, 0, 64, 0, "i", 62 },
    { 'J', 0, 1e10, 0, 5e9, 0, 128, 0, "i", 126 },
    { 'J', 0, 0.5, 0, 1e-10, 0, 53, 0, "n", 51 },
    { 'Y', 0, 0, 0, 1, 0, 53, 0, "n", 51 },
    { 'Y', 0, 10, 0, 13.75, 0, 53, 0, "n", 51 },
    { 'Y', 0, 10.25, 0, 13.75, 0, 53, 0, "n", 51 },
    { 'Y', 0, 1, 0, 13.75, 0, 128, 0, "n", 126 },
    { 'Y', 0, 1000, 0, 1, 0, 128, 0, "o", 126 },
    { 'Y', 0, 1000.25, 0, 500, 0, 128, 0, "n", 126 },
    { 'Y', 0, 1000.25, 0, 1100, 0, 256, 0, "a", 254 },
    { 'Y', 0, 5.25, 0, 3, 4, 128, 0, "n", 126 },
    { 'Y', 0, 2000, 0, 1600, 0, 2048, 0, "r", 2046 },
    { 'Y', 0, 10.25, 0, -7.5, 0.5, 128, 0, "n", 126 },
    { 'I', 0, 0, 0, 1, 0, 53, 0, "s", 51 },
    { 'I', 0, 10.25, 0, 13.75, 0, 128, 0, "s", 126 },
    { 'I', 0, 100.25, 0, 30, 0, 512, 0, "s", 510 },
    { 'I', 0, -3.5, 0, 7, 0, 128, 0, "a", 126 },
    { 'I', 1, 2.5, 0, 300, 0, 128, 0, "a", 126 },
    { 'I', 0, 3, 2, 5, 1, 256, 0, "s", 254 },
    { 'K', 0, 0, 0, 1, 0, 53, 0, "s", 51 },
    { 'K', 0, 1, 0, 1, 0, 53, 0, "s", 51 },
    { 'K', 0, 10, 0, 13.75, 0, 53, 0, "s", 51 },
    { 'K', 0, 32.25, 0, 64.5, 0, 128, 0, "a", 126 },
    { 'K', 0, 100, 0, 30, 0, 1024, 0, "s", 1022 },
    { 'K', 0, 100.25, 0, 75.5, 0, 1024, 0, "s", 1022 },
    { 'K', 0, 0.25, 0, 1000, 0, 53, 0, "a", 51 },
    { 'K', 1, 24.98, 0, 19.2, 0, 64, 0, "s", 62 },
    { 'K', 0, 2.5, 3, 4, -1, 128, 0, "s", 126 },
    { 'K', 0, 600, 0, 300, 0, 1024, 0, "r", 1022 },
    { 'J', 0, 10.25, 0, 13.75, 0, 64, -30, "nnec", 28 },
    { 'J', 0, 100.25, 0, 130.5, 0, 128, -60, "ei", 58 },
    { 'Y', 0, 10.25, 0, 13.75, 0, 64, -20, "nnei", 17 },
    { 'I', 0, 10.25, 0, 13.75, 0, 64, -30, "n", 26 },
    { 'K', 0, 24.98, 0, 19.2, 0, 64, -28, "nnem", 26 },
    { 'K', 1, 24.98, 0, 19.2, 0, 64, -28, "nne", 26 },
    { 'J', 0, 1000.25, 0, 1000.5, 0, 128, -100, "i", 100 },
    { 'K', 0, 3, 0, 2, 0, 128, -10, "nem", 8 },
};

static void
bessel_route_eval(acb_t r, char F, int scaled, const acb_t nu, const acb_t z, slong prec)
{
    switch (F)
    {
        case 'J': acb_hypgeom_bessel_j(r, nu, z, prec); break;
        case 'Y': acb_hypgeom_bessel_y(r, nu, z, prec); break;
        case 'I':
            if (scaled)
                acb_hypgeom_bessel_i_scaled(r, nu, z, prec);
            else
                acb_hypgeom_bessel_i(r, nu, z, prec);
            break;
        default:
            if (scaled)
                acb_hypgeom_bessel_k_scaled(r, nu, z, prec);
            else
                acb_hypgeom_bessel_k(r, nu, z, prec);
    }
}

TEST_FUNCTION_START(acb_hypgeom_bessel_routes, state)
{
    slong i, j, n, ncases;
    acb_t nu, z, r, r2;
    acb_hypgeom_bessel_trace_struct T;
    char top[ACB_HYPGEOM_BESSEL_TRACE_LEN + 1];

    acb_init(nu);
    acb_init(z);
    acb_init(r);
    acb_init(r2);

    ncases = sizeof(bessel_route_cases) / sizeof(bessel_route_case);

    for (i = 0; i < ncases; i++)
    {
        const bessel_route_case * c = bessel_route_cases + i;

        acb_set_d_d(nu, c->nr, c->ni);
        acb_set_d_d(z, c->zr, c->zi);
        if (c->radexp != 0)
        {
            mag_set_ui_2exp_si(arb_radref(acb_realref(nu)), 1, c->radexp);
            mag_set_ui_2exp_si(arb_radref(acb_realref(z)), 1, c->radexp);
            if (c->zi != 0)
                mag_set_ui_2exp_si(arb_radref(acb_imagref(z)), 1, c->radexp);
        }

        memset(&T, 0, sizeof(T));
        _acb_hypgeom_bessel_trace_set(&T);
        bessel_route_eval(r, c->F, c->scaled, nu, z, c->prec);
        _acb_hypgeom_bessel_trace_set(NULL);

        for (j = n = 0; j < FLINT_MIN(T.n, ACB_HYPGEOM_BESSEL_TRACE_LEN); j++)
            if (T.level[j] == 1)
                top[n++] = T.route[j];
        top[n] = '\0';

        bessel_route_eval(r2, c->F, c->scaled, nu, z, c->prec + 64);

#if defined(__x86_64__) && FLINT_BITS == 64
        if (strcmp(top, c->route) != 0)
        {
            flint_printf("FAIL: route (case %wd)\n\n", i);
            flint_printf("%c scaled = %d, nu = %g + %gi, z = %g + %gi, prec = %wd, radexp = %wd\n",
                c->F, c->scaled, c->nr, c->ni, c->zr, c->zi, c->prec, c->radexp);
            flint_printf("route = %s (all: %s), expected %s\n\n", top, T.route, c->route);
            flint_abort();
        }
#endif

        if (!acb_overlaps(r, r2) || acb_rel_accuracy_bits(r) < c->acc - 4)
        {
            flint_printf("FAIL: value (case %wd)\n\n", i);
            flint_printf("%c scaled = %d, nu = %g + %gi, z = %g + %gi, prec = %wd, radexp = %wd\n",
                c->F, c->scaled, c->nr, c->ni, c->zr, c->zi, c->prec, c->radexp);
            flint_printf("r = "); acb_printd(r, 30); flint_printf("\n\n");
            flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
            flint_printf("accuracy %wd, expected %wd\n\n", acb_rel_accuracy_bits(r), c->acc);
            flint_abort();
        }
    }

    acb_clear(nu);
    acb_clear(z);
    acb_clear(r);
    acb_clear(r2);

    TEST_FUNCTION_END(state);
}

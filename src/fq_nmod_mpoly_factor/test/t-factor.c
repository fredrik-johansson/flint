/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "test_helpers.h"
#include "nmod_poly.h"
#include "fq_nmod.h"
#include "fmpz.h"
#include "fq_nmod_mpoly_factor.h"

/* Defined in t-factor.c, t-factor_wang.c, t-factor_zassenhaus.c,
 * t-factor_zippel.c */
#ifndef check_omega
#define check_omega check_omega
/* check total number of factors with multiplicity is between lower and upper */
void check_omega(
        slong lower,
        slong upper,
        const fq_nmod_mpoly_t p,
        const fq_nmod_mpoly_ctx_t ctx,
        int (* factor_fun)(fq_nmod_mpoly_factor_t, const fq_nmod_mpoly_t, const fq_nmod_mpoly_ctx_t))
{
    slong i;
    fq_nmod_mpoly_t q;
    fq_nmod_mpoly_factor_t g, h;
    fmpz_t omega;

    fmpz_init(omega);
    fq_nmod_mpoly_factor_init(g, ctx);
    fq_nmod_mpoly_factor_init(h, ctx);
    fq_nmod_mpoly_init(q, ctx);

    if (!factor_fun(g, p, ctx))
    {
        flint_printf("FAIL:\ncheck factorization 1 could be computed\n");
        fflush(stdout);
        flint_abort();
    }

    if (factor_fun != fq_nmod_mpoly_factor)
    {
        if (!fq_nmod_mpoly_factor(h, p, ctx))
        {
            flint_printf("FAIL:\ncheck factorization 2 could be computed\n");
            fflush(stdout);
            flint_abort();
        }
    }

    for (i = 0; i < g->num; i++)
    {
        if (!fq_nmod_mpoly_is_monic(g->poly + i, ctx))
        {
            flint_printf("FAIL:\nfactorization is not unit normal\n");
            fflush(stdout);
            flint_abort();
        }
    }

    fmpz_zero(omega);
    for (i = 0; i < g->num; i++)
        fmpz_add(omega, omega, g->exp + i);

    if (fmpz_cmp_si(omega, lower) < 0 || fmpz_cmp_si(omega, upper) > 0)
    {
        flint_printf("FAIL:\nfactorization has wrong number of factors\n");
        fflush(stdout);
        flint_abort();
    }

    fq_nmod_mpoly_factor_expand(q, g, ctx);

    if (!fq_nmod_mpoly_equal(q, p, ctx))
    {
        flint_printf("FAIL:\nfactorization does not match original polynomial\n");
        fflush(stdout);
        flint_abort();
    }

    if (factor_fun != fq_nmod_mpoly_factor)
    {
        fq_nmod_mpoly_factor_sort(g, ctx);
        fq_nmod_mpoly_factor_sort(h, ctx);

        if (fq_nmod_mpoly_factor_cmp(g, h, ctx) != 0)
        {
            flint_printf("factorizations do not match\n");
            fflush(stdout);
            flint_abort();
        }
    }

    for (i = 0; i < g->num; i++)
    {
        fq_nmod_mpoly_factor(h, g->poly + i, ctx);
        if (h->num != 1 || !fmpz_is_one(h->exp + 0))
        {
            flint_printf("FAIL:\nfactor is reducible\n");
            fflush(stdout);
            flint_abort();
        }
    }

    fq_nmod_mpoly_clear(q, ctx);
    fq_nmod_mpoly_factor_clear(g, ctx);
    fq_nmod_mpoly_factor_clear(h, ctx);
    fmpz_clear(omega);
}
#endif

TEST_FUNCTION_START(fq_nmod_mpoly_factor, state)
{
    slong i, j, tmul = 120;

    /* a bivariate image whose local factors combine only in threes: the
       recombination in subsets of at most two failed, and the lattice
       was rebuilt at the same precision (so without progress) forever;
       7 factors, 11 with multiplicity */
    {
        fq_nmod_mpoly_ctx_t ctx;
        fq_nmod_mpoly_t a;
        fq_nmod_ctx_t fqctx;
        nmod_poly_t m;
        /* (in pieces: a literal of over 4095 characters is not portable) */
        static const char * pieces[] = {
            "(11072050*#+53482817)*x1^11*x2^8*x3^3*x4^4*x5^9"
            "+(58380799*#+47468900)*x1^11*x2^7*x3^4*x4^2*x5^10"
            "+(14376781*#+14420626)*x1^11*x2^7*x3*x4^4*x5^6"
            "+(4077494*#+18356205)*x1^11*x2^6*x3^3*x4^8*x5^10"
            "+(37099202*#+39045800)*x1^11*x2^5*x3^7*x4^3*x5^6"
            "+(27967636*#+21935924)*x1^11*x2^5*x3^4*x4^6*x5^11"
            "+(25305024*#+23045785)*x1^11*x2^5*x3^4*x4^2*x5^6"
            "+(7841664*#+1360074)*x1^11*x2^5*x3*x4^8*x5^7"
            "+(34494449*#+32662313)*x1^11*x2^4*x3^8*x4*x5^7"
            "+(33655097*#+51140553)*x1^11*x2^4*x3^5*x4^3*x5^3"
            "+(31851805*#+29083444)*x1^11*x2^4*x3^5*x5^7"
            "+(13292560*#+52447072)*x1^11*x2^4*x3^2*x4^2*x5^3"
            "+(50404532*#+19844541)*x1^11*x2^3*x3^7*x4^7*x5^7"
            "+(40296799*#+40219883)*x1^11*x2^3*x3^4*x4^6*x5^7"
            "+(36581848*#+43884640)*x1^11*x2^2*x3^8*x4^5*x5^8"
            "+(33533256*#+56904871)*x1^11*x2^2*x3^5*x4^7*x5^4"
            "+(17430751*#+15970161)*x1^11*x2^2*x3^5*x4^4*x5^8"
            "+(19642987*#+15070326)*x1^11*x2^2*x3^2*x4^6*x5^4"
            "+(32666587*#+51194873)*x1^10*x2^8*x3^2*x4^4*x5^9"
            "+(35309375*#+549499)*x1^10*x2^6*x3^3*x4^3*x5^9"
            "+(42734250*#+22917820)*x1^10*x2^6*x3^2*x4^8*x5^10"
            "+(15795246*#+47304197)*x1^10*x2^5*x3^6*x4^3*x5^6"
            "+(15034129*#+5306061)*x1^10*x2^5*x3^3*x4^2*x5^6"
            "+(32956379*#+15127758)*x1^10*x2^4*x3^3*x4^7*x5^10"
            "+(33863834*#+30133015)*x1^10*x2^3*x3^7*x4^2*x5^6"
            "+(632831*#+36027640)*x1^10*x2^3*x3^6*x4^7*x5^7"
            "+(43529087*#+8390307)*x1^10*x2^3*x3^4*x4*x5^6"
            "+(50045693*#+37945886)*x1^10*x2^3*x3^3*x4^6*x5^7"
            "+(45785683*#+37201032)*x1^10*x2*x3^7*x4^6*x5^7"
            "+(5284938*#+55194828)*x1^10*x2*x3^4*x4^5*x5^7"
            "+(42919862*#+50696848)*x1^9*x2^8*x3^5*x4^3*x5^10"
            "+(48339174*#+8308091)*x1^9*x2^7*x3^6*x4*x5^11"
            "+(59733422*#+34530846)*x1^9*x2^7*x3^3*x4^3*x5^7",
            "+(42608219*#+29071219)*x1^9*x2^6*x3^5*x4^7*x5^11"
            "+(59355918*#+9163448)*x1^9*x2^5*x3^6*x4^5*x5^12"
            "+(15154345*#+27826437)*x1^9*x2^5*x3^3*x4^7*x5^8"
            "+(49387813*#+35087180)*x1^8*x2^8*x3^4*x4^5*x5^6"
            "+(2022992*#+21986452)*x1^8*x2^8*x3^4*x4^3*x5^10"
            "+(53591310*#+39407476)*x1^8*x2^7*x3^7*x4^2*x5^8"
            "+(45010901*#+52249830)*x1^8*x2^7*x3^5*x4^3*x5^7"
            "+(33180698*#+10759517)*x1^8*x2^7*x3^2*x4^5*x5^3"
            "+(37041180*#+5158089)*x1^8*x2^6*x3^8*x5^9"
            "+(27187056*#+31394938)*x1^8*x2^6*x3^5*x4^2*x5^10"
            "+(8797873*#+55451801)*x1^8*x2^6*x3^5*x4^2*x5^5"
            "+(30978670*#+41150089)*x1^8*x2^6*x3^4*x4^9*x5^7"
            "+(30254355*#+19828698)*x1^8*x2^6*x3^4*x4^7*x5^11"
            "+(59598834*#+23760107)*x1^8*x2^5*x3^7*x4^6*x5^9"
            "+(46181561*#+46477332)*x1^8*x2^5*x3^5*x4^7*x5^8"
            "+(41739056*#+12001421)*x1^8*x2^5*x3^2*x4^9*x5^4"
            "+(35815460*#+25590628)*x1^8*x2^4*x3^8*x4^4*x5^10"
            "+(19524273*#+57630572)*x1^8*x2^4*x3^5*x4^6*x5^11"
            "+(55921086*#+36656855)*x1^8*x2^4*x3^5*x4^6*x5^6"
            "+(21379595*#+44885696)*x1^7*x2^9*x3^4*x4^3*x5^9"
            "+(58482021*#+27746051)*x1^7*x2^8*x3^3*x4^5*x5^6"
            "+(19254592*#+32924206)*x1^7*x2^7*x3^6*x4^2*x5^8"
            "+(28450673*#+29649937)*x1^7*x2^7*x3^4*x4^7*x5^10"
            "+(10790451*#+44712289)*x1^7*x2^6*x3^8*x4^2*x5^6"
            "+(53657996*#+54878189)*x1^7*x2^6*x3^5*x4^5*x5^6"
            "+(34070766*#+12009922)*x1^7*x2^6*x3^5*x4*x5^6"
            "+(20189886*#+51285202)*x1^7*x2^6*x3^4*x4^4*x5^6"
            "+(52564718*#+51528381)*x1^7*x2^6*x3^3*x4^9*x5^7"
            "+(17047959*#+43653819)*x1^7*x2^5*x3^7*x4*x5^8"
            "+(38689226*#+49060872)*x1^7*x2^5*x3^6*x4^6*x5^9"
            "+(43135793*#+22883779)*x1^7*x2^5*x3^5*x4^4*x5^9"
            "+(39853884*#+12520199)*x1^7*x2^4*x3^8*x4^6*x5^7"
            "+(8678249*#+11664231)*x1^7*x2^4*x3^6*x4^2*x5^10",
            "+(23486393*#+45808202)*x1^7*x2^4*x3^5*x4^9*x5^7"
            "+(39944884*#+32419883)*x1^7*x2^4*x3^5*x4^5*x5^7"
            "+(17081218*#+16069042)*x1^7*x2^4*x3^4*x4^8*x5^7"
            "+(9205677*#+5133615)*x1^7*x2^4*x3^3*x4^4*x5^6"
            "+(23897341*#+40821006)*x1^7*x2^3*x3^9*x4^4*x5^3"
            "+(45563832*#+26478412)*x1^7*x2^3*x3^7*x4^5*x5^9"
            "+(9944311*#+14001937)*x1^7*x2^3*x3^6*x4^3*x5^3"
            "+(48216112*#+15929440)*x1^7*x2^3*x3^5*x4^8*x5^10"
            "+(54316662*#+30389935)*x1^7*x2^2*x3^6*x4^6*x5^11"
            "+(29528693*#+4844713)*x1^7*x2^2*x3^3*x4^8*x5^7"
            "+(27429086*#+53367128)*x1^7*x2*x3^9*x4^8*x5^4"
            "+(46231605*#+11149662)*x1^7*x2*x3^6*x4^7*x5^4"
            "+(5834460*#+52889761)*x1^6*x2^5*x3^4*x4^4*x5^9"
            "+(39802776*#+16380853)*x1^6*x2^3*x3^5*x4^3*x5^9"
            "+(35266511*#+7254874)*x1^6*x2^3*x3^4*x4^8*x5^10"
            "+(6088532*#+47939864)*x1^6*x2*x3^5*x4^7*x5^10"
            "+(33738127*#+34626662)*x1^5*x2^9*x3^6*x4^2*x5^10"
            "+(38641871*#+9663389)*x1^5*x2^7*x3^6*x4^6*x5^11"
            "+(13169294*#+17960587)*x1^5*x2^6*x3^7*x4^4*x5^7"
            "+(55472714*#+17636111)*x1^5*x2^4*x3^7*x4^8*x5^8"
            "+(50544810*#+8773875)*x1^4*x2^9*x3^5*x4^4*x5^6"
            "+(2857532*#+50023460)*x1^4*x2^8*x3^8*x4*x5^8"
            "+(57038963*#+53282723)*x1^4*x2^7*x3^5*x4^8*x5^7"
            "+(36973847*#+32126872)*x1^4*x2^6*x3^8*x4^5*x5^9"
            "+(26515702*#+35674370)*x1^4*x2^6*x3^6*x4^6*x5^3"
            "+(38645125*#+16873473)*x1^4*x2^5*x3^9*x4^3*x5^5"
            "+(3413481*#+48957771)*x1^4*x2^4*x3^6*x4^10*x5^4"
            "+(27955088*#+12802640)*x1^4*x2^3*x3^9*x4^7*x5^6"
            "+(11409170*#+51050705)*x1^3*x2^6*x3^6*x4^3*x5^9"
            "+(38147258*#+56182815)*x1^3*x2^4*x3^6*x4^7*x5^10"
            "+(36593757*#+51670480)*x1^3*x2^3*x3^7*x4^5*x5^6"
            "+(13421833*#+11531316)*x1^3*x2*x3^7*x4^9*x5^7"};
        char * str;
        slong k, len = 0;


        nmod_poly_init(m, UWORD(60203779));
        nmod_poly_set_coeff_ui(m, 0, 13516455);
        nmod_poly_set_coeff_ui(m, 1, 7486524);
        nmod_poly_set_coeff_ui(m, 2, 1);
        fq_nmod_ctx_init_modulus(fqctx, m, "#");
        fq_nmod_mpoly_ctx_init(ctx, 5, ORD_LEX, fqctx);
        fq_nmod_mpoly_init(a, ctx);

        for (k = 0; k < 3; k++)
            len += strlen(pieces[k]);
        str = flint_malloc(len + 1);
        str[0] = '\0';
        for (k = 0; k < 3; k++)
            strcat(str, pieces[k]);
        fq_nmod_mpoly_set_str_pretty(a, str, NULL, ctx);
        flint_free(str);
        check_omega(11, 11, a, ctx, fq_nmod_mpoly_factor);

        fq_nmod_mpoly_clear(a, ctx);
        fq_nmod_mpoly_ctx_clear(ctx);
        fq_nmod_ctx_clear(fqctx);
        nmod_poly_clear(m);
    }

    /* issue 2611: crash in more: branch of n_bpoly_fq_factor_lgprime */
    {
        fq_nmod_mpoly_ctx_t ctx;
        fq_nmod_mpoly_t a;
        const char * vars[] = {"x", "y", "z"};

        fq_nmod_mpoly_ctx_init_deg(ctx, 3, ORD_LEX, 3, 1);
        fq_nmod_mpoly_init(a, ctx);

        fq_nmod_mpoly_set_str_pretty(a,
                "x^18+x^12*y^6+x^6*y^12+y^18"
                "+x^12*y^4*z^2+2*x^10*y^6*z^2+2*x^6*y^10*z^2+x^4*y^12*z^2"
                "+x^12*y^2*z^4+2*x^10*y^4*z^4+2*x^4*y^10*z^4+x^2*y^12*z^4"
                "+x^12*z^6+2*x^10*y^2*z^6+x^6*y^6*z^6+2*x^2*y^10*z^6+y^12*z^6"
                "+2*x^6*y^2*z^10+2*x^4*y^4*z^10+2*x^2*y^6*z^10"
                "+x^6*z^12+x^4*y^2*z^12+x^2*y^4*z^12+y^6*z^12+z^18",
                vars, ctx);
        check_omega(1, 1, a, ctx, fq_nmod_mpoly_factor);

        /* additional irreducible polys over GF(3) exercising the same path */
        fq_nmod_mpoly_set_str_pretty(a,
                "x^11*y+2*x^10*y^2+2*x^10*y*z+2*x^10*z^2+x^9*y^3+x^9*y^2*z"
                "+x^9*z^3+2*x^8*y^4+x^8*y^3*z+x^8*y*z^3+2*x^8*z^4+x^7*y^5"
                "+x^7*y^4*z+x^7*y^3*z^2+2*x^7*y^2*z^3+x^7*y*z^4+2*x^7*z^5"
                "+x^6*y^6+x^6*y^5*z+2*x^6*y^4*z^2+2*x^6*y*z^5+x^5*y^6*z"
                "+2*x^5*y^5*z^2+2*x^5*y^4*z^3+2*x^5*y^2*z^5+2*x^5*z^7"
                "+x^4*y^8+x^4*y^7*z+2*x^4*y^6*z^2+x^4*y^5*z^3+2*x^4*y^3*z^5"
                "+x^4*y^2*z^6+2*x^4*z^8+x^3*y^9+x^3*y^8*z+2*x^3*y^6*z^3"
                "+2*x^3*y^5*z^4+x^3*y^4*z^5+x^3*y^3*z^6+2*x^3*y^2*z^7"
                "+2*x^3*y*z^8+2*x^3*z^9+2*x^2*y^7*z^3+x^2*y^6*z^4"
                "+2*x^2*y^5*z^5+x^2*y^4*z^6+x^2*y^3*z^7+x^2*y^2*z^8"
                "+x^2*y*z^9+x^2*z^10+x*y^10*z+x*y^9*z^2+x*y^8*z^3"
                "+x*y^6*z^5+x*y^4*z^7+x*y^2*z^9+2*y^12+2*y^8*z^4+y^7*z^5"
                "+y^6*z^6+y^5*z^7+2*y^2*z^10+y*z^11+2*z^12",
                vars, ctx);
        check_omega(1, 1, a, ctx, fq_nmod_mpoly_factor);

        fq_nmod_mpoly_set_str_pretty(a,
                "2*x^11*y+x^11*z+x^10*y*z+x^9*y^2*z+2*x^9*y*z^2+2*x^8*y^4"
                "+2*x^8*y^3*z+2*x^8*y^2*z^2+x^8*y*z^3+2*x^8*z^4+2*x^7*y^5"
                "+2*x^7*y^3*z^2+x^7*y^2*z^3+x^7*y*z^4+2*x^7*z^5+x^6*y^4*z^2"
                "+2*x^6*y^3*z^3+x^6*y^2*z^4+2*x^6*z^6+x^5*y^7+2*x^5*y^6*z"
                "+x^5*y^5*z^2+2*x^5*y^4*z^3+x^5*y^2*z^5+2*x^5*y*z^6+x^4*y^8"
                "+2*x^4*y^7*z+2*x^4*y^6*z^2+x^4*y^5*z^3+2*x^4*y^2*z^6"
                "+x^4*y*z^7+2*x^4*z^8+x^3*y^9+x^3*y^8*z+x^3*y^5*z^4"
                "+2*x^3*y^4*z^5+x^3*y^3*z^6+x^3*y*z^8+2*x^2*y^10+x^2*y^9*z"
                "+2*x^2*y^8*z^2+2*x^2*y^6*z^4+x^2*y^4*z^6+x^2*z^10+2*x*y^11"
                "+x*y^10*z+2*x*y^9*z^2+x*y^8*z^3+x*y^7*z^4+x*y^4*z^7"
                "+x*y^2*z^9+x*y*z^10+2*x*z^11+y^11*z+2*y^10*z^2+2*y^9*z^3"
                "+2*y^7*z^5+2*y^6*z^6+2*y^5*z^7+y^4*z^8+2*y^3*z^9+2*y*z^11",
                vars, ctx);
        check_omega(1, 1, a, ctx, fq_nmod_mpoly_factor);

        fq_nmod_mpoly_clear(a, ctx);
        fq_nmod_mpoly_ctx_clear(ctx);
    }

    for (i = 0; i < tmul * flint_test_multiplier(); i++)
    {
        slong lower;
        fq_nmod_mpoly_ctx_t ctx;
        fq_nmod_mpoly_t a, t;
        slong n, nfacs, len;
        ulong expbound, powbound, pow;

        if (i % 2 == 0)
            fq_nmod_mpoly_ctx_init_rand(ctx, state, 7, 1 + n_randint(state, FLINT_BITS), 4);
        else
            fq_nmod_mpoly_ctx_init_rand(ctx, state, 2, 3, 1);

        fq_nmod_mpoly_init(a, ctx);
        fq_nmod_mpoly_init(t, ctx);

        n = FLINT_MAX(WORD(1), ctx->minfo->nvars);
        nfacs = 2 + (6 + n_randint(state, 6))/n;
        powbound = 1 + n_randint(state, 3);
        powbound = 1 + n_randint(state, powbound);
        expbound = 2 + 50/nfacs/n;

        lower = 0;
        fq_nmod_mpoly_one(a, ctx);
        for (j = 0; j < nfacs; j++)
        {
            len = 1 + n_randint(state, 1 + 20/powbound/nfacs);
            fq_nmod_mpoly_randtest_bound(t, state, len, expbound, ctx);
            if (fq_nmod_mpoly_is_zero(t, ctx))
                fq_nmod_mpoly_one(t, ctx);
            pow = 1 + n_randint(state, powbound);
            if (!fq_nmod_mpoly_is_fq_nmod(t, ctx))
                lower += pow;

            fq_nmod_mpoly_pow_ui(t, t, pow, ctx);
            fq_nmod_mpoly_mul(a, a, t, ctx);
        }

        /* the default and each algorithm alone (the same factors); the
           dense lifting of Wang's and Zassenhaus's in few variables only,
           as on sparse products in nine they take from seconds (Wang) to
           minutes (Zassenhaus, upstream too) */
        check_omega(lower, WORD_MAX, a, ctx,
                    (i % 4 == 1 && ctx->minfo->nvars <= 5) ?
                                  fq_nmod_mpoly_factor_wang :
                    i % 4 == 2 ? fq_nmod_mpoly_factor_zippel :
                    (i % 4 == 3 && ctx->minfo->nvars <= 3) ?
                                  fq_nmod_mpoly_factor_zassenhaus :
                                  fq_nmod_mpoly_factor);

        fq_nmod_mpoly_clear(t, ctx);
        fq_nmod_mpoly_clear(a, ctx);
        fq_nmod_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}

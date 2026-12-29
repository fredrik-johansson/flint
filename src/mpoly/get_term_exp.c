/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpoly.h"

/* Exponents of term i of a polynomial with len terms whose exponents exps
   are packed into bits bits; shared by the mpoly types. */

static void
_check_index(slong i, slong len, const char * fn)
{
    if ((ulong) i >= (ulong) len)
        flint_throw(FLINT_ERROR, "%s: index out of range", fn);
}

void
mpoly_get_term_exp_fmpz(fmpz ** exp, const ulong * exps, slong len,
                        flint_bitcnt_t bits, slong i, const mpoly_ctx_t mctx)
{
    _check_index(i, len, "get_term_exp_fmpz");
    mpoly_get_monomial_pfmpz(exp, exps + mpoly_words_per_exp(bits, mctx) * i, bits, mctx);
}

void
mpoly_get_term_exp_ui(ulong * exp, const ulong * exps, slong len,
                        flint_bitcnt_t bits, slong i, const mpoly_ctx_t mctx)
{
    _check_index(i, len, "get_term_exp_ui");
    mpoly_get_monomial_ui(exp, exps + mpoly_words_per_exp(bits, mctx) * i, bits, mctx);
}

void
mpoly_get_term_exp_si(slong * exp, const ulong * exps, slong len,
                        flint_bitcnt_t bits, slong i, const mpoly_ctx_t mctx)
{
    _check_index(i, len, "get_term_exp_si");
    mpoly_get_monomial_si(exp, exps + mpoly_words_per_exp(bits, mctx) * i, bits, mctx);
}

ulong
mpoly_get_term_var_exp_ui(const ulong * exps, slong len, flint_bitcnt_t bits,
                                    slong i, slong var, const mpoly_ctx_t mctx)
{
    _check_index(i, len, "get_term_var_exp_ui");
    return mpoly_get_monomial_var_exp_ui(exps + mpoly_words_per_exp(bits, mctx) * i, var, bits, mctx);
}

slong
mpoly_get_term_var_exp_si(const ulong * exps, slong len, flint_bitcnt_t bits,
                                    slong i, slong var, const mpoly_ctx_t mctx)
{
    _check_index(i, len, "get_term_var_exp_si");
    return mpoly_get_monomial_var_exp_si(exps + mpoly_words_per_exp(bits, mctx) * i, var, bits, mctx);
}

/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "mpoly.h"
#include "gr_mpoly.h"

/* the first i >= start with ((exps[N i + off] ^ t) & m) == 0, or len; a
   separate function so that the loop stays in registers */
static slong
_next_match(const ulong * exps, slong start, slong len, slong N, slong off,
                                                            ulong m, ulong t)
{
    slong i;
    const ulong * e = exps + off;

    for (i = start; i < len; i++)
        if (((e[N * i] ^ t) & m) == 0)
            break;

    return i;
}

/* the terms of A whose exponents of x_{vars[i]} are exps[i], with these
   exponents set to zero */
int
gr_mpoly_get_coeff_vars_ui(gr_mpoly_t C, const gr_mpoly_t A,
    const slong * vars, const ulong * exps, slong length, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, k, N, nvars = mctx->nvars, sz = cctx->sizeof_elem;
    slong offset, shift, maxoffset, minoffset, Clen;
    flint_bitcnt_t bits = A->bits;
    ulong * uexp, * tmask, * texp;
    int status = GR_SUCCESS;
    TMP_INIT;

    for (i = 0; i < length; i++)
        if ((ulong) vars[i] >= (ulong) nvars)
            return GR_DOMAIN;

    if (C == A)
    {
        gr_mpoly_t T;
        gr_mpoly_init(T, ctx);
        status = gr_mpoly_get_coeff_vars_ui(T, A, vars, exps, length, ctx);
        gr_mpoly_swap(T, C, ctx);
        gr_mpoly_clear(T, ctx);
        return status;
    }

    if (length <= 0)
        return gr_mpoly_set(C, A, ctx);

    TMP_START;

    uexp = TMP_ARRAY_ALLOC(nvars, ulong);
    for (i = 0; i < nvars; i++)
        uexp[i] = 0;
    for (i = 0; i < length; i++)
        uexp[vars[i]] = exps[i];

    if (A->length == 0 || bits < mpoly_exp_bits_required_ui(uexp, mctx))
    {
        TMP_END;
        return gr_mpoly_zero(C, ctx);
    }

    N = mpoly_words_per_exp(bits, mctx);
    tmask = TMP_ARRAY_ALLOC(2 * N, ulong);
    texp = tmask + N;
    mpoly_monomial_zero(tmask, N);
    mpoly_set_monomial_ui(texp, uexp, bits, mctx);

    maxoffset = 0;
    minoffset = N;
    if (bits <= FLINT_BITS)
    {
        ulong mask = (-UWORD(1)) >> (FLINT_BITS - bits);
        for (i = 0; i < length; i++)
        {
            mpoly_gen_offset_shift_sp(&offset, &shift, vars[i], bits, mctx);
            tmask[offset] |= mask << shift;
            maxoffset = FLINT_MAX(maxoffset, offset);
            minoffset = FLINT_MIN(minoffset, offset);
        }
    }
    else
    {
        slong wpf = bits / FLINT_BITS;
        for (i = 0; i < length; i++)
        {
            offset = mpoly_gen_offset_mp(vars[i], bits, mctx);
            minoffset = FLINT_MIN(minoffset, offset);
            maxoffset = FLINT_MAX(maxoffset, offset + wpf - 1);
            for (j = 0; j < wpf; j++)
                tmask[offset + j] = -UWORD(1);
        }
    }

    gr_mpoly_fit_length_reset_bits(C, 4, bits, ctx);
    Clen = 0;

    {
        const ulong * Aexps = A->exps;
        gr_srcptr Acoeffs = A->coeffs;
        slong Alen = A->length, Calloc = FLINT_MIN(C->coeffs_alloc, C->exps_alloc / N);
        ulong * Cexps = C->exps;
        gr_ptr Ccoeffs = C->coeffs;
        ulong m0 = tmask[minoffset], t0 = texp[minoffset];
        int one_word = (minoffset == maxoffset);

        for (i = 0; ; i++)
        {
            const ulong * Aexp;

            i = _next_match(Aexps, i, Alen, N, minoffset, m0, t0);
            if (i >= Alen)
                break;

            Aexp = Aexps + N * i;

            if (!one_word)
            {
                for (k = minoffset + 1; k <= maxoffset; k++)
                    if (((Aexp[k] ^ texp[k]) & tmask[k]) != 0)
                        break;
                if (k <= maxoffset)
                    continue;
            }

            if (Clen >= Calloc)
            {
                _gr_mpoly_set_length(C, Clen, ctx);
                gr_mpoly_fit_length(C, FLINT_MAX(Clen + 1, 2 * Clen), ctx);
                Calloc = FLINT_MIN(C->coeffs_alloc, C->exps_alloc / N);
                Cexps = C->exps;
                Ccoeffs = C->coeffs;
            }

            if (bits <= FLINT_BITS)
                mpoly_monomial_sub(Cexps + N * Clen, Aexp, texp, N);
            else
                mpoly_monomial_sub_mp(Cexps + N * Clen, Aexp, texp, N);
            if (cctx->which_ring == GR_CTX_NMOD)
                ((ulong *) Ccoeffs)[Clen] = ((const ulong *) Acoeffs)[i];
            else if (cctx->which_ring == GR_CTX_FMPZ)
                fmpz_set((fmpz *) Ccoeffs + Clen, (const fmpz *) Acoeffs + i);
            else
                status |= gr_set(GR_ENTRY(Ccoeffs, Clen, sz), GR_ENTRY(Acoeffs, i, sz), cctx);
            Clen++;
        }
    }


    _gr_mpoly_set_length(C, Clen, ctx);

    TMP_END;

    return status;
}

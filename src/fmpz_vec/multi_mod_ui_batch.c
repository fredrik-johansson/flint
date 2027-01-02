/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "thread_support.h"

/* Minimum number of (limbs x primes) to reduce per thread */
#define MULTI_MOD_MIN_WORK_PER_THREAD 20000

/* Reduce the vector (A, len) modulo all primes; the residues modulo prime k
   go to res + k * stride.

   Entries that are not much larger than the product P of the primes are
   reduced using the comb (subproduct tree). Much larger entries are first
   reduced modulo P when there are many primes (this is what makes the
   whole algorithm quasilinear in the bit size: reducing separately modulo
   each prime costs O(bits) per prime), and otherwise reduced separately
   modulo each prime (which is faster for few primes). */
#define MULTI_MOD_REDUCE_PROD_MIN_PRIMES 16

static int
_use_comb(const fmpz_t c, slong num_primes)
{
    return num_primes > 1 && COEFF_IS_MPZ(*c) &&
        ((slong) fmpz_size(c) <= 2 * num_primes || num_primes >= MULTI_MOD_REDUCE_PROD_MIN_PRIMES);
}

static void
_fmpz_vec_multi_mod_ui_strided(nn_ptr res, slong stride, const fmpz * A, slong len,
    const fmpz_comb_struct * comb, const fmpz_t prod,
    const nmod_t * mods, slong num_primes)
{
    slong j, k;
    fmpz_comb_temp_t temp;
    nn_ptr tmp = NULL;
    fmpz_t r;

    fmpz_init(r);

    if (comb != NULL)
    {
        fmpz_comb_temp_init(temp, comb);
        tmp = flint_malloc(sizeof(ulong) * num_primes);
    }

    for (j = 0; j < len; j++)
    {
        fmpz c = A[j];

        if (!COEFF_IS_MPZ(c))
        {
            if (c >= 0)
            {
                for (k = 0; k < num_primes; k++)
                    res[k * stride + j] = ((ulong) c < mods[k].n) ? (ulong) c : nmod_set_ui(c, mods[k]);
            }
            else
            {
                ulong v = -(ulong) c;
                for (k = 0; k < num_primes; k++)
                    res[k * stride + j] = nmod_neg((v < mods[k].n) ? v : nmod_set_ui(v, mods[k]), mods[k]);
            }
        }
        else if (comb == NULL || !_use_comb(A + j, num_primes))
        {
            for (k = 0; k < num_primes; k++)
                res[k * stride + j] = fmpz_get_nmod(A + j, mods[k]);
        }
        else
        {
            if ((slong) fmpz_size(A + j) > 2 * num_primes)
            {
                fmpz_fdiv_r(r, A + j, prod);
                fmpz_multi_mod_ui(tmp, r, comb, temp);
            }
            else
            {
                fmpz_multi_mod_ui(tmp, A + j, comb, temp);
            }

            for (k = 0; k < num_primes; k++)
                res[k * stride + j] = tmp[k];
        }
    }

    if (comb != NULL)
    {
        fmpz_comb_temp_clear(temp);
        flint_free(tmp);
    }

    fmpz_clear(r);
}

typedef struct
{
    nn_ptr res[3];
    slong stride[3];
    const fmpz * vec[3];
    slong len[3];
    slong chunk;
    const fmpz_comb_struct * comb;
    const fmpz * prod;
    nn_srcptr primes;
    const nmod_t * mods;
    slong num_primes;
}
_multi_mod_arg_t;

static void
_multi_mod_worker(slong i, void * varg)
{
    _multi_mod_arg_t * arg = (_multi_mod_arg_t *) varg;
    slong v, start, stop;

    /* the chunks cover the concatenation of the three vectors */
    start = i * arg->chunk;
    stop = start + arg->chunk;

    for (v = 0; v < 3; v++)
    {
        slong a = FLINT_MAX(start, 0);
        slong b = FLINT_MIN(stop, arg->len[v]);

        if (a < b)
            _fmpz_vec_multi_mod_ui_strided(arg->res[v] + a, arg->stride[v],
                arg->vec[v] + a, b - a, arg->comb, arg->prod, arg->mods, arg->num_primes);

        start -= arg->len[v];
        stop -= arg->len[v];
    }
}

/* Reduce up to three vectors modulo a batch of primes (see the docs) */
void
_fmpz_vec_multi_mod_ui_batch(nn_ptr Ares, slong Astride, const fmpz * A, slong lenA,
                 nn_ptr Bres, slong Bstride, const fmpz * B, slong lenB,
                 nn_ptr Cres, slong Cstride, const fmpz * C, slong lenC,
                 nn_srcptr primes, const nmod_t * mods, slong num_primes)
{
    fmpz_comb_t comb;
    fmpz_t prod;
    int use_comb = 0;
    slong j, total_len, limbs, num_chunks, num_threads;
    _multi_mod_arg_t arg;

    total_len = lenA + lenB + lenC;

    /* Estimate the work and decide whether the comb is needed */
    limbs = 0;
    for (j = 0; j < lenA; j++)
    {
        limbs += fmpz_size(A + j);
        use_comb = use_comb || _use_comb(A + j, num_primes);
    }
    for (j = 0; j < lenB; j++)
    {
        limbs += fmpz_size(B + j);
        use_comb = use_comb || _use_comb(B + j, num_primes);
    }
    for (j = 0; j < lenC; j++)
    {
        limbs += fmpz_size(C + j);
        use_comb = use_comb || _use_comb(C + j, num_primes);
    }

    fmpz_init(prod);

    if (use_comb)
    {
        fmpz_comb_init2(comb, primes, num_primes, FMPZ_COMB_MOD);
        _fmpz_ui_vec_prod(prod, primes, num_primes);
    }

    arg.res[0] = Ares; arg.stride[0] = Astride; arg.vec[0] = A; arg.len[0] = lenA;
    arg.res[1] = Bres; arg.stride[1] = Bstride; arg.vec[1] = B; arg.len[1] = lenB;
    arg.res[2] = Cres; arg.stride[2] = Cstride; arg.vec[2] = C; arg.len[2] = lenC;
    arg.comb = use_comb ? comb : NULL;
    arg.prod = prod;
    arg.primes = primes;
    arg.mods = mods;
    arg.num_primes = num_primes;

    num_threads = ((limbs + total_len) * num_primes) / MULTI_MOD_MIN_WORK_PER_THREAD;
    num_threads = FLINT_MAX(num_threads, 1);
    num_threads = FLINT_MIN(num_threads, flint_get_num_available_threads() + 1);
    num_chunks = (num_threads == 1) ? 1 : 4 * num_threads;
    arg.chunk = (total_len + num_chunks - 1) / num_chunks;
    num_chunks = (total_len + arg.chunk - 1) / arg.chunk;

    if (num_threads == 1)
        _multi_mod_worker(0, &arg);
    else
        flint_parallel_do(_multi_mod_worker, &arg, num_chunks, num_threads,
            FLINT_PARALLEL_DYNAMIC);

    if (use_comb)
        fmpz_comb_clear(comb);

    fmpz_clear(prod);
}


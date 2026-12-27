/* template: define PK_W, PK_P3 and PKN(x) before including */

typedef struct
{
    ulong P[PK_W];
    ulong M[PK_W];
}
PKN(pk_t);

FLINT_FORCE_INLINE void
PKN(pk_zero)(PKN(pk_t) * a)
{
    memset(a, 0, sizeof(PKN(pk_t)));
}

FLINT_FORCE_INLINE int
PKN(pk_is_zero)(const PKN(pk_t) * a)
{
    ulong x = 0;
    int w;
    for (w = 0; w < PK_W; w++)
        x |= a->P[w] | (PK_P3 ? a->M[w] : 0);
    return x == 0;
}

FLINT_FORCE_INLINE slong
PKN(pk_deg)(const PKN(pk_t) * a)
{
    int w;
    for (w = PK_W - 1; w >= 0; w--)
    {
        ulong x = a->P[w] | (PK_P3 ? a->M[w] : 0);
        if (x != 0)
            return 64 * w + FLINT_BITS - 1 - flint_clz(x);
    }
    return -1;
}

FLINT_FORCE_INLINE int
PKN(pk_coef)(const PKN(pk_t) * a, slong i)
{
    int w = i >> 6, b = i & 63;
    if ((a->P[w] >> b) & 1)
        return 1;
    if (PK_P3 && ((a->M[w] >> b) & 1))
        return 2;
    return 0;
}

FLINT_FORCE_INLINE void
PKN(pk_set_coef)(PKN(pk_t) * a, slong i, int c)
{
    int w = i >> 6, b = i & 63;
    ulong m = UWORD(1) << b;
    a->P[w] &= ~m;
    a->M[w] &= ~m;
    if (c == 1)
        a->P[w] |= m;
    else if (c == 2)
        a->M[w] |= m;
}

/* r = a x^s (coefficients beyond the top are dropped) */
FLINT_FORCE_INLINE void
PKN(pk_shl)(PKN(pk_t) * r, const PKN(pk_t) * a, slong s)
{
    int q = s >> 6, sh = s & 63, w;
    PKN(pk_t) t;

    for (w = PK_W - 1; w >= 0; w--)
    {
        int src = w - q;
        ulong xp = 0, xm = 0;
        if (src >= 0)
        {
            xp = a->P[src] << sh;
            if (PK_P3)
                xm = a->M[src] << sh;
            if (sh != 0 && src >= 1)
            {
                xp |= a->P[src - 1] >> (64 - sh);
                if (PK_P3)
                    xm |= a->M[src - 1] >> (64 - sh);
            }
        }
        t.P[w] = xp;
        t.M[w] = xm;
    }
    *r = t;
}

/* a <- a + b (neg = 0) or a - b (neg = 1); PK_P3 selects GF(3) */
FLINT_FORCE_INLINE void
PKN(pk_add)(PKN(pk_t) * a, const PKN(pk_t) * b, int neg, int PK_P3_ARG)
{
    int w;
    if (!PK_P3)
    {
        for (w = 0; w < PK_W; w++)
            a->P[w] ^= b->P[w];
        return;
    }
    for (w = 0; w < PK_W; w++)
    {
        ulong ap = a->P[w], am = a->M[w];
        ulong bp = neg ? b->M[w] : b->P[w];
        ulong bm = neg ? b->P[w] : b->M[w];
        ulong t = ap | bm;
        a->P[w] = t ^ ((bp | bm) & ~am);
        a->M[w] = t ^ ((ap | am) & ~bp);
    }
}

FLINT_FORCE_INLINE void
PKN(pk_neg)(PKN(pk_t) * a)
{
    int w;
    for (w = 0; w < PK_W; w++)
    {
        ulong t = a->P[w];
        a->P[w] = a->M[w];
        a->M[w] = t;
    }
}

/* a <- a mod b, b != 0 */
FLINT_FORCE_INLINE void
PKN(pk_rem)(PKN(pk_t) * a, const PKN(pk_t) * b, int PK_P3_ARG)
{
    slong db = PKN(pk_deg)(b), da;
    int cb = PKN(pk_coef)(b, db);
    PKN(pk_t) t;

    while ((da = PKN(pk_deg)(a)) >= db)
    {
        int ca = PKN(pk_coef)(a, da);
        PKN(pk_shl)(&t, b, da - db);
        /* a - (ca / cb) x^s b; over GF(3) ca / cb = ca cb */
        PKN(pk_add)(a, &t, (!PK_P3) || ca == cb, PK_P3);
    }
}

static void
PKN(pk_make_monic)(PKN(pk_t) * a, int PK_P3_ARG)
{
    slong d = PKN(pk_deg)(a);
    if (PK_P3 && d >= 0 && PKN(pk_coef)(a, d) == 2)
        PKN(pk_neg)(a);
}

/* monic gcd */
static void
PKN(pk_gcd)(PKN(pk_t) * g, const PKN(pk_t) * A, const PKN(pk_t) * B, int PK_P3_ARG)
{
    PKN(pk_t) a = *A, b = *B, t;

    while (!PKN(pk_is_zero)(&b))
    {
        PKN(pk_rem)(&a, &b, PK_P3);
        t = a; a = b; b = t;
    }
    PKN(pk_make_monic)(&a, PK_P3);
    *g = a;
}

/* q <- a / b exactly, b monic */
static void
PKN(pk_divexact)(PKN(pk_t) * q, const PKN(pk_t) * A, const PKN(pk_t) * b, int PK_P3_ARG)
{
    PKN(pk_t) a = *A, t;
    slong db = PKN(pk_deg)(b), da;

    PKN(pk_zero)(q);
    while ((da = PKN(pk_deg)(&a)) >= db)
    {
        int ca = PKN(pk_coef)(&a, da);
        PKN(pk_set_coef)(q, da - db, ca);
        PKN(pk_shl)(&t, b, da - db);
        PKN(pk_add)(&a, &t, (!PK_P3) || ca == 1, PK_P3);
    }
}

/* a <- x a mod f (f monic of degree n, deg a < n) */
FLINT_FORCE_INLINE void
PKN(pk_mulx_mod)(PKN(pk_t) * a, const PKN(pk_t) * f, slong n, int PK_P3_ARG)
{
    int c;
    PKN(pk_shl)(a, a, 1);
    c = PKN(pk_coef)(a, n);
    if (c != 0)
        PKN(pk_add)(a, f, (!PK_P3) || c == 1, PK_P3);
}

/* rows R_i = x^(p i) mod f, i < n */
static void
PKN(pk_frob_rows)(PKN(pk_t) * R, const PKN(pk_t) * f, slong n, int PK_P3_ARG)
{
    slong i;
    int k, p = PK_P3 ? 3 : 2;

    PKN(pk_zero)(R + 0);
    PKN(pk_set_coef)(R + 0, 0, 1);
    for (i = 1; i < n; i++)
    {
        R[i] = R[i - 1];
        for (k = 0; k < p; k++)
            PKN(pk_mulx_mod)(R + i, f, n, PK_P3);
    }
}

/* r <- h^p mod f */
static void
PKN(pk_frob)(PKN(pk_t) * r, const PKN(pk_t) * h, const PKN(pk_t) * R, int PK_P3_ARG)
{
    PKN(pk_t) s;
    int w;

    PKN(pk_zero)(&s);
    for (w = 0; w < PK_W; w++)
    {
        ulong x = h->P[w];
        while (x != 0)
        {
            int b = flint_ctz(x);
            PKN(pk_add)(&s, R + 64 * w + b, 0, PK_P3);
            x &= x - 1;
        }
        x = PK_P3 ? h->M[w] : 0;
        while (x != 0)
        {
            int b = flint_ctz(x);
            PKN(pk_add)(&s, R + 64 * w + b, 1, PK_P3);
            x &= x - 1;
        }
    }
    *r = s;
}

static void
PKN(pk_set_nmod_poly)(PKN(pk_t) * a, const nmod_poly_t f)
{
    slong i;
    PKN(pk_zero)(a);
    for (i = 0; i < f->length; i++)
        PKN(pk_set_coef)(a, i, (int) f->coeffs[i]);
}

static void
PKN(pk_get_nmod_poly)(nmod_poly_t r, const PKN(pk_t) * a)
{
    slong i, d = PKN(pk_deg)(a);
    nmod_poly_fit_length(r, d + 1);
    for (i = 0; i <= d; i++)
        r->coeffs[i] = PKN(pk_coef)(a, i);
    _nmod_poly_set_length(r, d + 1);
}



/* r <- a b mod g (deg a, deg b < dg = deg g, g monic), by Horner in b */
static void
PKN(pk_mulmod)(PKN(pk_t) * r, const PKN(pk_t) * a, const PKN(pk_t) * b,
               const PKN(pk_t) * g, slong dg, int PK_P3_ARG)
{
    PKN(pk_t) acc;
    slong i, db = PKN(pk_deg)(b);

    PKN(pk_zero)(&acc);
    for (i = db; i >= 0; i--)
    {
        int c;
        PKN(pk_mulx_mod)(&acc, g, dg, PK_P3);
        c = PKN(pk_coef)(b, i);
        if (c != 0)
            PKN(pk_add)(&acc, a, c == 2, PK_P3);
    }
    *r = acc;
}

#if PK_P3 == 0
/* GF(2): r <- a b mod g by carry-less word products, folding the top half
   with the rows Rg[j] = x^(dg + j) mod g */
static void
PKN(pk_mulmod_clmul)(PKN(pk_t) * r, const PKN(pk_t) * a, const PKN(pk_t) * b,
                     const PKN(pk_t) * Rg, slong dg)
{
    ulong prod[2 * PK_W];
    int i, j;
    PKN(pk_t) s;

    memset(prod, 0, sizeof(prod));
    for (i = 0; i < PK_W; i++)
    {
        if (a->P[i] == 0)
            continue;
        for (j = 0; j < PK_W; j++)
        {
            ulong lo, hi;
            _pk_clmul(&lo, &hi, a->P[i], b->P[j]);
            prod[i + j] ^= lo;
            prod[i + j + 1] ^= hi;
        }
    }

    PKN(pk_zero)(&s);
    for (i = 0; i < PK_W; i++)
        s.P[i] = prod[i];
    /* clear bits >= dg in s, fold them */
    {
        int w0 = dg >> 6, b0 = dg & 63;
        if (w0 < PK_W)
        {
            s.P[w0] &= (UWORD(1) << b0) - 1;
            for (i = w0 + 1; i < PK_W; i++)
                s.P[i] = 0;
        }
        for (i = w0; i < 2 * PK_W; i++)
        {
            ulong x = prod[i];
            if (i == w0)
                x &= ~((UWORD(1) << b0) - 1);
            while (x != 0)
            {
                slong pos = 64 * i + flint_ctz(x);
                int w;
                for (w = 0; w < PK_W; w++)
                    s.P[w] ^= Rg[pos - dg].P[w];
                x &= x - 1;
            }
        }
    }
    *r = s;
}

/* Rg[j] = x^(dg + j) mod g for j < dg - 1 */
static void
PKN(pk_red_rows)(PKN(pk_t) * Rg, const PKN(pk_t) * g, slong dg)
{
    slong j;
    PKN(pk_t) t;
    t = *g;
    PKN(pk_set_coef)(&t, dg, 0);    /* x^dg = -(g - x^dg) = g - x^dg in GF(2) */
    for (j = 0; j < dg - 1; j++)
    {
        Rg[j] = t;
        PKN(pk_mulx_mod)(&t, g, dg, 0);
    }
}
#endif

static void
PKN(_pk_ddf)(nmod_poly_factor_t res, slong * const * degs, const nmod_poly_t f, int PK_P3_ARG)
{
    const slong n = f->length - 1;
    PKN(pk_t) F, g, h, u, d, X, t;
    PKN(pk_t) * R, * Rg = NULL;
    slong k, num = 0, dg;
    const slong pk_ddf_block = 16;
    nmod_poly_t r;

    res->num = 0;
    if (n < 1)
        return;

    R = flint_malloc(sizeof(PKN(pk_t)) * 2 * n);
    nmod_poly_init_mod(r, f->mod);

    PKN(pk_set_nmod_poly)(&F, f);
    PKN(pk_frob_rows)(R, &F, n, PK_P3);
    g = F;
    dg = n;
#if PK_P3 == 0
    Rg = R + n;
    PKN(pk_red_rows)(Rg, &g, dg);
#endif

    PKN(pk_zero)(&X);
    PKN(pk_set_coef)(&X, 1, 1);
    h = X;
    if (n == 1)
        PKN(pk_rem)(&h, &F, PK_P3);

    /* gcds are taken for blocks of degrees: the product of the h_k - x
       over a block, then individually only for blocks with factors */
    k = 1;
    while (2 * k <= dg)
    {
        PKN(pk_t) hs[16], acc;
        slong j, nb = FLINT_MIN(PK_P3 ? 1 : pk_ddf_block, dg / 2 - k + 1);

        PKN(pk_zero)(&acc);
        PKN(pk_set_coef)(&acc, 0, 1);
        for (j = 0; j < nb; j++)
        {
            PKN(pk_frob)(&h, &h, R, PK_P3);
            hs[j] = h;
            u = h;
            PKN(pk_add)(&u, &X, 1, PK_P3);
            PKN(pk_rem)(&u, &g, PK_P3);
            if (nb == 1)
                acc = u;
#if PK_P3 == 0
            else
                PKN(pk_mulmod_clmul)(&acc, &acc, &u, Rg, dg);
#else
            else
                PKN(pk_mulmod)(&acc, &acc, &u, &g, dg, PK_P3);
#endif
        }

        PKN(pk_gcd)(&d, &acc, &g, PK_P3);
        if (PKN(pk_deg)(&d) > 0)
        {
            for (j = 0; j < nb && 2 * (k + j) <= dg; j++)
            {
                u = hs[j];
                PKN(pk_add)(&u, &X, 1, PK_P3);
                PKN(pk_rem)(&u, &g, PK_P3);
                PKN(pk_gcd)(&d, &u, &g, PK_P3);
                if (PKN(pk_deg)(&d) > 0)
                {
                    PKN(pk_get_nmod_poly)(r, &d);
                    nmod_poly_factor_insert(res, r, 1);
                    (*degs)[num++] = k + j;
                    PKN(pk_divexact)(&t, &g, &d, PK_P3);
                    g = t;
                    dg = PKN(pk_deg)(&g);
#if PK_P3 == 0
                    if (dg > 1)
                        PKN(pk_red_rows)(Rg, &g, dg);
#endif
                }
            }
        }
        k += nb;
    }

    if (dg > 0)
    {
        PKN(pk_get_nmod_poly)(r, &g);
        nmod_poly_factor_insert(res, r, 1);
        (*degs)[num++] = dg;
    }

    nmod_poly_clear(r);
    flint_free(R);
}


static int
PKN(_pk_sqfree)(const nmod_poly_t f, int PK_P3_ARG)
{
    PKN(pk_t) F, D, g;
    slong i, n = f->length - 1;

    if (n < 2)
        return 1;

    PKN(pk_set_nmod_poly)(&F, f);
    PKN(pk_zero)(&D);
    for (i = 1; i <= n; i++)
    {
        int c = PKN(pk_coef)(&F, i), m = i % (PK_P3 ? 3 : 2);
        if (c != 0 && m != 0)
            PKN(pk_set_coef)(&D, i - 1, (m == 1) ? c : 3 - c);
    }
    if (PKN(pk_is_zero)(&D))
        return 0;
    PKN(pk_gcd)(&g, &F, &D, PK_P3);
    return PKN(pk_deg)(&g) == 0;
}

static void
PKN(_pk_edf_rec)(nmod_poly_factor_t res, const PKN(pk_t) * G0, slong d, flint_rand_t state,
            int PK_P3_ARG, nmod_poly_t tmp)
{
    const slong m = PKN(pk_deg)(G0);
    const int p = PK_P3 ? 3 : 2;
    PKN(pk_t) * R, groups[3], T, cur, G, u, h, q;
    slong i, ngroups = 0;

    if (m <= d)
    {
        if (m > 0)
        {
            PKN(pk_get_nmod_poly)(tmp, G0);
            nmod_poly_factor_insert(res, tmp, 1);
        }
        return;
    }

    R = flint_malloc(sizeof(PKN(pk_t)) * m);
    PKN(pk_frob_rows)(R, G0, m, PK_P3);

    while (ngroups < 2)
    {
        int c;

        ngroups = 0;
        PKN(pk_zero)(&cur);
        for (i = 0; i < m; i++)
            PKN(pk_set_coef)(&cur, i, n_randint(state, p));
        T = cur;
        for (i = 1; i < d; i++)
        {
            PKN(pk_frob)(&cur, &cur, R, PK_P3);
            PKN(pk_add)(&T, &cur, 0, PK_P3);
        }

        G = *G0;
        for (c = 0; c < p && PKN(pk_deg)(&G) > 0; c++)
        {
            u = T;
            if (c != 0)
            {
                PKN(pk_t) C;
                PKN(pk_zero)(&C);
                PKN(pk_set_coef)(&C, 0, c);
                PKN(pk_add)(&u, &C, 1, PK_P3);
            }
            PKN(pk_rem)(&u, &G, PK_P3);
            PKN(pk_gcd)(&h, &u, &G, PK_P3);
            if (PKN(pk_deg)(&h) == PKN(pk_deg)(&G) && ngroups == 0)
                break;
            if (PKN(pk_deg)(&h) > 0)
            {
                groups[ngroups++] = h;
                if (PKN(pk_deg)(&h) == PKN(pk_deg)(&G))
                    break;
                PKN(pk_divexact)(&q, &G, &h, PK_P3);
                G = q;
            }
        }
        if (ngroups == 1)
            ngroups = 0;
    }

    flint_free(R);
    for (i = 0; i < ngroups; i++)
        PKN(_pk_edf_rec)(res, groups + i, d, state, PK_P3, tmp);
}


/* number of irreducible factors of f (squarefree, monic): n - rank(Q - I),
   Q the Berlekamp matrix with rows x^(p i) mod f */
static slong
PKN(_pk_count)(const nmod_poly_t f, int PK_P3_ARG)
{
    const slong n = f->length - 1;
    PKN(pk_t) F, * R;
    slong i, j, rank = 0, col;

    if (n <= 1)
        return n;

    R = flint_malloc(sizeof(PKN(pk_t)) * n);
    PKN(pk_set_nmod_poly)(&F, f);
    PKN(pk_frob_rows)(R, &F, n, PK_P3);

    /* row i <- row i - x^i */
    for (i = 0; i < n; i++)
    {
        PKN(pk_t) E;
        PKN(pk_zero)(&E);
        PKN(pk_set_coef)(&E, i, 1);
        PKN(pk_add)(R + i, &E, 1, PK_P3);
    }

    /* row echelon form, eliminating column col below the pivot */
    for (col = 0; col < n && rank < n; col++)
    {
        int w = col >> 6, b = col & 63;
        ulong m = UWORD(1) << b;
        slong piv = -1;

        for (i = rank; i < n; i++)
            if (((R[i].P[w] | (PK_P3 ? R[i].M[w] : 0)) & m) != 0)
            {
                piv = i;
                break;
            }
        if (piv < 0)
            continue;

        if (piv != rank)
        {
            PKN(pk_t) t = R[piv];
            R[piv] = R[rank];
            R[rank] = t;
        }

        {
            int cp = PKN(pk_coef)(R + rank, col);
            for (j = rank + 1; j < n; j++)
            {
                int cj;
                if (((R[j].P[w] | (PK_P3 ? R[j].M[w] : 0)) & m) == 0)
                    continue;
                cj = PKN(pk_coef)(R + j, col);
                /* row j - (cj / cp) row rank */
                PKN(pk_add)(R + j, R + rank, (!PK_P3) || cj == cp, PK_P3);
            }
        }
        rank++;
    }

    flint_free(R);
    return n - rank;
}

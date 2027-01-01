/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The saddle-point series: the drivers along a contour, values and jets. */

#include "acb_hypgeom/sd_series_impl.h"

int
_acb_hypgeom_sd_series_line(acb_t res, const acb_t alpha, const acb_t nu, sd_end a, sd_end b, slong prec)
{
    arb_t t;
    mag_t imerr;
    int m, imag, ok;

    arb_init(t);
    mag_init(imerr);
    ok = _acb_hypgeom_sd_series_line_real_impl(t, imerr, &m, &imag, alpha, nu, a, b, prec);
    if (ok)
    {
        acb_set_arb(res, t);
        /* (the half case: the rest of the contour, which is not real) */
        arb_add_error_mag(acb_imagref(res), imerr);
        if (imag)
            acb_mul_onei(res, res);
        if (m % 4 != 0)
        {
            acb_t u;
            acb_init(u);
            /* e^(-i pi nu m / 2) (nu m to the precision of nu: the
               reduction of the argument is exact) */
            acb_mul_si(u, nu, -m, FLINT_MAX(prec + 10, acb_bits(nu) + 20));
            acb_mul_2exp_si(u, u, -1);
            acb_exp_pi_i(u, u, prec + 10);
            acb_mul(res, res, u, prec + 10);
            acb_clear(u);
        }
        else if (m != 0)
        {
            acb_t u;
            acb_init(u);
            acb_mul_si(u, nu, -m / 2, FLINT_MAX(prec + 10, acb_bits(nu) + 20));
            acb_exp_pi_i(u, u, prec + 10);
            acb_mul(res, res, u, prec + 10);
            acb_clear(u);
        }
    }
    arb_clear(t);
    mag_clear(imerr);
    return ok;
}

static int
sd_series_impl(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, int sym, const acb_t nu, slong prec, double maxratio, int allow_rat);

/* (at high precision, for exact rational data near a turning point:
   two consecutive pieces joined at a saddle, from a valley through the
   higher saddle to the lower one and from there to another valley, as
   for Y of real order nu > z, are merged into one piece standing for the
   pair (pair = 2 or 3: only for that), for the series at the turning point
   between the saddles, see sds_prepare_turning, or (pair = 1) for the
   cubic kernel at the higher saddle; C2 is a shallow copy of C with that
   piece, whose vertices are in *buf; returns the index of that piece, or
   -1.  With turning = 0, also where the series at the turning point does
   not apply (for the cubic kernel only). */
static int
sds_merge_turning(sd_contour * C2, cd ** buf, const sd_contour * C, const sd_problem * P, slong prec,
    int turning)
{
    int i, j, nj;

    if (C->npieces < 2 || (turning && !_acb_hypgeom_sd_turning_ok(P, prec)))
        return -1;

    for (i = 0; i + 1 < C->npieces; i++)
    {
        const sd_piece * a = C->piece + i, * b = C->piece + i + 1, * jp = NULL;
        sd_piece * m;
        cd ja, jb, off = cd_make(0.0, 0.0);
        double kd;
        int ma, rel = a->fr->rel;

        /* (with frames: the short piece which joins the frames of the
           two saddles, between them) */
        nj = 0;
        if (C->big && i + 2 < C->npieces && b->npts == 2 && b->mid < 0 && !b->pair)
        {
            jp = b;
            b = C->piece + i + 2;
            nj = 1;
        }

        if (a->mid >= 0 || b->mid >= 0 || a->pair || b->pair || b->fr->rel != rel
            || (!rel && a->fr != b->fr) || (!rel && (a->cx != NULL || b->cx != NULL))
            || a->sign != b->sign || a->geom != b->geom
            || (jp != NULL && (jp->sign != a->sign || jp->geom != a->geom))
            || a->npts < 3 || b->npts < 2)
            continue;

        /* the junction (in absolute coordinates, approximately) */
        ja = a->pts[a->npts - 1];
        jb = b->pts[0];
        if (rel)
        {
            ja = cd_add(ja, a->fr->w0);
            jb = cd_add(jb, b->fr->w0);
            off = cd_sub(b->fr->w0, a->fr->w0);
        }
        if (!rel && (ja.re != jb.re || ja.im != jb.im))
            continue;
        if (rel)
        {
            double tol = 1e-9 * (cd_abs(ja) + cd_abs(cd_sub(ja, a->fr->w0)));

            if (!(cd_abs(cd_sub(ja, jb)) <= tol))
                continue;
            if (jp != NULL)
            {
                cd j0 = jp->fr->rel ? cd_add(jp->pts[0], jp->fr->w0) : jp->pts[0];
                cd j1 = jp->fr->rel ? cd_add(jp->pts[1], jp->fr->w0) : jp->pts[1];

                if (!(cd_abs(cd_sub(ja, j0)) <= tol && cd_abs(cd_sub(jb, j1)) <= tol))
                    continue;
            }
        }

        /* (the junction at a saddle close to a turning point, and an
           interior saddle in the first piece) */
        kd = floor(ja.im / SD_PI + 0.5);
        if (!(cd_abs(cd_sub(ja, cd_make(0.0, SD_PI * kd))) < 0.25))
            continue;
        ma = _acb_hypgeom_sd_series_mid(P, a);
        if (ma < 1)
            continue;

        *C2 = *C;
        *buf = flint_malloc(sizeof(cd) * (a->npts + b->npts - 1));
        for (j = 0; j < a->npts; j++)
            (*buf)[j] = a->pts[j];
        for (j = 1; j < b->npts; j++)
            (*buf)[a->npts - 1 + j] = cd_add(b->pts[j], off);

        /* (in the frame of the first piece, with its reference value;
           without frames, the higher one) */
        m = C2->piece + i;
        m->pts = *buf;
        m->npts = a->npts + b->npts - 1;
        if (!rel && b->top > a->top)
        {
            m->c = b->c;
            m->top = b->top;
        }
        m->logtail[1] = b->logtail[1];
        m->end[1] = b->end[1];
        m->mid = -1;
        m->pair = 2;
        for (j = i + 1; j + 1 + nj < C->npieces; j++)
            C2->piece[j] = C->piece[j + 1 + nj];
        C2->npieces = C->npieces - 1 - nj;
        return i;
    }
    return -1;
}

/* The expansions at Gaussian rational points can lose everything where
   the point is not close enough to the saddle for the bounds (J_nu(z)
   with nu ~ 2^500 (1 + 3/8 + 5i/8) + 1/4, z ~ 2^256 at 8192 bits: 63
   bits, and then the quadrature, 17 s instead of 23 ms, from the
   precision of the steps of the sum, sd_rational.c, now fixed): such a
   result is computed again at the saddles, as a safeguard. */
int
_acb_hypgeom_sd_series(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, double maxratio)
{
    int sym = P->sym;
    sd_contour C2;
    cd * buf = NULL;
    int ok, mi = -1, pass;

    /* (two pieces joined at a saddle near a turning point: first merged,
       by the series at the turning point only; then as they are; then
       merged with the cubic kernel at the saddle, which covers wider
       pairs than the planner joins, at a higher cost) */
    if (sym)
    {
        mi = sds_merge_turning(&C2, &buf, C, P, prec, 1);
        if (mi >= 0)
        {
            if (sd_series_impl(res, &C2, P, alpha, sym, nu, prec, maxratio, 1)
                && acb_rel_accuracy_bits(res) >= prec - 30)
            {
                flint_free(buf);
                return 1;
            }
        }
    }

    ok = sd_series_impl(res, C, P, alpha, sym, nu, prec, maxratio, 1);

    /* (a modest shortfall, from the rounding errors of long sums: once
       more with the missing bits, rather than the quadrature of the
       caller; J_nu(0.977 nu), nu ~ 5.8 10^6, at 50000 bits: K = 63000
       terms gave 49853 bits, and the quadrature took minutes) */
    if (ok && prec >= 4096)
    {
        slong acc = acb_rel_accuracy_bits(res);

        if (acc < prec - 30 && acc >= prec - prec / 8)
        {
            acb_t t;
            acb_init(t);
            if (sd_series_impl(t, C, P, alpha, sym, nu, prec + (prec - acc) + 32, maxratio, 1)
                && acb_rel_accuracy_bits(t) > acc)
                acb_set_round(res, t, prec);
            acb_clear(t);
        }
    }

    /* (not when the tests force the rational points) */
    if (ok && sym && _acb_hypgeom_sd_series_get_rational_mode() == 0 && acb_is_exact(alpha) && acb_is_exact(nu)
        && acb_rel_accuracy_bits(res) < prec - 30
        && (_acb_hypgeom_sd_series_rational_choice(alpha, nu, prec, 1) | _acb_hypgeom_sd_series_rational_choice(alpha, nu, prec, 0)))
    {
        acb_t t;
        acb_init(t);
        if (sd_series_impl(t, C, P, alpha, sym, nu, prec, maxratio, 0)
            && acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(res))
            acb_swap(res, t);
        acb_clear(t);
    }

    /* (then merged again: at the turning point without comparing with
       the Gaussian series, then with the cubic kernel at the saddle; the
       latter also where the series at the turning point does not apply,
       complex data or orders of many bits) */
    pass = 3;
    if (mi < 0 && sym && (!ok || acb_rel_accuracy_bits(res) < prec - 30))
    {
        mi = sds_merge_turning(&C2, &buf, C, P, prec, 0);
        pass = 1;
    }
    for ( ; pass >= 1 && mi >= 0 && (!ok || acb_rel_accuracy_bits(res) < prec - 30); pass -= 2)
    {
        acb_t t;
        acb_init(t);
        C2.piece[mi].pair = pass;
        if (sd_series_impl(t, &C2, P, alpha, sym, nu, prec, maxratio, 1)
            && (!ok || acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(res)))
        {
            acb_swap(res, t);
            ok = 1;
        }
        acb_clear(t);
    }
    flint_free(buf);

    return ok;
}

static int
sd_series_impl(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, int sym, const acb_t nu, slong prec, double maxratio, int allow_rat)
{
    sds_plan pl[SD_MAXPIECES];
    acb_t sum, gsum, t;
    double cost = 0.0, qcost = 0.0, mag = 0.0, qbits;
    slong wp;
    int i, pass, ok = 1, nsel = 0, rat;
    char sel[SD_MAXPIECES];

    /* (the symmetric kernel without a starting point; the kernel
       alpha e^w - nu w with exact parameters and without frames, also
       from a starting point) */
    if (C->npieces == 0 || (sym && P->has_start)
        || (!sym && (!acb_is_exact(alpha) || !acb_is_exact(nu))))
        return 0;

    for (i = 0; i < C->npieces; i++)
    {
        pl[i].cub = NULL;
        pl[i].start = 0;
        pl[i].quad = 0;
        pl[i].jadl = 0.0;
    }

    /* for alpha and nu of few bits at high precision, the expansions at
       Gaussian rational points near the saddles (sd_rational.c); (inexact
       alpha and nu: at the midpoints, with the propagated error from the
       balls, see _acb_hypgeom_sd_series_piece) */
    rat = (!allow_rat || !sym || !acb_is_exact(alpha) || !acb_is_exact(nu)) ? 0
        : (_acb_hypgeom_sd_series_rational_choice(alpha, nu, prec, 1) | (_acb_hypgeom_sd_series_rational_choice(alpha, nu, prec, 0) << 2));

    /* the cancellation in c = phi(w_s) = alpha (z - 1/z) - nu w_s:
       the working precision allows for the size of the terms */
    for (i = 0; i < C->npieces; i++)
    {
        const sd_piece * pc = C->piece + i;
        int mid = _acb_hypgeom_sd_series_mid(P, pc);
        cd wm;
        if (i == 0 && P->has_start)
            wm = P->start;
        else if (mid < 0)
            continue;
        else
            wm = pc->pts[mid];
        mag = fmax(mag, P->aal * exp(fabs(wm.re)) * 2.0
            + P->anu * cd_abs(wm) + cd_abs(pc->c) + 2.0);
    }
    if (!(mag < 1e300))
    {
        ok = 0;
        goto cleanup;
    }
    wp = prec + 16 + (slong) log2(mag);
    qbits = prec + 17.0 + log2(mag);
    if (C->big)
    {
        wp = prec + 16 + (P->bprec - SD_BOUND_PREC + 50);
        qbits = prec + 30.0;
        mag = 8192.0;
    }

    for (pass = 0; pass < 2; pass++)
    {
        cost = qcost = 0.0;

        for (i = 0; i < C->npieces; i++)
        {
            if (i == 0 && P->has_start)
            {
                /* (the piece from the start, or else its quadrature) */
                if (pass == 0 && !_acb_hypgeom_sd_series_prepare_start(pl + i, P, C->piece + i, C->logL[0], prec, wp,
                        maxratio * C->npieces * _acb_hypgeom_sd_quad_cost(qbits)))
                {
                    pl[i].K = 0;
                    pl[i].cost = _acb_hypgeom_sd_quad_cost(qbits);
                }
                cost += pl[i].cost;
                qcost += _acb_hypgeom_sd_quad_cost(qbits);
                continue;
            }

            if ((pass == 0 || pl[i].K < 0)
                && !_acb_hypgeom_sd_series_prepare(pl + i, P, C->piece + i, C->logL[0], prec, wp, pass,
                    maxratio * C->npieces * _acb_hypgeom_sd_quad_cost(qbits), rat,
                    acb_is_exact(alpha) && acb_is_exact(nu)))
            {
                ok = 0;
                goto cleanup;
            }
            cost += pl[i].cost;
            qcost += pl[i].quad ? pl[i].cost
                : (pl[i].K <= 0) ? 15.0 : _acb_hypgeom_sd_quad_cost(pl[i].prec + 12.0 + log2(mag));
        }

        if (cost > maxratio * qcost)
        {
            ok = 0;
            goto cleanup;
        }
    }

    acb_init(sum); acb_init(gsum); acb_init(t);

    for (i = 0; i < C->npieces && ok; i++)
    {
        const sd_piece * pc = C->piece + i;

        sel[i] = (pl[i].K == 0);
        nsel += sel[i];
        if (sel[i])
            continue;

        if (pl[i].start)
            ok = _acb_hypgeom_sd_series_piece_start(t, pl + i, P, pc, alpha, nu, pl[i].prec,
                wp - (prec - pl[i].prec) + 2 * FLINT_BIT_COUNT(pl[i].K));
        else
            ok = _acb_hypgeom_sd_series_piece(t, pl + i, P, pc, alpha, nu, pl[i].prec,
                wp - (prec - pl[i].prec) + 2 * FLINT_BIT_COUNT(pl[i].K));
        if (pc->sign < 0)
            acb_neg(t, t);
        acb_add(pc->geom ? gsum : sum, pc->geom ? gsum : sum, t, wp);
    }

    /* the pieces with the factor 1 / (1 - q), q = exp(-2 pi i sigma nu) */
    if (ok && !acb_is_zero(gsum))
    {
        acb_const_pi(t, wp);
        acb_mul(t, t, nu, wp);
        acb_mul_onei(t, t);
        acb_mul_si(t, t, (P->lin_dir.im > 0.0) ? -2 : 2, wp);
        acb_exp(t, t, wp);
        {
            mag_t qm;
            mag_init(qm);
            acb_get_mag(qm, t);
            ok = mag_cmp_2exp_si(qm, 0) < 0;
            mag_clear(qm);
        }
        acb_sub_ui(t, t, 1, wp);
        acb_neg(t, t);
        acb_div(gsum, gsum, t, wp);
        acb_add(sum, sum, gsum, wp);
    }

    if (ok && nsel > 0)
    {
        ok = _acb_hypgeom_sd_integrate_pieces(t, C, P, alpha, nu, prec, sel);
        acb_add(sum, sum, t, wp);
    }

    if (ok)
    {
        acb_set(res, sum);
        ok = acb_is_finite(res);
    }

    acb_clear(sum); acb_clear(gsum); acb_clear(t);

cleanup:
    for (i = 0; i < C->npieces; i++)
    {
        if (pl[i].cub != NULL)
        {
            _acb_hypgeom_sd_cubic_clear(pl[i].cub);
            flint_free(pl[i].cub);
        }
    }
    return ok;
}

/* Jets in nu ****************************************************************/

/*
    With nu = nu_0 + e and the expansion at the saddle w_s of nu_0, the
    phase is phi(w_s + u; nu) - phi(w_s; nu_0) = A (cosh u - 1)
    + nu_0 (sinh u - u) - e (w_s + u): the series of a piece is that of
    the linear term delta = -e (as at a rational point near the saddle),
    with the factor e^(-e w_s).  In s = tanh(u/2), u = 2 atanh(s) adds
    -2e / (1 - s^2) to rho'/rho, so

        (k+1) rho_(k+1) = [the recurrence of sds_sum] - 2e (rho_k - rho_(k-2))

    over C[e] / e^m (O(m) per step).  The truncation error E(e) of the
    normalized series is analytic in e and bounded on |e| <= r_e by
    _acb_hypgeom_sd_series_bound_trunc with |delta| <= r_e, and the rest of the contour by
    _acb_hypgeom_sd_series_bound_rest with nu widened to the disk; by Cauchy, a bound D on
    the disk bounds the error of coefficient k by D / r_e^k.
*/

/* S = sum_(j<K/2) rho_(2j) (2j-1)!! x^j, x = -1/(4A), as series in e
   (length m), in ball arithmetic */
static void
sds_sum_jet(acb_ptr S, const acb_t A, const acb_t nu, slong m, slong K, slong wp)
{
    acb_ptr R, u, t;
    acb_t a4, n4, x;
    slong k, J = K / 2, j;

#define RHO(kk) (R + ((kk) + 5) * m)

    R = _acb_vec_init((K + 6) * m);
    u = _acb_vec_init(m);
    t = _acb_vec_init(m);
    acb_init(a4); acb_init(n4); acb_init(x);

    acb_mul_2exp_si(a4, A, 2);
    acb_mul_2exp_si(n4, nu, 2);
    acb_one(RHO(0));

    for (k = 0; k + 1 < K - 1; k++)
    {
        acb_ptr r = RHO(k + 1);

        /* 4A (2 rho_(k-3) - rho_(k-5)) + 4 nu rho_(k-2) + 2k rho_(k-1)
           + (1 - k) rho_(k-3) */
        _acb_vec_scalar_mul_2exp_si(u, RHO(k - 3), m, 1);
        _acb_vec_sub(u, u, RHO(k - 5), m, wp);
        _acb_vec_scalar_mul(r, u, m, a4, wp);
        _acb_vec_scalar_addmul(r, RHO(k - 2), m, n4, wp);
        _acb_vec_scalar_mul_ui(t, RHO(k - 1), m, 2 * k, wp);
        _acb_vec_add(r, r, t, m, wp);
        if (k != 1)
        {
            _acb_vec_scalar_mul_ui(t, RHO(k - 3), m, FLINT_ABS(1 - k), wp);
            if (k > 1)
                _acb_vec_sub(r, r, t, m, wp);
            else
                _acb_vec_add(r, r, t, m, wp);
        }

        /* - 2e (rho_k - rho_(k-2)) */
        for (j = 1; j < m; j++)
        {
            acb_sub(x, RHO(k) + j - 1, RHO(k - 2) + j - 1, wp);
            acb_mul_2exp_si(x, x, 1);
            acb_sub(r + j, r + j, x, wp);
        }

        _acb_vec_scalar_div_ui(r, r, m, k + 1, wp);
    }

    /* Horner: S_k = S_(k+1) x (2k+1) + rho_(2k) */
    acb_mul_2exp_si(x, A, 2);
    acb_inv(x, x, wp);
    acb_neg(x, x);
    _acb_vec_set(S, RHO(2 * (J - 1)), m);
    for (k = J - 2; k >= 0; k--)
    {
        _acb_vec_scalar_mul(S, S, m, x, wp);
        _acb_vec_scalar_mul_ui(S, S, m, 2 * k + 1, wp);
        _acb_vec_add(S, S, RHO(2 * k), m, wp);
    }

#undef RHO

    _acb_vec_clear(R, (K + 6) * m);
    _acb_vec_clear(u, m);
    _acb_vec_clear(t, m);
    acb_clear(a4); acb_clear(n4); acb_clear(x);
}

/* the jet of a cubic piece (sd_cubic.c, _acb_hypgeom_sd_cubic_sum_jet), as in
   _acb_hypgeom_sd_series_piece: 2 e^c e^(-e w) S at the saddle w, or at the turning point
   w_0 = pi i k (A = 0, c = phi(w_0) = -pi i k nu, dl = (-1)^k 2 alpha - nu),
   plus the rest of the contour for nu in the disk; the errors D / re^k
   with D = 2 |e^c| (err e^(re |w|) + rest) */
static int
sds_piece_jet_cubic(acb_ptr res, slong m, const mag_t re, const sds_plan * pl, const sd_problem * P,
    const sd_piece * pc, const acb_t alpha, const acb_t nu, slong wp)
{
    acb_t w, A, c, t, W, dlt, nub;
    acb_ptr S, E;
    mag_t err, e1, D, rk;
    cd phi, d1, d2, ws, wsr;
    int ok = 0, side, mid = _acb_hypgeom_sd_series_mid(P, pc);
    slong bp = P->big ? P->bprec : 64, loss = pl->cub->loss, k;

    if (loss > 4 * wp + 1000 || mid < 0)
        return 0;

    acb_init(w); acb_init(A); acb_init(c); acb_init(t); acb_init(W); acb_init(dlt); acb_init(nub);
    S = _acb_vec_init(m);
    E = _acb_vec_init(m);
    mag_init(err); mag_init(e1); mag_init(D); mag_init(rk);

    _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    d2 = _acb_hypgeom_sd_series_mid_d2(&ws, &wsr, P, pc, mid, pl->lower);

    if (pl->cub->turn)
    {
        slong kk = pl->cub->turn_k, wq = wp + loss + 30 + _acb_hypgeom_sd_series_param_bits(P);

        acb_zero(w);
        arb_const_pi(acb_imagref(w), wq);
        arb_mul_si(acb_imagref(w), acb_imagref(w), kk, wq);
        acb_zero(A);
        acb_mul(c, w, nu, wq);
        acb_neg(c, c);
        acb_mul_2exp_si(dlt, alpha, 1);
        if (kk & 1)
            acb_neg(dlt, dlt);
        acb_sub(dlt, dlt, nu, wp + loss + 30);
        if (!_acb_hypgeom_sd_cubic_sum_jet(S, err, pl->cub, A, nu, dlt, m, re, wp + loss))
            goto cleanup;
    }
    else
    {
        if (!_acb_hypgeom_sd_series_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + loss + 30))
            goto cleanup;
        if (!_acb_hypgeom_sd_cubic_sum_jet(S, err, pl->cub, A, nu, NULL, m, re, wp + loss))
            goto cleanup;
    }

    /* D = err e^(re |w|) (the series with the factor e^(-e w) on the disk) */
    acb_get_mag(e1, w);
    mag_mul(e1, e1, re);
    mag_exp(e1, e1);
    mag_mul(D, err, e1);

    /* times e^(-e w) */
    acb_neg(t, w);
    acb_one(E);
    for (k = 1; k < m; k++)
    {
        acb_mul(E + k, E + k - 1, t, wp);
        acb_div_ui(E + k, E + k, k, wp);
    }
    _acb_poly_mullow(res, S, m, E, m, m, wp);

    /* the rest of the contour, for nu in the disk */
    acb_set(nub, nu);
    mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
    mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
    for (side = 0; side < 2; side++)
    {
        arb_set_d(acb_realref(t), pl->cub->sW[side].re);
        arb_set_d(acb_imagref(t), pl->cub->sW[side].im);
        acb_atanh(t, t, bp);
        acb_mul_2exp_si(t, t, 1);
        acb_add(W, w, t, bp);
        if (!_acb_hypgeom_sd_series_bound_rest(e1, P, pc, alpha, nub, W, c, pl->j[side], side,
                pl->cub->turn ? pl->cub->logtol : pl->logtol))
            goto cleanup;
        /* (relative to e^c; the factor 2 below applies to the series only,
           so the rest is halved here) */
        mag_mul_2exp_si(e1, e1, -1);
        mag_add(D, D, e1);
    }

    /* times 2 e^c, with the errors 2 |e^c| D / re^k */
    acb_exp(t, c, P->big ? FLINT_MAX(wp, P->bprec) : wp);
    acb_mul_2exp_si(t, t, 1);
    _acb_vec_scalar_mul(res, res, m, t, wp);
    acb_get_mag(e1, t);
    mag_mul(D, D, e1);
    mag_one(rk);
    for (k = 0; k < m; k++)
    {
        mag_div(e1, D, rk);
        acb_add_error_mag(res + k, e1);
        mag_mul_lower(rk, rk, re);
    }

    ok = _acb_vec_is_finite(res, m);

cleanup:
    acb_clear(w); acb_clear(A); acb_clear(c); acb_clear(t); acb_clear(W); acb_clear(dlt); acb_clear(nub);
    _acb_vec_clear(S, m);
    _acb_vec_clear(E, m);
    mag_clear(err); mag_clear(e1); mag_clear(D); mag_clear(rk);
    return ok;
}

/* the jet of the piece from a starting point (exact parameters), as in
   _acb_hypgeom_sd_series_piece_start with nu = nu_0 + e at the saddle w_s and the start of
   nu_0: rho gains e^(-e u) = e^(-2 e atanh s), so the recurrence of
   sds_sum_start gets -2e (rho_k - rho_(k-2)) over C[e]/e^m and the
   moments m_k are unchanged; the bound of _acb_hypgeom_sd_series_bound_start is linear in M,
   which gains e^(2 re atanh r) on the disk |e| <= re; the piece is
   e^c e^(-e w_s) 2 S, plus the rest beyond W for nu in the disk; the
   errors D / re^k */
static int
sds_piece_jet_start(acb_ptr res, slong m, const mag_t re, const sds_plan * pl, const sd_problem * P,
    const sd_piece * pc, const acb_t alpha, const acb_t nu, slong wp)
{
    acb_t w, A, c, s0, d, kappa, t, W, w0m, nub, E0, a4, p, x;
    acb_ptr R, mo, S, E, col, cf;
    arb_t u;
    mag_t err, e1, D, rk;
    slong bp = P->big ? P->bprec : 64, K = pl->K, k, j, wq = wp + pl->loss;
    int ok = 0, s0exact = 0;
    fmpq_t s0q;

    if (K < 2)
        return 0;
    fmpq_init(s0q);

    acb_init(w); acb_init(A); acb_init(c); acb_init(s0); acb_init(d); acb_init(kappa);
    acb_init(t); acb_init(W); acb_init(w0m); acb_init(nub); acb_init(E0); acb_init(a4);
    acb_init(p); acb_init(x);
    R = _acb_vec_init((K + 5) * m);
    mo = _acb_vec_init(K);
    S = _acb_vec_init(m);
    E = _acb_vec_init(m);
    col = _acb_vec_init(K);
    cf = _acb_vec_init(5);
    arb_init(u);
    mag_init(err); mag_init(e1); mag_init(D); mag_init(rk);

    if (!_acb_hypgeom_sd_series_saddle_sym(w, A, c, alpha, 0, nu, pl->ws, P->nu, wq + 30))
        goto cleanup;

    acb_get_mid(w0m, P->xstart);
    acb_sub(t, w0m, w, wq + 30);
    acb_mul_2exp_si(t, t, -1);
    acb_tanh(s0, t, wq + 30);

    acb_abs(u, A, wq);
    acb_set_arb(t, u);
    acb_neg(t, t);
    acb_div(t, t, A, wq);
    acb_sqrt(d, t, wq);
    {
        double dr = arf_get_d(arb_midref(acb_realref(d)), ARF_RND_NEAR);
        double di = arf_get_d(arb_midref(acb_imagref(d)), ARF_RND_NEAR);
        double dot = dr * pl->d.re + di * pl->d.im;
        if (!(fabs(dot) > 0.5))
            goto cleanup;
        if (dot < 0.0)
            acb_neg(d, d);
    }
    arb_mul_2exp_si(u, u, 1);
    arb_sqrt(u, u, wq);
    acb_conj(kappa, d);
    acb_mul_arb(kappa, kappa, u, wq);

    /* (the exact s_0 = (alpha z_0 - nu) / (alpha z_0 + nu) for rational
       real data, as in _acb_hypgeom_sd_series_piece_start, so that the powers of s_0 in the
       moments are products by short numbers; and the division by the
       exact 4A = 4 nu: Gamma(s + e, z), s ~ 1.44 10^6, z ~ s - 2 s^(1/3),
       len 2, 33220 bits: 2.9 -> 2.0 s) */
    s0exact = 0;
    if (P->xzstart != NULL && acb_is_exact(P->xzstart) && acb_is_real(P->xzstart)
        && acb_is_exact(alpha) && acb_is_real(alpha) && acb_is_exact(nu) && acb_is_real(nu))
    {
        fmpq_t q2, za, zq;
        fmpq_init(q2); fmpq_init(za); fmpq_init(zq);
        arf_get_fmpq(zq, arb_midref(acb_realref(P->xzstart)));
        arf_get_fmpq(za, arb_midref(acb_realref(alpha)));
        fmpq_mul(za, za, zq);
        arf_get_fmpq(zq, arb_midref(acb_realref(nu)));
        fmpq_sub(s0q, za, zq);
        fmpq_add(q2, za, zq);
        if (!fmpq_is_zero(q2) && fmpz_bits(fmpq_denref(s0q)) + fmpz_bits(fmpq_numref(s0q)) < 8 * 64
            && fmpz_bits(fmpq_numref(q2)) + fmpz_bits(fmpq_denref(q2)) < 8 * 64)
        {
            mag_t m1, m2;
            fmpq_div(s0q, s0q, q2);
            mag_init(m1); mag_init(m2);
            arb_set_fmpq(acb_realref(t), s0q, wq + 30);
            arb_zero(acb_imagref(t));
            acb_sub(t, t, s0, 64);
            acb_get_mag(m1, t);
            acb_get_mag_lower(m2, s0);
            {
                mag_t m3;
                mag_init(m3);
                mag_one(m3);
                mag_mul_2exp_si(m3, m3, -(wq / 2));
                mag_max(m2, m2, m3);
                mag_clear(m3);
            }
            mag_mul_2exp_si(m2, m2, -40);
            if (mag_cmp(m1, m2) < 0)
            {
                arb_set_fmpq(acb_realref(s0), s0q, wq + 30);
                arb_zero(acb_imagref(s0));
                s0exact = 1;
            }
            mag_clear(m1); mag_clear(m2);
        }
        fmpq_clear(q2); fmpq_clear(za); fmpq_clear(zq);
    }

#define RHO(kk) (R + ((kk) + 5) * m)
    /* (k+1) rho_(k+1) = -4A rho_(k-5) + (1 - k + 8A) rho_(k-3) + 4 nu rho_(k-2)
       + 2k rho_(k-1) - 2e (rho_k - rho_(k-2)) */
    acb_mul_2exp_si(cf + 0, A, 2);
    acb_neg(cf + 0, cf + 0);
    acb_mul_2exp_si(cf + 3, nu, 2);
    acb_mul_2exp_si(a4, A, 3);
    acb_one(RHO(0));
    for (k = 0; k + 1 < K; k++)
    {
        acb_ptr r = RHO(k + 1);
        acb_set_si(cf + 2, 1 - k);
        acb_add(cf + 2, cf + 2, a4, wq);
        acb_set_si(cf + 4, 2 * k);
        for (j = 0; j < 5; j++)
            if (!acb_is_zero(cf + j))
                _acb_vec_scalar_addmul(r, RHO(k - 5 + j), m, cf + j, wq);
        for (j = 1; j < m; j++)
        {
            acb_sub(x, RHO(k) + j - 1, RHO(k - 2) + j - 1, wq);
            acb_mul_2exp_si(x, x, 1);
            acb_sub(r + j, r + j, x, wq);
        }
        _acb_vec_scalar_div_ui(r, r, m, k + 1, wq);
    }

    /* the moments, as in sds_sum_start */
    acb_mul(t, kappa, s0, wq);
    acb_hypgeom_erfc(mo + 0, t, wq);
    acb_const_pi(x, wq);
    acb_sqrt(x, x, wq);
    acb_div(x, x, kappa, wq);
    acb_mul_2exp_si(x, x, -1);
    acb_mul(mo + 0, mo + 0, x, wq);
    acb_mul(E0, s0, s0, wq);
    acb_mul(E0, E0, A, wq);
    acb_mul_2exp_si(E0, E0, 1);
    acb_exp(E0, E0, wq);
    /* (-4A, by which the division is cheap where A is short; else its
       inverse) */
    acb_mul_2exp_si(a4, A, 2);
    acb_neg(a4, a4);
    if (acb_bits(A) > 128)
        acb_inv(a4, a4, wq);
    acb_set(p, E0);
    for (k = 1; k < K; k++)
    {
        if (k >= 2)
        {
            if (s0exact)
            {
                acb_mul_fmpz(p, p, fmpq_numref(s0q), wq);
                acb_div_fmpz(p, p, fmpq_denref(s0q), wq);
            }
            else
                acb_mul(p, p, s0, wq);
            acb_mul_ui(t, mo + k - 2, k - 1, wq);
            acb_add(t, t, p, wq);
        }
        else
            acb_set(t, p);
        if (acb_bits(A) > 128)
            acb_mul(mo + k, t, a4, wq);
        else
            acb_div(mo + k, t, a4, wq);
    }

    for (j = 0; j < m; j++)
    {
        for (k = 0; k < K; k++)
            acb_set(col + k, RHO(k) + j);
        acb_dot(S + j, NULL, 0, col, 1, mo, 1, K, wq);
    }
#undef RHO
    if (!_acb_vec_is_finite(S, m))
        goto cleanup;

    /* the bound, times e^(2 re atanh r), and e^(re |w_s|) for e^(-e w_s) */
    if (!_acb_hypgeom_sd_series_bound_start(err, A, nu, s0, d, K, pl->r, pl->V))
        goto cleanup;
    {
        arb_t rr, rea, q;
        arb_init(rr); arb_init(rea); arb_init(q);
        arb_set_d(rr, pl->r);
        arb_atanh(rr, rr, 64);
        arf_set_mag(arb_midref(rea), re);
        arb_mul(rr, rr, rea, 64);
        arb_mul_2exp_si(rr, rr, 1);
        acb_get_mag(e1, w);
        arf_set_mag(arb_midref(q), e1);
        arb_mul(q, q, rea, 64);
        arb_add(rr, rr, q, 64);
        arb_exp(rr, rr, 64);
        arb_get_mag(e1, rr);
        arb_clear(rr); arb_clear(rea); arb_clear(q);
    }
    mag_mul(D, err, e1);
    mag_mul_2exp_si(D, D, 1);           /* 2 S */

    /* 2 S e^(-e w_s) */
    _acb_vec_scalar_mul_2exp_si(S, S, m, 1);
    acb_neg(t, w);
    acb_one(E);
    for (k = 1; k < m; k++)
    {
        acb_mul(E + k, E + k - 1, t, wp);
        acb_div_ui(E + k, E + k, k, wp);
    }
    _acb_poly_mullow(res, S, m, E, m, m, wp);

    /* the rest beyond W = w_s + 2 atanh(d V), for nu in the disk */
    acb_set(nub, nu);
    mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
    mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
    arb_set_d(u, pl->V);
    acb_mul_arb(t, d, u, bp);
    acb_atanh(t, t, bp);
    acb_mul_2exp_si(t, t, 1);
    acb_add(W, w, t, bp);
    if (!_acb_hypgeom_sd_series_bound_rest(e1, P, pc, alpha, nub, W, c, pl->j[1], 1, pl->logtol))
        goto cleanup;
    mag_add(D, D, e1);

    /* the start ball: rad sup |e^(phi - c)| on the disk around the
       midpoint, for nu in the disk */
    {
        mag_t rr;
        mag_init(rr);
        mag_hypot(rr, arb_radref(acb_realref(P->xstart)), arb_radref(acb_imagref(P->xstart)));
        if (!mag_is_zero(rr))
        {
            _acb_hypgeom_sd_bound_disk(e1, alpha, 0, nub, w0m, rr, c, bp);
            mag_mul(e1, e1, rr);
            mag_add(D, D, e1);
        }
        mag_clear(rr);
    }

    /* times e^c */
    acb_exp(t, c, wp);
    _acb_vec_scalar_mul(res, res, m, t, wp);
    acb_get_mag(e1, t);
    mag_mul(D, D, e1);
    mag_one(rk);
    for (k = 0; k < m; k++)
    {
        mag_div(e1, D, rk);
        acb_add_error_mag(res + k, e1);
        mag_mul_lower(rk, rk, re);
    }

    ok = _acb_vec_is_finite(res, m);

cleanup:
    acb_clear(w); acb_clear(A); acb_clear(c); acb_clear(s0); acb_clear(d); acb_clear(kappa);
    acb_clear(t); acb_clear(W); acb_clear(w0m); acb_clear(nub); acb_clear(E0); acb_clear(a4);
    acb_clear(p); acb_clear(x);
    _acb_vec_clear(R, (K + 5) * m);
    _acb_vec_clear(mo, K);
    _acb_vec_clear(S, m);
    _acb_vec_clear(E, m);
    _acb_vec_clear(col, K);
    _acb_vec_clear(cf, 5);
    arb_clear(u);
    mag_clear(err); mag_clear(e1); mag_clear(D); mag_clear(rk);
    fmpq_clear(s0q);
    return ok;
}

/* the jet of a Gaussian piece (exact parameters, at the saddle), with
   the coefficients' error bounds from the disk |e| <= re */
static int
sds_piece_jet(acb_ptr res, slong m, const mag_t re, const sds_plan * pl, const sd_problem * P,
    const sd_piece * pc, const acb_t alpha, const acb_t nu, slong wp)
{
    acb_t w, A, c, b1, e, t, W, dl, nub, t2;
    acb_ptr S, E;
    fmpzi_t ra, rn, rc;
    fmpz_t rD;
    int rat = 0;
    arb_t u;
    mag_t err, e1, D, rk;
    cd dir, phi, d1, d2, ws, wsr;
    int ok = 0, side, mid = _acb_hypgeom_sd_series_mid(P, pc);
    slong bp = P->big ? P->bprec : 64, k;

    if (pl->quad || pl->K <= 0)
        return 0;
    if (pl->start)
        return sds_piece_jet_start(res, m, re, pl, P, pc, alpha, nu, wp);
    if (pl->cub != NULL)
        return sds_piece_jet_cubic(res, m, re, pl, P, pc, alpha, nu, wp);

    acb_init(w); acb_init(A); acb_init(c); acb_init(b1); acb_init(e);
    acb_init(t); acb_init(W); acb_init(dl); acb_init(nub); acb_init(t2);
    fmpzi_init(ra); fmpzi_init(rn); fmpzi_init(rc);
    fmpz_init(rD);
    S = _acb_vec_init(m);
    E = _acb_vec_init(m);
    arb_init(u);
    mag_init(err); mag_init(e1); mag_init(D); mag_init(rk);

    _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    d2 = _acb_hypgeom_sd_series_mid_d2(&ws, &wsr, P, pc, mid, pl->lower);

    if (!_acb_hypgeom_sd_series_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + 30))
        goto cleanup;

    /* (at a Gaussian rational point near the saddle, with delta =
       delta_0 - e: step by step, or by binary splitting) */
    acb_zero(dl);
    if (pl->rat)
    {
        rat = _acb_hypgeom_sd_series_rational_point(t2, A, dl, c, ra, rn, rc, rD, alpha, nu, w, wp + 30);
        if (rat)
            acb_swap(w, t2);
        else if (!_acb_hypgeom_sd_series_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + 30))
            goto cleanup;
        if (!rat)
            acb_zero(dl);
    }

    /* b_1 = sqrt(-2/A), along the outgoing path; e = b_1 sqrt(|A| / 2) */
    acb_inv(b1, A, wp);
    acb_mul_si(b1, b1, -2, wp);
    acb_sqrt(b1, b1, wp);
    dir = cd_sub(pc->pts[mid + 1], pc->pts[mid]);
    {
        double br = arf_get_d(arb_midref(acb_realref(b1)), ARF_RND_NEAR);
        double bi = arf_get_d(arb_midref(acb_imagref(b1)), ARF_RND_NEAR);
        double dot = br * dir.re + bi * dir.im;

        if (!(fabs(dot) > 0.5 * hypot(br, bi) * cd_abs(dir)))
            goto cleanup;
        if (dot < 0.0)
            acb_neg(b1, b1);
    }
    acb_abs(u, A, bp);
    arb_mul_2exp_si(u, u, -1);
    arb_sqrt(u, u, bp);
    acb_mul_arb(e, b1, u, bp);

    /* the series, and the truncation bound on the disk (delta = delta_0 - e) */
    if (rat)
        _acb_hypgeom_sd_series_sum_rational_jet(S, m, ra, rn, rc, rD, pl->K, wp, pl->rat == 2);
    else
        sds_sum_jet(S, A, nu, m, pl->K, wp);
    if (!_acb_vec_is_finite(S, m))
        goto cleanup;
    mag_add(arb_radref(acb_realref(dl)), arb_radref(acb_realref(dl)), re);
    mag_add(arb_radref(acb_imagref(dl)), arb_radref(acb_imagref(dl)), re);
    if (!_acb_hypgeom_sd_series_bound_trunc(err, A, nu, dl, pl->K, pl->r, pl->V))
        goto cleanup;

    /* times b_1 sqrt(pi), and D = |b_1| sqrt(pi) err e^(re |w_s|) */
    arb_const_sqrt_pi(u, wp);
    acb_mul_arb(t, b1, u, wp);
    _acb_vec_scalar_mul(S, S, m, t, wp);
    acb_get_mag(D, t);
    mag_mul(D, D, err);
    acb_get_mag(e1, w);
    mag_mul(e1, e1, re);
    mag_exp(e1, e1);
    mag_mul(D, D, e1);

    /* times e^(-e w_s) */
    acb_neg(t, w);
    acb_one(E);
    for (k = 1; k < m; k++)
    {
        acb_mul(E + k, E + k - 1, t, wp);
        acb_div_ui(E + k, E + k, k, wp);
    }
    _acb_poly_mullow(res, S, m, E, m, m, wp);

    /* the rest of the contour on both sides, for nu in the disk */
    acb_set(nub, nu);
    mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
    mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
    for (side = 0; side < 2; side++)
    {
        arb_set_d(u, side ? pl->V : -pl->V);
        acb_mul_arb(t, e, u, bp);
        acb_atanh(t, t, bp);
        acb_mul_2exp_si(t, t, 1);
        acb_add(W, w, t, bp);

        if (!_acb_hypgeom_sd_series_bound_rest(e1, P, pc, alpha, nub, W, c, pl->j[side], side, pl->logtol))
            goto cleanup;
        mag_add(D, D, e1);
    }

    /* times e^c, with the errors D e^|c| / re^k */
    acb_exp(t, c, P->big ? FLINT_MAX(wp, P->bprec) : wp);
    _acb_vec_scalar_mul(res, res, m, t, wp);
    acb_get_mag(e1, t);
    mag_mul(D, D, e1);
    mag_one(rk);
    for (k = 0; k < m; k++)
    {
        mag_div(e1, D, rk);
        acb_add_error_mag(res + k, e1);
        mag_mul_lower(rk, rk, re);
    }

    ok = _acb_vec_is_finite(res, m);

cleanup:
    acb_clear(w); acb_clear(A); acb_clear(c); acb_clear(b1); acb_clear(e);
    acb_clear(t); acb_clear(W); acb_clear(dl); acb_clear(nub); acb_clear(t2);
    fmpzi_clear(ra); fmpzi_clear(rn); fmpzi_clear(rc);
    fmpz_clear(rD);
    _acb_vec_clear(S, m);
    _acb_vec_clear(E, m);
    arb_clear(u);
    mag_clear(err); mag_clear(e1); mag_clear(D); mag_clear(rk);
    return ok;
}

#define SDS_JET_QUAD_MAXPREC 1200

static int
sd_series_jet_impl(acb_ptr res, slong m, const mag_t re, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, int quad);

/* The jets, as the values (_acb_hypgeom_sd_series): two pieces joined at a saddle
   near a turning point (Y of real order nu > z) merged where they fail
   as they are, beyond the depth of the lower saddle, where the Gaussian
   series at the higher one cannot reach the tolerance and the piece from
   the lower one has no saddle inside (Y_786432(780544), len 2, at 8000
   bits: 45 s by the DFT of the values) */
int
_acb_hypgeom_sd_series_jet(acb_ptr res, slong m, const mag_t re, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, int quad)
{
    sd_contour C2;
    cd * buf = NULL;
    int ok, mi, pass, turning, noquad;

    ok = sd_series_jet_impl(res, m, re, C, P, alpha, nu, prec, quad);
    if (ok > 0 || !P->sym || m <= 0)
        return ok;

    /* (-1 if every attempt failed only for a piece that needs the
       quadrature where it is not allowed) */
    noquad = (ok < 0);
    turning = _acb_hypgeom_sd_turning_ok(P, prec);
    mi = sds_merge_turning(&C2, &buf, C, P, prec, turning);
    ok = 0;
    for (pass = turning ? 2 : 1; pass >= 1 && mi >= 0 && ok <= 0; pass = (pass == 2) ? 3 : (pass == 3) ? 1 : 0)
    {
        C2.piece[mi].pair = pass;
        ok = sd_series_jet_impl(res, m, re, &C2, P, alpha, nu, prec, quad);
        noquad = noquad && (ok < 0);
    }
    flint_free(buf);
    return (ok > 0) ? ok : (noquad ? -1 : 0);
}

static int
sd_series_jet_impl(acb_ptr res, slong m, const mag_t re, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, int quad)
{
    sds_plan pl[SD_MAXPIECES];
    acb_ptr sum, gsum, t, q;
    acb_t nub, s;
    mag_t err, rk;
    double mag = 0.0;
    slong wp, k;
    int i, pass, ok = 1, nsel = 0, nselq = 0, nselb = 0, rat;
    char sel[SD_MAXPIECES], selq[SD_MAXPIECES], selb[SD_MAXPIECES];

    if (m <= 0)
        return 1;
    /* (the quadrature in acb arithmetic only at moderate precision:
       above about a thousand bits it costs more than the DFT of the
       values, which take other routes there; Gamma(100.25, 300.75),
       len 4: 5 against 12 ms at 1024 bits, 50 against 27 ms at 2048,
       190 against 95 ms at 4096; Y_100000(100) at 33220 bits: 476 s
       against 10 s by the 0F1 series) */
    if (prec > SDS_JET_QUAD_MAXPREC)
        quad = 0;
    if (C->npieces == 0 || (P->sym && P->has_start) || !acb_is_exact(alpha) || !acb_is_exact(nu)
        || !mag_is_finite(re) || mag_is_zero(re))
        return 0;

    for (i = 0; i < C->npieces; i++)
    {
        pl[i].cub = NULL;
        pl[i].start = 0;
        pl[i].quad = 0;
        pl[i].jadl = mag_get_d(re);
    }

    for (i = 0; i < C->npieces; i++)
    {
        const sd_piece * pc = C->piece + i;
        int mid = _acb_hypgeom_sd_series_mid(P, pc);
        cd wm;
        if (i == 0 && P->has_start)
            wm = P->start;
        else if (mid < 0)
            continue;
        else
            wm = pc->pts[mid];
        mag = fmax(mag, P->aal * exp(fabs(wm.re)) * 2.0
            + P->anu * cd_abs(wm) + cd_abs(pc->c) + 2.0);
    }
    if (!(mag >= 1.0 && mag < 1e300))
    {
        ok = 0;
        goto cleanup;
    }
    wp = prec + 16 + (slong) log2(mag) + 2 * FLINT_BIT_COUNT(m);
    if (C->big)
        wp = prec + 16 + (P->bprec - SD_BOUND_PREC + 50);

    /* (for parameters of few bits at high precision, the rational points
       with binary splitting, as for the values) */
    rat = !P->sym ? 0 : (_acb_hypgeom_sd_series_rational_choice(alpha, nu, prec, 1) | (_acb_hypgeom_sd_series_rational_choice(alpha, nu, prec, 0) << 2));
    /* (the piece from a starting point by sds_piece_jet_start, or else
       by the quadrature in series arithmetic, as the pieces without a
       saddle) */
    for (pass = 0; pass < 2 && ok; pass++)
        for (i = 0; i < C->npieces && ok; i++)
        {
            if (i == 0 && P->has_start)
            {
                if (pass == 0 && (!_acb_hypgeom_sd_series_prepare_start(pl + i, P, C->piece + i, C->logL[0], prec, wp, HUGE_VAL)
                                    || pl[i].K <= 0))
                {
                    pl[i].start = 0;
                    pl[i].quad = 1;
                    pl[i].K = 0;
                }
                continue;
            }
            /* (a piece for which no series applies: by the quadrature,
               as for the values) */
            if ((pass == 0 || pl[i].K < 0) && !pl[i].quad
                && !_acb_hypgeom_sd_series_prepare(pl + i, P, C->piece + i, C->logL[0], prec, wp, pass, HUGE_VAL, rat, 1))
            {
                pl[i].quad = 1;
                pl[i].K = 0;
            }
        }
    /* (pieces which need the quadrature where that is not allowed: only
       bounded, below, as the pieces below the tolerance, if the bound at
       low precision is far below the rest: the piece of Y_nu(z) of real
       nu ~ 2^100 >> z ~ 2^60 from the lower saddle, where the planned
       tolerance was not met, sent the jet at 33220 bits to the DFT, over
       two minutes) */
    nselb = 0;
    for (i = 0; i < C->npieces && ok; i++)
    {
        selb[i] = 0;
        if (pl[i].K < 0)
            ok = 0;
        else if (pl[i].quad && !quad)
        {
            selb[i] = 1;
            nselb++;
            pl[i].quad = 0;
            pl[i].K = -2;
        }
    }
    /* (and not at all, before the series, if such a piece reaches up to
       within the precision of the pieces by the series, by its top:
       J_1000.25(1164 + 60i) at 128 bits, len 2, 3.2 ms for the series
       of the other piece, for nothing) */
    if (ok && nselb > 0 && !C->big)
    {
        double tb = -HUGE_VAL, ts = -HUGE_VAL;
        for (i = 0; i < C->npieces; i++)
        {
            if (selb[i])
                tb = fmax(tb, C->piece[i].top);
            else if (pl[i].K > 0)
                ts = fmax(ts, C->piece[i].top);
        }
        if (tb > ts - (prec + 10) * SD_LN2 + 8.0)
            ok = -1;
    }
    if (ok <= 0)
        goto cleanup;

    sum = _acb_vec_init(m);
    gsum = _acb_vec_init(m);
    t = _acb_vec_init(m);
    q = _acb_vec_init(m);
    acb_init(nub); acb_init(s);
    mag_init(err); mag_init(rk);

    for (i = 0; i < C->npieces && ok; i++)
    {
        const sd_piece * pc = C->piece + i;

        selq[i] = pl[i].quad;
        nselq += selq[i];
        sel[i] = (pl[i].K == 0 && !pl[i].quad);
        nsel += sel[i];
        if (sel[i] || selq[i] || selb[i])
            continue;

        ok = sds_piece_jet(t, m, re, pl + i, P, pc, alpha, nu,
            wp - (prec - pl[i].prec) + 2 * FLINT_BIT_COUNT(pl[i].K));
        if (pc->sign < 0)
            _acb_vec_neg(t, t, m);
        if (pc->geom)
            _acb_vec_add(gsum, gsum, t, m, wp);
        else
            _acb_vec_add(sum, sum, t, m, wp);
    }

    /* the pieces with the factor 1 / (1 - q), q = exp(-+2 pi i (nu + e)) */
    if (ok && !_acb_vec_is_zero(gsum, m))
    {
        acb_const_pi(s, wp);
        acb_mul_onei(s, s);
        acb_mul_si(s, s, (P->lin_dir.im > 0.0) ? -2 : 2, wp);
        acb_mul(q, s, nu, wp);
        acb_exp(q, q, wp);
        {
            mag_t qm;
            mag_init(qm);
            acb_get_mag(qm, q);
            ok = mag_cmp_2exp_si(qm, 0) < 0;
            mag_clear(qm);
        }
        /* q = q_0 e^(s e) */
        for (k = 1; k < m; k++)
        {
            acb_mul(q + k, q + k - 1, s, wp);
            acb_div_ui(q + k, q + k, k, wp);
        }
        _acb_vec_neg(q, q, m);
        acb_add_ui(q, q, 1, wp);
        _acb_poly_inv_series(t, q, m, m, wp);
        _acb_poly_mullow(q, gsum, m, t, m, m, wp);
        _acb_vec_add(sum, sum, q, m, wp);
    }

    /* the pieces below the tolerance: bounded by the quadrature for nu
       in the disk */
    /* the pieces without a saddle: by the quadrature in series arithmetic */
    if (ok && nselq > 0)
    {
        ok = _acb_hypgeom_sd_integrate_pieces_jet(t, m, re, C, P, alpha, nu, prec, selq);
        if (ok)
            _acb_vec_add(sum, sum, t, m, wp);
    }

    if (ok && nsel > 0)
    {
        acb_set(nub, nu);
        mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
        mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
        ok = _acb_hypgeom_sd_integrate_pieces_bound(s, C, P, alpha, nub, prec, sel);
        if (ok)
        {
            acb_get_mag(err, s);
            mag_one(rk);
            for (k = 0; k < m; k++)
            {
                mag_t e1;
                mag_init(e1);
                mag_div(e1, err, rk);
                acb_add_error_mag(sum + k, e1);
                mag_mul_lower(rk, rk, re);
                mag_clear(e1);
            }
        }
    }

    /* the bounded pieces: by the quadrature at low precision with nu in
       the disk, accepted if 2^-(prec + 10) below the rest */
    if (ok && nselb > 0)
    {
        slong bp = 64;
        acb_set(nub, nu);
        mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
        mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
        ok = _acb_hypgeom_sd_integrate_pieces(s, C, P, alpha, nub, bp, selb);
        if (ok)
        {
            mag_t lo;
            mag_init(lo);
            acb_get_mag(err, s);
            acb_get_mag_lower(lo, sum);
            mag_mul_2exp_si(lo, lo, -(prec + 10));
            ok = mag_is_finite(err) && mag_cmp(err, lo) <= 0;
            mag_clear(lo);
        }
        if (ok)
        {
            mag_one(rk);
            for (k = 0; k < m; k++)
            {
                mag_t e1;
                mag_init(e1);
                mag_div(e1, err, rk);
                acb_add_error_mag(sum + k, e1);
                mag_mul_lower(rk, rk, re);
                mag_clear(e1);
            }
        }
    }

    if (ok)
    {
        _acb_vec_set(res, sum, m);
        ok = _acb_vec_is_finite(res, m);
    }

    _acb_vec_clear(sum, m);
    _acb_vec_clear(gsum, m);
    _acb_vec_clear(t, m);
    _acb_vec_clear(q, m);
    acb_clear(nub); acb_clear(s);
    mag_clear(err); mag_clear(rk);

cleanup:
    for (i = 0; i < C->npieces; i++)
    {
        if (pl[i].cub != NULL)
        {
            _acb_hypgeom_sd_cubic_clear(pl[i].cub);
            flint_free(pl[i].cub);
        }
    }
    return ok;
}

/* the series once more on a contour planned with the tails deeper (see
   _acb_hypgeom_sd_evaluate) */
static int
sd_evaluate_deeper(acb_t res, const sd_problem * P, sd_end a, sd_end b,
    slong prec, slong acc, const sd_policy * pol)
{
    sd_problem P2;
    sd_work W2;
    sd_contour C2;
    acb_t t;
    double tol = (2.0 * prec - acc + 64.0) * SD_LN2 + 12.0;
    int ok = 0;

    if (!_acb_hypgeom_sd_problem_init_frames(&P2, P->xal, P->sym, P->xnu, SD_PROBLEM_START(P),
            tol, tol, pol->maxdrop, P->big))
        return 0;
    P2.pairw = P->pairw;
    P2.xzstart = P->xzstart;
    _acb_hypgeom_sd_work_init(&W2, &P2);
    if (_acb_hypgeom_sd_plan(&C2, &W2, &P2, a, b, 1))
    {
        acb_init(t);
        if (_acb_hypgeom_sd_series(t, &C2, &P2, P->xal, P->xnu, prec, pol->maxratio)
            && acb_rel_accuracy_bits(t) >= prec - pol->short_bits)
        {
            acb_swap(res, t);
            ok = 1;
        }
        acb_clear(t);
        _acb_hypgeom_sd_contour_clear(&C2);
    }
    _acb_hypgeom_sd_work_clear(&W2);
    return ok;
}

int
_acb_hypgeom_sd_evaluate(acb_t res, const sd_contour * C, const sd_problem * P,
    sd_end a, sd_end b, slong prec, const sd_policy * pol)
{
    int ok;

    ok = pol->series && _acb_hypgeom_sd_series(res, C, P, P->xal, P->xnu, prec, pol->maxratio);

    if (ok && acb_is_exact(P->xal) && acb_is_exact(P->xnu)
        && (!P->has_start || acb_is_exact(P->xzstart != NULL ? P->xzstart : P->xstart)))
    {
        slong acc = acb_rel_accuracy_bits(res);

        if (acc < prec - pol->short_bits)
        {
            ok = 0;
            if (pol->replan_prec > 0 && prec >= pol->replan_prec && acc >= prec / 2)
                ok = sd_evaluate_deeper(res, P, a, b, prec, acc, pol);
        }
    }

    return ok || (!pol->noquad && _acb_hypgeom_sd_integrate(res, C, P, P->xal, P->xnu, prec));
}

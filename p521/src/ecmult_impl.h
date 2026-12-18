/***********************************************************************
 * Copyright (c) 2013, 2014, 2017 Pieter Wuille, Andrew Poelstra       *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_ECMULT_IMPL_H
#define SECP256K1_ECMULT_IMPL_H

#include <string.h>

#include "group.h"
#include "scalar.h"
#include "ecmult.h"
#include "precomputed_ecmult.h"
#include "util.h"

#ifdef EXHAUSTIVE_TEST_ORDER
#  if EXHAUSTIVE_TEST_ORDER == 61
#    define WINDOW_A 5
#  elif EXHAUSTIVE_TEST_ORDER == 17
#    define WINDOW_A 4
#  else
#    define WINDOW_A 3
#  endif
#else
#  ifndef P521_WINDOW_A
#    define P521_WINDOW_A 6
#  endif
#  define WINDOW_A P521_WINDOW_A
#endif

#define ECMULT_TABLE_SIZE_A ECMULT_TABLE_SIZE(WINDOW_A)

/* Build odd multiples table [1*a, 3*a, ..., (2*n - 1)*a] with common denominator globalz.
 * Note: For a = -3 curves, doubling only runs once on the real curve; chord additions
 * in the isomorphic curve are independent of curve parameter a. Under EXHAUSTIVE_TEST_ORDER,
 * small group orders can wrap around and hit doubling inside the loop, so we compute directly
 * in true Jacobian coordinates there. */
static void secp256k1_ecmult_odd_multiples_table(int n, secp256k1_ge *pre_a, secp256k1_fe *zr, secp256k1_fe *z, const secp256k1_gej *a) {
    secp256k1_gej d, ai;
    secp256k1_ge d_ge;
    int i;

    VERIFY_CHECK(!a->infinity);

#ifdef EXHAUSTIVE_TEST_ORDER
    {
        secp256k1_gej *pts = (secp256k1_gej *)checked_malloc(&default_error_callback, (size_t)n * sizeof(secp256k1_gej));
        secp256k1_gej_double_var(&d, a, NULL);
        pts[0] = *a;
        for (i = 1; i < n; i++) {
            secp256k1_gej_add_var(&pts[i], &pts[i - 1], &d, NULL);
        }
        secp256k1_ge_set_all_gej_var(pre_a, pts, (size_t)n);
        for (i = 0; i < n; i++) {
            secp256k1_fe_set_int(&zr[i], 1);
        }
        secp256k1_fe_set_int(z, 1);
        free(pts);
        return;
    }
#endif

    secp256k1_gej_double_var(&d, a, NULL);
    secp256k1_ge_set_xy(&d_ge, &d.x, &d.y);
    secp256k1_ge_set_gej_zinv(&pre_a[0], a, &d.z);
    secp256k1_gej_set_ge(&ai, &pre_a[0]);
    ai.z = a->z;
    zr[0] = d.z;

    for (i = 1; i < n; i++) {
        secp256k1_gej_add_ge_var(&ai, &ai, &d_ge, &zr[i]);
        secp256k1_ge_set_xy(&pre_a[i], &ai.x, &ai.y);
    }
    secp256k1_fe_mul(z, &ai.z, &d.z);
}

/* Convert pre_a[0..n-1] from common-Z representation (with globalz) to true affine (Z = 1)
 * given zinv = 1 / globalz. */
static void p521_ecmult_table_apply_zinv(int n, secp256k1_ge *pre_a, const secp256k1_fe *zinv) {
    secp256k1_fe z2, z3;
    int i;
    secp256k1_fe_sqr(&z2, zinv);
    secp256k1_fe_mul(&z3, &z2, zinv);
    for (i = 0; i < n; i++) {
        if (!pre_a[i].infinity) {
            secp256k1_fe_mul(&pre_a[i].x, &pre_a[i].x, &z2);
            secp256k1_fe_mul(&pre_a[i].y, &pre_a[i].y, &z3);
        }
    }
}

SECP256K1_INLINE static void secp256k1_ecmult_table_get_ge(secp256k1_ge *r, const secp256k1_ge *pre, int n, int w) {
    (void)w;
    VERIFY_CHECK((n & 1) == 1);
    VERIFY_CHECK(n >= -((1 << (w - 1)) - 1) && n <= ((1 << (w - 1)) - 1));
    if (n > 0) {
        *r = pre[(n - 1) >> 1];
    } else {
        *r = pre[(-n - 1) >> 1];
        secp256k1_fe_negate(&r->y, &r->y, 1);
    }
}

SECP256K1_INLINE static void secp256k1_ecmult_table_get_ge_storage(secp256k1_ge *r, const secp256k1_ge_storage *pre, int n, int w) {
    (void)w;
    VERIFY_CHECK((n & 1) == 1);
    VERIFY_CHECK(n >= -((1 << (w - 1)) - 1) && n <= ((1 << (w - 1)) - 1));
    if (n > 0) {
        secp256k1_ge_from_storage(r, &pre[(n - 1) >> 1]);
    } else {
        secp256k1_ge_from_storage(r, &pre[(-n - 1) >> 1]);
        secp256k1_fe_negate(&r->y, &r->y, 1);
    }
}

/* Convert a scalar a into width-w signed wNAF of length <= len (variable time).
 * If a is >= n/2 (high bit / is_high), negates a first for full-width scalars (len >= 522);
 * for half-width scalars (a < 2^261, len <= 265), keeps sign = +1 directly. */
static int secp256k1_ecmult_wnaf(int *wnaf, int len, const secp256k1_scalar *a, int w) {
    secp256k1_scalar s = *a;
    int last_set_bit = -1;
    int bit = 0;
    int sign = 1;
    int carry = 0;

    VERIFY_CHECK(wnaf != NULL);
    VERIFY_CHECK(0 <= len && len <= P521_WNAF_LEN);
    VERIFY_CHECK(a != NULL);
    VERIFY_CHECK(2 <= w && w <= 31);

    memset(wnaf, 0, (size_t)len * sizeof(int));

    if (len >= P521_WNAF_LEN && secp256k1_scalar_is_high(&s)) {
        secp256k1_scalar_negate(&s, &s);
        sign = -1;
    }

    while (bit < len) {
        int now, word;
        if (secp256k1_scalar_get_bits_var(&s, (unsigned int)bit, 1) == (unsigned int)carry) {
            bit++;
            continue;
        }
        now = w;
        if (now > len - bit) {
            now = len - bit;
        }
        word = (int)secp256k1_scalar_get_bits_var(&s, (unsigned int)bit, (unsigned int)now) + carry;
        carry = (word >> (w - 1)) & 1;
        word -= carry << w;
        wnaf[bit] = sign * word;
        last_set_bit = bit;
        bit += now;
    }
    VERIFY_CHECK(carry == 0);
    return last_set_bit + 1;
}

static void secp256k1_ecmult(secp256k1_gej *r, const secp256k1_gej *a, const secp256k1_scalar *na, const secp256k1_scalar *ng) {
    int wnaf_na[P521_WNAF_LEN];
    int bits_na = 0;
    int wnaf_ng0[P521_WNAF_HALF_LEN], wnaf_ng1[P521_WNAF_HALF_LEN];
    int wnaf_ng[P521_WNAF_LEN];
    int bits_ng0 = 0, bits_ng1 = 0, bits_ng = 0;
    int use_split_g = 0;
    int bits = 0, i;
    secp256k1_ge pre_a[ECMULT_TABLE_SIZE_A];
    secp256k1_fe zr[ECMULT_TABLE_SIZE_A];
    secp256k1_fe globalz, zinv;
    secp256k1_ge tmpa;
    int wg = WINDOW_G;

#ifdef EXHAUSTIVE_TEST_ORDER
#  if EXHAUSTIVE_TEST_ORDER == 61
    wg = 5;
#  elif EXHAUSTIVE_TEST_ORDER == 17
    wg = 4;
#  else
    wg = 3;
#  endif
#endif

    if (na != NULL && !secp256k1_scalar_is_zero(na) && a != NULL && !a->infinity) {
        bits_na = secp256k1_ecmult_wnaf(wnaf_na, P521_WNAF_LEN, na, WINDOW_A);
        if (bits_na > bits) bits = bits_na;
        secp256k1_ecmult_odd_multiples_table(ECMULT_TABLE_SIZE_A, pre_a, zr, &globalz, a);
        secp256k1_ge_table_set_globalz(ECMULT_TABLE_SIZE_A, pre_a, zr);
        secp256k1_fe_inv_var(&zinv, &globalz);
        p521_ecmult_table_apply_zinv(ECMULT_TABLE_SIZE_A, pre_a, &zinv);
    }

    if (ng != NULL && !secp256k1_scalar_is_zero(ng)) {
#ifndef EXHAUSTIVE_TEST_ORDER
        if (bits_na == 0) {
            /* Generator-only multiply: split into 261-bit halves -> only 261 doublings! */
            secp256k1_scalar w0, w1;
            p521_scalar_split_g(&w0, &w1, ng);
            bits_ng0 = secp256k1_ecmult_wnaf(wnaf_ng0, P521_WNAF_HALF_LEN, &w0, wg);
            bits_ng1 = secp256k1_ecmult_wnaf(wnaf_ng1, P521_WNAF_HALF_LEN, &w1, wg);
            if (bits_ng0 > bits) bits = bits_ng0;
            if (bits_ng1 > bits) bits = bits_ng1;
            use_split_g = 1;
        } else
#endif
        {
            bits_ng = secp256k1_ecmult_wnaf(wnaf_ng, P521_WNAF_LEN, ng, wg);
            if (bits_ng > bits) bits = bits_ng;
        }
    }

    secp256k1_gej_set_infinity(r);
    for (i = bits - 1; i >= 0; i--) {
        int n;
        secp256k1_gej_double_var(r, r, NULL);
        if (i < bits_na && (n = wnaf_na[i])) {
            secp256k1_ecmult_table_get_ge(&tmpa, pre_a, n, WINDOW_A);
            secp256k1_gej_add_ge_var(r, r, &tmpa, NULL);
        }
        if (use_split_g) {
            if (i < bits_ng0 && (n = wnaf_ng0[i])) {
                secp256k1_ecmult_table_get_ge_storage(&tmpa, p521_pre_g, n, wg);
                secp256k1_gej_add_ge_var(r, r, &tmpa, NULL);
            }
            if (i < bits_ng1 && (n = wnaf_ng1[i])) {
                secp256k1_ecmult_table_get_ge_storage(&tmpa, p521_pre_g_261, n, wg);
                secp256k1_gej_add_ge_var(r, r, &tmpa, NULL);
            }
        } else if (i < bits_ng && (n = wnaf_ng[i])) {
            secp256k1_ecmult_table_get_ge_storage(&tmpa, p521_pre_g, n, wg);
            secp256k1_gej_add_ge_var(r, r, &tmpa, NULL);
        }
    }
}

/* Affine Co-Z doubling-with-update for a = -3 (3M + 3S):
 * Given affine p1 = (x, y, 1), computes dbl_xy = 2*p1 and p1_xy = p1 sharing
 * common Z = z_out = 2*y. All output coordinates have magnitude 1. */
static void p521_coz_dblu_ge(secp256k1_ge *dbl_xy, secp256k1_ge *p1_xy, secp256k1_fe *z_out, const secp256k1_ge *p1) {
    secp256k1_fe x = p1->x, y = p1->y;
    secp256k1_fe gamma, beta, alpha, t1, t2, x3, y3, x1p, y1p;

    secp256k1_fe_normalize_weak(&x);
    secp256k1_fe_normalize_weak(&y);
    secp256k1_fe_sqr(&gamma, &y);
    secp256k1_fe_mul(&beta, &x, &gamma);
    secp256k1_fe_sub(&t1, &x, &secp256k1_fe_one, 1);
    t2 = x;
    secp256k1_fe_add_int(&t2, 1);
    secp256k1_fe_mul(&alpha, &t1, &t2);
    secp256k1_fe_mul_int(&alpha, 3);
    secp256k1_fe_sqr(&x3, &alpha);
    t2 = beta;
    secp256k1_fe_mul_int(&t2, 8);
    secp256k1_fe_sub(&x3, &x3, &t2, 8);
    secp256k1_fe_normalize_weak(&x3);
    *z_out = y;
    secp256k1_fe_mul_int(z_out, 2);
    secp256k1_fe_normalize_weak(z_out);
    x1p = beta;
    secp256k1_fe_mul_int(&x1p, 4);
    secp256k1_fe_normalize_weak(&x1p);
    secp256k1_fe_sub(&t1, &x1p, &x3, 1);
    secp256k1_fe_mul(&y3, &alpha, &t1);
    secp256k1_fe_sqr(&y1p, &gamma);
    secp256k1_fe_mul_int(&y1p, 8);
    secp256k1_fe_normalize_weak(&y1p);
    secp256k1_fe_sub(&y3, &y3, &y1p, 1);
    secp256k1_fe_normalize_weak(&y3);

    secp256k1_ge_set_xy(dbl_xy, &x3, &y3);
    secp256k1_ge_set_xy(p1_xy, &x1p, &y1p);
}

/* Meloni Co-Z addition-with-update (ZADDU, 4M + 2S, curve-a independent):
 * Given p1, p2 sharing Z (magnitude 1), computes sum_xy = p1 + p2 and
 * p1_upd = p1 at new common Z' = Z * h_out. Safe for p1_upd == p1.
 * Returns 0 if p1.X == p2.X (degenerate collision). */
static int p521_coz_zaddu(secp256k1_ge *sum_xy, secp256k1_ge *p1_upd, secp256k1_fe *h_out,
                          const secp256k1_ge *p1, const secp256k1_ge *p2) {
    secp256k1_fe h, a_fe, b_fe, c_fe, d_fe, t1, t2, x3, y3, y1p;

    secp256k1_fe_sub(&h, &p2->x, &p1->x, 1);
    if (EXPECT(secp256k1_fe_normalizes_to_zero_var(&h), 0)) {
        return 0;
    }
    secp256k1_fe_normalize_weak(&h);
    secp256k1_fe_sqr(&a_fe, &h);
    secp256k1_fe_mul(&b_fe, &p1->x, &a_fe);
    secp256k1_fe_mul(&c_fe, &p2->x, &a_fe);
    secp256k1_fe_sub(&t1, &p2->y, &p1->y, 1);
    secp256k1_fe_sqr(&d_fe, &t1);
    t2 = b_fe;
    secp256k1_fe_add(&t2, &c_fe);
    secp256k1_fe_sub(&x3, &d_fe, &t2, 2);
    secp256k1_fe_normalize_weak(&x3);
    secp256k1_fe_sub(&t2, &c_fe, &b_fe, 1);
    secp256k1_fe_mul(&y1p, &p1->y, &t2);
    secp256k1_fe_sub(&t2, &b_fe, &x3, 1);
    secp256k1_fe_mul(&y3, &t1, &t2);
    secp256k1_fe_sub(&y3, &y3, &y1p, 1);
    secp256k1_fe_normalize_weak(&y3);

    secp256k1_ge_set_xy(sum_xy, &x3, &y3);
    secp256k1_ge_set_xy(p1_upd, &b_fe, &y1p);
    *h_out = h;
    return 1;
}

/* Build odd multiples [1*P, 3*P, ..., (2*n - 1)*P] in Co-Z form using
 * 3M+3S initial DBLU + (n-1)*(5M+2S) ZADDU steps. Returns 1 on success,
 * 0 if degenerate collision occurs (only possible on tiny exhaustive curves). */
static int p521_coz_odd_multiples_build(int n, secp256k1_ge *xy_out, secp256k1_fe *h_chain,
                                        secp256k1_fe *z_final, const secp256k1_ge *p) {
    secp256k1_ge d_xy;
    secp256k1_fe z_acc;
    int j;

    VERIFY_CHECK(!p->infinity);
    p521_coz_dblu_ge(&d_xy, &xy_out[0], &z_acc, p);
    if (EXPECT(secp256k1_fe_normalizes_to_zero_var(&z_acc), 0)) {
        return 0;
    }
    for (j = 1; j < n; j++) {
        if (!p521_coz_zaddu(&xy_out[j], &d_xy, &h_chain[j], &d_xy, &xy_out[j - 1])) {
            return 0;
        }
        secp256k1_fe_mul(&z_acc, &z_acc, &h_chain[j]);
    }
    *z_final = z_acc;
    return 1;
}

/* Unwind z_final_inv through h_chain to convert all Co-Z entries to true affine
 * coordinates (Z = 1). Entry 0 copies orig_p directly (saving 3M+1S). */
static void p521_coz_odd_multiples_finish(int n, secp256k1_ge *aff_out, const secp256k1_ge *xy_in,
                                          const secp256k1_fe *h_chain, const secp256k1_fe *z_final_inv,
                                          const secp256k1_ge *orig_p) {
    secp256k1_fe zi = *z_final_inv;
    int j;
    for (j = n - 1; j >= 1; j--) {
        secp256k1_fe zi2, zi3;
        secp256k1_fe_sqr(&zi2, &zi);
        secp256k1_fe_mul(&zi3, &zi2, &zi);
        secp256k1_fe_mul(&aff_out[j].x, &xy_in[j].x, &zi2);
        secp256k1_fe_mul(&aff_out[j].y, &xy_in[j].y, &zi3);
        aff_out[j].infinity = 0;
        if (j > 1) {
            secp256k1_fe_mul(&zi, &zi, &h_chain[j]);
        }
    }
    aff_out[0] = *orig_p;
    secp256k1_fe_normalize_weak(&aff_out[0].x);
    secp256k1_fe_normalize_weak(&aff_out[0].y);
}

/* Fast 2D Antipa Schnorr verification multiply:
 * Computes r = v * R + (u_neg ? -u : +u) * P + w * G in <= 262 doublings
 * using Meloni Co-Z odd-multiples tables (4M+2S per entry), a SINGLE batched
 * field inversion for pre_R and pre_P, madd-2007-bl (7M+4S), and two 261-bit
 * precomputed generator tables (p521_pre_g, p521_pre_g_261). */
static void p521_ecmult_verify_antipa(secp256k1_gej *r,
                                      const secp256k1_ge *R, const secp256k1_scalar *v,
                                      const secp256k1_ge *P, const secp256k1_scalar *u, int u_neg,
                                      const secp256k1_scalar *w) {
    int wnaf_v[P521_WNAF_HALF_LEN];
    int wnaf_u[P521_WNAF_HALF_LEN];
    int wnaf_w0[P521_WNAF_HALF_LEN];
    int wnaf_w1[P521_WNAF_HALF_LEN];
    int bits_v = 0, bits_u = 0, bits_w0 = 0, bits_w1 = 0, bits = 0, i;
    secp256k1_ge pre_R[ECMULT_TABLE_SIZE_A];
    secp256k1_ge pre_P[ECMULT_TABLE_SIZE_A];
    secp256k1_ge coz_R[ECMULT_TABLE_SIZE_A];
    secp256k1_ge coz_P[ECMULT_TABLE_SIZE_A];
    secp256k1_fe h_R[ECMULT_TABLE_SIZE_A], h_P[ECMULT_TABLE_SIZE_A];
    secp256k1_fe zR, zP, zinv_R, zinv_P;
    secp256k1_ge Peff, tmpa;
    secp256k1_scalar w0, w1;
    int have_R = (!R->infinity && !secp256k1_scalar_is_zero(v));
    int have_P = (!P->infinity && !secp256k1_scalar_is_zero(u));
    int coz_ok_R = 0, coz_ok_P = 0;

    if (have_R) {
        bits_v = secp256k1_ecmult_wnaf(wnaf_v, P521_WNAF_HALF_LEN, v, WINDOW_A);
        if (bits_v > bits) bits = bits_v;
        coz_ok_R = p521_coz_odd_multiples_build(ECMULT_TABLE_SIZE_A, coz_R, h_R, &zR, R);
    }

    if (have_P) {
        bits_u = secp256k1_ecmult_wnaf(wnaf_u, P521_WNAF_HALF_LEN, u, WINDOW_A);
        if (bits_u > bits) bits = bits_u;
        if (u_neg) {
            secp256k1_ge_neg(&Peff, P);
        } else {
            Peff = *P;
        }
        coz_ok_P = p521_coz_odd_multiples_build(ECMULT_TABLE_SIZE_A, coz_P, h_P, &zP, &Peff);
    }

    /* Batch-invert zR and zP using Montgomery's trick (1 field inversion total). */
    if (have_R && have_P && coz_ok_R && coz_ok_P) {
        secp256k1_fe prod, prod_inv;
        secp256k1_fe_mul(&prod, &zR, &zP);
        secp256k1_fe_inv_var(&prod_inv, &prod);
        secp256k1_fe_mul(&zinv_R, &prod_inv, &zP);
        secp256k1_fe_mul(&zinv_P, &prod_inv, &zR);
        p521_coz_odd_multiples_finish(ECMULT_TABLE_SIZE_A, pre_R, coz_R, h_R, &zinv_R, R);
        p521_coz_odd_multiples_finish(ECMULT_TABLE_SIZE_A, pre_P, coz_P, h_P, &zinv_P, &Peff);
    } else {
        if (have_R) {
            if (coz_ok_R) {
                secp256k1_fe_inv_var(&zinv_R, &zR);
                p521_coz_odd_multiples_finish(ECMULT_TABLE_SIZE_A, pre_R, coz_R, h_R, &zinv_R, R);
            } else {
                secp256k1_gej Rj;
                secp256k1_gej_set_ge(&Rj, R);
                secp256k1_ecmult_odd_multiples_table(ECMULT_TABLE_SIZE_A, pre_R, h_R, &zR, &Rj);
                secp256k1_ge_table_set_globalz(ECMULT_TABLE_SIZE_A, pre_R, h_R);
                secp256k1_fe_inv_var(&zinv_R, &zR);
                p521_ecmult_table_apply_zinv(ECMULT_TABLE_SIZE_A, pre_R, &zinv_R);
            }
        }
        if (have_P) {
            if (coz_ok_P) {
                secp256k1_fe_inv_var(&zinv_P, &zP);
                p521_coz_odd_multiples_finish(ECMULT_TABLE_SIZE_A, pre_P, coz_P, h_P, &zinv_P, &Peff);
            } else {
                secp256k1_gej Pj;
                secp256k1_gej_set_ge(&Pj, &Peff);
                secp256k1_ecmult_odd_multiples_table(ECMULT_TABLE_SIZE_A, pre_P, h_P, &zP, &Pj);
                secp256k1_ge_table_set_globalz(ECMULT_TABLE_SIZE_A, pre_P, h_P);
                secp256k1_fe_inv_var(&zinv_P, &zP);
                p521_ecmult_table_apply_zinv(ECMULT_TABLE_SIZE_A, pre_P, &zinv_P);
            }
        }
    }

    if (!secp256k1_scalar_is_zero(w)) {
        p521_scalar_split_g(&w0, &w1, w);
        bits_w0 = secp256k1_ecmult_wnaf(wnaf_w0, P521_WNAF_HALF_LEN, &w0, WINDOW_G);
        bits_w1 = secp256k1_ecmult_wnaf(wnaf_w1, P521_WNAF_HALF_LEN, &w1, WINDOW_G);
        if (bits_w0 > bits) bits = bits_w0;
        if (bits_w1 > bits) bits = bits_w1;
    }

    secp256k1_gej_set_infinity(r);
    for (i = bits - 1; i >= 0; i--) {
        int n;
        secp256k1_gej_double_var(r, r, NULL);
        if (i < bits_v && (n = wnaf_v[i])) {
            secp256k1_ecmult_table_get_ge(&tmpa, pre_R, n, WINDOW_A);
            secp256k1_gej_add_ge_var(r, r, &tmpa, NULL);
        }
        if (i < bits_u && (n = wnaf_u[i])) {
            secp256k1_ecmult_table_get_ge(&tmpa, pre_P, n, WINDOW_A);
            secp256k1_gej_add_ge_var(r, r, &tmpa, NULL);
        }
        if (i < bits_w0 && (n = wnaf_w0[i])) {
            secp256k1_ecmult_table_get_ge_storage(&tmpa, p521_pre_g, n, WINDOW_G);
            secp256k1_gej_add_ge_var(r, r, &tmpa, NULL);
        }
        if (i < bits_w1 && (n = wnaf_w1[i])) {
            secp256k1_ecmult_table_get_ge_storage(&tmpa, p521_pre_g_261, n, WINDOW_G);
            secp256k1_gej_add_ge_var(r, r, &tmpa, NULL);
        }
    }
}

/* Batch Strauss multi-scalar multiplication in fixed 8-point stack chunks.
 * Note: scratch is accepted for upstream API parity and currently unused;
 * each chunk uses ~45 KB of stack (pre[8][16] + wnafs[8][522]), so callers
 * on severely constrained (< 64 KB) thread stacks should size stacks accordingly. */
static int secp256k1_ecmult_multi_var(const secp256k1_callback *error_callback, secp256k1_scratch *scratch, secp256k1_gej *r, const secp256k1_scalar *inp_g_sc, secp256k1_ecmult_multi_callback cb, void *cbdata, size_t n) {
    size_t i;
    secp256k1_gej acc;

    (void)error_callback;
    (void)scratch;

    if (inp_g_sc != NULL && !secp256k1_scalar_is_zero(inp_g_sc)) {
        secp256k1_ecmult(&acc, NULL, NULL, inp_g_sc);
    } else {
        secp256k1_gej_set_infinity(&acc);
    }

    /* Batch Strauss in fixed stack chunks of up to 8 points for fast MuSig2 keyagg
     * with zero dynamic allocation and zero scratch requirement. */
    i = 0;
    while (i < n) {
        secp256k1_scalar scs[8];
        secp256k1_ge pts[8];
        secp256k1_ge pre[8][ECMULT_TABLE_SIZE_A];
        secp256k1_fe zr[ECMULT_TABLE_SIZE_A];
        secp256k1_fe zs[8], zinvs[8];
        int wnafs[8][P521_WNAF_LEN];
        int wbits[8];
        int active[8];
        int max_bits = 0;
        size_t chunk = (n - i > 8) ? 8 : (n - i);
        size_t k;
        int bit;

        memset(active, 0, sizeof(active));

        for (k = 0; k < chunk; k++) {
            active[k] = 0;
            wbits[k] = 0;
            if (!cb(&scs[k], &pts[k], i + k, cbdata)) {
                return 0;
            }
            if (!secp256k1_scalar_is_zero(&scs[k]) && !pts[k].infinity) {
                secp256k1_gej pj;
                active[k] = 1;
                wbits[k] = secp256k1_ecmult_wnaf(wnafs[k], P521_WNAF_LEN, &scs[k], WINDOW_A);
                if (wbits[k] > max_bits) max_bits = wbits[k];
                secp256k1_gej_set_ge(&pj, &pts[k]);
                secp256k1_ecmult_odd_multiples_table(ECMULT_TABLE_SIZE_A, pre[k], zr, &zs[k], &pj);
                secp256k1_ge_table_set_globalz(ECMULT_TABLE_SIZE_A, pre[k], zr);
            }
        }

        /* Batch invert all active zs[k] with Montgomery's trick (1 fe_inv_var per chunk). */
        {
            secp256k1_fe prefix[8], u;
            int idx[8], count = 0, m;
            for (k = 0; k < chunk; k++) {
                if (active[k]) {
                    idx[count] = (int)k;
                    if (count == 0) {
                        prefix[0] = zs[k];
                    } else {
                        secp256k1_fe_mul(&prefix[count], &prefix[count - 1], &zs[k]);
                    }
                    count++;
                }
            }
            if (count > 0) {
                secp256k1_fe_inv_var(&u, &prefix[count - 1]);
                for (m = count - 1; m > 0; m--) {
                    secp256k1_fe_mul(&zinvs[idx[m]], &prefix[m - 1], &u);
                    secp256k1_fe_mul(&u, &u, &zs[idx[m]]);
                }
                zinvs[idx[0]] = u;
                for (m = 0; m < count; m++) {
                    p521_ecmult_table_apply_zinv(ECMULT_TABLE_SIZE_A, pre[idx[m]], &zinvs[idx[m]]);
                }
            }
        }

        if (max_bits > 0) {
            secp256k1_gej chunk_acc;
            secp256k1_ge tmpa;
            secp256k1_gej_set_infinity(&chunk_acc);
            for (bit = max_bits - 1; bit >= 0; bit--) {
                secp256k1_gej_double_var(&chunk_acc, &chunk_acc, NULL);
                for (k = 0; k < chunk; k++) {
                    int w;
                    if (active[k] && bit < wbits[k] && (w = wnafs[k][bit]) != 0) {
                        secp256k1_ecmult_table_get_ge(&tmpa, pre[k], w, WINDOW_A);
                        secp256k1_gej_add_ge_var(&chunk_acc, &chunk_acc, &tmpa, NULL);
                    }
                }
            }
            secp256k1_gej_add_var(&acc, &acc, &chunk_acc, NULL);
        }
        i += chunk;
    }

    *r = acc;
    return 1;
}

#endif /* SECP256K1_ECMULT_IMPL_H */

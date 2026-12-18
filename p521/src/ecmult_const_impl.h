/***********************************************************************
 * Copyright (c) 2015, 2022 Pieter Wuille, Andrew Poelstra             *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_ECMULT_CONST_IMPL_H
#define SECP256K1_ECMULT_CONST_IMPL_H

#include "scalar.h"
#include "group.h"
#include "ecmult_const.h"
#include "ecmult_impl.h"

/* Constant-time signed-digit fixed-window multiplication (Hamburg 2012):
 * For group size g, l = groups * g >= bitlen(n):
 *   s = (q + (2^l - 1)) / 2 (mod n)
 *   sum_{i=0}^{l-1} (2*s_i - 1) * 2^i = 2*s - (2^l - 1) == q (mod n).
 * Works for all q in [0, n-1] including q == 0, constant-time in q. */
#if defined(EXHAUSTIVE_TEST_ORDER)
#  if EXHAUSTIVE_TEST_ORDER == 61
#    define P521_CONST_GROUP_SIZE 4
#    define P521_CONST_GROUPS 2
#  elif EXHAUSTIVE_TEST_ORDER == 17
#    define P521_CONST_GROUP_SIZE 3
#    define P521_CONST_GROUPS 2
#  elif EXHAUSTIVE_TEST_ORDER == 7
#    define P521_CONST_GROUP_SIZE 2
#    define P521_CONST_GROUPS 2
#  else
#    error "Unknown EXHAUSTIVE_TEST_ORDER"
#  endif
#else
#  define P521_CONST_GROUP_SIZE 5
#  define P521_CONST_GROUPS 105 /* 105 * 5 = 525 >= 521 */
#endif

#define P521_CONST_BITS (P521_CONST_GROUPS * P521_CONST_GROUP_SIZE)
#define P521_CONST_TABLE_SIZE (1 << (P521_CONST_GROUP_SIZE - 1))

static void p521_ecmult_const_table_get(secp256k1_ge *r, const secp256k1_ge *pre, unsigned int bits) {
    unsigned int m;
    volatile unsigned int negative = (bits >> (P521_CONST_GROUP_SIZE - 1)) ^ 1U;
    unsigned int index = ((0U - negative) ^ bits) & (unsigned int)(P521_CONST_TABLE_SIZE - 1);
    secp256k1_fe neg_y;

    VERIFY_CHECK(bits < (1U << P521_CONST_GROUP_SIZE));
    VERIFY_CHECK(index < (unsigned int)P521_CONST_TABLE_SIZE);

    secp256k1_ge_set_xy(r, &pre[0].x, &pre[0].y);
    for (m = 1; m < (unsigned int)P521_CONST_TABLE_SIZE; m++) {
        secp256k1_fe_cmov(&r->x, &pre[m].x, (int)(m == index));
        secp256k1_fe_cmov(&r->y, &pre[m].y, (int)(m == index));
    }
    secp256k1_fe_negate(&neg_y, &r->y, 1);
    secp256k1_fe_cmov(&r->y, &neg_y, (int)negative);
    secp256k1_fe_clear(&neg_y);
}

static void secp256k1_ecmult_const(secp256k1_gej *r, const secp256k1_ge *a, const secp256k1_scalar *q) {
    secp256k1_scalar k_off, s;
    secp256k1_ge pre[P521_CONST_TABLE_SIZE];
    secp256k1_fe zr[P521_CONST_TABLE_SIZE];
    secp256k1_fe globalz, zinv;
    secp256k1_gej aj;
    secp256k1_ge tmp;
    int group, i;

    SECP256K1_GE_VERIFY(a);
    SECP256K1_SCALAR_VERIFY(q);

    if (secp256k1_ge_is_infinity(a)) {
        secp256k1_gej_set_infinity(r);
        return;
    }

    /* Build true-affine odd multiples table [1*a, 3*a, ..., (2^g - 1)*a].
     * Variable time in public base point a; constant time in secret scalar q
     * (uses CT fe_inv and fixed-shape cmov scans so no q-dependent branches occur). */
    secp256k1_gej_set_ge(&aj, a);
    secp256k1_ecmult_odd_multiples_table(P521_CONST_TABLE_SIZE, pre, zr, &globalz, &aj);
    secp256k1_ge_table_set_globalz(P521_CONST_TABLE_SIZE, pre, zr);
    secp256k1_fe_inv(&zinv, &globalz);
    p521_ecmult_table_apply_zinv(P521_CONST_TABLE_SIZE, pre, &zinv);

    /* Compute k_off = 2^P521_CONST_BITS - 1 (mod n), s = (q + k_off) / 2 (mod n). */
    k_off = secp256k1_scalar_one;
    for (i = 0; i < P521_CONST_BITS; i++) {
        secp256k1_scalar_add(&k_off, &k_off, &k_off);
    }
    {
        secp256k1_scalar neg_one;
        secp256k1_scalar_negate(&neg_one, &secp256k1_scalar_one);
        secp256k1_scalar_add(&k_off, &k_off, &neg_one);
    }
    secp256k1_scalar_add(&s, q, &k_off);
    secp256k1_scalar_half(&s, &s);

    /* Process groups from MSB down to LSB. */
    group = P521_CONST_GROUPS - 1;
    {
        unsigned int bits = secp256k1_scalar_get_bits_limb32(&s, (unsigned int)(group * P521_CONST_GROUP_SIZE), P521_CONST_GROUP_SIZE);
        p521_ecmult_const_table_get(&tmp, pre, bits);
        secp256k1_gej_set_ge(r, &tmp);
    }
    while (group-- > 0) {
        unsigned int bits;
        for (i = 0; i < P521_CONST_GROUP_SIZE; i++) {
            secp256k1_gej_double(r, r);
        }
        bits = secp256k1_scalar_get_bits_limb32(&s, (unsigned int)(group * P521_CONST_GROUP_SIZE), P521_CONST_GROUP_SIZE);
        p521_ecmult_const_table_get(&tmp, pre, bits);
        secp256k1_gej_add_ge(r, r, &tmp);
    }

    secp256k1_scalar_clear(&s);
    secp256k1_scalar_clear(&k_off);
    secp256k1_ge_clear(&tmp);
    secp256k1_gej_clear(&aj);
    secp256k1_fe_clear(&globalz);
    secp256k1_fe_clear(&zinv);
    secp256k1_memclear_explicit(pre, sizeof(pre));
    secp256k1_memclear_explicit(zr, sizeof(zr));
}

#endif /* SECP256K1_ECMULT_CONST_IMPL_H */

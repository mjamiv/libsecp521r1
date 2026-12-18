/***********************************************************************
 * Copyright (c) Pieter Wuille, Gregory Maxwell, Peter Dettman         *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_ECMULT_GEN_COMPUTE_TABLE_IMPL_H
#define SECP256K1_ECMULT_GEN_COMPUTE_TABLE_IMPL_H

#include "ecmult_gen_compute_table.h"
#include "group_impl.h"
#include "field_impl.h"
#include "util.h"

/* Compute Mike Hamburg signed-digit multi-comb table for secp256k1_ecmult_gen.
 * table has dimensions [blocks][1 << (teeth - 1)]. */
static void secp256k1_ecmult_gen_compute_table(secp256k1_ge_storage *table, const secp256k1_ge *gen, int blocks, int teeth, int spacing) {
    size_t points = (size_t)1 << (teeth - 1);
    size_t total = (size_t)blocks * points;
    secp256k1_gej *vs;
    secp256k1_ge *va;
    secp256k1_gej g_cur;
    int block, tooth, d;
    size_t i;

    VERIFY_CHECK(teeth >= 1 && teeth <= 8);
    vs = (secp256k1_gej *)checked_malloc(&default_error_callback, total * sizeof(secp256k1_gej));
    va = (secp256k1_ge *)checked_malloc(&default_error_callback, total * sizeof(secp256k1_ge));

    /* Compute half_g = G / 2 = ((n + 1) / 2) * G via scalar_half(1).
     * The signed-digit comb evaluates sum_{i=0}^{COMB_BITS-1} (2*d_i - 1) * 2^(i - 1) * G,
     * so tooth 0 is rooted at G / 2 (matching upstream libsecp256k1). */
    {
        secp256k1_scalar half_one;
        secp256k1_scalar_half(&half_one, &secp256k1_scalar_one);
        secp256k1_gej_set_infinity(&g_cur);
        for (d = P521_SC_BITS - 1; d >= 0; d--) {
            secp256k1_gej_double_var(&g_cur, &g_cur, NULL);
            if (secp256k1_scalar_get_bits_var(&half_one, (unsigned int)d, 1)) {
                secp256k1_gej_add_ge_var(&g_cur, &g_cur, gen, NULL);
            }
        }
    }

    for (block = 0; block < blocks; block++) {
        secp256k1_gej tooth_pts[8];
        secp256k1_gej sum;
        /* tooth_pts[t] = 2^((block*teeth + t) * spacing) * (G/2) */
        for (tooth = 0; tooth < teeth; tooth++) {
            tooth_pts[tooth] = g_cur;
            for (d = 0; d < spacing; d++) {
                secp256k1_gej_double_var(&g_cur, &g_cur, NULL);
            }
        }
        /* Entry idx in [0, 2^(teeth-1) - 1]:
         * top tooth (teeth-1) has sign -1 (matching sign=0 -> unnegated in ecmult_gen);
         * tooth t < teeth-1 has sign +1 if bit t of idx is 1 else -1. */
        for (i = 0; i < points; i++) {
            secp256k1_gej_neg(&sum, &tooth_pts[teeth - 1]);
            for (tooth = 0; tooth < teeth - 1; tooth++) {
                secp256k1_gej term = tooth_pts[tooth];
                if (((i >> tooth) & 1U) == 0) {
                    secp256k1_gej_neg(&term, &term);
                }
                secp256k1_gej_add_var(&sum, &sum, &term, NULL);
            }
            vs[(size_t)block * points + i] = sum;
        }
    }

    secp256k1_ge_set_all_gej_var(va, vs, total);
    for (i = 0; i < total; i++) {
        secp256k1_ge_to_storage(&table[i], &va[i]);
    }
    free(vs);
    free(va);
}

#endif /* SECP256K1_ECMULT_GEN_COMPUTE_TABLE_IMPL_H */

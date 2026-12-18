/***********************************************************************
 * Copyright (c) 2013, 2014, 2017 Pieter Wuille, Andrew Poelstra       *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_ECMULT_H
#define SECP256K1_ECMULT_H

#include "group.h"
#include "scalar.h"
#include "scratch.h"

/* Double multiply: r = na * a + ng * G (variable time). */
static void secp256k1_ecmult(secp256k1_gej *r, const secp256k1_gej *a, const secp256k1_scalar *na, const secp256k1_scalar *ng);

/* Fast 2D Antipa Schnorr verification multiply (variable time, <= 261 doublings):
 * r = v * R + (u_neg ? -u : +u) * P + w * G, where 0 < v < 2^261, 0 <= u < 2^261. */
static void p521_ecmult_verify_antipa(secp256k1_gej *r,
                                      const secp256k1_ge *R, const secp256k1_scalar *v,
                                      const secp256k1_ge *P, const secp256k1_scalar *u, int u_neg,
                                      const secp256k1_scalar *w);

typedef int (secp256k1_ecmult_multi_callback)(secp256k1_scalar *sc, secp256k1_ge *pt, size_t idx, void *data);

/* Multi-multiply: r = inp_g_sc * G + sum_{i=0}^{n-1} sc_i * pt_i (variable time). */
static int secp256k1_ecmult_multi_var(const secp256k1_callback *error_callback, secp256k1_scratch *scratch, secp256k1_gej *r, const secp256k1_scalar *inp_g_sc, secp256k1_ecmult_multi_callback cb, void *cbdata, size_t n);

#endif /* SECP256K1_ECMULT_H */

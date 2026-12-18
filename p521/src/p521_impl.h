/***********************************************************************
 * Copyright (c) 2013-2015 Pieter Wuille                               *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef P521_IMPL_H
#define P521_IMPL_H

#define SECP521R1_BUILD
#define SECP256K1_BUILD

#include "../include/secp521r1.h"
#include "../include/secp521r1_preallocated.h"

#include "assumptions.h"
#include "checkmem.h"
#include "util.h"
#include "field_impl.h"
#include "scalar_impl.h"
#include "group_impl.h"
#include "shake256_impl.h"
#include "sha512_impl.h"
#include "ecmult_impl.h"
#include "ecmult_const_impl.h"
#include "ecmult_gen_impl.h"
#include "eckey_impl.h"
#include "ecdsa_impl.h"
#include "scratch_impl.h"
#include "hsort_impl.h"

#include <stdlib.h>
#include <string.h>

#ifdef SECP256K1_NO_BUILD
# error "secp521r1.c must be compiled directly."
#endif

#define ARG_CHECK(cond) do { \
    if (EXPECT(!(cond), 0)) { \
        secp256k1_callback_call(&ctx->illegal_callback, #cond); \
        return 0; \
    } \
} while (0)

#define ARG_CHECK_VOID(cond) do { \
    if (EXPECT(!(cond), 0)) { \
        secp256k1_callback_call(&ctx->illegal_callback, #cond); \
        return; \
    } \
} while (0)

#define ARG_CHECK_NO_RETURN(cond) do { \
    if (EXPECT(!(cond), 0)) { \
        secp256k1_callback_call(&ctx->illegal_callback, #cond); \
    } \
} while (0)

struct secp521r1_context_struct {
    secp256k1_ecmult_gen_context ecmult_gen_ctx;
    secp256k1_callback illegal_callback;
    secp256k1_callback error_callback;
    int declassify;
};

static const secp521r1_context p521_context_static_ = {
#ifdef EXHAUSTIVE_TEST_ORDER
    { 0, {P521_FE_CONST_ZERO, P521_FE_CONST_ZERO, 0}, P521_FE_CONST_ZERO, 0 },
#else
    { {{0}}, {P521_FE_CONST_ZERO, P521_FE_CONST_ZERO, 0}, P521_FE_CONST_ZERO, 0 },
#endif
    { secp256k1_default_illegal_callback_fn, 0 },
    { secp256k1_default_error_callback_fn, 0 },
    0
};
const secp521r1_context *const secp521r1_context_static = &p521_context_static_;

/* Check that the compiler does not miscompile memcmp (upstream GCC bug 95189).
 * GCC 9.2..9.5, 10.1, 10.2 at -O2/-O3 may stop comparing at the first zero
 * byte of a constant array. */
static int p521_selftest_memcmp(void) {
    char a[] = "\0abc";
    /* volatile is required to trigger the bug. */
    volatile int res = memcmp(a, "\0\0\0\0", 4);
    return res != 0;
}

static int p521_selftest_passes(void) {
    /* GCC memcmp guard + FIPS 180-4 SHA-512("abc") + FIPS 202 SHAKE256("", 32) + generator on-curve. */
    static const unsigned char sha512_abc[64] = {
        0xdd,0xaf,0x35,0xa1,0x93,0x61,0x7a,0xba,0xcc,0x41,0x73,0x49,0xae,0x20,0x41,0x31,
        0x12,0xe6,0xfa,0x4e,0x89,0xa9,0x7e,0xa2,0x0a,0x9e,0xee,0xe6,0x4b,0x55,0xd3,0x9a,
        0x21,0x92,0x99,0x2a,0x27,0x4f,0xc1,0xa8,0x36,0xba,0x3c,0x23,0xa3,0xfe,0xeb,0xbd,
        0x45,0x4d,0x44,0x23,0x64,0x3c,0xe8,0x0e,0x2a,0x9a,0xc9,0x4f,0xa5,0x4c,0xa4,0x9f
    };
    static const unsigned char shake256_empty[32] = {
        0x46,0xb9,0xdd,0x2b,0x0b,0xa8,0x8d,0x13,0x23,0x3b,0x3f,0xeb,0x74,0x3e,0xeb,0x24,
        0x3f,0xcd,0x52,0xea,0x62,0xb8,0x1b,0x82,0xb5,0x0c,0x27,0x64,0x6e,0xd5,0x76,0x2f
    };
    p521_sha512 sh;
    p521_shake256 sk;
    unsigned char out64[64], out32[32];

    if (!p521_selftest_memcmp()) return 0;

    p521_sha512_initialize(&sh);
    p521_sha512_write(&sh, (const unsigned char *)"abc", 3);
    p521_sha512_finalize(&sh, out64);
    if (memcmp(out64, sha512_abc, 64) != 0) return 0;

    p521_shake256_initialize(&sk);
    p521_shake256_finalize(&sk);
    p521_shake256_squeeze(&sk, out32, 32);
    if (memcmp(out32, shake256_empty, 32) != 0) return 0;

    return secp256k1_ge_is_valid_var(&secp256k1_ge_const_g);
}

size_t secp521r1_context_preallocated_size(unsigned int flags) {
    size_t ret = sizeof(secp521r1_context);
    if (EXPECT((flags & SECP521R1_FLAGS_TYPE_MASK) != SECP521R1_FLAGS_TYPE_CONTEXT, 0)) {
        secp256k1_callback_call(&default_illegal_callback, "Invalid flags");
        return 0;
    }
    if (EXPECT(!SECP256K1_CHECKMEM_RUNNING() && (flags & SECP521R1_FLAGS_BIT_CONTEXT_DECLASSIFY), 0)) {
        secp256k1_callback_call(&default_illegal_callback, "Declassify flag requires running with memory checking");
        return 0;
    }
    if (EXPECT(!p521_selftest_passes(), 0)) {
        secp256k1_callback_call(&default_error_callback, "self test failed");
    }
    return ret;
}

size_t secp521r1_context_preallocated_clone_size(const secp521r1_context *ctx) {
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(ctx != secp521r1_context_static);
    return sizeof(secp521r1_context);
}

void secp521r1_selftest(void) {
    if (!p521_selftest_passes()) {
        secp256k1_callback_call(&default_error_callback, "self test failed");
    }
}

secp521r1_context *secp521r1_context_preallocated_create(void *prealloc, unsigned int flags) {
    secp521r1_context *ret;
    if (EXPECT(!p521_selftest_passes(), 0)) {
        secp256k1_callback_call(&default_error_callback, "self test failed");
    }
    if (EXPECT(prealloc == NULL, 0)) {
        secp256k1_callback_call(&default_illegal_callback, "prealloc != NULL");
        return NULL;
    }
    if (EXPECT((flags & SECP521R1_FLAGS_TYPE_MASK) != SECP521R1_FLAGS_TYPE_CONTEXT, 0)) {
        secp256k1_callback_call(&default_illegal_callback, "Invalid flags");
        return NULL;
    }
    if (EXPECT(!SECP256K1_CHECKMEM_RUNNING() && (flags & SECP521R1_FLAGS_BIT_CONTEXT_DECLASSIFY), 0)) {
        secp256k1_callback_call(&default_illegal_callback, "Declassify flag requires running with memory checking");
        return NULL;
    }
    ret = (secp521r1_context *)prealloc;
    ret->illegal_callback = default_illegal_callback;
    ret->error_callback = default_error_callback;
    ret->declassify = !!(flags & SECP521R1_FLAGS_BIT_CONTEXT_DECLASSIFY);
    secp256k1_ecmult_gen_context_build(&ret->ecmult_gen_ctx);
    return ret;
}

secp521r1_context *secp521r1_context_create(unsigned int flags) {
    size_t const prealloc_size = secp521r1_context_preallocated_size(flags);
    secp521r1_context *ctx;
    if (prealloc_size == 0) {
        return NULL;
    }
    ctx = (secp521r1_context *)checked_malloc(&default_error_callback, prealloc_size);
    if (EXPECT(secp521r1_context_preallocated_create(ctx, flags) == NULL, 0)) {
        free(ctx);
        return NULL;
    }
    return ctx;
}

secp521r1_context *secp521r1_context_preallocated_clone(const secp521r1_context *ctx, void *prealloc) {
    secp521r1_context *ret;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(ctx != secp521r1_context_static);
    ARG_CHECK(prealloc != NULL);
    ret = (secp521r1_context *)prealloc;
    *ret = *ctx;
    return ret;
}

secp521r1_context *secp521r1_context_clone(const secp521r1_context *ctx) {
    secp521r1_context *ret;
    size_t prealloc_size;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(ctx != secp521r1_context_static);
    prealloc_size = secp521r1_context_preallocated_clone_size(ctx);
    ret = (secp521r1_context *)checked_malloc(&ctx->error_callback, prealloc_size);
    ret = secp521r1_context_preallocated_clone(ctx, ret);
    return ret;
}

void secp521r1_context_preallocated_destroy(secp521r1_context *ctx) {
    ARG_CHECK_VOID(ctx != secp521r1_context_static);
    if (ctx != NULL) {
        secp256k1_ecmult_gen_context_clear(&ctx->ecmult_gen_ctx);
    }
}

void secp521r1_context_destroy(secp521r1_context *ctx) {
    ARG_CHECK_VOID(ctx != secp521r1_context_static);
    if (ctx != NULL) {
        secp521r1_context_preallocated_destroy(ctx);
        free(ctx);
    }
}

void secp521r1_context_set_illegal_callback(secp521r1_context *ctx, void (*fun)(const char *message, void *data), const void *data) {
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK_VOID(ctx != secp521r1_context_static);
    if (fun == NULL) {
        fun = secp256k1_default_illegal_callback_fn;
    }
    ctx->illegal_callback.fn = fun;
    ctx->illegal_callback.data = data;
}

void secp521r1_context_set_error_callback(secp521r1_context *ctx, void (*fun)(const char *message, void *data), const void *data) {
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK_VOID(ctx != secp521r1_context_static);
    if (fun == NULL) {
        fun = secp256k1_default_error_callback_fn;
    }
    ctx->error_callback.fn = fun;
    ctx->error_callback.data = data;
}

secp521r1_scratch_space *secp521r1_scratch_space_create(const secp521r1_context *ctx, size_t max_size) {
    VERIFY_CHECK(ctx != NULL);
    return secp256k1_scratch_create(&ctx->error_callback, max_size);
}

void secp521r1_scratch_space_destroy(const secp521r1_context *ctx, secp521r1_scratch_space *scratch) {
    VERIFY_CHECK(ctx != NULL);
    secp256k1_scratch_destroy(&ctx->error_callback, scratch);
}

static void secp521r1_declassify(const secp521r1_context *ctx, const void *p, size_t len) {
    if (EXPECT(ctx->declassify, 0)) {
        SECP256K1_CHECKMEM_DEFINE(p, len);
    }
}

/* Load a secp521r1_pubkey into an affine point ge.
 * Rejects uninitialized/zeroed pubkeys via !fe_is_zero(&ge->y) (valid P-521 points
 * ALWAYS have y != 0, whereas x = 0 IS a valid curve point!) and checks curve equation. */
static int secp521r1_pubkey_load(const secp521r1_context *ctx, secp256k1_ge *ge, const secp521r1_pubkey *pubkey) {
    secp256k1_fe x, y;
    if (!secp256k1_fe_set_bytes_limit(&x, pubkey->data) ||
        !secp256k1_fe_set_bytes_limit(&y, pubkey->data + P521_FE_BYTES) ||
        secp256k1_fe_is_zero(&y)) {
        ARG_CHECK(0);
    }
    secp256k1_ge_set_xy(ge, &x, &y);
    ARG_CHECK(secp256k1_ge_is_valid_var(ge));
    return 1;
}

static void secp521r1_pubkey_save(secp521r1_pubkey *pubkey, secp256k1_ge *ge) {
    secp256k1_ge_to_bytes(pubkey->data, ge);
}

int secp521r1_ec_pubkey_parse(const secp521r1_context *ctx, secp521r1_pubkey *pubkey, const unsigned char *input, size_t inputlen) {
    secp256k1_ge Q;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(pubkey != NULL);
    memset(pubkey, 0, sizeof(*pubkey));
    ARG_CHECK(input != NULL);
    if (!secp256k1_eckey_pubkey_parse(&Q, input, inputlen)) {
        return 0;
    }
    secp521r1_pubkey_save(pubkey, &Q);
    secp256k1_ge_clear(&Q);
    return 1;
}

int secp521r1_ec_pubkey_serialize(const secp521r1_context *ctx, unsigned char *output, size_t *outputlen, const secp521r1_pubkey *pubkey, unsigned int flags) {
    secp256k1_ge Q;
    size_t len;
    unsigned int mode;
    int ret = 0;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(outputlen != NULL);
    len = *outputlen;
    *outputlen = 0;
    ARG_CHECK(output != NULL);
    ARG_CHECK(pubkey != NULL);
    ARG_CHECK((flags & SECP521R1_FLAGS_TYPE_MASK) == SECP521R1_FLAGS_TYPE_COMPRESSION);

    if (flags == SECP521R1_EC_PACKED) {
        mode = P521_PUBKEY_MODE_PACKED;
        ARG_CHECK(len >= 66);
    } else if (flags == SECP521R1_EC_COMPRESSED) {
        mode = P521_PUBKEY_MODE_COMPRESSED;
        ARG_CHECK(len >= 67);
    } else if (flags == SECP521R1_EC_UNCOMPRESSED) {
        mode = P521_PUBKEY_MODE_UNCOMPRESSED;
        ARG_CHECK(len >= 133);
    } else {
        ARG_CHECK(0);
    }
    memset(output, 0, len);
    if (secp521r1_pubkey_load(ctx, &Q, pubkey)) {
        ret = secp256k1_eckey_pubkey_serialize(&Q, output, &len, mode);
        if (ret) {
            *outputlen = len;
        }
    }
    return ret;
}

/* Lexicographic comparison on Roasbeef libp521/v4 66-byte packed serialization. */
int secp521r1_ec_pubkey_cmp(const secp521r1_context *ctx, const secp521r1_pubkey *pubkey0, const secp521r1_pubkey *pubkey1) {
    unsigned char out[2][66];
    const secp521r1_pubkey *pk[2];
    int i;

    VERIFY_CHECK(ctx != NULL);
    pk[0] = pubkey0; pk[1] = pubkey1;
    for (i = 0; i < 2; i++) {
        size_t out_size = sizeof(out[i]);
        if (!secp521r1_ec_pubkey_serialize(ctx, out[i], &out_size, pk[i], SECP521R1_EC_PACKED)) {
            /* Zero failed serialization to preserve strict weak ordering even if
             * a custom illegal_callback returns instead of aborting. */
            memset(out[i], 0, sizeof(out[i]));
        }
    }
    return memcmp(out[0], out[1], sizeof(out[0]));
}

static int p521_pubkey_sort_cmp(const void *pk1, const void *pk2, void *ctx) {
    return secp521r1_ec_pubkey_cmp((const secp521r1_context *)ctx,
                                   *(const secp521r1_pubkey *const *)pk1,
                                   *(const secp521r1_pubkey *const *)pk2);
}

int secp521r1_ec_pubkey_sort(const secp521r1_context *ctx, const secp521r1_pubkey **pubkeys, size_t n_pubkeys) {
    size_t i;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(pubkeys != NULL);
    for (i = 0; i < n_pubkeys; i++) {
        ARG_CHECK(pubkeys[i] != NULL);
    }
    secp256k1_hsort(pubkeys, n_pubkeys, sizeof(*pubkeys), p521_pubkey_sort_cmp, (void *)ctx);
    return 1;
}

static void secp521r1_ecdsa_signature_load(const secp521r1_context *ctx, secp256k1_scalar *r, secp256k1_scalar *s, const secp521r1_ecdsa_signature *sig) {
    (void)ctx;
    secp256k1_scalar_set_b66(r, sig->data, NULL);
    secp256k1_scalar_set_b66(s, sig->data + 66, NULL);
}

static void secp521r1_ecdsa_signature_save(secp521r1_ecdsa_signature *sig, const secp256k1_scalar *r, const secp256k1_scalar *s) {
    secp256k1_scalar_get_b66(sig->data, r);
    secp256k1_scalar_get_b66(sig->data + 66, s);
}

int secp521r1_ecdsa_signature_parse_der(const secp521r1_context *ctx, secp521r1_ecdsa_signature *sig, const unsigned char *input, size_t inputlen) {
    secp256k1_scalar r, s;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(sig != NULL);
    ARG_CHECK(input != NULL);
    if (secp256k1_ecdsa_sig_parse(&r, &s, input, inputlen)) {
        secp521r1_ecdsa_signature_save(sig, &r, &s);
        return 1;
    } else {
        memset(sig, 0, sizeof(*sig));
        return 0;
    }
}

int secp521r1_ecdsa_signature_parse_compact(const secp521r1_context *ctx, secp521r1_ecdsa_signature *sig, const unsigned char *input132) {
    secp256k1_scalar r, s;
    int ret = 1;
    int overflow = 0;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(sig != NULL);
    ARG_CHECK(input132 != NULL);

    secp256k1_scalar_set_b66(&r, input132, &overflow);
    ret &= !overflow;
    secp256k1_scalar_set_b66(&s, input132 + 66, &overflow);
    ret &= !overflow;
    if (ret) {
        secp521r1_ecdsa_signature_save(sig, &r, &s);
    } else {
        memset(sig, 0, sizeof(*sig));
    }
    return ret;
}

int secp521r1_ecdsa_signature_serialize_der(const secp521r1_context *ctx, unsigned char *output, size_t *outputlen, const secp521r1_ecdsa_signature *sig) {
    secp256k1_scalar r, s;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(output != NULL);
    ARG_CHECK(outputlen != NULL);
    ARG_CHECK(sig != NULL);
    secp521r1_ecdsa_signature_load(ctx, &r, &s, sig);
    return secp256k1_ecdsa_sig_serialize(output, outputlen, &r, &s);
}

int secp521r1_ecdsa_signature_serialize_compact(const secp521r1_context *ctx, unsigned char *output132, const secp521r1_ecdsa_signature *sig) {
    secp256k1_scalar r, s;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(output132 != NULL);
    ARG_CHECK(sig != NULL);
    secp521r1_ecdsa_signature_load(ctx, &r, &s, sig);
    secp256k1_scalar_get_b66(output132, &r);
    secp256k1_scalar_get_b66(output132 + 66, &s);
    return 1;
}

int secp521r1_ecdsa_signature_normalize(const secp521r1_context *ctx, secp521r1_ecdsa_signature *sigout, const secp521r1_ecdsa_signature *sigin) {
    secp256k1_scalar r, s;
    int ret = 0;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(sigin != NULL);
    secp521r1_ecdsa_signature_load(ctx, &r, &s, sigin);
    ret = secp256k1_scalar_is_high(&s);
    if (sigout != NULL) {
        if (ret) {
            secp256k1_scalar_negate(&s, &s);
        }
        secp521r1_ecdsa_signature_save(sigout, &r, &s);
    }
    return ret;
}

/* Convert 64-byte SHA-512 digest to scalar per FIPS 186-4 / RFC 6979 (512 < 521 -> zero-pad left). */
static void p521_msghash64_to_scalar(secp256k1_scalar *msg, const unsigned char *msghash64) {
    unsigned char buf[66];
    buf[0] = 0;
    buf[1] = 0;
    memcpy(buf + 2, msghash64, 64);
    secp256k1_scalar_set_b66(msg, buf, NULL);
}

int secp521r1_ecdsa_verify(const secp521r1_context *ctx, const secp521r1_ecdsa_signature *sig, const unsigned char *msghash64, const secp521r1_pubkey *pubkey) {
    secp256k1_ge q;
    secp256k1_scalar r, s, m;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(msghash64 != NULL);
    ARG_CHECK(sig != NULL);
    ARG_CHECK(pubkey != NULL);

    p521_msghash64_to_scalar(&m, msghash64);
    secp521r1_ecdsa_signature_load(ctx, &r, &s, sig);
    /* Enforce low-s (matching libsecp256k1 non-malleability). */
    return (!secp256k1_scalar_is_high(&s) &&
            secp521r1_pubkey_load(ctx, &q, pubkey) &&
            secp256k1_ecdsa_sig_verify(&r, &s, &q, &m));
}

/* Exact RFC 6979 HMAC-SHA-512 deterministic nonce generator for P-521 (qlen = 521, hlen = 512). */
static int p521_nonce_function_rfc6979(unsigned char *nonce66, const unsigned char *msg64, const unsigned char *key66, const unsigned char *algo16, void *data, unsigned int counter) {
    unsigned char keydata[66 + 66 + 32 + 16];
    unsigned char T[128];
    p521_rfc6979_hmac_sha512 rng;
    size_t keylen = 132;
    unsigned int i;

    /* int2octets(x) || bits2octets(h1) = key66 || 0x00 0x00 || msg64 */
    memcpy(keydata, key66, 66);
    keydata[66] = 0;
    keydata[67] = 0;
    memcpy(keydata + 68, msg64, 64);
    if (data != NULL) {
        memcpy(keydata + keylen, data, 32);
        keylen += 32;
    }
    if (algo16 != NULL) {
        memcpy(keydata + keylen, algo16, 16);
        keylen += 16;
    }

    p521_rfc6979_hmac_sha512_initialize(&rng, keydata, keylen);
    for (i = 0; ; i++) {
        p521_rfc6979_hmac_sha512_generate(&rng, T, sizeof(T));
        if (i == counter) {
            break;
        }
    }
    p521_rfc6979_hmac_sha512_finalize(&rng);

    /* bits2int(T): take leftmost 521 bits of 1024-bit T -> 66-byte big-endian nonce66. */
    nonce66[0] = (unsigned char)(T[0] >> 7);
    for (i = 1; i < 66; i++) {
        nonce66[i] = (unsigned char)(((T[i - 1] & 0x7fU) << 1) | (T[i] >> 7));
    }

    secp256k1_memclear_explicit(keydata, sizeof(keydata));
    secp256k1_memclear_explicit(T, sizeof(T));
    return 1;
}

const secp521r1_nonce_function secp521r1_nonce_function_rfc6979 = p521_nonce_function_rfc6979;
const secp521r1_nonce_function secp521r1_nonce_function_default = p521_nonce_function_rfc6979;

static int secp521r1_ecdsa_sign_inner(const secp521r1_context *ctx, secp256k1_scalar *r, secp256k1_scalar *s, int *recid, const unsigned char *msg64, const unsigned char *seckey66, secp521r1_nonce_function noncefp, const void *noncedata) {
    secp256k1_scalar sec, non, msg;
    int ret = 0;
    int is_sec_valid;
    unsigned char nonce66[66];
    unsigned int count = 0;

    if (noncefp == NULL) {
        noncefp = secp521r1_nonce_function_default;
    }

    is_sec_valid = secp256k1_scalar_set_b66_seckey(&sec, seckey66);
    /* Fail cleanly if seckey is invalid (constant time in seckey via declassify). */
    secp256k1_scalar_cmov(&sec, &secp256k1_scalar_one, !is_sec_valid);
    p521_msghash64_to_scalar(&msg, msg64);

    while (1) {
        int is_nonce_valid;
        ret = !!noncefp(nonce66, msg64, seckey66, NULL, (void *)noncedata, count);
        if (!ret) break;
        is_nonce_valid = secp256k1_scalar_set_b66_seckey(&non, nonce66);
        secp521r1_declassify(ctx, &is_nonce_valid, sizeof(is_nonce_valid));
        if (is_nonce_valid) {
            ret = secp256k1_ecdsa_sig_sign(&ctx->ecmult_gen_ctx, r, s, &sec, &msg, &non, recid);
            secp521r1_declassify(ctx, &ret, sizeof(ret));
            if (ret) break;
        }
        count++;
    }

    ret &= is_sec_valid;
    secp521r1_declassify(ctx, &ret, sizeof(ret));
    if (!ret) {
        secp256k1_scalar_set_int(r, 0);
        secp256k1_scalar_set_int(s, 0);
        if (recid != NULL) *recid = 0;
    }
    secp256k1_memclear_explicit(nonce66, sizeof(nonce66));
    secp256k1_scalar_clear(&msg);
    secp256k1_scalar_clear(&non);
    secp256k1_scalar_clear(&sec);
    return ret;
}

int secp521r1_ecdsa_sign(const secp521r1_context *ctx, secp521r1_ecdsa_signature *signature, const unsigned char *msghash64, const unsigned char *seckey66, secp521r1_nonce_function noncefp, const void *noncedata) {
    secp256k1_scalar r, s;
    int ret;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(secp256k1_ecmult_gen_context_is_built(&ctx->ecmult_gen_ctx));
    ARG_CHECK(msghash64 != NULL);
    ARG_CHECK(signature != NULL);
    ARG_CHECK(seckey66 != NULL);

    ret = secp521r1_ecdsa_sign_inner(ctx, &r, &s, NULL, msghash64, seckey66, noncefp, noncedata);
    secp521r1_ecdsa_signature_save(signature, &r, &s);
    if (!ret) {
        memset(signature, 0, sizeof(*signature));
    }
    secp256k1_scalar_clear(&r);
    secp256k1_scalar_clear(&s);
    return ret;
}

int secp521r1_ec_seckey_verify(const secp521r1_context *ctx, const unsigned char *seckey66) {
    secp256k1_scalar sec;
    int ret;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(seckey66 != NULL);
    ret = secp256k1_scalar_set_b66_seckey(&sec, seckey66);
    secp256k1_scalar_clear(&sec);
    return ret;
}

static int secp521r1_ec_pubkey_create_helper(const secp256k1_ecmult_gen_context *ecmult_gen_ctx, secp256k1_scalar *seckey_scalar, secp256k1_ge *p, const unsigned char *seckey66) {
    secp256k1_gej pj;
    int ret;
    ret = secp256k1_scalar_set_b66_seckey(seckey_scalar, seckey66);
    secp256k1_scalar_cmov(seckey_scalar, &secp256k1_scalar_one, !ret);
    secp256k1_ecmult_gen(ecmult_gen_ctx, &pj, seckey_scalar);
    secp256k1_ge_set_gej(p, &pj);
    secp256k1_gej_clear(&pj);
    return ret;
}

int secp521r1_ec_pubkey_create(const secp521r1_context *ctx, secp521r1_pubkey *pubkey, const unsigned char *seckey66) {
    secp256k1_ge p;
    secp256k1_scalar seckey_scalar;
    int ret = 0;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(pubkey != NULL);
    memset(pubkey, 0, sizeof(*pubkey));
    ARG_CHECK(secp256k1_ecmult_gen_context_is_built(&ctx->ecmult_gen_ctx));
    ARG_CHECK(seckey66 != NULL);

    ret = secp521r1_ec_pubkey_create_helper(&ctx->ecmult_gen_ctx, &seckey_scalar, &p, seckey66);
    secp521r1_pubkey_save(pubkey, &p);
    secp256k1_memczero(pubkey, sizeof(*pubkey), !ret);
    secp256k1_scalar_clear(&seckey_scalar);
    secp256k1_ge_clear(&p);
    return ret;
}

int secp521r1_ec_seckey_negate(const secp521r1_context *ctx, unsigned char *seckey66) {
    secp256k1_scalar sec;
    int ret = 0;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(seckey66 != NULL);

    ret = secp256k1_scalar_set_b66_seckey(&sec, seckey66);
    secp256k1_scalar_cmov(&sec, &secp256k1_scalar_zero, !ret);
    secp256k1_scalar_negate(&sec, &sec);
    secp256k1_scalar_get_b66(seckey66, &sec);
    secp256k1_scalar_clear(&sec);
    return ret;
}

int secp521r1_ec_pubkey_negate(const secp521r1_context *ctx, secp521r1_pubkey *pubkey) {
    int ret = 0;
    secp256k1_ge p;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(pubkey != NULL);

    ret = secp521r1_pubkey_load(ctx, &p, pubkey);
    memset(pubkey, 0, sizeof(*pubkey));
    if (ret) {
        secp256k1_ge_neg(&p, &p);
        secp521r1_pubkey_save(pubkey, &p);
    }
    return ret;
}

static int secp521r1_ec_seckey_tweak_add_helper(secp256k1_scalar *sec, const unsigned char *tweak66) {
    secp256k1_scalar term;
    int overflow = 0;
    int ret = 0;
    secp256k1_scalar_set_b66(&term, tweak66, &overflow);
    ret = (int)(!overflow) & secp256k1_eckey_privkey_tweak_add(sec, &term);
    secp256k1_scalar_clear(&term);
    return ret;
}

int secp521r1_ec_seckey_tweak_add(const secp521r1_context *ctx, unsigned char *seckey66, const unsigned char *tweak66) {
    secp256k1_scalar sec;
    int ret = 0;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(seckey66 != NULL);
    ARG_CHECK(tweak66 != NULL);

    ret = secp256k1_scalar_set_b66_seckey(&sec, seckey66);
    ret &= secp521r1_ec_seckey_tweak_add_helper(&sec, tweak66);
    secp256k1_scalar_cmov(&sec, &secp256k1_scalar_zero, !ret);
    secp256k1_scalar_get_b66(seckey66, &sec);
    secp256k1_scalar_clear(&sec);
    return ret;
}

static int secp521r1_ec_pubkey_tweak_add_helper(secp256k1_ge *p, const unsigned char *tweak66) {
    secp256k1_scalar term;
    int overflow = 0;
    int ret;
    secp256k1_scalar_set_b66(&term, tweak66, &overflow);
    ret = !overflow && secp256k1_eckey_pubkey_tweak_add(p, &term);
    secp256k1_scalar_clear(&term);
    return ret;
}

int secp521r1_ec_pubkey_tweak_add(const secp521r1_context *ctx, secp521r1_pubkey *pubkey, const unsigned char *tweak66) {
    secp256k1_ge p;
    int ret = 0;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(pubkey != NULL);
    ARG_CHECK(tweak66 != NULL);

    ret = secp521r1_pubkey_load(ctx, &p, pubkey);
    memset(pubkey, 0, sizeof(*pubkey));
    ret = ret && secp521r1_ec_pubkey_tweak_add_helper(&p, tweak66);
    if (ret) {
        secp521r1_pubkey_save(pubkey, &p);
    }
    return ret;
}

int secp521r1_ec_seckey_tweak_mul(const secp521r1_context *ctx, unsigned char *seckey66, const unsigned char *tweak66) {
    secp256k1_scalar factor, sec;
    int ret = 0;
    int overflow = 0;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(seckey66 != NULL);
    ARG_CHECK(tweak66 != NULL);

    secp256k1_scalar_set_b66(&factor, tweak66, &overflow);
    ret = secp256k1_scalar_set_b66_seckey(&sec, seckey66);
    ret &= (int)(!overflow) & secp256k1_eckey_privkey_tweak_mul(&sec, &factor);
    secp256k1_scalar_cmov(&sec, &secp256k1_scalar_zero, !ret);
    secp256k1_scalar_get_b66(seckey66, &sec);
    secp256k1_scalar_clear(&sec);
    secp256k1_scalar_clear(&factor);
    return ret;
}

int secp521r1_ec_pubkey_tweak_mul(const secp521r1_context *ctx, secp521r1_pubkey *pubkey, const unsigned char *tweak66) {
    secp256k1_ge p;
    secp256k1_scalar factor;
    int ret = 0;
    int overflow = 0;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(pubkey != NULL);
    ARG_CHECK(tweak66 != NULL);

    secp256k1_scalar_set_b66(&factor, tweak66, &overflow);
    ret = !overflow && secp521r1_pubkey_load(ctx, &p, pubkey);
    memset(pubkey, 0, sizeof(*pubkey));
    if (ret) {
        if (secp256k1_eckey_pubkey_tweak_mul(&p, &factor)) {
            secp521r1_pubkey_save(pubkey, &p);
        } else {
            ret = 0;
        }
    }
    secp256k1_scalar_clear(&factor);
    return ret;
}

int secp521r1_context_randomize(secp521r1_context *ctx, const unsigned char *seed32) {
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(ctx != secp521r1_context_static);
    if (secp256k1_ecmult_gen_context_is_built(&ctx->ecmult_gen_ctx)) {
        secp256k1_ecmult_gen_blind(&ctx->ecmult_gen_ctx, seed32);
    }
    return 1;
}

int secp521r1_ec_pubkey_combine(const secp521r1_context *ctx, secp521r1_pubkey *pubnonce, const secp521r1_pubkey *const *pubnonces, size_t n) {
    size_t i;
    secp256k1_gej Qj;
    secp256k1_ge Q;

    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(pubnonce != NULL);
    memset(pubnonce, 0, sizeof(*pubnonce));
    ARG_CHECK(n >= 1);
    ARG_CHECK(pubnonces != NULL);

    secp256k1_gej_set_infinity(&Qj);
    for (i = 0; i < n; i++) {
        ARG_CHECK(pubnonces[i] != NULL);
        if (!secp521r1_pubkey_load(ctx, &Q, pubnonces[i])) {
            return 0;
        }
        secp256k1_gej_add_ge_var(&Qj, &Qj, &Q, NULL);
    }
    if (secp256k1_gej_is_infinity(&Qj)) {
        return 0;
    }
    secp256k1_ge_set_gej(&Q, &Qj);
    secp521r1_pubkey_save(pubnonce, &Q);
    return 1;
}

int secp521r1_tagged_shake256(const secp521r1_context *ctx, unsigned char *out, size_t outlen, const unsigned char *tag, size_t taglen, const unsigned char *msg, size_t msglen) {
    p521_shake256 st;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(out != NULL || outlen == 0);
    ARG_CHECK(tag != NULL || taglen == 0);
    ARG_CHECK(msg != NULL || msglen == 0);

    p521_shake256_v4_init(&st, (const char *)tag, taglen, (uint64_t)outlen);
    p521_shake256_v4_write_frame(&st, msg, msglen);
    p521_shake256_v4_finish(&st, out, outlen);
    return 1;
}

int secp521r1_sha512(const secp521r1_context *ctx, unsigned char *out64, const unsigned char *msg, size_t msglen) {
    p521_sha512 st;
    VERIFY_CHECK(ctx != NULL);
    ARG_CHECK(out64 != NULL);
    ARG_CHECK(msg != NULL || msglen == 0);

    p521_sha512_initialize(&st);
    if (msglen > 0) {
        p521_sha512_write(&st, msg, msglen);
    }
    p521_sha512_finalize(&st, out64);
    p521_sha512_clear(&st);
    return 1;
}

#ifdef ENABLE_MODULE_ECDH
# include "modules/ecdh/main_impl.h"
#endif

#ifdef ENABLE_MODULE_RECOVERY
# include "modules/recovery/main_impl.h"
#endif

#ifdef ENABLE_MODULE_EXTRAKEYS
# include "modules/extrakeys/main_impl.h"
#endif

#ifdef ENABLE_MODULE_HD
# include "modules/hd/main_impl.h"
#endif

#ifdef ENABLE_MODULE_SCHNORRSIG
# include "modules/schnorrsig/main_impl.h"
#endif

#ifdef ENABLE_MODULE_MUSIG
# include "modules/musig/main_impl.h"
#endif

#ifdef ENABLE_MODULE_SILENTPAYMENTS
# include "modules/silentpayments/main_impl.h"
#endif

#ifdef ENABLE_MODULE_ELLSQ
# include "modules/ellsq/main_impl.h"
#endif

#endif /* P521_IMPL_H */

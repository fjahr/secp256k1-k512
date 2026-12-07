/***********************************************************************
 * Copyright (c) 2014 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_HASH_H
#define SECP256K1_HASH_H

#include <stdlib.h>
#include <stdint.h>

#include "../include/secp256k1.h"

typedef struct {
    secp256k1_sha256_compression_function fn_sha256_compression;
} secp256k1_hash_ctx;

static void secp256k1_hash_ctx_init(secp256k1_hash_ctx *hash_ctx);

typedef struct {
    uint32_t s[8];
    unsigned char buf[64];
    uint64_t bytes;
} secp256k1_sha256;

static void secp256k1_sha256_initialize(secp256k1_sha256 *hash);
/* Initialize a SHA256 hash state with a precomputed midstate.
 * The byte counter must be a multiple of 64, i.e., there must be no unwritten
 * bytes in the buffer. */
static void secp256k1_sha256_initialize_midstate(secp256k1_sha256 *hash, uint64_t bytes, const uint32_t state[8]);
static void secp256k1_sha256_write(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha256 *hash, const unsigned char *data, size_t size);
static void secp256k1_sha256_finalize(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha256 *hash, unsigned char *out32);
static void secp256k1_sha256_clear(secp256k1_sha256 *hash);

typedef struct {
    secp256k1_sha256 inner, outer;
} secp256k1_hmac_sha256;

static void secp256k1_hmac_sha256_initialize(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha256 *hash, const unsigned char *key, size_t size);
static void secp256k1_hmac_sha256_write(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha256 *hash, const unsigned char *data, size_t size);
static void secp256k1_hmac_sha256_finalize(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha256 *hash, unsigned char *out32);
static void secp256k1_hmac_sha256_clear(secp256k1_hmac_sha256 *hash);

typedef struct {
    unsigned char v[32];
    unsigned char k[32];
    int retry;
} secp256k1_rfc6979_hmac_sha256;

static void secp256k1_rfc6979_hmac_sha256_initialize(const secp256k1_hash_ctx *hash_ctx, secp256k1_rfc6979_hmac_sha256 *rng, const unsigned char *key, size_t keylen);
static void secp256k1_rfc6979_hmac_sha256_generate(const secp256k1_hash_ctx *hash_ctx, secp256k1_rfc6979_hmac_sha256 *rng, unsigned char *out, size_t outlen);
static void secp256k1_rfc6979_hmac_sha256_finalize(secp256k1_rfc6979_hmac_sha256 *rng);
static void secp256k1_rfc6979_hmac_sha256_clear(secp256k1_rfc6979_hmac_sha256 *rng);

/* The hash function whose output is as long as a scalar, which is SHA-256 for
 * secp256k1 and SHA-512 for the 512-bit curve. Code that turns hashes into
 * scalars uses the names below, so that the function can depend on the curve. */
#if SECP256K1_CURVE_BITS == 512
#include "hash_k512.h"
#define SECP256K1_CURVEHASH_BYTES 64
#define SECP256K1_CURVEHASH_BLOCK_BYTES 128
typedef secp256k1_sha512 secp256k1_curvehash;
typedef secp256k1_hmac_sha512 secp256k1_hmac_curvehash;
typedef secp256k1_rfc6979_hmac_sha512 secp256k1_rfc6979_hmac_curvehash;
#define secp256k1_curvehash_initialize secp256k1_sha512_initialize
#define secp256k1_curvehash_write secp256k1_sha512_write
#define secp256k1_curvehash_finalize secp256k1_sha512_finalize
#define secp256k1_curvehash_initialize_tagged secp256k1_sha512_initialize_tagged
#define secp256k1_curvehash_clear secp256k1_sha512_clear
#define secp256k1_hmac_curvehash_initialize secp256k1_hmac_sha512_initialize
#define secp256k1_hmac_curvehash_write secp256k1_hmac_sha512_write
#define secp256k1_hmac_curvehash_finalize secp256k1_hmac_sha512_finalize
#define secp256k1_hmac_curvehash_clear secp256k1_hmac_sha512_clear
#define secp256k1_rfc6979_hmac_curvehash_initialize secp256k1_rfc6979_hmac_sha512_initialize
#define secp256k1_rfc6979_hmac_curvehash_generate secp256k1_rfc6979_hmac_sha512_generate
#define secp256k1_rfc6979_hmac_curvehash_finalize secp256k1_rfc6979_hmac_sha512_finalize
#define secp256k1_rfc6979_hmac_curvehash_clear secp256k1_rfc6979_hmac_sha512_clear
#else
#define SECP256K1_CURVEHASH_BYTES 32
#define SECP256K1_CURVEHASH_BLOCK_BYTES 64
typedef secp256k1_sha256 secp256k1_curvehash;
typedef secp256k1_hmac_sha256 secp256k1_hmac_curvehash;
typedef secp256k1_rfc6979_hmac_sha256 secp256k1_rfc6979_hmac_curvehash;
#define secp256k1_curvehash_initialize secp256k1_sha256_initialize
#define secp256k1_curvehash_write secp256k1_sha256_write
#define secp256k1_curvehash_finalize secp256k1_sha256_finalize
#define secp256k1_curvehash_initialize_tagged secp256k1_sha256_initialize_tagged
#define secp256k1_curvehash_clear secp256k1_sha256_clear
#define secp256k1_hmac_curvehash_initialize secp256k1_hmac_sha256_initialize
#define secp256k1_hmac_curvehash_write secp256k1_hmac_sha256_write
#define secp256k1_hmac_curvehash_finalize secp256k1_hmac_sha256_finalize
#define secp256k1_hmac_curvehash_clear secp256k1_hmac_sha256_clear
#define secp256k1_rfc6979_hmac_curvehash_initialize secp256k1_rfc6979_hmac_sha256_initialize
#define secp256k1_rfc6979_hmac_curvehash_generate secp256k1_rfc6979_hmac_sha256_generate
#define secp256k1_rfc6979_hmac_curvehash_finalize secp256k1_rfc6979_hmac_sha256_finalize
#define secp256k1_rfc6979_hmac_curvehash_clear secp256k1_rfc6979_hmac_sha256_clear
#endif

#endif /* SECP256K1_HASH_H */

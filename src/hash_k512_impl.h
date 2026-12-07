/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_HASH_K512_IMPL_H
#define SECP256K1_HASH_K512_IMPL_H

#include "hash_k512.h"
#include "util.h"

#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/* SHA-512 as specified in FIPS 180-4. The HMAC and RFC 6979 code is the code of
 * hash_impl.h with a block size of 128 and an output size of 64 bytes. */

#define SHA512_ROTR(x, n) ((x) >> (n) | (x) << (64 - (n)))
#define SHA512_CH(x, y, z) ((z) ^ ((x) & ((y) ^ (z))))
#define SHA512_MAJ(x, y, z) (((x) & (y)) | ((z) & ((x) | (y))))
#define SHA512_BIG_SIGMA0(x) (SHA512_ROTR(x, 28) ^ SHA512_ROTR(x, 34) ^ SHA512_ROTR(x, 39))
#define SHA512_BIG_SIGMA1(x) (SHA512_ROTR(x, 14) ^ SHA512_ROTR(x, 18) ^ SHA512_ROTR(x, 41))
#define SHA512_SMALL_SIGMA0(x) (SHA512_ROTR(x, 1) ^ SHA512_ROTR(x, 8) ^ ((x) >> 7))
#define SHA512_SMALL_SIGMA1(x) (SHA512_ROTR(x, 19) ^ SHA512_ROTR(x, 61) ^ ((x) >> 6))

static void secp256k1_sha512_initialize(secp256k1_sha512 *hash) {
    hash->s[0] = 0x6a09e667f3bcc908ULL;
    hash->s[1] = 0xbb67ae8584caa73bULL;
    hash->s[2] = 0x3c6ef372fe94f82bULL;
    hash->s[3] = 0xa54ff53a5f1d36f1ULL;
    hash->s[4] = 0x510e527fade682d1ULL;
    hash->s[5] = 0x9b05688c2b3e6c1fULL;
    hash->s[6] = 0x1f83d9abfb41bd6bULL;
    hash->s[7] = 0x5be0cd19137e2179ULL;
    hash->bytes = 0;
}

/** Perform one SHA-512 transformation, processing 16 big endian 64-bit words. */
static void secp256k1_sha512_transform(uint64_t *s, const unsigned char *buf) {
    static const uint64_t K[80] = {
        0x428a2f98d728ae22ULL, 0x7137449123ef65cdULL, 0xb5c0fbcfec4d3b2fULL, 0xe9b5dba58189dbbcULL,
        0x3956c25bf348b538ULL, 0x59f111f1b605d019ULL, 0x923f82a4af194f9bULL, 0xab1c5ed5da6d8118ULL,
        0xd807aa98a3030242ULL, 0x12835b0145706fbeULL, 0x243185be4ee4b28cULL, 0x550c7dc3d5ffb4e2ULL,
        0x72be5d74f27b896fULL, 0x80deb1fe3b1696b1ULL, 0x9bdc06a725c71235ULL, 0xc19bf174cf692694ULL,
        0xe49b69c19ef14ad2ULL, 0xefbe4786384f25e3ULL, 0x0fc19dc68b8cd5b5ULL, 0x240ca1cc77ac9c65ULL,
        0x2de92c6f592b0275ULL, 0x4a7484aa6ea6e483ULL, 0x5cb0a9dcbd41fbd4ULL, 0x76f988da831153b5ULL,
        0x983e5152ee66dfabULL, 0xa831c66d2db43210ULL, 0xb00327c898fb213fULL, 0xbf597fc7beef0ee4ULL,
        0xc6e00bf33da88fc2ULL, 0xd5a79147930aa725ULL, 0x06ca6351e003826fULL, 0x142929670a0e6e70ULL,
        0x27b70a8546d22ffcULL, 0x2e1b21385c26c926ULL, 0x4d2c6dfc5ac42aedULL, 0x53380d139d95b3dfULL,
        0x650a73548baf63deULL, 0x766a0abb3c77b2a8ULL, 0x81c2c92e47edaee6ULL, 0x92722c851482353bULL,
        0xa2bfe8a14cf10364ULL, 0xa81a664bbc423001ULL, 0xc24b8b70d0f89791ULL, 0xc76c51a30654be30ULL,
        0xd192e819d6ef5218ULL, 0xd69906245565a910ULL, 0xf40e35855771202aULL, 0x106aa07032bbd1b8ULL,
        0x19a4c116b8d2d0c8ULL, 0x1e376c085141ab53ULL, 0x2748774cdf8eeb99ULL, 0x34b0bcb5e19b48a8ULL,
        0x391c0cb3c5c95a63ULL, 0x4ed8aa4ae3418acbULL, 0x5b9cca4f7763e373ULL, 0x682e6ff3d6b2b8a3ULL,
        0x748f82ee5defb2fcULL, 0x78a5636f43172f60ULL, 0x84c87814a1f0ab72ULL, 0x8cc702081a6439ecULL,
        0x90befffa23631e28ULL, 0xa4506cebde82bde9ULL, 0xbef9a3f7b2c67915ULL, 0xc67178f2e372532bULL,
        0xca273eceea26619cULL, 0xd186b8c721c0c207ULL, 0xeada7dd6cde0eb1eULL, 0xf57d4f7fee6ed178ULL,
        0x06f067aa72176fbaULL, 0x0a637dc5a2c898a6ULL, 0x113f9804bef90daeULL, 0x1b710b35131c471bULL,
        0x28db77f523047d84ULL, 0x32caab7b40c72493ULL, 0x3c9ebe0a15c9bebcULL, 0x431d67c49c100d4cULL,
        0x4cc5d4becb3e42b6ULL, 0x597f299cfc657e2aULL, 0x5fcb6fab3ad6faecULL, 0x6c44198c4a475817ULL
    };
    uint64_t a = s[0], b = s[1], c = s[2], d = s[3], e = s[4], f = s[5], g = s[6], h = s[7];
    uint64_t w[16];
    int i;

    for (i = 0; i < 80; i++) {
        uint64_t t1, t2;
        if (i < 16) {
            w[i] = secp256k1_read_be64(&buf[8 * i]);
        } else {
            w[i & 15] += SHA512_SMALL_SIGMA1(w[(i - 2) & 15]) + w[(i - 7) & 15] + SHA512_SMALL_SIGMA0(w[(i - 15) & 15]);
        }
        t1 = h + SHA512_BIG_SIGMA1(e) + SHA512_CH(e, f, g) + K[i] + w[i & 15];
        t2 = SHA512_BIG_SIGMA0(a) + SHA512_MAJ(a, b, c);
        h = g;
        g = f;
        f = e;
        e = d + t1;
        d = c;
        c = b;
        b = a;
        a = t1 + t2;
    }

    s[0] += a;
    s[1] += b;
    s[2] += c;
    s[3] += d;
    s[4] += e;
    s[5] += f;
    s[6] += g;
    s[7] += h;
}

static void secp256k1_sha512_write(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha512 *hash, const unsigned char *data, size_t len) {
    size_t chunk_len;
    size_t bufsize = hash->bytes & 0x7F;
    (void)hash_ctx;
    hash->bytes += len;
    VERIFY_CHECK(hash->bytes >= len);

    /* If we exceed the 128-byte block size with this input, process it and wipe the buffer */
    chunk_len = 128 - bufsize;
    if (bufsize && len >= chunk_len) {
        memcpy(hash->buf + bufsize, data, chunk_len);
        data += chunk_len;
        len -= chunk_len;
        secp256k1_sha512_transform(hash->s, hash->buf);
        bufsize = 0;
    }

    /* If we still have data to process, invoke compression directly on the input */
    while (len >= 128) {
        secp256k1_sha512_transform(hash->s, data);
        data += 128;
        len -= 128;
    }

    /* Fill the buffer with what remains */
    if (len) {
        memcpy(hash->buf + bufsize, data, len);
    }
}

static void secp256k1_sha512_finalize(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha512 *hash, unsigned char *out64) {
    static const unsigned char pad[128] = {0x80};
    unsigned char sizedesc[16];
    int i;
    /* The message length in bits is written as a 128-bit number. The byte counter has 64 bits. */
    secp256k1_write_be64(&sizedesc[0], hash->bytes >> 61);
    secp256k1_write_be64(&sizedesc[8], hash->bytes << 3);
    secp256k1_sha512_write(hash_ctx, hash, pad, 1 + ((239 - (hash->bytes % 128)) % 128));
    secp256k1_sha512_write(hash_ctx, hash, sizedesc, 16);
    for (i = 0; i < 8; i++) {
        secp256k1_write_be64(&out64[8*i], hash->s[i]);
    }
    for (i = 0; i < 8; i++) {
        hash->s[i] = 0;
    }
}

static void secp256k1_sha512_initialize_tagged(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha512 *hash, const unsigned char *tag, size_t taglen) {
    unsigned char buf[64];
    secp256k1_sha512_initialize(hash);
    secp256k1_sha512_write(hash_ctx, hash, tag, taglen);
    secp256k1_sha512_finalize(hash_ctx, hash, buf);

    secp256k1_sha512_initialize(hash);
    secp256k1_sha512_write(hash_ctx, hash, buf, 64);
    secp256k1_sha512_write(hash_ctx, hash, buf, 64);
}

static void secp256k1_sha512_clear(secp256k1_sha512 *hash) {
    secp256k1_memclear_explicit(hash, sizeof(*hash));
}

static void secp256k1_hmac_sha512_initialize(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha512 *hash, const unsigned char *key, size_t keylen) {
    size_t n;
    unsigned char rkey[128];
    if (keylen <= sizeof(rkey)) {
        memcpy(rkey, key, keylen);
        memset(rkey + keylen, 0, sizeof(rkey) - keylen);
    } else {
        secp256k1_sha512 sha512;
        secp256k1_sha512_initialize(&sha512);
        secp256k1_sha512_write(hash_ctx, &sha512, key, keylen);
        secp256k1_sha512_finalize(hash_ctx, &sha512, rkey);
        memset(rkey + 64, 0, 64);
    }

    secp256k1_sha512_initialize(&hash->outer);
    for (n = 0; n < sizeof(rkey); n++) {
        rkey[n] ^= 0x5c;
    }
    secp256k1_sha512_write(hash_ctx, &hash->outer, rkey, sizeof(rkey));

    secp256k1_sha512_initialize(&hash->inner);
    for (n = 0; n < sizeof(rkey); n++) {
        rkey[n] ^= 0x5c ^ 0x36;
    }
    secp256k1_sha512_write(hash_ctx, &hash->inner, rkey, sizeof(rkey));
    secp256k1_memclear_explicit(rkey, sizeof(rkey));
}

static void secp256k1_hmac_sha512_write(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha512 *hash, const unsigned char *data, size_t size) {
    secp256k1_sha512_write(hash_ctx, &hash->inner, data, size);
}

static void secp256k1_hmac_sha512_finalize(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha512 *hash, unsigned char *out64) {
    unsigned char temp[64];
    secp256k1_sha512_finalize(hash_ctx, &hash->inner, temp);
    secp256k1_sha512_write(hash_ctx, &hash->outer, temp, 64);
    secp256k1_memclear_explicit(temp, sizeof(temp));
    secp256k1_sha512_finalize(hash_ctx, &hash->outer, out64);
}

static void secp256k1_hmac_sha512_clear(secp256k1_hmac_sha512 *hash) {
    secp256k1_memclear_explicit(hash, sizeof(*hash));
}

static void secp256k1_rfc6979_hmac_sha512_initialize(const secp256k1_hash_ctx *hash_ctx, secp256k1_rfc6979_hmac_sha512 *rng, const unsigned char *key, size_t keylen) {
    secp256k1_hmac_sha512 hmac;
    static const unsigned char zero[1] = {0x00};
    static const unsigned char one[1] = {0x01};

    memset(rng->v, 0x01, 64); /* RFC6979 3.2.b. */
    memset(rng->k, 0x00, 64); /* RFC6979 3.2.c. */

    /* RFC6979 3.2.d. */
    secp256k1_hmac_sha512_initialize(hash_ctx, &hmac, rng->k, 64);
    secp256k1_hmac_sha512_write(hash_ctx, &hmac, rng->v, 64);
    secp256k1_hmac_sha512_write(hash_ctx, &hmac, zero, 1);
    secp256k1_hmac_sha512_write(hash_ctx, &hmac, key, keylen);
    secp256k1_hmac_sha512_finalize(hash_ctx, &hmac, rng->k);
    secp256k1_hmac_sha512_initialize(hash_ctx, &hmac, rng->k, 64);
    secp256k1_hmac_sha512_write(hash_ctx, &hmac, rng->v, 64);
    secp256k1_hmac_sha512_finalize(hash_ctx, &hmac, rng->v);

    /* RFC6979 3.2.f. */
    secp256k1_hmac_sha512_initialize(hash_ctx, &hmac, rng->k, 64);
    secp256k1_hmac_sha512_write(hash_ctx, &hmac, rng->v, 64);
    secp256k1_hmac_sha512_write(hash_ctx, &hmac, one, 1);
    secp256k1_hmac_sha512_write(hash_ctx, &hmac, key, keylen);
    secp256k1_hmac_sha512_finalize(hash_ctx, &hmac, rng->k);
    secp256k1_hmac_sha512_initialize(hash_ctx, &hmac, rng->k, 64);
    secp256k1_hmac_sha512_write(hash_ctx, &hmac, rng->v, 64);
    secp256k1_hmac_sha512_finalize(hash_ctx, &hmac, rng->v);
    rng->retry = 0;
}

static void secp256k1_rfc6979_hmac_sha512_generate(const secp256k1_hash_ctx *hash_ctx, secp256k1_rfc6979_hmac_sha512 *rng, unsigned char *out, size_t outlen) {
    /* RFC6979 3.2.h. */
    static const unsigned char zero[1] = {0x00};
    if (rng->retry) {
        secp256k1_hmac_sha512 hmac;
        secp256k1_hmac_sha512_initialize(hash_ctx, &hmac, rng->k, 64);
        secp256k1_hmac_sha512_write(hash_ctx, &hmac, rng->v, 64);
        secp256k1_hmac_sha512_write(hash_ctx, &hmac, zero, 1);
        secp256k1_hmac_sha512_finalize(hash_ctx, &hmac, rng->k);
        secp256k1_hmac_sha512_initialize(hash_ctx, &hmac, rng->k, 64);
        secp256k1_hmac_sha512_write(hash_ctx, &hmac, rng->v, 64);
        secp256k1_hmac_sha512_finalize(hash_ctx, &hmac, rng->v);
    }

    while (outlen > 0) {
        secp256k1_hmac_sha512 hmac;
        size_t now = outlen;
        secp256k1_hmac_sha512_initialize(hash_ctx, &hmac, rng->k, 64);
        secp256k1_hmac_sha512_write(hash_ctx, &hmac, rng->v, 64);
        secp256k1_hmac_sha512_finalize(hash_ctx, &hmac, rng->v);
        if (now > 64) {
            now = 64;
        }
        memcpy(out, rng->v, now);
        out += now;
        outlen -= now;
    }

    rng->retry = 1;
}

static void secp256k1_rfc6979_hmac_sha512_finalize(secp256k1_rfc6979_hmac_sha512 *rng) {
    (void) rng;
}

static void secp256k1_rfc6979_hmac_sha512_clear(secp256k1_rfc6979_hmac_sha512 *rng) {
    secp256k1_memclear_explicit(rng, sizeof(*rng));
}

#undef SHA512_SMALL_SIGMA1
#undef SHA512_SMALL_SIGMA0
#undef SHA512_BIG_SIGMA1
#undef SHA512_BIG_SIGMA0
#undef SHA512_MAJ
#undef SHA512_CH
#undef SHA512_ROTR

#endif /* SECP256K1_HASH_K512_IMPL_H */

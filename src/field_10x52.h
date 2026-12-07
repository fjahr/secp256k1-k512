/***********************************************************************
 * Copyright (c) 2013, 2014 Pieter Wuille                              *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_10X52_REPR_H
#define SECP256K1_FIELD_10X52_REPR_H

#include <stdint.h>

/** This field implementation represents the value as 10 uint64_t limbs in base
 *  2^52. It is the code of field_5x52.h with twice the limbs, for a 512-bit field. */
typedef struct {
   /* A field element f represents the sum(i=0..9, f.n[i] << (i*52)) mod p,
    * where p is the field modulus, 2^512 - 314258493.
    *
    * The individual limbs f.n[i] can exceed 2^52; the field's magnitude roughly
    * corresponds to how much excess is allowed. The value
    * sum(i=0..9, f.n[i] << (i*52)) may exceed p, unless the field element is
    * normalized. */
    uint64_t n[10];
    /*
     * Magnitude m requires:
     *     n[i] <= 2 * m * (2^52 - 1) for i=0..8
     *     n[9] <= 2 * m * (2^44 - 1)
     *
     * Normalized requires:
     *     n[i] <= (2^52 - 1) for i=0..8
     *     sum(i=0..9, n[i] << (i*52)) < p
     *     (together these imply n[9] <= 2^44 - 1)
     */
    SECP256K1_FE_VERIFY_FIELDS
} secp256k1_fe;

/* Unpacks a constant given as 16 32-bit words into a overlapping multi-limbed FE element. */
#define SECP256K1_FE_CONST16_INNER(d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) { \
    (d0) | (((uint64_t)(d1) & 0xFFFFFUL) << 32), \
    ((uint64_t)(d1) >> 20) | (((uint64_t)(d2)) << 12) | (((uint64_t)(d3) & 0xFFUL) << 44), \
    ((uint64_t)(d3) >> 8) | (((uint64_t)(d4) & 0xFFFFFFFUL) << 24), \
    ((uint64_t)(d4) >> 28) | (((uint64_t)(d5)) << 4) | (((uint64_t)(d6) & 0xFFFFUL) << 36), \
    ((uint64_t)(d6) >> 16) | (((uint64_t)(d7)) << 16) | (((uint64_t)(d8) & 0xFUL) << 48), \
    ((uint64_t)(d8) >> 4) | (((uint64_t)(d9) & 0xFFFFFFUL) << 28), \
    ((uint64_t)(d9) >> 24) | (((uint64_t)(d10)) << 8) | (((uint64_t)(d11) & 0xFFFUL) << 40), \
    ((uint64_t)(d11) >> 12) | (((uint64_t)(d12)) << 20), \
    (d13) | (((uint64_t)(d14) & 0xFFFFFUL) << 32), \
    ((uint64_t)(d14) >> 20) | (((uint64_t)(d15)) << 12) \
}

/* The same for a constant below 2^256, given as 8 32-bit words. */
#define SECP256K1_FE_CONST_INNER(d7, d6, d5, d4, d3, d2, d1, d0) \
    SECP256K1_FE_CONST16_INNER(0, 0, 0, 0, 0, 0, 0, 0, (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0))

typedef struct {
    uint64_t n[8];
} secp256k1_fe_storage;

#define SECP256K1_FE_STORAGE_CONST16(d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) {{ \
    (d0) | (((uint64_t)(d1)) << 32), \
    (d2) | (((uint64_t)(d3)) << 32), \
    (d4) | (((uint64_t)(d5)) << 32), \
    (d6) | (((uint64_t)(d7)) << 32), \
    (d8) | (((uint64_t)(d9)) << 32), \
    (d10) | (((uint64_t)(d11)) << 32), \
    (d12) | (((uint64_t)(d13)) << 32), \
    (d14) | (((uint64_t)(d15)) << 32) \
}}

#define SECP256K1_FE_STORAGE_CONST(d7, d6, d5, d4, d3, d2, d1, d0) \
    SECP256K1_FE_STORAGE_CONST16(0, 0, 0, 0, 0, 0, 0, 0, (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0))

#define SECP256K1_FE_STORAGE_CONST_GET(d) \
    (uint32_t)(d.n[7] >> 32), (uint32_t)d.n[7], \
    (uint32_t)(d.n[6] >> 32), (uint32_t)d.n[6], \
    (uint32_t)(d.n[5] >> 32), (uint32_t)d.n[5], \
    (uint32_t)(d.n[4] >> 32), (uint32_t)d.n[4], \
    (uint32_t)(d.n[3] >> 32), (uint32_t)d.n[3], \
    (uint32_t)(d.n[2] >> 32), (uint32_t)d.n[2], \
    (uint32_t)(d.n[1] >> 32), (uint32_t)d.n[1], \
    (uint32_t)(d.n[0] >> 32), (uint32_t)d.n[0]

#endif /* SECP256K1_FIELD_10X52_REPR_H */

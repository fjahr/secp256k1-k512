/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_K512_H
#define SECP256K1_FIELD_K512_H

/* This file holds the macros for field constants and the field constants for
 * the prime p = 2^512 - 314258493. It is included by field.h in place of the
 * definitions for secp256k1. */

#ifdef VERIFY
/* Magnitude and normalized value for constants. */
#define SECP256K1_FE_VERIFY_CONST16(d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) \
    /* Magnitude is 0 for constant 0; 1 otherwise. */ \
    , (((d15) | (d14) | (d13) | (d12) | (d11) | (d10) | (d9) | (d8) | (d7) | (d6) | (d5) | (d4) | (d3) | (d2) | (d1) | (d0)) != 0) \
    /* Normalized is 1 unless sum(d_i<<(32*i) for i=0..15) exceeds field modulus. */ \
    , (!(((d15) & (d14) & (d13) & (d12) & (d11) & (d10) & (d9) & (d8) & (d7) & (d6) & (d5) & (d4) & (d3) & (d2) & (d1)) == 0xfffffffful && ((d0) >= 0xed44cbc3ul)))
#else
#define SECP256K1_FE_VERIFY_CONST16(d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0)
#endif

/** This expands to an initializer for a secp256k1_fe valued sum((i*32) * d_i, i=0..15) mod p.
 *
 * It has magnitude 1, unless d_i are all 0, in which case the magnitude is 0.
 * It is normalized, unless sum(2^(i*32) * d_i, i=0..15) >= p.
 *
 * SECP256K1_FE_CONST16_INNER is provided by the implementation.
 */
#define SECP256K1_FE_CONST16(d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) {SECP256K1_FE_CONST16_INNER((d15), (d14), (d13), (d12), (d11), (d10), (d9), (d8), (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0)) SECP256K1_FE_VERIFY_CONST16((d15), (d14), (d13), (d12), (d11), (d10), (d9), (d8), (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0)) }

/** The same for a value below 2^256, given as 8 words. */
#define SECP256K1_FE_CONST(d7, d6, d5, d4, d3, d2, d1, d0) SECP256K1_FE_CONST16(0, 0, 0, 0, 0, 0, 0, 0, (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0))

static const secp256k1_fe secp256k1_fe_one = SECP256K1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 1);
static const secp256k1_fe secp256k1_const_beta = SECP256K1_FE_CONST16(
    0x6e2d97a3ul, 0x41246576ul, 0x8bd58d01ul, 0x498bca70ul,
    0xc46da16ful, 0x0793456bul, 0xfcb09ceful, 0x8d6bd8b7ul,
    0xd0a9b41cul, 0x4bc17716ul, 0x86827608ul, 0x4804a246ul,
    0xf4d83ff1ul, 0x8b017f66ul, 0x924fa0aful, 0x5853a859ul
);

#endif /* SECP256K1_FIELD_K512_H */

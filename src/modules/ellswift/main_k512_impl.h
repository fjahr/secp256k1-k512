/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_ELLSWIFT_MAIN_K512_H
#define SECP256K1_MODULE_ELLSWIFT_MAIN_K512_H

/* The constants and tagged hashes of ElligatorSwift for the 512-bit curve.
 * main_impl.h includes this file in place of its constants for secp256k1.
 *
 * The map itself is the one of main_impl.h. It works for every curve
 * y^2 = x^3 + 7 of odd order over a field in which -3 is a square, which the
 * prime of the 512-bit curve provides because it is 1 modulo 3. An encoding
 * is 128 bytes long. No specification exists for this variant.
 *
 * As for secp256k1, the square root c0 of -3 is the one for which
 * c2 = (-c0-1)/2 equals the constant beta of the endomorphism. Then
 * c0 = 0x23a4d0b97db73512e854e5fd6ce86b1e7724bd21f0d97528069ec620e5284e90
 *        5eac97c7687d11d2f2fb13ef6ff6bb72164f801ce9fd0132db60bea13c9d7b10. */

/** c1 = (sqrt(-3)-1)/2 */
static const secp256k1_fe secp256k1_ellswift_c1 = SECP256K1_FE_CONST16(
    0x91d2685c, 0xbedb9a89, 0x742a72fe, 0xb674358f,
    0x3b925e90, 0xf86cba94, 0x034f6310, 0x72942748,
    0x2f564be3, 0xb43e88e9, 0x797d89f7, 0xb7fb5db9,
    0x0b27c00e, 0x74fe8099, 0x6db05f50, 0x94f12369
);
/** c2 = (-sqrt(-3)-1)/2 = -(c1+1) */
static const secp256k1_fe secp256k1_ellswift_c2 = SECP256K1_FE_CONST16(
    0x6e2d97a3, 0x41246576, 0x8bd58d01, 0x498bca70,
    0xc46da16f, 0x0793456b, 0xfcb09cef, 0x8d6bd8b7,
    0xd0a9b41c, 0x4bc17716, 0x86827608, 0x4804a246,
    0xf4d83ff1, 0x8b017f66, 0x924fa0af, 0x5853a859
);
/** c3 = (-sqrt(-3)+1)/2 = -c1 = c2+1 */
static const secp256k1_fe secp256k1_ellswift_c3 = SECP256K1_FE_CONST16(
    0x6e2d97a3, 0x41246576, 0x8bd58d01, 0x498bca70,
    0xc46da16f, 0x0793456b, 0xfcb09cef, 0x8d6bd8b7,
    0xd0a9b41c, 0x4bc17716, 0x86827608, 0x4804a246,
    0xf4d83ff1, 0x8b017f66, 0x924fa0af, 0x5853a85a
);
/** c4 = (sqrt(-3)+1)/2 = -c2 = c1+1 */
static const secp256k1_fe secp256k1_ellswift_c4 = SECP256K1_FE_CONST16(
    0x91d2685c, 0xbedb9a89, 0x742a72fe, 0xb674358f,
    0x3b925e90, 0xf86cba94, 0x034f6310, 0x72942748,
    0x2f564be3, 0xb43e88e9, 0x797d89f7, 0xb7fb5db9,
    0x0b27c00e, 0x74fe8099, 0x6db05f50, 0x94f1236a
);

/* The hashes that sample encodings are SHA-512 with the tags of main_impl.h.
 * They hash the tag and have no midstates, for the reason that
 * ../schnorrsig/main_k512_impl.h gives. */

static void secp256k1_ellswift_sha256_init_encode(secp256k1_sha512* hash) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '2', '5', '6', 'k', '1', '_', 'e', 'l', 'l', 's', 'w', 'i', 'f', 't', '_', 'e', 'n', 'c', 'o', 'd', 'e'};
    secp256k1_sha512_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

static void secp256k1_ellswift_sha256_init_create(secp256k1_sha512* hash) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '2', '5', '6', 'k', '1', '_', 'e', 'l', 'l', 's', 'w', 'i', 'f', 't', '_', 'c', 'r', 'e', 'a', 't', 'e'};
    secp256k1_sha512_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

#endif /* SECP256K1_MODULE_ELLSWIFT_MAIN_K512_H */

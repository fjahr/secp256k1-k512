/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SCHNORRSIG_MAIN_K512_H
#define SECP256K1_MODULE_SCHNORRSIG_MAIN_K512_H

/* The hashes of the Schnorr signature scheme for the 512-bit curve. The scheme
 * is BIP-340 with SHA-512 in place of SHA-256, 64-byte keys, hashes and
 * auxiliary randomness, and the tags below. It has no specification yet.
 *
 * The functions keep the names that main_impl.h gives their secp256k1
 * counterparts. They hash the tag. Two tag hashes fill one SHA-512 block, so
 * midstates as in main_impl.h are possible. They are left out, because each
 * one is eight more constants to check. */

/* algo argument for nonce_function_bip340 to derive the nonce with the tagged
 * hash function of the scheme. */
static const unsigned char bip340_algo[] = {'s', 'e', 'c', 'p', '5', '1', '2', 'k', '1', '/', 'n', 'o', 'n', 'c', 'e'};

static void secp256k1_nonce_function_bip340_sha256_tagged(secp256k1_sha512 *sha) {
    secp256k1_sha512_initialize_tagged(NULL, sha, bip340_algo, sizeof(bip340_algo));
}

static void secp256k1_nonce_function_bip340_sha256_tagged_aux(secp256k1_sha512 *sha) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '5', '1', '2', 'k', '1', '/', 'a', 'u', 'x'};
    secp256k1_sha512_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

static void secp256k1_schnorrsig_sha256_tagged(secp256k1_sha512 *sha) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '5', '1', '2', 'k', '1', '/', 'c', 'h', 'a', 'l', 'l', 'e', 'n', 'g', 'e'};
    secp256k1_sha512_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

/* TaggedHash("secp512k1/aux", 0x0000...00) for 64 zero bytes. */
#define SECP256K1_SCHNORRSIG_K512_ZERO_MASK { \
    0xe3, 0x68, 0xb8, 0xd8, 0x39, 0x8a, 0x4e, 0x43, \
    0x53, 0xfc, 0x40, 0x4f, 0x6a, 0xa2, 0xa7, 0x10, \
    0xb4, 0x40, 0xeb, 0x8b, 0xbb, 0x1c, 0x14, 0x39, \
    0xd9, 0xcf, 0x21, 0xd2, 0x38, 0x0e, 0x7e, 0x28, \
    0x37, 0xad, 0xb6, 0x2e, 0x69, 0x09, 0x87, 0xd7, \
    0x2d, 0x4a, 0x03, 0xa7, 0x98, 0x72, 0xeb, 0x5d, \
    0x5b, 0x4b, 0x30, 0xe1, 0x92, 0xe4, 0x9f, 0xcb, \
    0xf1, 0xb8, 0xd6, 0xa2, 0x9c, 0xdf, 0x0b, 0x72 \
}

#endif /* SECP256K1_MODULE_SCHNORRSIG_MAIN_K512_H */

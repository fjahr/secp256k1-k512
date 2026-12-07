/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_GROUP_K512_IMPL_H
#define SECP256K1_GROUP_K512_IMPL_H

/* The generator and the curve constant of the 512-bit curve. group_impl.h
 * includes this file in place of the definitions for secp256k1. */

/** Generator of the 512-bit curve: the point with x = 2 and even y. */
#define SECP256K1_G SECP256K1_GE_CONST16(\
    0x00000000, 0x00000000, 0x00000000, 0x00000000,\
    0x00000000, 0x00000000, 0x00000000, 0x00000000,\
    0x00000000, 0x00000000, 0x00000000, 0x00000000,\
    0x00000000, 0x00000000, 0x00000000, 0x00000002,\
    0x53bc462c, 0x8af1c5d6, 0x2098452a, 0xc975a06c,\
    0x798d8c3d, 0xd42a932a, 0x2d374c5a, 0xad56c4b9,\
    0x8fa5d711, 0x260d7e51, 0x2638b642, 0x51cf3b6f,\
    0xca419413, 0xc12543cb, 0xdcc79b77, 0x896b4de2\
)

#if defined(EXHAUSTIVE_TEST_ORDER)
#  error "The exhaustive tests are not implemented for this curve yet"
#else

static const secp256k1_ge secp256k1_ge_const_g = SECP256K1_G;
#define SECP256K1_B 7

#endif

#endif /* SECP256K1_GROUP_K512_IMPL_H */

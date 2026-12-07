/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_GROUP_K512_H
#define SECP256K1_GROUP_K512_H

/* Macros for group element constants of the 512-bit curve, where a coordinate
 * has 16 words of 32 bits. The arguments are x15..x0 followed by y15..y0. */

#define SECP256K1_GE_CONST16(x15, x14, x13, x12, x11, x10, x9, x8, x7, x6, x5, x4, x3, x2, x1, x0, y15, y14, y13, y12, y11, y10, y9, y8, y7, y6, y5, y4, y3, y2, y1, y0) {SECP256K1_FE_CONST16((x15),(x14),(x13),(x12),(x11),(x10),(x9),(x8),(x7),(x6),(x5),(x4),(x3),(x2),(x1),(x0)), SECP256K1_FE_CONST16((y15),(y14),(y13),(y12),(y11),(y10),(y9),(y8),(y7),(y6),(y5),(y4),(y3),(y2),(y1),(y0)), 0}

#define SECP256K1_GEJ_CONST16(x15, x14, x13, x12, x11, x10, x9, x8, x7, x6, x5, x4, x3, x2, x1, x0, y15, y14, y13, y12, y11, y10, y9, y8, y7, y6, y5, y4, y3, y2, y1, y0) {SECP256K1_FE_CONST16((x15),(x14),(x13),(x12),(x11),(x10),(x9),(x8),(x7),(x6),(x5),(x4),(x3),(x2),(x1),(x0)), SECP256K1_FE_CONST16((y15),(y14),(y13),(y12),(y11),(y10),(y9),(y8),(y7),(y6),(y5),(y4),(y3),(y2),(y1),(y0)), SECP256K1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 1), 0}

#define SECP256K1_GE_STORAGE_CONST16(x15, x14, x13, x12, x11, x10, x9, x8, x7, x6, x5, x4, x3, x2, x1, x0, y15, y14, y13, y12, y11, y10, y9, y8, y7, y6, y5, y4, y3, y2, y1, y0) {SECP256K1_FE_STORAGE_CONST16((x15),(x14),(x13),(x12),(x11),(x10),(x9),(x8),(x7),(x6),(x5),(x4),(x3),(x2),(x1),(x0)), SECP256K1_FE_STORAGE_CONST16((y15),(y14),(y13),(y12),(y11),(y10),(y9),(y8),(y7),(y6),(y5),(y4),(y3),(y2),(y1),(y0))}

/* With the macro for the 16 words of a secp256k1 point the precomputed tables
 * of secp256k1 would compile into a build for this curve, each coordinate
 * extended by zeros. */
#undef SECP256K1_GE_STORAGE_CONST

#endif /* SECP256K1_GROUP_K512_H */

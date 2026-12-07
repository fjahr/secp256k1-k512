/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_K512_IMPL_H
#define SECP256K1_FIELD_K512_IMPL_H

#include "field.h"
#include "util.h"

/* This file holds the field code that depends on the prime 2^512 - 314258493
 * but not on how field elements are represented. */

static int secp256k1_fe_sqrt(secp256k1_fe * SECP256K1_RESTRICT r, const secp256k1_fe * SECP256K1_RESTRICT a) {
    /** Given that p is congruent to 3 mod 4, we can compute the square root of
     *  a mod p as the (p+1)/4'th power of a.
     *
     *  This p is congruent to 3 mod 8, so (p+1)/4 is an odd number, unlike for
     *  secp256k1. If a is a square, the power is a square root of a and a
     *  square itself. Otherwise it is a square root of -a that is not a square,
     *  and its negation is the root that is one. We test which case it is by
     *  squaring and comparing to the input, and negate in the second case.
     */
    secp256k1_fe x2, x3, x5, x10, x20, x40, x80, x160, x161, x322, x483, t1;
    int j, ret;

    VERIFY_CHECK(r != a);
    SECP256K1_FE_VERIFY(a);
    SECP256K1_FE_VERIFY_MAGNITUDE(a, 8);

    /** The binary representation of (p + 1)/4 is a block of 483 ones followed by
     *  011010100010011001011110001. Use an addition chain to calculate 2^n - 1
     *  for the block lengths 2, 3 and 483:
     *  1, [2], [3], 5, 10, 20, 40, 80, 160, 161, 322, [483]
     */

    secp256k1_fe_sqr(&x2, a);
    secp256k1_fe_mul(&x2, &x2, a);

    secp256k1_fe_sqr(&x3, &x2);
    secp256k1_fe_mul(&x3, &x3, a);

    x5 = x3;
    for (j=0; j<2; j++) {
        secp256k1_fe_sqr(&x5, &x5);
    }
    secp256k1_fe_mul(&x5, &x5, &x2);

    x10 = x5;
    for (j=0; j<5; j++) {
        secp256k1_fe_sqr(&x10, &x10);
    }
    secp256k1_fe_mul(&x10, &x10, &x5);

    x20 = x10;
    for (j=0; j<10; j++) {
        secp256k1_fe_sqr(&x20, &x20);
    }
    secp256k1_fe_mul(&x20, &x20, &x10);

    x40 = x20;
    for (j=0; j<20; j++) {
        secp256k1_fe_sqr(&x40, &x40);
    }
    secp256k1_fe_mul(&x40, &x40, &x20);

    x80 = x40;
    for (j=0; j<40; j++) {
        secp256k1_fe_sqr(&x80, &x80);
    }
    secp256k1_fe_mul(&x80, &x80, &x40);

    x160 = x80;
    for (j=0; j<80; j++) {
        secp256k1_fe_sqr(&x160, &x160);
    }
    secp256k1_fe_mul(&x160, &x160, &x80);

    x161 = x160;
    secp256k1_fe_sqr(&x161, &x161);
    secp256k1_fe_mul(&x161, &x161, a);

    x322 = x161;
    for (j=0; j<161; j++) {
        secp256k1_fe_sqr(&x322, &x322);
    }
    secp256k1_fe_mul(&x322, &x322, &x161);

    x483 = x322;
    for (j=0; j<161; j++) {
        secp256k1_fe_sqr(&x483, &x483);
    }
    secp256k1_fe_mul(&x483, &x483, &x161);

    /* The final result is then assembled using a sliding window over the remaining bits. */

    t1 = x483;
    for (j=0; j<3; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, &x2);
    for (j=0; j<2; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<2; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<4; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<4; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, &x2);
    for (j=0; j<3; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<4; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(&t1, &t1, &x3);
    secp256k1_fe_sqr(&t1, &t1);
    secp256k1_fe_mul(&t1, &t1, a);
    for (j=0; j<4; j++) {
        secp256k1_fe_sqr(&t1, &t1);
    }
    secp256k1_fe_mul(r, &t1, a);

    /* Check that a square root was actually calculated */

    secp256k1_fe_sqr(&t1, r);
    ret = secp256k1_fe_equal(&t1, a);

#ifdef VERIFY
    if (!ret) {
        secp256k1_fe_negate(&t1, &t1, 1);
        secp256k1_fe_normalize_var(&t1);
        VERIFY_CHECK(secp256k1_fe_equal(&t1, a));
    }
#endif

    /* If a is not a square, replace r by the square root of -a that is a square. */
    secp256k1_fe_negate(&t1, r, 1);
    secp256k1_fe_cmov(r, &t1, !ret);
    secp256k1_fe_normalize_weak(r);
    return ret;
}

#endif /* SECP256K1_FIELD_K512_IMPL_H */

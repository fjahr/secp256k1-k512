/***********************************************************************
 * Copyright (c) 2013, 2014 Pieter Wuille                              *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_REPR_IMPL_H
#define SECP256K1_FIELD_REPR_IMPL_H

#include "checkmem.h"
#include "util.h"
#include "field.h"
#include "modinv64_9x62_impl.h"

#include "field_10x52_int128_impl.h"

#ifdef VERIFY
static void secp256k1_fe_impl_verify(const secp256k1_fe *a) {
    const uint64_t *d = a->n;
    int m = a->normalized ? 1 : 2 * a->magnitude;
   /* The field prime is 2^512 - 314258493. */
    VERIFY_CHECK(d[0] <= 0xFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[1] <= 0xFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[2] <= 0xFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[3] <= 0xFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[4] <= 0xFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[5] <= 0xFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[6] <= 0xFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[7] <= 0xFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[8] <= 0xFFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[9] <= 0x00FFFFFFFFFFFULL * m);
    if (a->normalized) {
        if ((d[9] == 0x00FFFFFFFFFFFULL) && ((d[8] & d[7] & d[6] & d[5] & d[4] & d[3] & d[2] & d[1]) == 0xFFFFFFFFFFFFFULL)) {
            VERIFY_CHECK(d[0] < 0xFFFFFED44CBC3ULL);
        }
    }
}
#endif

static void secp256k1_fe_impl_get_bounds(secp256k1_fe *r, int m) {
    r->n[0] = 0xFFFFFFFFFFFFFULL * 2 * m;
    r->n[1] = 0xFFFFFFFFFFFFFULL * 2 * m;
    r->n[2] = 0xFFFFFFFFFFFFFULL * 2 * m;
    r->n[3] = 0xFFFFFFFFFFFFFULL * 2 * m;
    r->n[4] = 0xFFFFFFFFFFFFFULL * 2 * m;
    r->n[5] = 0xFFFFFFFFFFFFFULL * 2 * m;
    r->n[6] = 0xFFFFFFFFFFFFFULL * 2 * m;
    r->n[7] = 0xFFFFFFFFFFFFFULL * 2 * m;
    r->n[8] = 0xFFFFFFFFFFFFFULL * 2 * m;
    r->n[9] = 0x00FFFFFFFFFFFULL * 2 * m;
}

static void secp256k1_fe_impl_normalize(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    uint64_t m;
    uint64_t x = t9 >> 44; t9 &= 0x00FFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0x12BB343DULL;
    t1 += (t0 >> 52); t0 &= 0xFFFFFFFFFFFFFULL;
    t2 += (t1 >> 52); t1 &= 0xFFFFFFFFFFFFFULL; m = t1;
    t3 += (t2 >> 52); t2 &= 0xFFFFFFFFFFFFFULL; m &= t2;
    t4 += (t3 >> 52); t3 &= 0xFFFFFFFFFFFFFULL; m &= t3;
    t5 += (t4 >> 52); t4 &= 0xFFFFFFFFFFFFFULL; m &= t4;
    t6 += (t5 >> 52); t5 &= 0xFFFFFFFFFFFFFULL; m &= t5;
    t7 += (t6 >> 52); t6 &= 0xFFFFFFFFFFFFFULL; m &= t6;
    t8 += (t7 >> 52); t7 &= 0xFFFFFFFFFFFFFULL; m &= t7;
    t9 += (t8 >> 52); t8 &= 0xFFFFFFFFFFFFFULL; m &= t8;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 512 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    /* At most a single final reduction is needed; check if the value is >= the field characteristic */
    x = (t9 >> 44) | ((t9 == 0x00FFFFFFFFFFFULL) & (m == 0xFFFFFFFFFFFFFULL)
        & (t0 >= 0xFFFFFED44CBC3ULL));

    /* Apply the final reduction (for constant-time behaviour, we do it always) */
    t0 += x * 0x12BB343DULL;
    t1 += (t0 >> 52); t0 &= 0xFFFFFFFFFFFFFULL;
    t2 += (t1 >> 52); t1 &= 0xFFFFFFFFFFFFFULL;
    t3 += (t2 >> 52); t2 &= 0xFFFFFFFFFFFFFULL;
    t4 += (t3 >> 52); t3 &= 0xFFFFFFFFFFFFFULL;
    t5 += (t4 >> 52); t4 &= 0xFFFFFFFFFFFFFULL;
    t6 += (t5 >> 52); t5 &= 0xFFFFFFFFFFFFFULL;
    t7 += (t6 >> 52); t6 &= 0xFFFFFFFFFFFFFULL;
    t8 += (t7 >> 52); t7 &= 0xFFFFFFFFFFFFFULL;
    t9 += (t8 >> 52); t8 &= 0xFFFFFFFFFFFFFULL;

    /* If t9 didn't carry to bit 44 already, then it should have after any final reduction */
    VERIFY_CHECK(t9 >> 44 == x);

    /* Mask off the possible multiple of 2^512 from the final reduction */
    t9 &= 0x00FFFFFFFFFFFULL;

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2; r->n[3] = t3; r->n[4] = t4;
    r->n[5] = t5; r->n[6] = t6; r->n[7] = t7; r->n[8] = t8; r->n[9] = t9;
}

static void secp256k1_fe_impl_normalize_weak(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    uint64_t x = t9 >> 44; t9 &= 0x00FFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0x12BB343DULL;
    t1 += (t0 >> 52); t0 &= 0xFFFFFFFFFFFFFULL;
    t2 += (t1 >> 52); t1 &= 0xFFFFFFFFFFFFFULL;
    t3 += (t2 >> 52); t2 &= 0xFFFFFFFFFFFFFULL;
    t4 += (t3 >> 52); t3 &= 0xFFFFFFFFFFFFFULL;
    t5 += (t4 >> 52); t4 &= 0xFFFFFFFFFFFFFULL;
    t6 += (t5 >> 52); t5 &= 0xFFFFFFFFFFFFFULL;
    t7 += (t6 >> 52); t6 &= 0xFFFFFFFFFFFFFULL;
    t8 += (t7 >> 52); t7 &= 0xFFFFFFFFFFFFFULL;
    t9 += (t8 >> 52); t8 &= 0xFFFFFFFFFFFFFULL;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 512 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2; r->n[3] = t3; r->n[4] = t4;
    r->n[5] = t5; r->n[6] = t6; r->n[7] = t7; r->n[8] = t8; r->n[9] = t9;
}

static void secp256k1_fe_impl_normalize_var(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    uint64_t m;
    uint64_t x = t9 >> 44; t9 &= 0x00FFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0x12BB343DULL;
    t1 += (t0 >> 52); t0 &= 0xFFFFFFFFFFFFFULL;
    t2 += (t1 >> 52); t1 &= 0xFFFFFFFFFFFFFULL; m = t1;
    t3 += (t2 >> 52); t2 &= 0xFFFFFFFFFFFFFULL; m &= t2;
    t4 += (t3 >> 52); t3 &= 0xFFFFFFFFFFFFFULL; m &= t3;
    t5 += (t4 >> 52); t4 &= 0xFFFFFFFFFFFFFULL; m &= t4;
    t6 += (t5 >> 52); t5 &= 0xFFFFFFFFFFFFFULL; m &= t5;
    t7 += (t6 >> 52); t6 &= 0xFFFFFFFFFFFFFULL; m &= t6;
    t8 += (t7 >> 52); t7 &= 0xFFFFFFFFFFFFFULL; m &= t7;
    t9 += (t8 >> 52); t8 &= 0xFFFFFFFFFFFFFULL; m &= t8;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 512 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    /* At most a single final reduction is needed; check if the value is >= the field characteristic */
    x = (t9 >> 44) | ((t9 == 0x00FFFFFFFFFFFULL) & (m == 0xFFFFFFFFFFFFFULL)
        & (t0 >= 0xFFFFFED44CBC3ULL));

    if (x) {
        t0 += 0x12BB343DULL;
        t1 += (t0 >> 52); t0 &= 0xFFFFFFFFFFFFFULL;
        t2 += (t1 >> 52); t1 &= 0xFFFFFFFFFFFFFULL;
        t3 += (t2 >> 52); t2 &= 0xFFFFFFFFFFFFFULL;
        t4 += (t3 >> 52); t3 &= 0xFFFFFFFFFFFFFULL;
        t5 += (t4 >> 52); t4 &= 0xFFFFFFFFFFFFFULL;
        t6 += (t5 >> 52); t5 &= 0xFFFFFFFFFFFFFULL;
        t7 += (t6 >> 52); t6 &= 0xFFFFFFFFFFFFFULL;
        t8 += (t7 >> 52); t7 &= 0xFFFFFFFFFFFFFULL;
        t9 += (t8 >> 52); t8 &= 0xFFFFFFFFFFFFFULL;

        /* If t9 didn't carry to bit 44 already, then it should have after any final reduction */
        VERIFY_CHECK(t9 >> 44 == x);

        /* Mask off the possible multiple of 2^512 from the final reduction */
        t9 &= 0x00FFFFFFFFFFFULL;
    }

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2; r->n[3] = t3; r->n[4] = t4;
    r->n[5] = t5; r->n[6] = t6; r->n[7] = t7; r->n[8] = t8; r->n[9] = t9;
}

static int secp256k1_fe_impl_normalizes_to_zero(const secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];

    /* z0 tracks a possible raw value of 0, z1 tracks a possible raw value of P */
    uint64_t z0, z1;

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    uint64_t x = t9 >> 44; t9 &= 0x00FFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0x12BB343DULL;
    t1 += (t0 >> 52); t0 &= 0xFFFFFFFFFFFFFULL; z0  = t0; z1  = t0 ^ 0x12BB343CULL;
    t2 += (t1 >> 52); t1 &= 0xFFFFFFFFFFFFFULL; z0 |= t1; z1 &= t1;
    t3 += (t2 >> 52); t2 &= 0xFFFFFFFFFFFFFULL; z0 |= t2; z1 &= t2;
    t4 += (t3 >> 52); t3 &= 0xFFFFFFFFFFFFFULL; z0 |= t3; z1 &= t3;
    t5 += (t4 >> 52); t4 &= 0xFFFFFFFFFFFFFULL; z0 |= t4; z1 &= t4;
    t6 += (t5 >> 52); t5 &= 0xFFFFFFFFFFFFFULL; z0 |= t5; z1 &= t5;
    t7 += (t6 >> 52); t6 &= 0xFFFFFFFFFFFFFULL; z0 |= t6; z1 &= t6;
    t8 += (t7 >> 52); t7 &= 0xFFFFFFFFFFFFFULL; z0 |= t7; z1 &= t7;
    t9 += (t8 >> 52); t8 &= 0xFFFFFFFFFFFFFULL; z0 |= t8; z1 &= t8;
                                                z0 |= t9; z1 &= t9 ^ 0xFF00000000000ULL;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 512 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    return (z0 == 0) | (z1 == 0xFFFFFFFFFFFFFULL);
}

static int secp256k1_fe_impl_normalizes_to_zero_var(const secp256k1_fe *r) {
    uint64_t t0, t1, t2, t3, t4, t5, t6, t7, t8, t9;
    uint64_t z0, z1;
    uint64_t x;

    t0 = r->n[0];
    t9 = r->n[9];

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    x = t9 >> 44;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x * 0x12BB343DULL;

    /* z0 tracks a possible raw value of 0, z1 tracks a possible raw value of P */
    z0 = t0 & 0xFFFFFFFFFFFFFULL;
    z1 = z0 ^ 0x12BB343CULL;

    /* Fast return path should catch the majority of cases */
    if ((z0 != 0ULL) & (z1 != 0xFFFFFFFFFFFFFULL)) {
        return 0;
    }

    t1 = r->n[1];
    t2 = r->n[2];
    t3 = r->n[3];
    t4 = r->n[4];
    t5 = r->n[5];
    t6 = r->n[6];
    t7 = r->n[7];
    t8 = r->n[8];

    t9 &= 0x00FFFFFFFFFFFULL;

    t1 += (t0 >> 52);
    t2 += (t1 >> 52); t1 &= 0xFFFFFFFFFFFFFULL; z0 |= t1; z1 &= t1;
    t3 += (t2 >> 52); t2 &= 0xFFFFFFFFFFFFFULL; z0 |= t2; z1 &= t2;
    t4 += (t3 >> 52); t3 &= 0xFFFFFFFFFFFFFULL; z0 |= t3; z1 &= t3;
    t5 += (t4 >> 52); t4 &= 0xFFFFFFFFFFFFFULL; z0 |= t4; z1 &= t4;
    t6 += (t5 >> 52); t5 &= 0xFFFFFFFFFFFFFULL; z0 |= t5; z1 &= t5;
    t7 += (t6 >> 52); t6 &= 0xFFFFFFFFFFFFFULL; z0 |= t6; z1 &= t6;
    t8 += (t7 >> 52); t7 &= 0xFFFFFFFFFFFFFULL; z0 |= t7; z1 &= t7;
    t9 += (t8 >> 52); t8 &= 0xFFFFFFFFFFFFFULL; z0 |= t8; z1 &= t8;
                                                z0 |= t9; z1 &= t9 ^ 0xFF00000000000ULL;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 512 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    return (z0 == 0) | (z1 == 0xFFFFFFFFFFFFFULL);
}

SECP256K1_INLINE static void secp256k1_fe_impl_set_int_unchecked(secp256k1_fe *r, int a) {
    r->n[0] = a;
    r->n[1] = r->n[2] = r->n[3] = r->n[4] = r->n[5] = r->n[6] = r->n[7] = r->n[8] = r->n[9] = 0;
}

SECP256K1_INLINE static int secp256k1_fe_impl_is_zero(const secp256k1_fe *a) {
    const uint64_t *t = a->n;
    return (t[0] | t[1] | t[2] | t[3] | t[4] | t[5] | t[6] | t[7] | t[8] | t[9]) == 0;
}

SECP256K1_INLINE static int secp256k1_fe_impl_is_odd(const secp256k1_fe *a) {
    return a->n[0] & 1;
}

static int secp256k1_fe_impl_cmp_var(const secp256k1_fe *a, const secp256k1_fe *b) {
    int i;
    for (i = 9; i >= 0; i--) {
        if (a->n[i] > b->n[i]) {
            return 1;
        }
        if (a->n[i] < b->n[i]) {
            return -1;
        }
    }
    return 0;
}

static void secp256k1_fe_impl_set_b32_mod(secp256k1_fe *r, const unsigned char *a) {
    r->n[0] = (uint64_t)a[63]
            | ((uint64_t)a[62] << 8)
            | ((uint64_t)a[61] << 16)
            | ((uint64_t)a[60] << 24)
            | ((uint64_t)a[59] << 32)
            | ((uint64_t)a[58] << 40)
            | ((uint64_t)(a[57] & 0xF) << 48);
    r->n[1] = (uint64_t)((a[57] >> 4) & 0xF)
            | ((uint64_t)a[56] << 4)
            | ((uint64_t)a[55] << 12)
            | ((uint64_t)a[54] << 20)
            | ((uint64_t)a[53] << 28)
            | ((uint64_t)a[52] << 36)
            | ((uint64_t)a[51] << 44);
    r->n[2] = (uint64_t)a[50]
            | ((uint64_t)a[49] << 8)
            | ((uint64_t)a[48] << 16)
            | ((uint64_t)a[47] << 24)
            | ((uint64_t)a[46] << 32)
            | ((uint64_t)a[45] << 40)
            | ((uint64_t)(a[44] & 0xF) << 48);
    r->n[3] = (uint64_t)((a[44] >> 4) & 0xF)
            | ((uint64_t)a[43] << 4)
            | ((uint64_t)a[42] << 12)
            | ((uint64_t)a[41] << 20)
            | ((uint64_t)a[40] << 28)
            | ((uint64_t)a[39] << 36)
            | ((uint64_t)a[38] << 44);
    r->n[4] = (uint64_t)a[37]
            | ((uint64_t)a[36] << 8)
            | ((uint64_t)a[35] << 16)
            | ((uint64_t)a[34] << 24)
            | ((uint64_t)a[33] << 32)
            | ((uint64_t)a[32] << 40)
            | ((uint64_t)(a[31] & 0xF) << 48);
    r->n[5] = (uint64_t)((a[31] >> 4) & 0xF)
            | ((uint64_t)a[30] << 4)
            | ((uint64_t)a[29] << 12)
            | ((uint64_t)a[28] << 20)
            | ((uint64_t)a[27] << 28)
            | ((uint64_t)a[26] << 36)
            | ((uint64_t)a[25] << 44);
    r->n[6] = (uint64_t)a[24]
            | ((uint64_t)a[23] << 8)
            | ((uint64_t)a[22] << 16)
            | ((uint64_t)a[21] << 24)
            | ((uint64_t)a[20] << 32)
            | ((uint64_t)a[19] << 40)
            | ((uint64_t)(a[18] & 0xF) << 48);
    r->n[7] = (uint64_t)((a[18] >> 4) & 0xF)
            | ((uint64_t)a[17] << 4)
            | ((uint64_t)a[16] << 12)
            | ((uint64_t)a[15] << 20)
            | ((uint64_t)a[14] << 28)
            | ((uint64_t)a[13] << 36)
            | ((uint64_t)a[12] << 44);
    r->n[8] = (uint64_t)a[11]
            | ((uint64_t)a[10] << 8)
            | ((uint64_t)a[9] << 16)
            | ((uint64_t)a[8] << 24)
            | ((uint64_t)a[7] << 32)
            | ((uint64_t)a[6] << 40)
            | ((uint64_t)(a[5] & 0xF) << 48);
    r->n[9] = (uint64_t)((a[5] >> 4) & 0xF)
            | ((uint64_t)a[4] << 4)
            | ((uint64_t)a[3] << 12)
            | ((uint64_t)a[2] << 20)
            | ((uint64_t)a[1] << 28)
            | ((uint64_t)a[0] << 36);
}

static int secp256k1_fe_impl_set_b32_limit(secp256k1_fe *r, const unsigned char *a) {
    secp256k1_fe_impl_set_b32_mod(r, a);
    return !((r->n[9] == 0x00FFFFFFFFFFFULL) & ((r->n[8] & r->n[7] & r->n[6] & r->n[5] & r->n[4] & r->n[3] & r->n[2] & r->n[1]) == 0xFFFFFFFFFFFFFULL) & (r->n[0] >= 0xFFFFFED44CBC3ULL));
}

/** Convert a field element to a 64-byte big endian value. Requires the input to be normalized */
static void secp256k1_fe_impl_get_b32(unsigned char *r, const secp256k1_fe *a) {
    secp256k1_write_be64(&r[0], (a->n[9] << 20) | (a->n[8] >> 32));
    secp256k1_write_be64(&r[8], (a->n[8] << 32) | (a->n[7] >> 20));
    secp256k1_write_be64(&r[16], (a->n[7] << 44) | (a->n[6] >> 8));
    secp256k1_write_be64(&r[24], (a->n[6] << 56) | (a->n[5] << 4) | (a->n[4] >> 48));
    secp256k1_write_be64(&r[32], (a->n[4] << 16) | (a->n[3] >> 36));
    secp256k1_write_be64(&r[40], (a->n[3] << 28) | (a->n[2] >> 24));
    secp256k1_write_be64(&r[48], (a->n[2] << 40) | (a->n[1] >> 12));
    secp256k1_write_be64(&r[56], (a->n[1] << 52) | a->n[0]);
}

SECP256K1_INLINE static void secp256k1_fe_impl_negate_unchecked(secp256k1_fe *r, const secp256k1_fe *a, int m) {
    /* For all legal values of m (0..31), the following properties hold: */
    VERIFY_CHECK(0xFFFFFED44CBC3ULL * 2 * (m + 1) >= 0xFFFFFFFFFFFFFULL * 2 * m);
    VERIFY_CHECK(0xFFFFFFFFFFFFFULL * 2 * (m + 1) >= 0xFFFFFFFFFFFFFULL * 2 * m);
    VERIFY_CHECK(0x00FFFFFFFFFFFULL * 2 * (m + 1) >= 0x00FFFFFFFFFFFULL * 2 * m);

    /* Due to the properties above, the left hand in the subtractions below is never less than
     * the right hand. */
    r->n[0] = 0xFFFFFED44CBC3ULL * 2 * (m + 1) - a->n[0];
    r->n[1] = 0xFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[1];
    r->n[2] = 0xFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[2];
    r->n[3] = 0xFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[3];
    r->n[4] = 0xFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[4];
    r->n[5] = 0xFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[5];
    r->n[6] = 0xFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[6];
    r->n[7] = 0xFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[7];
    r->n[8] = 0xFFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[8];
    r->n[9] = 0x00FFFFFFFFFFFULL * 2 * (m + 1) - a->n[9];
}

SECP256K1_INLINE static void secp256k1_fe_impl_mul_int_unchecked(secp256k1_fe *r, int a) {
    r->n[0] *= a;
    r->n[1] *= a;
    r->n[2] *= a;
    r->n[3] *= a;
    r->n[4] *= a;
    r->n[5] *= a;
    r->n[6] *= a;
    r->n[7] *= a;
    r->n[8] *= a;
    r->n[9] *= a;
}

SECP256K1_INLINE static void secp256k1_fe_impl_add_int(secp256k1_fe *r, int a) {
    r->n[0] += a;
}

SECP256K1_INLINE static void secp256k1_fe_impl_add(secp256k1_fe *r, const secp256k1_fe *a) {
    r->n[0] += a->n[0];
    r->n[1] += a->n[1];
    r->n[2] += a->n[2];
    r->n[3] += a->n[3];
    r->n[4] += a->n[4];
    r->n[5] += a->n[5];
    r->n[6] += a->n[6];
    r->n[7] += a->n[7];
    r->n[8] += a->n[8];
    r->n[9] += a->n[9];
}

SECP256K1_FORCE_INLINE static void secp256k1_fe_impl_mul(secp256k1_fe *r, const secp256k1_fe *a, const secp256k1_fe * SECP256K1_RESTRICT b) {
    secp256k1_fe_mul_inner(r->n, a->n, b->n);
}

SECP256K1_FORCE_INLINE static void secp256k1_fe_impl_sqr(secp256k1_fe *r, const secp256k1_fe *a) {
    secp256k1_fe_sqr_inner(r->n, a->n);
}

SECP256K1_INLINE static void secp256k1_fe_impl_cmov(secp256k1_fe *r, const secp256k1_fe *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->n, sizeof(r->n));
    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    r->n[0] = (r->n[0] & mask0) | (a->n[0] & mask1);
    r->n[1] = (r->n[1] & mask0) | (a->n[1] & mask1);
    r->n[2] = (r->n[2] & mask0) | (a->n[2] & mask1);
    r->n[3] = (r->n[3] & mask0) | (a->n[3] & mask1);
    r->n[4] = (r->n[4] & mask0) | (a->n[4] & mask1);
    r->n[5] = (r->n[5] & mask0) | (a->n[5] & mask1);
    r->n[6] = (r->n[6] & mask0) | (a->n[6] & mask1);
    r->n[7] = (r->n[7] & mask0) | (a->n[7] & mask1);
    r->n[8] = (r->n[8] & mask0) | (a->n[8] & mask1);
    r->n[9] = (r->n[9] & mask0) | (a->n[9] & mask1);
}

static SECP256K1_INLINE void secp256k1_fe_impl_half(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];
    uint64_t one = (uint64_t)1;
    uint64_t mask = -(t0 & one) >> 12;

    /* Bounds analysis (over the rationals).
     *
     * Let m = r->magnitude
     *     C = 0xFFFFFFFFFFFFFULL * 2
     *     D = 0x00FFFFFFFFFFFULL * 2
     *
     * Initial bounds: t0..t8 <= C * m
     *                     t9 <= D * m
     */

    t0 += 0xFFFFFED44CBC3ULL & mask;
    t1 += mask;
    t2 += mask;
    t3 += mask;
    t4 += mask;
    t5 += mask;
    t6 += mask;
    t7 += mask;
    t8 += mask;
    t9 += mask >> 8;

    VERIFY_CHECK((t0 & one) == 0);

    /* t0..t8: added <= C/2
     *     t9: added <= D/2
     *
     * Current bounds: t0..t8 <= C * (m + 1/2)
     *                     t9 <= D * (m + 1/2)
     */

    r->n[0] = (t0 >> 1) + ((t1 & one) << 51);
    r->n[1] = (t1 >> 1) + ((t2 & one) << 51);
    r->n[2] = (t2 >> 1) + ((t3 & one) << 51);
    r->n[3] = (t3 >> 1) + ((t4 & one) << 51);
    r->n[4] = (t4 >> 1) + ((t5 & one) << 51);
    r->n[5] = (t5 >> 1) + ((t6 & one) << 51);
    r->n[6] = (t6 >> 1) + ((t7 & one) << 51);
    r->n[7] = (t7 >> 1) + ((t8 & one) << 51);
    r->n[8] = (t8 >> 1) + ((t9 & one) << 51);
    r->n[9] = (t9 >> 1);

    /* t0..t8: shifted right and added <= C/4 + 1/2
     *     t9: shifted right
     *
     * Current bounds: t0..t8 <= C * (m/2 + 1/2)
     *                     t9 <= D * (m/2 + 1/4)
     *
     * Therefore the output magnitude (M) has to be set such that:
     *     t0..t8: C * M >= C * (m/2 + 1/2)
     *         t9: D * M >= D * (m/2 + 1/4)
     *
     * It suffices for all limbs that, for any input magnitude m:
     *     M >= m/2 + 1/2
     *
     * and since we want the smallest such integer value for M:
     *     M == floor(m/2) + 1
     */
}

static SECP256K1_INLINE void secp256k1_fe_storage_cmov(secp256k1_fe_storage *r, const secp256k1_fe_storage *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->n, sizeof(r->n));
    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    r->n[0] = (r->n[0] & mask0) | (a->n[0] & mask1);
    r->n[1] = (r->n[1] & mask0) | (a->n[1] & mask1);
    r->n[2] = (r->n[2] & mask0) | (a->n[2] & mask1);
    r->n[3] = (r->n[3] & mask0) | (a->n[3] & mask1);
    r->n[4] = (r->n[4] & mask0) | (a->n[4] & mask1);
    r->n[5] = (r->n[5] & mask0) | (a->n[5] & mask1);
    r->n[6] = (r->n[6] & mask0) | (a->n[6] & mask1);
    r->n[7] = (r->n[7] & mask0) | (a->n[7] & mask1);
}

static void secp256k1_fe_impl_to_storage(secp256k1_fe_storage *r, const secp256k1_fe *a) {
    r->n[0] = a->n[0] | a->n[1] << 52;
    r->n[1] = a->n[1] >> 12 | a->n[2] << 40;
    r->n[2] = a->n[2] >> 24 | a->n[3] << 28;
    r->n[3] = a->n[3] >> 36 | a->n[4] << 16;
    r->n[4] = a->n[4] >> 48 | a->n[5] << 4 | a->n[6] << 56;
    r->n[5] = a->n[6] >> 8 | a->n[7] << 44;
    r->n[6] = a->n[7] >> 20 | a->n[8] << 32;
    r->n[7] = a->n[8] >> 32 | a->n[9] << 20;
}

static SECP256K1_INLINE void secp256k1_fe_impl_from_storage(secp256k1_fe *r, const secp256k1_fe_storage *a) {
    r->n[0] = a->n[0] & 0xFFFFFFFFFFFFFULL;
    r->n[1] = a->n[0] >> 52 | ((a->n[1] << 12) & 0xFFFFFFFFFFFFFULL);
    r->n[2] = a->n[1] >> 40 | ((a->n[2] << 24) & 0xFFFFFFFFFFFFFULL);
    r->n[3] = a->n[2] >> 28 | ((a->n[3] << 36) & 0xFFFFFFFFFFFFFULL);
    r->n[4] = a->n[3] >> 16 | ((a->n[4] << 48) & 0xFFFFFFFFFFFFFULL);
    r->n[5] = (a->n[4] >> 4) & 0xFFFFFFFFFFFFFULL;
    r->n[6] = a->n[4] >> 56 | ((a->n[5] << 8) & 0xFFFFFFFFFFFFFULL);
    r->n[7] = a->n[5] >> 44 | ((a->n[6] << 20) & 0xFFFFFFFFFFFFFULL);
    r->n[8] = a->n[6] >> 32 | ((a->n[7] << 32) & 0xFFFFFFFFFFFFFULL);
    r->n[9] = a->n[7] >> 20;
}

static void secp256k1_fe_from_signed62(secp256k1_fe *r, const secp256k1_modinv64_signed62 *a) {
    const uint64_t M52 = UINT64_MAX >> 12;
    const uint64_t a0 = a->v[0], a1 = a->v[1], a2 = a->v[2], a3 = a->v[3], a4 = a->v[4],
                   a5 = a->v[5], a6 = a->v[6], a7 = a->v[7], a8 = a->v[8];

    /* The output from secp256k1_modinv64{_var} should be normalized to range [0,modulus), and
     * have limbs in [0,2^62). The modulus is < 2^512, so the top limb must be below 2^(512-62*8).
     */
    VERIFY_CHECK(a0 >> 62 == 0);
    VERIFY_CHECK(a1 >> 62 == 0);
    VERIFY_CHECK(a2 >> 62 == 0);
    VERIFY_CHECK(a3 >> 62 == 0);
    VERIFY_CHECK(a4 >> 62 == 0);
    VERIFY_CHECK(a5 >> 62 == 0);
    VERIFY_CHECK(a6 >> 62 == 0);
    VERIFY_CHECK(a7 >> 62 == 0);
    VERIFY_CHECK(a8 >> 16 == 0);

    r->n[0] =  a0                   & M52;
    r->n[1] = (a0 >> 52 | a1 << 10) & M52;
    r->n[2] = (a1 >> 42 | a2 << 20) & M52;
    r->n[3] = (a2 >> 32 | a3 << 30) & M52;
    r->n[4] = (a3 >> 22 | a4 << 40) & M52;
    r->n[5] = (a4 >> 12 | a5 << 50) & M52;
    r->n[6] = (a5 >>  2)            & M52;
    r->n[7] = (a5 >> 54 | a6 <<  8) & M52;
    r->n[8] = (a6 >> 44 | a7 << 18) & M52;
    r->n[9] = (a7 >> 34 | a8 << 28);
}

static void secp256k1_fe_to_signed62(secp256k1_modinv64_signed62 *r, const secp256k1_fe *a) {
    const uint64_t M62 = UINT64_MAX >> 2;
    const uint64_t a0 = a->n[0], a1 = a->n[1], a2 = a->n[2], a3 = a->n[3], a4 = a->n[4],
                   a5 = a->n[5], a6 = a->n[6], a7 = a->n[7], a8 = a->n[8], a9 = a->n[9];

    r->v[0] = (a0       | a1 << 52) & M62;
    r->v[1] = (a1 >> 10 | a2 << 42) & M62;
    r->v[2] = (a2 >> 20 | a3 << 32) & M62;
    r->v[3] = (a3 >> 30 | a4 << 22) & M62;
    r->v[4] = (a4 >> 40 | a5 << 12) & M62;
    r->v[5] = (a5 >> 50 | a6 <<  2 | a7 << 54) & M62;
    r->v[6] = (a7 >>  8 | a8 << 44) & M62;
    r->v[7] = (a8 >> 18 | a9 << 34) & M62;
    r->v[8] =  a9 >> 28;
}

static const secp256k1_modinv64_modinfo secp256k1_const_modinfo_fe = {
    {{-0x12BB343DLL, 0, 0, 0, 0, 0, 0, 0, 65536}},
    0x37485CAD3E57FCEBLL
};

static void secp256k1_fe_impl_inv(secp256k1_fe *r, const secp256k1_fe *x) {
    secp256k1_fe tmp = *x;
    secp256k1_modinv64_signed62 s;

    secp256k1_fe_normalize(&tmp);
    secp256k1_fe_to_signed62(&s, &tmp);
    secp256k1_modinv64(&s, &secp256k1_const_modinfo_fe);
    secp256k1_fe_from_signed62(r, &s);
}

static void secp256k1_fe_impl_inv_var(secp256k1_fe *r, const secp256k1_fe *x) {
    secp256k1_fe tmp = *x;
    secp256k1_modinv64_signed62 s;

    secp256k1_fe_normalize_var(&tmp);
    secp256k1_fe_to_signed62(&s, &tmp);
    secp256k1_modinv64_var(&s, &secp256k1_const_modinfo_fe);
    secp256k1_fe_from_signed62(r, &s);
}

static int secp256k1_fe_impl_is_square_var(const secp256k1_fe *x) {
    secp256k1_fe tmp;
    secp256k1_modinv64_signed62 s;
    int jac, ret;

    tmp = *x;
    secp256k1_fe_normalize_var(&tmp);
    /* secp256k1_jacobi64_maybe_var cannot deal with input 0. */
    if (secp256k1_fe_is_zero(&tmp)) return 1;
    secp256k1_fe_to_signed62(&s, &tmp);
    jac = secp256k1_jacobi64_maybe_var(&s, &secp256k1_const_modinfo_fe);
    if (jac == 0) {
        /* secp256k1_jacobi64_maybe_var failed to compute the Jacobi symbol. Fall back
         * to computing a square root. This should be extremely rare with random
         * input (except in VERIFY mode, where a lower iteration count is used). */
        secp256k1_fe dummy;
        ret = secp256k1_fe_sqrt(&dummy, &tmp);
    } else {
        ret = jac >= 0;
    }
    return ret;
}

#endif /* SECP256K1_FIELD_REPR_IMPL_H */

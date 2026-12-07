/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

/* Checks the field, scalar and group arithmetic and the point multiplication
 * against test vectors. The expected values in the vectors were computed with
 * Python integers, see tools/tests_arith_generate.py.
 *
 * This program includes the code up to the point multiplication and links the
 * precomputed tables. It does not need the rest of the library. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_EXTERNAL_DEFAULT_CALLBACKS
    #pragma message("Ignoring USE_EXTERNAL_CALLBACKS in tests.")
    #undef USE_EXTERNAL_DEFAULT_CALLBACKS
#endif

#include "../include/secp256k1.h"

#include "util.h"
#include "int128_impl.h"
#include "field_impl.h"
#include "scalar_impl.h"
#include "group_impl.h"
#include "hash_impl.h"
#include "scratch_impl.h"
#include "ecmult_impl.h"
#include "ecmult_const_impl.h"
#include "ecmult_gen_impl.h"

/* The length in bytes of a serialized field element or scalar. */
#define ARITH_BYTES (SECP256K1_CURVE_BITS / 8)

/* All strings are big endian numbers in hex, ARITH_BYTES bytes long. */
struct arith_fe_vector {
    /* Inputs. They can be larger than the field prime. */
    const char *a, *b;
    int a_is_canonical;
    const char *a_mod, *add, *neg, *mul, *sqr, *inv, *half, *sqrt;
    int a_is_square;
    int cmp;
    int addint_k;
    const char *addint;
    int mulint_k;
    const char *mulint;
};

struct arith_scalar_vector {
    /* Inputs. They can be larger than the group order. */
    const char *a, *b;
    int a_overflow;
    const char *a_mod, *add;
    int add_overflow;
    const char *neg, *mul, *inv, *half;
    int is_high;
    const char *split_lo, *split_hi, *lambda_r1, *lambda_r2;
    int shift;
    const char *mul_shift;
};

/* Points are given in affine coordinates. The point at infinity has its flag
 * set and zero coordinates. */
struct arith_ge_vector {
    const char *px, *py;
    int pinf;
    const char *qx, *qy;
    int qinf;
    /* p + q */
    const char *sum_x, *sum_y;
    int sum_inf;
    /* 2 * p */
    const char *dbl_x, *dbl_y;
    int dbl_inf;
    /* The x coordinate of lambda * p. */
    const char *lam_x;
    /* k * p */
    const char *k;
    const char *mul_x, *mul_y;
    int mul_inf;
    /* kg * G */
    const char *kg;
    const char *gen_x, *gen_y;
    int gen_inf;
    /* k * p + kg * G */
    const char *lin_x, *lin_y;
    int lin_inf;
};

#if SECP256K1_CURVE_BITS == 512
#include "tests_arith_vectors_512.h"
#else
#include "tests_arith_vectors_256.h"
#endif

static void arith_parse_hex(unsigned char *out, const char *hex) {
    size_t i;
    CHECK(strlen(hex) == 2 * ARITH_BYTES);
    for (i = 0; i < 2 * ARITH_BYTES; i++) {
        int c = hex[i];
        int digit = (c >= 'a') ? c - 'a' + 10 : c - '0';
        CHECK(digit >= 0 && digit < 16);
        out[i / 2] = (unsigned char)((i & 1) ? (out[i / 2] | digit) : (digit << 4));
    }
}

/* Check that x, which can have any magnitude, has the value given in hex. */
static void arith_check_fe(const secp256k1_fe *x, const char *hex) {
    unsigned char expected[ARITH_BYTES], got[ARITH_BYTES];
    secp256k1_fe t = *x;

    arith_parse_hex(expected, hex);
    secp256k1_fe_normalize(&t);
    secp256k1_fe_get_b32(got, &t);
    CHECK(memcmp(got, expected, ARITH_BYTES) == 0);

    t = *x;
    secp256k1_fe_normalize_var(&t);
    secp256k1_fe_get_b32(got, &t);
    CHECK(memcmp(got, expected, ARITH_BYTES) == 0);
}

/* Set r to a field element with the value of a, with magnitude m, and with
 * limbs close to the largest that magnitude m allows. a must have magnitude 1
 * and m must be in [3,32]. */
static void arith_fe_inflate(secp256k1_fe *r, const secp256k1_fe *a, int m) {
    secp256k1_fe big, neg;

    secp256k1_fe_get_bounds(&big, m - 3);
    neg = big;
    secp256k1_fe_normalize(&neg);
    secp256k1_fe_negate(&neg, &neg, 1);
    *r = *a;
    secp256k1_fe_add(r, &big);
    secp256k1_fe_add(r, &neg);
}

static void arith_test_fe(const struct arith_fe_vector *v) {
    unsigned char a_bytes[ARITH_BYTES], b_bytes[ARITH_BYTES], a_mod_bytes[ARITH_BYTES];
    secp256k1_fe a, b, a8, b8, an, bn, r, t;
    secp256k1_fe_storage s, s2;
    int m, a_is_zero;

    arith_parse_hex(a_bytes, v->a);
    arith_parse_hex(b_bytes, v->b);
    arith_parse_hex(a_mod_bytes, v->a_mod);

    /* Parsing. */
    CHECK(secp256k1_fe_set_b32_limit(&r, a_bytes) == v->a_is_canonical);
    if (v->a_is_canonical) arith_check_fe(&r, v->a);
    secp256k1_fe_set_b32_mod(&a, a_bytes);
    secp256k1_fe_set_b32_mod(&b, b_bytes);
    arith_check_fe(&a, v->a_mod);
    an = a;
    secp256k1_fe_normalize(&an);
    bn = b;
    secp256k1_fe_normalize(&bn);
    a_is_zero = secp256k1_fe_is_zero(&an);

    /* Every magnitude, with and without weak normalization. */
    for (m = 3; m <= 32; m++) {
        arith_fe_inflate(&r, &a, m);
        arith_check_fe(&r, v->a_mod);
        CHECK(secp256k1_fe_normalizes_to_zero(&r) == a_is_zero);
        CHECK(secp256k1_fe_normalizes_to_zero_var(&r) == a_is_zero);
        secp256k1_fe_normalize_weak(&r);
        arith_check_fe(&r, v->a_mod);
    }

    /* Addition and negation. */
    r = a;
    secp256k1_fe_add(&r, &b);
    arith_check_fe(&r, v->add);
    secp256k1_fe_negate(&r, &a, 1);
    arith_check_fe(&r, v->neg);
    secp256k1_fe_add(&r, &a);
    CHECK(secp256k1_fe_normalizes_to_zero(&r));
    CHECK(secp256k1_fe_normalizes_to_zero_var(&r));
    arith_fe_inflate(&t, &a, 31);
    secp256k1_fe_negate_unchecked(&r, &t, 31);
    arith_check_fe(&r, v->neg);

    /* Small integers. */
    r = a;
    secp256k1_fe_add_int(&r, v->addint_k);
    arith_check_fe(&r, v->addint);
    secp256k1_fe_set_int_unchecked(&r, v->addint_k);
    secp256k1_fe_add(&r, &a);
    arith_check_fe(&r, v->addint);
    r = a;
    secp256k1_fe_mul_int_unchecked(&r, v->mulint_k);
    arith_check_fe(&r, v->mulint);

    /* Multiplication and squaring, with inputs of magnitude 1 and 8. */
    arith_fe_inflate(&a8, &a, 8);
    arith_fe_inflate(&b8, &b, 8);
    secp256k1_fe_mul(&r, &a, &b);
    arith_check_fe(&r, v->mul);
    secp256k1_fe_mul(&r, &a8, &b8);
    arith_check_fe(&r, v->mul);
    secp256k1_fe_mul(&r, &a8, &b);
    arith_check_fe(&r, v->mul);
    r = a8;
    secp256k1_fe_mul(&r, &r, &b8);
    arith_check_fe(&r, v->mul);
    secp256k1_fe_sqr(&r, &a);
    arith_check_fe(&r, v->sqr);
    secp256k1_fe_sqr(&r, &a8);
    arith_check_fe(&r, v->sqr);
    r = a8;
    secp256k1_fe_sqr(&r, &r);
    arith_check_fe(&r, v->sqr);

    /* Halving. */
    r = a;
    secp256k1_fe_half(&r);
    arith_check_fe(&r, v->half);
    arith_fe_inflate(&r, &a, 31);
    secp256k1_fe_half(&r);
    arith_check_fe(&r, v->half);

    /* Inversion. */
    secp256k1_fe_inv(&r, &a);
    arith_check_fe(&r, v->inv);
    secp256k1_fe_inv_var(&r, &a);
    arith_check_fe(&r, v->inv);
    secp256k1_fe_inv(&r, &a8);
    arith_check_fe(&r, v->inv);
    secp256k1_fe_inv_var(&r, &a8);
    arith_check_fe(&r, v->inv);

    /* Square roots. */
    CHECK(secp256k1_fe_sqrt(&r, &a) == v->a_is_square);
    arith_check_fe(&r, v->sqrt);
    CHECK(secp256k1_fe_sqrt(&r, &a8) == v->a_is_square);
    arith_check_fe(&r, v->sqrt);
    CHECK(secp256k1_fe_is_square_var(&a) == v->a_is_square);
    CHECK(secp256k1_fe_is_square_var(&a8) == v->a_is_square);

    /* Comparison and parity. */
    CHECK(secp256k1_fe_cmp_var(&an, &bn) == v->cmp);
    CHECK(secp256k1_fe_cmp_var(&bn, &an) == -v->cmp);
    CHECK(secp256k1_fe_equal(&an, &b8) == (v->cmp == 0));
    CHECK(secp256k1_fe_is_odd(&an) == (a_mod_bytes[ARITH_BYTES - 1] & 1));

    /* Storage and conditional moves. */
    secp256k1_fe_to_storage(&s, &an);
    secp256k1_fe_from_storage(&r, &s);
    arith_check_fe(&r, v->a_mod);
    secp256k1_fe_to_storage(&s2, &bn);
    secp256k1_fe_storage_cmov(&s2, &s, 0);
    secp256k1_fe_from_storage(&r, &s2);
    CHECK(secp256k1_fe_cmp_var(&r, &bn) == 0);
    secp256k1_fe_storage_cmov(&s2, &s, 1);
    secp256k1_fe_from_storage(&r, &s2);
    arith_check_fe(&r, v->a_mod);
    r = a;
    secp256k1_fe_cmov(&r, &b8, 0);
    arith_check_fe(&r, v->a_mod);
    r = b8;
    secp256k1_fe_cmov(&r, &a, 1);
    arith_check_fe(&r, v->a_mod);
}

static void arith_check_scalar(const secp256k1_scalar *x, const char *hex) {
    unsigned char expected[ARITH_BYTES], got[ARITH_BYTES];

    arith_parse_hex(expected, hex);
    secp256k1_scalar_get_b32(got, x);
    CHECK(memcmp(got, expected, ARITH_BYTES) == 0);
}

/* Read count bits at the given offset from a big endian number. */
static uint32_t arith_get_bits(const unsigned char *bytes, unsigned int offset, unsigned int count) {
    uint32_t ret = 0;
    unsigned int i;
    for (i = 0; i < count; i++) {
        unsigned int bit = offset + i;
        ret |= (uint32_t)((bytes[ARITH_BYTES - 1 - bit / 8] >> (bit % 8)) & 1) << i;
    }
    return ret;
}

static void arith_test_scalar(const struct arith_scalar_vector *v) {
    static const unsigned int counts[] = {1, 4, 5, 15, 32};
    static const unsigned int bits[] = {0, 1, 63, 64, 65, SECP256K1_CURVE_BITS / 2, SECP256K1_CURVE_BITS - 2};
    unsigned char a_bytes[ARITH_BYTES], b_bytes[ARITH_BYTES], a_mod_bytes[ARITH_BYTES];
    secp256k1_scalar a, b, r, r1, r2, pow2;
    int overflow, a_is_zero, a_is_one;
    unsigned int offset, i, j;

    arith_parse_hex(a_bytes, v->a);
    arith_parse_hex(b_bytes, v->b);
    arith_parse_hex(a_mod_bytes, v->a_mod);

    /* Parsing. */
    secp256k1_scalar_set_b32(&a, a_bytes, &overflow);
    CHECK(overflow == v->a_overflow);
    arith_check_scalar(&a, v->a_mod);
    secp256k1_scalar_set_b32(&b, b_bytes, NULL);
    a_is_zero = 1;
    a_is_one = (a_mod_bytes[ARITH_BYTES - 1] == 1);
    for (i = 0; i < ARITH_BYTES; i++) {
        a_is_zero &= (a_mod_bytes[i] == 0);
        if (i + 1 < ARITH_BYTES) a_is_one &= (a_mod_bytes[i] == 0);
    }
    CHECK(secp256k1_scalar_is_zero(&a) == a_is_zero);
    CHECK(secp256k1_scalar_is_one(&a) == a_is_one);
    CHECK(secp256k1_scalar_set_b32_seckey(&r, a_bytes) == (!v->a_overflow && !a_is_zero));

    /* Bit access. */
    for (i = 0; i < sizeof(counts) / sizeof(counts[0]); i++) {
        for (offset = 0; offset + counts[i] <= SECP256K1_CURVE_BITS; offset += 7) {
            uint32_t expected = arith_get_bits(a_mod_bytes, offset, counts[i]);
            CHECK(secp256k1_scalar_get_bits_var(&a, offset, counts[i]) == expected);
            if ((offset + counts[i] - 1) >> 5 == offset >> 5) {
                CHECK(secp256k1_scalar_get_bits_limb32(&a, offset, counts[i]) == expected);
            }
        }
    }
    CHECK(secp256k1_scalar_is_even(&a) == !(a_mod_bytes[ARITH_BYTES - 1] & 1));
    CHECK(secp256k1_scalar_is_high(&a) == v->is_high);

    /* Addition and negation. */
    CHECK(secp256k1_scalar_add(&r, &a, &b) == v->add_overflow);
    arith_check_scalar(&r, v->add);
    secp256k1_scalar_negate(&r, &a);
    arith_check_scalar(&r, v->neg);
    secp256k1_scalar_add(&r, &r, &a);
    CHECK(secp256k1_scalar_is_zero(&r));
    r = a;
    CHECK(secp256k1_scalar_cond_negate(&r, 1) == -1);
    arith_check_scalar(&r, v->neg);
    r = a;
    CHECK(secp256k1_scalar_cond_negate(&r, 0) == 1);
    arith_check_scalar(&r, v->a_mod);

    /* Multiplication, halving and inversion. */
    secp256k1_scalar_mul(&r, &a, &b);
    arith_check_scalar(&r, v->mul);
    r = a;
    secp256k1_scalar_mul(&r, &r, &b);
    arith_check_scalar(&r, v->mul);
    secp256k1_scalar_half(&r, &a);
    arith_check_scalar(&r, v->half);
    secp256k1_scalar_inverse(&r, &a);
    arith_check_scalar(&r, v->inv);
    secp256k1_scalar_inverse_var(&r, &a);
    arith_check_scalar(&r, v->inv);
    secp256k1_scalar_mul_shift_var(&r, &a, &b, (unsigned int)v->shift);
    arith_check_scalar(&r, v->mul_shift);

    /* Splitting. */
    secp256k1_scalar_split_128(&r1, &r2, &a);
    arith_check_scalar(&r1, v->split_lo);
    arith_check_scalar(&r2, v->split_hi);
    secp256k1_scalar_split_lambda(&r1, &r2, &a);
    arith_check_scalar(&r1, v->lambda_r1);
    arith_check_scalar(&r2, v->lambda_r2);

    /* Adding a power of two to the low half of a. This never overflows. */
    secp256k1_scalar_split_128(&r1, &r2, &a);
    for (i = 0; i < sizeof(bits) / sizeof(bits[0]); i++) {
        secp256k1_scalar_set_int(&pow2, 1);
        for (j = 0; j < bits[i]; j++) {
            secp256k1_scalar_add(&pow2, &pow2, &pow2);
        }
        secp256k1_scalar_add(&pow2, &pow2, &r1);
        r = r1;
        secp256k1_scalar_cadd_bit(&r, bits[i], 0);
        CHECK(secp256k1_scalar_eq(&r, &r1));
        secp256k1_scalar_cadd_bit(&r, bits[i], 1);
        CHECK(secp256k1_scalar_eq(&r, &pow2));
    }

    /* Conditional moves. */
    r = b;
    secp256k1_scalar_cmov(&r, &a, 0);
    CHECK(secp256k1_scalar_eq(&r, &b));
    secp256k1_scalar_cmov(&r, &a, 1);
    arith_check_scalar(&r, v->a_mod);
}

static void arith_load_ge(secp256k1_ge *r, const char *x, const char *y, int inf) {
    unsigned char bytes[ARITH_BYTES];
    secp256k1_fe fx, fy;

    if (inf) {
        secp256k1_ge_set_infinity(r);
        return;
    }
    arith_parse_hex(bytes, x);
    CHECK(secp256k1_fe_set_b32_limit(&fx, bytes));
    arith_parse_hex(bytes, y);
    CHECK(secp256k1_fe_set_b32_limit(&fy, bytes));
    secp256k1_ge_set_xy(r, &fx, &fy);
    CHECK(secp256k1_ge_is_valid_var(r));
}

static void arith_check_gej(const secp256k1_gej *j, const secp256k1_ge *expected) {
    secp256k1_gej t = *j;
    secp256k1_ge got;

    CHECK(secp256k1_gej_is_infinity(j) == secp256k1_ge_is_infinity(expected));
    CHECK(secp256k1_gej_eq_ge_var(j, expected));
    secp256k1_ge_set_gej_var(&got, &t);
    CHECK(secp256k1_ge_eq_var(&got, expected));
    if (!secp256k1_gej_is_infinity(j)) {
        t = *j;
        secp256k1_ge_set_gej(&got, &t);
        CHECK(secp256k1_ge_eq_var(&got, expected));
    }
}

static void arith_test_ge(const struct arith_ge_vector *v, const secp256k1_ecmult_gen_context *ecmult_gen_ctx) {
    unsigned char bytes[ARITH_BYTES], buf[2 * ARITH_BYTES], pub[1 + 2 * ARITH_BYTES];
    secp256k1_ge p, q, sum, dbl, mul, gen, lin, t;
    secp256k1_gej pj, qj, rj;
    secp256k1_ge_storage s;
    secp256k1_scalar k, kg;
    int i, overflow;

    arith_load_ge(&p, v->px, v->py, v->pinf);
    arith_load_ge(&q, v->qx, v->qy, v->qinf);
    arith_load_ge(&sum, v->sum_x, v->sum_y, v->sum_inf);
    arith_load_ge(&dbl, v->dbl_x, v->dbl_y, v->dbl_inf);
    arith_load_ge(&mul, v->mul_x, v->mul_y, v->mul_inf);
    arith_load_ge(&gen, v->gen_x, v->gen_y, v->gen_inf);
    arith_load_ge(&lin, v->lin_x, v->lin_y, v->lin_inf);
    secp256k1_gej_set_ge(&pj, &p);
    secp256k1_gej_set_ge(&qj, &q);

    /* Addition. */
    secp256k1_gej_add_var(&rj, &pj, &qj, NULL);
    arith_check_gej(&rj, &sum);
    secp256k1_gej_add_var(&rj, &qj, &pj, NULL);
    arith_check_gej(&rj, &sum);
    secp256k1_gej_add_ge_var(&rj, &pj, &q, NULL);
    arith_check_gej(&rj, &sum);
    if (!v->qinf) {
        secp256k1_gej_add_ge(&rj, &pj, &q);
        arith_check_gej(&rj, &sum);
    }

    /* Doubling and negation. */
    secp256k1_gej_double_var(&rj, &pj, NULL);
    arith_check_gej(&rj, &dbl);
    rj = pj;
    secp256k1_gej_add_var(&rj, &rj, &pj, NULL);
    arith_check_gej(&rj, &dbl);
    if (!v->pinf) {
        secp256k1_gej_double(&rj, &pj);
        arith_check_gej(&rj, &dbl);
    }
    secp256k1_ge_neg(&t, &p);
    secp256k1_gej_add_ge_var(&rj, &pj, &t, NULL);
    CHECK(secp256k1_gej_is_infinity(&rj));

    /* Multiplication by k, with one doubling and at most one addition per bit. */
    arith_parse_hex(bytes, v->k);
    secp256k1_scalar_set_b32(&k, bytes, &overflow);
    CHECK(!overflow);
    secp256k1_gej_set_infinity(&rj);
    for (i = SECP256K1_CURVE_BITS - 1; i >= 0; i--) {
        secp256k1_gej_double_var(&rj, &rj, NULL);
        if (secp256k1_scalar_get_bits_var(&k, (unsigned int)i, 1)) {
            secp256k1_gej_add_ge_var(&rj, &rj, &p, NULL);
        }
    }
    arith_check_gej(&rj, &mul);

    /* The multiplication functions of the library. */
    arith_parse_hex(bytes, v->kg);
    secp256k1_scalar_set_b32(&kg, bytes, &overflow);
    CHECK(!overflow);
    secp256k1_ecmult(&rj, &pj, &k, NULL);
    arith_check_gej(&rj, &mul);
    secp256k1_ecmult(&rj, &pj, &k, &kg);
    arith_check_gej(&rj, &lin);
    if (!secp256k1_scalar_is_zero(&kg)) {
        secp256k1_ecmult_gen_gej(ecmult_gen_ctx, &rj, &kg);
        arith_check_gej(&rj, &gen);
    }
    secp256k1_ecmult_const_gej(&rj, &p, &k);
    arith_check_gej(&rj, &mul);
    if (!v->pinf && !secp256k1_scalar_is_zero(&k)) {
        secp256k1_fe x;
        CHECK(secp256k1_ecmult_const_xonly(&x, &p.x, NULL, &k, 0));
        arith_check_fe(&x, v->mul_x);
    }

    /* Conversions. */
    secp256k1_ge_to_bytes_ext(buf, &p);
    secp256k1_ge_from_bytes_ext(&t, buf);
    CHECK(secp256k1_ge_eq_var(&t, &p));
    if (!v->pinf) {
        /* The endomorphism keeps y and changes x. */
        secp256k1_ge_mul_lambda(&t, &p);
        arith_check_fe(&t.x, v->lam_x);
        arith_check_fe(&t.y, v->py);
        CHECK(secp256k1_ge_is_valid_var(&t));

        /* Recover y from x and the parity of y. */
        arith_parse_hex(bytes, v->py);
        CHECK(secp256k1_ge_x_on_curve_var(&p.x));
        CHECK(secp256k1_ge_set_xo_var(&t, &p.x, bytes[ARITH_BYTES - 1] & 1));
        CHECK(secp256k1_ge_eq_var(&t, &p));

        secp256k1_ge_to_storage(&s, &p);
        secp256k1_ge_from_storage(&t, &s);
        CHECK(secp256k1_ge_eq_var(&t, &p));
        secp256k1_ge_to_bytes(buf, &p);
        secp256k1_ge_from_bytes(&t, buf);
        CHECK(secp256k1_ge_eq_var(&t, &p));

        /* Compressed and uncompressed serialization. */
        t = p;
        secp256k1_ge_serialize33(&t, pub);
        CHECK(pub[0] == (SECP256K1_TAG_PUBKEY_EVEN | (bytes[ARITH_BYTES - 1] & 1)));
        arith_parse_hex(bytes, v->px);
        CHECK(memcmp(&pub[1], bytes, ARITH_BYTES) == 0);
        CHECK(secp256k1_ge_parse33(&t, pub));
        CHECK(secp256k1_ge_eq_var(&t, &p));
        t = p;
        secp256k1_ge_serialize65(&t, pub);
        CHECK(pub[0] == SECP256K1_TAG_PUBKEY_UNCOMPRESSED);
        CHECK(memcmp(&pub[1], bytes, ARITH_BYTES) == 0);
        arith_parse_hex(bytes, v->py);
        CHECK(memcmp(&pub[1 + ARITH_BYTES], bytes, ARITH_BYTES) == 0);
        CHECK(secp256k1_ge_parse65(&t, pub));
        CHECK(secp256k1_ge_eq_var(&t, &p));
    }
}

/* Callback for the batch multiplications. It cycles through the points and
 * scalars of the group vectors. data points to the number of vectors. */
static int arith_multi_callback(secp256k1_scalar *sc, secp256k1_ge *pt, size_t idx, void *data) {
    const struct arith_ge_vector *v = &arith_ge_vectors[idx % *(const size_t *)data];
    unsigned char bytes[ARITH_BYTES];

    arith_parse_hex(bytes, v->k);
    secp256k1_scalar_set_b32(sc, bytes, NULL);
    arith_load_ge(pt, v->px, v->py, v->pinf);
    return 1;
}

/* Check the batch multiplications: the sum of k * p over all group vectors,
 * taken four times, plus kg * G of the last vector. */
static void arith_test_multi(size_t n_ge) {
    const struct arith_ge_vector *last = &arith_ge_vectors[n_ge - 1];
    /* Enough points for the Pippenger algorithm to use buckets of 5 bits. */
    const size_t n_points = 4 * n_ge;
    unsigned char bytes[ARITH_BYTES];
    secp256k1_scratch *scratch = secp256k1_scratch_create(&default_error_callback, 4 * 1024 * 1024);
    secp256k1_gej sum, rj;
    secp256k1_ge expected, t;
    secp256k1_scalar kg;
    size_t i;

    CHECK(n_points > ECMULT_PIPPENGER_THRESHOLD);
    secp256k1_gej_set_infinity(&sum);
    for (i = 0; i < n_points; i++) {
        const struct arith_ge_vector *v = &arith_ge_vectors[i % n_ge];
        arith_load_ge(&t, v->mul_x, v->mul_y, v->mul_inf);
        secp256k1_gej_add_ge_var(&sum, &sum, &t, NULL);
    }
    arith_load_ge(&t, last->gen_x, last->gen_y, last->gen_inf);
    secp256k1_gej_add_ge_var(&sum, &sum, &t, NULL);
    secp256k1_ge_set_gej_var(&expected, &sum);
    arith_parse_hex(bytes, last->kg);
    secp256k1_scalar_set_b32(&kg, bytes, NULL);

    CHECK(secp256k1_ecmult_multi_simple_var(&rj, &kg, arith_multi_callback, &n_ge, n_points));
    arith_check_gej(&rj, &expected);
    CHECK(secp256k1_ecmult_strauss_batch_single(&default_error_callback, scratch, &rj, &kg, arith_multi_callback, &n_ge, n_points));
    arith_check_gej(&rj, &expected);
    CHECK(secp256k1_ecmult_pippenger_batch_single(&default_error_callback, scratch, &rj, &kg, arith_multi_callback, &n_ge, n_points));
    arith_check_gej(&rj, &expected);
    CHECK(secp256k1_ecmult_multi_var(&default_error_callback, scratch, &rj, &kg, arith_multi_callback, &n_ge, n_points));
    arith_check_gej(&rj, &expected);
    CHECK(secp256k1_ecmult_multi_var(&default_error_callback, NULL, &rj, &kg, arith_multi_callback, &n_ge, n_points));
    arith_check_gej(&rj, &expected);

    secp256k1_scratch_destroy(&default_error_callback, scratch);
}

int main(void) {
    static const unsigned char seed[32] = {
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16,
        17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32
    };
    secp256k1_hash_ctx hash_ctx;
    secp256k1_ecmult_gen_context ecmult_gen_ctx;
    const size_t n_fe = sizeof(arith_fe_vectors) / sizeof(arith_fe_vectors[0]);
    const size_t n_scalar = sizeof(arith_scalar_vectors) / sizeof(arith_scalar_vectors[0]);
    const size_t n_ge = sizeof(arith_ge_vectors) / sizeof(arith_ge_vectors[0]);
    size_t i;

    for (i = 0; i < n_fe; i++) {
        arith_test_fe(&arith_fe_vectors[i]);
    }
    for (i = 0; i < n_scalar; i++) {
        arith_test_scalar(&arith_scalar_vectors[i]);
    }
    /* Run the group vectors without and with blinding of the generator multiplication. */
    secp256k1_hash_ctx_init(&hash_ctx);
    secp256k1_ecmult_gen_context_build(&ecmult_gen_ctx, &hash_ctx);
    for (i = 0; i < n_ge; i++) {
        arith_test_ge(&arith_ge_vectors[i], &ecmult_gen_ctx);
    }
    secp256k1_ecmult_gen_blind(&ecmult_gen_ctx, &hash_ctx, seed);
    for (i = 0; i < n_ge; i++) {
        arith_test_ge(&arith_ge_vectors[i], &ecmult_gen_ctx);
    }
    arith_test_multi(n_ge);
    printf("%lu field, %lu scalar and %lu group vectors passed\n", (unsigned long)n_fe, (unsigned long)n_scalar, (unsigned long)n_ge);
    return EXIT_SUCCESS;
}

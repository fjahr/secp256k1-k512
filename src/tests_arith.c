/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

/* Checks the field and scalar arithmetic against test vectors. The expected
 * values in the vectors were computed with Python integers, see
 * tools/tests_arith_generate.py.
 *
 * This program only includes the field and scalar code. It needs neither the
 * group code nor the precomputed tables. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_EXTERNAL_DEFAULT_CALLBACKS
    #pragma message("Ignoring USE_EXTERNAL_CALLBACKS in tests.")
    #undef USE_EXTERNAL_DEFAULT_CALLBACKS
#endif

#include "util.h"
#include "int128_impl.h"
#include "field_impl.h"

/* The scalar is not implemented for the 512-bit curve yet. */
#if SECP256K1_CURVE_BITS == 512
#define ARITH_NO_SCALAR
#endif

#ifndef ARITH_NO_SCALAR
#include "scalar_impl.h"
#endif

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

#ifndef ARITH_NO_SCALAR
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
#endif

int main(void) {
    const size_t n_fe = sizeof(arith_fe_vectors) / sizeof(arith_fe_vectors[0]);
    const size_t n_scalar = sizeof(arith_scalar_vectors) / sizeof(arith_scalar_vectors[0]);
    size_t i;

    for (i = 0; i < n_fe; i++) {
        arith_test_fe(&arith_fe_vectors[i]);
    }
#ifndef ARITH_NO_SCALAR
    for (i = 0; i < n_scalar; i++) {
        arith_test_scalar(&arith_scalar_vectors[i]);
    }
    printf("%lu field vectors and %lu scalar vectors passed\n", (unsigned long)n_fe, (unsigned long)n_scalar);
#else
    printf("%lu field vectors passed, %lu scalar vectors skipped\n", (unsigned long)n_fe, (unsigned long)n_scalar);
#endif
    return EXIT_SUCCESS;
}

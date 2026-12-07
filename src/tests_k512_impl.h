/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_TESTS_K512_IMPL_H
#define SECP256K1_TESTS_K512_IMPL_H

/* Unit tests for the 512-bit curve that have no shared code with a secp256k1
 * test. tests.c includes this file in place of its own test_fe_mul. */

/* Takes the place of test_fe_mul in tests.c. Checks a field multiplication or
 * squaring against a schoolbook multiplication on bytes and a reduction that
 * uses nothing but 2^512 = fold (mod p). */
static void test_fe_mul(const secp256k1_fe* a, const secp256k1_fe* b, int use_sqr) {
    /* 2^512 - p */
    static const uint64_t fold = 0x12BB343D;
    secp256k1_fe c, an, bn;
    /* The inputs and the result of the field code, big endian. */
    unsigned char a64[64], b64[64], c64[64];
    /* First the columns of the schoolbook product, then its bytes. Little endian. */
    uint32_t col[128];
    /* The reduced product before and after adding fold, little endian. */
    unsigned char r[64], s[64];
    uint64_t carry;
    int i, j;

    c = *a;
    if (use_sqr) {
        secp256k1_fe_sqr(&c, &c);
    } else {
        secp256k1_fe_mul(&c, &c, b);
    }
    an = *a;
    bn = *b;
    secp256k1_fe_normalize_var(&c);
    secp256k1_fe_normalize_var(&an);
    secp256k1_fe_normalize_var(&bn);
    secp256k1_fe_get_b32(a64, &an);
    secp256k1_fe_get_b32(b64, &bn);
    secp256k1_fe_get_b32(c64, &c);

    memset(col, 0, sizeof(col));
    for (i = 0; i < 64; i++) {
        for (j = 0; j < 64; j++) {
            col[i + j] += (uint32_t)a64[63 - i] * b64[63 - j];
        }
    }
    carry = 0;
    for (i = 0; i < 128; i++) {
        carry += col[i];
        col[i] = carry & 0xFF;
        carry >>= 8;
    }
    CHECK(carry == 0);
    /* r = low half + fold * high half */
    for (i = 0; i < 64; i++) {
        carry += col[i] + fold * col[64 + i];
        r[i] = carry & 0xFF;
        carry >>= 8;
    }
    /* What is left in carry counts multiples of 2^512. Fold it in as well. */
    while (carry != 0) {
        carry *= fold;
        for (i = 0; i < 64; i++) {
            carry += r[i];
            r[i] = carry & 0xFF;
            carry >>= 8;
        }
    }
    /* r >= p exactly if r + fold reaches 2^512, and then r - p = r + fold - 2^512. */
    carry = fold;
    for (i = 0; i < 64; i++) {
        carry += r[i];
        s[i] = carry & 0xFF;
        carry >>= 8;
    }
    for (i = 0; i < 64; i++) {
        CHECK(c64[63 - i] == (carry ? s[i] : r[i]));
    }
}

/* Checks key creation, signing and verification against known answers. */
static void run_ecdsa_k512_known_answers(void) {
    size_t i;
    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k512_ecdsa_kat); i++) {
        secp256k1_pubkey pubkey;
        secp256k1_ecdsa_signature sig;
        unsigned char buf[129];
        size_t len = sizeof(buf);

        CHECK(secp256k1_ec_pubkey_create(CTX, &pubkey, secp256k1_tests_k512_ecdsa_kat[i].seckey) == 1);
        CHECK(secp256k1_ec_pubkey_serialize(CTX, buf, &len, &pubkey, SECP256K1_EC_UNCOMPRESSED) == 1);
        CHECK(len == sizeof(buf));
        CHECK(memcmp(buf, secp256k1_tests_k512_ecdsa_kat[i].pubkey, len) == 0);
        CHECK(secp256k1_ecdsa_sign(CTX, &sig, secp256k1_tests_k512_ecdsa_kat[i].msg, secp256k1_tests_k512_ecdsa_kat[i].seckey, NULL, NULL) == 1);
        CHECK(secp256k1_ecdsa_signature_serialize_compact(CTX, buf, &sig) == 1);
        CHECK(memcmp(buf, secp256k1_tests_k512_ecdsa_kat[i].sig, 128) == 0);
        CHECK(secp256k1_ecdsa_verify(CTX, &sig, secp256k1_tests_k512_ecdsa_kat[i].msg, &pubkey) == 1);
    }
}

/* A DER signature of this curve has a sequence length of one byte below 128 and
 * of two bytes from 128 on. Checks both forms around that boundary. */
static void run_ecdsa_k512_der_lengths(void) {
    /* The byte lengths of r and s as DER integers, and the expected total length. */
    static const struct {
        size_t rlen, slen, derlen;
    } cases[] = {
        {1, 1, 8}, {65, 58, 129}, {58, 65, 129}, {65, 59, 131}, {59, 65, 131}, {64, 64, 135}, {65, 65, 137}
    };
    size_t i;
    for (i = 0; i < ARRAY_SIZE(cases); i++) {
        const size_t rlen = cases[i].rlen, slen = cases[i].slen, derlen = cases[i].derlen;
        unsigned char compact[128] = {0};
        unsigned char der[137], der2[138];
        secp256k1_ecdsa_signature sig, sig2;
        size_t len, hdr;

        /* A DER integer of 65 bytes has a zero byte in front of 64 bytes with the top
         * bit set. Shorter ones here start with the byte 0x40. */
        compact[rlen == 65 ? 0 : 64 - rlen] = rlen == 65 ? 0x80 : 0x40;
        compact[64 + (slen == 65 ? 0 : 64 - slen)] = slen == 65 ? 0x80 : 0x40;
        compact[63] |= 1;
        compact[127] |= 1;
        CHECK(secp256k1_ecdsa_signature_parse_compact(CTX, &sig, compact) == 1);

        /* A buffer that is one byte short reports the length. */
        len = derlen - 1;
        CHECK(secp256k1_ecdsa_signature_serialize_der(CTX, der, &len, &sig) == 0);
        CHECK(len == derlen);
        CHECK(secp256k1_ecdsa_signature_serialize_der(CTX, der, &len, &sig) == 1);
        CHECK(len == derlen);
        hdr = derlen - 4 - rlen - slen;
        CHECK(hdr == (4 + rlen + slen >= 128 ? 3u : 2u));
        CHECK(der[0] == 0x30);
        if (hdr == 3) {
            CHECK(der[1] == 0x81);
        }
        CHECK(der[hdr - 1] == 4 + rlen + slen);
        CHECK(der[hdr] == 0x02 && der[hdr + 1] == rlen);
        CHECK(der[hdr + 2 + rlen] == 0x02 && der[hdr + 3 + rlen] == slen);
        CHECK(secp256k1_ecdsa_signature_parse_der(CTX, &sig2, der, len) == 1);
        CHECK(memcmp(&sig, &sig2, sizeof(sig)) == 0);

        /* The other form of the sequence length is not DER. */
        if (hdr == 2) {
            der2[0] = 0x30;
            der2[1] = 0x81;
            memcpy(der2 + 2, der + 1, len - 1);
            CHECK(secp256k1_ecdsa_signature_parse_der(CTX, &sig2, der2, len + 1) == 0);
        } else {
            der2[0] = 0x30;
            memcpy(der2 + 1, der + 2, len - 2);
            CHECK(secp256k1_ecdsa_signature_parse_der(CTX, &sig2, der2, len - 1) == 0);
        }
    }
}

#endif /* SECP256K1_TESTS_K512_IMPL_H */

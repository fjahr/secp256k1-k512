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

#ifdef ENABLE_MODULE_ECDH
/* Checks ECDH with the default hash function against known answers. */
static void test_ecdh_k512_known_answers(void) {
    size_t i;
    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k512_ecdh_kat); i++) {
        secp256k1_pubkey pubkey;
        unsigned char secret[32];

        CHECK(secp256k1_ec_pubkey_parse(CTX, &pubkey, secp256k1_tests_k512_ecdh_kat[i].pubkey, sizeof(secp256k1_tests_k512_ecdh_kat[i].pubkey)) == 1);
        CHECK(secp256k1_ecdh(CTX, secret, &pubkey, secp256k1_tests_k512_ecdh_kat[i].seckey, NULL, NULL) == 1);
        CHECK(memcmp(secret, secp256k1_tests_k512_ecdh_kat[i].secret, sizeof(secret)) == 0);
    }
}
#endif

/* Checks inversions that need more divsteps than 18 of the 20 rounds of the
 * inversion in constant time provide. No input is known that needs the last
 * round. */
static void run_inverse_k512_known_answers(void) {
    static const secp256k1_fe fe_case[2] = SECP256K1_TESTS_K512_INVERSE_FE_CASE;
    static const secp256k1_scalar scalar_case[2] = SECP256K1_TESTS_K512_INVERSE_SCALAR_CASE;
    secp256k1_fe fe;
    secp256k1_scalar scalar;
    int i;

    for (i = 0; i < 2; i++) {
        secp256k1_fe_inv(&fe, &fe_case[i]);
        CHECK(fe_equal(&fe, &fe_case[1 - i]));
        secp256k1_fe_inv_var(&fe, &fe_case[i]);
        CHECK(fe_equal(&fe, &fe_case[1 - i]));
        secp256k1_scalar_inverse(&scalar, &scalar_case[i]);
        CHECK(secp256k1_scalar_eq(&scalar, &scalar_case[1 - i]));
        secp256k1_scalar_inverse_var(&scalar, &scalar_case[i]);
        CHECK(secp256k1_scalar_eq(&scalar, &scalar_case[1 - i]));
    }
}

/* Converts a number of 64 big-endian bytes to signed62 notation. */
static void bytes64_to_signed62(secp256k1_modinv64_signed62 *out, const unsigned char *in) {
    int i;
    memset(out->v, 0, sizeof(out->v));
    for (i = 0; i < 512; i++) {
        out->v[i / 62] |= (int64_t)((in[63 - i / 8] >> (i % 8)) & 1) << (i % 62);
    }
}

/* Checks the modular inversion with moduli of up to 512 bits. run_modinv_tests
 * stops at 256 bits, where the four highest limbs of a modulus are zero. */
static void run_modinv_k512_tests(void) {
    static const int64_t M62 = (int64_t)(UINT64_MAX >> 2);
    size_t i;

    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k512_modinv); i++) {
        secp256k1_modinv64_signed62 x, inverse, out;
        secp256k1_modinv64_modinfo m;
        int round, var, j;

        bytes64_to_signed62(&x, secp256k1_tests_k512_modinv[i].x);
        bytes64_to_signed62(&inverse, secp256k1_tests_k512_modinv[i].inverse);
        bytes64_to_signed62(&m.modulus, secp256k1_tests_k512_modinv[i].modulus);
        m.modulus_inv62 = modinv2p64(m.modulus.v[0]) & M62;

        for (round = 0; round < 4; round++) {
            for (var = 0; var < 2; var++) {
                out = x;
                (var ? secp256k1_modinv64_var : secp256k1_modinv64)(&out, &m);
                for (j = 0; j < 9; j++) CHECK(out.v[j] == inverse.v[j]);
                (var ? secp256k1_modinv64_var : secp256k1_modinv64)(&out, &m);
                for (j = 0; j < 9; j++) CHECK(out.v[j] == x.v[j]);
            }
            /* Change the sign of limbs of the modulus without changing its value. */
            for (j = 0; j < 16; j++) {
                int pos = testrand_int(8);
                if (m.modulus.v[pos] > 0 && m.modulus.v[pos + 1] <= M62) {
                    m.modulus.v[pos] -= (M62 + 1);
                    m.modulus.v[pos + 1] += 1;
                } else if (m.modulus.v[pos] < 0 && m.modulus.v[pos + 1] >= -M62) {
                    m.modulus.v[pos] += (M62 + 1);
                    m.modulus.v[pos + 1] -= 1;
                }
            }
        }
    }
}

/* Checks secp256k1_tagged_sha512 against a known answer. */
static void run_tagged_sha512_api_tests(void) {
    /* SHA512(SHA512("tag") || SHA512("tag") || "msg") */
    static const unsigned char expected[64] = {
        0xf2, 0x63, 0xb0, 0xce, 0xd2, 0x4d, 0x3c, 0x7d, 0x0a, 0xb6, 0x60, 0xc8, 0x54, 0xb8, 0xf9, 0x5d,
        0x23, 0xfa, 0x1b, 0xd8, 0x3f, 0x7c, 0x83, 0x14, 0xae, 0x1e, 0x7f, 0xd5, 0xe0, 0x32, 0x6e, 0x88,
        0x57, 0x9f, 0xe5, 0xa1, 0x08, 0xf1, 0x04, 0x12, 0x7c, 0x00, 0xf6, 0x44, 0x75, 0xdb, 0x38, 0x8f,
        0xdf, 0x82, 0x3a, 0x77, 0xc7, 0x3a, 0x35, 0x49, 0x76, 0xc9, 0x39, 0x85, 0x90, 0x35, 0xef, 0x70
    };
    static const unsigned char tag[3] = {'t', 'a', 'g'};
    static const unsigned char msg[3] = {'m', 's', 'g'};
    unsigned char hash64[64];

    CHECK(secp256k1_tagged_sha512(CTX, hash64, tag, sizeof(tag), msg, sizeof(msg)) == 1);
    CHECK(memcmp(hash64, expected, sizeof(hash64)) == 0);
    CHECK_ILLEGAL(CTX, secp256k1_tagged_sha512(CTX, NULL, tag, sizeof(tag), msg, sizeof(msg)));
    CHECK_ILLEGAL(CTX, secp256k1_tagged_sha512(CTX, hash64, NULL, 0, msg, sizeof(msg)));
    CHECK_ILLEGAL(CTX, secp256k1_tagged_sha512(CTX, hash64, tag, sizeof(tag), NULL, 0));
}

#endif /* SECP256K1_TESTS_K512_IMPL_H */

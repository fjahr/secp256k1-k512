/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_MUSIG_TESTS_K512_H
#define SECP256K1_MODULE_MUSIG_TESTS_K512_H

/* Known answers for MuSig2 on the 512-bit curve. They take the place of the
 * BIP-327 test vectors. tools/tests_vectors_k512_generate.py computes them.
 * Each one is a session of two signers without tweaks. */
static void musig_k512_known_answers(void) {
    size_t i;
    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k512_musig_kat); i++) {
        secp256k1_keypair keypair[2];
        secp256k1_pubkey pk[2];
        const secp256k1_pubkey *pk_ptr[2];
        secp256k1_xonly_pubkey agg_pk;
        secp256k1_musig_keyagg_cache keyagg_cache;
        secp256k1_musig_secnonce secnonce[2];
        secp256k1_musig_pubnonce pubnonce[2];
        const secp256k1_musig_pubnonce *pubnonce_ptr[2];
        secp256k1_musig_aggnonce aggnonce;
        secp256k1_musig_session session;
        secp256k1_musig_partial_sig partial_sig[2];
        const secp256k1_musig_partial_sig *partial_sig_ptr[2];
        unsigned char buf[2 * (SECP256K1_FE_BYTES + 1)];
        unsigned char sig[SECP256K1_FE_BYTES + SECP256K1_SCALAR_BYTES];
        int j;

        for (j = 0; j < 2; j++) {
            CHECK(create_keypair_and_pk(&keypair[j], &pk[j], secp256k1_tests_k512_musig_kat[i].seckey[j]));
            pk_ptr[j] = &pk[j];
            pubnonce_ptr[j] = &pubnonce[j];
            partial_sig_ptr[j] = &partial_sig[j];
        }
        CHECK(secp256k1_musig_pubkey_agg(CTX, &agg_pk, &keyagg_cache, pk_ptr, 2) == 1);
        CHECK(secp256k1_xonly_pubkey_serialize(CTX, buf, &agg_pk) == 1);
        CHECK(memcmp(buf, secp256k1_tests_k512_musig_kat[i].agg_pk, SECP256K1_FE_BYTES) == 0);

        for (j = 0; j < 2; j++) {
            unsigned char secrand[SECP256K1_SCALAR_BYTES];
            /* nonce_gen zeroes the randomness that it is given. */
            memcpy(secrand, secp256k1_tests_k512_musig_kat[i].secrand[j], sizeof(secrand));
            CHECK(secp256k1_musig_nonce_gen(CTX, &secnonce[j], &pubnonce[j], secrand, secp256k1_tests_k512_musig_kat[i].seckey[j], &pk[j], secp256k1_tests_k512_musig_kat[i].msg, &keyagg_cache, NULL) == 1);
            CHECK(secp256k1_musig_pubnonce_serialize(CTX, buf, &pubnonce[j]) == 1);
            CHECK(memcmp(buf, secp256k1_tests_k512_musig_kat[i].pubnonce[j], sizeof(buf)) == 0);
        }
        CHECK(secp256k1_musig_nonce_agg(CTX, &aggnonce, pubnonce_ptr, 2) == 1);
        CHECK(secp256k1_musig_aggnonce_serialize(CTX, buf, &aggnonce) == 1);
        CHECK(memcmp(buf, secp256k1_tests_k512_musig_kat[i].aggnonce, sizeof(buf)) == 0);
        CHECK(secp256k1_musig_nonce_process(CTX, &session, &aggnonce, secp256k1_tests_k512_musig_kat[i].msg, &keyagg_cache) == 1);

        for (j = 0; j < 2; j++) {
            CHECK(secp256k1_musig_partial_sign(CTX, &partial_sig[j], &secnonce[j], &keypair[j], &keyagg_cache, &session) == 1);
            CHECK(secp256k1_musig_partial_sig_verify(CTX, &partial_sig[j], &pubnonce[j], &pk[j], &keyagg_cache, &session) == 1);
            CHECK(secp256k1_musig_partial_sig_serialize(CTX, buf, &partial_sig[j]) == 1);
            CHECK(memcmp(buf, secp256k1_tests_k512_musig_kat[i].partial_sig[j], SECP256K1_SCALAR_BYTES) == 0);
        }
        CHECK(secp256k1_musig_partial_sig_agg(CTX, sig, &session, partial_sig_ptr, 2) == 1);
        CHECK(memcmp(sig, secp256k1_tests_k512_musig_kat[i].sig, sizeof(sig)) == 0);
        CHECK(secp256k1_schnorrsig_verify(CTX, sig, secp256k1_tests_k512_musig_kat[i].msg, SECP256K1_SCALAR_BYTES, &agg_pk) == 1);
    }
}

#endif /* SECP256K1_MODULE_MUSIG_TESTS_K512_H */

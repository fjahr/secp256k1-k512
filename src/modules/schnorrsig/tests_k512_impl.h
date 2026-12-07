/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SCHNORRSIG_TESTS_K512_H
#define SECP256K1_MODULE_SCHNORRSIG_TESTS_K512_H

/* Known answers for the Schnorr signature scheme of the 512-bit curve. They
 * take the place of the BIP-340 test vectors. tools/tests_vectors_k512_generate.py
 * computes them. */
static void test_schnorrsig_bip_vectors(void) {
    size_t i;
    const unsigned char *pk = secp256k1_tests_k512_schnorrsig_valid[0].pubkey;

    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k512_schnorrsig_valid); i++) {
        const unsigned char *aux = secp256k1_tests_k512_schnorrsig_valid[i].has_aux ? secp256k1_tests_k512_schnorrsig_valid[i].aux : NULL;
        test_schnorrsig_bip_vectors_check_signing(secp256k1_tests_k512_schnorrsig_valid[i].seckey, secp256k1_tests_k512_schnorrsig_valid[i].pubkey, aux, secp256k1_tests_k512_schnorrsig_valid[i].msg, secp256k1_tests_k512_schnorrsig_valid[i].msglen, secp256k1_tests_k512_schnorrsig_valid[i].sig);
        test_schnorrsig_bip_vectors_check_verify(secp256k1_tests_k512_schnorrsig_valid[i].pubkey, secp256k1_tests_k512_schnorrsig_valid[i].msg, secp256k1_tests_k512_schnorrsig_valid[i].msglen, secp256k1_tests_k512_schnorrsig_valid[i].sig, 1);
    }
    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k512_schnorrsig_invalid); i++) {
        test_schnorrsig_bip_vectors_check_verify(pk, secp256k1_tests_k512_schnorrsig_invalid[i].msg, secp256k1_tests_k512_schnorrsig_invalid[i].msglen, secp256k1_tests_k512_schnorrsig_invalid[i].sig, 0);
    }
    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_k512_xonly_invalid); i++) {
        secp256k1_xonly_pubkey pk_parsed;
        CHECK(!secp256k1_xonly_pubkey_parse(CTX, &pk_parsed, secp256k1_tests_k512_xonly_invalid[i]));
    }
}

#endif /* SECP256K1_MODULE_SCHNORRSIG_TESTS_K512_H */

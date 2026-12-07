#!/usr/bin/env python3
# Distributed under the MIT software license, see the accompanying
# file COPYING or https://www.opensource.org/licenses/mit-license.php.
"""Generate the Silent Payments test vectors of the 512-bit curve.

The test cases are those of BIP 352. A model of the scheme in Python integers
and hashlib first runs with the parameters of BIP 352 and has to reproduce
every output, tweak and signature of the BIP's vectors. Then the same model
runs with the parameters of the 512-bit variant on the same cases, with every
secret key replaced by one for the 512-bit curve.

The variant differs from BIP 352 in the curve, in the hash function, which is
SHA-512, in the tags, which start with BIP0352-k512, and in the sizes of keys,
points and hashes. Outpoints keep their 36 bytes. The signatures in the
vectors are those of the schnorrsig module for the 512-bit curve.

Usage: tests_silentpayments_k512_generate.py <BIP 352 JSON> > src/modules/silentpayments/vectors_k512.h
       tests_silentpayments_k512_generate.py --example
"""

import hashlib
import itertools
import json
import sys

from tests_arith_generate import CURVES, pt_add, pt_mul
from tests_silentpayments_generate import (
    MAX_INPUTS_PER_TEST_CASE, MAX_LABELS_PER_TEST_CASE, MAX_OUTPUTS_PER_TEST_CASE,
    MAX_PERMUTATIONS_PER_SENDING_TEST_CASE, MAX_RECEIVE_SUBTESTS,
    MAX_RECIPIENT_ENTRIES_PER_TEST_CASE, gen_byte_array, gen_key_material, gen_labels, gen_outputs,
    gen_recipient_addr_material, gen_sending_outputs, get_pubkey_from_input, smallest_outpoint)
import tests_vectors_k512_generate

K_MAX = 2323


class Scheme:
    """Silent Payments and Schnorr signatures over one curve with one hash function."""

    def __init__(self, bits, hashfn, tag_prefix, schnorr_prefix):
        curve = CURVES[bits]
        self.p, self.n, self.g, self.b = curve["p"], curve["n"], curve["g"], curve["b"]
        self.nbytes = bits // 8
        self.hashfn = hashfn
        self.tag_prefix = tag_prefix
        self.schnorr_prefix = schnorr_prefix
        assert self.p % 4 == 3
        # A table of j * 16^i * G makes the many multiplications of G cheap.
        self.table = []
        base = self.g
        for _ in range(2 * self.nbytes):
            row = [None]
            for _ in range(15):
                row.append(pt_add(self.p, row[-1], base))
            self.table.append(row)
            base = pt_add(self.p, row[15], base)
        self.cache = {}

    def ser(self, v):
        return v.to_bytes(self.nbytes, "big")

    def tagged_hash(self, tag, *parts):
        t = self.hashfn(tag).digest()
        return self.hashfn(t + t + b"".join(parts)).digest()

    def add(self, a, b):
        return pt_add(self.p, a, b)

    def neg(self, pt):
        return pt[0], -pt[1] % self.p

    def mul(self, k, pt):
        return pt_mul(self.p, k % self.n, pt)

    def mul_g(self, k):
        if k not in self.cache:
            acc, i, v = None, 0, k
            while v:
                acc = pt_add(self.p, acc, self.table[i][v & 15])
                v >>= 4
                i += 1
            self.cache[k] = acc
        return self.cache[k]

    def lift_x(self, x):
        """The point with the given x and an even y, or None."""
        rhs = (x**3 + self.b) % self.p
        y = pow(rhs, (self.p + 1) // 4, self.p)
        if x >= self.p or y * y % self.p != rhs:
            return None
        return (x, y) if y % 2 == 0 else (x, self.p - y)

    def compressed(self, pt):
        return bytes([2 + (pt[1] & 1)]) + self.ser(pt[0])

    def xonly(self, pt):
        return self.ser(pt[0])

    def parse(self, data):
        assert len(data) == self.nbytes + 1 and data[0] in (2, 3)
        pt = self.lift_x(int.from_bytes(data[1:], "big"))
        assert pt is not None
        return pt if data[0] == 2 else self.neg(pt)

    def hash_to_scalar(self, name, *parts):
        """A tagged hash as scalar. BIP 352 fails if it is zero or not below the group order."""
        v = int.from_bytes(self.tagged_hash(self.tag_prefix + name, *parts), "big")
        assert 0 < v < self.n
        return v

    def input_hash(self, outpoint, pubkey_sum):
        assert len(outpoint) == 36
        return self.hash_to_scalar(b"/Inputs", outpoint, self.compressed(pubkey_sum))

    def output_tweak(self, shared_secret, k):
        return self.hash_to_scalar(b"/SharedSecret", self.compressed(shared_secret), k.to_bytes(4, "big"))

    def label(self, scan_key, m):
        """The tweak and the point of the label m."""
        tweak = self.hash_to_scalar(b"/Label", self.ser(scan_key), m.to_bytes(4, "big"))
        return tweak, self.mul_g(tweak)

    def spend_pubkey(self, spend_key, scan_key, m):
        pub = self.mul_g(spend_key)
        return pub if m is None else self.add(pub, self.label(scan_key, m)[1])

    def sender_secret(self, plain, taproot, outpoint):
        """Sum of the input keys times the input hash, or None if the sum is zero."""
        a = sum(plain)
        for d in taproot:
            a += self.n - d if self.mul_g(d)[1] & 1 else d
        a %= self.n
        if a == 0:
            return None
        return a * self.input_hash(outpoint, self.mul_g(a)) % self.n

    def candidates(self, secret, entries):
        """The output of entry i at position k of its group, for every i and k.

        An entry is a scan public key, a spend public key and the number of
        outputs it asks for. Entries with the same scan public key form a
        group."""
        sizes = {}
        for scan, _, count in entries:
            sizes[scan] = sizes.get(scan, 0) + count
        table = {}
        for scan, size in sizes.items():
            shared_secret = self.mul(secret, scan)
            for k in range(size):
                tweak_point = self.mul_g(self.output_tweak(shared_secret, k))
                for i, (entry_scan, spend, _) in enumerate(entries):
                    if entry_scan == scan:
                        table[(i, k)] = self.add(spend, tweak_point)
        return table

    def arrangements(self, entries):
        """Every way to give the outputs of each group the positions 0, 1, 2 and so on.

        BIP 352 leaves the order within a group open. The first arrangement is
        the one of the library, which keeps the order of the recipients. An
        empty list means that a group is over the limit and sending fails."""
        groups = {}
        for i, (scan, _, count) in enumerate(entries):
            groups.setdefault(scan, []).extend([i] * count)
        per_group = []
        for members in groups.values():
            if len(members) > K_MAX:
                return []
            if len(set(members)) == 1:
                orders = [tuple(members)]
            else:
                orders = sorted(set(itertools.permutations(members)), key=lambda o: o != tuple(members))
            per_group.append([[(i, k) for k, i in enumerate(order)] for order in orders])
        return [sum(choice, []) for choice in itertools.product(*per_group)]

    def scan(self, scan_key, spend_pubkey, labels, pubkey_sum, outpoint, outputs):
        """The outputs that the recipient finds, as (x-only output, tweak, label) in order of k."""
        shared_secret = self.mul(scan_key * self.input_hash(outpoint, pubkey_sum), pubkey_sum)
        label_points = [(m,) + self.label(scan_key, m) for m in dict.fromkeys(labels)]
        found = []
        present = set(outputs)
        for k in range(min(len(outputs), K_MAX)):
            tweak = self.output_tweak(shared_secret, k)
            unlabeled = self.add(spend_pubkey, self.mul_g(tweak))
            matches = []
            if self.xonly(unlabeled) in present:
                matches.append((self.xonly(unlabeled), tweak, None))
            for m, label_tweak, label_point in label_points:
                labeled = self.add(unlabeled, label_point)
                if self.xonly(labeled) in present:
                    matches.append((self.xonly(labeled), (tweak + label_tweak) % self.n, m))
            # The vectors must not depend on which of several matches wins.
            assert len(matches) <= 1
            if not matches:
                break
            found.append(matches[0])
        return found

    def schnorr_sign(self, seckey, msg, aux):
        """BIP 340 signing with the hash function and the tags of this scheme."""
        d = seckey
        pub = self.mul_g(d)
        if pub[1] & 1:
            d = self.n - d
        mask = self.tagged_hash(self.schnorr_prefix + b"/aux", aux)
        t = bytes(x ^ y for x, y in zip(self.ser(d), mask))
        k = int.from_bytes(self.tagged_hash(self.schnorr_prefix + b"/nonce", t, self.ser(pub[0]), msg), "big") % self.n
        assert k != 0
        big_r = self.mul_g(k)
        if big_r[1] & 1:
            k = self.n - k
        e = int.from_bytes(self.tagged_hash(self.schnorr_prefix + b"/challenge", self.ser(big_r[0]), self.ser(pub[0]), msg), "big") % self.n
        return self.ser(big_r[0]) + self.ser((k + e * d) % self.n)


BIP352 = Scheme(256, hashlib.sha256, b"BIP0352", b"BIP0340")
VARIANT = Scheme(512, hashlib.sha512, b"BIP0352-k512", b"secp512k1")


def map_key(d):
    """A secret key for the 512-bit curve in place of the secp256k1 key d.

    The public keys of both have the same parity of y, and keys that are
    negations of each other stay negations of each other. Vectors with
    Taproot keys or with keys that sum to zero keep their meaning that way."""
    assert 0 < d < BIP352.n
    rep = min(d, BIP352.n - d)
    odd = BIP352.mul_g(rep)[1] & 1
    for counter in range(256):
        digest = hashlib.sha512(b"secp256k1-k512/silentpayments/key" + BIP352.ser(rep) + bytes([counter])).digest()
        s = int.from_bytes(digest, "big") % VARIANT.n
        if s != 0 and VARIANT.mul_g(s)[1] & 1 == odd:
            return s if d == rep else VARIANT.n - s
    raise AssertionError


def map_output(xonly):
    """An unrelated x-only key for the 512-bit curve in place of an unrelated secp256k1 one."""
    digest = hashlib.sha512(b"secp256k1-k512/silentpayments/output" + xonly).digest()
    return VARIANT.xonly(VARIANT.mul_g(1 + int.from_bytes(digest, "big") % (VARIANT.n - 1)))


def addresses(vectors):
    """The secret keys and the label behind every address that the recipients of the vectors use."""
    known = {}
    for vector in vectors:
        for recv in vector["receiving"]:
            material = recv["given"]["key_material"]
            scan, spend = int(material["scan_priv_key"], 16), int(material["spend_priv_key"], 16)
            for m in [None] + recv["given"]["labels"]:
                pubkeys = BIP352.compressed(BIP352.mul_g(scan)), BIP352.compressed(BIP352.spend_pubkey(spend, scan, m))
                known[pubkeys] = scan, spend, m
    return known


def reduce_inputs(sending):
    """Secret keys of the eligible inputs, split as in tests_silentpayments_generate.py."""
    plain, taproot = [], []
    expected = sending["expected"]["input_pub_keys"]
    for vin in sending["given"]["vin"]:
        if len(plain) + len(taproot) < len(expected):
            pubkey = get_pubkey_from_input(vin, expected[len(plain) + len(taproot)])
            seckey = int(vin["private_key"], 16)
            if len(pubkey) == 33:
                assert BIP352.compressed(BIP352.mul_g(seckey)) == pubkey
                plain.append(seckey)
            elif len(pubkey) == 32:
                assert BIP352.xonly(BIP352.mul_g(seckey)) == pubkey
                taproot.append(seckey)
    return plain, taproot


def run_case(scheme, case):
    """All expected values of one test case under one scheme.

    A case holds secret keys as integers, so that it does not depend on the
    curve. The outputs that a recipient scans are named by the entry and the
    position that produced them, or hold the bytes of an unrelated key."""
    plain, taproot = case["plain"], case["taproot"]
    entries = [(scheme.mul_g(scan), scheme.spend_pubkey(spend, scan, m), count) for scan, spend, m, count in case["entries"]]
    secret = scheme.sender_secret(plain, taproot, case["outpoint"])
    table = scheme.candidates(secret, entries) if secret is not None else {}
    arrangements = scheme.arrangements(entries) if secret is not None else []
    output_sets = []
    for arrangement in arrangements:
        outputs = sorted(scheme.xonly(table[slot]) for slot in arrangement)
        if outputs not in output_sets:
            output_sets.append(outputs)
    pubkeys = [scheme.mul_g(d) for d in plain] + [scheme.lift_x(scheme.mul_g(d)[0]) for d in taproot]
    pubkey_sum = None
    for pubkey in pubkeys:
        pubkey_sum = scheme.add(pubkey_sum, pubkey)
    msg, aux = scheme.hashfn(b"message").digest(), scheme.hashfn(b"random auxiliary data").digest()
    receiving = []
    for recv in case["receiving"]:
        outputs = [scheme.xonly(table[o]) if isinstance(o, tuple) else o[scheme.nbytes] for o in recv["outputs"]]
        found = []
        if pubkey_sum is not None:
            found = scheme.scan(recv["scan"], scheme.mul_g(recv["spend"]), recv["labels"], pubkey_sum, case["outpoint"], outputs)
        signatures = [scheme.schnorr_sign((recv["spend"] + tweak) % scheme.n, msg, aux) for _, tweak, _ in found]
        receiving.append({"outputs": outputs, "found": found, "signatures": signatures})
    return {"entries": entries, "table": table, "output_sets": output_sets, "receiving": receiving}


def load_case(vector, known):
    """Reduce a vector of BIP 352 to a case and check the model against it."""
    assert len(vector["sending"]) == 1
    sending = vector["sending"][0]
    plain, taproot = reduce_inputs(sending)
    outpoint = smallest_outpoint([(vin["txid"], vin["vout"]) for vin in sending["given"]["vin"]])
    entries = []
    for recipient in sending["given"]["recipients"]:
        pubkeys = bytes.fromhex(recipient["scan_pub_key"]), bytes.fromhex(recipient["spend_pub_key"])
        entries.append(known[pubkeys] + (recipient.get("count", 1),))
    case = {"plain": plain, "taproot": taproot, "outpoint": outpoint, "entries": entries, "receiving": []}

    # The outputs that a recipient scans come from the sender or are unrelated.
    partial = run_case(BIP352, case)
    slots = {BIP352.xonly(pt): slot for slot, pt in partial["table"].items()}
    for recv in vector["receiving"]:
        material = recv["given"]["key_material"]
        outputs = [bytes.fromhex(o) for o in recv["given"]["outputs"]]
        case["receiving"].append({
            "scan": int(material["scan_priv_key"], 16),
            "spend": int(material["spend_priv_key"], 16),
            "labels": recv["given"]["labels"],
            "outputs": [slots.get(o, {BIP352.nbytes: o, VARIANT.nbytes: map_output(o)}) for o in outputs],
            "full_check": "outputs" in recv["expected"],
        })

    # The model has to reproduce the vector.
    result = run_case(BIP352, case)
    assert sorted(result["output_sets"]) == sorted(sorted(bytes.fromhex(o) for o in s) for s in sending["expected"]["outputs"] if s)
    for recv, got in zip(vector["receiving"], result["receiving"]):
        expected = recv["expected"]
        if "outputs" in expected:
            want = sorted((o["pub_key"], o["priv_key_tweak"], o["signature"]) for o in expected["outputs"])
            have = sorted((o.hex(), BIP352.ser(tweak).hex(), sig.hex()) for (o, tweak, _), sig in zip(got["found"], got["signatures"]))
            assert want == have
        else:
            assert len(got["found"]) == expected["n_outputs"]
    return case, result


def map_case(case):
    """The same case with keys for the 512-bit curve."""
    return {
        "plain": [map_key(d) for d in case["plain"]],
        "taproot": [map_key(d) for d in case["taproot"]],
        "outpoint": case["outpoint"],
        "entries": [(map_key(scan), map_key(spend), m, count) for scan, spend, m, count in case["entries"]],
        "receiving": [dict(recv, scan=map_key(recv["scan"]), spend=map_key(recv["spend"])) for recv in case["receiving"]],
    }


def same_shape(a, b):
    """Whether two results have as many output sets and find the same outputs with the same labels."""
    if len(a["output_sets"]) != len(b["output_sets"]):
        return False
    for recv_a, recv_b in zip(a["receiving"], b["receiving"]):
        index_a = [recv_a["outputs"].index(o) for o, _, _ in recv_a["found"]]
        index_b = [recv_b["outputs"].index(o) for o, _, _ in recv_b["found"]]
        if index_a != index_b or [m for _, _, m in recv_a["found"]] != [m for _, _, m in recv_b["found"]]:
            return False
    return True


PREAMBLE = """/* Note: this file was autogenerated using tests_silentpayments_k512_generate.py. Do not edit. */

#include <stddef.h>

#define MAX_INPUTS_PER_TEST_CASE  {max_inputs}
#define MAX_OUTPUTS_PER_TEST_CASE {max_outputs}
#define MAX_RECIPIENT_ENTRIES_PER_TEST_CASE {max_entries}
#define MAX_LABELS_PER_TEST_CASE  {max_labels}
#define MAX_PERMUTATIONS_PER_SENDING_TEST_CASE {max_permutations}
#define MAX_RECEIVE_SUBTESTS {max_subtests}

struct bip352_recipient_addressdata {{
    unsigned char scan_pubkey[65];
    unsigned char spend_pubkey[65];
    size_t count;
}};

struct bip352_receive_subtest {{
    /* Given recipient data */
    unsigned char scan_seckey[64];
    unsigned char spend_seckey[64];
    size_t num_to_scan_outputs;
    unsigned char to_scan_outputs[MAX_OUTPUTS_PER_TEST_CASE][64];
    size_t num_labels;
    unsigned int label_integers[MAX_LABELS_PER_TEST_CASE];

    /* Expected recipient data */
    size_t full_check; /* 1..detailed check against tweaks and signatures, 0..only check found outputs count */
    size_t num_found_output_pubkeys;
    unsigned char found_output_pubkeys[MAX_OUTPUTS_PER_TEST_CASE][64];
    unsigned char found_seckey_tweaks[MAX_OUTPUTS_PER_TEST_CASE][64];
    unsigned char found_signatures[MAX_OUTPUTS_PER_TEST_CASE][128];
}};

struct bip352_test_vector {{
    /* Inputs (private keys / public keys + smallest outpoint) */
    size_t num_plain_inputs;
    unsigned char plain_seckeys[MAX_INPUTS_PER_TEST_CASE][64];
    unsigned char plain_pubkeys[MAX_INPUTS_PER_TEST_CASE][65];
    size_t num_taproot_inputs;
    unsigned char taproot_seckeys[MAX_INPUTS_PER_TEST_CASE][64];
    unsigned char xonly_pubkeys[MAX_INPUTS_PER_TEST_CASE][64];
    unsigned char outpoint_smallest[36];

    /* Given sender data (pubkeys encoded per output address to send to) */
    size_t num_outputs;
    size_t num_recipient_entries;
    struct bip352_recipient_addressdata recipient_pubkeys[MAX_RECIPIENT_ENTRIES_PER_TEST_CASE];

    /* Expected sender data */
    size_t num_output_sets;
    size_t num_recipient_outputs;
    unsigned char recipient_outputs[MAX_PERMUTATIONS_PER_SENDING_TEST_CASE][MAX_OUTPUTS_PER_TEST_CASE][64];

    size_t num_receive_subtests;
    struct bip352_receive_subtest receive_subtests[MAX_RECEIVE_SUBTESTS];
}};
"""


def emit_case(comment, number, case, result):
    """One entry of the vector table, in the layout of tests_silentpayments_generate.py."""
    s = VARIANT
    out = f"    /* ----- {comment} ({number}) ----- */\n"
    out += "    {\n"
    out += gen_key_material([s.ser(d).hex() for d in case["plain"]], "input plain seckeys", prepend_count=True)
    out += gen_key_material([s.compressed(s.mul_g(d)).hex() for d in case["plain"]], "input plain pubkeys")
    out += gen_key_material([s.ser(d).hex() for d in case["taproot"]], "input taproot seckeys", prepend_count=True)
    out += gen_key_material([s.xonly(s.mul_g(d)).hex() for d in case["taproot"]], "input x-only pubkeys")
    out += "        /* smallest outpoint */\n"
    out += f"        {gen_byte_array(case['outpoint'].hex())},\n"
    out += gen_recipient_addr_material([
        {"scan_pub_key": s.compressed(scan).hex(), "spend_pub_key": s.compressed(spend).hex(), "count": count}
        for scan, spend, count in result["entries"]])
    out += gen_sending_outputs([[o.hex() for o in outputs] for outputs in result["output_sets"]] or [[]],
                               "recipient outputs", prepend_count=True)
    out += f"        {len(case['receiving'])}, /* number of receive subtests */\n"
    out += "        {\n"
    for recv, got in zip(case["receiving"], result["receiving"]):
        out += "        {\n"
        out += "        /* recipient data (scan and spend seckeys) */\n"
        out += f"        {gen_byte_array(s.ser(recv['scan']).hex())},\n"
        out += f"        {gen_byte_array(s.ser(recv['spend']).hex())},\n"
        out += gen_outputs([o.hex() for o in got["outputs"]], "outputs to scan", prepend_count=True)
        out += gen_labels(recv["labels"])
        out += f"        {int(recv['full_check'])}, /* full check? */\n"
        if recv["full_check"]:
            out += "        /* expected output data (pubkeys and seckey tweaks) */\n"
            out += gen_outputs([o.hex() for o, _, _ in got["found"]], prepend_count=True)
            out += gen_outputs([s.ser(tweak).hex() for _, tweak, _ in got["found"]])
            out += gen_outputs([sig.hex() for sig in got["signatures"]])
        else:
            out += "        /* expected number of outputs */\n"
            out += f"        {len(got['found'])},\n"
            out += gen_outputs([]) * 3
        out += "        },\n"
    for _ in range(len(case["receiving"]), MAX_RECEIVE_SUBTESTS):
        out += '        { "", "", 0, {"",}, 0, {0,}, 0, 0, {"",}, {"",}, {"",} }, /* unused receive subtest entry */\n'
    out += "        },\n"
    out += "    },\n\n"
    return out


# Keys that src/modules/silentpayments/tests_impl.h and examples/silentpayments.c use for secp256k1.
ALICE_SECKEY = 0xeadc78165ff1f8ea94ad7cfdc54990738a4c53f6e0507b42154201b8e5dff3b1
BOB_SCAN_KEY = 0xa89054c95be3c301566574f2aa93ade051850903a69cbdd1d47eae263d7bc031
BOB_SPEND_KEY = 0x9d6ad855ce3417ef84e836892e5a56392bfba05fa5d97ccea30e266f540e08b3
CAROL_SCAN_KEY = 0x04b2a411635c097759aacd0f005a4c82c8c92862c6fc284b80b8efebc20c3d17
TEST_OUTPOINT = bytes.fromhex("169e1e83e930853391bc6f35f605c6754cfead57cf8387639d3b4096c54f18f400000000")


def byte_rows(data, indent):
    rows = [", ".join("0x%02x" % c for c in data[i:i + 12]) for i in range(0, len(data), 12)]
    return [indent + row + ("," if i + 1 < len(rows) else "") for i, row in enumerate(rows)]


def define(name, values, comment):
    """A macro that holds one byte array, or an array of them."""
    lines = ["{"]
    if isinstance(values, bytes):
        lines += byte_rows(values, "    ")
    else:
        for i, data in enumerate(values):
            lines += ["    {"] + byte_rows(data, "        ") + ["    }" + ("," if i + 1 < len(values) else "")]
    lines.append("}")
    return f"/* {comment} */\n#define SECP256K1_TESTS_K512_SILENTPAYMENTS_{name} " + " \\\n".join(lines) + "\n"


def test_constants():
    """The constants of tests_impl.h. They are related in the same way as those for secp256k1."""
    s = VARIANT
    alice = map_key(ALICE_SECKEY)
    bob = s.mul_g(map_key(BOB_SCAN_KEY)), s.mul_g(map_key(BOB_SPEND_KEY))
    # Nothing in the tests needs the spend key of Carol.
    carol = s.mul_g(map_key(CAROL_SCAN_KEY)), s.mul_g(map_key(CAROL_SCAN_KEY + 1))
    # The tests add Bob's scan public key to its x-only form and need a sum that is not infinity.
    assert bob[0][1] % 2 == 0

    secret = s.sender_secret([alice], [], TEST_OUTPOINT)
    table = s.candidates(secret, [bob + (1,), carol + (2,)])
    pubkey_sum = s.add(bob[0], bob[0])
    scan_secret = s.mul(alice * s.input_hash(TEST_OUTPOINT, pubkey_sum), pubkey_sum)

    return "\n".join([
        define("BOB_ADDRESS", [s.compressed(pt) for pt in bob],
               "Scan and spend public key of Bob. The scan public key has an even y."),
        define("CAROL_ADDRESS", [s.compressed(pt) for pt in carol],
               "Scan and spend public key of Carol. The scan public key has an odd y."),
        define("BOB_OUTPUT", s.xonly(table[(0, 0)]),
               "The output that Alice creates for Bob from her key and the outpoint in the tests."),
        define("CAROL_OUTPUT_ONE", s.xonly(table[(1, 0)]), "The first of two outputs that she creates for Carol."),
        define("CAROL_OUTPUT_TWO", s.xonly(table[(1, 1)]), "The second of them."),
        define("ALICE_SECKEY", s.ser(alice), "The secret key of Alice."),
        define("OUTPUT_TWEAK", s.ser(s.output_tweak(scan_secret, 0)),
               "The first output tweak when Alice's key is the scan key and Bob's scan public key is both a plain and an x-only input."),
        define("BOB_OUTPUT_TWEAK", s.ser(s.output_tweak(s.mul(secret, bob[0]), 0)), "The output tweak in BOB_OUTPUT."),
        define("LABELED_SPEND_PUBKEY", s.compressed(s.add(bob[1], s.label(alice, 1)[1])),
               "Bob's spend public key with label 1 of the scan key that is Alice's key."),
        define("MSG", hashlib.sha512(b"message").digest(), "sha512(\"message\")"),
        define("AUX", hashlib.sha512(b"random auxiliary data").digest(), "sha512(\"random auxiliary data\")"),
    ])


def example_constants():
    """The public keys in examples/silentpayments.c. Its secret keys are those for secp256k1 with 32 zero bytes appended."""
    s = VARIANT

    def pubkey(d):
        return s.mul_g(int.from_bytes(BIP352.ser(d) + bytes(s.nbytes - BIP352.nbytes), "big"))

    for name, points in (("bob_scan_and_spend_pubkeys", (pubkey(BOB_SCAN_KEY), pubkey(BOB_SPEND_KEY))),
                         ("carol_address", (pubkey(CAROL_SCAN_KEY), pubkey(CAROL_SCAN_KEY + 1)))):
        print(f"static unsigned char {name}[2][SECP256K1_CURVE_BITS / 8 + 1] = {{")
        for i, pt in enumerate(points):
            print("    {\n" + "\n".join(byte_rows(s.compressed(pt), "        ")) + "\n    }" + ("," if i == 0 else ""))
        print("};")


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    if sys.argv[1] == "--example":
        example_constants()
        return

    # The signatures have to be those of the model that the schnorrsig vectors come from.
    msg = hashlib.sha512(b"message").digest()
    assert VARIANT.schnorr_sign(map_key(ALICE_SECKEY), msg, msg) == tests_vectors_k512_generate.schnorr_sign(VARIANT.ser(map_key(ALICE_SECKEY)), msg, msg)[0]

    with open(sys.argv[1]) as f:
        vectors = json.load(f)
    known = addresses(vectors)

    body = ""
    found_labels, found_parities, taproot_parities = set(), set(), set()
    for number, vector in enumerate(vectors, 1):
        case, result = load_case(vector, known)
        mapped = map_case(case)
        mapped_result = run_case(VARIANT, mapped)
        assert same_shape(result, mapped_result)
        assert len(case["plain"]) <= MAX_INPUTS_PER_TEST_CASE and len(case["taproot"]) <= MAX_INPUTS_PER_TEST_CASE
        assert len(case["entries"]) <= MAX_RECIPIENT_ENTRIES_PER_TEST_CASE
        assert sum(count for _, _, _, count in case["entries"]) <= MAX_OUTPUTS_PER_TEST_CASE
        assert len(mapped_result["output_sets"]) <= MAX_PERMUTATIONS_PER_SENDING_TEST_CASE
        assert len(case["receiving"]) <= MAX_RECEIVE_SUBTESTS
        assert all(len(recv["labels"]) <= MAX_LABELS_PER_TEST_CASE for recv in case["receiving"])
        taproot_parities.update(VARIANT.mul_g(d)[1] & 1 for d in mapped["taproot"])
        for recv, got in zip(mapped["receiving"], mapped_result["receiving"]):
            for _, tweak, m in got["found"]:
                found_labels.add(m is not None)
                if m is not None:
                    # Whether the output is the labeled point or its negation decides which of
                    # the two label candidates of the scanning code matches.
                    labeled = VARIANT.mul_g((recv["spend"] + tweak) % VARIANT.n)
                    found_parities.add(labeled[1] & 1)
        body += emit_case(vector["comment"], number, mapped, mapped_result)
    assert found_labels == {False, True} and found_parities == {0, 1} and taproot_parities == {0, 1}

    print(PREAMBLE.format(max_inputs=MAX_INPUTS_PER_TEST_CASE, max_outputs=MAX_OUTPUTS_PER_TEST_CASE,
                          max_entries=MAX_RECIPIENT_ENTRIES_PER_TEST_CASE, max_labels=MAX_LABELS_PER_TEST_CASE,
                          max_permutations=MAX_PERMUTATIONS_PER_SENDING_TEST_CASE, max_subtests=MAX_RECEIVE_SUBTESTS))
    print(f"#define SECP256K1_SILENTPAYMENTS_NUMBER_TESTVECTORS {len(vectors)}\n")
    print("static const struct bip352_test_vector bip352_test_vectors[SECP256K1_SILENTPAYMENTS_NUMBER_TESTVECTORS] = {")
    print(body + "};\n")
    print(test_constants(), end="")


if __name__ == "__main__":
    main()

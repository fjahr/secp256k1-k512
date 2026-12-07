#!/bin/sh

# Compiles the library before and after a commit and compares the object code.
# A commit that only replaces literals by named constants of the same value, or
# only touches code that the secp256k1 build does not use, leaves it unchanged.
#
# A second argument selects another source file, for example src/tests.c. The
# build is deterministic, which keeps line numbers and the text of failed
# checks out of the object code.
#
# A range <a>..<b> in place of the commit compares the code at its two ends.
# For the whole stack that is: tools/compare-object-code.sh base-1..HEAD
#
# Usage: tools/compare-object-code.sh [<commit> [<source file>]]
#        (default: HEAD src/secp256k1.c)

set -eu

commit=${1:-HEAD}
source=${2:-src/secp256k1.c}
case $commit in
*..*)
    before=${commit%%..*}
    after=${commit##*..}
    what="at $before and at $after"
    ;;
*)
    before="$commit^"
    after=$commit
    what="before and after $(git rev-parse --short "$commit")"
    ;;
esac
tmp=$(mktemp -d)
cleanup() {
    git worktree remove --force "$tmp/before" 2>/dev/null || true
    git worktree remove --force "$tmp/after" 2>/dev/null || true
    rm -rf "$tmp"
}
trap cleanup EXIT

git worktree add --quiet --detach "$tmp/before" "$before"
git worktree add --quiet --detach "$tmp/after" "$after"

for side in before after; do
    (cd "$tmp/$side" && ${CC:-cc} -O2 -c -I. -Iinclude -DDETERMINISTIC \
        -DENABLE_MODULE_ECDH -DENABLE_MODULE_RECOVERY -DENABLE_MODULE_EXTRAKEYS \
        -DENABLE_MODULE_SCHNORRSIG -DENABLE_MODULE_MUSIG -DENABLE_MODULE_ELLSWIFT \
        -DENABLE_MODULE_SILENTPAYMENTS \
        "$source" -o "$tmp/$side.o")
done

if cmp -s "$tmp/before.o" "$tmp/after.o"; then
    echo "Object code of $source in the secp256k1 build is identical $what."
else
    echo "Object code of $source in the secp256k1 build differs $what."
    exit 1
fi

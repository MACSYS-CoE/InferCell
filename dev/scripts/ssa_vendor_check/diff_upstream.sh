#!/bin/bash
# KIM-237, item 1: is src/ssa/ LowPrecSSA at cb0abb6 with only removals and renames?
#
#   dev/scripts/ssa_vendor_check/diff_upstream.sh [diff_out]
#
# For each file in src/ssa/, the upstream file is read from git (cb0abb6 of the private
# repo wcm-rdme-lowprec, $LOWPREC_REPO), never from a working tree. The vendored file's
# licence header (the lines from "# --- vendored: begin header ---" to "# --- vendored:
# end header ---") is stripped and the one rename (`module SSA` back to `module
# LowPrecSSA`, in SSA.jl) undone. `diff upstream vendored` must then hold no ">" line: no
# line of the vendored file that upstream lacks, so the file is an in-order subset of
# upstream's lines. The header must start at line 1 and hold only comment lines. The
# full diff goes to diff_out (default stdout). Exits 1 on any added line, a missing,
# misplaced or repeated header, or a tree mismatch.
set -euo pipefail
LOWPREC_REPO=${LOWPREC_REPO:-/fred/oz022/tkimpson/wcm-rdme-lowprec}
REV=cb0abb6
# SpeedyCell's Manifest at the pin records this git-tree-sha1 for LowPrecSSA at cb0abb6.
TREE=d508155a3c4ca8df8df1f4597fe05342eea3efb4
out=${1:-/dev/stdout}
root=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)

tree=$(git -C "$LOWPREC_REPO" rev-parse "$REV:code/LowPrecSSA")
[ "$tree" = "$TREE" ] || { echo "$REV:code/LowPrecSSA is tree $tree, not $TREE" >&2; exit 1; }
echo "upstream: $LOWPREC_REPO $(git -C "$LOWPREC_REPO" rev-parse "$REV") code/LowPrecSSA tree $tree"

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
: > "$out"
fail=0
printf '%-14s %-14s %6s %6s %6s %6s\n' vendored upstream lines kept removed added
for f in "$root"/src/ssa/*.jl; do
    name=$(basename "$f")
    up=$([ "$name" = SSA.jl ] && echo LowPrecSSA.jl || echo "$name")
    git -C "$LOWPREC_REPO" show "$REV:code/LowPrecSSA/src/$up" > "$tmp/up"
    nb=$(grep -c '^# --- vendored: begin header ---$' "$f" || true)
    ne=$(grep -c '^# --- vendored: end header ---$' "$f" || true)
    if [ "$nb" != 1 ] || [ "$ne" != 1 ] || [ "$(head -n 1 "$f")" != "# --- vendored: begin header ---" ]; then
        echo "$name: needs exactly one licence header block, from line 1" >&2; fail=1; continue
    fi
    hdr=$(sed -n '/^# --- vendored: begin header ---$/,/^# --- vendored: end header ---$/p' "$f")
    if grep -qv '^#' <<< "$hdr"; then echo "$name: a non-comment line in the header" >&2; fail=1; continue; fi
    sed -e '/^# --- vendored: begin header ---$/,/^# --- vendored: end header ---$/d' \
        -e 's/^module SSA$/module LowPrecSSA/' "$f" > "$tmp/ven"
    { echo "=== $up (upstream) vs src/ssa/$name, header stripped, rename undone"
      diff "$tmp/up" "$tmp/ven" || true; } >> "$out"
    removed=$( (diff "$tmp/up" "$tmp/ven" || true) | grep -c '^<' || true)
    added=$( (diff "$tmp/up" "$tmp/ven" || true) | grep -c '^>' || true)
    printf '%-14s %-14s %6d %6d %6d %6d\n' "$name" "$up" "$(wc -l < "$tmp/up")" "$(wc -l < "$tmp/ven")" \
        "$removed" "$added"
    [ "$added" = 0 ] || fail=1
done
renames=$(grep -c '^module SSA$' "$root/src/ssa/SSA.jl" || true)
echo "renames undone: module SSA -> module LowPrecSSA ($renames line)"
if [ "$fail" = 0 ]; then
    echo "PASS: every vendored line is an upstream line (removals and the one rename only)"
else
    echo "FAIL: added lines or a bad header; see the diff" >&2
    exit 1
fi

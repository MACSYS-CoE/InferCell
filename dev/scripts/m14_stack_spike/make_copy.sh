#!/bin/bash
# KIM-235: builds the patched copy of InferCell that env/ develops by path.
#
#   dev/scripts/m14_stack_spike/make_copy.sh
#
# The copy is InferCell at INFERCELL_BASE (src, test, dev and Project.toml; a test
# reads KIM-56's names file under dev/) with compat.patch applied, which widens four
# compat bounds and changes no source. The root Project.toml and Manifest.toml of the
# repo are never touched. The copy goes to $COPY (below), the path env/Manifest.toml
# records, so it is fixed. A copy that already exists is checked, not rebuilt.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
COPY=/fred/oz022/tkimpson/infercell-kim235-2026-12-01/InferCell
base=$(cat "$here/INFERCELL_BASE")
stamp="base $base patch $(sha256sum < "$here/compat.patch" | cut -c1-64)"
if [ -e "$COPY" ]; then
    [ "$(cat "$COPY/.kim235_source" 2>/dev/null)" = "$stamp" ] ||
        { echo "$COPY exists but was not built from $stamp" >&2; exit 1; }
    echo "$COPY already built from $stamp"; exit 0
fi
mkdir -p "$COPY"
git -C "$(git -C "$here" rev-parse --show-toplevel)" archive "$base" src test dev Project.toml | tar -x -C "$COPY"
patch -d "$COPY" -p1 --no-backup-if-mismatch < "$here/compat.patch"
echo "$stamp" > "$COPY/.kim235_source"
echo "built $COPY from $stamp"

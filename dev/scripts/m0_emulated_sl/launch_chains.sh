#!/bin/bash
# KIM-226: submit the emulated posteriors and the merge (esl.jl), after the design.
#   dev/scripts/m0_emulated_sl/launch_chains.sh <the same outdir as launch_design.sh>
# Refuses unless the tag prereg/kim-226 is on origin and both of item 2's and item
# 3's checks passed (<outdir>/heldout.ok, <outdir>/check.ok). Per fit (r1…r50, v6,
# the fixed-δ control_v6, and frozen_v6, the emulator held at m0_v6's θ_ref): two chains. The merge waits for every chain. Job
# ids are appended to <outdir>/jobs.tsv. SMOKE=1 runs the small version.
set -euo pipefail
outdir=$(realpath -m "$1")
source "$(dirname "$0")/../launcher_guard.sh"
smoke=${SMOKE:-0}
if [ "$smoke" != 1 ]; then
    git ls-remote --exit-code --tags origin prereg/kim-226 >/dev/null ||
        { echo "no tag prereg/kim-226 on origin" >&2; exit 1; }
fi
for f in heldout.ok check.ok; do
    [ -f "$outdir/$f" ] || { echo "$outdir/$f is missing: item 2 or 3 has not passed" >&2; exit 1; }
done
drv=dev/scripts/m0_emulated_sl/esl.jl
reps=${ESL_REPS:-$([ "$smoke" = 1 ] && echo 1:2 || echo 1:50)}
ex="--export=ALL,SMOKE=$smoke,ESL_REPS=$reps"
ids=$(julia_r=$reps python3 -c '
import os, re
m = re.fullmatch(r"\s*(\d+)\s*:\s*(\d+)\s*", os.environ["julia_r"])
print(" ".join(str(i) for i in range(int(m[1]), int(m[2]) + 1)) if m else " ".join(re.findall(r"\d+", os.environ["julia_r"])))')
chain_time=$([ "$smoke" = 1 ] && echo 04:00:00 || echo ${CHAIN_TIME:-3-00:00:00})
pre=$(sub $ex --time=01:00:00 --mem=8G --job-name=kim226_pre --wrap "$run -e 'using InferCell'")
record precompile "$pre"
all=()
for f in $(for r in $ids; do echo r$r; done) v6 control_v6 frozen_v6; do
    for c in 1 2; do
        j=$(sub $ex --dependency=afterok:$pre --time=$chain_time --mem=16G --job-name=kim226_chain_$f \
                --wrap "$run $drv chain $outdir $f $c")
        record "$f" "$j"; all+=("$j")
    done
done
m=$(sub $ex --dependency=afterok:$(IFS=:; echo "${all[*]}") --time=04:00:00 --mem=16G --job-name=kim226_merge \
        --wrap "$run $drv merge $outdir")
record merge "$m"
echo "precompile $pre; merge $m; $(wc -l < "$outdir/jobs.tsv") lines in $outdir/jobs.tsv"

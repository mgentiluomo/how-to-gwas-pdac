#!/usr/bin/env bash

################################################################################
# Section 9: rerun the sensitivity analyses of 9 December 2026
#
# The scripts were written to work in results/sensitivity_v29/, beside the
# intermediate files of the canonical run that they read. This wrapper puts them
# back there, runs them unchanged, and leaves the new output there, so that it
# can be compared with the committed tables in sections/09_sensitivity_v29/results.
#
# REQUIRES  a complete canonical run (scripts/dev/run_all.sh) and the replicate
#           phenotypes of Section 8 (scripts/dev/run_experiments.sh) in results/
#           and sections/08_replicates/results/sim/.
# USAGE     bash sections/09_sensitivity_v29/run.sh        (from the repository root)
################################################################################

set -euo pipefail

SRC="sections/09_sensitivity_v29"
WORK="results/sensitivity_v29"

[ -d "$SRC/scripts" ] || { echo "Run this from the repository root."; exit 1; }
[ -d results/assoc ]  || { echo "No canonical run in results/. Run scripts/dev/run_all.sh first."; exit 1; }

mkdir -p "$WORK/scripts" "$WORK/logs"
cp "$SRC"/scripts/* "$WORK/scripts/"
mv "$WORK/scripts/run_v29_reruns.sh" "$WORK/run_v29_reruns.sh"
bash "$WORK/run_v29_reruns.sh"

echo "Comparing the new tables with the committed ones:"
for f in "$SRC"/results/*.tsv; do
    if cmp -s "$f" "$WORK/$(basename "$f")"; then echo "  same     $(basename "$f")"
    else echo "  differs  $(basename "$f")"; fi
done

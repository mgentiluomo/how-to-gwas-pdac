#!/usr/bin/env bash

################################################################################
# prepare_submission_release.sh
#
# Collects, on the machine that holds the canonical run, what the manuscript
# cites and the repository does not yet contain:
#
#   1. the sensitivity analyses of 9 December 2026, copied from
#      results/sensitivity_v29/ (ignored by git) to sections/09_sensitivity_v29/
#   2. the full summary statistics in GWAS-SSF format, for the release
#
# It runs no analysis and changes no result. It stops at the first problem,
# before anything is committed or pushed.
#
# What is pushed:
#   - the current branch, with the new section, for review as a pull request
#   - the branch release-assets-v1.0, one commit without history that holds only
#     the summary statistics. They are attached to the release from there, and the
#     branch is then deleted. They never enter the history of main.
#
# USAGE  bash scripts/data_release/prepare_submission_release.sh
################################################################################

set -euo pipefail

SRC="results/sensitivity_v29"
DST="sections/09_sensitivity_v29"
OUT="release_assets"
ASSET_BRANCH="release-assets-v1.0"
MAX_KB=2000

stop() { echo ""; echo "STOPPED: $*"; echo "Nothing was committed or pushed."; exit 1; }

# ------------------------------------------------------------------- checks ----
[ -f scripts/dev/run_all.sh ] || stop "run this from the repository root"
BRANCH=$(git branch --show-current)
[ -n "$BRANCH" ] && [ "$BRANCH" != "main" ] || stop "switch to the release branch first"
git diff --quiet && git diff --cached --quiet || stop "there are uncommitted changes (see git status)"
[ -d "$SRC" ] || stop "$SRC not found"
[ -f "$SRC/run_v29_reruns.sh" ] || stop "driver run_v29_reruns.sh not found in $SRC"
[ -f "$SRC/MANIFEST_v29_reruns.txt" ] || stop "MANIFEST_v29_reruns.txt not found in $SRC"

# Tables that the manuscript cites by name.
for f in item1_bim_chrom_counts item1_firth_count item2_causal_variants item2_lambda \
         item3_abf_summary item4_acceptance_rate item4_released_refit \
         item4_replicates_summary item5_ties_summary item8_clusters; do
    [ -f "$SRC/$f.tsv" ] || stop "$f.tsv is cited in the manuscript but is not in $SRC"
done

# -------------------------------------------------- 1. sensitivity analyses ----
echo ">>> Sensitivity analyses"
mkdir -p "$DST/scripts" "$DST/results" "$DST/logs"
cp "$SRC"/scripts/* "$DST/scripts/"
cp "$SRC/run_v29_reruns.sh" "$DST/scripts/"
cp "$SRC/MANIFEST_v29_reruns.txt" "$DST/"
find "$SRC/logs" -maxdepth 1 -type f -size -${MAX_KB}k -exec cp {} "$DST/logs/" \;
for f in "$SRC"/item*.tsv "$SRC"/item*.png; do
    [ -f "$f" ] || continue
    if [ "$(du -k "$f" | cut -f1)" -le "$MAX_KB" ]; then cp "$f" "$DST/results/"
    else echo "  not copied, larger than ${MAX_KB} kB: $(basename "$f")"; fi
done

# The released identifiers are pseudonyms. No file may carry a source identifier.
if grep -rElI '\b(HG0[0-9]{4}|NA[12][0-9]{4}|HGDP[0-9]{5})\b' "$DST"; then
    git clean -fdq "$DST"
    stop "the files above contain identifiers of the source panels"
fi
du -sh "$DST" | sed 's/^/  /'

# ---------------------------------------------------- 2. summary statistics ----
echo ">>> Summary statistics"
rm -rf "$OUT"
if ! Rscript scripts/data_release/make_gwas_ssf.R "$OUT"; then
    git clean -fdq "$DST"; rm -rf "$OUT"
    stop "the summary statistics did not pass the checks above"
fi
( cd "$OUT" && sha256sum -- *.tsv.gz *.yaml > SHA256SUMS.txt && sed 's/^/  /' SHA256SUMS.txt )

# ------------------------------------------------------------------ commit ----
echo ">>> Commit and push"
git add -f "$DST"
git commit -q -m "Section 9: sensitivity analyses of 9 December 2026

Scripts, tables, logs and input manifest, as run after the canonical run
(d61125d) and cited in the manuscript. No canonical result changes."
COMMIT=$(git rev-parse HEAD)

# A commit without parents, built without touching the working tree.
TREE=$(for f in "$OUT"/*; do
           printf '100644 blob %s\t%s\n' "$(git hash-object -w "$f")" "$(basename "$f")"
       done | git mktree)
ASSETS=$(git commit-tree "$TREE" -m "Summary statistics in GWAS-SSF format, canonical run d61125d")

git push -q origin "$BRANCH" || { echo "Push failed. The commit is local: $COMMIT"; exit 1; }
git push -q -f origin "$ASSETS:refs/heads/$ASSET_BRANCH"

echo ""
echo "DONE"
echo "  branch               $BRANCH"
echo "  commit               $COMMIT"
echo "  summary statistics   branch $ASSET_BRANCH, commit $ASSETS"

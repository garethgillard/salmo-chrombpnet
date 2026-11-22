#!/bin/bash
#SBATCH --job-name=nonpeaks
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --array=1-27%9
# Step 2: GC-matched background regions with ChromBPNet's own tool, for one condition (array task i = row i of
# samples.tsv) and each fold:
#   chrombpnet prep nonpeaks -g <plain FASTA> -p <training peaks> -c chrom.sizes -fl fold_<k>.json -br blacklist
# ChromBPNet's defaults: input length 2114, stride 1000, 2 background regions per peak in training chromosomes
# (1:1 in test), seed 1234. It excludes peaks and blacklist widened by 1057 bp.
# ChromBPNet ignores the exit codes of its bedtools calls, so this checks the outputs.
# Output: <results>/nonpeaks/<condition>/fold_<k>_negatives.bed (+ a counts line in fold_<k>.txt).
# Submit: scripts/submit.sh scripts/02_nonpeaks.sbatch   (all 27; or --array=<rows> for some)
# For another peak set (the bias pool): scripts/submit.sh --array=0 scripts/02_nonpeaks.sbatch <name> <peaks>
#   <output folder> ["<folds>"] [<exclude BED>]   (<exclude BED> replaces the blacklist: everything besides <peaks>
#   that the regions must avoid)
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

if [ $# -ge 3 ]; then          # a named peak set: <name> <peaks> <output folder> [folds] [exclude BED]
  cond=$1; peaks=$2; out=$3; folds=${4:-}; exclude=${5:-}
  i=named
else                           # row i of samples.tsv
  i=${SLURM_ARRAY_TASK_ID:?run as an array job, or give <name> <peaks> <output folder>}
  row=$(awk -F'\t' -v i="$i" 'NR == 1 { for (j = 1; j <= NF; j++) f[$j] = j; next }
                              NR == i + 1 { print $f["condition"] "\t" $f["peaks"] }' "$REPO/samples.tsv")
  cond=${row%%$'\t'*}
  peaks=${row#*$'\t'}
  out=$RESULTS/nonpeaks/$cond
  folds=
  exclude=
fi
[ -n "$folds" ] || folds=$(seq -s ' ' 0 $(($(cfg folds.n) - 1)))
[ -n "$cond" ] && [ -s "$peaks" ] || { echo "no condition or peaks for row $i" >&2; exit 1; }
fa=$RESULTS/$(cfg genome.fasta_plain)
sizes=$RESULTS/$(cfg genome.chrom_sizes)
bl=${exclude:-$RESULTS/$(cfg regions.blacklist_chr)}   # what the regions must avoid besides the peaks given
[ -s "$bl" ] || { echo "no file $bl" >&2; exit 1; }
mkdir -p "$out"
echo "condition $cond (row $i), peaks $peaks, folds $folds"

for k in $folds; do
  if [ -s "$out/fold_${k}.txt" ]; then echo "fold $k: done already"; continue; fi
  work=$SCRATCH/work/nonpeaks/$cond
  rm -rf "$work/fold_${k}_auxiliary" "$work/fold_${k}_negatives.bed"
  mkdir -p "$work"
  # The tool never ends if it needs more GC-matched regions than there are candidates, so stop it after 3 hours
  # (a condition with 340,000 peaks takes 10 minutes per fold).
  status=0
  in_image timeout 3h chrombpnet prep nonpeaks -g "$fa" -p "$peaks" -c "$sizes" -fl "$RESULTS/folds/fold_$k.json" \
    -br "$bl" -o "$work/fold_$k" > "$work/fold_$k.log" 2>&1 || status=$?
  grep -v -E '^(WARNING|INFO)' "$work/fold_$k.log" | tr '\r' '\n' | tail -n 3 || true
  if [ "$status" = 124 ]; then
    echo "FAIL: fold $k: prep nonpeaks did not end in 3 hours: too few candidate regions for these peaks ($(wc -l < "$work/fold_${k}_auxiliary/candidates.bed") candidates)" >&2
    exit 1
  fi
  [ "$status" = 0 ] || { echo "FAIL: fold $k: prep nonpeaks exit $status" >&2; exit 1; }
  neg=$work/fold_${k}_negatives.bed
  [ -s "$neg" ] || { echo "FAIL: fold $k made no background regions" >&2; exit 1; }
  # GC content: peaks against the chosen background regions (difference: 0 = same distribution, 1 = disjoint)
  gc=$(awk -F'\t' -v nc="$(wc -l < "$work/fold_${k}_auxiliary/candidates.bed")" '
         NR == FNR { g = sprintf("%.2f", $4); f[g]++; nf++; sf += $4; next }
         { g = sprintf("%.2f", $4); b[g]++; nb++; sb += $4 }
         END { for (g in f) s[g]; for (g in b) s[g]
               for (g in s) { d = f[g] / nf - b[g] / nb; tv += (d < 0 ? -d : d) }
               printf "gc_peaks %.3f\tgc_background %.3f\tgc_difference %.3f\tcandidates_used %.2f", sf / nf, sb / nb, tv / 2, nb / nc }' \
         "$work/fold_${k}_auxiliary/foreground.gc.bed" "$work/fold_${k}_auxiliary/negatives.bed")
  # no background region may overlap a peak or blacklist window (ChromBPNet's exclusion, checked again)
  n_bad=$(in_image bedtools intersect -u -a "$neg" -b "$work/fold_${k}_auxiliary/exclude.bed" | wc -l)
  n_neg=$(wc -l < "$neg")
  cp "$neg" "$out/fold_${k}_negatives.bed.part"
  mv "$out/fold_${k}_negatives.bed.part" "$out/fold_${k}_negatives.bed"
  printf '%s\t%s\tpeaks %s\tbackground %s\toverlapping_excluded %s\t%s\n' "$cond" "$k" "$(wc -l < "$peaks")" "$n_neg" "$n_bad" "$gc" \
    | tee "$out/fold_${k}.txt"
  [ "$n_bad" = 0 ] || { echo "FAIL: $n_bad background regions overlap peaks or blacklist" >&2; exit 1; }
  rm -rf "$work/fold_${k}_auxiliary" "$neg" "$work/fold_$k.log"
done
echo "done: $cond"

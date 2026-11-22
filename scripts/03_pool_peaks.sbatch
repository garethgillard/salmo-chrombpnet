#!/bin/bash
#SBATCH --job-name=pool_peaks
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
# Step 3: peaks of the pooled dataset (scripts/03_pool.sbatch), called as nf-core/atacseq 1.2.1 called every
# condition's (its container, MACS2 2.2.7.1): macs2 callpeak -t <the pool's BAM pieces> -f BAMPE -g 2756563003
# --keep-dup all --nomodel. Then the same filter as the conditions' training peaks (training_peaks in lib.sh).
# The pool has far more peaks than one condition. Matching two background regions to each of them needs more
# closed sequence than the genome has (ChromBPNet's prep nonpeaks then never ends), so:
#   peaks_foreground.narrowPeak  bias.foreground_peaks training peaks, sampled with bias.seed: the peaks whose GC
#                                content the background regions are matched to, and the bias pipeline's -p
#   exclude.bed                  the blacklist and ALL the pool's MACS2 peaks: what background regions must avoid
# Output: <results>/<bias.dir>/macs2/, peaks.narrowPeak (all training peaks), peaks_foreground.narrowPeak, exclude.bed.
# MACS2 is skipped if its output is already there.
# Submit: scripts/submit.sh --dependency=afterok:<pool job> scripts/03_pool_peaks.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

pieces=$SCRATCH/work/bias_pool/pieces
out=$RESULTS/$(cfg bias.dir)
work=$SCRATCH/work/bias_pool/macs2
mkdir -p "$out/macs2"

if [ ! -s "$out/macs2/pool_peaks.narrowPeak" ]; then
  rm -rf "$work"
  mkdir -p "$work"
  apptainer exec --cleanenv --env PYTHONNOUSERSITE=1 --env "TMPDIR=$TMPDIR" "$(cfg peaks.nfcore_image)" \
    "$(cfg peaks.macs2)" callpeak -t "$pieces"/*.bam -f BAMPE -g "$(cfg peaks.macs_gsize)" -n pool \
    --outdir "$work" --keep-dup all --nomodel 2>&1 | tail -n 6
  cp "$work/pool_peaks.narrowPeak" "$work/pool_summits.bed" "$work/pool_peaks.xls" "$out/macs2/"
  rm -rf "$work"
fi
counts=$(training_peaks "$out/macs2/pool_peaks.narrowPeak" "$out/peaks.narrowPeak")
printf 'peaks_in\tchr1_29\tnear_blacklist\tpeaks\n%s\n' "$counts" | tee "$out/peaks.txt"

n=$(cfg bias.foreground_peaks)
in_image python -c '
import sys
import numpy as np
lines = open(sys.argv[1]).read().splitlines()
n = min(int(sys.argv[2]), len(lines))
keep = np.sort(np.random.RandomState(int(sys.argv[3])).choice(len(lines), n, replace=False))
sys.stdout.write("\n".join(lines[i] for i in keep) + "\n")
' "$out/peaks.narrowPeak" "$n" "$(cfg bias.seed)" > "$out/peaks_foreground.narrowPeak.part"
mv "$out/peaks_foreground.narrowPeak.part" "$out/peaks_foreground.narrowPeak"
{
  cut -f1-3 "$RESULTS/$(cfg regions.blacklist_chr)"
  awk -F'\t' -v OFS='\t' -v p="$(cfg genome.prefix)" '{ print p $1, $2, $3 }' "$out/macs2/pool_peaks.narrowPeak"
} > "$out/exclude.bed"
echo "foreground: $(wc -l < "$out/peaks_foreground.narrowPeak") of $(wc -l < "$out/peaks.narrowPeak") training peaks; exclude.bed: $(wc -l < "$out/exclude.bed") regions"

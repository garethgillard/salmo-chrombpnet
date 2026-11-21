#!/bin/bash
#SBATCH --job-name=pool_peaks
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
# Step 3: peaks of the pooled dataset (scripts/03_pool.sbatch), called as nf-core/atacseq 1.2.1 called every
# condition's (its container, MACS2 2.2.7.1): macs2 callpeak -t <the pool's BAM pieces> -f BAMPE -g 2756563003
# --keep-dup all --nomodel. Then the same filter as the conditions' training peaks (training_peaks in lib.sh).
# Output: <results>/<bias.dir>/macs2/ and <results>/<bias.dir>/peaks.narrowPeak.
# Submit: scripts/submit.sh --dependency=afterok:<pool job> scripts/03_pool_peaks.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

pieces=$SCRATCH/work/bias_pool/pieces
out=$RESULTS/$(cfg bias.dir)
work=$SCRATCH/work/bias_pool/macs2
rm -rf "$work"
mkdir -p "$work" "$out/macs2"

apptainer exec --cleanenv --env PYTHONNOUSERSITE=1 --env "TMPDIR=$TMPDIR" "$(cfg peaks.nfcore_image)" \
  "$(cfg peaks.macs2)" callpeak -t "$pieces"/*.bam -f BAMPE -g "$(cfg peaks.macs_gsize)" -n pool \
  --outdir "$work" --keep-dup all --nomodel 2>&1 | tail -n 6

cp "$work/pool_peaks.narrowPeak" "$work/pool_summits.bed" "$work/pool_peaks.xls" "$out/macs2/"
counts=$(training_peaks "$out/macs2/pool_peaks.narrowPeak" "$out/peaks.narrowPeak")
printf 'peaks_in\tchr1_29\tnear_blacklist\tpeaks\n%s\n' "$counts" | tee "$out/peaks.txt"
rm -rf "$work"

#!/bin/bash
#SBATCH --job-name=call_peaks
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
# Step 2: call narrow peaks on one condition BAM exactly as nf-core/atacseq 1.2.1 did for these runs (its own
# container, MACS2 2.2.7.1; the command is in the header of nf-core's *_peaks.xls):
#   macs2 callpeak -t <bam> -f BAMPE -g 2756563003 -n <name> --keep-dup all --nomodel   (q-value 0.05)
# Used where the condition BAM is our own merge (samples.tsv merged_bam_from = "samtools merge"):
# Gill_Immature_Female (R2 and R3). Output: <results>/peaks/macs2/<condition>/.
# Submit: scripts/submit.sh scripts/02_call_peaks.sbatch <condition>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

cond=${1:?usage: 02_call_peaks.sbatch <condition>}
bam=$RESULTS/bams/$cond.bam
[ -s "$bam" ] || { echo "no BAM $bam" >&2; exit 1; }
work=$SCRATCH/work/macs2/$cond
out=$RESULTS/peaks/macs2/$cond
rm -rf "$work"
mkdir -p "$work" "$out"

apptainer exec --cleanenv --env PYTHONNOUSERSITE=1 --env "TMPDIR=$TMPDIR" "$(cfg peaks.nfcore_image)" \
  "$(cfg peaks.macs2)" callpeak -t "$bam" -f BAMPE -g "$(cfg peaks.macs_gsize)" -n "$cond" \
  --outdir "$work" --keep-dup all --nomodel 2>&1 | tail -n 5

cp "$work/${cond}_peaks.narrowPeak" "$work/${cond}_summits.bed" "$work/${cond}_peaks.xls" "$out/"
echo "done: $(wc -l < "$out/${cond}_peaks.narrowPeak") peaks in $out"
rm -rf "$work"

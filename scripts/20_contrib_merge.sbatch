#!/bin/bash
#SBATCH --job-name=contrib_merge
#SBATCH --partition=orion,overflow
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Contribution-score tracks (AGENTS.md, hand-back item 7): one model's bigWig from its finished chunks
# (scripts/19_contrib_array.sbatch), by scripts/contrib_merge.py: each base's contribution to the counts head of the
# bias-free model, every training peak from the fold that held its chromosome out, overlaps split as ChromBPNet's
# writer splits them, chromosomes named 1-29. The first model merged also checks the writer against ChromBPNet's own
# on one chunk (CHECK=1).
# Output: <results>/<tracks.dir>/<release.version>/<model>/chrombpnet_<key>.contrib_counts.bw, with .summary.json
# and .sha256. The chunks on scratch are kept until the tracks are checked; check each track with
# scripts/contrib_spot_check.py (reports/step14_tracks.md).
# Memory: all the model's scores are held at once, about 29 KiB a peak (Gill 5.8 GiB for 212,433 peaks, Liver
# 10.2 GiB for 392,222), so 16G holds up to about 290,000 peaks: give Ovary --mem=24G and Muscle --mem=32G. A merge
# takes 5-8 minutes (Gill 5 min 13 s, Liver 7 min 25 s): submit with --time=0:30:00 (0:45:00 for Ovary and Muscle)
# so the scheduler can backfill it, and let it run in the overflow partition when orion's memory is all booked.
# Submit: [CHECK=1] scripts/submit.sh --nice=1000 --time=0:30:00 [--mem=..] scripts/20_contrib_merge.sbatch <model>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: 20_contrib_merge.sbatch <model>}
ver=$(cfg release.version)
top=$RESULTS/$(cfg tracks.dir)/$ver
key=$(tr ',' '\n' <<< "$(cfg public.keys)" | awk -F= -v m="$model" '$1 == m { print $2 }')
[ -n "$key" ] || { echo "no key for $model in public.keys" >&2; exit 1; }
out=$top/$model/chrombpnet_$key.contrib_counts.bw
check=()
if [ "${CHECK:-0}" = 1 ]; then check=("$SCRATCH/$(cfg tracks.dir)/$ver/writer_check"); fi
echo "$(date '+%F %T') $model -> $out; $(hostname)"
in_image python "$REPO/scripts/contrib_merge.py" "$top/tasks.tsv" "$model" "$RESULTS/$(cfg genome.chrom_sizes)" "$out" "${check[@]}"
(cd "$(dirname "$out")" && sha256sum "$(basename "$out")" > "$(basename "$out").sha256")
echo "$(date '+%F %T') done: $out ($(stat -c %s "$out") bytes)"

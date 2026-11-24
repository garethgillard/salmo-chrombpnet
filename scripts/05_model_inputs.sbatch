#!/bin/bash
#SBATCH --job-name=model_inputs
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
# Step 5, models per tissue (G, 2026-11-24): the inputs of one merged model, array task i = row i of models.tsv
# (config.yaml train.models; only rows with more than one member condition need this):
#   1. its cut-site bigwig, <results>/<bigwigs.dir>/<model>_unstranded.bw: the sum of its conditions' bigwigs
#      (scripts/sum_bigwigs.py; no merged BAM);
#   2. its peaks: MACS2 on its conditions' BAMs together, with nf-core/atacseq 1.2.1's exact command and container (as
#      scripts/02_call_peaks.sbatch), <results>/peaks/macs2/<model>/;
#   3. its training peaks, <results>/peaks/<model>.narrowPeak: the same filter as every condition's (lib.sh
#      training_peaks: chromosomes 1-29 renamed chr1-chr29, peaks within 1,057 bp of the blacklist dropped);
#   4. its GC-matched background regions for each fold, <results>/nonpeaks/<model>/ (scripts/02_nonpeaks.sbatch).
# Steps 1 and 2 run side by side. Resumable: finished outputs are kept.
# Submit: scripts/submit.sh --array=1-6 scripts/05_model_inputs.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
i=${SLURM_ARRAY_TASK_ID:?run as an array job}
models=$REPO/$(cfg train.models)
read -r model members < <(awk -F'\t' -v i="$i" 'NR == i + 1 { print $1, $3 }' "$models") || true
[ -n "${members:-}" ] || { echo "no row $i in $models" >&2; exit 1; }
IFS=, read -r -a conds <<< "$members"
[ "${#conds[@]}" -gt 1 ] || { echo "$model has one condition: its inputs are the condition's own" >&2; exit 1; }
echo "model $model: ${conds[*]}; $(hostname), $(date '+%F %T')"
bw=$RESULTS/$(cfg bigwigs.dir)/${model}_unstranded.bw
macs=$RESULTS/peaks/macs2/$model
peaks=$RESULTS/peaks/$model.narrowPeak
bams=(); bws=()
for c in "${conds[@]}"; do
  bams+=("$RESULTS/bams/$c.bam"); bws+=("$RESULTS/$(cfg bigwigs.dir)/${c}_unstranded.bw")
done
for f in "${bams[@]}" "${bws[@]}"; do [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }; done

# 1. bigwig (in the background)
if [ ! -s "$bw" ]; then
  in_image python "$REPO/scripts/sum_bigwigs.py" "$RESULTS/$(cfg genome.chrom_sizes)" "$bw" "${bws[@]}" \
    > "$TMPDIR/sum_bigwigs_$model.log" 2>&1 &
  bw_pid=$!
fi

# 2. peaks: MACS2 on all the conditions' reads
if [ ! -s "$macs/${model}_peaks.narrowPeak" ]; then
  work=$SCRATCH/work/macs2/$model
  rm -rf "$work" && mkdir -p "$work" "$macs"
  apptainer exec --cleanenv --env PYTHONNOUSERSITE=1 --env "TMPDIR=$TMPDIR" "$(cfg peaks.nfcore_image)" \
    "$(cfg peaks.macs2)" callpeak -t "${bams[@]}" -f BAMPE -g "$(cfg peaks.macs_gsize)" -n "$model" \
    --outdir "$work" --keep-dup all --nomodel 2>&1 | tail -n 5
  cp "$work/${model}_peaks.narrowPeak" "$work/${model}_summits.bed" "$work/${model}_peaks.xls" "$macs/"
  rm -rf "$work"
fi
echo "MACS2: $(wc -l < "$macs/${model}_peaks.narrowPeak") peaks, $(date '+%F %T')"

# 3. training peaks
if [ ! -s "$peaks" ]; then
  printf 'peaks in\ton chr1-29\tnear blacklist\tkept\n'
  training_peaks "$macs/${model}_peaks.narrowPeak" "$peaks"
fi

if [ -n "${bw_pid:-}" ]; then
  wait "$bw_pid" || { cat "$TMPDIR/sum_bigwigs_$model.log" >&2; echo "FAIL: bigwig" >&2; exit 1; }
  tail -n 2 "$TMPDIR/sum_bigwigs_$model.log"
fi
[ -s "$bw" ] || { echo "FAIL: no $bw" >&2; exit 1; }

# 4. background regions, every fold
bash "$REPO/scripts/02_nonpeaks.sbatch" "$model" "$peaks" "$RESULTS/nonpeaks/$model"
echo "done: $model, $(date '+%F %T')"

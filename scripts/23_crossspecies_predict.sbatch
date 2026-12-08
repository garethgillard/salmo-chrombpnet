#!/bin/bash
#SBATCH --job-name=xs_predict
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# Cross-species pilot (reports/step15_crossspecies.md), step 2: one salmon model's predictions
# (scripts/crossspecies_predict.py), with its five fold models from the release: test 1, crossspecies.peaks trout
# peaks of its tissue and as many of its own training peaks (full models, all five folds); test 2, the windows of
# the copy pairs discordant in any pilot tissue (bias-free model of each window's fold).
# Needs the trout inputs of the model's tissue (scripts/21_trout_inputs.sbatch) and the pairs
# (scripts/22_crossspecies_pairs.sbatch). The model is the pilot tissue of the same name (crossspecies.tissues).
# Parts (optional second argument): test1, test2 or test1,test2 (the default); test2 needs no trout inputs.
# Output: <results>/<crossspecies.dir>/predictions/<model>/.
# Submit, within our six GPUs: scripts/submit.sh --nice=1000 [--dependency=...] scripts/23_crossspecies_predict.sbatch <model> [parts]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: 23_crossspecies_predict.sbatch <model> [parts]}
parts=${2:-test1,test2}
top=$RESULTS/$(cfg crossspecies.dir)
need=("$top/pairs/windows.tsv.gz" "$top/trout/genome/Omyk_A1.1.chr.fa")
case ",$parts," in *,test1,*) need+=("$top/trout/peaks/$model.narrowPeak" "$top/trout/bigwigs/${model}_unstranded.bw");; esac
for f in "${need[@]}"; do
  [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }
done
echo "$(date '+%F %T') $model ($parts) on $(hostname), GPU ${CUDA_VISIBLE_DEVICES:-none}"
IMAGE_ENV=("TF_FORCE_GPU_ALLOW_GROWTH=true")
in_image python "$REPO/scripts/crossspecies_predict.py" "$model" "$RESULTS/release/$(cfg release.version)" \
  "$RESULTS/folds/folds.tsv" "$RESULTS/$(cfg genome.fasta_plain)" "$RESULTS/$(cfg genome.chrom_sizes)" \
  "$RESULTS/peaks/$model.narrowPeak" "$RESULTS/$(cfg bigwigs.dir)/${model}_unstranded.bw" \
  "$top/trout/genome/Omyk_A1.1.chr.fa" "$top/trout/genome/chrom.sizes" "$top/trout/peaks/$model.narrowPeak" \
  "$top/trout/bigwigs/${model}_unstranded.bw" "$top/pairs" "$(cfg crossspecies.peaks)" "$(cfg crossspecies.seed)" \
  "$top/predictions/$model" "$parts"
echo "$(date '+%F %T') done"

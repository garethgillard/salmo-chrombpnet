#!/bin/bash
#SBATCH --job-name=null
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=80G  # about 50 GB expected for a 1,000,000-variant null (reports/step11_significance.md); the pilot (10,000) used 7 GB
# Significance (G, 2026-11-29; salmo-snp docs/CHROMBPNET.md, "Significance: p-values against a shuffled null"): one
# fold model's empirical null, made as Marderstein, Kundu et al. 2025 made it, with variant-scorer itself (config.yaml
# tools.variant_scorer, pinned commit) and the released files:
#   variant_scoring.per_chrom.py -l <the 100,000 random public SNPs (config.yaml null.base)> -sc chrombpnet
#     -g <genome> -s <chrom sizes> -m <release>/folds/fold_<k>/chrombpnet_nobias.h5 -p <release>/training_peaks.narrowPeak.gz
#     -o <out dir>/fold_<k> --no_hdf5 --total_shuf <n> --random_seed <null.random_seed> --merge
# (not -n 0). variant-scorer draws <n> variants from the list (with replacement when the list is shorter), shuffles
# each one's 2,114-bp window keeping its dinucleotides (its own seed), puts the variant's two alleles at the centre and
# scores it as the observed variants are: the same model, both strands averaged, the same peaks.
# Output in <out dir>: fold_<k>.variant_scores.shuffled.tsv (the null), fold_<k>.variant_scores.tsv (the random SNPs'
# own scores, with p-values), fold_<k>.peak_scores.tsv, fold_<k>.log (every line with a Unix time stamp, for timing).
# With -sh: the same with a null made already (score another SNP list against it): 11_null.sbatch <model> <fold> sh
# <shuffled table> <out dir> <list>; it reuses the null run's peak predictions (variant-scorer resumes from them).
# No time limit: the full null of one fold takes hours (G's rule for long jobs).
# Submit: scripts/submit.sh --nice=1000 scripts/11_null.sbatch <model> <fold> <total_shuf> <out dir>
#         scripts/submit.sh --nice=1000 scripts/11_null.sbatch <model> <fold> sh <shuffled table> <out dir> <list>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: 11_null.sbatch <model> <fold> <total_shuf>|sh <shuffled table> <out dir> [<list>]}
fold=${2:?usage}
mode=${3:?usage}
rel=$RESULTS/release/$(cfg release.version)/$model
vs=$RESULTS/$(cfg tools.variant_scorer)
h5=$rel/folds/fold_$fold/chrombpnet_nobias.h5
peaks=$rel/training_peaks.narrowPeak.gz
[ -s "$h5" ] && [ -s "$peaks" ] || { echo "no released model or peaks in $rel" >&2; exit 1; }
case "$(cat "$vs/.git/HEAD")" in "$(cfg tools.variant_scorer_commit)"*) ;; *) false ;; esac ||   # no git on compute nodes
  { echo "variant-scorer is not at commit $(cfg tools.variant_scorer_commit)" >&2; exit 1; }
if [ "$mode" = sh ]; then
  shuf=${4:?usage: 11_null.sbatch <model> <fold> sh <shuffled table> <out dir> <list>}
  out=${5:?usage}
  list=${6:?usage}
  [ -s "$shuf" ] || { echo "no null at $shuf" >&2; exit 1; }
  null_args=(-sh "$shuf")
  # the null run's peak predictions (same model, same peaks): variant-scorer reuses them when their peak ids match
  peak_scores=${shuf%.variant_scores.shuffled.tsv}.peak_scores.tsv
  mkdir -p "$out"
  if [ -s "$peak_scores" ] && [ ! -e "$out/fold_$fold.peak_scores.tsv" ]; then cp "$peak_scores" "$out/fold_$fold.peak_scores.tsv"; fi
else
  out=${4:?usage}
  # the random public SNPs in variant-scorer's list format (chr, pos, allele1 = ref, allele2 = alt, id), file order kept
  list=$RESULTS/$(cfg null.dir)/random_public.variants.tsv
  if [ ! -s "$list" ]; then
    mkdir -p "$(dirname "$list")"
    zcat "$RESULTS/$(cfg null.base)" | awk -F'\t' -v OFS='\t' 'NR > 1 { print "chr" $1, $2, $3, $4, $1 "_" $2 "_" $3 "_" $4 }' \
      > "$list.$$" && mv "$list.$$" "$list"
  fi
  null_args=(--total_shuf "$mode")
fi
mkdir -p "$out"
log=$out/fold_$fold.log
IMAGE_ENV=("PYTHONPATH=$REPO/scripts/pyshim" "TF_FORCE_GPU_ALLOW_GROWTH=true" "PYTHONUNBUFFERED=1")  # unbuffered: true time stamps
echo "$(date +%s) $model fold $fold: $(wc -l < "$list") SNPs ($list, sha256 $(sha256sum "$list" | cut -c1-16)), null ${null_args[*]}," \
  "on $(hostname), GPU '${CUDA_VISIBLE_DEVICES:-none}', $SLURM_CPUS_PER_TASK CPUs" | tee "$log"
rm -f "$out/fold_$fold".chr*.variant_scores.tsv   # variant-scorer resumes from earlier per-chromosome files
in_image python "$vs/src/variant_scoring.per_chrom.py" -l "$list" -sc chrombpnet \
  -g "$RESULTS/$(cfg genome.fasta_plain)" -s "$RESULTS/$(cfg genome.chrom_sizes)" -m "$h5" -p "$peaks" \
  -o "$out/fold_$fold" --no_hdf5 "${null_args[@]}" --random_seed "$(cfg null.random_seed)" --merge 2>&1 |
  awk 'BEGIN { RS = "[\r\n]+" } !/[0-9]+%\|/ && NF { print systime(), $0; fflush() }' | tee -a "$log" | tail -n 30
[ -s "$out/fold_$fold.variant_scores.tsv" ] || { echo "FAIL: no $out/fold_$fold.variant_scores.tsv" >&2; exit 1; }
echo "$(date +%s) done: $out/fold_$fold.variant_scores.tsv ($(($(wc -l < "$out/fold_$fold.variant_scores.tsv") - 1)) SNPs)" | tee -a "$log"

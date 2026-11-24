#!/bin/bash
# Step 4, DeepFARM baseline: SNP lists for scoring the comparison's SNPs with ChromBPNet, each SNP by the fold that
# held its chromosome out.
# The SNPs: the union of the caQTL list (<results>/variant_tests/fold_4/variants.tsv: the caQTL sets and the background
# sample) and the allelic-imbalance list (<results>/allelic_imbalance/Liver/variants.tsv), split by fold test
# chromosomes (<results>/folds/fold_<k>.json).
# Output: <results>/variant_tests/deepfarm/chrombpnet/fold_<k>.variants.tsv (variant-scorer's list format, no header).
# Quick (awk over about 125,000 lines), so it runs where it is called: bash scripts/04_deepfarm_lists.sh
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
out=$RESULTS/variant_tests/deepfarm/chrombpnet
mkdir -p "$out"
for k in 0 1 2 3 4; do
  chroms=$(python3 -c "import json, sys; print(' '.join(json.load(open(sys.argv[1]))['test']))" "$RESULTS/folds/fold_$k.json")
  cat "$RESULTS/variant_tests/fold_4/variants.tsv" "$RESULTS/allelic_imbalance/Liver/variants.tsv" |
    awk -F'\t' -v c=" $chroms " 'index(c, " " $1 " ") && !seen[$5]++' | sort -k1,1V -k2,2n > "$out/fold_$k.variants.tsv"
  echo "fold $k (test $chroms): $(wc -l < "$out/fold_$k.variants.tsv") SNPs"
done

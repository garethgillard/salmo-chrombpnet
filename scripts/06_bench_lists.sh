#!/bin/bash
# Step 6, benchmark: the SNP list every BodyMap and gill model scores, split by fold so that each SNP is scored by the
# fold that held its chromosome out (AGENTS.md, Evaluation, "Benchmark and QC plan").
# The list is the same for all six models (Liver, Brain, Muscle, Ovary, Testis, Gill), so each tissue's test can also
# be run with the other tissues' models (does the matching tissue predict best?). It is the union of:
#   - the allelic-imbalance sites of every tissue (<results>/<ai dir>/<tissue>/variants.tsv: Liver, Brain, Gonad,
#     Muscle, Gill);
#   - the caQTL sets of every tissue and the 100,000-SNP background (<results>/<benchmark.dir>/caqtl/variants.tsv);
#   - the Synchrosmolt gill eQTL SNPs (<results>/<benchmark.dir>/eqtl_synchrosmolt/variants.tsv).
# Output: <results>/<benchmark.dir>/lists/all.variants.tsv and fold_<k>.variants.tsv (variant-scorer's list format,
# no header). Light (awk over a few hundred thousand lines): runs where it is called: bash scripts/06_bench_lists.sh
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
b=$RESULTS/$(cfg benchmark.dir)
ai=$RESULTS/$(cfg allelic_imbalance.dir)
out=$b/lists
mkdir -p "$out"
inputs=("$ai"/{Liver,Brain,Gonad,Muscle,Gill}/variants.tsv "$b/caqtl/variants.tsv" "$b/eqtl_synchrosmolt/variants.tsv")
for f in "${inputs[@]}"; do [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }; echo "$(wc -l < "$f") $f"; done
cat "${inputs[@]}" | awk -F'\t' '!seen[$5]++' | sort -k1,1V -k2,2n > "$out/all.variants.tsv"
echo "all: $(wc -l < "$out/all.variants.tsv") SNPs"
for k in $(seq 0 $(($(cfg folds.n) - 1))); do
  chroms=$(python3 -c "import json, sys; print(' '.join(json.load(open(sys.argv[1]))['test']))" "$RESULTS/folds/fold_$k.json")
  awk -F'\t' -v c=" $chroms " 'index(c, " " $1 " ")' "$out/all.variants.tsv" > "$out/fold_$k.variants.tsv"
  echo "fold $k (test $chroms): $(wc -l < "$out/fold_$k.variants.tsv") SNPs"
done

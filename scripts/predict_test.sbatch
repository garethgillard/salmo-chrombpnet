#!/bin/bash
#SBATCH --job-name=predict_test
#SBATCH --partition=orion
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=1:00:00  # short (longest run so far 6 min): a limit lets SLURM backfill it (G, 2026-11-27)
# Tests of the scorer of your own SNPs (scripts/chrombpnet_predict.py) with one model's scorer files:
#   1. --self-test (the files' test SNPs against variant-scorer's scores) in a Python 3.13 venv with numpy and
#      onnxruntime only (config.yaml tools.scorer_venv), as salmo-snp would run it, without TensorFlow;
#   2. tests/example_snps.tsv (public SNPs and the edge cases) as 10_predict.sbatch runs it (the image, onnxruntime),
#      and the same SNPs as a VCF (plus one multi-allelic row): the shared rows must give the same scores;
#   3. salmo-snp's own reader of per-variant scores (snpdata build.read_variant_scores, config.yaml
#      tools.salmosnp_src, with duckdb) on the salmo-snp file;
#   4. speed: 1,000 random public SNPs of the benchmark background on 16 cores, and 100 on 1 core;
#   5. --folds all on the example SNPs: every scored row has the mean of five, with percentiles when the release has
#      scorer/background_mean.npz and p-values when it has scorer/null.npz (2026-12-01).
# Uses the model's release folder, or its scorer files staged as one (before the release is rebuilt).
# Output: <results>/<scorer.dir>/tests/<model>/; a summary at the end of the job log.
# Submit: scripts/submit.sh scripts/predict_test.sbatch <model>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: predict_test.sbatch <model>}
version=$(cfg release.version)
rel=$RESULTS/release/$version/$model
out=$RESULTS/$(cfg scorer.dir)/tests/$model
fasta=$RESULTS/$(cfg genome.fasta_plain)
threads=${SLURM_CPUS_PER_TASK:-1}
rm -rf "$out" && mkdir -p "$out"
if [ ! -s "$rel/scorer/manifest.json" ]; then  # stage the scorer files as a release folder
  rel=$out/release
  mkdir -p "$rel"
  ln -s "$RESULTS/$(cfg scorer.dir)/$version/$model" "$rel/scorer"
  ln -s "$RESULTS/release/$version/$model/training_peaks.narrowPeak.gz" "$rel/training_peaks.narrowPeak.gz"
fi
IMAGE_ENV=("PYTHONPATH=$RESULTS/$(cfg tools.onnx_py39)" "PYTHONUNBUFFERED=1")
predict() { in_image python "$REPO/scripts/chrombpnet_predict.py" --model "$rel" --genome "$fasta" "$@"; }
summary=()

echo "== 1. self-test in Python 3.13 with numpy and onnxruntime only"
venv=$RESULTS/$(cfg tools.scorer_venv)
"$venv/bin/python" -c "import importlib.util as u; assert u.find_spec('tensorflow') is None; print('no TensorFlow here')"
if "$venv/bin/python" "$REPO/scripts/chrombpnet_predict.py" --model "$rel" --genome "$fasta" --self-test \
     --threads "$threads" | tee "$out/self_test_py313.txt"; then summary+=("1 self-test, Python 3.13: PASS")
else summary+=("1 self-test, Python 3.13: FAIL"); fi

echo "== 2. the example SNPs, as a table and as a VCF"
predict --variants "$REPO/tests/example_snps.tsv" --out "$out/table" --threads "$threads" --top 5
awk -F'\t' 'BEGIN { OFS = "\t"; print "##fileformat=VCFv4.2"; print "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO" }
  NR > 1 { print $1, $2, $5, $3, $4, ".", ".", "." }
  END { print "5", "5630222", "multiallelic", "C", "A,G", ".", ".", "." }' "$REPO/tests/example_snps.tsv" |
  gzip -c > "$out/example_snps.vcf.gz"
predict --variants "$out/example_snps.vcf.gz" --out "$out/vcf" --threads "$threads" --top 5 --no-plots
python3 - "$out/table/scores.tsv" "$out/vcf/scores.tsv" <<'EOF' && summary+=("2 table and VCF: same scores") || summary+=("2 table and VCF: DIFFER")
import csv, sys
t = {(r["id"], r["alt"]): r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
v = {(r["id"], r["alt"]): r for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
shared = sorted(set(t) & set(v))
bad = [k for k in shared if any(t[k][c] != v[k][c] for c in ("scored", "note", "logfc", "jsd", "fold"))]
print(f"{len(t)} table rows, {len(v)} VCF rows, {len(shared)} shared, {len(bad)} differ; "
      f"VCF only: {sorted(set(v) - set(t))}")
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    print(f"  {r['id']:<28} {r['chrom']:>6}:{r['pos']:<10} {r['ref']}>{r['alt']:<3} scored={r['scored']:<5} "
          f"fold={r['fold']:<2} logfc={r['logfc']:<11} pct={r['abs_logfc_percentile']:<8} {r['note']}")
sys.exit(1 if bad else 0)
EOF

echo "== 3. salmo-snp's reader on the salmo-snp file"
PYTHONPATH=$RESULTS/$(cfg tools.salmosnp_src)/snpdata/src "$RESULTS/$(cfg tools.snpscore_venv)/bin/python" - \
  "$out/table/salmo-snp/chrombpnet_${model,,}.tsv.gz" <<'EOF' && summary+=("3 salmo-snp reader: OK") || summary+=("3 salmo-snp reader: FAIL")
import sys
import duckdb
from snpdata.build import read_variant_scores
rows = duckdb.sql(read_variant_scores(sys.argv[1], {})).fetchall()
print(f"salmo-snp read {len(rows)} rows (chrom, start, end, ref, alt, score, percentile): {rows[:3]}")
sys.exit(0 if rows and all(len(r) == 7 for r in rows) else 1)
EOF
cat "$out/table/salmo-snp/layers.yaml"

echo "== 4. speed"
zcat "$RESULTS/$(cfg benchmark.dir)/caqtl/background.tsv.gz" | awk 'NR > 1' | shuf -n 1000 --random-source=<(yes) \
  | awk 'BEGIN { OFS = "\t"; print "chrom", "pos", "ref", "alt" } { print }' > "$out/background_1000.tsv"
head -n 101 "$out/background_1000.tsv" > "$out/background_100.tsv"
t0=$(date +%s)
predict --variants "$out/background_1000.tsv" --out "$out/speed_${threads}cores" --threads "$threads" --top 0 --no-plots
t1=$(date +%s)
predict --variants "$out/background_100.tsv" --out "$out/speed_1core" --threads 1 --top 0 --no-plots
t2=$(date +%s)
summary+=("4 speed: 1,000 SNPs on $threads cores in $((t1 - t0)) s; 100 SNPs on 1 core in $((t2 - t1)) s (with model loading)")

echo "== 5. --folds all: the mean of five, its percentiles and p-values"
predict --variants "$REPO/tests/example_snps.tsv" --out "$out/folds_all" --threads "$threads" --folds all --top 0 \
  --no-plots
python3 - "$out/folds_all/scores.tsv" "$rel/scorer/manifest.json" <<'EOF' && summary+=("5 --folds all: OK") || summary+=("5 --folds all: FAIL")
import csv, json, sys
m = json.load(open(sys.argv[2]))
rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["scored"] == "true"]
need = ["logfc", "abs_logfc", "jsd"] + (["abs_logfc_percentile", "jsd_percentile"] if "background_mean" in m else []) \
    + (["logfc_pval", "abs_logfc_pval", "jsd_pval"] if "null" in m else [])
bad = [r["id"] for r in rows if r["fold"] != "all" or any(r[c] == "" for c in need)]
print(f"{len(rows)} scored rows with --folds all; columns required: {', '.join(need)}; rows lacking one: {bad}")
for r in rows[:3]:
    print(f"  {r['id']:<28} logfc={r['logfc']:<11} pct={r['abs_logfc_percentile']:<8} p={r.get('abs_logfc_pval', '')}")
sys.exit(1 if bad or not rows else 0)
EOF

echo "== summary ($model, $(date '+%F %T'))"
printf '%s\n' "${summary[@]}" | tee "$out/summary.txt"
! grep -q 'FAIL\|DIFFER' "$out/summary.txt"

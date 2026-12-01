#!/bin/bash
# Step 11, publishing a model's p-value files (G, 2026-12-01: "Get everything up to date, and delivered live on
# salmobase datafiles for salmo-snp to use them"; salmo-snp docs/CHROMBPNET.md, What to make 4).
# Puts the checked bundle of scripts/13_null_scorer.sbatch (<results>/null/v1/<model>/scorer/: null.npz,
# background_mean.npz, manifest.json, test_variants.tsv, chrombpnet_predict.py) into the model's scorer files
# (<results>/scorer/v1/<model>/), which scripts/07_release.sbatch copies into the release; then rebuild the release,
# run scripts/predict_test.sbatch, dry-run and upload (scripts/08_salmobase_sync.sh, with G's go-ahead).
# Keeps every file it replaces in <results>/scorer/v1/superseded/<model>_<YYYYMMDD>/.
# Checks first: the bundle's manifest equals the scorer's apart from what the bundle adds (the null and
# background_mean blocks, the test_variants p-value keys); the bundle's test_variants.tsv has the scorer's test SNPs
# in the same order with the same scores; every other scorer file is left as it is.
# Usage: scripts/14_null_publish.sh <model>   (light: a login node is fine)
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
model=${1:?usage: 14_null_publish.sh <model>}
version=$(cfg release.version)
bundle=$RESULTS/$(cfg null.dir)/$version/$model/scorer
dest=$RESULTS/$(cfg scorer.dir)/$version/$model
keep=$RESULTS/$(cfg scorer.dir)/$version/superseded/${model}_$(date +%Y%m%d)
files=(null.npz background_mean.npz manifest.json test_variants.tsv chrombpnet_predict.py)
for f in "${files[@]}"; do [ -s "$bundle/$f" ] || { echo "no $bundle/$f: run scripts/13_null_scorer.sbatch $model" >&2; exit 1; }; done
[ -s "$dest/manifest.json" ] || { echo "no scorer files in $dest" >&2; exit 1; }
python3 - "$dest/manifest.json" "$bundle/manifest.json" "$dest/test_variants.tsv" "$bundle/test_variants.tsv" <<'EOF'
import csv, json, sys
old, new = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
added = {"null", "background_mean"}
assert set(new) == set(old) | added, f"manifest keys: {sorted(set(new) ^ (set(old) | added))}"
for k in old:
    if k == "test_variants":
        extra = set(new[k]) - set(old[k])
        assert all(new[k][x] == old[k][x] for x in old[k]), "test_variants block changed"
        assert extra <= {"pvalue_score_tolerance", "pvalue_source"}, f"test_variants gained {extra}"
    else:
        assert new[k] == old[k], f"manifest block {k} differs"
a = list(csv.DictReader(open(sys.argv[3]), delimiter="\t"))
b = list(csv.DictReader(open(sys.argv[4]), delimiter="\t"))
assert len(a) == len(b) and all(x[c] == y[c] for x, y in zip(a, b) for c in x), "test SNPs or their scores differ"
assert all(y[c] != "" for y in b for c in ("logfc_pval", "abs_logfc_pval", "jsd_pval")), "a test SNP lacks a p-value"
print(f"manifest: the scorer's, plus {', '.join(sorted(added))}; test_variants.tsv: the same {len(a)} SNPs and scores, "
      f"with their p-values")
EOF
mkdir -p "$keep"
for f in "${files[@]}"; do [ -e "$dest/$f" ] && cp -p "$dest/$f" "$keep/"; done
before=$(cd "$dest" && find . -type f | sort | xargs sha256sum)
for f in "${files[@]}"; do cp "$bundle/$f" "$dest/$f"; done
after=$(cd "$dest" && find . -type f | sort | xargs sha256sum)
echo "$model: scorer files updated in $dest (replaced files kept in $keep):"
diff <(echo "$before") <(echo "$after") | grep '^[<>]' || true

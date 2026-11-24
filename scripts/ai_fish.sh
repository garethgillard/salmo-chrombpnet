#!/bin/bash
# Step 4, allelic imbalance: the fish of one BodyMap tissue and their ATAC BAMs, as <results>/<ai dir>/<tissue>/fish.tsv
# (fish, VCF sample, condition, replicate, BAM). A replicate is one fish (conditions.tsv: "fish X,Y,Z" in replicate
# order R1, R2, R3, as nf-RASQUAL's metadata pairs them, e.g. A14_AF = Brain_Mature_Female_R1); the BAM is that
# replicate's nf-core mergedLibrary BAM (samples.tsv bams). Light: runs on the login node.
# Usage: scripts/ai_fish.sh <tissue, e.g. Liver>
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
tissue=${1:?usage: ai_fish.sh <tissue>}
out=$RESULTS/$(cfg allelic_imbalance.dir)/$tissue
mkdir -p "$out"
awk -F'\t' -v t="$tissue" '
  FNR == 1 { file++ }
  file == 1 && FNR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
  file == 1 { bams[$c["condition"]] = $c["bams"]; next }
  FNR == 1 { next }
  index($1, t "_") == 1 && index($2, "BodyMap") == 1 {   # BodyMap, and the 2026 gill libraries (BodyMap_gill_2026)
    n = split($5, reps, ",")
    if (!match($6, /fish [A-Za-z0-9,]+/)) { print "no fish list for " $1 > "/dev/stderr"; exit 1 }
    split(substr($6, RSTART + 5, RLENGTH - 5), fish, ",")
    if (length(fish) != n) { print "fish and replicates differ in number for " $1 > "/dev/stderr"; exit 1 }
    m = split(bams[$1], b, ",")
    for (i = 1; i <= n; i++) {
      bam = ""
      for (j = 1; j <= m; j++) if (index(b[j], "_" reps[i] ".")) bam = b[j]
      if (bam == "") { print "no BAM for " $1 " " reps[i] > "/dev/stderr"; exit 1 }
      print fish[i] "\t" fish[i] "_AF\t" $1 "\t" reps[i] "\t" bam
    }
  }' samples.tsv conditions.tsv > "$out/fish.tsv"
cat "$out/fish.tsv"

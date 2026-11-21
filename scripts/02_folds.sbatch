#!/bin/bash
#SBATCH --job-name=folds
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Step 2: five folds of whole chromosomes, and how exposed each fold's test set is to Ss4R leakage.
#   1. Test groups: chromosomes 1-29 split into 5 groups of near-equal length (longest first, each into the group
#      with the fewest bp), so that every chromosome is a test chromosome in exactly one fold.
#   2. Fold k: test = group k; valid = the chromosomes of group k+1 (mod 5) whose total length is closest to
#      folds.valid_fraction of chromosomes 1-29; train = the rest.
#   3. chrombpnet prep splits writes <results>/folds/fold_<k>.json; folds.tsv (repository) lists them.
#   4. Leakage exposure (salmo-snp synteny.tsv and lore.tsv): each test bp, and each condition's test peak summit,
#      is put in one class:
#        lore_partner_train  in a LORe region, homeologous block partner on a training chromosome
#        aore_partner_train  in another homeologous block whose partner is on a training chromosome
#        partner_not_train   in a homeologous block whose partner is a valid or test chromosome
#        no_block            in no homeologous block
#      Writes <results>/folds/fold_<k>.test_classes.bed (for the pilot's stratified metrics) and
#      reports/step2_fold_leakage.tsv. The pilot compares test metrics between these classes (AGENTS.md, step 2).
# Needs 02_reference and 02_peaks. Submit: scripts/submit.sh scripts/02_folds.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

sizes=$RESULTS/$(cfg genome.chrom_sizes)
snp=$RESULTS/$(cfg salmosnp.dir)
p=$(cfg genome.prefix)
nf=$(cfg folds.n)
vfrac=$(cfg folds.valid_fraction)
out=$RESULTS/folds
work=$SCRATCH/work/folds
rm -rf "$work"
mkdir -p "$out" "$work"

# 1-2. fold design: fold <tab> test chroms <tab> valid chroms (comma-separated)
awk -F'\t' -v n="$nf" -v vfrac="$vfrac" '
  { len[$1] = $2; total += $2; names[NR] = $1 }
  END {
    m = NR
    for (i = 1; i <= m; i++) for (j = i + 1; j <= m; j++)      # sort by length, longest first
      if (len[names[j]] > len[names[i]]) { t = names[i]; names[i] = names[j]; names[j] = t }
    for (g = 0; g < n; g++) gsum[g] = 0
    for (i = 1; i <= m; i++) {                                   # each into the group with the fewest bp
      best = 0; for (g = 1; g < n; g++) if (gsum[g] < gsum[best]) best = g
      grp[best] = grp[best] (grp[best] == "" ? "" : ",") names[i]; gsum[best] += len[names[i]]
    }
    target = vfrac * total
    for (k = 0; k < n; k++) {
      nb = split(grp[(k + 1) % n], c, ","); bestd = -1
      for (mask = 1; mask < 2 ^ nb; mask++) {                     # subset of the next group closest to target
        s = 0; sel = ""
        for (b = 1; b <= nb; b++) if (int(mask / 2 ^ (b - 1)) % 2) { s += len[c[b]]; sel = sel (sel == "" ? "" : ",") c[b] }
        d = s > target ? s - target : target - s
        if (bestd < 0 || d < bestd) { bestd = d; bestsel = sel }
      }
      print k "\t" grp[k] "\t" bestsel
    }
  }' "$sizes" > "$work/design.tsv"

folds_tsv=$REPO/folds.tsv
printf 'fold\ttest\tvalid\ttrain\ttest_pct\tvalid_pct\ttrain_pct\n' > "$folds_tsv"
while IFS=$'\t' read -r k test valid; do
  in_image chrombpnet prep splits -c "$sizes" -tcr $(tr ',' ' ' <<< "$test") -vcr $(tr ',' ' ' <<< "$valid") \
    -op "$out/fold_$k" > /dev/null
  awk -F'\t' -v k="$k" -v test=",$test," -v valid=",$valid," '
    { if (index(test, "," $1 ",")) { t += $2 } else if (index(valid, "," $1 ",")) { v += $2 }
      else { r += $2; tr = tr (tr == "" ? "" : ",") $1 }; all += $2 }
    END { gsub(/^,|,$/, "", test); gsub(/^,|,$/, "", valid)
          printf "%s\t%s\t%s\t%s\t%.1f\t%.1f\t%.1f\n", k, test, valid, tr, 100 * t / all, 100 * v / all, 100 * r / all }' \
    "$sizes" >> "$folds_tsv"
done < "$work/design.tsv"
cp "$folds_tsv" "$out/"

# 4. leakage exposure
tail -n +2 "$snp/synteny.tsv" | awk -F'\t' -v OFS='\t' -v p="$p" '{ print p $1, $2, $3, p $4 }' | sort -k1,1 -k2,2n > "$work/blocks.bed"
tail -n +2 "$snp/lore.tsv" | awk -F'\t' -v OFS='\t' -v p="$p" '{ print p $1, ($2 > 0 ? $2 - 1 : 0), $3, $4 }' | sort -k1,1 -k2,2n > "$work/lore.bed"
leak=$REPO/reports/step2_fold_leakage.tsv
printf 'fold\tset\tlore_partner_train\taore_partner_train\tpartner_not_train\tno_block\ttotal\n' > "$leak"
tail -n +2 "$folds_tsv" | while IFS=$'\t' read -r k test valid train rest; do
  awk -F'\t' -v OFS='\t' -v test=",$test," 'index(test, "," $1 ",") { print $1, 0, $2 }' "$sizes" | sort -k1,1 -k2,2n > "$work/test.bed"
  # blocks on test chromosomes, labelled by where the partner is in this fold
  awk -F'\t' -v OFS='\t' -v test=",$test," -v train=",$train," 'index(test, "," $1 ",") {
      print $1, $2, $3, (index(train, "," $4 ",") ? "partner_train" : "partner_not_train") }' "$work/blocks.bed" \
    | sort -k1,1 -k2,2n > "$work/test_blocks.bed"
  {
    awk -F'\t' -v OFS='\t' '$4 == "partner_not_train"' "$work/test_blocks.bed"
    awk -F'\t' -v OFS='\t' '$4 == "partner_train"' "$work/test_blocks.bed" > "$work/pt.bed"
    in_image bedtools intersect -a "$work/pt.bed" -b "$work/lore.bed" | awk -v OFS='\t' '{ print $1, $2, $3, "lore_partner_train" }'
    in_image bedtools subtract -a "$work/pt.bed" -b "$work/lore.bed" | awk -v OFS='\t' '{ print $1, $2, $3, "aore_partner_train" }'
    in_image bedtools subtract -a "$work/test.bed" -b "$work/blocks.bed" | awk -v OFS='\t' '{ print $1, $2, $3, "no_block" }'
  } | sort -k1,1 -k2,2n > "$out/fold_$k.test_classes.bed"
  awk -F'\t' -v k="$k" '{ s[$4] += $3 - $2; t += $3 - $2 }
    END { printf "%s\ttest bp\t%.1f%%\t%.1f%%\t%.1f%%\t%.1f%%\t%d\n", k, 100 * s["lore_partner_train"] / t,
          100 * s["aore_partner_train"] / t, 100 * s["partner_not_train"] / t, 100 * s["no_block"] / t, t }' \
    "$out/fold_$k.test_classes.bed" >> "$leak"
  # each condition's test peak summits by class
  awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) f[$i] = i; next } { print $f["condition"] "\t" $f["peaks"] }' "$REPO/samples.tsv" |
  while IFS=$'\t' read -r cond peaks; do
    awk -F'\t' -v OFS='\t' -v test=",$test," 'index(test, "," $1 ",") { s = $2 + $10; print $1, s, s + 1 }' "$peaks" \
      | sort -k1,1 -k2,2n > "$work/summits.bed"
    in_image bedtools intersect -a "$work/summits.bed" -b "$out/fold_$k.test_classes.bed" -wa -wb |
      awk -F'\t' -v k="$k" -v c="$cond" '{ s[$7]++; t++ }
        END { printf "%s\t%s peaks\t%.1f%%\t%.1f%%\t%.1f%%\t%.1f%%\t%d\n", k, c, 100 * s["lore_partner_train"] / t,
              100 * s["aore_partner_train"] / t, 100 * s["partner_not_train"] / t, 100 * s["no_block"] / t, t }' >> "$leak"
  done
done
column -t -s $'\t' "$folds_tsv"
echo
grep -E 'test bp|Liver_Immature_Female|HeadKidney_invivo_pbs|Gill_Immature_Male|MidGastrulation' "$leak" | column -t -s $'\t'
rm -rf "$work"

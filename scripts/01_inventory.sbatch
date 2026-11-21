#!/bin/bash
#SBATCH --job-name=inventory
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
# Step 1: inventory of every replicate BAM (mergedLibrary *.mLb.clN.sorted.bam) of the conditions in
# conditions.tsv, used or not:
#   size and date; reference (@SQ names and lengths against the Ensembl Ssal_v3.1 .fai, and their order);
#   the BWA index in the @PG line; reads (records, i.e. both mates) from samtools idxstats and from
#   nf-core's flagstat; nf-core QC: ataqv TSS enrichment, MACS2 narrowPeak FRiP and peak count.
# Also checks nf-core's merged-replicate BAM (mergedReplicate *.mRp.clN.sorted.bam) of each condition: its read
# groups, read count and @SQ list. samples.tsv's merged_bam_from says what <results>/bams/<condition>.bam is:
#   the mRp BAM (a link) if it holds exactly the chosen replicates and their reads; the replicate BAM (a link) if
#   only one is used; otherwise "samtools merge" (scripts/01_merge.sbatch). scripts/01_condition_bams.sh acts on it.
# peaks_from is the narrowPeak called on the same replicates (nf-core's merged-replicate or replicate peaks, or
# our own call, scripts/02_call_peaks.sbatch); peaks is the training peak file that scripts/02_peaks.sbatch makes.
# Writes reports/step1_replicates.tsv (one row per replicate) and samples.tsv (one row per condition).
# Needs <results>/genome from 01_genome.sbatch. Submit: scripts/submit.sh scripts/01_inventory.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
use_module samtools

nf=$(cfg data.nfcore)
fai=$RESULTS/$(cfg genome.fasta).fai
out=$RESULTS/qc/inventory
mkdir -p "$out/headers" "$REPO/reports"
cut -f1,2 "$fai" | sort > "$out/ensembl_sq.txt"

reps_tsv=$REPO/reports/step1_replicates.tsv
printf '%s\t' condition replicate used bam bam_gb bam_date sq_n sq_vs_ensembl sq_order bwa_index \
  reads reads_nfcore_flagstat reads_chr1_29 tss_enrichment frip peaks | sed 's/\t$/\n/' > "$reps_tsv"
mrp_tsv=$out/merged_replicate_bams.tsv
printf 'condition\tmrp_bam\tmrp_reads\tmrp_replicates\tchosen_replicates\tmrp_sq_vs_ensembl\n' > "$mrp_tsv"

num() { [ -s "$1" ] && grep -v '^#' "$1" | tail -1 | cut -f2 || echo NA; }  # value in an nf-core _mqc.tsv

tail -n +2 "$REPO/conditions.tsv" | while IFS=$'\t' read -r cond dataset lab run reps note; do
  lib=$nf/$run/results/bwa/mergedLibrary
  found=0
  for bam in "$lib"/AtlanticSalmon_ATAC_"${cond}"_R[0-9]*.mLb.clN.sorted.bam; do
    [ -e "$bam" ] || continue
    found=1
    name=$(basename "$bam" .mLb.clN.sorted.bam)
    rep=${name##*_}
    used=no; [[ ",$reps," == *",$rep,"* ]] && used=yes
    hdr=$out/headers/$name.header.txt
    samtools view -H --no-PG "$bam" > "$hdr"
    awk -F'\t' '/^@SQ/ { for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); if ($i ~ /^LN:/) ln = substr($i, 4) }
                         print sn "\t" ln }' "$hdr" > "$out/headers/$name.sq.txt"
    sq_n=$(wc -l < "$out/headers/$name.sq.txt")
    if sort "$out/headers/$name.sq.txt" | cmp -s - "$out/ensembl_sq.txt"; then sq_check=identical
    else
      miss=$(sort "$out/headers/$name.sq.txt" | comm -13 - "$out/ensembl_sq.txt" | wc -l)
      extra=$(sort "$out/headers/$name.sq.txt" | comm -23 - "$out/ensembl_sq.txt" | wc -l)
      sq_check="differs: ${miss} Ensembl name/length pairs missing, ${extra} not in Ensembl"
    fi
    # no "| head" in pipelines here: with pipefail, the writer's SIGPIPE (exit 141) would stop the job
    sq_order=$(awk 'NR <= 5 { printf "%s%s", (NR > 1 ? "," : ""), $1 } END { print "" }' "$out/headers/$name.sq.txt")
    bwa_index=$(awk '/^@PG/ && /ID:bwa/ && match($0, /BWAIndex\/[^ \t]+/) { print substr($0, RSTART, RLENGTH); exit }' "$hdr")
    samtools idxstats "$bam" > "$out/headers/$name.idxstats.txt"
    reads=$(awk '{ s += $3 } END { print s }' "$out/headers/$name.idxstats.txt")
    reads_chr=$(awk '$1 ~ /^([1-9]|1[0-9]|2[0-9])$/ { s += $3 } END { print s }' "$out/headers/$name.idxstats.txt")
    fs=$lib/samtools_stats/$name.mLb.clN.sorted.bam.flagstat
    reads_fs=$( [ -s "$fs" ] && awk '/in total/ { print $1; exit }' "$fs" || echo NA)
    aq=$lib/ataqv/narrowPeak/$name.mLb.clN.ataqv.json
    tss=$( [ -s "$aq" ] && awk 'match($0, /"tss_enrichment": *[0-9.eE+-]+/) { s = substr($0, RSTART, RLENGTH)
                                    sub(/.*: */, "", s); printf "%.2f", s; found = 1; exit } END { if (!found) print "NA" }' "$aq" || echo NA)
    frip=$(num "$lib/macs/narrowPeak/qc/$name.mLb.clN_peaks.FRiP_mqc.tsv")
    peaks=$(num "$lib/macs/narrowPeak/qc/$name.mLb.clN_peaks.count_mqc.tsv")
    printf '%s\t' "$cond" "$rep" "$used" "$bam" "$(stat -c %s "$bam" | awk '{ printf "%.2f", $1 / 1e9 }')" \
      "$(date -r "$bam" +%F)" "$sq_n" "$sq_check" "$sq_order" "${bwa_index:-NA}" "$reads" "$reads_fs" \
      "$reads_chr" "$tss" "$frip" "$peaks" | sed 's/\t$/\n/' >> "$reps_tsv"
  done
  [ "$found" = 1 ] || printf '%s\tNA\tmissing\t%s\n' "$cond" "no BAMs in $lib" >> "$reps_tsv"

  mrp=$nf/$run/results/bwa/mergedReplicate/AtlanticSalmon_ATAC_${cond}.mRp.clN.sorted.bam
  if [ -s "$mrp" ] && [ -s "$mrp.bai" ]; then
    samtools view -H --no-PG "$mrp" > "$out/headers/$cond.mRp.header.txt"
    mrp_reads=$(samtools idxstats "$mrp" | awk '{ s += $3 } END { print s }')
    mrp_reps=$(awk -F'\t' '/^@RG/ { for (i = 2; i <= NF; i++) if ($i ~ /^SM:/) { s = substr($i, 4); sub(/.*_/, "", s); print s } }' \
                 "$out/headers/$cond.mRp.header.txt" | sort -u | paste -sd,)
    awk -F'\t' '/^@SQ/ { for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); if ($i ~ /^LN:/) ln = substr($i, 4) }
                         print sn "\t" ln }' "$out/headers/$cond.mRp.header.txt" | sort > "$out/headers/$cond.mRp.sq.txt"
    if cmp -s "$out/headers/$cond.mRp.sq.txt" "$out/ensembl_sq.txt"; then mrp_sq=identical; else mrp_sq=differs; fi
    want=$(tr ',' '\n' <<< "$reps" | sort -u | paste -sd,)
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$cond" "$mrp" "$mrp_reads" "$mrp_reps" "$want" "$mrp_sq" >> "$mrp_tsv"
  fi
done

# samples.tsv: one row per condition, from conditions.tsv and the replicates used.
samples=$REPO/samples.tsv
awk -F'\t' -v OFS='\t' -v nf="$nf" -v bams="$RESULTS/bams" -v res="$RESULTS" '
  function median(list,   a, n, i, j, t) {
    n = split(list, a, ",")
    for (i = 1; i <= n; i++) for (j = i + 1; j <= n; j++) if (a[j] + 0 < a[i] + 0) { t = a[i]; a[i] = a[j]; a[j] = t }
    return n % 2 ? a[(n + 1) / 2] : (a[n / 2] + a[n / 2 + 1]) / 2
  }
  FNR == 1 { next }
  FILENAME == ARGV[1] {                     # step1_replicates.tsv
    if ($3 != "yes") next
    c = $1
    nused[c]++
    bam[c] = bam[c] (bam[c] == "" ? "" : ",") $4
    rd[c] += $11; rdlist[c] = rdlist[c] (rdlist[c] == "" ? "" : ",") $11
    tss[c] = tss[c] (tss[c] == "" ? "" : ",") $14
    frip[c] = frip[c] (frip[c] == "" ? "" : ",") ($15 == "NA" ? "NA" : sprintf("%.3f", $15))
    next
  }
  FILENAME == ARGV[2] {                     # merged_replicate_bams.tsv
    if ($4 == $5 && $6 == "identical") { mrp[$1] = $2; mrp_reads[$1] = $3 }
    next
  }
  FNR == 2 { print "condition", "dataset", "lab", "replicates", "bams", "reads", "reads_per_replicate",
                   "tss_enrichment", "tss_median", "frip", "frip_median", "nfcore_peaks", "nfcore_peaks_file",
                   "merged_bam", "merged_bam_from", "peaks_from", "peaks", "note" }
  {                                         # conditions.tsv
    c = $1
    pk = nf "/" $4 "/results/bwa/mergedReplicate/macs/narrowPeak/AtlanticSalmon_ATAC_" c ".mRp.clN_peaks.narrowPeak"
    n = "NA"; if ((getline line < pk) > 0) { n = 1; while ((getline line < pk) > 0) n++ }; close(pk)
    # the condition BAM, and the peaks called on exactly the same replicates
    if (nused[c] == 1) {                                                 # one replicate: its BAM and its peaks
      from = bam[c]; pfrom = bam[c]
      sub(/\/mergedLibrary\/[^\/]*$/, "/mergedLibrary/macs/narrowPeak/", pfrom)
      rname = bam[c]; sub(/.*\//, "", rname); sub(/\.sorted\.bam$/, "", rname)
      pfrom = pfrom rname "_peaks.narrowPeak"
    } else if (c in mrp && mrp_reads[c] == rd[c]) { from = mrp[c]; pfrom = pk }   # nf-core merged exactly these
    else { from = "samtools merge"; pfrom = res "/peaks/macs2/" c "/" c "_peaks.narrowPeak" }  # 02_call_peaks
    print c, $2, $3, $5, bam[c], rd[c], rdlist[c], tss[c], sprintf("%.2f", median(tss[c])), frip[c],
          sprintf("%.3f", median(frip[c])), n, pk, bams "/" c ".bam", from, pfrom, res "/peaks/" c ".narrowPeak", $6
  }' "$reps_tsv" "$mrp_tsv" "$REPO/conditions.tsv" > "$samples"

cp "$mrp_tsv" "$REPO/reports/step1_merged_replicate_bams.tsv"
cp "$reps_tsv" "$samples" "$out/"
echo "replicates: $(($(wc -l < "$reps_tsv") - 1)) rows; conditions: $(($(wc -l < "$samples") - 1)) rows"
column -t -s $'\t' "$reps_tsv" | cut -c1-250

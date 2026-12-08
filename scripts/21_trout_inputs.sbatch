#!/bin/bash
#SBATCH --job-name=trout_inputs
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
# The cross-species pilot (G, 2026-12-08: "Run the cross-species pilot, but only select conditions. Start with bodymap
# liver and brain for testing"): the rainbow trout inputs of one BodyMap tissue, made as the salmon tissue models'
# were (scripts/03_bigwig.sbatch, 05_model_inputs.sbatch), from AQUA-FAANG's trout nf-core BAMs (USDA_OmykA_1.1):
#   0. once: the trout chromosomes renamed chr<name> (ChromBPNet's pandas reads would turn "1" into a number),
#      <results>/<crossspecies.dir>/trout/genome/ (FASTA, .fai, chrom.sizes, blacklist);
#   1. the tissue's cut-site bigwig from all its libraries together (ChromBPNet's reads_to_bigwig, which finds the
#      reads' shift and moves the 5' ends to the Tn5 cut site): trout/bigwigs/<tissue>_unstranded.bw and .log;
#   2. its peaks: MACS2 on all its libraries together, with nf-core/atacseq 1.2.1's command and container and the trout
#      runs' --macs_gsize (trout/peaks/macs2/<tissue>/);
#   3. the peaks filtered as the salmon training peaks are (chromosomes only, renamed; peaks within regions.flank bp of
#      the blacklist dropped; sorted): trout/peaks/<tissue>.narrowPeak.
# The libraries: all <tissue> ATAC libraries of the trout BodyMap, as on salmobase's trackhub (12 for liver and brain).
# Steps 1 and 2 run side by side. Resumable: finished outputs are kept.
# Submit: scripts/submit.sh --nice=1000 scripts/21_trout_inputs.sbatch <tissue>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tissue=${1:?usage: 21_trout_inputs.sbatch <tissue>}
top=$RESULTS/$(cfg crossspecies.dir)/trout
gdir=$top/genome
fa=$gdir/Omyk_A1.1.chr.fa
sizes=$gdir/chrom.sizes
bl=$gdir/RainbowTrout_blacklist.chr.bed
bwdir=$top/bigwigs
macs=$top/peaks/macs2/$tissue
peaks=$top/peaks/$tissue.narrowPeak
work=$SCRATCH/work/trout_inputs/$tissue
mkdir -p "$gdir" "$bwdir" "$macs" "$work"
echo "trout $tissue: $(hostname), $(date '+%F %T')"

# 0. genome (once; another tissue's job may be making it)
exec 9> "$gdir/.lock"
flock 9
if [ ! -s "$sizes" ]; then
  src=$(cfg crossspecies.trout_fasta)
  mapfile -t chroms < <(cut -f1 "$src.fai" | grep -E "$(cfg crossspecies.trout_chroms)")
  echo "genome: ${#chroms[@]} chromosomes from $src"
  in_image samtools faidx "$src" "${chroms[@]}" | sed 's/^>/>chr/' > "$fa.part"
  mv "$fa.part" "$fa"
  in_image samtools faidx "$fa"
  cut -f1,2 "$fa.fai" > "$sizes.part" && mv "$sizes.part" "$sizes"
  awk -F'\t' -v OFS='\t' 'NR == FNR { keep[$1] = 1; next } ("chr" $1) in keep { $1 = "chr" $1; print }' \
    "$sizes" "$(cfg crossspecies.trout_blacklist)" | sort -k1,1 -k2,2n > "$bl"
  echo "genome: $(wc -l < "$sizes") chromosomes, $(awk '{ s += $2 } END { print s }' "$sizes") bp; blacklist $(wc -l < "$bl") regions"
fi
flock -u 9

bams=()
for f in "$(cfg crossspecies.trout_nfcore)"/BodyMap/ATAC/"$tissue"/results/bwa/mergedLibrary/RainbowTrout_ATAC_"$tissue"_*_R*.mLb.clN.sorted.bam; do
  [ -s "$f" ] && bams+=("$f")
done
[ "${#bams[@]}" -gt 0 ] || { echo "no BAMs for $tissue" >&2; exit 1; }
echo "${#bams[@]} libraries: $(for b in "${bams[@]}"; do basename "$b" .mLb.clN.sorted.bam; done | tr '\n' ' ')"

# 1. bigwig (in the background)
bw=$bwdir/${tissue}_unstranded.bw
if [ ! -s "$bw" ]; then
  (
    set -euo pipefail
    tag=$work/$tissue.tagAlign
    in_image bash -c '
      set -euo pipefail
      sizes=$1; tag=$2; shift 2
      : > "$tag"
      for bam in "$@"; do
        chroms=$(cut -f1 "$sizes" | sed "s/^chr//" | tr "\n" " ")
        samtools view -u "$bam" $chroms 2> /dev/null | bedtools bamtobed -i stdin |
          awk -v OFS="\t" "{ print \"chr\" \$1, \$2, \$3, \"N\", 1000, \$6 }" >> "$tag"
      done
    ' _ "$sizes" "$tag" "${bams[@]}"
    echo "bigwig: $(wc -l < "$tag") reads"
    mkdir -p "$work/tmp"
    in_image python -m chrombpnet.helpers.preprocessing.reads_to_bigwig -itag "$tag" -d ATAC -g "$fa" -c "$sizes" \
      -op "$work/$tissue" --tmpdir "$work/tmp" 2>&1 | grep -v -E '^(WARNING|INFO)' > "$work/$tissue.bigwig.log"
    grep -q 'Current estimated shift' "$work/$tissue.bigwig.log" || { echo "FAIL: no shift estimate" >&2; exit 1; }
    cp "$work/${tissue}_unstranded.bw" "$bw.part" && mv "$bw.part" "$bw"
    cp "$work/$tissue.bigwig.log" "$bwdir/$tissue.log"
    rm -f "$tag"
  ) > "$work/bigwig.out" 2>&1 &
  bw_pid=$!
fi

# 2. peaks: MACS2 on all the tissue's libraries
if [ ! -s "$macs/${tissue}_peaks.narrowPeak" ]; then
  mw=$work/macs2
  rm -rf "$mw" && mkdir -p "$mw"
  apptainer exec --cleanenv --env PYTHONNOUSERSITE=1 --env "TMPDIR=$TMPDIR" "$(cfg peaks.nfcore_image)" \
    "$(cfg peaks.macs2)" callpeak -t "${bams[@]}" -f BAMPE -g "$(cfg crossspecies.trout_macs_gsize)" -n "$tissue" \
    --outdir "$mw" --keep-dup all --nomodel 2>&1 | tail -n 5
  cp "$mw/${tissue}_peaks.narrowPeak" "$mw/${tissue}_summits.bed" "$mw/${tissue}_peaks.xls" "$macs/"
  rm -rf "$mw"
fi
echo "MACS2: $(wc -l < "$macs/${tissue}_peaks.narrowPeak") peaks, $(date '+%F %T')"

# 3. peaks filtered as the salmon training peaks
if [ ! -s "$peaks" ]; then
  tmp=$work/filter
  mkdir -p "$tmp"
  in_image bedtools slop -i "$bl" -g "$sizes" -b "$(cfg regions.flank)" > "$tmp/blacklist_slop.bed"
  awk -F'\t' -v OFS='\t' 'NR == FNR { keep[$1] = 1; next } ("chr" $1) in keep { $1 = "chr" $1; print }' \
    "$sizes" "$macs/${tissue}_peaks.narrowPeak" > "$tmp/chr.narrowPeak"
  in_image bedtools intersect -v -a "$tmp/chr.narrowPeak" -b "$tmp/blacklist_slop.bed" | sort -k1,1 -k2,2n > "$tmp/out.narrowPeak"
  printf 'peaks in\ton chromosomes\tnear blacklist\tkept\n%s\t%s\t%s\t%s\n' "$(wc -l < "$macs/${tissue}_peaks.narrowPeak")" \
    "$(wc -l < "$tmp/chr.narrowPeak")" "$(($(wc -l < "$tmp/chr.narrowPeak") - $(wc -l < "$tmp/out.narrowPeak")))" \
    "$(wc -l < "$tmp/out.narrowPeak")"
  cp "$tmp/out.narrowPeak" "$peaks.part" && mv "$peaks.part" "$peaks"
  rm -rf "$tmp"
fi

if [ -n "${bw_pid:-}" ]; then
  wait "$bw_pid" || { cat "$work/bigwig.out" >&2; echo "FAIL: bigwig" >&2; exit 1; }
  cat "$work/bigwig.out"
fi
grep 'Current estimated shift' "$bwdir/$tissue.log" || true
echo "done: $bw ($(stat -c %s "$bw") bytes), $peaks ($(wc -l < "$peaks") peaks), $(date '+%F %T')"
rm -rf "$work"

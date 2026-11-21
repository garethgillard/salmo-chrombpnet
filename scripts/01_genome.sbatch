#!/bin/bash
#SBATCH --job-name=genome
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Step 1: get the Ensembl Ssal_v3.1 genome (soft-masked, from salmobase) into <results>/genome/, record its
# checksums, and check that it has the same sequences as the FASTA that nf-core aligned the BAMs to
# (samtools dict: name, length and MD5 of the upper-case sequence, as in the SAM M5 tag).
# Submit: scripts/submit.sh scripts/01_genome.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
use_module samtools

url=$(cfg genome.url)
nfcore_fasta=$(cfg genome.nfcore_fasta)
fa=$(basename "$url")
work=$SCRATCH/work/genome
dest=$RESULTS/genome
mkdir -p "$work" "$dest"
cd "$work"

for f in "$fa" "$fa.fai" "$fa.gzi"; do
  curl -sS --fail --retry 3 -C - -o "$f" "$(dirname "$url")/$f"
done
gzip -t "$fa"
samtools faidx "$fa" --fai-idx check.fai --gzi-idx check.gzi
cmp "$fa.fai" check.fai && echo "salmobase .fai matches the FASTA"

samtools dict -a Ssal_v3.1 -s "Salmo salar" "$fa" > ensembl.dict
samtools dict -a Ssal_v3.1 -s "Salmo salar" "$nfcore_fasta" > nfcore.dict
sq() { grep '^@SQ' "$1" | cut -f2-4 | sort; }
if diff <(sq ensembl.dict) <(sq nfcore.dict) > dict.diff; then
  same="yes: same names, lengths and upper-case MD5 for all $(grep -c '^@SQ' ensembl.dict) sequences"
else
  same="NO: $(grep -c '^[<>]' dict.diff) differing @SQ lines (see dict.diff)"
fi

{
  echo "genome: $url"
  echo "downloaded: $(date '+%F %T')"
  echo "size: $(stat -c %s "$fa") bytes"
  echo "md5: $(md5sum < "$fa" | cut -d' ' -f1)"
  echo "sha256: $(sha256sum < "$fa" | cut -d' ' -f1)"
  echo "sequences: $(wc -l < "$fa.fai"), total $(awk '{s += $2} END {print s}' "$fa.fai") bp"
  echo "chromosomes 1-29: $(awk '$1 ~ /^([1-9]|1[0-9]|2[0-9])$/' "$fa.fai" | wc -l), MT: $(awk '$1 == "MT"' "$fa.fai" | wc -l)"
  echo "nf-core FASTA: $nfcore_fasta"
  echo "nf-core FASTA md5: $(md5sum < "$nfcore_fasta" | cut -d' ' -f1)"
  echo "same sequences as the nf-core FASTA: $same"
  first5() { awk 'NR <= 5 { printf "%s ", $1 }' "$1"; }   # not head: SIGPIPE under pipefail
  echo "order: salmobase $(first5 "$fa.fai")...; nf-core $(first5 "$nfcore_fasta.fai")..."
} | tee genome_check.txt

cp "$fa" "$fa.fai" "$fa.gzi" ensembl.dict genome_check.txt "$dest/"
[ -s dict.diff ] && cp dict.diff "$dest/"
echo "done: $dest"

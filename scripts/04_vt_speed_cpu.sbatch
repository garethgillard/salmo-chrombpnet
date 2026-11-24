#!/bin/bash
#SBATCH --job-name=vt_speed_cpu
#SBATCH --partition=orion
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
# Step 4: variant-scorer's speed on CPU, to judge scoring users' own SNPs on demand (G, 2026-11-24: "Do a small speed
# test on a CPU"). salmo-snp runs on the user's own computer, which usually has no GPU.
# The SNPs: every 100th line of the GPU speed test's list (<results>/variant_tests/fold_<k>/speed/variants.tsv, from
# scripts/04_vt_speed.sbatch), about 200 SNPs on all chromosomes; no peaks (-p left out). Same model, image and
# variant-scorer settings as the GPU test, with no GPU.
# Each setting runs on the first n physical cores of the job (one thread per core, set with taskset), with
# TensorFlow's oneDNN kernels off (TF 2.8's default) and on (TF_ENABLE_ONEDNN_OPTS=1, the default from TF 2.9). Timed
# as in the GPU test, from the time-stamped log. The scores are compared with the GPU test's for the same SNPs.
# Output: <results>/variant_tests/fold_<k>/speed_cpu/: variants.tsv; cores_<n>.onednn_<0|1>.log and .variant_scores.tsv;
# speed.tsv (cores, oneDNN, SNPs, start-up seconds, scoring seconds, ms per SNP, times the GPU's ms per SNP).
# Submit: scripts/submit.sh scripts/04_vt_speed_cpu.sbatch <condition> <fold> <run> [core counts, default "4 8 16"]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
cond=${1:?usage: 04_vt_speed_cpu.sbatch <condition> <fold> <run> [core counts]}
fold=${2:?usage}
run=${3:?usage}
core_counts=${4:-4 8 16}
model=$RESULTS/models/$run/$cond/fold_$fold
vs=$RESULTS/$(cfg tools.variant_scorer)
gpu=$RESULTS/variant_tests/fold_$fold/speed
out=$RESULTS/variant_tests/fold_$fold/speed_cpu
gpu_ms=$(awk -F'\t' '$1 == 512 { print $4 }' "$gpu/speed.tsv")
mkdir -p "$out"
awk 'NR % 100 == 1' "$gpu/variants.tsv" > "$out/variants.tsv"
n=$(wc -l < "$out/variants.tsv")
unset CUDA_VISIBLE_DEVICES
# one logical CPU per physical core of the job's allocation, in core order (the nodes run 2 threads per core)
allowed=$(taskset -pc $$ | sed 's/.*: //')
percore=$(lscpu -p=CPU,CORE | grep -v '^#' | awk -F, -v list="$allowed" '
  BEGIN { k = split(list, parts, ",")
          for (i = 1; i <= k; i++) if (split(parts[i], r, "-") == 2) { for (c = r[1]; c <= r[2]; c++) ok[c] = 1 } else ok[parts[i]] = 1 }
  ($1 in ok) && !($2 in seen) { seen[$2] = 1; print $1 }')
echo "CPU speed test on $(hostname): $(lscpu | sed -n 's/^Model name: *//p'); job CPUs $allowed" \
  "($(wc -l <<< "$percore") cores); instruction sets: $(grep -o -w -E 'avx2|fma|avx512f|avx512_bf16' /proc/cpuinfo | sort -u | paste -sd' ');" \
  "$n SNPs; GPU $gpu_ms ms per SNP; $(date '+%F %T')"
printf 'cores\tonednn\tsnps\tstartup_s\tseconds\tms_per_snp\ttimes_gpu\n' > "$out/speed.tsv"
for c in $core_counts; do
  if [ "$c" -gt "$(wc -l <<< "$percore")" ]; then echo "skipping $c cores: the job has fewer"; continue; fi
  cpus=$(head -n "$c" <<< "$percore" | paste -sd,)
  for onednn in 0 1; do
    name=cores_$c.onednn_$onednn
    rm -f "$out/$name".*  # variant-scorer resumes from earlier per-chromosome files
    IMAGE_ENV=("PYTHONPATH=$REPO/scripts/pyshim" "PYTHONUNBUFFERED=1" "TF_ENABLE_ONEDNN_OPTS=$onednn" "CUDA_VISIBLE_DEVICES=")
    ( taskset -pc "$cpus" "$BASHPID" > /dev/null
      in_image python "$vs/src/variant_scoring.per_chrom.py" -l "$out/variants.tsv" -sc chrombpnet \
        -g "$RESULTS/$(cfg genome.fasta_plain)" -s "$RESULTS/$(cfg genome.chrom_sizes)" \
        -m "$model/models/chrombpnet_nobias.h5" -o "$out/$name" --no_hdf5 -n 0 --merge -bs 512 ) 2>&1 |
      awk 'BEGIN { RS = "[\r\n]+" } !/[0-9]+%\|/ && NF { print systime(), $0; fflush() }' > "$out/$name.log"
    t0=$(awk 'NR == 1 { print $1 }' "$out/$name.log")
    t1=$(awk '/Final variants table shape/ { print $1; exit }' "$out/$name.log")
    t2=$(awk '/Merging all per-chromosome/ { print $1; exit }' "$out/$name.log")
    awk -v c="$c" -v o="$onednn" -v n="$n" -v su="$((t1 - t0))" -v s="$((t2 - t1))" -v g="$gpu_ms" \
      'BEGIN { ms = 1000 * s / n; printf "%d\t%d\t%d\t%d\t%d\t%.0f\t%.1f\n", c, o, n, su, s, ms, ms / g }' >> "$out/speed.tsv"
    echo "$name: $(tail -n 1 "$out/speed.tsv")"
    grep -m 2 -i 'onednn' "$out/$name.log" | cut -c1-220 || true
    # the scores should equal the GPU's for the same SNPs, up to floating-point differences
    awk -F'\t' -v name="$name" '
      FNR == 1 { for (i = 1; i <= NF; i++) { if ($i == "variant_id") v = i; if ($i == "logfc") l = i }; next }
      NR == FNR { g[$v] = $l; next }
      ($v in g) { d = $l - g[$v]; if (d < 0) d = -d; if (d > m) m = d; k++ }
      END { printf "%s: %d SNPs found in the GPU scores, largest logFC difference %.2g\n", name, k, m }' \
      "$gpu/batch_512.variant_scores.tsv" "$out/$name.variant_scores.tsv"
  done
done
column -t "$out/speed.tsv"

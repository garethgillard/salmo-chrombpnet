# scripts/lib.sh: shared settings for every salmo-chrombpnet script.
#
# Source it from a script:  source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
# scripts/submit.sh submits every job from the repository root, so SLURM_SUBMIT_DIR is the repo.
#
# It reads config.yaml and sets:
#   REPO, CONFIG, RESULTS, SCRATCH, SIF
#   TMPDIR, APPTAINER_CACHEDIR and APPTAINER_TMPDIR, all on scratch
# and defines cfg (read a setting) and use_module (load a module named in config.yaml).

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
CONFIG=$REPO/config.yaml
if [ ! -r "$CONFIG" ]; then echo "lib.sh: cannot read $CONFIG" >&2; return 1; fi

# cfg section.key: print one value from config.yaml.
cfg() {
  local sec=${1%%.*} key=${1#*.} val
  val=$(awk -v sec="$sec" -v key="$key" '
    /^[A-Za-z0-9_]+:/ { cur = $1; sub(/:$/, "", cur); next }
    cur == sec && $1 == key ":" {
      v = $0; sub(/^[^:]*:[ \t]*/, "", v); sub(/[ \t]+#.*$/, "", v)
      gsub(/^["\047]|["\047]$/, "", v); print v; exit }' "$CONFIG")
  if [ -z "$val" ]; then echo "cfg: $1 is not set in $CONFIG" >&2; return 1; fi
  printf '%s\n' "$val"
}

# use_module name: load the module that config.yaml names under modules.
use_module() {
  type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh
  module load "$(cfg "modules.$1")"
  # Orion's R modules run R in a container that binds folders under TMPDIR. Their wrapper only creates those
  # whose path contains "work", and ours is on scratch, so make them here.
  if [ -n "${RSTUDIO_APPTAINER_BINDPATH:-}" ]; then
    local d
    for d in $(tr ',' '\n' <<< "$RSTUDIO_APPTAINER_BINDPATH" | cut -d: -f1 | grep "^$TMPDIR/" | sort -u); do
      mkdir -p "$d"
    done
  fi
}

# in_image command...: run a command in the ChromBPNet image ($SIF), with the job's GPU if it has one.
# --cleanenv and PYTHONNOUSERSITE=1 keep the host's conda and ~/.local Python packages (numpy, pandas,
# pyfaidx and more for Python 3.9 in G's home) out of the container.
# Variables for the container: put NAME=value entries in the array IMAGE_ENV before the call.
# --no-mount /mnt/archiveprojects: Orion's apptainer.conf binds it, nothing here reads it, and on 10 December 2026
# it went stale ("stale file handle") and every container start failed on the login node and on compute nodes.
in_image() {
  local gpu=() extra=() v
  if [ -n "${CUDA_VISIBLE_DEVICES:-}" ]; then gpu=(--nv --env "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"); fi
  for v in "${IMAGE_ENV[@]:-}"; do if [ -n "$v" ]; then extra+=(--env "$v"); fi; done
  apptainer exec --cleanenv --no-mount /mnt/archiveprojects "${gpu[@]}" "${extra[@]}" --env PYTHONNOUSERSITE=1 \
    --env "TMPDIR=$TMPDIR" "$SIF" "$@"
}

# training_peaks <MACS2 narrowPeak with chromosomes named 1-29> <output>: ChromBPNet training peaks.
# Keeps the chromosomes in chrom.sizes and names them with genome.prefix; drops peaks within regions.flank bp of
# the blacklist (as ChromBPNet's preprocessing does); sorts. Prints: peaks in, on chromosomes, near blacklist, kept.
training_peaks() {
  local sizes bl tmp n_chr n_out
  sizes=$RESULTS/$(cfg genome.chrom_sizes)
  bl=$RESULTS/$(cfg regions.blacklist_chr)
  tmp=$(mktemp -d "$TMPDIR/training_peaks.XXXXXX")
  in_image bedtools slop -i "$bl" -g "$sizes" -b "$(cfg regions.flank)" > "$tmp/blacklist_slop.bed"
  awk -F'\t' -v OFS='\t' -v p="$(cfg genome.prefix)" 'NR == FNR { keep[$1] = 1; next } (p $1) in keep { $1 = p $1; print }' \
    "$sizes" "$1" > "$tmp/chr.narrowPeak"
  in_image bedtools intersect -v -a "$tmp/chr.narrowPeak" -b "$tmp/blacklist_slop.bed" | sort -k1,1 -k2,2n > "$tmp/out.narrowPeak"
  n_chr=$(wc -l < "$tmp/chr.narrowPeak")
  n_out=$(wc -l < "$tmp/out.narrowPeak")
  cp "$tmp/out.narrowPeak" "$2.part"
  mv "$2.part" "$2"
  printf '%s\t%s\t%s\t%s\n' "$(wc -l < "$1")" "$n_chr" "$((n_chr - n_out))" "$n_out"
  rm -rf "$tmp"
}

RESULTS=$(cfg paths.results)
SCRATCH=$(cfg paths.scratch)
SIF=$RESULTS/$(cfg image.sif)
if [ ! "$(cfg paths.repo)" -ef "$REPO" ]; then
  echo "lib.sh: warning: config.yaml paths.repo is not this repository ($REPO)" >&2
fi

export TMPDIR=$SCRATCH/tmp/${SLURM_JOB_ID:-$USER}
export APPTAINER_CACHEDIR=$SCRATCH/apptainer/cache
export APPTAINER_TMPDIR=$SCRATCH/apptainer/tmp
mkdir -p "$TMPDIR" "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"

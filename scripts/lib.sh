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
# --cleanenv and PYTHONNOUSERSITE=1 keep the host's conda and ~/.local Python packages (numpy, torch,
# nvidia libraries for Python 3.8 in G's home) out of the container.
in_image() {
  local gpu=()
  if [ -n "${CUDA_VISIBLE_DEVICES:-}" ]; then gpu=(--nv --env "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"); fi
  apptainer exec --cleanenv "${gpu[@]}" --env PYTHONNOUSERSITE=1 --env "TMPDIR=$TMPDIR" "$SIF" "$@"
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

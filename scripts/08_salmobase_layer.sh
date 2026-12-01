#!/bin/bash
# A salmo-snp score layer of a model, published where salmo-snp's layers.yaml reads it:
# <host>:datafiles/datasets/chrombpnet/AtlanticSalmon/<version>/<model>/scores/<file> and its .sha256 (Gill's
# chrombpnet_gill.tsv.gz since 2026-11-25; G, 2026-12-01: "delivered live on salmobase datafiles for salmo-snp to use
# them"). The file comes from scripts/null_summary.py (<results>/null/<version>/<model>/<layer>/), the mean of five
# with p-values (salmo-snp DECISIONS #82).
#   - MODE=dry (the default): shows what rsync would send.
#   - MODE=run: stages the two files in the share's scores/ folder, sends them, then checks the server's copies
#     against the share's.
# The rules of scripts/08_salmobase_sync.sh: a LOGIN node; rsync -rlt --chmod=D755,F644; never --delete; only these two
# files. Uploads need G's go-ahead.
# Usage: MODE=dry|run [HOST=salmobase|test.salmobase] scripts/08_salmobase_layer.sh <model> <score file (.tsv.gz)>
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
mode=${MODE:-dry}
model=${1:?usage: 08_salmobase_layer.sh <model> <score file>}
file=${2:?usage: 08_salmobase_layer.sh <model> <score file>}
host=${HOST:-$(cfg release.salmobase_host)}
share=$(cfg release.salmobase_share)
dir=$(cfg release.salmobase_dir)/$(cfg release.version)/$model/scores
name=$(basename "$file")
case $(hostname) in login*) ;; *) echo "run this on a login node: compute nodes can't reach $host" >&2; exit 1 ;; esac
case $mode in dry|run) ;; *) echo "MODE must be dry or run" >&2; exit 1 ;; esac
[ -s "$file" ] && [ -s "$file.sha256" ] || { echo "no $file or $file.sha256" >&2; exit 1; }
(cd "$(dirname "$file")" && sha256sum -c --quiet "$name.sha256") || { echo "$file does not match its .sha256" >&2; exit 1; }
ssh_() { ssh -o BatchMode=yes -o ConnectTimeout=20 "$host" "$@"; }
rs=(rsync -rlt --chmod=D755,F644 --itemize-changes)
if [ "$mode" = dry ]; then
  "${rs[@]}" --dry-run "$file" "$file.sha256" "$host:datafiles/$dir/"
  echo "dry run only: nothing was sent (MODE=run sends it, with G's go-ahead)"
  exit 0
fi
mkdir -p "$share/$dir"
cp -p "$file" "$file.sha256" "$share/$dir/"
"${rs[@]}" "$share/$dir/$name" "$share/$dir/$name.sha256" "$host:datafiles/$dir/"
ssh_ "cd datafiles/$dir && sha256sum -c --quiet $name.sha256" && echo "server copy matches its .sha256" ||
  { echo "server copy differs" >&2; exit 1; }
echo "done: $(date '+%F %T')"

#!/bin/bash
# The README of salmobase's chrombpnet folder (G, 2026-12-01: "add to the chrombpnet folder on salmobase a README that
# describes clearly and briefly the 'project' here and the data, and importantly link to the now open github repo").
# Source: salmobase/README.md. Renders it with pandoc in the AQUA-FAANG README's style (the share's
# datasets/Aqua-Faang/readme.css, embedded) and sends README.md and README.html to <host>:datafiles/datasets/chrombpnet/,
# where the web server shows README.html under the folder's file list.
#   - MODE=dry (the default): renders into a temporary folder and shows what rsync would send.
#   - MODE=run: stages both files in the share, sends them, then checks the server's copies against the share's.
# The same rules as scripts/08_salmobase_sync.sh: run on a LOGIN node; rsync -rlt --chmod=D755,F644; never --delete;
# only these two files are sent. Uploads need G's go-ahead.
# Usage: MODE=dry|run [HOST=salmobase|test.salmobase] scripts/08_salmobase_readme.sh
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
mode=${MODE:-dry}
host=${HOST:-$(cfg release.salmobase_host)}
share=$(cfg release.salmobase_share)
dir=$(dirname "$(cfg release.salmobase_dir)")  # datasets/chrombpnet
css=$share/datasets/Aqua-Faang/readme.css
case $(hostname) in login*) ;; *) echo "run this on a login node: compute nodes can't reach $host" >&2; exit 1 ;; esac
case $mode in dry|run) ;; *) echo "MODE must be dry or run" >&2; exit 1 ;; esac
ssh_() { ssh -o BatchMode=yes -o ConnectTimeout=20 "$host" "$@"; }

if [ "$mode" = run ]; then out=$share/$dir; else out=$(mktemp -d); trap 'rm -rf "$out"' EXIT; fi
mkdir -p "$out"
cp salmobase/README.md "$out/README.md"
pandoc salmobase/README.md -s --embed-resources -c "$css" -o "$out/README.html"
echo "rendered: $(wc -c < "$out/README.md") bytes of markdown, $(wc -c < "$out/README.html") of HTML ($out)"

rs=(rsync -rlt --chmod=D755,F644 --itemize-changes)
if [ "$mode" = dry ]; then
  "${rs[@]}" --dry-run "$out/README.md" "$out/README.html" "$host:datafiles/$dir/"
  echo "dry run only: nothing was sent (MODE=run sends it, with G's go-ahead)"
  exit 0
fi
"${rs[@]}" "$out/README.md" "$out/README.html" "$host:datafiles/$dir/"
local_sums=$(cd "$out" && sha256sum README.md README.html)
server_sums=$(ssh_ "cd datafiles/$dir && sha256sum README.md README.html")
[ "$local_sums" = "$server_sums" ] && echo "server copies match the share's" || { echo "server copies differ" >&2; exit 1; }
echo "done: $(date '+%F %T')"

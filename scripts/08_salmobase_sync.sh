#!/bin/bash
# Step 7, publishing (G, 2026-11-24: "the data produce we'll serve by uploading to the salmobase server datafiles
# location"): upload model release folders to the salmobase server's datafiles, one model at a time.
#   - Checks each release folder against its own SHA256SUMS first.
#   - MODE=dry (the default): shows what would be sent, straight from <results>/release/<version>/<model>/.
#   - MODE=run: stages the release in the salmobase share on Orion (<share>/<dir>/<version>/<model>/, the share is the
#     Orion copy of the server's datafiles) and sends it to <host>:datafiles/<dir>/<version>/<model>/; then checks the
#     server's copy against SHA256SUMS. Only with G's go-ahead for that release.
# Rules from earlier salmobase uploads:
#   - run on a LOGIN node, as a background task: compute nodes can't reach the servers, and the login node kills
#     long-running rsyncs every 10 minutes, so the script is idempotent: rerun it;
#   - rsync -rlt --chmod=D755,F644 (no -p; the server serves 644/755), and never --delete: the server has files the
#     share lacks;
#   - the server directory is made over ssh first (rsync --mkpath fails under the ~/datafiles link).
# Settings: config.yaml release (version, salmobase_host, salmobase_share, salmobase_dir).
# Usage: MODE=dry|run [HOST=salmobase|test.salmobase] scripts/08_salmobase_sync.sh <model> [model ...]
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
mode=${MODE:-dry}
host=${HOST:-$(cfg release.salmobase_host)}
version=$(cfg release.version)
share=$(cfg release.salmobase_share)
sub=$(cfg release.salmobase_dir)/$version
[ $# -gt 0 ] || { echo "usage: MODE=dry|run scripts/08_salmobase_sync.sh <model> [model ...]" >&2; exit 1; }
case $(hostname) in login*) ;; *) echo "run this on a login node: compute nodes can't reach $host" >&2; exit 1 ;; esac
case $mode in dry|run) ;; *) echo "MODE must be dry or run" >&2; exit 1 ;; esac
ssh_() { ssh -o BatchMode=yes -o ConnectTimeout=20 "$host" "$@"; }

for m in "$@"; do
  src=$RESULTS/release/$version/$m
  [ -s "$src/SHA256SUMS" ] || { echo "no release of $m in $src" >&2; exit 1; }
  (cd "$src" && sha256sum -c --quiet SHA256SUMS) || { echo "the release of $m fails its own checksums" >&2; exit 1; }
  echo "$m: $(du -sh "$src" | cut -f1), checksums OK"
done
echo "server $host: $(ssh_ "df -h /data | tail -1")"

rs=(rsync -rlt --chmod=D755,F644 --itemize-changes --stats)
if [ "$mode" = dry ]; then
  for m in "$@"; do
    echo "== $m (dry run): $RESULTS/release/$version/$m/ -> $host:datafiles/$sub/$m/"
    "${rs[@]}" --dry-run "$RESULTS/release/$version/$m/" "$host:datafiles/$sub/$m/" 2>&1 | tail -n 20 || true
  done
  echo "dry run only: nothing was sent (MODE=run sends it, with G's go-ahead)"
  exit 0
fi

ssh_ "mkdir -p datafiles/$sub"
for m in "$@"; do
  mkdir -p "$share/$sub/$m"
  rsync -rlt "$RESULTS/release/$version/$m/" "$share/$sub/$m/"
  echo "== $m: staged in $share/$sub/$m; sending"
  "${rs[@]}" "$share/$sub/$m/" "$host:datafiles/$sub/$m/" | tail -n 8
  ssh_ "cd datafiles/$sub/$m && sha256sum -c --quiet SHA256SUMS" && echo "$m: server copy matches SHA256SUMS"
done
echo "done: $(date '+%F %T')"

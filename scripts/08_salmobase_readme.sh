#!/bin/bash
# The READMEs of salmobase's chrombpnet folders. G, 2026-12-01: "add to the chrombpnet folder on salmobase a README that
# describes clearly and briefly the 'project' here and the data, and importantly link to the now open github repo";
# G, 2026-12-07: "Write appropriate readmes and add them to data directories on salmobase for this data".
# The repository's salmobase/ folder mirrors the server's datafiles/datasets/chrombpnet/:
#   - salmobase/README.md: the project and the data (written by hand);
#   - salmobase/AtlanticSalmon/<version>/README.md, the release, .../<model>/scores/README.md, a model's SNP scores,
#     and .../<model>/tracks/README.md, its contribution-score track (scripts/salmobase_readmes.py writes them from the
#     results: rerun it first when the scores or tracks change). A tracks/ README goes up after its release upload has
#     put tracks/ on the server; until then a dry run leaves it out.
# Each goes to the same folder on the server as README.md with its README.html, rendered by pandoc in the AQUA-FAANG
# README's style (the share's datasets/Aqua-Faang/readme.css, embedded): the web server shows a folder's README.html
# under its file list. Each model folder also gets a README.html of its MODEL_CARD.md
# (<results>/release/<version>/<model>/), so its page shows the card; the card itself stays the source.
#   - MODE=dry (the default): renders into a temporary folder and shows what rsync would send.
#   - MODE=run: stages the files in the share, sends them, then checks the server's copies against the share's.
# The same rules as scripts/08_salmobase_sync.sh: run on a LOGIN node; rsync -rlt --chmod=D755,F644; never --delete;
# only these README.md and README.html files are sent, into folders that are already there. Uploads need G's go-ahead.
# Usage: MODE=dry|run [HOST=salmobase|test.salmobase] scripts/08_salmobase_readme.sh
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
mode=${MODE:-dry}
host=${HOST:-$(cfg release.salmobase_host)}
share=$(cfg release.salmobase_share)
version=$(cfg release.version)
dir=$(dirname "$(cfg release.salmobase_dir)")  # datasets/chrombpnet
base=$(cfg release.salmobase_dir); base=${base#"$dir"/}  # AtlanticSalmon
css=$share/datasets/Aqua-Faang/readme.css
case $(hostname) in login*) ;; *) echo "run this on a login node: compute nodes can't reach $host" >&2; exit 1 ;; esac
case $mode in dry|run) ;; *) echo "MODE must be dry or run" >&2; exit 1 ;; esac
ssh_() { ssh -o BatchMode=yes -o ConnectTimeout=20 "$host" "$@"; }

if [ "$mode" = run ]; then out=$share/$dir; else out=$(mktemp -d); trap 'rm -rf "$out"' EXIT; fi
files=()
# salmobase/**/README.md, each with its HTML, into the same folder
while IFS= read -r src; do
  sub=$(dirname "${src#salmobase/}")
  if [ ! -d "$share/$dir/$sub" ]; then
    # a folder that goes up with the next release upload (as tracks/ did): left out of a dry run, an error in a real one
    if [ "$mode" = dry ]; then echo "left out of this dry run, its folder is not published yet: $sub" >&2; continue; fi
    echo "no $share/$dir/$sub for $src: its folder is not published" >&2; exit 1
  fi
  mkdir -p "$out/$sub"
  cp "$src" "$out/$sub/README.md"
  pandoc "$src" -s --embed-resources -c "$css" -o "$out/$sub/README.html"
  files+=("$sub/README.md" "$sub/README.html")
done < <(find salmobase -name README.md | sort)
# each model folder's card as its README.html
for m in $(awk -F'\t' 'NR > 1 && $1 != "" { print $1 }' models.tsv); do
  card=$RESULTS/release/$version/$m/MODEL_CARD.md
  sub=$base/$version/$m
  [ -s "$card" ] && [ -d "$share/$dir/$sub" ] || { echo "no release or published folder of $m" >&2; exit 1; }
  mkdir -p "$out/$sub"
  pandoc "$card" -s --embed-resources -c "$css" --metadata pagetitle="Salmobase - ChromBPNet $m $version: model card" \
    -o "$out/$sub/README.html"
  files+=("$sub/README.html")
done
echo "rendered: ${#files[@]} files in $out"

rs=(rsync -rlt --chmod=D755,F644 --no-implied-dirs --itemize-changes --files-from=-)
if [ "$mode" = dry ]; then
  printf '%s\n' "${files[@]}" | "${rs[@]}" --dry-run "$out/" "$host:datafiles/$dir/"
  echo "dry run only: nothing was sent (MODE=run sends it, with G's go-ahead)"
  exit 0
fi
printf '%s\n' "${files[@]}" | "${rs[@]}" "$out/" "$host:datafiles/$dir/"
local_sums=$(cd "$out" && sha256sum "${files[@]}")
server_sums=$(ssh_ "cd datafiles/$dir && sha256sum ${files[*]}")
[ "$local_sums" = "$server_sums" ] && echo "server copies of the ${#files[@]} files match the share's" ||
  { echo "server copies differ" >&2; diff <(echo "$local_sums") <(echo "$server_sums") >&2; exit 1; }
echo "done: $(date '+%F %T')"

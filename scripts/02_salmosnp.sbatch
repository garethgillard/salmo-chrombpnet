#!/bin/bash
#SBATCH --job-name=salmosnp
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Step 2: the salmo-snp data release and the tables used here, in <results>/salmo-snp/data-2026-11-20/:
#   - the release tar, unpacked once and checked against its SHA256SUMS (SHA256.txt marks it complete);
#   - DuckDB's command-line tool in <results>/tools/ (G approved, 2026-11-21), downloaded once, its zip's sha256
#     recorded: the tables are zstd-compressed Parquet, which Orion's R arrow can't read;
#   - TSV copies of synteny, lore, ss4r and blacklist; blacklist compared with salmobase's.
# Writes <results>/salmo-snp/check.txt. Submit: scripts/submit.sh scripts/02_salmosnp.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

snp=$RESULTS/$(cfg salmosnp.dir)
duckdb=$RESULTS/$(cfg tools.duckdb)
bl=$RESULTS/$(cfg regions.blacklist)
work=$SCRATCH/work/salmosnp
mkdir -p "$work" "$snp"
check=$RESULTS/salmo-snp/check.txt
: > "$check"
say() { echo "$*" | tee -a "$check"; }

# the release
tar_file=$work/$(basename "$(cfg salmosnp.release_url)")
if [ ! -s "$snp/SHA256.txt" ]; then
  [ -s "$tar_file" ] || curl -sS --fail -L --retry 3 -o "$tar_file" "$(cfg salmosnp.release_url)"
  tar -tf "$tar_file" > "$snp/CONTENTS.txt"
  tar -xf "$tar_file" -C "$snp"
  echo "$(sha256sum < "$tar_file" | cut -d' ' -f1)  $(basename "$tar_file")" > "$snp/SHA256.txt"
  rm -f "$tar_file"
fi
say "salmo-snp release: $(wc -l < "$snp/CONTENTS.txt") entries, tar sha256 $(cut -d' ' -f1 "$snp/SHA256.txt")"
sums=$(find "$snp" -name SHA256SUMS -print -quit)
rel=$(dirname "$sums")
if (cd "$rel" && sha256sum --quiet -c SHA256SUMS); then say "salmo-snp release: all files match its SHA256SUMS"
else say "salmo-snp release: FAIL, files differ from its SHA256SUMS"; exit 1; fi

# DuckDB, downloaded once into its own folder
if [ ! -x "$duckdb" ]; then
  dl=$work/duckdb_download
  rm -rf "$dl"
  mkdir -p "$dl" "$(dirname "$duckdb")"
  curl -sS --fail -L --retry 3 -o "$dl/duckdb_cli.zip" "$(cfg tools.duckdb_url)"
  echo "$(sha256sum < "$dl/duckdb_cli.zip" | cut -d' ' -f1)  $(cfg tools.duckdb_url)" > "$(dirname "$duckdb")/SHA256.txt"
  python3 -I -m zipfile -e "$dl/duckdb_cli.zip" "$dl/unzipped"
  mv "$dl/unzipped/duckdb" "$duckdb"
  chmod 755 "$duckdb"
  rm -rf "$dl"
fi
say "duckdb: $("$duckdb" --version); zip sha256 $(cut -d' ' -f1 "$(dirname "$duckdb")/SHA256.txt")"

# Parquet tables to TSV
for t in synteny lore ss4r blacklist; do
  pq=$rel/$t.parquet
  [ -s "$pq" ] || { say "salmo-snp: no $t.parquet"; continue; }
  "$duckdb" -c "COPY (SELECT * FROM read_parquet('$pq')) TO '$snp/$t.tsv' (FORMAT CSV, DELIMITER '\t', HEADER)"
  say "salmo-snp $t: $(($(wc -l < "$snp/$t.tsv") - 1)) rows; columns: $(head -n 1 "$snp/$t.tsv" | tr '\t' ' ')"
done
if cmp -s <(tail -n +2 "$snp/blacklist.tsv" | cut -f1-3 | sort -k1,1 -k2,2n) <(cut -f1-3 "$bl" | sort -k1,1 -k2,2n)
then say "salmo-snp blacklist: identical to salmobase's"
else say "salmo-snp blacklist: DIFFERS from salmobase's"; fi
echo "done"

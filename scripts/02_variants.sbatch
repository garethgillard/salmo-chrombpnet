#!/bin/bash
#SBATCH --job-name=variants
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Step 2b: variant sites and their raw allele counts from the public datasets, the way salmo-snp's `snpdata fetch`
# and `snpdata build` make its public_af layer (salmo-snp snpdata/README.md, layers.yaml, build.py):
#   1. sites_only: stream each VCF and keep only the first 8 columns, with only the named INFO keys. Genotypes and
#      sample names are dropped as the file streams in, so they never reach the disk.
#      <results>/variants/panel504.sites.vcf.gz (AF, MAF, AC, AN, NS) and aquafaang12.sites.vcf.gz (AF, DR2).
#   2. build: chrom, start (pos - 1), end (pos), ref and alt (upper case), af, maf, ac, an, ns from the 504-fish
#      panel, left-joined with the 12 AQUA-FAANG fish's AF and DR2 (aquafaang12_af, aquafaang12_dr2) on chrom, start,
#      end, ref and alt; salmo-snp's columns and SQL casts. Also checked: biallelic SNPs on chromosomes 1-29 only.
#      <results>/variants/public_af.parquet
#   3. compare with the salmo-snp release's public_af.parquet: rows, sites, alleles and every value.
# Which set is scored is AGENTS.md question 4. Submit: scripts/submit.sh scripts/02_variants.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

duckdb=$RESULTS/$(cfg tools.duckdb)
out=$RESULTS/$(cfg variants.dir)
rel=$(dirname "$(find "$RESULTS/$(cfg salmosnp.dir)" -name SHA256SUMS -print -quit)")
mkdir -p "$out"
check=$out/check.txt
: > "$check"
say() { echo "$*" | tee -a "$check"; }

sites_only() {  # sites_only <url> <comma-separated INFO keys> <output .vcf.gz>
  [ -s "$3" ] && { say "$(basename "$3"): there already"; return; }
  curl -sS --fail -L --retry 3 "$1" | gzip -dc | cut -f1-8 |
  awk -F'\t' -v OFS='\t' -v keys="$2" -v url="$1" '
    BEGIN { n = split(keys, k, ","); for (i = 1; i <= n; i++) want[k[i]] = 1
            print "##fileformat=VCFv4.2"; print "##sites only (genotypes and sample names dropped as it streamed) from " url }
    /^##INFO=<ID=/ { id = substr($0, 12); sub(/,.*/, "", id); if (id in want) print; next }
    /^##contig=/ { print; next }
    /^##/ { next }
    /^#/ { print; next }
    { m = split($8, kv, ";"); info = ""
      for (i = 1; i <= m; i++) { split(kv[i], x, "="); if (x[1] in want) info = info (info == "" ? "" : ";") kv[i] }
      $8 = (info == "" ? "." : info); print; sites++ }
    END { print sites > "/dev/stderr" }' 2> "$3.count" | gzip -6 > "$3.part"
  mv "$3.part" "$3"
  say "$(basename "$3"): $(cat "$3.count") sites, $(stat -c %s "$3") bytes, md5 $(md5sum < "$3" | cut -d' ' -f1)"
  rm -f "$3.count"
}
sites_only "$(cfg variants.panel_url)" "$(cfg variants.panel_info)" "$out/panel504.sites.vcf.gz"
sites_only "$(cfg variants.fish12_url)" "$(cfg variants.fish12_info)" "$out/aquafaang12.sites.vcf.gz"

# build (salmo-snp build.py: one() per file, the later files left-joined on the site)
info() {  # info <INFO key> <type> <column name>
  echo "try_cast(regexp_extract(info, '(?:^|;)$1=([^;,]+)', 1) AS $2) AS $3"
}
vcf() {  # vcf <file>: a VCF's sites as chrom, start, end, ref, alt, info
  echo "SELECT chrom, pos::BIGINT - 1 AS start, pos::BIGINT AS \"end\", upper(ref) AS ref, upper(alt) AS alt, info
        FROM read_csv('$1', header=false, all_varchar=true, delim='\t', comment='#', quote='',
                      names=['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'info'])"
}
"$duckdb" <<EOF | tee -a "$check"
.mode tabs
SET threads = ${SLURM_CPUS_PER_TASK:-4};
SET memory_limit = '12GB';
SET temp_directory = '$TMPDIR';
CREATE TABLE ours AS
  SELECT p.chrom, p.start, p."end", p.ref, p.alt, p.af, p.maf, p.ac, p.an, p.ns, f.aquafaang12_af, f.aquafaang12_dr2
  FROM (SELECT chrom, start, "end", ref, alt, $(info AF DOUBLE af), $(info MAF DOUBLE maf), $(info AC BIGINT ac),
               $(info AN BIGINT an), $(info NS BIGINT ns) FROM ($(vcf "$out/panel504.sites.vcf.gz"))) p
  LEFT JOIN (SELECT chrom, start, "end", ref, alt, $(info AF DOUBLE aquafaang12_af), $(info DR2 DOUBLE aquafaang12_dr2)
             FROM ($(vcf "$out/aquafaang12.sites.vcf.gz"))) f
  USING (chrom, start, "end", ref, alt);
COPY ours TO '$out/public_af.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);
SELECT 'ours: rows', count(*) FROM ours;
SELECT 'ours: not biallelic SNPs on 1-29 (should be 0)', count(*) FROM ours
  WHERE NOT (regexp_full_match(ref || alt, '[ACGT]{2}') AND regexp_full_match(chrom, '[0-9]+')
             AND chrom::INT BETWEEN 1 AND 29);
SELECT 'ours: positions with more than one record (should be 0)', count(*) FROM
  (SELECT chrom, "end" FROM ours GROUP BY ALL HAVING count(*) > 1);
SELECT 'ours: sites with 12-fish values', count(aquafaang12_af) FROM ours;
CREATE TABLE theirs AS SELECT * FROM read_parquet('$rel/public_af.parquet');
SELECT 'release: rows', count(*) FROM theirs;
SELECT 'release: columns', string_agg(column_name, ' ') FROM (DESCRIBE theirs);
SELECT 'sites only in ours', count(*) FROM ours ANTI JOIN theirs USING (chrom, start, "end", ref, alt);
SELECT 'sites only in the release', count(*) FROM theirs ANTI JOIN ours USING (chrom, start, "end", ref, alt);
SELECT 'shared sites with any value different', count(*) FROM ours o JOIN theirs t USING (chrom, start, "end", ref, alt)
  WHERE o.af IS DISTINCT FROM t.af OR o.maf IS DISTINCT FROM t.maf OR o.ac IS DISTINCT FROM t.ac
     OR o.an IS DISTINCT FROM t.an OR o.ns IS DISTINCT FROM t.ns
     OR o.aquafaang12_af IS DISTINCT FROM t.aquafaang12_af OR o.aquafaang12_dr2 IS DISTINCT FROM t.aquafaang12_dr2;
SELECT 'vgll3 Met54Thr (25:28996360)', ref, alt, af, maf, ac, an, ns, aquafaang12_af FROM ours WHERE chrom = '25' AND "end" = 28996360;
EOF
echo "done"

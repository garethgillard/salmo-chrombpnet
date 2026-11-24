"""Benchmark: the Synchrosmolt gill eQTL test sets (AGENTS.md, Evaluation, "Benchmark and QC plan", item 5).

Source: github.com/celiand/eQTL_WGD_salmo at the commit in config.yaml (benchmark.eqtl_commit), the data of "Large-scale
eQTL analyses in Atlantic salmon reveals persistent dosage compensation 100 million years after genome duplication":
2,732 Synchrosmolt fish, 366,437 imputed SNPs on Ssal_v3.1 (chromosomes ssa01-ssa29). The repository has no licence,
so these sets are an internal test until the authors agree to their use.
  - scripts/Data/synchroLL_cis_finemap.txt: cis fine-mapping (gene, SNP as ssaNN_pos, posterior probability);
  - scripts/Data/cistrans_gene_August.csv: lead SNP per gene (cis and trans) with adjusted p and slope.
The files give positions only. The alleles come from the Synchrosmolt parents' sites in salmo-snp's release
(synchrosmolt_af.parquet, from ENA PRJEB114348), and each SNP's reference base is checked against the genome.

Sets, written to <out dir>:
  - finemap_sets.tsv: for every gene with at least one SNP at posterior probability >= <likely>, each of its fine-mapped
    SNPs with role "likely" (>= <likely>), "unlikely" (< <unlikely>) or "middle" (left out of the test). Comparing
    likely with unlikely SNPs of the same genes keeps the region the same, so it tests the allele.
  - cis_leads.tsv: the cis lead SNP of each gene with its slope and adjusted p (for the direction test, once the
    allele the slope refers to is confirmed with the authors).
  - variants.tsv: every SNP above once, in variant-scorer's list format (chr prefix, no header).
  - summary.tsv: the counts.

Usage (snpscore's Python): python eqtl_synchrosmolt_sets.py <source dir> <synchrosmolt_af.parquet> <genome.fa>
                                  <out dir> <likely> <unlikely> [chromosome prefix=chr]
"""
import sys
from pathlib import Path

import duckdb

src, af, fasta, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
likely, unlikely = float(sys.argv[5]), float(sys.argv[6])
prefix = sys.argv[7] if len(sys.argv) > 7 else "chr"
out.mkdir(parents=True, exist_ok=True)

# the reference genome, read through its .fai index
fai = {}
for line in open(fasta + ".fai"):
    name, length, offset, linebases, linewidth = line.split("\t")[:5]
    fai[name] = (int(length), int(offset), int(linebases), int(linewidth))
fh = open(fasta, "rb")


def base(chrom, pos):
    """The genome's base at 1-based pos on chromosome '1'-'29' (None outside)."""
    length, offset, linebases, linewidth = fai.get(prefix + chrom, (0, 0, 1, 1))
    if not 1 <= pos <= length:
        return None
    i = pos - 1
    fh.seek(offset + (i // linebases) * linewidth + i % linebases)
    return fh.read(1).decode().upper()


con = duckdb.connect()
con.execute(f"""CREATE TABLE fm AS SELECT gene, SNP AS snp, posterior_prob AS pip,
    CAST(CAST(substr(split_part(SNP, '_', 1), 4) AS INTEGER) AS VARCHAR) AS chrom,
    CAST(split_part(SNP, '_', 2) AS BIGINT) AS pos
    FROM read_csv('{src / "synchroLL_cis_finemap.txt"}', delim='\t', header=true)""")
con.execute(f"""CREATE TABLE leads AS SELECT gene, lead_SNP AS snp, adjusted_p, slope,
    CAST(CAST(substr(split_part(lead_SNP, '_', 1), 4) AS INTEGER) AS VARCHAR) AS chrom,
    CAST(split_part(lead_SNP, '_', 2) AS BIGINT) AS pos
    FROM read_csv('{src / "cistrans_gene_August.csv"}', header=true) WHERE kind = 'cis'""")

# salmo-snp's point layers give a 0-based start; check which convention puts the ref base on the genome
sample = con.execute(f"SELECT chrom, start, ref FROM read_parquet('{af}') WHERE length(ref) = 1 USING SAMPLE 2000 ROWS").fetchall()
match_plus1 = sum(base(c, s + 1) == r for c, s, r in sample) / len(sample)
match_same = sum(base(c, s) == r for c, s, r in sample) / len(sample)
shift = 1 if match_plus1 >= match_same else 0
print(f"synchrosmolt_af: ref matches the genome at start+1 for {match_plus1:.1%}, at start for {match_same:.1%}")
if max(match_plus1, match_same) < 0.99:
    sys.exit("FAIL: synchrosmolt_af's alleles do not match the genome")
con.execute(f"""CREATE TABLE sites AS SELECT chrom, start + {shift} AS pos, ref, alt FROM read_parquet('{af}')
                WHERE length(ref) = 1 AND length(alt) = 1""")

rows = {}
for table in ("fm", "leads"):
    con.execute(f"CREATE TABLE {table}_a AS SELECT t.*, s.ref, s.alt FROM {table} t LEFT JOIN sites s USING (chrom, pos)")
summary = []
for chrom, pos, ref, alt in con.execute("""SELECT DISTINCT chrom, pos, ref, alt FROM (SELECT chrom, pos, ref, alt FROM fm_a
        UNION ALL SELECT chrom, pos, ref, alt FROM leads_a) WHERE ref IS NOT NULL""").fetchall():
    rows[(chrom, pos)] = base(chrom, pos) == ref
con.execute("CREATE TABLE ok (chrom VARCHAR, pos BIGINT, ref_ok BOOLEAN)")
con.executemany("INSERT INTO ok VALUES (?, ?, ?)", [(c, p, v) for (c, p), v in rows.items()])

con.execute(f"""CREATE TABLE sets AS SELECT f.gene, f.chrom || '_' || f.pos || '_' || f.ref || '_' || f.alt AS variant_id,
    f.chrom, f.pos, f.ref, f.alt, f.pip,
    CASE WHEN f.pip >= {likely} THEN 'likely' WHEN f.pip < {unlikely} THEN 'unlikely' ELSE 'middle' END AS role
    FROM fm_a f JOIN ok USING (chrom, pos)
    WHERE ok.ref_ok AND f.gene IN (SELECT gene FROM fm GROUP BY gene HAVING max(pip) >= {likely})""")
con.execute(f"COPY (SELECT * FROM sets ORDER BY gene, CAST(chrom AS INT), pos) TO '{out / 'finemap_sets.tsv'}' (DELIMITER '\t', HEADER true)")
con.execute(f"""COPY (SELECT l.gene, l.chrom || '_' || l.pos || '_' || l.ref || '_' || l.alt AS variant_id, l.chrom, l.pos,
    l.ref, l.alt, l.slope, l.adjusted_p FROM leads_a l JOIN ok USING (chrom, pos) WHERE ok.ref_ok
    ORDER BY CAST(l.chrom AS INT), l.pos) TO '{out / 'cis_leads.tsv'}' (DELIMITER '\t', HEADER true)""")
con.execute(f"""COPY (SELECT '{prefix}' || chrom, pos, ref, alt, variant_id FROM (
    SELECT DISTINCT chrom, pos, ref, alt, variant_id FROM sets WHERE role <> 'middle'
    UNION SELECT DISTINCT chrom, pos, ref, alt, chrom || '_' || pos || '_' || ref || '_' || alt FROM leads_a
          JOIN ok USING (chrom, pos) WHERE ok.ref_ok)
    ORDER BY CAST(chrom AS INT), pos) TO '{out / 'variants.tsv'}' (DELIMITER '\t', HEADER false)""")

q = lambda sql: con.execute(sql).fetchone()[0]
summary = [
    ("fine-mapping rows (gene, SNP)", q("SELECT count(*) FROM fm")),
    ("  genes", q("SELECT count(DISTINCT gene) FROM fm")),
    ("  rows whose SNP has alleles in synchrosmolt_af", q("SELECT count(*) FROM fm_a WHERE ref IS NOT NULL")),
    ("  SNPs whose ref base differs from the genome", q("SELECT count(*) FROM ok WHERE NOT ref_ok")),
    (f"genes with a SNP at posterior probability >= {likely}", q("SELECT count(DISTINCT gene) FROM sets")),
    ("  likely rows", q("SELECT count(*) FROM sets WHERE role = 'likely'")),
    ("  unlikely rows", q("SELECT count(*) FROM sets WHERE role = 'unlikely'")),
    ("  middle rows (left out)", q("SELECT count(*) FROM sets WHERE role = 'middle'")),
    ("cis lead SNPs", q("SELECT count(*) FROM leads")),
    ("  with alleles and the genome's ref base", q("SELECT count(*) FROM leads_a JOIN ok USING (chrom, pos) WHERE ok.ref_ok")),
    ("SNPs to score (variants.tsv)", sum(1 for _ in open(out / "variants.tsv"))),
]
with open(out / "summary.tsv", "w") as s:
    for k, v in summary:
        s.write(f"{k}\t{v}\n")
        print(f"{k}\t{v}")

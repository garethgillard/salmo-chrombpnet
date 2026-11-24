"""Step 4, allelic imbalance: salmo-snp's motif rule as a baseline for the direction test (scripts/ai_test.py).

salmo-snp's `motif` layer (JASPAR, its snpscore/motif.py) marks a SNP whose two alleles differ in matching a motif, and
names the allele that matches, strongest change first ("CTCF (G), FOXO3 (A)", column motif_tfs). Read as a direction
rule: the allele that gains the strongest changed motif is the more accessible one. That is this test's reading, not a
claim salmo-snp makes. Its chromatin layer gives no direction at all.

For the fish-sites of ai_test.py with significant imbalance, on the held-out chromosomes and on all: how often the
rule's direction matches the observed one, and how often ChromBPNet's does on the same fish-sites (with an exact
McNemar test on the fish-sites where only one of the two is right), plus ChromBPNet at sites where the rule says
nothing. The motif columns come from salmo-snp's pool (common public sites; the motif layer
covers those inside robust ATAC peaks).

Usage (snpscore's Python): python ai_motif_baseline.py <ai_test sites.tsv.gz> <pool.parquet> <out tsv>
"""
import math
import sys

import duckdb

sites, pool, out = sys.argv[1:4]
con = duckdb.connect()
con.execute(f"""CREATE TABLE d AS
    SELECT a.*, p.motif_changed AS rule_changed, p.motif_tfs AS rule_tfs, p.chrom IS NOT NULL AS in_pool
    FROM read_csv('{sites}', delim='\t', header=true, types={{'chrom': 'VARCHAR'}}) a
    LEFT JOIN read_parquet('{pool}') p ON p.chrom = a.chrom AND p.pos = a.pos AND p.ref = a.ref AND p.alt = a.alt""")
# the allele named first in motif_tfs: 'CTCF (G), ...' -> G
con.execute("""ALTER TABLE d ADD COLUMN rule_allele VARCHAR""")
con.execute("""UPDATE d SET rule_allele = regexp_extract(rule_tfs, '\\(([ACGT])\\)', 1) WHERE rule_changed""")
con.execute("""ALTER TABLE d ADD COLUMN rule_dir INTEGER""")
con.execute("""UPDATE d SET rule_dir = CASE WHEN rule_allele = alt THEN 1 WHEN rule_allele = ref THEN -1 END""")


def wilson(k, n, z=1.959964):
    if not n:
        return float("nan"), float("nan")
    p, den = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / den, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, mid - half), min(1.0, mid + half)


rows = []
for where, cond in (("held-out chromosomes", "heldout"), ("all chromosomes", "true")):
    base = f"significant AND {cond} AND observed <> 0"
    n_sig, n_pool, n_rule = con.execute(f"""SELECT count(*), count(*) FILTER (in_pool),
        count(*) FILTER (rule_dir IS NOT NULL) FROM d WHERE {base}""").fetchone()
    rows.append((where, "significant fish-sites", n_sig, "", ""))
    rows.append((where, "  of them in salmo-snp's pool", n_pool, "", ""))
    rows.append((where, "  of them with a motif change (rule gives a direction)", n_rule, "", ""))
    for label, sql in (
            ("motif rule direction agreement (sites with a motif change)",
             f"SELECT count(*) FILTER (sign(rule_dir) = sign(observed)), count(*) FROM d WHERE {base} AND rule_dir IS NOT NULL"),
            ("ChromBPNet direction agreement, same fish-sites",
             f"SELECT count(*) FILTER (sign(logfc) = sign(observed)), count(*) FROM d WHERE {base} AND rule_dir IS NOT NULL AND logfc <> 0"),
            ("ChromBPNet direction agreement, sites without a motif change",
             f"SELECT count(*) FILTER (sign(logfc) = sign(observed)), count(*) FROM d WHERE {base} AND rule_dir IS NULL AND logfc <> 0")):
        k, n = con.execute(sql).fetchone()
        lo, hi = wilson(k, n)
        rows.append((where, label, n, f"{k / n:.4f}" if n else "", f"{lo:.3f}-{hi:.3f}" if n else ""))
    # paired: the fish-sites where only one of the two is right (exact McNemar = two-sided binomial on them)
    only_cb, only_rule = con.execute(f"""SELECT count(*) FILTER (cb AND NOT rl), count(*) FILTER (rl AND NOT cb) FROM
        (SELECT sign(logfc) = sign(observed) AS cb, sign(rule_dir) = sign(observed) AS rl
         FROM d WHERE {base} AND rule_dir IS NOT NULL AND logfc <> 0)""").fetchone()
    m = only_cb + only_rule
    p = min(1.0, 2 * sum(math.comb(m, i) for i in range(min(only_cb, only_rule) + 1)) / 2 ** m) if m else float("nan")
    rows.append((where, f"paired: only ChromBPNet right {only_cb}, only the motif rule right {only_rule}; exact McNemar p",
                 m, f"{p:.2g}", ""))

with open(out, "w") as fh:
    fh.write("chromosomes\tmeasure\tn\tagreement\t95% interval\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")
for r in rows:
    print("\t".join(str(x) for x in r))

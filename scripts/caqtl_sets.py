"""Step 4, variant tests: the SNP sets of the caQTL test, made with salmo-snp's own benchmark code (snpscore, salmo-snp
commit in config.yaml tools.salmosnp_commit), so that positives and controls are chosen exactly as `snpscore benchmark`
chooses them:
  positives  nf-RASQUAL caQTL lead SNPs of one tissue with BF below the molqtl layer's max_bf (0.1), in the pool
  controls   <controls> per positive (salmo-snp's default, 10) from the pool (the release's common public sites,
             scripts/04_vt_pool.sbatch), in the same distance-to-gene bin and public MAF bin (0.05), picked by salmo-snp's
             seeded hash (seed 1, its default)
Two sets:
  all       positives on every chromosome, controls from every chromosome (salmo-snp's benchmark as it is)
  heldout   positives on the test chromosomes of one fold, controls drawn from those chromosomes only, so that a model
            of that fold has seen none of them in training (AGENTS.md, Evaluation)
plus a background sample of <n> pool sites (seeded hash): the reference for genome-wide percentiles of the ChromBPNet
scores (salmo-snp's score layers count the top 10% and top 1%) and the timing of the scoring.

salmo-snp's own benchmark rows for the same positives and controls (its layers, evidence terms, region classes and
tiers, recomputed for the tissue's trait preset) are written next to them: the baseline the ChromBPNet scores are
compared with.

Writes in <out dir>: caqtl_<tissue>_<set>.parquet (positives and controls with every pool column; column set_role =
positive | control), caqtl_<tissue>_<set>.salmosnp.tsv (salmo-snp's rows), background.parquet, and variant-scorer
inputs variants.tsv (every SNP above once, no header; chrombpnet schema: chr with config's prefix, 1-based pos,
allele1 = ref, allele2 = alt, variant_id <chrom>_<pos>_<ref>_<alt>).

Usage (snpscore's Python): python caqtl_sets.py <release dir> <out dir> <tissue> <fold json> [background n=100000]
                                                [controls=10] [seed=1] [chromosome prefix=chr]
"""
import json
import sys
import tempfile
from pathlib import Path

from snpscore.annotate import connect
from snpscore.benchmark import COLUMNS, binned, compare, match, molqtl_filter
from snpscore.formats import lit
from snpscore.score import load_weights

release, out, tissue, fold_json = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), sys.argv[3], sys.argv[4]
n_bg = int(sys.argv[5]) if len(sys.argv) > 5 else 100_000
controls = int(sys.argv[6]) if len(sys.argv) > 6 else 10
seed = int(sys.argv[7]) if len(sys.argv) > 7 else 1
prefix = sys.argv[8] if len(sys.argv) > 8 else "chr"
out.mkdir(parents=True, exist_ok=True)
test = [c[len(prefix):] if c.startswith(prefix) else c for c in json.load(open(fold_json))["test"]]

manifest = json.loads((release / "manifest.json").read_text())
layer = next(x for x in manifest["layers"] if x["name"] == "molqtl")
synthetic = [x["name"] for x in manifest["layers"] if x.get("synthetic")]
weights = load_weights()
trait = tissue.lower() if tissue.lower() in ((weights or {}).get("presets") or {}) else "all"
source = release / "pool" / "pool.parquet"
print(f"release {manifest.get('version')}, pool {source}, tissue {tissue} (trait preset {trait}), test chromosomes {test}")

with tempfile.TemporaryDirectory(dir=out) as tmp:
    tmp = Path(tmp)
    con = connect([tmp, release, source.parent, out], tmp, threads=4, memory_limit="8GB")
    con.execute(f"CREATE VIEW bg AS {binned(f'read_parquet({lit(source)}, file_row_number=true)', con)}")
    chroms = ", ".join(lit(c) for c in test)
    for name, where in (("all", "true"), ("heldout", f"chrom IN ({chroms})")):
        # salmo-snp's keys table (benchmark_sets), restricted to the set's chromosomes
        con.execute(f"CREATE OR REPLACE TABLE keys AS SELECT file_row_number AS _row, chrom, pos, _dbin, _mbin, "
                    f"hash(chrom, pos, {seed}) AS _h FROM bg WHERE {where}")
        con.execute(f"CREATE OR REPLACE TABLE pos AS SELECT * FROM bg WHERE {molqtl_filter('ca', tissue, layer)} "
                    f"AND {where}")
        match(con, controls)
        n_pos, n_ctrl = (con.execute(f"SELECT count(*) FROM {t}").fetchone()[0] for t in ("pos", "ctrl"))
        print(f"{name}: {n_pos} positives, {n_ctrl} controls")
        f = out / f"caqtl_{tissue}_{name}.parquet"
        con.execute(f"""COPY (SELECT 'positive' AS set_role, * EXCLUDE (file_row_number) FROM pos UNION ALL BY NAME
                             SELECT 'control' AS set_role, * EXCLUDE (file_row_number) FROM ctrl)
                        TO {lit(f)} (FORMAT parquet)""")
        rows = compare(con, weights, trait, synthetic, molqtl=True)
        with open(out / f"caqtl_{tissue}_{name}.salmosnp.tsv", "w") as fh:
            fh.write("\t".join(["set", "trait"] + COLUMNS) + "\n")
            for r in rows:
                fh.write("\t".join([name, trait] + ["" if v is None else str(v) for v in r]) + "\n")
    bg = out / "background.parquet"
    con.execute(f"""COPY (SELECT * EXCLUDE (file_row_number) FROM bg ORDER BY hash(chrom, pos, 'background', {seed}), chrom, pos
                          LIMIT {n_bg}) TO {lit(bg)} (FORMAT parquet)""")
    con.execute(f"""COPY (SELECT DISTINCT {lit(prefix)} || chrom AS chr, pos, ref AS allele1, alt AS allele2,
                                 chrom || '_' || pos || '_' || ref || '_' || alt AS variant_id
                          FROM (SELECT chrom, pos, ref, alt FROM read_parquet({lit(str(out / 'caqtl_*.parquet'))})
                                UNION ALL SELECT chrom, pos, ref, alt FROM read_parquet({lit(bg)}))
                          ORDER BY chr, pos, allele1, allele2)
                    TO {lit(out / 'variants.tsv')} (HEADER false, DELIMITER '\t')""")  # variant-scorer reads no header
    print("variants to score:", sum(1 for _ in open(out / "variants.tsv")))
    con.close()

"""Step 4, variant tests: the caQTL test of one model's variant scores (AGENTS.md, Evaluation), and the scoring speed.

Inputs: the sets of scripts/caqtl_sets.py (positives = caQTL leads, controls = salmo-snp's matched controls, the
background sample) and variant-scorer's scores of them (scripts/04_vt_score.sbatch).

For each set ("all": every chromosome; "heldout": the fold's test chromosomes, controls from them only), and each of
four ChromBPNet scores fixed beforehand: |logFC| (the planned salmo-snp layer score, AGENTS.md question 5), JSD,
|logFC| x JSD (ChromBPNet's integrative effect size) and |logFC| x JSD x active-allele quantile:
  - the score's genome-wide percentile, read against the background sample of common public SNPs;
  - the share of positives and of controls in the top 10% and top 1%, and the enrichment, with salmo-snp's own 95%
    intervals (Wilson for shares, Katz log for enrichment; snpscore.benchmark), as salmo-snp's score layers are judged;
  - AUC: the chance that a positive scores above a matched control (Mann-Whitney), with a bootstrap 95% interval
    (1,000 resamples of positives and controls, seed 1).
salmo-snp's own rows for the same positives and controls (caqtl_<tissue>_<set>.salmosnp.tsv) are the baseline: its
chromatin and motif layers, evidence terms and tiers.

Within peaks: the same ChromBPNet rows for the positives and controls inside the model's own peaks (MACS2 intervals of
its training peaks), where every SNP is in accessible chromatin, so region annotations cannot separate them and the
question is whether the predicted effect of the allele does. The baseline there is salmo-snp's sequence rule: its
motif and motif_changed flags (JASPAR) for the same SNPs.

Speed: from the time stamps of the scoring log, the seconds per SNP of variant scoring alone (model loading and the
peaks' predictions for the active-allele quantiles are timed separately).

Usage (snpscore's Python): python caqtl_test.py <sets dir> <scores tsv> <scoring log> <tissue> <out tsv>
                                                [<model peaks bed, chr-prefixed>] [chromosome prefix=chr]
"""
import bisect
import random
import sys
from pathlib import Path

import duckdb
from snpscore.benchmark import ratio_interval, wilson

sets_dir, scores_tsv, log, tissue, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
peaks_bed = sys.argv[6] if len(sys.argv) > 6 else None
prefix = sys.argv[7] if len(sys.argv) > 7 else "chr"
METRICS = ["abs_logfc", "jsd", "abs_logfc_x_jsd", "abs_logfc_x_jsd_x_active_allele_quantile"]
con = duckdb.connect()
con.execute(f"CREATE TABLE s AS SELECT variant_id, {', '.join(METRICS)} FROM read_csv('{scores_tsv}', delim='\t', header=true)")
bg_ids = f"(SELECT chrom || '_' || pos || '_' || ref || '_' || alt AS variant_id FROM read_parquet('{sets_dir / 'background.parquet'}'))"
background = {m: sorted(x for (x,) in con.execute(f"SELECT s.{m} FROM s JOIN {bg_ids} b USING (variant_id)").fetchall())
              for m in METRICS}
n_bg = len(background[METRICS[0]])


def percentile(m, x):
    return bisect.bisect_right(background[m], x) / n_bg


def auc(p, c):
    """P(positive > control) + 0.5 P(tie), from ranks."""
    allv = sorted([(v, 1) for v in p] + [(v, 0) for v in c])
    ranks, i = {}, 0
    rank_sum = 0.0
    while i < len(allv):
        j = i
        while j < len(allv) and allv[j][0] == allv[i][0]:
            j += 1
        r = (i + j + 1) / 2  # average rank, 1-based
        rank_sum += r * sum(1 for k in range(i, j) if allv[k][1] == 1)
        i = j
    n1, n2 = len(p), len(c)
    return (rank_sum - n1 * (n1 + 1) / 2) / (n1 * n2)


if peaks_bed:
    con.execute(f"""CREATE TABLE pk AS SELECT column0 AS chr, column1 AS s, column2 AS e
                    FROM read_csv('{peaks_bed}', delim='	', header=false)""")


def chrombpnet_rows(name, label, data):
    """Rows for one set of (set_role, metric values...) tuples."""
    for k, m in enumerate(METRICS):
        p = [r[k + 1] for r in data if r[0] == "positive"]
        c = [r[k + 1] for r in data if r[0] == "control"]
        if len(p) < 5 or len(c) < 5:
            continue
        pp, pc = [percentile(m, x) for x in p], [percentile(m, x) for x in c]
        rng = random.Random(1)
        boots = sorted(auc([rng.choice(p) for _ in p], [rng.choice(c) for _ in c]) for _ in range(1000))
        a = auc(p, c)
        for share, cut in (("10%", 0.9), ("1%", 0.99)):
            hp, hc = sum(x >= cut for x in pp), sum(x >= cut for x in pc)
            sp, sc = hp / len(p), hc / len(c)
            rows.append([name, f"chrombpnet {m} top {share}{label}", len(p), len(c), sp, sc, sp / sc if sc else None,
                         hp, hc, *wilson(hp, len(p)), *wilson(hc, len(c)), *ratio_interval(hp, len(p), hc, len(c)),
                         a, boots[25], boots[974]])


def flag_rows(name, label, data, flags):
    """salmo-snp's boolean flags (columns after the metrics) for the same SNPs."""
    for j, fl in enumerate(flags):
        col = 1 + len(METRICS) + 1 + j
        p = [bool(r[col]) for r in data if r[0] == "positive"]
        c = [bool(r[col]) for r in data if r[0] == "control"]
        if len(p) < 5 or len(c) < 5:
            continue
        hp, hc = sum(p), sum(c)
        sp, sc = hp / len(p), hc / len(c)
        rows.append([name, f"salmo-snp {fl}{label}", len(p), len(c), sp, sc, sp / sc if sc else None, hp, hc,
                     *wilson(hp, len(p)), *wilson(hc, len(c)), *ratio_interval(hp, len(p), hc, len(c)), None, None, None])


rows = []
FLAGS = ["motif", "motif_changed"]
for name in ("all", "heldout"):
    f = sets_dir / f"caqtl_{tissue}_{name}.parquet"
    in_peak = (f"EXISTS (SELECT 1 FROM pk WHERE pk.chr = '{prefix}' || t.chrom AND t.pos > pk.s AND t.pos <= pk.e)"
               if peaks_bed else "false")
    data = con.execute(f"""SELECT t.set_role, {', '.join('s.' + m for m in METRICS)}, {in_peak} AS in_peak,
                                  {', '.join('coalesce(t.' + fl + ', false)' for fl in FLAGS)}
                           FROM read_parquet('{f}') t
                           JOIN s ON s.variant_id = t.chrom || '_' || t.pos || '_' || t.ref || '_' || t.alt""").fetchall()
    n_in = con.execute(f"SELECT set_role, count(*) FROM read_parquet('{f}') GROUP BY 1").fetchall()
    print(name, "positives/controls in the set:", dict(n_in), "scored:", len(data))
    chrombpnet_rows(name, "", data)
    if peaks_bed:
        inside = [r for r in data if r[1 + len(METRICS)]]
        print(name, "in the model's peaks: positives", sum(r[0] == "positive" for r in inside),
              "controls", sum(r[0] == "control" for r in inside))
        chrombpnet_rows(name, ", in peaks", inside)
        flag_rows(name, ", in peaks", inside, FLAGS)
    # salmo-snp's own rows for the same SNPs, as written by caqtl_sets.py
    for line in open(sets_dir / f"caqtl_{tissue}_{name}.salmosnp.tsv").read().splitlines()[1:]:
        r = line.split("\t")
        rows.append([name, "salmo-snp " + r[2]] + [float(x) if x not in ("", "None") and i > 1 else
                                                     (int(x) if x not in ("", "None") else None)
                                                     for i, x in enumerate(r[3:], start=0)][:13] + [None, None, None])

cols = ["set", "feature", "positives", "controls", "share_pos", "share_ctrl", "enrichment", "hits_pos", "hits_ctrl",
        "share_pos_low", "share_pos_high", "share_ctrl_low", "share_ctrl_high", "enrichment_low", "enrichment_high",
        "auc", "auc_low", "auc_high"]


def cell(v):
    return "" if v is None else f"{v:.4g}" if isinstance(v, float) else str(v)


with open(out, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(cell(v) for v in r) + "\n")

# speed, from the time-stamped log
stamps = []
for line in open(log):
    parts = line.rstrip("\n").split(" ", 1)
    if len(parts) == 2 and parts[0].isdigit():
        stamps.append((int(parts[0]), parts[1]))


def first(text):
    return next((t for t, s in stamps if text in s), None)


t0, t_final, t_peaks_done, t_merge = (first(x) for x in ("scoring", "Final variants table shape", "Peak score table shape",
                                                         "Merging all per-chromosome"))
n_var = int(next(s for t, s in stamps if "Final variants table shape" in s).split("(")[1].split(",")[0])
speed = (t_merge - t_peaks_done) / n_var if t_merge and t_peaks_done else None
print(f"scoring: {n_var} SNPs; start-up {t_final - t0} s; peaks {t_peaks_done - t_final} s; "
      f"SNPs {t_merge - t_peaks_done} s = {1000 * speed:.2f} ms per SNP ({1 / speed:.0f} SNPs/s)")
with open(Path(out).with_suffix(".speed.tsv"), "w") as fh:
    fh.write("snps\tstartup_s\tpeaks_s\tsnps_s\tms_per_snp\n")
    fh.write(f"{n_var}\t{t_final - t0}\t{t_peaks_done - t_final}\t{t_merge - t_peaks_done}\t{1000 * speed:.3f}\n")
print(open(out).read())

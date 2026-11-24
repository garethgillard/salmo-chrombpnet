"""Step 4, DeepFARM baseline: ChromBPNet against DeepFARM on the variant tests (caQTL leads, allelic imbalance).

Both models score the same SNPs:
  - ChromBPNet: the <condition> models of the full run, each SNP scored by the fold that held its chromosome out
    (scripts/04_deepfarm_lists.sh, 04_vt_score.sbatch; <results>/variant_tests/deepfarm/chrombpnet/fold_<k>/);
  - DeepFARM: its pretrained salmon model, scored the way DeepFARM does (scripts/04_deepfarm.sbatch;
    <results>/variant_tests/deepfarm/caqtl_and_background.tsv.gz and ai_liver.tsv.gz).
DeepFARM held out only chromosome 25 (test) and 21 (validation, used to stop training), so the fair comparison is on
those. On the other chromosomes DeepFARM was trained and ChromBPNet was not, which favours DeepFARM; they are shown for
reference.

caQTL leads (the liver sets of scripts/caqtl_sets.py: nf-RASQUAL leads with 10 matched controls each): per region, the
leads and controls on its chromosomes that both models scored. For each score: AUC (the chance that a lead scores above
a control) with a bootstrap 95% interval (1,000 resamples of leads and controls, seed 1); the share of leads and of
controls in the top 10% and 1% of the region's background sample, with the enrichment and salmo-snp's intervals
(snpscore.benchmark). The paired AUC difference (ChromBPNet minus DeepFARM) uses the same resamples. The same within
the condition's training peaks.
  ChromBPNet: |logFC| (the planned layer score) and |logFC| x JSD x active-allele quantile.
  DeepFARM: |delta| for the condition's ATAC tracks (the mean over its fish), for all liver ATAC tracks, and the
  largest |delta| over the 48 ATAC tracks and over all 301 tracks.
  Controls without allele information, which only say how open the region is predicted to be: ChromBPNet's predicted
  counts for the ref allele, and DeepFARM's P(ref) over all liver ATAC tracks. If a score does no better than its
  control, its signal comes from the region (as with salmo-snp's chromatin layer), not from the allele.

Allelic imbalance (scripts/ai_test.py's fish-sites: the 12 fish's liver reads, significant at 10% FDR): per region,
how often the predicted direction matches the observed one (Wilson 95% interval) and by quartile of each score's
absolute size; Pearson and Spearman with the observed log2 ratio; and an exact McNemar test on the fish-sites where
only one of two scores is right.
  ChromBPNet: the sign of logFC. DeepFARM: the sign of delta for the condition's tracks, for all liver tracks, and for
  each fish's own condition.

Usage (snpscore's Python): python deepfarm_compare.py <results dir> <condition> <out prefix> [<ChromBPNet scores dir>]
The scores dir (default <results>/variant_tests/deepfarm/chrombpnet) holds fold_<k>/<condition>.variant_scores.tsv,
each with only the SNPs on fold k's test chromosomes.
Writes <out prefix>.caqtl.tsv and <out prefix>.ai.tsv.
"""
import bisect
import glob
import json
import math
import random
import sys

import duckdb
from snpscore.benchmark import ratio_interval, wilson

res, cond, out = sys.argv[1:4]
cb_dir = sys.argv[4] if len(sys.argv) > 4 else f"{res}/variant_tests/deepfarm/chrombpnet"
sets = f"{res}/variant_tests/fold_4"
ai_sites = f"{res}/allelic_imbalance/Liver/ai_test_pilot_Liver_Immature_Female_fold_4.sites.tsv.gz"
peaks = f"{res}/peaks/{cond}.narrowPeak"
con = duckdb.connect()

files = sorted(glob.glob(f"{cb_dir}/fold_*/{cond}.variant_scores.tsv"))
folds = [int(f.split("/fold_")[1].split("/")[0]) for f in files]
# scores made without the peaks (scripts/04_deepfarm.sbatch chrombpnet_cpu) have no active-allele quantile
ips = {f: ("abs_logfc_x_jsd_x_active_allele_quantile" if "abs_logfc_x_jsd_x_active_allele_quantile" in
           open(f).readline().rstrip("\n").split("\t") else "NULL::DOUBLE") for f in files}
con.execute("CREATE TABLE cb AS " + " UNION ALL ".join(
    f"SELECT variant_id, logfc, abs_logfc, {ips[f]} AS ips, allele1_pred_counts AS ref_counts, {k} AS fold "
    f"FROM read_csv('{f}', delim='\t', header=true)" for k, f in zip(folds, files)))
con.execute(f"""CREATE TABLE dfm AS SELECT DISTINCT ON (variant_id) * FROM read_csv(
    ['{res}/variant_tests/deepfarm/caqtl_and_background.tsv.gz', '{res}/variant_tests/deepfarm/ai_liver.tsv.gz'],
    delim='\t', header=true, union_by_name=true, types={{'chrom': 'VARCHAR'}}) WHERE ref_ok = 1""")
con.execute(f"""CREATE TABLE pk AS SELECT column0 AS chr, column1 AS s, column2 AS e
                FROM read_csv('{peaks}', delim='\t', header=false)""")
test = {k: [c.removeprefix("chr") for c in json.load(open(f"{res}/folds/fold_{k}.json"))["test"]] for k in range(5)}
scored = {c for (c,) in con.execute("SELECT DISTINCT split_part(variant_id, '_', 1) FROM cb").fetchall()}
held = sorted({c for k in folds for c in test[k]} & scored, key=int)
print(f"ChromBPNet {cond}, folds {folds}: held-out chromosomes {' '.join(held)}; "
      f"{con.execute('SELECT count(*) FROM cb').fetchone()[0]} SNPs; DeepFARM: "
      f"{con.execute('SELECT count(*) FROM dfm').fetchone()[0]} SNPs")
regions = [("chr25 (both held out: DeepFARM's test chromosome)", ["25"])]
if "21" in held:
    regions.append(("chr21 and chr25 (both held out: DeepFARM's validation and test chromosomes)", ["21", "25"]))
if set(held) - {"21", "25"}:
    regions.append((f"{len(held)} chromosomes held out by ChromBPNet (DeepFARM was trained on all but 21 and 25)", held))


def auc(p, c):
    """P(positive > control) + 0.5 P(tie), from average ranks."""
    allv = sorted([(v, 1) for v in p] + [(v, 0) for v in c])
    rank_sum, i = 0.0, 0
    while i < len(allv):
        j = i
        while j < len(allv) and allv[j][0] == allv[i][0]:
            j += 1
        rank_sum += (i + j + 1) / 2 * sum(1 for k in range(i, j) if allv[k][1] == 1)
        i = j
    return (rank_sum - len(p) * (len(p) + 1) / 2) / (len(p) * len(c))


def ranks(x):
    order = sorted(range(len(x)), key=lambda i: x[i])
    r, i = [0.0] * len(x), 0
    while i < len(x):
        j = i
        while j < len(x) and x[order[j]] == x[order[i]]:
            j += 1
        for k in range(i, j):
            r[order[k]] = (i + j + 1) / 2
        i = j
    return r


def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx, syy = sum((a - mx) ** 2 for a in x), sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx and syy else float("nan")


def mcnemar(a, b):
    """Exact two-sided McNemar p: a = fish-sites only the first is right on, b = only the second."""
    m = a + b
    return min(1.0, 2 * sum(math.comb(m, i) for i in range(min(a, b) + 1)) / 2 ** m) if m else float("nan")


def fmt(v, d=4):
    return "" if v is None or (isinstance(v, float) and math.isnan(v)) else (f"{v:.{d}g}" if isinstance(v, float) else str(v))


SCORES = ["ChromBPNet |logFC|", "ChromBPNet |logFC| x JSD x active-allele quantile",
          f"DeepFARM |delta|, {cond} tracks", "DeepFARM |delta|, all liver ATAC tracks",
          "DeepFARM largest |delta|, 48 ATAC tracks", "DeepFARM largest |delta|, all 301 tracks",
          "control: ChromBPNet predicted counts, ref allele (no allele information)",
          "control: DeepFARM P(ref), all liver ATAC tracks (no allele information)"]
SQL_SCORES = (f'c.abs_logfc, c.ips, abs(d."d_{cond}"), abs(d.d_liver), d.max_abs_d_atac, d.max_abs_d_all, '
              'c.ref_counts, d.p_ref_liver')
PAIRS = [(0, 2), (0, 5), (1, 2), (1, 5)]

caqtl_rows = []
for region, chroms in regions:
    inlist = ", ".join(f"'{c}'" for c in chroms)
    bg = con.execute(f"""SELECT {SQL_SCORES} FROM read_parquet('{sets}/background.parquet') b
        JOIN cb c ON c.variant_id = b.chrom || '_' || b.pos || '_' || b.ref || '_' || b.alt
        JOIN dfm d ON d.variant_id = c.variant_id WHERE b.chrom IN ({inlist})""").fetchall()
    bg_sorted = [sorted(r[i] for r in bg if r[i] is not None) for i in range(len(SCORES))]
    for subset, clause in (("all", "true"), (f"in {cond}'s training peaks",
                           "EXISTS (SELECT 1 FROM pk WHERE pk.chr = 'chr' || t.chrom AND t.pos > pk.s AND t.pos <= pk.e)")):
        data = con.execute(f"""SELECT t.set_role, {SQL_SCORES} FROM read_parquet('{sets}/caqtl_Liver_all.parquet') t
            JOIN cb c ON c.variant_id = t.chrom || '_' || t.pos || '_' || t.ref || '_' || t.alt
            JOIN dfm d ON d.variant_id = c.variant_id WHERE t.chrom IN ({inlist}) AND {clause}
            ORDER BY c.variant_id""").fetchall()  # a fixed order, so the bootstrap is reproducible
        p = [r[1:] for r in data if r[0] == "positive"]
        c = [r[1:] for r in data if r[0] == "control"]
        print(f"caQTL, {region}, {subset}: {len(p)} leads, {len(c)} controls; background {len(bg)}")
        if len(p) < 5 or len(c) < 5:
            caqtl_rows.append([region, subset, "too few leads to test", len(p), len(c)] + [""] * 11)
            continue
        rng = random.Random(1)
        boots = []
        for _ in range(1000):
            bp = [rng.choice(p) for _ in p]
            bc = [rng.choice(c) for _ in c]
            boots.append([auc([r[i] for r in bp], [r[i] for r in bc]) if ok else None
                          for i, ok in enumerate([all(r[i] is not None for r in p + c) for i in range(len(SCORES))])])
        available = [all(r[i] is not None for r in p + c) for i in range(len(SCORES))]
        for i, name in enumerate(SCORES):
            if not available[i]:
                caqtl_rows.append([region, subset, name + ": not available", len(p), len(c)] + [None] * 13)
                continue
            a = auc([r[i] for r in p], [r[i] for r in c])
            ci = sorted(b[i] for b in boots)
            row = [region, subset, name, len(p), len(c), a, ci[25], ci[974]]
            for cut in (0.9, 0.99):
                hp = sum(bisect.bisect_right(bg_sorted[i], r[i]) / len(bg_sorted[i]) >= cut for r in p)
                hc = sum(bisect.bisect_right(bg_sorted[i], r[i]) / len(bg_sorted[i]) >= cut for r in c)
                lo, hi = ratio_interval(hp, len(p), hc, len(c))
                row += [hp / len(p), hc / len(c), (hp / len(p)) / (hc / len(c)) if hc else None, lo, hi]
            caqtl_rows.append(row[:3] + row[3:8] + row[8:])
        for i, j in PAIRS:
            if not (available[i] and available[j]):
                continue
            d = auc([r[i] for r in p], [r[i] for r in c]) - auc([r[j] for r in p], [r[j] for r in c])
            ci = sorted(b[i] - b[j] for b in boots)
            caqtl_rows.append([region, subset, f"AUC difference: {SCORES[i]} minus {SCORES[j]}", len(p), len(c),
                               d, ci[25], ci[974]] + [None] * 10)

ai_rows = []
own = "CASE a.condition " + " ".join(f"WHEN '{x}' THEN d.\"d_{x}\"" for x in
                                     ("Liver_Immature_Female", "Liver_Immature_Male", "Liver_Mature_Female",
                                      "Liver_Mature_Male")) + " END"
AI_SCORES = ["ChromBPNet logFC", f"DeepFARM delta, {cond} tracks", "DeepFARM delta, all liver ATAC tracks",
             "DeepFARM delta, each fish's own condition's tracks"]
for region, chroms in regions:
    inlist = ", ".join(f"'{c}'" for c in chroms)
    data = con.execute(f"""SELECT a.observed, c.logfc, d."d_{cond}", d.d_liver, {own}
        FROM read_csv('{ai_sites}', delim='\t', header=true, types={{'chrom': 'VARCHAR'}}) a
        JOIN cb c ON c.variant_id = a.variant_id JOIN dfm d ON d.variant_id = a.variant_id
        WHERE a.keep = 1 AND a.significant AND a.observed <> 0 AND a.chrom IN ({inlist})
        ORDER BY a.variant_id, a.fish""").fetchall()
    print(f"allelic imbalance, {region}: {len(data)} significant fish-sites scored by both models")
    obs = [r[0] for r in data]
    for i, name in enumerate(AI_SCORES):
        rows = [(r[0], r[i + 1]) for r in data if r[i + 1] is not None and r[i + 1] != 0]
        if not rows:
            continue
        k = sum((s > 0) == (o > 0) for o, s in rows)
        lo, hi = wilson(k, len(rows))
        mags = sorted(abs(s) for _, s in rows)
        cuts = [mags[int(len(mags) * q)] for q in (0.25, 0.5, 0.75)]
        quart = []
        for q in range(4):
            sel = [(o, s) for o, s in rows if (q == 0 or abs(s) >= cuts[q - 1]) and (q == 3 or abs(s) < cuts[q])]
            quart.append(sum((s > 0) == (o > 0) for o, s in sel) / len(sel) if sel else None)
        x, y = [s for _, s in rows], [o for o, _ in rows]
        ai_rows.append([region, name, len(rows), k / len(rows), lo, hi] + quart +
                       [pearson(x, y), pearson(ranks(x), ranks(y)), None])
    for j in (2, 3, 4):
        both = [r for r in data if r[1] and r[j]]
        a = sum((r[1] > 0) == (r[0] > 0) and (r[j] > 0) != (r[0] > 0) for r in both)
        b = sum((r[1] > 0) != (r[0] > 0) and (r[j] > 0) == (r[0] > 0) for r in both)
        ai_rows.append([region, f"paired: only ChromBPNet right {a}, only {AI_SCORES[j - 1]} right {b}", len(both)]
                       + [None] * 9 + [mcnemar(a, b)])

with open(f"{out}.caqtl.tsv", "w") as fh:
    fh.write("\t".join(["region", "subset", "score", "leads", "controls", "auc", "auc_low", "auc_high",
                        "top10_share_leads", "top10_share_controls", "top10_enrichment", "top10_low", "top10_high",
                        "top1_share_leads", "top1_share_controls", "top1_enrichment", "top1_low", "top1_high"]) + "\n")
    for r in caqtl_rows:
        fh.write("\t".join(fmt(v) for v in r) + "\n")
with open(f"{out}.ai.tsv", "w") as fh:
    fh.write("\t".join(["region", "score", "fish_sites", "agreement", "agreement_low", "agreement_high",
                        "agreement_q1", "agreement_q2", "agreement_q3", "agreement_q4", "pearson", "spearman",
                        "mcnemar_p"]) + "\n")
    for r in ai_rows:
        fh.write("\t".join(fmt(v) for v in r) + "\n")
for path in (f"{out}.caqtl.tsv", f"{out}.ai.tsv"):
    print(open(path).read())

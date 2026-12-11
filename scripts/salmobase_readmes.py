#!/usr/bin/env python3
"""READMEs for salmobase's release folders (G, 2026-12-07: "Write appropriate readmes and add them to data directories
on salmobase for this data"), written into the repository's salmobase/ folder, which mirrors the server's
datasets/chrombpnet/:
  salmobase/AtlanticSalmon/<version>/README.md                 the release: its models and their score files
  salmobase/AtlanticSalmon/<version>/<model>/scores/README.md  one model's SNP scores: the SNPs, the columns, its numbers
  salmobase/AtlanticSalmon/<version>/<model>/tracks/README.md  one model's contribution-score track, once its release
                                                              has one (G, 2026-12-08: the last data for salmo-snp)
From the release folders (<results>/release/<version>/<model>/: the score files' and the track's sizes, MODEL_CARD.md's
Trust line), the scoring's summaries (<results>/<public.dir>/<version>/scores/chrombpnet_<key>.summary.json), its SNP
lists (<results>/<public.dir>/<version>/lists/: check.txt, inpeak.variants.tsv) and the tracks' summaries
(<results>/<tracks.dir>/<version>/<model>/chrombpnet_<key>.contrib_counts.bw.summary.json). scripts/08_salmobase_readme.sh
renders and sends them; rerun this first when the scores or tracks change. Python 3.8 or newer, standard library only
(a login node).
Usage: python3 scripts/salmobase_readmes.py <repo> <results> <version> <public.dir> <public.release> [<tracks.dir>]
"""
import json
import re
import sys
from pathlib import Path

INPUT = 2114  # the models' input length (scorer/manifest.json): a SNP needs INPUT // 2 bp of sequence before it
SITE = "https://salmobase.org/datafiles/datasets/chrombpnet"
REPO_URL = "https://github.com/garethgillard/salmo-chrombpnet"
# model: (what its accessibility is of, what it was trained on, as salmobase/README.md's table says)
MODELS = {
    "Gill": ("gill", "BodyMap: gill, 2026 libraries"),
    "Liver": ("liver", "BodyMap: liver"),
    "Brain": ("brain", "BodyMap: brain"),
    "Testis": ("testis", "BodyMap: male gonad"),
    "Ovary": ("ovary", "BodyMap: female gonad"),
    "Muscle": ("muscle", "BodyMap: muscle"),
    "HeadKidney_invivo_pbs": ("head kidney after a PBS injection (control)", "ImmunoMap: head kidney, PBS (control)"),
    "HeadKidney_invivo_polyIC": ("head kidney after a poly I:C injection (viral mimic)",
                                 "ImmunoMap: head kidney, poly I:C (viral mimic)"),
    "HeadKidney_invivo_vibrio": ("head kidney after a Vibrio injection (bacterial)",
                                 "ImmunoMap: head kidney, Vibrio (bacterial)"),
    "LateBlastulation": ("embryos at late blastulation", "DevMap: embryos, late blastulation"),
    "MidGastrulation": ("embryos at mid-gastrulation", "DevMap: embryos, mid-gastrulation"),
    "EarlySomitogenesis": ("embryos at early somitogenesis", "DevMap: embryos, early somitogenesis"),
    "MidSomitogenesis": ("embryos at mid-somitogenesis", "DevMap: embryos, mid-somitogenesis"),
    "LateSomitogenesis": ("embryos at late somitogenesis", "DevMap: embryos, late somitogenesis"),
}


def mb(path):
    return f"{path.stat().st_size / 1e6:,.0f} MB"


def pct(x):
    return f"{100 * x:.2f}%"


def share(summary, snps, score):
    for s in summary["shares"]:
        if s["by"] == "mean of five" and s["snps"] == snps and s["score"] == score:
            return s
    raise SystemExit(f"{summary['model']}: no mean-of-five share for {snps}, {score}")


def trust(card):
    for line in card.read_text().splitlines():
        if line.startswith("**Trust:**"):
            return re.sub(r"\s*\(see \*How far to trust this model\*\)", "", line[len("**Trust:**"):].strip())
    raise SystemExit(f"no Trust line in {card}")


def near_start(lists):
    """The listed SNPs with less than INPUT // 2 bp before them: the scorer can't make their window."""
    out = []
    with open(lists / "inpeak.variants.tsv") as f:
        for line in f:
            chrom, pos = line.split("\t")[:2]
            if int(pos) <= INPUT // 2:
                out.append((chrom.replace("chr", ""), int(pos)))
    return out


def scores_readme(m, key, version, release, n_release, s, rel, missing):
    what = MODELS[m][0]
    tsv, pq = rel / "scores" / f"chrombpnet_{key}.tsv.gz", rel / "scores" / f"chrombpnet_{key}.parquet"
    a_l, a_j = share(s, "all", "abs_logfc"), share(s, "all", "jsd")
    p_l, p_j = share(s, "in this model's peaks", "abs_logfc"), share(s, "in this model's peaks", "jsd")
    chroms = sorted({c for c, _ in missing}, key=int)
    where = ", ".join(chroms[:-1]) + " and " + chroms[-1] if len(chroms) > 1 else chroms[0]
    return f"""---
title: "Salmobase - ChromBPNet {m} {version}: SNP scores"
---

<!-- Source: salmo-chrombpnet ({REPO_URL}), salmobase/AtlanticSalmon/{version}/{m}/scores/README.md,
     written by scripts/salmobase_readmes.py and sent here by scripts/08_salmobase_readme.sh. -->

> The {m} ChromBPNet model's predicted effects of {s['snps_scored']:,} Atlantic salmon SNPs (Ssal_v3.1) on ATAC-seq
> accessibility in {what}. Precomputed for [salmo-snp](https://github.com/garethgillard/salmo-snp); free for
> noncommercial use.

**Trust:** {trust(rel / 'MODEL_CARD.md')} The [model card](../) says what was tested and where the model is weak: read
it before using the scores.

## Files

| File | Size | Contents |
|---|---|---|
| [`chrombpnet_{key}.tsv.gz`](chrombpnet_{key}.tsv.gz) | {mb(tsv)} | one row per SNP: `chrom pos ref alt score effect percentile pvalue jsd_pvalue` |
| [`chrombpnet_{key}.parquet`](chrombpnet_{key}.parquet) | {mb(pq)} | the same rows with each fold model's values and this model's peaks (57 columns) |

Each has a `.sha256` file: `sha256sum -c chrombpnet_{key}.tsv.gz.sha256` checks a download.

## The SNPs

- **The set:** salmo-snp release `{release}` has {n_release:,} single-base SNPs (its `public_af` and `synchrosmolt_af`
  tables and its known loci). The {s['snps_listed']:,} of them that lie inside a training peak of at least one of the
  14 models were scored. SNPs outside every model's peaks are not in these files.
- **Not scored:** {s['snps_listed'] - s['snps_scored']}, within the first {max(p for _, p in missing):,} bp of
  chromosomes {where}: too close to the chromosome's start for the model's {INPUT:,} bp input.
- **The same in every model:** all 14 models' files have the same {s['snps_scored']:,} SNPs in the same order
  (chromosome 1-29, then position, ref, alt), so they line up row by row.
- **This model's own peaks:** {s['in_peak']:,} of the SNPs lie inside one of {m}'s training peaks (`in_peak` in the
  Parquet file) and {s['near_summit']:,} within 500 bp of a {m} peak summit (`near_summit`). The others lie in other
  models' peaks.

## Columns

| Column | Meaning |
|---|---|
| `chrom` | chromosome, 1-29 (Ensembl names, Ssal_v3.1) |
| `pos` | position, 1-based |
| `ref`, `alt` | the alleles, exactly as in the salmo-snp release |
| `score` | \\|logFC\\|: the absolute log2 fold change, alt over ref, of the ATAC counts the model predicts in the 1,000 bp around the SNP; the mean of the five fold models |
| `effect` | logFC with its sign: above zero the alt allele is predicted more accessible, below zero less |
| `percentile` | the share of 100,000 random public SNPs, scored the same way, with a lower score |
| `pvalue` | the empirical p-value of `score`: each fold model's against its null of 1,000,000 dinucleotide-shuffled variants, combined as the geometric mean of the five |
| `jsd_pvalue` | the same for the JSD, the change in the shape of the predicted ATAC profile |

The Parquet file has `chrom`, `pos`, `ref`, `alt` and `percentile`, then (float32):

- `fold<k>_<value>` from fold model k (0-4); `mean_<value>`, their mean (the TSV's `score` is `mean_abs_logfc`,
  `effect` is `mean_logfc`, `pvalue` is `mean_abs_logfc_pval` and `jsd_pvalue` is `mean_jsd_pval`); and
  `heldout_<value>` from the fold model that held the SNP's chromosome out of training (`heldout_fold`).
- `<value>` is `logfc`, `abs_logfc`, `jsd`, `active_allele_quantile` (the predicted accessibility of the more
  accessible allele, as a quantile of the model's predictions over its training peaks), or one of their p-values:
  `logfc_pval` (two-tailed), `abs_logfc_pval` and `jsd_pval`.
- `in_peak` and `near_summit`, as above.

## In numbers

The share of SNPs below two p-value cut-offs, by the mean of the five fold models:

| SNPs | Number | `pvalue` < 0.01 | `pvalue` < 0.05 | `jsd_pvalue` < 0.01 | `jsd_pvalue` < 0.05 |
|---|---|---|---|---|---|
| all scored | {a_l['n']:,} | {pct(a_l['p_lt_0.01'])} | {pct(a_l['p_lt_0.05'])} | {pct(a_j['p_lt_0.01'])} | {pct(a_j['p_lt_0.05'])} |
| in {m}'s peaks | {p_l['n']:,} | {pct(p_l['p_lt_0.01'])} | {pct(p_l['p_lt_0.05'])} | {pct(p_j['p_lt_0.01'])} | {pct(p_j['p_lt_0.05'])} |

## Read them

In Python, the TSV with pandas:

```python
import pandas as pd
t = pd.read_table("chrombpnet_{key}.tsv.gz", dtype={{"chrom": str}})
```

The Parquet file with [DuckDB](https://duckdb.org), straight from salmobase (it reads only the parts it needs):

```sql
SELECT chrom, pos, ref, alt, mean_logfc, mean_abs_logfc_pval, heldout_logfc, in_peak
FROM '{SITE}/AtlanticSalmon/{version}/{m}/scores/chrombpnet_{key}.parquet'
WHERE chrom = '25' AND pos BETWEEN 28950000 AND 29070000;  -- vgll3 and akap11
```

To score SNPs that are not here, use the model's own scorer (`scorer/` in the [model folder](../); the model card's
"Score your own SNPs").

## How they were made

- **Scoring:** [variant-scorer](https://github.com/kundajelab/variant-scorer) (commit 0e1e341) with each fold's
  bias-free model (`folds/fold_<k>/chrombpnet_nobias.h5`): the {INPUT:,} bp of Ssal_v3.1 centred on the SNP, with each
  allele, both strands averaged. Then its `variant_summary_across_folds.py`: the mean of the five fold models, and the
  geometric mean of their p-values.
- **P-values:** against each fold model's null of 1,000,000 dinucleotide-shuffled variants (`scorer/null.npz` in the
  model folder), made as Marderstein, Kundu et al. made theirs (Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)).
- **Held out:** the mean of five includes the four fold models that trained on the SNP's chromosome. The `heldout_*`
  columns come from the one model that never saw it, as the model card's benchmark does.
- **Run:** on Orion, NMBU's computing cluster, 3-7 December 2026, by salmo-chrombpnet's
  `scripts/16_public_list.sbatch`, `17_public_array.sbatch` and `18_public_merge.sbatch`.

## Licence and citation

- The scores, like the models: copyright Norwegian University of Life Sciences (NMBU),
  [PolyForm Noncommercial 1.0.0](../LICENSE). Free for research, teaching and other noncommercial use; commercial use
  needs NMBU's permission.
- Please cite ChromBPNet, AQUA-FAANG and salmo-chrombpnet, as the
  [ChromBPNet README](../../../../README.html#licence-and-citation) lists them.
"""


def tracks_readme(m, version, t, bw, rel):
    what = MODELS[m][0]
    q = t["quantiles"]
    left = t["peaks_listed"] - t["peaks_interpreted"]
    near_end = (f"; the other {left:,} lie too close to a chromosome end for the model's {INPUT:,}-bp input" if left > 1
                else f"; the other one lies too close to a chromosome end for the model's {INPUT:,}-bp input"
                if left == 1 else "")
    covers = (f"all {t['peaks_listed']:,} peaks" if left == 0
              else f"{t['peaks_interpreted']:,} of the {t['peaks_listed']:,} peaks{near_end}")
    url = f"{SITE}/AtlanticSalmon/{version}/{m}/tracks/{bw.name}"

    def g(x):
        return f"{x:.2g}"

    return f"""---
title: "Salmobase - ChromBPNet {m} {version}: contribution-score track"
---

<!-- Source: salmo-chrombpnet ({REPO_URL}), salmobase/AtlanticSalmon/{version}/{m}/tracks/README.md,
     written by scripts/salmobase_readmes.py and sent here by scripts/08_salmobase_readme.sh. -->

> How much each base of the {m} ChromBPNet model's training peaks contributes to its predicted ATAC-seq accessibility
> in {what}, on Atlantic salmon Ssal_v3.1: a bigWig track for genome browsers. Free for noncommercial use.

**Trust:** {trust(rel / 'MODEL_CARD.md')} The [model card](../) says what was tested and where the model is weak: read
it before using the track.

## Files

| File | Size | Contents |
|---|---|---|
| [`{bw.name}`]({bw.name}) | {mb(bw)} | one value per base of the model's training peaks, on chromosomes `1`-`29` |
| [`{bw.name}.sha256`]({bw.name}.sha256) | | its checksum: `sha256sum -c {bw.name}.sha256` |

## Reading the track

- A base's value is its contribution to the model's predicted read count around the peak (in log units): above zero
  the base raises the predicted accessibility, below zero it lowers it, each against dinucleotide-shuffled versions of
  the same sequence.
- Bases that matter come in short runs: a transcription factor motif the model uses shows as a run of high values.
  The model folder's `motifs_fold4.txt` lists the motifs TF-MoDISco found in the model.
- It covers the model's training peaks, {INPUT:,} bp around each summit: {covers}.
  Elsewhere it has no value. Where two peaks' windows overlap, each base takes the value from the nearer summit's
  window, as ChromBPNet's own bigWig writer does.
- It shows which bases of the reference genome matter, not what another allele would do: an allele that creates a
  motif doesn't show. Each SNP's predicted effect is in `scores/`, in the [model folder](../).
- The values are small:

  | Min | 0.1% | 1% | 50% | 99% | 99.9% | 99.99% | Max |
  |---|---|---|---|---|---|---|---|
  | {g(q['Min'])} | {g(q['.1%'])} | {g(q['1%'])} | {g(q['50%'])} | {g(q['99%'])} | {g(q['99.9%'])} | {g(q['99.99%'])} | {g(q['Max'])} |

## Use

- **IGV**, with Ssal_v3.1 loaded (chromosomes named `1`-`29`, as in Ensembl and the AQUA-FAANG tracks on salmobase):
  File > Load from URL, `{url}`.
- **Python**, after downloading it, with [pyBigWig](https://github.com/deeptools/pyBigWig):

```python
import pyBigWig
bw = pyBigWig.open("{bw.name}")
bw.values("25", 28950000, 28951000)  # one value per base; nan where the track has none
```

## How it was made

- **Scores:** ChromBPNet's DeepSHAP interpretation (`chrombpnet.evaluation.interpret.interpret`, the first step of
  `chrombpnet contribs_bw`, with its defaults: 20 dinucleotide shuffles of each sequence as the reference) of the
  counts head of each fold's bias-free model (`folds/fold_<k>/chrombpnet_nobias.h5` in the [model folder](../)). Each
  peak was scored by the fold model that never saw its chromosome. A base's value is the score of the genome's base
  there (the scores times the one-hot sequence, summed over the four bases), as ChromBPNet's
  `importance_hdf5_to_bigwig` makes it.
- **Run:** on Orion, NMBU's computing cluster, in December 2026, by salmo-chrombpnet's `scripts/19_contrib_tasks.sh`,
  `19_contrib_array.sbatch` and `20_contrib_merge.sbatch` (its bigWig writer was checked base for base against
  ChromBPNet's own on one chunk of 10,000 peaks).

## Licence and citation

- The track, like the models: copyright Norwegian University of Life Sciences (NMBU),
  [PolyForm Noncommercial 1.0.0](../LICENSE). Free for research, teaching and other noncommercial use; commercial use
  needs NMBU's permission.
- Please cite ChromBPNet, AQUA-FAANG and salmo-chrombpnet, as the
  [ChromBPNet README](../../../../README.html#licence-and-citation) lists them.
"""


def release_readme(version, release, rows, n_scored, tracks):
    has_tracks = bool(tracks)
    table = "\n".join(
        f"| [{m}]({m}/) | {MODELS[m][1]} | [`chrombpnet_{key}`]({m}/scores/) "
        f"({mb(tsv)} TSV, {mb(pq)} Parquet) | {s['in_peak']:,} |"
        + ((f" [`{tracks[m].name}`]({m}/tracks/) ({mb(tracks[m])}) |" if m in tracks else " - |") if has_tracks else "")
        for m, key, s, tsv, pq in rows)
    track_head = (" Contribution-score track |", "---|") if has_tracks else ("", "")
    track_intro = " and a contribution-score track of its peaks" if has_tracks else ""
    track_folder = ", `tracks/` (the contribution-score track)" if has_tracks else ""
    track_section = """
## The contribution-score tracks

Each `tracks/` folder holds a bigWig for genome browsers: how much each base of the model's training peaks contributes
to its predicted accessibility (ChromBPNet's DeepSHAP scores of the counts head, each peak scored by the fold model that
never saw its chromosome). It shows which bases of the reference genome matter, not what another allele would do. Each
`tracks/` folder's page describes it.
""" if has_tracks else ""
    return f"""---
title: "Salmobase - ChromBPNet models of Atlantic salmon, release {version}"
---

<!-- Source: salmo-chrombpnet ({REPO_URL}), salmobase/AtlanticSalmon/{version}/README.md,
     written by scripts/salmobase_readmes.py and sent here by scripts/08_salmobase_readme.sh. -->

> Release {version} (November-December 2026): 14 ChromBPNet models of AQUA-FAANG ATAC-seq on the Ssal_v3.1 genome. Each
> folder holds one model: its five fold models, a scorer for your own SNPs, and its predicted effects of
> {n_scored:,} SNPs{track_intro}. What the models are and how they were made: the [ChromBPNet README](../../README.html).

**Code and documentation: <{REPO_URL}>**

| Model | Trained on (AQUA-FAANG ATAC-seq) | SNP scores | SNPs in the model's own peaks |{track_head[0]}
|---|---|---|---|{track_head[1]}
{table}

## In each folder

- The folder's page shows its model card, `MODEL_CARD.md`: the data, training, quality, benchmark, how far to trust
  the model, how to use it, and its licence. Start there.
- `folds/` (the five Keras models), `scorer/` (ONNX copies and the scorer of your own SNPs), `scores/` (the SNP
  scores){track_folder}, `benchmark/`, `training_peaks.narrowPeak.gz`, `qc.tsv`, `motifs_fold4.txt`, `LICENSE`.
- `SHA256SUMS`: every file's checksum (`sha256sum -c SHA256SUMS` in a downloaded copy).

## The SNP scores

Every model scores the same {n_scored:,} SNPs, in the same order: the SNPs of salmo-snp release `{release}` that lie
inside a training peak of at least one of the 14 models. `chrombpnet_<key>.tsv.gz` has, for each SNP, `chrom pos ref
alt` and five scores from the mean of the five fold models: `score` (\\|logFC\\|), `effect` (logFC: above zero the alt
allele is predicted more accessible), `percentile` (among 100,000 random public SNPs), and `pvalue` and `jsd_pvalue`
(empirical p-values against dinucleotide-shuffled variants). `chrombpnet_<key>.parquet` adds each fold model's values,
the held-out fold's, and whether the SNP lies in the model's own peaks. Each `scores/` folder's page describes them.
{track_section}
## Download

- A file: its link, or `curl -O` with it. Check it with its `.sha256` file, or with the folder's `SHA256SUMS`.
- A model's scorer files only: `scripts/predict_download.sh <Model>` from the [GitHub repository]({REPO_URL}).
"""


def main(repo, results, version, public_dir, release, tracks_dir="tracks"):
    repo, results = Path(repo), Path(results)
    pub = results / public_dir / version
    m_check = re.search(r"^SNPs: (\d+)", (pub / "lists" / "check.txt").read_text(), re.M)
    if not m_check:
        raise SystemExit(f"no 'SNPs:' line in {pub / 'lists' / 'check.txt'}")
    n_release = int(m_check.group(1))
    order = [line.split("\t")[0] for line in (repo / "models.tsv").read_text().splitlines()[1:] if line.strip()]
    if set(order) != set(MODELS):
        raise SystemExit(f"models.tsv's models differ from this script's: {sorted(set(order) ^ set(MODELS))}")
    summaries = {}
    for p in sorted((pub / "scores").glob("chrombpnet_*.summary.json")):
        s = json.loads(p.read_text())
        summaries[s["model"]] = s
    missing = near_start(pub / "lists")
    rows, tracks = [], {}
    for m in order:
        if m not in summaries:
            raise SystemExit(f"no summary of {m} in {pub / 'scores'}")
        s, key = summaries[m], summaries[m]["key"]
        if s["snps_listed"] - s["snps_scored"] != len(missing):
            raise SystemExit(f"{m}: {s['snps_listed'] - s['snps_scored']} SNPs not scored, but {len(missing)} lie "
                             f"within {INPUT // 2} bp of a chromosome's start")
        rel = results / "release" / version / m
        tsv, pq = rel / "scores" / f"chrombpnet_{key}.tsv.gz", rel / "scores" / f"chrombpnet_{key}.parquet"
        out = repo / "salmobase" / "AtlanticSalmon" / version / m / "scores" / "README.md"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(scores_readme(m, key, version, release, n_release, s, rel, missing))
        print(f"{out.relative_to(repo)}: {s['snps_scored']:,} SNPs, {s['in_peak']:,} in its peaks")
        rows.append((m, key, s, tsv, pq))
        bw = rel / "tracks" / f"chrombpnet_{key}.contrib_counts.bw"
        if bw.is_file():
            summ = results / tracks_dir / version / m / f"{bw.name}.summary.json"
            if not summ.is_file():
                raise SystemExit(f"{m}: {bw} is in the release but {summ} is missing")
            t = json.loads(summ.read_text())
            out = repo / "salmobase" / "AtlanticSalmon" / version / m / "tracks" / "README.md"
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(tracks_readme(m, version, t, bw, rel))
            print(f"{out.relative_to(repo)}: {t['peaks_interpreted']:,} peaks, {mb(bw)}")
            tracks[m] = bw
    n_scored = {s["snps_scored"] for _, _, s, _, _ in rows}
    if len(n_scored) != 1:
        raise SystemExit(f"the models scored different numbers of SNPs: {sorted(n_scored)}")
    out = repo / "salmobase" / "AtlanticSalmon" / version / "README.md"
    out.write_text(release_readme(version, release, rows, n_scored.pop(), tracks))
    print(f"{out.relative_to(repo)}: {len(rows)} models, {len(tracks)} with a track")
    return 0


if __name__ == "__main__":
    if len(sys.argv) not in (6, 7):
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))

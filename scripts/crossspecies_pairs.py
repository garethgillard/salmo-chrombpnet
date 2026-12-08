"""The cross-species pilot's copy pairs (scripts/22_crossspecies_pairs.sbatch; reports/step15_crossspecies.md).

Usage (the image's Python):
  python crossspecies_pairs.py <comparison table> <tissues, e.g. Liver,Brain> <folds.tsv> <salmon chrom.sizes>
         <trout chrom.sizes> <LORe regions> <out dir>

AQUA-FAANG's comparison table (crossspecies.comparison) anchors each salmon ATAC peak (copy Ssal_A) on its whole-genome
alignment block, with the aligned stretch of its rainbow trout ortholog (Omyk_A), its salmon Ss4R homeolog (Ssal_B)
and that homeolog's trout ortholog (Omyk_B) where they exist, and for each copy the ATAC peak it overlaps (if any)
with the conditions that peak was called in (0/1; NA when the copy has no peak). A copy is open in a tissue when its
peak was called in any of the tissue's four BodyMap conditions (immature and mature, female and male).

Each copy gets one 2,114-bp window (ChromBPNet's input length) centred on the middle of its aligned stretch, so that
both copies of a pair are placed the same way whether or not they have a peak. Each window is scored by one fold
model, the one that held the salmon chromosome out of training: a salmon copy's own chromosome; a trout copy's salmon
ortholog's (Omyk_A: Ssal_A; Omyk_B: Ssal_B, or Ssal_A when the block has no Ssal_B, marked in fold_from).

Pairs, one per block and type where both copies exist:
  ortholog_A        Ssal_A - Omyk_A  salmon peak and its trout ortholog
  ortholog_B        Ssal_B - Omyk_B  the homeolog and its trout ortholog
  homeolog_salmon   Ssal_A - Ssal_B  the two salmon Ss4R copies (same nucleus: trans factors controlled)
  homeolog_trout    Omyk_A - Omyk_B  the two trout copies (likewise)
A pair is discordant in a tissue when one copy is open there and the other is not.

Writes to <out dir>: windows.tsv.gz (one row per copy), pairs.tsv.gz (one row per pair), summary.json.
Windows that run off a chromosome end are kept but marked (in_bounds 0); scripts/crossspecies_predict.py scores the
windows of pairs discordant in any of the tissues (needed 1).
"""
import json
import os
import re
import sys

import numpy as np
import pandas as pd

FLANK = 1057  # ChromBPNet's input length 2,114 / 2
COPIES = ["Ssal_A", "Omyk_A", "Ssal_B", "Omyk_B"]
PAIRS = [("ortholog_A", "Ssal_A", "Omyk_A"), ("ortholog_B", "Ssal_B", "Omyk_B"),
         ("homeolog_salmon", "Ssal_A", "Ssal_B"), ("homeolog_trout", "Omyk_A", "Omyk_B")]
NAME = re.compile(r"^(Ssal|Omyk)0*([0-9]+|Y)$")


def chrom_name(x):
    m = NAME.match(x)
    if not m:
        raise SystemExit(f"unexpected chromosome name {x!r} in the comparison table")
    return "chr" + m.group(2)


def read_sizes(path):
    return dict(pd.read_csv(path, sep="\t", header=None, names=["c", "n"]).itertuples(index=False))


def main():
    table, tissues, folds_path, salmon_sizes, trout_sizes, lore_path, out = sys.argv[1:8]
    tissues = tissues.split(",")
    os.makedirs(out, exist_ok=True)

    t = pd.read_csv(table, sep=r"\s+", na_values=["NA"], low_memory=False)
    cols = {}
    for tis in tissues:
        cols[tis] = [c for c in t.columns if c.startswith(tis.lower() + "_")]
        if len(cols[tis]) != 4:
            raise SystemExit(f"{tis}: expected 4 condition columns in the table, found {cols[tis]}")
    if set(t["species"]) - set(COPIES):
        raise SystemExit(f"unexpected copies: {set(t['species']) - set(COPIES)}")
    if t.duplicated(["Origin", "species"]).any():
        raise SystemExit("a block has two rows of one copy")

    folds = pd.read_csv(folds_path, sep="\t")
    fold_of = {c: int(k) for k, test in zip(folds["fold"], folds["test"]) for c in test.split(",")}
    sizes = {"salmon": read_sizes(salmon_sizes), "trout": read_sizes(trout_sizes)}
    lore = pd.read_csv(lore_path, sep="\t", dtype={"chrom": str})

    w = pd.DataFrame({
        "block": t["Origin"].str.replace(r"\.maf$", "", regex=True),
        "copy": t["species"],
        "genome": np.where(t["species"].str.startswith("Ssal"), "salmon", "trout"),
        "chrom": t["chromosome.x"].map(chrom_name),
        "seg_start": t["start.x"].astype(np.int64),
        "seg_end": t["end.x"].astype(np.int64),
        "seg_aligned": t["size"],  # the table's size, range and prop of the copy's aligned stretch
        "seg_range": t["range"],
        "seg_prop": t["prop"],
        "peak": t["atac_loc"].fillna(""),
    })
    for tis in tissues:
        w["open_" + tis] = (t[cols[tis]].fillna(0).to_numpy() == 1).any(axis=1).astype(int)
    w["any_peak"] = t["atac_loc"].notna().astype(int)
    mid = (w["seg_start"] + w["seg_end"]) // 2
    w["start"] = mid - FLANK
    w["end"] = mid + FLANK
    size = np.array([sizes[g].get(c, -1) for g, c in zip(w["genome"], w["chrom"])])
    if (size < 0).any():
        bad = sorted(set(w.loc[size < 0, "chrom"] + " (" + w.loc[size < 0, "genome"] + ")"))
        raise SystemExit(f"chromosomes not in the chrom.sizes: {bad}")
    w["in_bounds"] = ((w["start"] >= 0) & (w["end"] <= size)).astype(int)

    # folds: the salmon chromosome each window's model must not have seen
    salmon_chrom = {c: w.loc[w["copy"] == c].set_index("block")["chrom"] for c in ("Ssal_A", "Ssal_B")}
    if salmon_chrom["Ssal_A"].size != w["block"].nunique():
        raise SystemExit("a block has no Ssal_A row")
    fold_from = w["copy"].map({"Ssal_A": "Ssal_A", "Omyk_A": "Ssal_A", "Ssal_B": "Ssal_B", "Omyk_B": "Ssal_B"})
    no_b = (w["copy"] == "Omyk_B") & ~w["block"].isin(salmon_chrom["Ssal_B"].index)
    fold_from[no_b] = "Ssal_A"
    w["fold_from"] = fold_from
    w["fold_chrom"] = np.where(w["fold_from"] == "Ssal_A", w["block"].map(salmon_chrom["Ssal_A"]),
                               w["block"].map(salmon_chrom["Ssal_B"]))
    w["fold"] = w["fold_chrom"].map(fold_of)
    if w["fold"].isna().any():
        raise SystemExit(f"salmon chromosomes in no fold: {sorted(set(w.loc[w['fold'].isna(), 'fold_chrom']))}")
    w["fold"] = w["fold"].astype(int)

    # LORe (salmo-snp's lore.tsv): the block's salmon copies' middles in a LORe region
    w["lore"] = 0
    sal = w["genome"] == "salmon"
    m = mid[sal].to_numpy()
    c = w.loc[sal, "chrom"].str.replace("chr", "", regex=False).to_numpy()
    hit = np.zeros(m.size, dtype=bool)
    for r in lore.itertuples(index=False):
        hit |= (c == r.chrom) & (m >= r.start) & (m <= r.end)
    w.loc[sal, "lore"] = hit.astype(int)
    lore_blocks = set(w.loc[w["lore"] == 1, "block"])
    w["block_lore"] = w["block"].isin(lore_blocks).astype(int)
    w.insert(0, "window", np.arange(len(w)))

    # pairs
    by = {cp: w.loc[w["copy"] == cp].set_index("block") for cp in COPIES}
    rows = []
    for name, c1, c2 in PAIRS:
        a, b = by[c1], by[c2]
        common = a.index.intersection(b.index)
        a, b = a.loc[common], b.loc[common]
        p = pd.DataFrame({"block": common, "type": name, "copy1": c1, "copy2": c2,
                          "w1": a["window"].to_numpy(), "w2": b["window"].to_numpy(),
                          "fold1": a["fold"].to_numpy(), "fold2": b["fold"].to_numpy(),
                          "in_bounds": (a["in_bounds"].to_numpy() & b["in_bounds"].to_numpy()),
                          "lore": a["block_lore"].to_numpy()})
        for tis in tissues:
            p["open1_" + tis] = a["open_" + tis].to_numpy()
            p["open2_" + tis] = b["open_" + tis].to_numpy()
            p["discordant_" + tis] = ((p["open1_" + tis] != p["open2_" + tis]) & (p["in_bounds"] == 1)).astype(int)
        rows.append(p)
    pairs = pd.concat(rows, ignore_index=True)
    disc = pairs[[f"discordant_{tis}" for tis in tissues]].any(axis=1)
    needed = set(pairs.loc[disc, "w1"]) | set(pairs.loc[disc, "w2"])
    w["needed"] = w["window"].isin(needed).astype(int)

    w.to_csv(os.path.join(out, "windows.tsv.gz"), sep="\t", index=False)
    pairs.to_csv(os.path.join(out, "pairs.tsv.gz"), sep="\t", index=False)
    summary = {
        "table": table, "tissues": tissues, "condition_columns": cols,
        "blocks": int(w["block"].nunique()), "windows": int(len(w)),
        "copies": {cp: int((w["copy"] == cp).sum()) for cp in COPIES},
        "open": {tis: {cp: int(w.loc[w["copy"] == cp, "open_" + tis].sum()) for cp in COPIES} for tis in tissues},
        "windows_off_chromosome_end": int((w["in_bounds"] == 0).sum()),
        "omyk_b_fold_from_ssal_a": int(no_b.sum()),
        "lore_blocks": len(lore_blocks),
        "pairs": {name: {"all": int((pairs["type"] == name).sum()),
                         **{f"discordant_{tis}": int(pairs.loc[pairs["type"] == name, f"discordant_{tis}"].sum())
                            for tis in tissues}} for name, _, _ in PAIRS},
        "windows_needed": int(len(needed)),
        "windows_needed_by_genome": {g: int(((w["needed"] == 1) & (w["genome"] == g)).sum())
                                     for g in ("salmon", "trout")},
    }
    with open(os.path.join(out, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

"""One model's contribution-score track from its chunks (scripts/20_contrib_merge.sbatch; AGENTS.md, hand-back item 7).

Usage (the image's Python): python contrib_merge.py <task file> <model> <chrom.sizes> <out bigWig> [<check dir>]

For each of the model's tasks in the task file (scripts/19_contrib_tasks.sh) it reads
<prefix>.interpreted_regions.bed and <prefix>.counts_scores.h5 ('projected_shap/seq', N x 4 x 2114: each base's
contribution times the one-hot reference) and sums over the four bases, as ChromBPNet's importance_hdf5_to_bigwig
does. All of the model's regions are then written together, with ChromBPNet's rule for overlaps (bigwig_helper.
write_bigwig: in sorted order, a region ends half-way between its summit and the next overlapping region's summit),
as fixed-step entries rather than one interval per base (the same values, a smaller file). Unlike ChromBPNet's
writer, the end never moves backwards when three or more regions overlap closely (it would write a position twice).
Chromosomes are named as in Ensembl and the AQUA-FAANG trackhub (1-29, the "chr" prefix dropped).

With <check dir>: the first chunk alone is written both ways, with ChromBPNet's own write_bigwig and with this one,
and every position compared; it stops unless they agree.

Prints, and writes next to the bigWig as <out>.summary.json: the tasks, the peaks listed and interpreted (a peak whose
2,114-bp window runs off its chromosome is not), the bases written, ChromBPNet's quantiles of the written values.
"""
import json
import os
import sys

import deepdish
import numpy as np
import pandas as pd
import pyBigWig

import chrombpnet.evaluation.make_bigwigs.bigwig_helper as bigwig_helper

PREFIX = "chr"


def load_chunk(prefix):
    reg = bigwig_helper.get_regions(prefix + ".interpreted_regions.bed", 2114)
    d = deepdish.io.load(prefix + ".counts_scores.h5", "/projected_shap/seq")
    assert d.shape[0] == len(reg), (prefix, d.shape, len(reg))
    assert d.shape[2] == 2114, (prefix, d.shape)
    return reg, d.sum(1, dtype=np.float32)


def strip(name):
    return name[len(PREFIX):] if name.startswith(PREFIX) else name


def write_track(data, regions, gs, out):
    """ChromBPNet's write_bigwig rule, fixed-step entries; returns the written values (for quantiles)."""
    idx = {c: i for i, (c, _) in enumerate(gs)}
    order = sorted(range(len(regions)), key=lambda x: (idx[regions[x][0]], regions[x][1]))
    bw = pyBigWig.open(out, "w")
    bw.addHeader(gs)
    written = []
    cur_chr, cur_end = None, 0
    for j, i in enumerate(order):
        c, s, e, mid = regions[i]
        if c != cur_chr:
            cur_chr, cur_end = c, 0
        if cur_end < s:
            cur_end = s
        nxt_end = e
        if j + 1 < len(order):
            nc, ns, _, nmid = regions[order[j + 1]]
            if nc == c and ns < e:
                nxt_end = (mid + nmid) // 2
        if nxt_end > cur_end:
            vals = np.asarray(data[i][cur_end - s:nxt_end - s], dtype=np.float32)
            bw.addEntries(c, int(cur_end), values=vals.astype(np.float64).tolist(), span=1, step=1)
            written.append(vals)
            cur_end = nxt_end
    bw.close()
    return np.concatenate(written) if written else np.zeros(0, np.float32)


def quantiles(v):
    q = {"Min": float(v.min()), "Max": float(v.max())}
    for name, p in ((".1%", 0.001), ("1%", 0.01), ("50%", 0.5), ("99%", 0.99), ("99.9%", 0.999),
                    ("99.95%", 0.9995), ("99.99%", 0.9999)):
        q[name] = float(np.quantile(v, p))
    return q


def check_writer(prefix, gs_chr, check_dir):
    """The first chunk alone, ChromBPNet's writer against write_track, position by position."""
    os.makedirs(check_dir, exist_ok=True)
    reg, d = load_chunk(prefix)
    a = os.path.join(check_dir, "chrombpnet_writer.bw")
    b = os.path.join(check_dir, "this_writer.bw")
    bigwig_helper.write_bigwig(d, reg, gs_chr, a)
    write_track(d, reg, gs_chr, b)
    A, B = pyBigWig.open(a), pyBigWig.open(b)
    n = diff = 0
    for c, size in gs_chr:
        ia = A.intervals(c) or []
        va = {s: v for s, e, v in ia for _ in [0] if e - s == 1}
        assert len(va) == len(ia), "ChromBPNet's writer wrote a multi-base interval"
        ib = B.intervals(c) or []
        vb = {}
        for s, e, v in ib:
            for p in range(s, e):
                vb[p] = v
        assert set(va) == set(vb), f"{c}: written positions differ ({len(va)} against {len(vb)})"
        for p, v in va.items():
            n += 1
            diff += abs(v - vb[p]) > 1e-6
    A.close()
    B.close()
    print(f"writer check on {os.path.basename(prefix)}: {n} positions, {diff} differ")
    if diff:
        sys.exit("FAIL: the writers differ")
    return n


def main():
    tasks_path, model, sizes_path, out = sys.argv[1:5]
    check_dir = sys.argv[5] if len(sys.argv) > 5 else None
    tasks = pd.read_csv(tasks_path, sep="\t", header=None, names=["model", "fold", "regions", "prefix"])
    tasks = tasks[tasks["model"] == model]
    if tasks.empty:
        sys.exit(f"no tasks of {model} in {tasks_path}")
    missing = [p for p in tasks["prefix"] if not os.path.exists(p + ".done")]
    if missing:
        sys.exit(f"{len(missing)} of {len(tasks)} tasks not done, e.g. {missing[0]}")
    gs_chr = bigwig_helper.read_chrom_sizes(sizes_path)
    summary = {"model": model, "tasks": int(len(tasks))}
    if check_dir:
        summary["writer_check_positions"] = check_writer(tasks["prefix"].iloc[0], gs_chr, check_dir)
    regions, data = [], []
    listed = 0
    for _, t in tasks.iterrows():
        listed += sum(1 for _ in open(t["regions"]))
        reg, d = load_chunk(t["prefix"])
        regions += [[strip(r[0]), r[1], r[2], r[3]] for r in reg]
        data.append(d)
    data = np.concatenate(data)
    gs = [(strip(c), s) for c, s in gs_chr]
    tmp = out + ".part"
    vals = write_track(data, regions, gs, tmp)
    os.replace(tmp, out)
    summary.update({"peaks_listed": listed, "peaks_interpreted": len(regions),
                    "peaks_not_interpreted": listed - len(regions), "bases_written": int(vals.size),
                    "chromosomes": sorted({r[0] for r in regions}, key=lambda c: [x[0] for x in gs].index(c)),
                    "quantiles": quantiles(vals), "bigwig": out, "bytes": os.path.getsize(out)})
    with open(out + ".summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "chromosomes"}, indent=1))


if __name__ == "__main__":
    main()

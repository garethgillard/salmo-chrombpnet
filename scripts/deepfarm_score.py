"""Step 4, DeepFARM baseline: score SNPs with DeepFARM's pretrained salmon model, the way DeepFARM does.

DeepFARM (Nguyen DT et al., bioRxiv 2025, doi:10.1101/2025.02.21.639224) is a DanQ model. It reads 1,000 bp of
sequence and gives, for each of 301 tracks, the probability that the central 200 bp is in a peak. 48 tracks are
ATAC-seq (gill, gonad, liver and muscle; immature and mature females and males; one track per fish) and the rest are
ChIP-seq. Its variant scoring, reimplemented here from its bin/predict_impact_vcf.py (commit in config.yaml):
  - 1,000 bp of Ssal_v3.1 starting 500 bp before the SNP, so the SNP is the 501st base; the alt sequence swaps it;
  - one-hot A, C, G, T, with N all zero; the forward strand only;
  - the score is the difference between the two alleles' predicted probabilities, per track.
Sign: here delta = P(alt) - P(ref), so a positive delta means the alt allele is predicted to be more accessible, the
same sense as ChromBPNet's logFC (allele2 - allele1). DeepFARM's own script reports P(ref) - P(alt).

Score mode writes <out>.tsv.gz with one row per SNP of the list:
  variant_id, chrom, pos, ref, alt, ref_ok (the genome has the ref base and the window is complete);
  d_<condition>: mean delta over the condition's ATAC tracks (its fish), for each ATAC condition;
  d_liver: mean delta over all liver ATAC tracks; p_ref_liver, p_alt_liver: their mean probabilities;
  max_abs_d_atac, max_abs_d_all: the largest |delta| over the ATAC tracks and over all 301 tracks;
  deepfarm_max_score, deepfarm_mean_score, deepfarm_sum_score: DeepFARM's own summaries of P(ref) - P(alt);
and <out>.delta.npy, the float16 matrix of delta (SNPs x tracks, rows as in the table, columns as in the column file).

Check mode compares windows centred on peak summits with random windows at least 1 kb from any peak of the same file,
on one chromosome, and writes the AUROC of each liver ATAC track. A wrong base order or window would pull it towards
0.5. On DeepFARM's test chromosome (25) it can be set against the test AUROC DeepFARM reports for the same tracks.

Usage (ChromBPNet image, isolated mode):
  python -I deepfarm_score.py score <model.h5> <colnames.txt> <genome.fa> <variants.tsv> <out prefix>
  python -I deepfarm_score.py check <model.h5> <colnames.txt> <genome.fa> <peaks.narrowPeak> <chrom> <n> <out.tsv>
                                    [<DeepFARM eval csv>]
"""
import bisect
import gzip
import sys
import time

import numpy as np
import pyfaidx
import tensorflow as tf

HALF = 500  # DeepFARM's delta: 1,000-bp windows, the SNP at 0-based index 500

LOOKUP = np.zeros((256, 4), dtype=np.float32)
for i, base in enumerate("ACGT"):
    LOOKUP[ord(base), i] = 1
    LOOKUP[ord(base.lower()), i] = 1


def one_hot(seqs):
    codes = np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(len(seqs), -1)
    return LOOKUP[codes]


def read_columns(path):
    """Track names such as ATAC_Liver_Immature_Female_R1.bed -> (assay, condition, replicate)."""
    names = [line.strip() for line in open(path) if line.strip()]
    parsed = []
    for n in names:
        parts = n.removesuffix(".bed").split("_")
        parsed.append((parts[0], "_".join(parts[1:-1]), parts[-1]))
    return names, parsed


def auc(pos, neg):
    """P(a positive scores above a negative) + 0.5 P(tie), from ranks."""
    from scipy.stats import rankdata
    r = rankdata(np.concatenate([pos, neg]))
    return (r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def score(model, names, parsed, genome, variants, out):
    rows = [line.rstrip("\n").split("\t") for line in open(variants) if line.strip()]
    print(f"{len(rows)} SNPs from {variants}", flush=True)
    atac = [i for i, p in enumerate(parsed) if p[0] == "ATAC"]
    conditions = sorted({parsed[i][1] for i in atac})
    by_cond = {c: [i for i in atac if parsed[i][1] == c] for c in conditions}
    liver = [i for i in atac if parsed[i][1].startswith("Liver")]
    delta = np.full((len(rows), len(names)), np.nan, dtype=np.float32)
    p_ref_liver = np.full(len(rows), np.nan, dtype=np.float32)
    p_alt_liver = np.full(len(rows), np.nan, dtype=np.float32)
    ok = np.zeros(len(rows), dtype=bool)
    t0, block = time.time(), 4096
    for s in range(0, len(rows), block):
        refs, alts, idx = [], [], []
        for k in range(s, min(s + block, len(rows))):
            chrom, pos, ref, alt = rows[k][0], int(rows[k][1]), rows[k][2].upper(), rows[k][3].upper()
            if len(ref) != 1 or len(alt) != 1 or pos - 1 - HALF < 0 or pos - 1 + HALF > len(genome[chrom]):
                continue
            seq = genome[chrom][pos - 1 - HALF:pos - 1 + HALF].upper()
            if len(seq) != 2 * HALF or seq[HALF] != ref:
                continue
            refs.append(seq)
            alts.append(seq[:HALF] + alt + seq[HALF + 1:])
            idx.append(k)
        if not idx:
            continue
        pred = model.predict(one_hot(refs + alts), batch_size=512, verbose=0)
        p_ref, p_alt = pred[:len(idx)], pred[len(idx):]
        delta[idx] = p_alt - p_ref
        p_ref_liver[idx] = p_ref[:, liver].mean(axis=1)
        p_alt_liver[idx] = p_alt[:, liver].mean(axis=1)
        ok[idx] = True
        done = min(s + block, len(rows))
        print(f"{done} SNPs, {time.time() - t0:.0f} s ({1000 * (time.time() - t0) / done:.2f} ms per SNP)", flush=True)
    elapsed = time.time() - t0
    print(f"scored {ok.sum()} of {len(rows)} SNPs in {elapsed:.0f} s, {1000 * elapsed / max(1, ok.sum()):.2f} ms per SNP "
          f"(both alleles); {len(rows) - ok.sum()} skipped (ref base differs, not a SNV, or too near a chromosome end)")
    cols = ["variant_id", "chrom", "pos", "ref", "alt", "ref_ok"] + [f"d_{c}" for c in conditions] + \
        ["d_liver", "p_ref_liver", "p_alt_liver", "max_abs_d_atac", "max_abs_d_all",
         "deepfarm_max_score", "deepfarm_mean_score", "deepfarm_sum_score"]
    with np.errstate(invalid="ignore"), gzip.open(f"{out}.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for k, r in enumerate(rows):
            d = delta[k]
            if ok[k]:
                vals = [d[by_cond[c]].mean() for c in conditions] + [d[liver].mean(), p_ref_liver[k], p_alt_liver[k],
                        np.abs(d[atac]).max(), np.abs(d).max(), (-d).max(), (-d).mean(), (-d).sum()]
                vals = [f"{v:.6g}" for v in vals]
            else:
                vals = [""] * (len(cols) - 6)
            fh.write("\t".join([r[4], r[0].removeprefix("chr"), r[1], r[2], r[3], str(int(ok[k]))] + vals) + "\n")
    np.save(f"{out}.delta.npy", delta.astype(np.float16))
    print(f"wrote {out}.tsv.gz and {out}.delta.npy")


def check(model, names, parsed, genome, peaks, chrom, n, out, eval_csv=None):
    rng = np.random.default_rng(1)
    iv, summits = [], []
    for line in open(peaks):
        f = line.split("\t")
        if f[0] == chrom:
            iv.append((int(f[1]), int(f[2])))
            summits.append(int(f[1]) + int(f[9]))
    iv.sort()
    starts = [a for a, _ in iv]
    size = len(genome[chrom])

    def near_peak(x):
        j = bisect.bisect_right(starts, x + 1000)
        return any(b > x - 1000 for _, b in iv[max(0, j - 50):j])

    pos = [x for x in rng.choice(summits, size=min(n, len(summits)), replace=False) if HALF <= x <= size - HALF]
    neg = []
    while len(neg) < len(pos):
        x = int(rng.integers(HALF, size - HALF))
        if not near_peak(x):
            seq = genome[chrom][x - HALF:x + HALF].upper()
            if seq.count("N") < 100:
                neg.append(x)
    seqs = [genome[chrom][x - HALF:x + HALF].upper() for x in pos + neg]
    pred = model.predict(one_hot(seqs), batch_size=512, verbose=0)
    reported = None
    if eval_csv:
        lines = [line.strip().split(",") for line in open(eval_csv) if line.strip()][1:]
        reported = [float(a) for a, _ in lines] if len(lines) == len(names) else None
    print(f"{len(pos)} summits of {peaks} on {chrom} against {len(neg)} random windows at least 1 kb from its peaks")
    with open(out, "w") as fh:
        fh.write("track\tauroc_here\tauroc_reported_by_deepfarm\n")
        for i, (assay, cond, rep) in enumerate(parsed):
            if assay == "ATAC" and cond.startswith("Liver"):
                a = auc(pred[:len(pos), i], pred[len(pos):, i])
                rep_auc = f"{reported[i]:.4f}" if reported else ""
                fh.write(f"{names[i]}\t{a:.4f}\t{rep_auc}\n")
                print(f"  {names[i]}: AUROC {a:.4f}" + (f" (DeepFARM's test AUROC {rep_auc})" if rep_auc else ""))


if __name__ == "__main__":
    mode, model_path, colnames, fasta = sys.argv[1:5]
    names, parsed = read_columns(colnames)
    model = tf.keras.models.load_model(model_path, compile=False)
    genome = pyfaidx.Fasta(fasta, as_raw=True, sequence_always_upper=True)
    print(f"TensorFlow {tf.__version__}; {len(names)} tracks, {sum(p[0] == 'ATAC' for p in parsed)} ATAC", flush=True)
    if mode == "score":
        score(model, names, parsed, genome, sys.argv[5], sys.argv[6])
    elif mode == "check":
        check(model, names, parsed, genome, sys.argv[5], sys.argv[6], int(sys.argv[7]), sys.argv[8],
              sys.argv[9] if len(sys.argv) > 9 else None)
    else:
        sys.exit(f"unknown mode {mode}")

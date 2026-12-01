#!/usr/bin/env python3
# Required Notice: Copyright 2026 Norwegian University of Life Sciences (NMBU)
# Licensed under the PolyForm Noncommercial License 1.0.0 (https://polyformproject.org/licenses/noncommercial/1.0.0),
# as are the models it runs: see the LICENSE file of the model release it comes with. Free for research, teaching and
# other noncommercial use; commercial use needs NMBU's permission.
# Its scoring rules are variant-scorer's (https://github.com/kundajelab/variant-scorer, MIT License, Copyright (c) 2022
# Kundaje Lab), reimplemented here so that the models run without TensorFlow.
"""Score your own SNPs with a released salmo-chrombpnet model: each alt allele's predicted effect on ATAC accessibility.

salmo-chrombpnet's reference scorer (NMBU), for users and for salmo-snp. It scores as variant-scorer (commit 0e1e341)
scored the models' benchmark, with the bias-free models of a release folder (salmobase.org: datafiles/datasets/
chrombpnet/AtlanticSalmon/<version>/<model>/; this script is in the release's scorer/ folder):
  - a 2,114-bp window of Ssal_v3.1 centred on the SNP, once with the ref and once with the alt allele, both strands
    averaged;
  - each SNP by the fold model that held its chromosome out of training (the default, as in the benchmark and the
    model card), or by all five folds, averaged as variant-scorer's variant_summary_across_folds.py does (--folds all);
  - logFC = log2(alt / ref predicted counts); JSD = Jensen-Shannon distance between the two predicted profiles; the
    active allele's quantile among the model's predictions over its own training peaks; |logFC| x JSD x that quantile;
  - percentiles of |logFC| and JSD among 100,000 random public SNPs scored the same way, so a score reads as "top 1%
    genome-wide" (the release's scorer/background.npz; with --folds all, scorer/background_mean.npz, the same SNPs'
    mean of five, when the release has it);
  - empirical p-values of logFC, |logFC| and JSD against each fold model's null of 1,000,000 dinucleotide-shuffled
    variants, as Marderstein, Kundu et al. 2025 made them with variant-scorer (its get_pvals: right tail for |logFC|
    and JSD, both tails for logFC; with all five folds, the geometric mean of their p-values), when the release has
    scorer/null.npz.
It runs the ONNX copies of the fold models with onnxruntime (CPU, or GPU with --gpu; needs only Python 3.9 or newer,
numpy and onnxruntime; matplotlib for the plots), or the Keras models with TensorFlow (--backend keras). Both were
checked equal to variant-scorer's scores on the release's test SNPs; --self-test repeats that check on your computer.

Input (--variants): a VCF (.vcf or .vcf.gz; one row per alt allele), or a table with a header naming chrom, pos, ref
and alt (and optionally id), or four or five columns without a header (chrom pos ref alt [id]); tab or comma
separated, gzip allowed. Positions are 1-based on Ssal_v3.1, chromosomes 1-29 (named 1, chr1 or ssa01).
Only SNPs are scored; the rest are kept, with the reason, as "not scored".
Genome (--genome): Ssal_v3.1, uncompressed, e.g. Ensembl's Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa (salmobase.org:
datafiles/genomes/AtlanticSalmon/Ssal_v3.1/sequence_Ensembl/); it is indexed on first use.

Output (--out folder): scores.tsv (one row per input variant and model), salmo-snp/ (a score file and its layers.yaml
entry, for the salmo-snp portal), variants.<model>.bed (for genome browsers), profiles.tsv.gz and plots/ (predicted
ref and alt profiles of the top variants), overview.png, README.txt (every column explained) and run.json.

Usage, from a release folder (pip install numpy onnxruntime matplotlib):
  python scorer/chrombpnet_predict.py --model . --genome <Ssal_v3.1 FASTA> --self-test
  python scorer/chrombpnet_predict.py --model . --genome <Ssal_v3.1 FASTA> --variants my_snps.vcf.gz --out my_results
Python: from chrombpnet_predict import Genome, Model, score_variants
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import platform
import re
import sys
import textwrap
import time
from pathlib import Path

import numpy as np

__version__ = "1.2.0"
CHROMS = [str(i) for i in range(1, 30)]
CHROM_SET = set(CHROMS)
BASES = "ACGT"
AQUAFAANG = ("Baudement M-O, Perojil Morata D, Gillard GB, ..., Kent MP, Lien S, Macqueen DJ. Developmental contexts "
             "of gene-regulatory evolution following whole genome duplication in salmonids. Nat Ecol Evol "
             "2026;10:1959-1981, doi:10.1038/s41559-026-03171-6")
CHROMBPNET = "Pampari A et al. ChromBPNet. bioRxiv 2024, doi:10.1101/2024.12.25.630221"
SCORE_COLUMNS = ["ref_counts", "alt_counts", "logfc", "abs_logfc", "jsd", "active_allele_quantile",
                 "abs_logfc_x_jsd_x_active_allele_quantile", "abs_logfc_percentile", "jsd_percentile",
                 "logfc_pval", "abs_logfc_pval", "jsd_pval"]
PVALS = {"logfc_pval": ("logfc", "both"), "abs_logfc_pval": ("abs_logfc", "right"), "jsd_pval": ("jsd", "right")}
COLUMNS = (["id", "chrom", "pos", "ref", "alt", "model", "fold", "scored", "note"] + SCORE_COLUMNS
           + ["in_peak", "nearest_summit_bp"])


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, file=sys.stderr, flush=True)


def canonical_chrom(name):
    """Ssal_v3.1 chromosome '1'..'29' from a name such as '1', 'chr1', 'chr01', 'ssa01' or 'Ssa01'; None otherwise."""
    c = str(name).strip()
    low = c.lower()
    for prefix in ("chr", "ssa"):
        if low.startswith(prefix):
            c = c[len(prefix):]
            break
    if not c.isdigit():
        return None
    c = str(int(c))
    return c if c in CHROM_SET else None


def open_text(path):
    if str(path) == "-":
        return sys.stdin
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


# ---------------------------------------------------------------------------------------------------------------- genome

def fai_places(path, index_dir=None):
    """Where a FASTA's .fai index may be: next to it, in index_dir (the output folder), or in the user's cache
    (named with the FASTA's size, so another FASTA of the same name doesn't take it)."""
    path = Path(path)
    cache = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "salmo-chrombpnet"
    places = [Path(str(path) + ".fai")]
    if index_dir:
        places.append(Path(index_dir) / (path.name + ".fai"))
    places.append(cache / f"{path.name}.{path.stat().st_size}.fai")
    return places


class Genome:
    """An uncompressed FASTA with a samtools .fai index (made when missing: next to it, else in the output folder or
    the user's cache)."""

    def __init__(self, path, index_dir=None):
        self.path = Path(path)
        with open(self.path, "rb") as f:
            if f.read(2) == b"\x1f\x8b":
                raise SystemExit(f"{path} is compressed: give the uncompressed FASTA (gunzip it first)")
        fai = next((f for f in fai_places(self.path, index_dir) if f.exists()), None) or make_fai(self.path, index_dir)
        self.index = {}
        with open(fai) as f:
            for line in f:
                name, length, offset, line_bases, line_width = line.rstrip("\n").split("\t")[:5]
                self.index[name] = (int(length), int(offset), int(line_bases), int(line_width))
        self.names = {}  # '1'..'29' -> the name in this FASTA
        for name in self.index:
            c = canonical_chrom(name)
            if c is not None and c not in self.names:
                self.names[c] = name
        self.fh = open(self.path, "rb")

    def length(self, chrom):
        return self.index[self.names[chrom]][0]

    def fetch(self, chrom, start, end):
        """Bases [start, end) (0-based) of chromosome chrom ('1'..'29'), upper case."""
        length, offset, line_bases, line_width = self.index[self.names[chrom]]
        if start < 0 or end > length or start > end:
            raise ValueError(f"{chrom}:{start}-{end} is outside the chromosome (length {length})")
        first = offset + (start // line_bases) * line_width + start % line_bases
        last = offset + (end // line_bases) * line_width + end % line_bases
        self.fh.seek(first)
        seq = self.fh.read(last - first).replace(b"\n", b"").replace(b"\r", b"")
        return seq.decode("ascii").upper()

    def check(self, chrom_sizes):
        """Stop unless the FASTA's chromosomes 1-29 have the model's (Ssal_v3.1's) lengths."""
        if not any(c in self.names for c in chrom_sizes):
            raise SystemExit(f"{self.path}: no chromosomes 1-29 (names 1, chr1 or ssa01 are understood)")
        wrong = [f"{c} ({self.length(c):,} bp, Ssal_v3.1 has {n:,})" for c, n in chrom_sizes.items()
                 if c in self.names and self.length(c) != n]
        if wrong:
            raise SystemExit(f"{self.path} is not Ssal_v3.1: chromosome lengths differ: {'; '.join(wrong[:5])}")


def make_fai(path, index_dir=None):
    """Write a samtools-style .fai for an uncompressed FASTA, in the first of fai_places() that can be written."""
    targets = fai_places(path, index_dir)
    log(f"indexing {path} (once; a few minutes for a whole genome)")
    rows = []
    name = None
    with open(path, "rb") as f:
        offset = 0
        for line in f:
            n = len(line)
            if line.startswith(b">"):
                if name is not None:
                    rows.append((name, length, seq_offset, line_bases, line_width))
                name = line[1:].split()[0].decode()
                length, seq_offset, line_bases, line_width, short = 0, offset + n, 0, 0, False
            elif name is not None:
                bases = len(line.rstrip(b"\r\n"))
                if line_bases == 0:
                    line_bases, line_width = bases, n
                elif short or bases > line_bases:
                    raise SystemExit(f"{path}: sequence {name} has lines of unequal length; reformat it "
                                     "(e.g. samtools faidx) first")
                short = short or bases < line_bases
                length += bases
            offset += n
    if name is not None:
        rows.append((name, length, seq_offset, line_bases, line_width))
    text = "".join(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\n" for r in rows)
    for t in targets:
        try:
            t.parent.mkdir(parents=True, exist_ok=True)
            t.write_text(text)
            return t
        except OSError:
            continue
    raise SystemExit(f"cannot write an index for {path}: make one with samtools faidx")


# -------------------------------------------------------------------------------------------------------------- variants

def read_variants(path):
    """[(chrom, pos, ref, alt, id)] as text, in input order, one row per alt allele. See the module docstring."""
    rows = []
    with open_text(path) as f:
        first = ""
        for first in f:
            if first.strip():
                break
        if not first.strip():
            return rows
        if first.startswith("##fileformat=VCF") or first.startswith("#CHROM\tPOS\tID\tREF\tALT"):
            for line in [first] + list(f):
                if line.startswith("#") or not line.strip():
                    continue
                p = line.rstrip("\r\n").split("\t")
                if len(p) < 5:
                    raise SystemExit(f"{path}: a VCF row with fewer than 5 columns: {line.strip()[:80]}")
                for alt in p[4].split(","):
                    rows.append((p[0], p[1], p[3], alt, "" if p[2] == "." else p[2]))
            return rows
        sep = "\t" if "\t" in first else ","
        head = [h.strip().strip('"').lower().lstrip("#") for h in first.rstrip("\r\n").split(sep)]
        names = {"chrom": ("chrom", "chr", "chromosome", "seqnames"), "pos": ("pos", "position", "bp"),
                 "ref": ("ref", "allele1", "ref_allele"), "alt": ("alt", "allele2", "alt_allele"),
                 "id": ("id", "variant_id", "rsid", "snp", "name", "marker")}
        col = {k: next((head.index(n) for n in v if n in head), None) for k, v in names.items()}
        if col["pos"] is not None:  # a header
            lacking = [k for k in ("chrom", "pos", "ref", "alt") if col[k] is None]
            if lacking:
                raise SystemExit(f"{path}: the header has no {', '.join(lacking)} column (names understood: "
                                 + "; ".join(f"{k}: {', '.join(v)}" for k, v in names.items()) + ")")
            lines = f
        else:
            col = {"chrom": 0, "pos": 1, "ref": 2, "alt": 3, "id": 4}
            lines = [first] + list(f)
        for line in lines:
            if not line.strip() or line.startswith("#"):
                continue
            p = [x.strip().strip('"') for x in line.rstrip("\r\n").split(sep)]
            if len(p) < 4:
                raise SystemExit(f"{path}: a row with fewer than 4 columns: {line.strip()[:80]}")
            vid = p[col["id"]] if col["id"] is not None and col["id"] < len(p) else ""
            rows.append((p[col["chrom"]], p[col["pos"]], p[col["ref"]], p[col["alt"]], vid))
    return rows


# ----------------------------------------------------------------------------------------------------------------- model

ONE_HOT = np.zeros((256, 4), dtype=np.float32)
for _i, _b in enumerate(BASES):
    ONE_HOT[ord(_b), _i] = 1
    ONE_HOT[ord(_b.lower()), _i] = 1  # anything else (N) stays all zeros, as variant-scorer's one-hot


def one_hot(seqs):
    return ONE_HOT[np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8)].reshape(len(seqs), -1, 4)


def softmax(x):
    """variant-scorer's softmax: centred on the mean, per row."""
    e = np.exp(x - x.mean(axis=1, keepdims=True))
    return e / e.sum(axis=1, keepdims=True)


def js_distance(p, q):
    """scipy.spatial.distance.jensenshannon(p, q, base=2), row by row."""
    p = p / p.sum(axis=1, keepdims=True)
    q = q / q.sum(axis=1, keepdims=True)
    m = (p + q) / 2
    with np.errstate(divide="ignore", invalid="ignore"):
        left = np.where(p > 0, p * np.log(p / m), 0.0).sum(axis=1)
        right = np.where(q > 0, q * np.log(q / m), 0.0).sum(axis=1)
    return np.sqrt(np.maximum((left + right) / np.log(2) / 2, 0))


class Model:
    """One released model: a release folder with scorer/manifest.json, its ONNX (and Keras) fold models, its training
    peaks and its reference distributions. Fold models are loaded when first needed and kept."""

    def __init__(self, folder, backend="onnx", threads=None, gpu=False):
        self.folder = Path(folder)
        manifest = self.folder / "scorer" / "manifest.json"
        if not manifest.exists():
            raise SystemExit(f"{folder}: no scorer/manifest.json; give a salmo-chrombpnet release folder with its "
                             "scorer files (release v1 from 2026-11-25 on)")
        self.manifest = m = json.loads(manifest.read_text())
        self.manifest_sha256 = sha256(manifest)
        self.name, self.version = m["model"], m["version"]
        self.input_length, self.output_length = int(m["input_length"]), int(m["output_length"])
        self.flank = self.input_length // 2
        self.chrom_sizes = {c: int(n) for c, n in m["chrom_sizes"].items()}
        self.folds = sorted(int(k) for k in m["folds"])
        self.fold_of = {c: int(k) for k, f in m["folds"].items() for c in f["test"]}
        with np.load(self.folder / m["peak_counts"]["file"]) as z:
            self.peak_counts = {int(k.split("_")[1]): np.sort(z[k].astype(np.float64)) for k in z.files}
        with np.load(self.folder / m["background"]["file"]) as z:
            self.background = {k: np.sort(z[k].astype(np.float64)) for k in z.files}
        self.background_mean = None  # the same SNPs' mean of five folds, from scorer/background_mean.npz (from 1.2.0)
        if "background_mean" in m:
            with np.load(self.folder / m["background_mean"]["file"]) as z:
                self.background_mean = {k: np.sort(z[k].astype(np.float64)) for k in z.files}
        self.null = None  # {fold: {score: sorted null scores}}, from scorer/null.npz (releases from 2026-11-30 on)
        if "null" in m:
            self.null = {}
            with np.load(self.folder / m["null"]["file"]) as z:
                for k in z.files:
                    fold, score = k.split("_", 2)[1], k.split("_", 2)[2]
                    self.null.setdefault(int(fold), {})[score] = np.sort(z[k].astype(np.float64))
        self.backend, self.gpu = backend, gpu
        self.threads = int(threads or os.environ.get("SLURM_CPUS_PER_TASK") or os.cpu_count() or 1)
        self.runners = {}
        self._peaks = None

    def runner(self, fold):
        """A function from one-hot sequences (n, 2114, 4) to (profile logits (n, 1000), log counts (n,))."""
        if fold in self.runners:
            return self.runners[fold]
        f = self.manifest["folds"][str(fold)]
        if self.backend == "onnx":
            import onnxruntime as ort
            so = ort.SessionOptions()
            so.intra_op_num_threads = self.threads
            so.inter_op_num_threads = 1
            providers = ["CPUExecutionProvider"]
            if self.gpu:
                if "CUDAExecutionProvider" not in ort.get_available_providers():
                    raise SystemExit("--gpu: this onnxruntime has no CUDA support (install onnxruntime-gpu)")
                providers.insert(0, "CUDAExecutionProvider")
            sess = ort.InferenceSession(str(self.folder / f["onnx"]), so, providers=providers)
            name = sess.get_inputs()[0].name
            shapes = [o.shape[-1] for o in sess.get_outputs()]
            i_prof, i_count = shapes.index(self.output_length), shapes.index(1)

            def run(x):
                out = sess.run(None, {name: x})
                return out[i_prof], out[i_count][:, 0]
        elif self.backend == "keras":
            import tensorflow as tf
            try:  # possible only before TensorFlow has started (the first fold model)
                if not self.gpu:
                    tf.config.set_visible_devices([], "GPU")
                tf.config.threading.set_intra_op_parallelism_threads(self.threads)
            except RuntimeError:
                pass
            net = tf.keras.models.load_model(str(self.folder / f["keras"]), compile=False)

            def run(x):
                prof, count = net.predict_on_batch(x)
                return np.asarray(prof), np.asarray(count)[:, 0]
        else:
            raise SystemExit(f"unknown backend {self.backend} (onnx or keras)")
        self.runners[fold] = run
        return run

    def peaks(self):
        """{chrom: (merged peak starts, ends, sorted summits)} of the training peaks, 0-based."""
        if self._peaks is None:
            by = {}
            with open_text(self.folder / self.manifest["peaks"]) as f:
                for line in f:
                    p = line.rstrip("\n").split("\t")
                    c = canonical_chrom(p[0])
                    if c is None:
                        continue
                    s, e = int(p[1]), int(p[2])
                    summit = s + int(p[9]) if len(p) > 9 and p[9].lstrip("-").isdigit() and int(p[9]) >= 0 \
                        else (s + e) // 2
                    by.setdefault(c, []).append((s, e, summit))
            self._peaks = {}
            for c, v in by.items():
                v.sort()
                starts, ends = [], []
                for s, e, _ in v:
                    if starts and s <= ends[-1]:
                        ends[-1] = max(ends[-1], e)
                    else:
                        starts.append(s)
                        ends.append(e)
                self._peaks[c] = (np.array(starts), np.array(ends), np.sort(np.array([x[2] for x in v])))
        return self._peaks

    def peak_context(self, chrom, pos):
        """(inside a training peak, bp to the nearest training-peak summit) of a 1-based position."""
        pk = self.peaks().get(chrom)
        if pk is None:
            return False, None
        starts, ends, summits = pk
        p0 = pos - 1
        i = np.searchsorted(starts, p0, side="right") - 1
        inside = bool(i >= 0 and p0 < ends[i])
        j = np.searchsorted(summits, p0)
        near = [abs(int(summits[k]) - p0) for k in (j - 1, j) if 0 <= k < len(summits)]
        return inside, (min(near) if near else None)

    def quantile(self, fold, counts):
        """variant-scorer's allele quantile: the share of the fold's peak predictions below the counts, at least 1/n."""
        ref = self.peak_counts[fold]
        return np.maximum(np.searchsorted(ref, counts, side="left") / len(ref), 1 / len(ref))

    def pvalue(self, fold, score, values, tail):
        """variant-scorer's get_pvals against the fold's null: right tail (null scores at least the value + 1) / (N + 1);
        left tail the same with at most; both tails twice the smaller of the two."""
        bg = self.null[fold][score]
        n = len(bg)
        right = (n - np.searchsorted(bg, values, side="left") + 1) / (n + 1)
        if tail == "right":
            return right
        left = (np.searchsorted(bg, values, side="right") + 1) / (n + 1)
        return 2 * np.minimum(left, right)

    def percentile(self, key, values, mean=False):
        """The share of the background SNPs (random public SNPs) with a lower value: their held-out scores, or with
        mean=True their mean of five folds (scorer/background_mean.npz)."""
        ref = self.background_mean[key] if mean else self.background[key]
        return np.searchsorted(ref, values, side="left") / len(ref)


def check_variant(genome, model, chrom, pos, ref, alt):
    """(chromosome '1'..'29', pos as int, None) for a SNP that can be scored, else (.., .., the reason)."""
    c = canonical_chrom(chrom)
    try:
        p = int(pos)
    except ValueError:
        return c, None, f"position {pos} is not a whole number"
    r, a = ref.upper(), alt.upper()
    if len(r) != 1 or len(a) != 1 or r not in BASES or a not in BASES:
        return c, p, f"not a SNP ({ref}>{alt}): only single-base changes of A, C, G and T are scored"
    if r == a:
        return c, p, "ref and alt are the same base"
    if c is None:
        return c, p, f"chromosome {chrom} is not one of Ssal_v3.1's chromosomes 1-29"
    if c not in genome.names:
        return c, p, f"chromosome {chrom} is not in the genome FASTA given"
    if not (p - model.flank > 0 and p + model.flank <= model.chrom_sizes[c]):
        return c, p, (f"too close to a chromosome end (within {model.flank:,} bp): the model's "
                      f"{model.input_length:,}-bp window does not fit")
    base = genome.fetch(c, p - 1, p)
    if base != r:
        hint = " (alt matches it: ref and alt may be swapped)" if base == a else ""
        return c, p, f"ref is {r}, but Ssal_v3.1 has {base} at {c}:{p}{hint}"
    return c, p, None


REASONS = (("not a SNP", "not a SNP"), ("ref is", "ref differs from Ssal_v3.1"),
           ("ref and alt", "ref and alt the same"), ("position", "position not a number"),
           ("too close", "too close to a chromosome end"))


def reason_of(note):
    """The kind of reason a variant was not scored, for summaries."""
    for start, kind in REASONS:
        if note.startswith(start):
            return kind
    return "not in the genome FASTA" if "genome FASTA" in note else "not on chromosomes 1-29"


def predict_alleles(genome, model, fold, sites, batch=32):
    """Both alleles of each (chrom, pos, ref, alt) with one fold model, both strands averaged, as variant-scorer:
    -> ref counts, alt counts, ref profile logits, alt profile logits."""
    run = model.runner(fold)
    rc, ac, rp, ap = [], [], [], []
    fl = model.flank
    for i in range(0, len(sites), batch):
        part = sites[i:i + batch]
        windows = [genome.fetch(c, p - 1 - fl, p - 1 + fl) for c, p, _, _ in part]
        ref = one_hot([w[:fl] + r + w[fl + 1:] for w, (_, _, r, _) in zip(windows, part)])
        alt = one_hot([w[:fl] + a + w[fl + 1:] for w, (_, _, _, a) in zip(windows, part)])
        n = len(part)
        x = np.ascontiguousarray(np.concatenate([ref, alt, ref[:, ::-1, ::-1], alt[:, ::-1, ::-1]]))
        logits, logcounts = run(x)
        counts = np.exp(logcounts.astype(np.float32))
        rc.append((counts[:n] + counts[2 * n:3 * n]) / 2)
        ac.append((counts[n:2 * n] + counts[3 * n:]) / 2)
        rp.append((logits[:n] + logits[2 * n:3 * n, ::-1]) / 2)
        ap.append((logits[n:2 * n] + logits[3 * n:, ::-1]) / 2)
    if not sites:
        e = np.zeros((0, model.output_length))
        return np.zeros(0), np.zeros(0), e, e
    return (np.concatenate(rc).astype(np.float64), np.concatenate(ac).astype(np.float64),
            np.concatenate(rp).astype(np.float64), np.concatenate(ap).astype(np.float64))


def fold_scores(model, fold, ref_counts, alt_counts, ref_logits, alt_logits):
    logfc = np.log2(alt_counts / ref_counts)
    jsd = js_distance(softmax(alt_logits), softmax(ref_logits))
    active = np.maximum(model.quantile(fold, ref_counts), model.quantile(fold, alt_counts))
    out = {"ref_counts": ref_counts, "alt_counts": alt_counts, "logfc": logfc, "abs_logfc": np.abs(logfc),
           "jsd": jsd, "active_allele_quantile": active,
           "abs_logfc_x_jsd_x_active_allele_quantile": np.abs(logfc) * jsd * active}
    if model.null is not None:
        for name, (score, tail) in PVALS.items():
            out[name] = model.pvalue(fold, score, out[score], tail)
    return out


def score_variants(genome, model, variants, folds="heldout", batch=32, progress=True):
    """Score [(chrom, pos, ref, alt, id)] with one model -> one dict per variant, in input order (COLUMNS, plus
    logfc_sd with folds='all'). Variants that cannot be scored get scored=False and the reason in note."""
    rows, todo = [], {}
    for i, (chrom, pos, ref, alt, vid) in enumerate(variants):
        c, p, note = check_variant(genome, model, chrom, pos, ref, alt)
        row = {"id": vid or f"{chrom}_{pos}_{ref}_{alt}", "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
               "model": model.name, "fold": "", "scored": note is None, "note": note or "", "_chrom": c, "_pos": p}
        rows.append(row)
        if note is None:
            key = (c, p, ref.upper(), alt.upper())
            todo.setdefault(key, []).append(i)
    keys = sorted(todo, key=lambda k: (model.fold_of[k[0]], int(k[0]), k[1]))
    fold_list = model.folds if folds == "all" else None
    results = {}
    t0, done = time.time(), 0
    groups = {}
    for k in keys:
        for f in (fold_list or [model.fold_of[k[0]]]):
            groups.setdefault(f, []).append(k)
    per_fold = {}
    for f in sorted(groups):
        sites = groups[f]
        for s in range(0, len(sites), 4096):
            part = sites[s:s + 4096]
            sc = fold_scores(model, f, *predict_alleles(genome, model, f, part, batch))
            for j, k in enumerate(part):
                per_fold.setdefault(k, {})[f] = {name: float(v[j]) for name, v in sc.items()}
            done += len(part)
            if progress:
                log(f"{model.name}: {done:,} of {len(keys) * (len(fold_list) if fold_list else 1):,} predictions "
                    f"(fold {f}) in {(time.time() - t0) / 60:.1f} min")
    for k, by_fold in per_fold.items():
        if folds == "all":
            # scores: the mean over the folds; p-values: their geometric mean (variant_summary_across_folds.py)
            r = {name: float(np.exp(np.mean(np.log([by_fold[f][name] for f in model.folds]))) if name in PVALS
                             else np.mean([by_fold[f][name] for f in model.folds])) for name in by_fold[model.folds[0]]}
            r["logfc_sd"] = float(np.std([by_fold[f]["logfc"] for f in model.folds], ddof=1))
            r["fold"] = "all"
            if model.background_mean is not None:
                r["abs_logfc_percentile"] = float(model.percentile("abs_logfc", np.array([r["abs_logfc"]]), True)[0])
                r["jsd_percentile"] = float(model.percentile("jsd", np.array([r["jsd"]]), True)[0])
        else:
            f = model.fold_of[k[0]]
            r = dict(by_fold[f])
            r["fold"] = str(f)
            r["abs_logfc_percentile"] = float(model.percentile("abs_logfc", np.array([r["abs_logfc"]]))[0])
            r["jsd_percentile"] = float(model.percentile("jsd", np.array([r["jsd"]]))[0])
        r["in_peak"], r["nearest_summit_bp"] = model.peak_context(k[0], k[1])
        results[k] = r
    for k, idx in todo.items():
        for i in idx:
            rows[i].update(results[k])
    return rows


# ---------------------------------------------------------------------------------------------------------------- output

def fmt(v):
    if v is None or v == "":
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def write_table(path, rows, columns):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as f:
        f.write("\t".join(columns) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r.get(c, "")) for c in columns) + "\n")


def top_rows(rows, n):
    scored = [r for r in rows if r["scored"]]
    seen, top = set(), []
    for r in sorted(scored, key=lambda r: -r["abs_logfc"]):
        key = (r["_chrom"], r["_pos"], r["ref"].upper(), r["alt"].upper())
        if key not in seen:
            seen.add(key)
            top.append(r)
        if len(top) >= n:
            break
    return top


def profiles_of(genome, model, rows, folds):
    """Predicted bias-free signal (Tn5 cuts per base: softmax(profile) x counts) of both alleles, per row."""
    out = []
    for r in rows:
        site = [(r["_chrom"], r["_pos"], r["ref"].upper(), r["alt"].upper())]
        use = model.folds if folds == "all" else [model.fold_of[r["_chrom"]]]
        ref_sig, alt_sig = [], []
        for f in use:
            rc, ac, rp, ap = predict_alleles(genome, model, f, site)
            ref_sig.append(softmax(rp)[0] * rc[0])
            alt_sig.append(softmax(ap)[0] * ac[0])
        out.append((r, np.mean(ref_sig, axis=0), np.mean(alt_sig, axis=0)))
    return out


def write_salmosnp(out, model, rows, score, source, folds):
    d = out / "salmo-snp"
    d.mkdir(exist_ok=True)
    name = f"chrombpnet_{model.name.lower()}"
    seen, keep = set(), []
    for r in rows:
        key = (r["_chrom"], r["_pos"], r["ref"].upper(), r["alt"].upper())
        if r["scored"] and key not in seen:
            seen.add(key)
            row = {"chrom": r["_chrom"], "pos": r["_pos"], "ref": r["ref"].upper(), "alt": r["alt"].upper(),
                   "score": r[score]}
            if model.null is not None:  # the empirical p-values of the score and of the JSD (salmo-snp's columns)
                row["pvalue"] = r.get(f"{score}_pval", "")
                row["jsd_pvalue"] = r["jsd_pval"]
            keep.append(row)
    columns = ["chrom", "pos", "ref", "alt", "score"]
    if model.null is not None:
        columns += (["pvalue"] if score in ("abs_logfc", "jsd") else []) + ["jsd_pvalue"]
    write_table(d / f"{name}.tsv.gz", keep, columns)
    what = {"abs_logfc": "|log2 fold change| of the predicted counts, alt over ref",
            "jsd": "Jensen-Shannon distance between the ref and alt predicted profiles",
            "abs_logfc_x_jsd_x_active_allele_quantile": "|logFC| x JSD x active-allele quantile (variant-scorer)"}[score]
    fold_text = "mean of the five folds" if folds == "all" else "each SNP by the fold that held its chromosome out"
    scored_set = f"{len(keep):,} SNPs from {source}"
    entry = {
        "name": name, "type": "point", "format": "variant_scores", "file": f"{name}.tsv.gz",
        "label": f"ChromBPNet {model.name}",
        "description": (f"predicted effect of the alt allele on {model.name} ATAC accessibility: {what} "
                        f"(salmo-chrombpnet {model.name} {model.version}, bias-free ChromBPNet, {fold_text}); "
                        f"scored set = {scored_set}"),
        "citation": f"{CHROMBPNET}; AQUA-FAANG: {AQUAFAANG}; salmo-chrombpnet (NMBU)",
        "licence": "PolyForm Noncommercial 1.0.0, NMBU (the models)",
        "model": f"salmo-chrombpnet {model.name}", "version": model.version, "scored_set": scored_set}
    lines = ["# salmo-snp layer for these scores (salmo-snp snpdata/README.md, 'A per-variant score'; ROADMAP I15).",
             "# Add the entry to layers.yaml and put the .tsv.gz where snpdata build reads raw data. salmo-snp shows",
             "# the scores and their percentile within this scored set; they count in tiers only once a weight is set.",
             f"  - name: {name}"]
    plain = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.,()/ |-]*")
    lines += [f"    {k}: {v if plain.fullmatch(v) else json.dumps(v)}" for k, v in entry.items() if k != "name"]
    (d / "layers.yaml").write_text("\n".join(lines) + "\n")
    return len(keep)


def write_bed(path, model, rows):
    scored = sorted((r for r in rows if r["scored"]), key=lambda r: (int(r["_chrom"]), r["_pos"]))
    with open(path, "w") as f:
        f.write(f'track name="ChromBPNet {model.name}" description="salmo-chrombpnet {model.name} {model.version}: '
                f'predicted logFC of the alt allele (red: more accessible, blue: less)" itemRgb="On"\n')
        for r in scored:
            colour = "200,30,30" if r["logfc"] > 0 else "30,60,200"
            name = "_".join(f"{r['id']}|{r['ref']}>{r['alt']}|logFC={r['logfc']:+.3f}".split())
            pct = r.get("abs_logfc_percentile")
            score = int(round(1000 * pct)) if isinstance(pct, float) else min(1000, int(round(1000 * r["abs_logfc"])))
            f.write(f"{r['_chrom']}\t{r['_pos'] - 1}\t{r['_pos']}\t{name}\t{score}\t.\t{r['_pos'] - 1}\t{r['_pos']}"
                    f"\t{colour}\n")


def write_plots(out, model, profiles, rows, overview="overview.png"):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return "matplotlib is not installed: no plots (profiles.tsv.gz has the data)"
    d = out / "plots"
    d.mkdir(exist_ok=True)
    x = np.arange(model.output_length) - model.output_length // 2
    for rank, (r, ref_sig, alt_sig) in enumerate(profiles, 1):
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 4.6), sharex=True, gridspec_kw={"height_ratios": [3, 1.4]})
        a1.plot(x, ref_sig, color="#3B6FB6", lw=1, label=f"ref {r['ref']}")
        a1.plot(x, alt_sig, color="#E07B39", lw=1, label=f"alt {r['alt']}")
        a1.set_ylabel("predicted Tn5 cuts per bp")
        a1.legend(frameon=False, fontsize=8, loc="upper right")
        a2.plot(x, alt_sig - ref_sig, color="black", lw=0.8)
        a2.axhline(0, color="grey", lw=0.5)
        a2.set_ylabel("alt - ref")
        for a in (a1, a2):
            a.axvline(0, color="grey", lw=0.6, ls=":")
            a.spines[["top", "right"]].set_visible(False)
        a2.set_xlabel(f"bp from the SNP ({r['_chrom']}:{r['_pos']:,}; bias-free {model.name} model, fold {r['fold']})")
        pct = r.get("abs_logfc_percentile")
        pct_text = f", |logFC| percentile {100 * pct:.1f}" if isinstance(pct, float) else ""
        fig.suptitle(f"{r['id']} {r['ref']}>{r['alt']}: logFC {r['logfc']:+.3f}, JSD {r['jsd']:.3f}{pct_text}",
                     fontsize=9)
        fig.tight_layout()
        safe = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in r["id"])[:60]
        fig.savefig(d / f"{model.name}_{rank:02d}_{safe}.png", dpi=130)
        plt.close(fig)
    scored = [r for r in rows if r["scored"]]
    if scored:
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw={"width_ratios": [1, 1.6]})
        mean = any(r.get("fold") == "all" for r in scored) and model.background_mean is not None
        bg = (model.background_mean if mean else model.background)["abs_logfc"]
        lo = 1e-5
        mine = np.array([r["abs_logfc"] for r in scored])
        a1.plot(np.maximum(bg, lo), np.arange(1, len(bg) + 1) / len(bg), color="#999999", lw=1.5,
                label=f"{len(bg):,} random public SNPs")
        a1.scatter(np.maximum(mine, lo), model.percentile("abs_logfc", mine, mean), s=16, color="#E07B39", zorder=3,
                   label=f"your SNPs (n = {len(scored):,})")
        a1.set_xscale("log")
        a1.set_xlabel("|logFC| (predicted, alt over ref)")
        a1.set_ylabel("share of random public SNPs below")
        a1.legend(frameon=False, fontsize=8, loc="upper left")
        offs, start = {}, 0
        for c in CHROMS:
            offs[c] = start
            start += model.chrom_sizes[c]
        xs = [offs[r["_chrom"]] + r["_pos"] for r in scored]
        cols = ["#3B6FB6" if int(r["_chrom"]) % 2 else "#7FA7DA" for r in scored]
        a2.scatter(xs, [r["logfc"] for r in scored], s=10, c=cols, lw=0)
        for r in top_rows(rows, 5):
            a2.annotate(r["id"][:24], (offs[r["_chrom"]] + r["_pos"], r["logfc"]), fontsize=7, xytext=(3, 3),
                        textcoords="offset points")
        a2.axhline(0, color="grey", lw=0.5)
        a2.set_xticks([offs[c] + model.chrom_sizes[c] / 2 for c in CHROMS])
        a2.set_xticklabels([c if int(c) % 2 else "" for c in CHROMS], fontsize=7)
        a2.set_xlim(0, start)
        a2.set_xlabel("chromosome")
        a2.set_ylabel("logFC (alt more accessible > 0)")
        for a in (a1, a2):
            a.spines[["top", "right"]].set_visible(False)
        fig.suptitle(f"ChromBPNet {model.name} ({model.version}): predicted effects of your SNPs", fontsize=10)
        fig.tight_layout()
        fig.savefig(out / overview, dpi=130)
        plt.close(fig)
    return f"plots/ ({len(profiles)} variants) and the overview"


README = """ChromBPNet predictions of your SNPs (salmo-chrombpnet {models}; scorer {version}, {date})

What was done
{what}

Files
  scores.tsv              one row per input variant and model (all rows, also those not scored); columns below
  salmo-snp/              <model>.tsv.gz (chrom pos ref alt score [pvalue jsd_pvalue]; score = {salmosnp_score}; the
                          p-values when the release has a null) and layers.yaml, the
                          entry that adds it to salmo-snp as a variant-score layer (portal table, card, locus browser)
  variants.<model>.bed    the scored SNPs for a genome browser (IGV, JBrowse; chromosomes 1-29): red = alt predicted
                          more accessible, blue = less; BED score = the |logFC| percentile x 1000
  profiles.tsv.gz         predicted ATAC signal with each allele over the 1,000 bp around the top {top} SNPs (by
                          |logFC|): id, offset (bp from the SNP), pos, ref_signal, alt_signal (Tn5 cuts per bp)
  plots/, overview*.png   the same profiles drawn, and your SNPs' |logFC| against 100,000 random public SNPs
  run.json                versions, settings and checksums of this run

Columns of scores.tsv
  id                     the input's ID, or chrom_pos_ref_alt
  chrom, pos, ref, alt   as given (pos 1-based, Ssal_v3.1)
  model, fold            the model, and the fold model used: the one that held this chromosome out of training (so
                         the model never saw this sequence), or "all" (the mean of the five fold models)
  scored, note           false, with the reason, when the variant could not be scored (not a SNP, ref not the
                         Ssal_v3.1 base, not on chromosomes 1-29, or too close to a chromosome end)
  ref_counts, alt_counts predicted bias-free ATAC counts (Tn5 cuts) in the 1,000 bp around the SNP, per allele
  logfc                  log2(alt_counts / ref_counts): above 0 the alt allele is predicted more accessible
  abs_logfc              |logfc|, the effect size
  jsd                    Jensen-Shannon distance between the ref and alt predicted profiles (0 = same shape): a
                         change of shape, such as a lost footprint, even where the counts change little
  active_allele_quantile where the more accessible allele's predicted counts fall among the model's predictions over
                         its own training peaks (0-1): near 0, nothing peak-like; near 1, like the strongest peaks
  abs_logfc_x_jsd_x_active_allele_quantile   variant-scorer's integrative score: the three multiplied
  abs_logfc_percentile, jsd_percentile       the share of 100,000 random public Atlantic salmon SNPs (salmo-snp's
                         public pool, scored the same way) with a lower value: 0.99 = top 1% genome-wide. With
                         --folds all, among the same SNPs' mean of five (scorer/background_mean.npz); empty with
                         --folds all for a release without it
  logfc_pval, abs_logfc_pval, jsd_pval       empirical p-values against the fold model's null of 1,000,000
                         dinucleotide-shuffled variants (Marderstein, Kundu et al. 2025; variant-scorer's get_pvals):
                         (null scores at least as extreme + 1) / (N + 1), both tails for logfc; with --folds all, the
                         geometric mean of the five folds' p-values. Empty for a release without scorer/null.npz
  in_peak                inside one of the model's training peaks (MACS2 peaks of the model's ATAC data)
  nearest_summit_bp      distance to the nearest training-peak summit
{extra}
How to read it
  The scores are model predictions, not measurements. A large |logFC| with a high active_allele_quantile (an
  accessible region) is the strongest prediction. The models' accuracy and benchmark are in each release's
  MODEL_CARD.md.

Licence and citation
{licence}
"""


def write_outputs(out, genome, models, all_rows, args, source, n_in, started):
    out.mkdir(parents=True, exist_ok=True)
    extra_cols = ["logfc_sd"] if args.folds == "all" else []
    rows = [r for m_rows in all_rows for r in m_rows]
    write_table(out / "scores.tsv", rows, COLUMNS + extra_cols)
    done = {}
    profile_rows = []
    for model, m_rows in zip(models, all_rows):
        n_salmo = write_salmosnp(out, model, m_rows, args.salmosnp_score, source, args.folds)
        write_bed(out / f"variants.{model.name}.bed", model, m_rows)
        top = top_rows(m_rows, args.top)
        prof = profiles_of(genome, model, top, args.folds) if top else []
        for r, ref_sig, alt_sig in prof:
            for j, (a, b) in enumerate(zip(ref_sig, alt_sig)):
                off = j - model.output_length // 2
                profile_rows.append({"model": model.name, "id": r["id"], "chrom": r["_chrom"], "offset": off,
                                     "pos": r["_pos"] + off, "ref_signal": float(a), "alt_signal": float(b)})
        overview = "overview.png" if len(models) == 1 else f"overview.{model.name}.png"
        plots = write_plots(out, model, prof, m_rows, overview) if args.plots else "no plots (--no-plots)"
        done[model.name] = {"salmo_snp_rows": n_salmo, "top": len(prof), "plots": plots}
    write_table(out / "profiles.tsv.gz", profile_rows,
                ["model", "id", "chrom", "offset", "pos", "ref_signal", "alt_signal"])
    n_scored = sum(r["scored"] for r in rows)
    reasons = {}
    for r in rows:
        if not r["scored"]:
            reasons[reason_of(r["note"])] = reasons.get(reason_of(r["note"]), 0) + 1
    reason_text = (" (" + "; ".join(f"{n:,} {k}" for k, n in sorted(reasons.items(), key=lambda x: -x[1])) + ")"
                   if reasons else "")
    fold_text = ("Each SNP was scored by all five fold models, and each score is their mean (variant-scorer's "
                 "variant_summary_across_folds.py)." if args.folds == "all" else
                 "Each SNP was scored by the fold model that held its chromosome out of training, as in the "
                 "models' benchmark.")
    extra = ("  logfc_sd               the standard deviation of logfc over the five fold models: how much they "
             "agree\n" if args.folds == "all" else "")
    names = ", ".join(f"{m.name} {m.version}" for m in models)
    what = (f"Each SNP was scored with the bias-free ChromBPNet model of {names}: a 2,114-bp window of Ssal_v3.1 "
            f"centred on the SNP, with the ref and with the alt allele, both strands averaged (as variant-scorer "
            f"does). {fold_text} Input: {source} ({n_in:,} rows). Scored: {n_scored:,}. Not scored: "
            f"{len(rows) - n_scored:,}{reason_text}.")
    (out / "README.txt").write_text(README.format(
        models=names, version=__version__, date=time.strftime("%Y-%m-%d"),
        what=textwrap.fill(what, 116, initial_indent="  ", subsequent_indent="  "),
        salmosnp_score=args.salmosnp_score, top=args.top, extra=extra,
        licence=textwrap.fill(
            "The models and this scorer: PolyForm Noncommercial 1.0.0, copyright NMBU (the LICENSE file of each "
            f"release); commercial use needs NMBU's permission. Cite ChromBPNet ({CHROMBPNET}), AQUA-FAANG "
            f"({AQUAFAANG}) and salmo-chrombpnet (NMBU).", 116, initial_indent="  ", subsequent_indent="  ")))
    run = {"scorer": __version__, "date": time.strftime("%Y-%m-%d %H:%M:%S"), "seconds": round(time.time() - started),
           "input": source, "input_rows": n_in, "genome": str(genome.path), "folds": args.folds,
           "backend": args.backend, "gpu": args.gpu, "threads": models[0].threads if models else None,
           "python": platform.python_version(), "numpy": np.__version__,
           "models": [{"model": m.name, "version": m.version, "folder": str(m.folder),
                       "manifest_sha256": m.manifest_sha256, **done[m.name]} for m in models],
           "scored": n_scored, "not_scored": len(rows) - n_scored, "not_scored_reasons": reasons}
    if args.backend == "onnx":
        import onnxruntime
        run["onnxruntime"] = onnxruntime.__version__
    (out / "run.json").write_text(json.dumps(run, indent=2) + "\n")
    return run


# ------------------------------------------------------------------------------------------------------------- self-test

def self_test(genome, model, args):
    """Score the release's test SNPs and compare with variant-scorer's scores of them (scorer/test_variants.tsv)."""
    t = model.manifest["test_variants"]
    with open_text(model.folder / t["file"]) as f:
        head = f.readline().rstrip("\n").split("\t")
        test = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f if line.strip()]
    rows = score_variants(genome, model, [(r["chrom"], r["pos"], r["ref"], r["alt"], "") for r in test],
                          batch=args.batch, progress=False)
    tol = t["tolerance"]
    worst = {k: 0.0 for k in tol}
    bad = []
    for r, e in zip(rows, test):
        if not r["scored"] or r["fold"] != e["fold"]:
            bad.append(f"{e['chrom']}:{e['pos']} not scored as expected: {r['note'] or 'fold ' + r['fold']}")
            continue
        for k in tol:
            diff = abs(r[k] - float(e[k]))
            if k.endswith("counts"):
                diff /= max(abs(float(e[k])), 1e-9)
            worst[k] = max(worst[k], diff)
    lines = [f"self-test of {model.name} {model.version} ({model.folder}): {len(test)} SNPs against variant-scorer "
             f"({model.manifest['test_variants']['source']}); backend {args.backend}"]
    for k in tol:
        ok = worst[k] <= tol[k]
        bad += [] if ok else [f"{k}: {worst[k]:.3g} > {tol[k]}"]
        lines.append(f"  {k:<24} largest difference {worst[k]:.3g} ({'relative' if k.endswith('counts') else 'absolute'}"
                     f"; allowed {tol[k]}) {'OK' if ok else 'FAIL'}")
    pcols = [k for k in PVALS if k in head]
    if model.null is not None and not pcols:
        bad.append("the release has a null but its test SNPs have no variant-scorer p-values")
    if pcols:
        # Each p-value, the scorer's and variant-scorer's, must lie in the range the null gives the test SNP's score
        # moved by at most the p-value check's tolerance (the two scorers' scores differ by up to about 1e-6).
        ptol = float(t.get("pvalue_score_tolerance", 1e-4))
        worst_p = {k: 0.0 for k in pcols}
        n_bad = {k: 0 for k in pcols}
        for r, e in zip(rows, test):
            if not r["scored"] or r["fold"] != e["fold"]:
                continue
            f = int(e["fold"])
            for k in pcols:
                score, tail = PVALS[k]
                x = abs(float(e["logfc"])) if score == "abs_logfc" else float(e[score])
                if tail == "right":
                    lo, hi = model.pvalue(f, score, x + ptol, "right"), model.pvalue(f, score, x - ptol, "right")
                else:
                    bg, n = model.null[f][score], len(model.null[f][score])
                    right = lambda v: (n - np.searchsorted(bg, v, side="left") + 1) / (n + 1)  # noqa: E731
                    left = lambda v: (np.searchsorted(bg, v, side="right") + 1) / (n + 1)  # noqa: E731
                    lo = 2 * min(right(x + ptol), left(x - ptol))
                    hi = 2 * min(right(x - ptol), left(x + ptol))
                expected = float(e[k])
                worst_p[k] = max(worst_p[k], abs(r[k] - expected))
                if not (lo - 1e-12 <= r[k] <= hi + 1e-12 and lo - 1e-12 <= expected <= hi + 1e-12):
                    n_bad[k] += 1
        for k in pcols:
            ok = n_bad[k] == 0
            bad += [] if ok else [f"{k}: {n_bad[k]} SNPs outside the null's range"]
            lines.append(f"  {k:<24} largest difference {worst_p[k]:.3g} (absolute); every SNP within the null's range "
                         f"for a score change of {ptol:g}: {'OK' if ok else 'FAIL'}")
    lines.append("PASS" if not bad else "FAIL: " + "; ".join(bad[:5]))
    print("\n".join(lines))
    return not bad


# ------------------------------------------------------------------------------------------------------------------ main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0], formatter_class=argparse.RawTextHelpFormatter,
                                 epilog="More at the top of this file and in the release's MODEL_CARD.md.")
    ap.add_argument("--model", action="append", required=True,
                    help="a release folder (with scorer/manifest.json); repeat it for several models")
    ap.add_argument("--genome", required=True, help="Ssal_v3.1 FASTA, uncompressed (Ensembl toplevel or chr1-29)")
    ap.add_argument("--variants", help="your variants: VCF, or a table (chrom pos ref alt [id]); - for stdin")
    ap.add_argument("--out", help="output folder")
    ap.add_argument("--folds", choices=["heldout", "all"], default="heldout",
                    help="heldout (default): each SNP by the fold that held its chromosome out; all: mean of 5 folds")
    ap.add_argument("--backend", choices=["onnx", "keras"], default="onnx")
    ap.add_argument("--gpu", action="store_true", help="run the models on a GPU")
    ap.add_argument("--threads", type=int, help="CPU threads (default: SLURM_CPUS_PER_TASK or all cores)")
    ap.add_argument("--batch", type=int, default=32, help="SNPs per model call (x4 sequences; default 32)")
    ap.add_argument("--top", type=int, default=20, help="profiles and plots for the top N SNPs by |logFC| (20)")
    ap.add_argument("--no-plots", dest="plots", action="store_false", help="no PNG plots")
    ap.add_argument("--salmosnp-score", default="abs_logfc",
                    choices=["abs_logfc", "jsd", "abs_logfc_x_jsd_x_active_allele_quantile"],
                    help="the score in the salmo-snp file (default |logFC|)")
    ap.add_argument("--self-test", action="store_true", help="check this setup against the release's test SNPs")
    args = ap.parse_args(argv)
    started = time.time()
    genome = Genome(args.genome, index_dir=args.out)
    models = [Model(m, backend=args.backend, threads=args.threads, gpu=args.gpu) for m in args.model]
    for m in models:
        genome.check(m.chrom_sizes)
    if args.self_test:
        return 0 if all(self_test(genome, m, args) for m in models) else 1
    if not args.variants or not args.out:
        ap.error("--variants and --out are needed (or --self-test)")
    variants = read_variants(args.variants)
    log(f"{len(variants):,} variant rows from {args.variants}")
    all_rows = [score_variants(genome, m, variants, folds=args.folds, batch=args.batch) for m in models]
    out = Path(args.out)
    run = write_outputs(out, genome, models, all_rows, args, Path(args.variants).name, len(variants), started)
    log(f"done: {run['scored']:,} scored, {run['not_scored']:,} not scored; {out}/README.txt explains the files")
    return 0


if __name__ == "__main__":
    sys.exit(main())

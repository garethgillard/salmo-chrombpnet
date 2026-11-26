"""Benchmark: the LD-expanded Synchrosmolt gill eQTL sets (AGENTS.md, Evaluation, item 5b).

The cis fine-mapping saw only the 366,437 SNPs imputed in the offspring, so a "likely causal" SNP (posterior
probability >= 0.9) is often a marker for a causal variant it never tested. Each fine-mapped SNP is therefore expanded
to the parent SNPs in strong LD with it (PLINK r2 in the 112 whole-genome sequenced parents), and the test compares
these LD blocks rather than single SNPs:
  - likely blocks: a gene's likely SNP with its LD partners; likely SNPs of the same gene whose blocks share a SNP are
    merged into one block;
  - control blocks: an unlikely SNP (posterior probability < 0.01) of the same gene with its partners. Its SNP has r2
    below <control r2> with every likely SNP of the gene, its block shares no SNP with the gene's likely blocks, and it
    has between 1/<ratio> and <ratio> times the likely block's SNPs. Up to <controls> per likely block, the closest in
    size first (ties at random, seeded); a control serves one likely block only.

Inputs:
  finemap_sets.tsv  scripts/eqtl_synchrosmolt_sets.py (gene, variant_id, chrom, pos, ref, alt, pip, role)
  ld                PLINK 1.9 --r2 table at the LD cut, the fine-mapped SNPs as index (SNP_A, SNP_B, R2)
  ld_index          PLINK 1.9 --r2 table at r2 >= 0 between the likely SNPs and the other fine-mapped SNPs
  kept              the fine-mapped SNPs PLINK kept (parent MAF at the cut), one per line
  sites             the parents' sites (ID, CHROM, POS, REF, ALT; no genotypes)
  panel             the offspring SNP panel of the eQTL analysis (SNPinfo.imputed.txt: CHR, POS)
Outputs (<out>):
  blocks.tsv        block, gene, role (likely, control), its fine-mapped SNPs, SNPs, SNPs in the offspring panel,
                    and for a control the likely block it is matched to
  members.tsv       block, variant_id, chrom, pos, ref, alt, r2 (the largest with the block's fine-mapped SNPs; 1 for
                    them), in_panel
  candidates.tsv    every member once, for scripts/predict.sh (id, chrom, pos, ref, alt)
  summary.tsv       the counts
Usage (the image's Python):
  python eqtl_ld_sets.py <finemap_sets.tsv> <ld> <ld_index> <kept> <sites> <panel> <out> <controls> <ratio>
         <control r2> <seed>
"""
import math
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

fm_path, ld_path, ldi_path, kept_path, sites_path, panel_path, out = sys.argv[1:8]
n_controls, ratio, control_r2, seed = int(sys.argv[8]), float(sys.argv[9]), float(sys.argv[10]), int(sys.argv[11])
os.makedirs(out, exist_ok=True)
rng = np.random.default_rng(seed)
counts = []


def note(label, value):
    counts.append((label, value))
    print(f"{label}: {value}", flush=True)


fm = pd.read_csv(fm_path, sep="\t", dtype={"chrom": str})
fm = fm[fm["role"].isin(["likely", "unlikely"])].copy()
fm["snp"] = "ssa" + fm["chrom"].str.zfill(2) + "_" + fm["pos"].astype(str)  # the parents' VCF names SNPs ssaNN_pos
note("fine-mapped likely and unlikely rows (gene, SNP)", len(fm))

sites = pd.read_csv(sites_path, sep="\t", header=None, names=["snp", "CHROM", "POS", "REF", "ALT"],
                    dtype={"snp": str, "CHROM": str, "POS": np.int64, "REF": str, "ALT": str}).drop_duplicates("snp")
note("parent sites", len(sites))
m = fm.merge(sites[["snp", "REF", "ALT"]], on="snp", how="inner")
m = m[(m["REF"] == m["ref"]) & (m["ALT"] == m["alt"])]
note("  of them the same SNP among the parents (position and alleles)", len(m))
kept = set(pd.read_csv(kept_path, header=None, names=["snp"])["snp"])
fm = m[m["snp"].isin(kept)].drop(columns=["REF", "ALT"])
note("  and kept by PLINK (parent MAF at the cut)", len(fm))

ld = pd.read_csv(ld_path, sep=r"\s+", usecols=["SNP_A", "SNP_B", "R2"])
ld = ld[ld["SNP_A"] != ld["SNP_B"]]
note("LD pairs (fine-mapped SNP, partner) at the r2 cut", len(ld))
partners = defaultdict(dict)
for a, b, r2 in zip(ld["SNP_A"].to_numpy(), ld["SNP_B"].to_numpy(), ld["R2"].to_numpy()):
    if r2 > partners[a].get(b, -1.0):
        partners[a][b] = float(r2)

ldi = pd.read_csv(ldi_path, sep=r"\s+", usecols=["SNP_A", "SNP_B", "R2"])
r2_with_likely = defaultdict(float)  # (likely SNP, other fine-mapped SNP) -> r2; pairs beyond the window are 0
for a, b, r2 in zip(ldi["SNP_A"].to_numpy(), ldi["SNP_B"].to_numpy(), ldi["R2"].to_numpy()):
    r2_with_likely[(a, b)] = max(r2_with_likely[(a, b)], float(r2))


def block_of(snps):
    out_ = {}
    for s in snps:
        out_[s] = 1.0
    for s in snps:
        for b, r2 in partners.get(s, {}).items():
            out_[b] = max(out_.get(b, 0.0), r2)
    return out_


blocks, members = [], []
n_genes = n_no_control = n_ctrl_ld = 0
for gene, g in fm.groupby("gene"):
    likely = sorted(set(g.loc[g["role"] == "likely", "snp"]))
    unlikely = sorted(set(g.loc[g["role"] == "unlikely", "snp"]) - set(likely))
    if not likely or not unlikely:
        continue
    n_genes += 1
    parent = {s: s for s in likely}  # merge likely SNPs whose blocks share a SNP

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    single = {s: set(block_of([s])) for s in likely}
    for i, a in enumerate(likely):
        for b in likely[i + 1:]:
            if single[a] & single[b]:
                parent[find(a)] = find(b)
    groups = defaultdict(list)
    for s in likely:
        groups[find(s)].append(s)
    likely_blocks = [(v, block_of(v)) for v in groups.values()]
    taken = set().union(*[set(b) for _, b in likely_blocks])
    ctrl = []
    for s in unlikely:
        if max(r2_with_likely.get((lk, s), 0.0) for lk in likely) >= control_r2:
            n_ctrl_ld += 1
            continue
        b = block_of([s])
        if not set(b) & taken:
            ctrl.append((s, b))
    used = set()
    for k, (idx, lb) in enumerate(likely_blocks):
        lid = f"{gene}.L{k + 1}"
        n = len(lb)
        cand = sorted((abs(math.log(len(b) / n)), rng.random(), s) for s, b in ctrl
                      if s not in used and n / ratio <= len(b) <= n * ratio)[:n_controls]
        if not cand:
            n_no_control += 1
            continue
        blocks.append((lid, gene, "likely", ",".join(idx), n, ""))
        members += [(lid, x, r2) for x, r2 in lb.items()]
        bmap = dict(ctrl)
        for j, (_, _, s) in enumerate(cand):
            used.add(s)
            cid = f"{gene}.C{k + 1}.{j + 1}"
            blocks.append((cid, gene, "control", s, len(bmap[s]), lid))
            members += [(cid, x, r2) for x, r2 in bmap[s].items()]

note("genes with likely and unlikely SNPs", n_genes)
note("  unlikely SNPs left out for r2 >= the control cut with a likely SNP of their gene", n_ctrl_ld)
bl = pd.DataFrame(blocks, columns=["block", "gene", "role", "finemapped_snps", "snps", "matched_to"])
me = pd.DataFrame(members, columns=["block", "snp", "r2"]).merge(sites, on="snp", how="inner")
me["chrom"] = me["CHROM"].str.replace("^ssa", "", regex=True).astype(int).astype(str)
me["pos"], me["ref"], me["alt"] = me["POS"], me["REF"], me["ALT"]
me["variant_id"] = me["chrom"] + "_" + me["pos"].astype(str) + "_" + me["ref"] + "_" + me["alt"]
panel = pd.read_csv(panel_path, sep="\t", dtype=str)
panel_ids = set(panel["CHR"] + "_" + panel["POS"])
me["in_panel"] = me["snp"].isin(panel_ids)
bl = bl.merge(me.groupby("block")["in_panel"].sum().rename("snps_in_offspring_panel"), on="block", how="left")

lk, ct = bl[bl["role"] == "likely"], bl[bl["role"] == "control"]
note("likely blocks with at least one matched control", len(lk))
note("  likely blocks without a size-matched control (left out)", n_no_control)
note("  genes", lk["gene"].nunique())
note("control blocks", len(ct))
note("likely blocks: SNPs, median (range)", f"{int(lk['snps'].median())} ({lk['snps'].min()}-{lk['snps'].max()})")
note("control blocks: SNPs, median (range)", f"{int(ct['snps'].median())} ({ct['snps'].min()}-{ct['snps'].max()})")
note("likely blocks: share of their SNPs in the offspring panel",
     f"{lk['snps_in_offspring_panel'].sum() / lk['snps'].sum():.3f}")
cands = (me.drop_duplicates("variant_id")[["variant_id", "chrom", "pos", "ref", "alt"]]
         .rename(columns={"variant_id": "id"}))
cands = cands.assign(c=cands["chrom"].astype(int)).sort_values(["c", "pos"]).drop(columns="c")
note("SNPs to score (candidates.tsv)", len(cands))

bl.to_csv(os.path.join(out, "blocks.tsv"), sep="\t", index=False)
me[["block", "variant_id", "chrom", "pos", "ref", "alt", "r2", "in_panel"]].to_csv(
    os.path.join(out, "members.tsv"), sep="\t", index=False, float_format="%.4g")
cands.to_csv(os.path.join(out, "candidates.tsv"), sep="\t", index=False)
pd.DataFrame(counts, columns=["count", "value"]).to_csv(os.path.join(out, "summary.tsv"), sep="\t", index=False)

#!/usr/bin/env python3
"""The figures of reports/results.md, from the benchmark tables (scripts/bench_model.py, bench_cross.py).

Usage, inside the image: python results_figures.py <benchmark results dir> <out dir>

<benchmark results dir> is <results>/<benchmark.dir>/results: cross/qc.tsv and each model's folds.tsv, ai.tsv and
caqtl.tsv. Writes to <out dir>:
  - fig1_models.png: counts r on held-out chromosomes per fold model, against the bias model alone; and how well the
    five fold models agree on SNP effects;
  - fig2_ai_by_effect.png: allelic imbalance in the genotyped fish, direction agreement by quarter of predicted |logFC|;
  - fig3_ai_tissue.png: each tissue's allelic-imbalance sites scored by its own model and by the 13 others;
  - fig4_caqtl.png: caQTL leads against matched controls (AUC), ChromBPNet |logFC|, DeepFARM and the region alone;
  - figures.tsv: every number the figures show, with its interval and count (their table view).
Colours: the dataviz skill's reference palette, light mode (categorical slots 1-3 pass its all-pairs checks).
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

res, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
BLUE_LIGHT = "#84b9f3"
GRAY = "#9c9c9c"
INK, INK2 = "#191919", "#666666"
GRID, AXIS = "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "text.color": INK, "axes.labelcolor": INK2,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK,
    "xtick.major.size": 0, "ytick.major.size": 0, "xtick.major.pad": 4, "ytick.major.pad": 6,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "legend.frameon": False, "legend.fontsize": 8, "axes.titlesize": 9, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.titlepad": 8, "axes.spines.top": False, "axes.spines.right": False,
})

GROUPS = [
    ("BodyMap and gill", ["Gill", "Liver", "Brain", "Testis", "Ovary", "Muscle"]),
    ("Head kidney, in vivo", ["HeadKidney_invivo_pbs", "HeadKidney_invivo_polyIC", "HeadKidney_invivo_vibrio"]),
    ("Embryo (DevMap)", ["LateBlastulation", "MidGastrulation", "EarlySomitogenesis", "MidSomitogenesis",
                         "LateSomitogenesis"]),
]
NAME = {"HeadKidney_invivo_pbs": "Head kidney, pbs", "HeadKidney_invivo_polyIC": "Head kidney, polyIC",
        "HeadKidney_invivo_vibrio": "Head kidney, vibrio", "LateBlastulation": "Late blastulation",
        "MidGastrulation": "Mid gastrulation", "EarlySomitogenesis": "Early somitogenesis",
        "MidSomitogenesis": "Mid somitogenesis", "LateSomitogenesis": "Late somitogenesis"}
AI_TISSUES = ["Liver", "Brain", "Muscle", "Ovary", "Testis"]  # Gill has 10 significant fish-sites: too few to plot
rows_out = []


def keep(fig, panel, row, series, value, low=None, high=None, n=None):
    rows_out.append(dict(figure=fig, panel=panel, row=row, series=series, value=value, low=low, high=high, n=n))


def read(*p):
    return pd.read_csv(os.path.join(res, *p), sep="\t")


def ring(**kw):
    return dict(markeredgecolor="white", markeredgewidth=1.2, **kw)


def save(fig, name):
    fig.savefig(os.path.join(out, name), dpi=150, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)


# --- Figure 1: the 14 models ---------------------------------------------------------------------------------------
qc = read("cross", "qc.tsv")
y, ticks, labels, heads, ypos = 0.0, [], [], [], {}
for g, ms in GROUPS:
    ticks.append(y)
    labels.append(g)
    heads.append(y)
    y += 1
    for m in ms:
        ypos[m] = y
        ticks.append(y)
        labels.append(NAME.get(m, m))
        y += 1
    y += 0.5
fig, (a, b) = plt.subplots(1, 2, figsize=(9.2, 5.4), sharey=True, gridspec_kw=dict(width_ratios=[1.45, 1], wspace=0.08))
for m, yy in ypos.items():
    q = qc[qc.model == m]
    a.plot(q.counts_r_peaks, [yy] * len(q), "o", color=BLUE_LIGHT, ms=4.5, **ring())
    a.plot(q.bias_alone_counts_r.mean(), yy, "D", color=GRAY, ms=5.5, **ring())
    a.plot(q.counts_r_peaks.mean(), yy, "o", color=BLUE, ms=7.5, **ring())
    keep(1, "a", m, "counts r, mean of five folds", q.counts_r_peaks.mean(), q.counts_r_peaks.min(),
         q.counts_r_peaks.max(), len(q))
    keep(1, "a", m, "bias model alone, mean of five folds", q.bias_alone_counts_r.mean(),
         q.bias_alone_counts_r.min(), q.bias_alone_counts_r.max(), len(q))
    f = read(m, "folds.tsv").set_index("measure")
    r = f.loc["pairwise Pearson r of logFC between folds"]
    b.plot([r["min"], r["max"]], [yy, yy], "-", color=BLUE, lw=1.4, solid_capstyle="round")
    b.plot(r.value, yy, "o", color=BLUE, ms=7.5, **ring())
    keep(1, "b", m, "pairwise r of logFC between folds (mean; min-max of 10 pairs)", r.value, r["min"], r["max"],
         int(r.snps))
a.axvline(0, color=AXIS, lw=0.8, zorder=1)
a.set_xlim(-0.2, 0.8)
a.set_yticks(ticks, labels)
for t, lab in zip(ticks, a.get_yticklabels()):
    if t in heads:
        lab.set_fontweight("bold")
        lab.set_color(INK2)
a.set_ylim(y - 0.4, -0.6)
a.grid(axis="y", visible=False)
b.grid(axis="y", visible=False)
a.set_xlabel("Pearson r, predicted against observed ATAC counts\nin test peaks of held-out chromosomes")
a.set_title("a   Accessibility on chromosomes the fold model never saw")
a.legend(handles=[Line2D([], [], ls="", marker="o", color=BLUE, ms=7.5, **ring()),
                  Line2D([], [], ls="", marker="o", color=BLUE_LIGHT, ms=4.5, **ring()),
                  Line2D([], [], ls="", marker="D", color=GRAY, ms=5.5, **ring())],
         labels=["model, mean of five folds", "each fold model", "bias model alone (Tn5 only)"],
         loc="lower left", bbox_to_anchor=(0, -0.24), ncol=3, handletextpad=0.3, columnspacing=1.2)
b.set_xlim(0.5, 0.9)
b.set_xlabel("Pearson r of SNP effects (logFC) between fold models,\n11,715 SNPs (dot: mean; line: range of the 10 pairs)")
b.set_title("b   Do the five fold models agree on SNP effects?")
save(fig, "fig1_models.png")

# --- Figure 2: allelic imbalance by predicted effect size ----------------------------------------------------------
fig, axs = plt.subplots(1, len(AI_TISSUES), figsize=(9.2, 3.1), sharey=True, gridspec_kw=dict(wspace=0.12))
for ax, m in zip(axs, AI_TISSUES):
    t = read(m, "ai.tsv")
    t = t[t.chromosomes == "all chromosomes"].set_index("measure")
    allrow = t.loc["ChromBPNet: direction agreement, significant fish-sites"]
    keys = ["|logFC| Q1 (smallest)", "|logFC| Q2", "|logFC| Q3", "|logFC| Q4 (largest)"]
    qs = [t.loc[f"ChromBPNet: direction agreement, {k}"] for k in keys]
    xs = range(1, 5)
    ax.axhline(0.5, color=AXIS, lw=0.9, zorder=1)
    for x, q in zip(xs, qs):
        ax.plot([x, x], [q.low, q.high], "-", color=BLUE, lw=1.2, solid_capstyle="round", zorder=2)
    ax.plot(list(xs), [q.value for q in qs], "-", color=BLUE, lw=1.4, zorder=2)
    ax.plot(list(xs), [q.value for q in qs], "o", color=BLUE, ms=7, zorder=3, **ring())
    for k, q in zip(keys, qs):
        keep(2, m, k, "direction agreement", q.value, q.low, q.high, int(q.n))
    keep(2, m, "all significant fish-sites", "direction agreement", allrow.value, allrow.low, allrow.high,
         int(allrow.n))
    ax.set_xticks(list(xs), ["Q1", "Q2", "Q3", "Q4"])
    ax.set_xlim(0.5, 4.5)
    ax.set_ylim(0.3, 1.0)
    ax.grid(axis="x", visible=False)
    ax.set_title(m, pad=16)
    ax.text(0, 1.03, f"{int(allrow.n):,} sites, {allrow.value:.0%} overall", transform=ax.transAxes, fontsize=7.5,
            color=INK2, va="bottom")
axs[0].set_ylabel("Share of significant sites where the\npredicted direction matches the reads")
axs[0].text(4.45, 0.515, "chance", ha="right", va="bottom", color=INK2, fontsize=7.5)
fig.supxlabel("Quarter of the sites by predicted effect size, |logFC| (Q1 smallest, Q4 largest); bars: 95% CI",
              fontsize=8.5, color=INK2, y=-0.06)
save(fig, "fig2_ai_by_effect.png")

# --- Figure 3: tissue specificity ----------------------------------------------------------------------------------
ts = read("cross", "tissue_specificity.tsv")
fig, ax = plt.subplots(figsize=(7.2, 2.9))
ylabels = []
for i, m in enumerate(AI_TISSUES):
    t = ts[ts.fish_sites_of == m].sort_values("direction_agreement")
    other = t[t.scored_by != m]
    own = t[t.scored_by == m].iloc[0]
    offs = [((j % 5) - 2) * 0.07 for j in range(len(other))]
    ax.plot(other.direction_agreement, [i + o for o in offs], "o", color=GRAY, ms=5, zorder=2, **ring())
    ax.plot([own.low, own.high], [i, i], "-", color=BLUE, lw=1.4, solid_capstyle="round", zorder=3)
    ax.plot(own.direction_agreement, i, "o", color=BLUE, ms=8.5, zorder=4, **ring())
    best_other = other.sort_values("direction_agreement").iloc[-1]
    ax.annotate(f"{own.direction_agreement:.2f}", (own.direction_agreement, i), xytext=(0, 7),
                textcoords="offset points", ha="center", va="bottom", fontsize=7.5, color=INK)
    ylabels.append(f"{m} sites ({int(own.n):,})")
    keep(3, "", m, f"scored by its own model ({m})", own.direction_agreement, own.low, own.high, int(own.n))
    keep(3, "", m, f"best other model ({best_other.scored_by})", best_other.direction_agreement, best_other.low,
         best_other.high, int(best_other.n))
    keep(3, "", m, "the other 13 models, median", other.direction_agreement.median(),
         other.direction_agreement.min(), other.direction_agreement.max(), len(other))
ax.axvline(0.5, color=AXIS, lw=0.9, zorder=1)
ax.set_yticks(range(len(AI_TISSUES)), ylabels)
ax.set_ylim(len(AI_TISSUES) - 0.45, -0.6)
ax.set_xlim(0.45, 0.8)
ax.grid(axis="y", visible=False)
ax.set_xlabel("Share of the tissue's significant allelic-imbalance sites\nwhere the model predicts the observed direction")
ax.legend(handles=[Line2D([], [], ls="-", marker="o", color=BLUE, ms=8.5, lw=1.4, **ring()),
                   Line2D([], [], ls="", marker="o", color=GRAY, ms=5, **ring())],
          labels=["the tissue's own model (95% CI)", "each of the other 13 models"],
          loc="lower left", bbox_to_anchor=(0, -0.4), ncol=2, handletextpad=0.4)
save(fig, "fig3_ai_tissue.png")

# --- Figure 4: caQTL leads -----------------------------------------------------------------------------------------
CAQTL = [("Liver", "Liver caQTLs, Liver model"), ("Brain", "Brain caQTLs, Brain model"),
         ("Muscle", "Muscle caQTLs, Muscle model"), ("Ovary", "Gonad caQTLs, Ovary model"),
         ("Testis", "Gonad caQTLs, Testis model")]
SERIES = [("ChromBPNet |logFC|", "ChromBPNet |logFC|", BLUE, "o"),
          ("DeepFARM |delta|, the model's tracks", "DeepFARM |delta|", AQUA, "s"),
          ("control: ChromBPNet predicted counts, ref allele (no allele)", "the region alone (no allele)", ORANGE, "D")]
SUBSETS = [("all", "a   All leads and matched controls"),
           ("in the model's training peaks", "b   Only those in the model's training peaks")]
fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.4), sharey=True, gridspec_kw=dict(wspace=0.08))
for ax, (sub, title) in zip(axs, SUBSETS):
    for i, (m, _) in enumerate(CAQTL):
        c = read(m, "caqtl.tsv")
        c = c[c.subset == sub].set_index("score")
        for k, (score, label, col, mk) in enumerate(SERIES):
            if score not in c.index:
                continue
            r = c.loc[score]
            yy = i + (k - 1) * 0.22
            ax.plot([r.auc_low, r.auc_high], [yy, yy], "-", color=col, lw=1.3, solid_capstyle="round", zorder=2)
            ax.plot(r.auc, yy, mk, color=col, ms=6.5, zorder=3, **ring())
            keep(4, sub, m, label, r.auc, r.auc_low, r.auc_high, f"{int(r.leads)} leads, {int(r.controls)} controls")
        n = c.iloc[0]
        ax.annotate(f"{int(n.leads):,} / {int(n.controls):,}", (1, i), xycoords=("axes fraction", "data"),
                    xytext=(-2, 0), textcoords="offset points", ha="right", va="center", fontsize=7, color=INK2)
    ax.axvline(0.5, color=AXIS, lw=0.9, zorder=1)
    ax.set_xlim(0.3, 0.88)
    ax.grid(axis="y", visible=False)
    ax.set_title(title)
    ax.set_xlabel("AUC, leads against matched controls (95% CI);\nat right: leads / controls")
axs[0].set_yticks(range(len(CAQTL)), [lab for _, lab in CAQTL])
axs[0].set_ylim(len(CAQTL) - 0.5, -0.6)
axs[0].legend(handles=[Line2D([], [], ls="-", marker=mk, color=col, ms=6.5, lw=1.3, **ring())
                       for _, _, col, mk in SERIES], labels=[lab for _, lab, _, _ in SERIES],
              loc="lower left", bbox_to_anchor=(0, -0.36), ncol=3, handletextpad=0.4, columnspacing=1.5)
save(fig, "fig4_caqtl.png")

pd.DataFrame(rows_out).to_csv(os.path.join(out, "figures.tsv"), sep="\t", index=False, float_format="%.4g")
print(pd.DataFrame(rows_out).to_string(max_colwidth=60))

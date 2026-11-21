#!/bin/bash
#SBATCH --job-name=tn5_summary
#SBATCH --partition=orion
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
# Step 3: compare the Tn5 insertion bias of all conditions (<results>/qc/tn5/<condition>.tsv from
# scripts/03_tn5_check.sbatch) within and between the bias groups (samples.tsv dataset).
#   - Bias profile: base frequencies at -10..+10 around the cut, as log2 enrichment over positions +-8..10 (the
#     flanks, where Tn5's preference has faded).
#   - Similarity: Pearson r between two conditions' profiles.
#   - Strength: information content (bits) of the frequencies at -10..+10, summed.
# Writes reports/step3_tn5_check.tsv (per condition) and reports/step3_tn5_groups.tsv (mean r within and between
# groups). Submit: scripts/submit.sh --dependency=afterok:<check job> scripts/03_tn5_summary.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

in_image python - "$REPO/samples.tsv" "$RESULTS/qc/tn5" "$REPO/reports" <<'EOF'
import sys, itertools
import numpy as np, pandas as pd
samples, tn5, reports = sys.argv[1:4]
s = pd.read_csv(samples, sep="\t")
prof, rows = {}, []
for _, r in s.iterrows():
    d = pd.read_csv(f"{tn5}/{r.condition}.tsv", sep="\t").set_index("position")
    f = d[list("ACGT")].div(d[list("ACGT")].sum(axis=1), axis=0)
    flank = f.loc[[p for p in f.index if abs(p) >= 8]].mean()
    prof[r.condition] = np.log2(f / flank).values.ravel()
    ic = (2 + (f * np.log2(f)).sum(axis=1)).sum()
    rows.append(dict(condition=r.condition, group=r.dataset, reads=int(d.reads.iloc[0]), info_bits=round(ic, 3),
                     G_at_0=round(f.loc[0, "G"], 3), C_at_0=round(f.loc[0, "C"], 3)))
t = pd.DataFrame(rows)
names = list(prof)
r = pd.DataFrame(np.corrcoef([prof[n] for n in names]), index=names, columns=names)
grp = dict(zip(t.condition, t.group))
t["r_mean_same_group"] = [round(r.loc[n, [m for m in names if m != n and grp[m] == grp[n]]].mean(), 4) for n in names]
t["r_mean_other_groups"] = [round(r.loc[n, [m for m in names if grp[m] != grp[n]]].mean(), 4) for n in names]
t["r_with_bodymap"] = [round(r.loc[n, [m for m in names if m != n and grp[m] == "BodyMap"]].mean(), 4) for n in names]
t.to_csv(f"{reports}/step3_tn5_check.tsv", sep="\t", index=False)
gs = sorted(set(grp.values()))
pairs = []
for a, b in itertools.combinations_with_replacement(gs, 2):
    v = [r.loc[x, y] for x in names for y in names if x < y and {grp[x], grp[y]} == {a, b} and (a != b or grp[x] == a)]
    pairs.append(dict(group_a=a, group_b=b, pairs=len(v), r_mean=round(np.mean(v), 4), r_min=round(np.min(v), 4)))
g = pd.DataFrame(pairs)
g.to_csv(f"{reports}/step3_tn5_groups.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(t.to_string(index=False)); print(); print(g.to_string(index=False))
EOF

# Step 3 preparation: do the four groups share one Tn5 bias? (2026-11-21)

G asked what the expected way to set up the bias models is, given our data. This check measures the enzyme's
sequence preference directly from the reads of all 27 conditions.

## Summary

- **Yes, the Tn5 bias is the same in all four groups.** The cut-site preference of DevMap, gill 2026 and the
  ImmunoMap correlates 0.993 to 0.994 with BodyMap's, the same as BodyMap conditions correlate with each other
  (0.992).
- **The differences between groups are smaller than the spread inside BodyMap.** Group means differ from
  BodyMap's by at most 1.1 (DevMap), 2.2 (ImmunoMap) and 2.8 (gill) percentage points of base frequency; single
  BodyMap conditions differ from the BodyMap and DevMap mean by 0.7 to 5.1.
- **ChromBPNet's documentation says to reuse one bias model** across experiments done under similar settings,
  and to train another only when the settings change or the transfer fails its check.
- **Recommended** (waiting for G): one standard bias model for all 27 conditions, trained on BodyMap and DevMap
  pooled; each group checked in the pilot; a group's own bias model only if that check fails.

## Method

`scripts/03_tn5_regions.sbatch`, `03_tn5_check.sbatch` and `03_tn5_summary.sbatch`:
1. **Common background:** chromosome 1 minus every condition's training peaks and the blacklist, each widened by
   1,057 bp: 8,201 pieces, 37.4 Mb of 174.5 Mb. No condition has a peak there, so the reads mostly show the enzyme's
   preference, and every condition is measured in the same sequence.
2. **Cut sites:** a 20% sample of each condition's reads in those regions (52,000 to 486,000 reads). The 5' end of
   each read is shifted as ChromBPNet does for ATAC (+4 on the plus strand, −4 on the minus strand).
3. **Bias profile:** base frequencies at −10 to +10 around the cut, on the read's strand, as log2 enrichment over
   the flanks (positions ±8 to ±10).
4. **Comparison:** Pearson r between two conditions' profiles; the tables give means over pairs of conditions.

The profile is the known Tn5 pattern, palindromic around the cut: G at −4 (44%) and C at +4 (38%), A at −5 and
T at +5, T at −1 and A at +1.

## Results (`reports/step3_tn5_check.tsv`, `reports/step3_tn5_groups.tsv`)

Mean r between conditions of two groups (diagonal: within the group):

| | BodyMap | DevMap | gill 2026 | ImmunoMap |
|---|---|---|---|---|
| BodyMap | 0.992 | 0.994 | 0.993 | 0.993 |
| DevMap | 0.994 | 0.998 | 0.997 | 0.998 |
| gill 2026 | 0.993 | 0.997 | 0.999 | 0.998 |
| ImmunoMap | 0.993 | 0.998 | 0.998 | 1.000 |

| Group | Conditions | Reads used per condition | Bias strength (bits) | r with the BodyMap conditions |
|---|---|---|---|---|
| BodyMap | 16 | 126,342-310,346 | 1.17-1.26 | 0.975-0.995 |
| DevMap | 5 | 52,232-147,470 | 1.20-1.34 | 0.993-0.996 |
| gill 2026 | 3 | 84,256-268,183 | 1.18-1.29 | 0.993-0.994 |
| ImmunoMap | 3 | 403,539-485,830 | 1.41-1.43 | 0.992-0.994 |

- Three BodyMap conditions stand out a little: Gonad_Mature_Female (r 0.975 with the other BodyMap conditions),
  Muscle_Immature_Female (0.980) and Muscle_Mature_Female (0.990). The regions are the same for all, so this comes
  from those libraries. They still correlate at least 0.96 with every other condition.
- The ImmunoMap's preference is a little sharper (1.41 to 1.43 bits against 1.17 to 1.34) but has the same shape.
- A first pass measured each condition in its own background regions (jobs 1534145 and 1534146; tables in
  `<results>/qc/tn5_own_background/`). It gave the same picture: 0.993 to 0.994 between BodyMap and the others.

**Limits:** this measures the sequence preference within 10 bp of the cut, the main thing a bias model learns, but
not everything (it says nothing about fragment length or GC effects). The real test is ChromBPNet's own check of
each trained model.

## What ChromBPNet's documentation says

- README: "Bias models are generally transferable across assay types following similar protocol."
- Wiki, Bias model training: "While bias models can be transferred across experiments done under similar settings
  […], one might need to train a new bias model when the experiment conditions change."
- Wiki, FAQ 1: "Pick a pre-trained bias model that is similar in experimental setting to the current dataset. […]
  pick a bias model trained on the closest biosample or highest read depth."
- Wiki, ChromBPNet training: "If the bias model transfer has failed try a different bias model or train a custom
  bias model."

So the expected route is one bias model, from the deepest and closest data, reused; and a different one only where
the check fails. No pretrained model exists for salmon, so the standard one is trained here.

## Recommendation (for G to confirm)

1. **One standard bias model for all 27 conditions,** trained once per fold (5 models, not 20).
2. **Trained on BodyMap and DevMap pooled** (G: "the standard dataset for a background"): the same number of reads
   from each of the 21 conditions, merged; peaks called on the pool; background regions from the pool.
   - Proposed: 25 M reads per condition, 525 M in all. A single BodyMap or DevMap condition has 52 to 177 M, and
     much of that is in peaks, so the pool gives the bias model far more reads in closed chromatin.
   - If the pooled model fails its check (it must learn the Tn5 motif and no TF motif), use BodyMap only (G's rule).
3. **Each group is checked in the pilot.** The four pilot conditions are one from each group (liver = BodyMap,
   MidGastrulation = DevMap, gill, head kidney = ImmunoMap). ChromBPNet's report shows whether Tn5 bias is left in
   the corrected model.
4. **A group gets its own bias model only if its check fails.** G's earlier answer, one per lab and protocol,
   becomes this fallback.

Why this rather than four models from the start:
- The data show one enzyme preference, so four models would learn the same thing four times.
- All 27 conditions are then corrected for exactly the same bias, so differences between conditions' scores cannot
  come from different bias models.
- Gill's own model would be trained on its weak libraries. ChromBPNet keeps only background regions with fewer
  reads than a threshold set from the peaks (FAQ 2), and with weak peaks that is likely to leave few regions.

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1534140 | `03_tn5_check.sbatch` (task 1, test) | completed in 8 s |
| 1534145, 1534146 | `03_tn5_check.sbatch`, `03_tn5_summary.sbatch` (own background regions) | completed |
| 1534180 | `03_tn5_regions.sbatch` | completed: common background, 37.4 Mb |
| 1534181 | `03_tn5_check.sbatch` (array 1-27, common background) | completed, 27 of 27 |
| 1534182 | `03_tn5_summary.sbatch` | completed |

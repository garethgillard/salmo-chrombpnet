**In short:** predicts head kidney accessibility well, but its SNP effects are untested (there are no genotyped fish or
caQTL for head kidney), and this release has no scorer.

- **Accessibility:** counts r 0.645-0.681 on held-out chromosomes, among the best of the 14 models, from one condition
  of six fish.
- **Comparing treatments:** the three head kidney models (PBS, poly I:C, Vibrio) were trained separately, each on one
  treatment's six fish. A SNP that scores differently in two of them is not yet evidence of a treatment-specific effect:
  part of any difference is the models' own training noise, which has not been measured. The motifs do differ as
  expected (IRF patterns, the interferon response: 2.0% of seqlets for poly I:C, 1.6% Vibrio, 1.3% PBS), but that rests
  on one TF-MoDISco run each.
- **Scoring SNPs:** no `scorer/` here (its percentiles need held-out scores of 100,000 random SNPs, made only for the
  benchmarked models). Score with variant-scorer (below); there are no percentiles to compare against.
- No other warnings: Tn5 corrected in all five folds (1% of TF-MoDISco's seqlets Tn5-like), no sign of Ss4R leakage.

**In short:** predicts this embryo stage's accessibility fairly well, but its SNP effects are untested (no genotyped
embryos or caQTL), and this release has no scorer.

- **Data:** three pools of whole embryos, so each library mixes many genotypes and every cell type of the embryo. 57
  million reads and 123,990 peaks: with the other DevMap stages (52-86 million reads, 88,000-126,000 peaks), the least
  data of the 14 models.
- **Accessibility:** counts r 0.588-0.634 on held-out chromosomes.
- **Weaker folds:** folds 1, 2 and 4 (0.588-0.600) are less accurate than EarlySomitogenesis on the same chromosomes
  (0.613-0.636), so SNPs on chromosomes 2, 5, 6, 7, 9, 10, 11, 12, 14, 15, 17, 18, 23, 25, 26, 27 and 29 are predicted a
  little less well.
- **Comparing stages:** each DevMap stage's model was trained separately; differences between stages for one SNP include
  training noise that has not been measured.
- **Scoring SNPs:** no `scorer/` here (its percentiles need held-out scores of 100,000 random SNPs, made only for the
  benchmarked models). Score with variant-scorer (below).
- No other warnings: Tn5 corrected in all five folds (one TF-MoDISco pattern, 2% of seqlets, is a weak match to Tn5, q
  1), no sign of Ss4R leakage.

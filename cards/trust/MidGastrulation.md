**In short:** predicts this embryo stage's accessibility fairly well, but its SNP effects are untested (no genotyped
embryos or caQTL), and this release has no scorer.

- **Data:** three pools of whole embryos, so each library mixes many genotypes and every cell type of the embryo. 86
  million reads and 87,681 peaks: with the other DevMap stages (52-86 million reads, 88,000-126,000 peaks), the least
  data of the 14 models.
- **Accessibility:** counts r 0.629-0.653 on held-out chromosomes.
- **Minor:** fold 4 shows a small lift in held-out accuracy for peaks whose duplicated (Ss4R LORe) copy was in training
  (+0.035 in counts r, against +0.011 for peaks with no duplicated copy), possibly slight leakage; it does not change
  the variant scores.
- **Comparing stages:** each DevMap stage's model was trained separately; differences between stages for one SNP include
  training noise that has not been measured.
- **Scoring SNPs:** no `scorer/` here (its percentiles need held-out scores of 100,000 random SNPs, made only for the
  benchmarked models). Score with variant-scorer (below).
- No other warnings: Tn5 corrected in all five folds, no Tn5-like TF-MoDISco pattern.

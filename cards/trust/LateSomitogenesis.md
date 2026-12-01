**In short:** predicts this embryo stage's accessibility fairly well, but its SNP effects are untested (no genotyped
embryos or caQTL), and this release has no scorer.

- **Data:** three pools of whole embryos, so each library mixes many genotypes and every cell type of the embryo. 52
  million reads and 125,576 peaks: with the other DevMap stages (52-86 million reads, 88,000-126,000 peaks), the least
  data of the 14 models.
- **Accessibility:** counts r 0.608-0.634 on held-out chromosomes.
- **A weaker fold:** fold 3 (0.608) is below the other somitogenesis models on the same chromosomes (0.633-0.634):
  chromosomes 3, 13, 16, 19, 21 and 28.
- **Comparing stages:** each DevMap stage's model was trained separately; differences between stages for one SNP include
  training noise that has not been measured.
- **Scoring SNPs:** no `scorer/` here (its percentiles need held-out scores of 100,000 random SNPs, made only for the
  benchmarked models). Score with variant-scorer (below).
- No other warnings: Tn5 corrected in all five folds, no Tn5-like TF-MoDISco pattern, no sign of Ss4R leakage.

**In short:** predicts this embryo stage's accessibility fairly well, but its SNP effects can't be tested in embryos
(there are no genotyped embryos or caQTL). On the allelic imbalance of brain and liver it is right more often than
chance, but less often than those tissues' own models.

- **Data:** three pools of whole embryos, so each library mixes many genotypes and every cell type of the embryo. 52
  million reads and 125,576 peaks: with the other DevMap stages (52-86 million reads, 88,000-126,000 peaks), the least
  data of the 14 models.
- **Accessibility:** counts r 0.608-0.634 on held-out chromosomes.
- **A weaker fold:** fold 3 (0.608) is below the other somitogenesis models on the same chromosomes (0.633-0.634):
  chromosomes 3, 13, 16, 19, 21 and 28.
- **Allelic imbalance, other tissues only (12 genotyped BodyMap fish):** predicted direction right at 56.6%
  (55.3-57.9%) of 5,769 significant brain fish-sites and 59.4% (57.6-61.1%) of 2,949 liver fish-sites; the Brain and
  Liver models get 61.9% and 70.1%.
- **Fold agreement:** 0.76-0.81.
- **Comparing stages:** each DevMap stage's model was trained separately. A SNP that scores differently at two stages
  is not yet evidence of a stage-specific effect: part of any difference is the models' own training noise, and even
  the five folds of this one model agree only at r 0.76-0.81.
- **P-values** (`scorer/null.npz`): against each fold's null of 1,000,000 dinucleotide-shuffled variants, as
  Marderstein, Kundu et al. made them with variant-scorer (bioRxiv 2025,
  [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)). Of 100,000 random public SNPs, 1.2%
  reach P < 0.01 scored by the fold that held their chromosome out, and 0.7% by the mean of the five folds (the
  geometric mean of their p-values, the more conservative). That is fewer than for any BodyMap model (1.3-2.7% held
  out): here the shuffled variants' typical effects are a little larger than real SNPs'. A p-value ranks a SNP against
  shuffled sequence; it is not a false-positive rate among real SNPs.
- No other warnings: Tn5 corrected in all five folds, no Tn5-like TF-MoDISco pattern, no sign of Ss4R leakage.

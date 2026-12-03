**In short:** predicts this embryo stage's accessibility fairly well, but its SNP effects can't be tested in embryos
(there are no genotyped embryos or caQTL). On the allelic imbalance of brain and liver it is right more often than
chance, but less often than those tissues' own models.

- **Data:** three pools of whole embryos, so each library mixes many genotypes and every cell type of the embryo. 57
  million reads and 123,990 peaks: with the other DevMap stages (52-86 million reads, 88,000-126,000 peaks), the least
  data of the 14 models.
- **Accessibility:** counts r 0.588-0.634 on held-out chromosomes.
- **Weaker folds:** folds 1, 2 and 4 (0.588-0.600) are less accurate than EarlySomitogenesis on the same chromosomes
  (0.613-0.636), so SNPs on chromosomes 2, 5, 6, 7, 9, 10, 11, 12, 14, 15, 17, 18, 23, 25, 26, 27 and 29 are predicted a
  little less well.
- **Allelic imbalance, other tissues only (12 genotyped BodyMap fish):** predicted direction right at 57.6%
  (56.4-58.9%) of 5,769 significant brain fish-sites and 58.0% (56.2-59.8%) of 2,949 liver fish-sites; the Brain and
  Liver models get 61.9% and 70.1%.
- **Fold agreement:** 0.74-0.77.
- **Comparing stages:** each DevMap stage's model was trained separately. A SNP that scores differently at two stages
  is not yet evidence of a stage-specific effect: part of any difference is the models' own training noise, and even
  the five folds of this one model agree only at r 0.74-0.77.
- **P-values** (`scorer/null.npz`): against each fold's null of 1,000,000 dinucleotide-shuffled variants, as
  Marderstein, Kundu et al. made them with variant-scorer (bioRxiv 2025,
  [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)). Of 100,000 random public SNPs, 1.2%
  reach P < 0.01 scored by the fold that held their chromosome out, and 0.7% by the mean of the five folds (the
  geometric mean of their p-values, the more conservative). That is fewer than for any BodyMap model (1.3-2.7% held
  out): here the shuffled variants' typical effects are a little larger than real SNPs'. A p-value ranks a SNP against
  shuffled sequence; it is not a false-positive rate among real SNPs.
- No other warnings: Tn5 corrected in all five folds (one TF-MoDISco pattern, 2% of seqlets, is a weak match to Tn5, q
  1), no sign of Ss4R leakage.

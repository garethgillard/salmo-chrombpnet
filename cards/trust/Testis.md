**In short:** predicts testis accessibility well, but its allele effects have the weakest support of the tested models:
agreement with allelic imbalance is close to chance except for the largest effects.

- **Accessibility:** counts r 0.65-0.68, the highest of the tissue models.
- **Allelic imbalance (5 fish, 336 significant fish-sites):** right at 54.5% (49.1-59.7%); by quarter of |logFC| 48.8%,
  50.0%, 53.6% and 65.5%. Correlation with the observed allele ratio r 0.14.
- **caQTL (208 gonad caQTL leads, shared with Ovary):** |logFC| AUC 0.47 (0.42-0.51).
- **Not testis-specific on this test:** on the same fish-sites the Brain model does as well (57.7%).
- **Fold agreement:** 0.65-0.68.
- **A mislabelled library:** the library listed as Gonad_Mature_Male R3 (fish A22) does not match fish A22's genotypes,
  nor any of the 12 BodyMap fish (49% of A22's heterozygous sites show only one allele). It is testis ATAC from an
  unidentified fish: it stays in the training data, but was left out of the allelic-imbalance test.
- **P-values** (`scorer/null.npz`): against each fold's null of 1,000,000 dinucleotide-shuffled variants, as
  Marderstein, Kundu et al. made them with variant-scorer (bioRxiv 2025,
  [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)). Of 100,000 random public SNPs, 1.6%
  reach P < 0.01 scored by the fold that held their chromosome out, and 0.8% by the mean of the five folds (the
  geometric mean of their p-values, the more conservative). A p-value ranks a SNP against shuffled sequence; it is not a
  false-positive rate among real SNPs.
- Tn5 corrected (2% Tn5-like seqlets); DMRT1 and the NR5A family, gonad regulators, are among its motifs.

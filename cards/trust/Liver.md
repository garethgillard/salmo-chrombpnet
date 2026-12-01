**In short:** the best-supported model. Its predicted allele effects agree with allelic imbalance in the liver ATAC
reads of 12 genotyped fish, strongly so for large effects.

- **Accessibility:** counts r 0.63-0.65 on held-out chromosomes.
- **Allelic imbalance (12 fish, 2,949 significant fish-sites):** predicted direction right at 70.1% (68.4-71.7%): 57.8%
  in the smallest quarter of |logFC|, 88.5% in the largest. Predicted and observed allele ratios correlate at r 0.36.
- **caQTL (291 liver caQTL leads):** |logFC| AUC 0.57 (0.54-0.61), the best of the caQTL tests but modest.
- **Tissue-specific:** on the same liver fish-sites the Gill model is right at only 57.5%. Use the model of the tissue
  you care about.
- **Fold agreement:** 0.73-0.77.
- **P-values** (`scorer/null.npz`): against each fold's null of 1,000,000 dinucleotide-shuffled variants, as
  Marderstein, Kundu et al. made them with variant-scorer (bioRxiv 2025,
  [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)). Of 100,000 random public SNPs, 1.3%
  reach P < 0.01 scored by the fold that held their chromosome out, and 0.6% by the mean of the five folds (the
  geometric mean of their p-values, the more conservative). A p-value ranks a SNP against shuffled sequence; it is not a
  false-positive rate among real SNPs.
- No other warnings: Tn5 corrected (3% Tn5-like seqlets), no sign of Ss4R leakage; HNF4 and FOXA, the hepatocyte
  regulators, are among its motifs.

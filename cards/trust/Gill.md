**In short:** predicts gill accessibility fairly well, but its SNP effects are untested in gill: the gill libraries were
too shallow for the allelic-imbalance test, and there is no gill caQTL set. Treat its scores as unvalidated.

- **Accessibility:** counts r 0.58-0.63 on held-out chromosomes (mean 0.60), with Muscle and MidSomitogenesis the lowest
  of the 14 models (the others 0.61-0.68).
- **Profile shape:** the full model's profile JSD (0.553-0.558) is barely better than the Tn5 bias model's alone
  (0.562-0.565), so the model learnt little of the gill signal's shape beyond Tn5's. Trust JSD scores less than logFC.
- **Allelic imbalance:** of 1,899 fish-sites tested in the six gill libraries, only 10 were significant (direction right
  at 5), too few to judge. Over all tested fish-sites the predicted logFC follows the observed allele ratio only weakly
  (r 0.07).
- **Fold agreement:** the five folds' logFC correlate at 0.65-0.73 (mean 0.67; Liver 0.75, Brain 0.77).
- **P-values** (`scorer/null.npz`): against each fold's null of 1,000,000 dinucleotide-shuffled variants, as
  Marderstein, Kundu et al. made them with variant-scorer (bioRxiv 2025,
  [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)). Of 100,000 random public SNPs, 2.7%
  reach P < 0.01 scored by the fold that held their chromosome out, and 1.5% by the mean of the five folds (the
  geometric mean of their p-values, the more conservative). Real SNPs have larger predicted effects than shuffled
  sequence, most of all for this model. A p-value ranks a SNP against shuffled sequence; it is not a false-positive rate
  among real SNPs.
- No other warnings: Tn5 bias corrected in all five folds (3% of TF-MoDISco's seqlets Tn5-like, as for most models), no
  sign of leakage between the duplicated (Ss4R) chromosome copies.

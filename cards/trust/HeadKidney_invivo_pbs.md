**In short:** predicts head kidney accessibility well, but its SNP effects can't be tested in head kidney (there are no
genotyped fish or caQTL for it). On the allelic imbalance of brain and liver it is right more often than chance, but
less often than those tissues' own models.

- **Accessibility:** counts r 0.645-0.681 on held-out chromosomes, among the best of the 14 models, from one condition
  of six fish.
- **Allelic imbalance, other tissues only (12 genotyped BodyMap fish):** predicted direction right at 54.8%
  (53.5-56.1%) of 5,769 significant brain fish-sites and 57.0% (55.2-58.8%) of 2,949 liver fish-sites; the Brain and
  Liver models get 61.9% and 70.1%.
- **Fold agreement:** 0.65-0.73.
- **Comparing treatments:** the three head kidney models (PBS, poly I:C, Vibrio) were trained separately, each on one
  treatment's six fish. A SNP that scores differently in two of them is not yet evidence of a treatment-specific effect:
  part of any difference is the models' own training noise, and even the five folds of this one model agree only at
  r 0.65-0.73. The motifs do differ as expected (IRF patterns, the interferon response: 2.0% of seqlets for poly I:C,
  1.6% Vibrio, 1.3% PBS), but that rests on one TF-MoDISco run each.
- **P-values** (`scorer/null.npz`): against each fold's null of 1,000,000 dinucleotide-shuffled variants, as
  Marderstein, Kundu et al. made them with variant-scorer (bioRxiv 2025,
  [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)). Of 100,000 random public SNPs, 0.8%
  reach P < 0.01 scored by the fold that held their chromosome out, and 0.5% by the mean of the five folds (the
  geometric mean of their p-values, the more conservative). That is fewer than for any BodyMap model (1.3-2.7% held
  out): here the shuffled variants' effects are a little larger than real SNPs'. A p-value ranks a SNP against shuffled
  sequence; it is not a false-positive rate among real SNPs.
- No other warnings: Tn5 corrected in all five folds (1% of TF-MoDISco's seqlets Tn5-like), no sign of Ss4R leakage.

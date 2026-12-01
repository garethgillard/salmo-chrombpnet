**In short:** the weakest of the tissue models in accuracy and fold agreement, and it kept part of the Tn5 enzyme's
sequence bias; yet its allele effects agree with allelic imbalance in muscle (62%; 74% for the largest effects).

- **Accessibility:** counts r 0.56-0.63, the lowest of the 14 models (fold 4: 0.562).
- **Tn5 bias not fully removed:** folds 0-3 fail ChromBPNet's Tn5 check narrowly (0.003); fold 4 passes, yet 30% of its
  TF-MoDISco seqlets are in Tn5-like motifs, the most of any model. Take all five folds to carry part of Tn5's insertion
  preference, and be wary of a large effect when the SNP's alleles make or break a Tn5-like motif.
- **Allelic imbalance (12 fish, 282 significant fish-sites of 13,985 tested):** right at 61.7% (55.9-67.2%); by quarter
  of |logFC| 57.8%, 50.0%, 65.3% and 74.2%. One fish (A19) gives 145 of the 282 sites.
- **caQTL (125 muscle caQTL leads):** |logFC| AUC 0.51 (0.45-0.56).
- **Fold agreement:** 0.55-0.61, the lowest of the tested models: the five folds often disagree on the size of an
  effect, so a SNP's score depends more than usual on which fold scored it.
- **Tissue-specific:** on the muscle fish-sites the other tissues' models are right at 49-57%.
- MYOG, MEF2 and SIX1, the muscle regulators, are among its motifs; no sign of Ss4R leakage.

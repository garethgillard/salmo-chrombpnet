**In short:** well supported for large effects: predicted directions agree with allelic imbalance in the brain ATAC
reads of all 12 fish, from about 53% for small effects to 80% for the largest.

- **Accessibility:** counts r 0.64-0.67 on held-out chromosomes.
- **Allelic imbalance (12 fish, 5,769 significant fish-sites):** right at 61.9% (60.6-63.1%); by quarter of |logFC|
  53.2%, 54.1%, 60.5% and 79.8%. Correlation with the observed allele ratio r 0.21.
- **caQTL (469 brain caQTL leads):** |logFC| AUC 0.50 (0.47-0.52), no better than chance.
- **Tissue-specific:** on the brain fish-sites the other tissues' models are right at 56-58%.
- **Fold agreement:** 0.75-0.80, the highest of the tested models.
- **Minor:** folds 2 and 4 show a small lift in held-out accuracy for peaks whose duplicated (Ss4R LORe) copy was in
  training (+0.021 and +0.029 in counts r; peaks with no duplicated copy -0.003 and -0.008). This could be slight
  leakage between the near-identical copies. At most it makes those folds' held-out accuracy about 0.03 optimistic in
  LORe regions; it does not change the variant scores.
- Tn5 corrected (4% Tn5-like seqlets); NEUROD1, ASCL1 and RFX, neural regulators, are among its motifs.

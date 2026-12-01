**In short:** the best-supported model. Its predicted allele effects agree with allelic imbalance in the liver ATAC
reads of 12 genotyped fish, strongly so for large effects.

- **Accessibility:** counts r 0.63-0.65 on held-out chromosomes.
- **Allelic imbalance (12 fish, 2,949 significant fish-sites):** predicted direction right at 70.1% (68.4-71.7%): 57.8%
  in the smallest quarter of |logFC|, 88.5% in the largest. Predicted and observed allele ratios correlate at r 0.36.
- **caQTL (291 liver caQTL leads):** |logFC| AUC 0.57 (0.54-0.61), the best of the caQTL tests but modest.
- **Tissue-specific:** on the same liver fish-sites the Gill model is right at only 57.5%. Use the model of the tissue
  you care about.
- **Fold agreement:** 0.73-0.77.
- No other warnings: Tn5 corrected (3% Tn5-like seqlets), no sign of Ss4R leakage; HNF4 and FOXA, the hepatocyte
  regulators, are among its motifs.

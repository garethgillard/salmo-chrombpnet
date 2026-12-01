**In short:** its allele effects look promising (67% direction agreement) but rest on only 82 sites, and the model did
not fully remove the Tn5 enzyme's sequence bias, so SNPs that make or break a Tn5-like sequence may get spurious
effects.

- **Accessibility:** counts r 0.645-0.673 on held-out chromosomes.
- **Tn5 bias not fully removed:** all five folds fail ChromBPNet's Tn5 check (largest response 0.003-0.005; it passes
  below 0.003), and 22% of TF-MoDISco's seqlets in fold 4 are in Tn5-like motifs (2-4% for Gill, Liver, Brain and
  Testis). The model has learnt part of Tn5's insertion preference as if it were regulatory sequence. Be wary of a large
  effect when the SNP's alleles make or break a Tn5-like motif (fold 4's `motifs_fold4.txt` lists them), and compare
  with the Testis model.
- **Allelic imbalance (6 fish, 82 significant fish-sites of 13,525 tested):** right at 67.1% (56.3-76.3%). The ovary
  libraries are the shallowest of the BodyMap tissues, hence so few sites. Over all tested fish-sites, r 0.10 with the
  observed allele ratio.
- **caQTL (208 gonad caQTL leads):** |logFC| AUC 0.54 (0.50-0.58).
- **Fold agreement:** 0.69-0.74.
- No sign of Ss4R leakage; NR5A2 and GATA4, gonad regulators, are among its motifs.

- **Accuracy is not variant accuracy.** Counts r says how well the model predicts how open a region is on chromosomes it
  never saw. It does not say whether a SNP's predicted effect is right. Only the BodyMap models were tested on SNPs of
  their own tissue (allelic imbalance, caQTL); the head kidney and embryo models only on the BodyMap tissues' allelic
  imbalance, as there are no genotyped fish or caQTL of their own. The results are on each model's card.
- **Large effects are the reliable ones.** In the allelic-imbalance tests of Liver, Brain, Testis and Muscle, the share
  of SNPs with the right direction rose with the size of the predicted effect, from near chance (49-58%) in the smallest
  quarter of |logFC| to 65-89% in the largest. Small predicted effects are close to noise.
- **A high score is not proof that a SNP is causal.** At caQTL lead SNPs the predicted allele effect alone ranked leads
  above matched controls only weakly (|logFC| AUC 0.47-0.57 over the liver, brain, gonad and muscle caQTL), while how
  open the region is did better (0.64-0.68). Lead SNPs are often only linked to the causal variant, so this test is hard
  for any model, but it means the scores should rank SNPs for follow-up, not replace it.
- **What the model can't see:** the score comes from the reference sequence around the SNP (2,114 bp) with only that SNP
  changed, so other variants nearby, indels, and effects outside chromatin accessibility (coding, splicing, RNA
  stability) are not part of it. Each model averages over the cells of a tissue or embryo and over several fish, so an
  effect confined to a rare cell type may be diluted or missed.

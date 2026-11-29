# Step 11: significance, empirical p-values against a shuffled null

G's request (2026-11-29): add empirical p-values to the ChromBPNet variant scores, made exactly as Marderstein, Kundu
et al. 2025 made them with variant-scorer. The brief is salmo-snp's docs/CHROMBPNET.md, "Significance: p-values
against a shuffled null" (on salmo-snp's branch `claude/amazing-mendel-yr01wa`, c98cc9e, read 2026-11-29).

## Method

- One null per fold model, made by variant-scorer itself (commit 0e1e341, `tools/variant-scorer`), with the released
  files: `scripts/11_null.sbatch` runs
  `variant_scoring.per_chrom.py -l <the 100,000 random public SNPs> -sc chrombpnet -g <Ssal_v3.1 chr1-chr29 FASTA>
  -s <chrom sizes> -m <release>/folds/fold_<k>/chrombpnet_nobias.h5 -p <release>/training_peaks.narrowPeak.gz
  -o <out>/fold_<k> --no_hdf5 --total_shuf 1000000 --random_seed 1234 --merge` (not `-n 0`).
- The random public SNPs: `benchmark/caqtl/background.tsv.gz` (100,000; the set behind each release's
  `scorer/background.npz`), in variant-scorer's list format at `null/random_public.variants.tsv` (file order kept, so
  the null is reproducible from the list).
- variant-scorer draws the null variants from the list (with replacement, since the list is shorter than the null),
  shuffles each one's 2,114-bp window keeping its dinucleotides, with its own seed, puts the variant's two alleles at
  the centre, and scores it as the observed variants are. P-values (`get_pvals`): (null scores at least as extreme +
  1) / (N + 1); right tail for |logFC| and JSD, both tails (twice the smaller) for the signed logFC.
- Settings: `config.yaml` `null` (dir, base, total_shuf, random_seed).

## Pilot

- Gill fold 0 with `--total_shuf 10000`: job 1559124, submitted 20:49 on 29 November
  (`scripts/submit.sh --nice=1000 scripts/11_null.sbatch Gill 0 10000 <results>/null/pilot/Gill`). It waits for a
  GPU: the six usable ones run our training.

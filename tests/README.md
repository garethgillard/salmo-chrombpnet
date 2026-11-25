# Test inputs

`example_snps.tsv` is an example input for `scripts/predict.sh` and `scripts/chrombpnet_predict.py`, and the input
of `scripts/predict_test.sbatch`. It holds public Atlantic salmon SNPs (Ssal_v3.1) from the benchmark's random
background sample, and rows that test the input checks:

- `strong_in_peak_*`: three of the background SNPs with the largest predicted effects in accessible regions (Gill);
- `public_*`: ordinary background SNPs;
- `ssa_naming`, `chr_naming`: chromosome names `ssa25` and `chr2`;
- `swapped_alleles`: ref and alt swapped (not scored; the note says so);
- `indel`, `mitochondrion`, `chromosome_start`: not scored, each with its reason;
- `lowercase_repeat`: `public_1` again, with lower-case alleles (the same scores).

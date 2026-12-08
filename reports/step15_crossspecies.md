# Step 15: cross-species pilot, the salmon models on rainbow trout

G (2026-12-08): **"Run the cross-species pilot, but only select conditions. Start with bodymap liver and brain for
testing. Do in parallel the contribution-score tracks. Then if there's room on the cluster do the LD-expanded gill
eQTL test too. These 3 tasks are the priority before other work."**

The question: can the salmon models score rainbow trout sequence (salmo-snp's trout release), or does trout need models
of its own? Sequence models trained in one species often predict regulatory activity in a related one, because
transcription factors and their motifs are conserved (Kelley 2020, [doi:10.1371/journal.pcbi.1008050](https://doi.org/10.1371/journal.pcbi.1008050);
Minnoye et al. 2020, [doi:10.1101/gr.260844.120](https://doi.org/10.1101/gr.260844.120); Kaplow et al. 2023,
[doi:10.1126/science.abm7993](https://doi.org/10.1126/science.abm7993)). The pilot measures it for Liver and Brain, the
two BodyMap tissues with a salmon model and trout ATAC (trout has no published gill ATAC).

## Design (as proposed to G before the run)

- **Test 1, how open are trout peaks?** The salmon model's predicted counts against the observed trout ATAC counts
  over trout peaks of the same tissue: Pearson r between log(1 + observed count) and the predicted log count, as
  ChromBPNet's counts r. The yardstick is the same model on salmon peaks it never saw (held-out chromosomes).
  Leakage control: a trout peak whose salmon ortholog the model was trained on could be predicted from memory, so the
  trout peaks with an ortholog in AQUA-FAANG's comparison table are scored both by the fold model that held the
  ortholog's chromosome out and by the four that saw it.
- **Test 2, does the model see what changed?** AQUA-FAANG's comparison table aligns each salmon ATAC peak with its
  trout ortholog and with the Ss4R homeolog in each species, and says for each copy in which conditions it has a
  peak. In a pair where one copy is open in the tissue and the other is not, does the model predict the open copy
  higher? Four pair types: salmon peak and trout ortholog (ortholog_A), the salmon homeolog and its trout ortholog
  (ortholog_B), the two salmon copies (homeolog_salmon) and the two trout copies (homeolog_trout). The homeolog pairs
  share a nucleus, so the trans-acting factors are the same and only the sequence differs. Each copy is scored by the
  bias-free model (Tn5 bias removed) of the fold that held its salmon chromosome out (a trout copy: its salmon
  ortholog's).
- Cost: CPU for the trout inputs, a few GPU-hours for the predictions; report to G before anything bigger.
- If the transfer works, the next step would be scoring trout SNPs with the salmon models; if not, trout models
  (Liver first).

## Trout inputs (jobs 1582040 Liver, 1582041 Brain; `scripts/21_trout_inputs.sbatch`)

Made as the salmon tissue models' inputs were (`03_bigwig.sbatch`, `05_model_inputs.sbatch`), under
`<results>/crossspecies/trout/`:

- **Libraries:** AQUA-FAANG's trout BodyMap ATAC BAMs (nf-core/atacseq 1.2.1 on USDA_OmykA_1.1, GCA_013265735.3,
  `<crossspecies.trout_nfcore>/BodyMap/ATAC/<tissue>/results/bwa/mergedLibrary/`): all 12 of each tissue (immature
  and mature, female and male, three each), as on salmobase's trackhub and as in the salmon models' tissues.
- **Genome:** the 32 chromosomes (1-28, 30-32 and Y; 2,233,218,452 bp) of the FASTA the BAMs were aligned to,
  renamed chr1 ... chrY; AQUA-FAANG's trout blacklist (6,938 regions), renamed the same way.
- **Peaks:** MACS2 2.2.7.1 in nf-core's own container with nf-core's command (`-f BAMPE --keep-dup all --nomodel`,
  q 0.05) and the trout runs' `--macs_gsize 2070645207`, on all 12 libraries together; then the salmon training
  peaks' filter (the 32 chromosomes; peaks within 1,057 bp of the blacklist dropped):

  | Tissue | MACS2 peaks | on the 32 chromosomes | near the blacklist | kept | salmon training peaks |
  |---|---|---|---|---|---|
  | Liver | 344,467 | 340,001 | 46,133 | 293,868 | 392,222 |
  | Brain | 250,795 | 247,017 | 34,815 | 212,202 | 275,643 |

- **Cut-site bigWigs:** ChromBPNet's `reads_to_bigwig` (it estimates the reads' shift and moves each 5' end to the
  Tn5 cut site) on all 12 libraries' reads together: Liver 525,816,248 and Brain 490,080,280 read ends (mates
  counted separately). Estimated shift +0/+0 (nf-core's BAMs are unshifted), so ChromBPNet moved the ends +4/-4, as
  in every salmon bigWig. Liver's job took 1 h 01 min, Brain's 54 min (4 CPUs).

## Copy pairs (job 1582047, 36 s; `scripts/22_crossspecies_pairs.sbatch`, `crossspecies_pairs.py`)

`<results>/crossspecies/pairs/` (windows.tsv.gz, pairs.tsv.gz, summary.json), from
`/mnt/project/Aqua-Faang/manuscript/regulatory_comparison/Final_merged_ATAC_peaks_curated.txt` (read in place):

- 236,146 alignment blocks, one per salmon peak: 236,146 Ssal_A, 204,757 Omyk_A, 164,694 Ssal_B and 161,797 Omyk_B
  copies. A copy is open in a tissue when its peak was called in any of the tissue's four conditions.

  | Open in | Ssal_A | Omyk_A | Ssal_B | Omyk_B |
  |---|---|---|---|---|
  | Liver | 74,508 | 42,493 | 28,785 | 28,335 |
  | Brain | 123,599 | 51,287 | 51,989 | 34,547 |

- Each copy's window: 2,114 bp centred on the middle of its aligned stretch, so open and closed copies are placed the
  same way. 2 windows run off a chromosome end and are left out.
- Folds: 3,350 Omyk_B copies have no Ssal_B in their block, so they take Ssal_A's fold (marked).
- LORe: 53,919 blocks have a salmon copy in a LORe region (salmo-snp's `lore.tsv`, 16 regions), where the Ss4R copies
  still recombine and orthology is less clear; test 2 is also reported without them.

  | Pairs | all | discordant in Liver | discordant in Brain |
  |---|---|---|---|
  | ortholog_A (Ssal_A - Omyk_A) | 204,757 | 49,118 | 74,127 |
  | ortholog_B (Ssal_B - Omyk_B) | 158,447 | 23,785 | 31,180 |
  | homeolog_salmon (Ssal_A - Ssal_B) | 164,694 | 42,809 | 62,273 |
  | homeolog_trout (Omyk_A - Omyk_B) | 157,907 | 32,099 | 35,496 |

- 462,207 windows to predict (248,840 salmon, 213,367 trout): every window of a pair discordant in either tissue.

## Predictions (`scripts/23_crossspecies_predict.sbatch`, `crossspecies_predict.py`)

The release's fold models (`<results>/release/v1/<model>/folds/fold_<k>/`), loaded as ChromBPNet loads them; every
prediction is the predicted count of the central 1,000 bp, both strands averaged. Test 2 ran first, as it needs no
trout inputs, on the GPU the track array left free (it ran four tasks at a time during the pilot).

| Job | Part | Outcome |
|---|---|---|
| 1582056, 1582057 | both parts, one job per tissue | cancelled by ID before they started, to run test 2 while the trout bigWigs were still being made |
| 1582082 | Liver, test 2 | started 12:13 on gn-2 (RTX 8000): 271 sequences/s |
| 1582083 | Brain, test 2 | after the LD scoring job (1582042), on its GPU |
| 1582084 | Liver, test 1 | after Liver's trout inputs and test 2 |
| 1582085 | Brain, test 1 | after Brain's trout inputs and test 2 |
| 1582086 | results (`24_crossspecies_eval.sbatch`) | after all four |

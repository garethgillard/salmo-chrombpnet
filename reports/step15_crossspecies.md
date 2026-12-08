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
| 1582082 | Liver, test 2 | completed 13:03 on gn-2 (RTX 8000) in 49 min 53 s: 462,207 windows, 271-322 sequences/s (59 windows hold an N and are left out of test 2) |
| 1582083 | Brain, test 2 | completed 13:27 on gn-1 in 50 min 10 s, after the LD scoring job (1582042) |
| 1582084 | Liver, test 1 | completed 13:38 on gn-2 in 34 min 31 s (salmon peaks 17 min, trout peaks 17 min) |
| 1582085 | Brain, test 1 | completed 14:01 on gn-1 in 34 min 36 s |
| 1582086 | results (`24_crossspecies_eval.sbatch`) | completed 14:02 in 32 s |
| 1582425, 1582429 | results again | 32 s each: added the trout r with no fold that saw the ortholog, the same mix with the ortholog seen, and the trout peaks' levels by class |

GPU time: 2 h 49 min over the four prediction jobs. From 13:38 the track array ran five at a time again.

## Results

`<results>/crossspecies/results/`: results.md (all the tables), test1.tsv, test2.tsv, results.json,
test1_scatter.png, test2_accuracy.png, trout_peaks_<model>.tsv.gz (each sampled trout peak's class and predictions).

### Test 1: how open trout peaks are

Pearson r between log(1 + observed count) and the predicted log count, 30,000 peaks of each species:

| Model | Salmon peaks, held-out fold | Salmon peaks, seen folds | ChromBPNet's own test r | Trout peaks, each single fold | Trout peaks, no fold saw the ortholog |
|---|---|---|---|---|---|
| Liver | 0.659 | 0.719 (0.694-0.727) | 0.646 (0.634-0.655) | 0.641 (0.636-0.649) | **0.624** |
| Brain | 0.655 | 0.721 (0.695-0.732) | 0.652 (0.637-0.666) | 0.644 (0.627-0.663) | **0.615** |

- "Held-out fold": each salmon peak by the fold that held its chromosome out, the fair salmon number; this code gives
  about ChromBPNet's own test r. "Seen folds": the same peaks by the four folds that trained on them.
- "No fold saw the ortholog": each trout peak whose salmon ortholog is in the comparison table by the fold that held
  the ortholog's chromosome out, the others by the five folds in turn. It is the fair trout number. With the same mix
  of folds but a fold that saw the ortholog, r is 0.641 in both tissues, so memory of the salmon ortholog adds about
  0.02 (with the folds simply in turn: 0.636 Liver, 0.635 Brain).
- So **the salmon models rank trout peaks by openness about 95% as well as salmon peaks they never saw**: 0.624
  against 0.659 in liver, 0.615 against 0.655 in brain.

The leak, by the trout peak's salmon ortholog (r within a group is lower than over all peaks, as each group spans a
narrower range; compare held out with seen within a group):

| Trout peaks | Liver: n, held-out / seen folds | Brain: n, held-out / seen folds |
|---|---|---|
| ortholog open in salmon (a likely training peak) | 5,932: 0.552 / 0.583 | 14,346: 0.588 / 0.632 |
| ortholog closed in salmon | 6,180: 0.354 / 0.358 | 3,785: 0.449 / 0.454 |
| no ortholog in the table | 17,839: 0.536 (any fold) | 11,801: 0.583 (any fold) |

Openness by the same groups, mean log(1 + observed count) / mean predicted log count:

| Model | ortholog open in salmon | ortholog closed in salmon | no ortholog in the table |
|---|---|---|---|
| Liver | 6.97 / 6.57 | 6.09 / 6.04 | 6.06 / 5.92 |
| Brain | 6.62 / 6.89 | 6.03 / 6.44 | 6.13 / 6.41 |

- Trout peaks whose salmon ortholog is closed (open in trout only) are weaker than those shared with salmon, and the
  models predict them weaker too. The Brain model predicts every trout group about 0.3-0.4 higher than observed (a
  difference in scale between the two datasets, which r ignores), but keeps their order.

### Test 2: does the model pick the open copy?

Balanced accuracy (the mean of the two directions' accuracies; 0.5 is chance), 95% bootstrap interval; each copy
by the bias-free model of the fold that held its salmon chromosome out:

Pairs discordant in liver:

| Pair type | Pairs (copy 1 / copy 2 open) | Liver model | Brain model | Liver model, copy 1 / copy 2 open | GC | CpG | Median log2 open/closed |
|---|---|---|---|---|---|---|---|
| ortholog_A (salmon peak, trout ortholog) | 49,105 (36,689 / 12,416) | 0.613 (0.608-0.617) | 0.542 | 0.644 / 0.581 | 0.492 | 0.502 | 0.16 |
| ortholog_B (salmon homeolog, trout ortholog) | 23,776 (11,987 / 11,789) | 0.613 (0.607-0.619) | 0.563 | 0.609 / 0.617 | 0.502 | 0.500 | 0.12 |
| homeolog_salmon (the two salmon copies) | 42,805 (33,592 / 9,213) | 0.688 (0.683-0.693) | 0.603 | 0.751 / 0.625 | 0.518 | 0.524 | 0.49 |
| homeolog_trout (the two trout copies) | 32,093 (19,324 / 12,769) | 0.665 (0.660-0.670) | 0.600 | 0.726 / 0.603 | 0.528 | 0.525 | 0.39 |

Pairs discordant in brain:

| Pair type | Pairs (copy 1 / copy 2 open) | Brain model | Liver model | Brain model, copy 1 / copy 2 open | GC | CpG | Median log2 open/closed |
|---|---|---|---|---|---|---|---|
| ortholog_A | 74,098 (69,512 / 4,586) | 0.633 (0.626-0.641) | 0.557 | 0.626 / 0.641 | 0.508 | 0.520 | 0.16 |
| ortholog_B | 31,164 (23,985 / 7,179) | 0.635 (0.628-0.641) | 0.581 | 0.601 / 0.668 | 0.512 | 0.520 | 0.15 |
| homeolog_salmon | 62,271 (54,308 / 7,963) | 0.707 (0.701-0.712) | 0.590 | 0.739 / 0.675 | 0.552 | 0.544 | 0.54 |
| homeolog_trout | 35,481 (22,259 / 13,222) | 0.716 (0.711-0.722) | 0.620 | 0.770 / 0.663 | 0.551 | 0.546 | 0.58 |

- **Every pair type, both tissues, well above chance and above the GC and CpG baselines** (0.49-0.55).
- **Trout sequence works about as well as salmon sequence.** In pairs of the two trout copies, which share a nucleus
  so that only their sequence differs, the models reach 0.665 (Liver) and 0.716 (Brain), against 0.688 and 0.707
  for the two salmon copies.
- **The models are tissue-specific.** On every pair type in both tissues the tissue's own model beats the other
  tissue's (trout copies: 0.665 against 0.600 in liver, 0.716 against 0.620 in brain), so they use tissue-specific
  sequence, not only general openness.
- **Between species, accuracy is lower** (0.61-0.64), and above chance in both directions (salmon copy open 0.644,
  trout copy open 0.581 in liver; 0.626 and 0.641 in brain). There the two copies' labels come from two species'
  separate experiments and peak calls, so part of a discordance can be measurement rather than sequence; the two
  copies of a homeolog pair come from the same libraries.
- **Checks** (all in results.md): without LORe blocks the homeolog pairs score a little higher (salmon copies 0.707,
  trout copies 0.678 in liver; 0.729 and 0.736 in brain), the ortholog pairs the same. Homeolog pairs whose two
  copies are scored by one fold model (same_fold) score the same or higher (0.710 and 0.670 in liver, 0.725 and
  0.727 in brain), so scoring the two copies with different fold models did not decide the result.
- The predicted differences are modest: a median of 0.12-0.16 log2 between ortholog copies and 0.39-0.58 between
  homeologs.

## What it means

- **The salmon Liver and Brain models transfer to rainbow trout.** They rank trout peaks by openness about 95% as well
  as unseen salmon peaks, and in trout copy pairs they pick the open copy about as often as in salmon pairs, with the
  same tissue specificity.
- Limits: the pilot tests openness and sequence differences between whole copies, not single SNPs; a direct test of
  trout SNP effects would need trout allelic-imbalance or caQTL data, not looked for yet. Two tissues only.
- **Next, G's decision** (the plan was to report before anything bigger):
  1. the same pilot for the other models with trout ATAC on Orion: Testis and Ovary (trout BodyMap gonad), Muscle,
     the five DevMap stages (trout DevMap has all five; the comparison table has their conditions), and the three
     head kidney models (trout ImmunoMap has the same in vivo pbs, polyIC and vibrio groups, six libraries each;
     test 1 only, as the table has no head kidney columns); about 1.5 GPU-hours and an hour of CPU per model. Trout
     BodyMap gill ATAC (12 libraries, nf-core run of 2023) is also on Orion but not on salmobase's trackhub, so its
     QC is unknown here: the Gill model's test 1 only if G says the data can be used;
  2. then the salmon models' scores of trout SNPs in trout peaks, for salmo-snp's trout release (18.8 million public
     SNPs; the in-peak set and a GPU estimate first);
  3. trout models of their own only where a tissue fails the pilot.

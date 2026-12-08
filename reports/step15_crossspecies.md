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

## Predicted tracks on one region

G (2026-12-08), after asking whether the salmon models could give ATAC-like tracks for trout tissues without ATAC:
**"Run the check for those 3 tissues, Liver, Brain and Gill, on trout. Do for one chromosome region. Run as well for
the salmon orthologous region. Then check if the tracks produce match the liver and brain tracks for the corresponding
species, and between species, and then check if gill does well on trout where we don't have gill data for that
species. Make this a quick test, with some reporting on the main result and some figures showing the tracks and how
well the are matching or not matching."**

Design (`scripts/crossspecies_tracks.py`; settings `crossspecies.track_*` in config.yaml):

- **Region:** salmon chr9:65,000,000-75,000,000 (10 Mb) and its trout ortholog chr31:25,000,000-35,000,000. Chosen from
  AQUA-FAANG's aligned peaks as a stretch that maps one-to-one onto a single trout chromosome: of its 1,520 salmon
  peaks, 1,399 have their trout ortholog (Omyk_A), all on chr31 between 25.20 and 34.90 Mb in reverse order, none
  elsewhere (the other 121 have no trout ortholog in the table). No LORe region.
- **Models:** the Liver, Brain and Gill models of fold 1, which held out salmon chr9 and chr5, its Ss4R homeolog: they
  saw neither salmon copy of the region, and none of the trout region's salmon orthologs. The full models (with Tn5
  bias), as the observed tracks have it.
- **Tracks:** every 1-kb output window of each region predicted from its 2,114-bp input; per-base prediction = the
  predicted profile times the predicted count, both strands averaged; base-resolution bigWigs.
- **Matching:** in 1-kb bins over the whole region (peaks and everything between them; bins with an N in the input or
  on the blacklist left out): Pearson r of log(1 + count), predicted against observed, and how well the predicted
  track ranks the bins holding an observed peak summit (AUROC, average precision); at the observed peaks (summit
  +-500 bp, ChromBPNet's counts r); and between species at the aligned blocks (1 kb around the salmon peak and around
  its trout ortholog). The observed tracks of the other tissues are a reference: how alike two real tissues are.
- **Gill:** no trout gill data is used. The Gill model is judged as Liver and Brain are where trout data exists: by
  its predictions against salmon gill in salmon, its trout predictions against salmon gill at the orthologous blocks
  (Liver and Brain show how that relates to the trout truth), and whether its trout track follows salmon gill more
  than salmon liver or brain.

| Job | Step | Outcome |
|---|---|---|
| 1582666 | predictions (`25_crossspecies_tracks.sbatch`) | completed 15:27 on gn-2 in 8 min 06 s: six 10-Mb tracks, 73-86 s each |
| 1582667 | matching and figures (`26_crossspecies_tracks_eval.sbatch`) | completed in 27 s |
| 1582700, 1582714 | the same again | 26 s each: bins with no read in any observed track left out (unmappable), tissue specificity and its figure added |

At this job's speed the whole trout genome would take about 5 GPU-hours per model and fold.

### Results

`<results>/crossspecies/tracks/`: the six predicted bigWigs (`<species>.<model>.bw`), results.md (every table),
tracks.png, match.png, specificity.png, scatter.png. Left out: salmon 353 blacklisted bins and 76 with no read
(9,571 of 10,000 kept); trout 3 with an N, 967 blacklisted and 203 with no read (8,830 kept); 1,324 of the 1,399
aligned blocks kept.

Predicted against observed, same tissue (Pearson r of log counts; AUROC of the bins holding an observed peak summit):

| | Liver, salmon | Liver, trout | Brain, salmon | Brain, trout | Gill, salmon | Gill, trout |
|---|---|---|---|---|---|---|
| observed peaks (summit +-500 bp) | 0.639 (2,054) | 0.589 (1,500) | 0.547 (1,481) | 0.553 (1,265) | 0.656 (974) | no data |
| aligned blocks (1 kb) | 0.552 | 0.539 | 0.674 | 0.657 | 0.575 | no data |
| along the track (1-kb bins) | 0.569 | 0.487 | 0.655 | 0.491 | 0.571 | no data |
| finding the peak bins (AUROC) | 0.731 | 0.750 | 0.873 | 0.851 | 0.716 | no data |
| share of the track in its tissue's peak bins: observed / predicted | 0.46 / 0.28 | 0.42 / 0.23 | 0.60 / 0.35 | 0.45 / 0.31 | 0.16 / 0.11 | - / - |

Tissue specificity: places with a peak summit of one tissue and not the other, told apart by the two models'
predicted difference (AUROC; 0.5 = no tissue signal). At the aligned blocks the labels come from the salmon peaks.

| | Liver only vs Brain only | Liver only vs Gill only | Brain only vs Gill only |
|---|---|---|---|
| along the salmon track | 0.822 (1,183 / 718 bins) | 0.630 (1,354 / 365) | 0.864 (1,106 / 582) |
| along the trout track | 0.787 (801 / 620) | no trout gill data | no trout gill data |
| salmon peaks, salmon predictions | 0.851 (244 / 383 blocks) | 0.737 (508 / 51) | 0.866 (671 / 75) |
| their trout orthologs, trout predictions | 0.820 | 0.641 | 0.824 |
| their trout orthologs, trout's observed data | 0.875 | no trout gill data | no trout gill data |

Between species, at the aligned blocks (r of log counts over 1,324 salmon peaks and their trout orthologs):

| | Liver | Brain | Gill |
|---|---|---|---|
| observed salmon ~ observed trout | 0.741 | 0.817 | no trout data |
| predicted salmon ~ observed salmon | 0.552 | 0.674 | 0.575 |
| predicted trout ~ observed trout | 0.539 | 0.657 | no trout data |
| predicted trout ~ observed salmon, same tissue | 0.476 | 0.625 | 0.485 |
| predicted trout ~ observed salmon, the other two tissues | 0.345, 0.293 | 0.243, 0.215 | 0.342, 0.353 |
| predicted salmon ~ predicted trout | 0.794 | 0.864 | 0.729 |
| trout minus salmon, predicted ~ observed (Spearman) | 0.285 (0.237) | 0.305 (0.254) | no trout data |

What the test says:

- **At peaks, the trout tracks match trout data as well as the salmon tracks match salmon data**: r 0.589 against
  0.639 (liver) and 0.553 against 0.547 (brain) at the observed peaks, 0.539 against 0.552 and 0.657 against 0.674
  at the orthologous peaks. This is the pilot's result again, now on whole tracks.
- **Along the whole track, trout falls behind**: r 0.487 against 0.569 (liver), 0.491 against 0.655 (brain), while
  finding the peaks is about as good (AUROC 0.750 against 0.731, 0.851 against 0.873). The loss is between peaks:
  some predicted peaks the trout data don't show (the Brain model's cluster near trout chr31 29.0 Mb in tracks.png),
  and trout's own tracks carry relatively more background (42-45% of their cut sites in peak bins, against 46-60% in
  salmon), which no sequence model predicts.
- **Predicted tracks are flatter than real ones** (Liver and Brain: 23-35% of their signal in the peak bins, against
  42-60%), and two
  real tissues agree with each other more along the track (r 0.72-0.87) than a predicted track agrees with its own
  tissue (0.49-0.66): real tracks share open promoters and technical background (mappability, GC), which the model
  doesn't reproduce. So a predicted track shows where the regulatory sites are and how open, not the whole ATAC
  landscape.
- **Tissue specificity carries over to trout**: liver-only and brain-only places are told apart at 0.79 along the
  trout track (0.82 salmon); at orthologs, the trout predictions separate salmon's liver-only from brain-only peaks
  at 0.82, close to trout's own data (0.88).
- **Gill on trout, with no trout gill data: it behaves like Liver on every check.** In salmon the Gill model does as
  well as Liver (r 0.656 at peaks, 0.571 along the track, AUROC 0.716; Liver 0.639, 0.569, 0.731). Its trout
  predictions at orthologous peaks match salmon gill at r 0.485, where Liver's match salmon liver at 0.476 and trout's
  own liver data at 0.539; and they follow salmon gill more than salmon liver or brain (0.485 against 0.342 and
  0.353). Gill-only and brain-only orthologs are told apart in trout at 0.82 (salmon 0.87); gill-only and liver-only
  at 0.64 (0.74), the weakest pair in both species (gill and liver share most open sites here: their real tracks
  correlate 0.87).
- **Gill's limit is its data, not the species**: the salmon gill data put only 16% of their cut sites in peak bins
  (liver 46%, brain 60%), and the Gill model learned that flatness (11%); in tracks.png salmon's observed gill track
  looks like noise in this window. A predicted trout gill track should be about as good as the salmon Gill model, with
  the same weakness. The trout gill libraries on Orion (12, nf-core run of 2023) can't serve as a direct test: G
  (2026-12-08): "gill for trout is bad and not useable, don't consider it".
- **Changes between species are predicted weakly**: the predicted trout-minus-salmon difference at orthologous peaks
  follows the observed one at r 0.29-0.31 (Spearman 0.24-0.25), and the models see the two species' copies as more
  alike (r 0.79, 0.86) than the data do (0.74, 0.82). Most orthologous peaks change little; test 2 is the sharper
  test of the clear changes.
- One region (10 Mb, one fold) and a quick test: the numbers carry the region's own variation (the pilot's
  genome-wide trout r at peaks was 0.624 liver and 0.615 brain).

## Compared with human-mouse transfer

G (2026-12-08): "Discuss in the report how this compares with human to mouse transfer of training and prediction."

Human and mouse are where cross-species transfer of sequence models has mostly been measured. Their lineages have
evolved apart for about 90 million years (Kelley 2020); Salmo and Oncorhynchus for about 21 million (Lien et al. 2016,
[doi:10.1038/nature17164](https://doi.org/10.1038/nature17164)), both genera after the salmonid genome duplication
(Ss4R, at least 80-100 million years ago; Lien et al. 2016; Macqueen & Johnston 2014,
[doi:10.1098/rspb.2013.2881](https://doi.org/10.1098/rspb.2013.2881)). So salmon to trout is a much shorter step, and
the two genomes carry the same duplicated copies. The numbers below are from the papers' full texts (PubMed Central,
found through PubMed).

**Prediction: a model trained in one species, scored in the other.**

| Study | Model and data | Within species | Across species |
|---|---|---|---|
| Kelley 2020, [doi:10.1371/journal.pcbi.1008050](https://doi.org/10.1371/journal.pcbi.1008050) | Basenji; CAGE at held-out human TSSs, matched tissues | human outputs: r 0.75 | mouse outputs: r 0.73 |
| Chen, Fish & Capra 2018, [doi:10.1371/journal.pcbi.1006484](https://doi.org/10.1371/journal.pcbi.1006484) | 5-mer SVM; liver enhancers of six mammals | auROC 0.821 human, 0.841 mouse | human to mouse 0.811 (96.4% of mouse's own), mouse to human 0.768 (93.5%); all species pairs 96.0% on average; CNNs 79-97% |
| Cochran et al. 2022, [doi:10.1101/gr.275394.121](https://doi.org/10.1101/gr.275394.121) | liver TF ChIP-seq (CTCF, CEBPA, HNF4A, RXRA), auPRC | | a gap in both directions, wider from mouse to human; profile models "predict the peak location nearly as well as within-species models" |
| Maillard et al. 2026, [doi:10.1093/g3journal/jkag230](https://doi.org/10.1093/g3journal/jkag230) | DeepSEA, Enformer (human and mouse) on pig, cattle, chicken, sea bass | | H3K4me3 AUPRC 0.663 (chicken) to 0.765 (pig), 0.238 in the fish |
| **This pilot** | ChromBPNet; ATAC counts r at peaks | salmon held-out r 0.659 Liver, 0.655 Brain | trout r 0.624, 0.615 (about 95%) |

- The salmon models keep about 95% of their r on trout, the same order as human-mouse classifiers keep of their auROC
  (93.5-96.4% in Chen et al.) and Basenji of its CAGE r (0.73 of 0.75). The metrics differ (r of counts against auROC
  of a yes/no call), so this is a comparison of size, not a ranking. The PubMed search found no study that scored a
  ChromBPNet- or BPNet-type count model across species by counts r; Cochran et al.'s profile models are the nearest.
- Where human-mouse transfer fails, it is largely on sequence one species has and the other lacks: 89% of the human
  false positives made only by the mouse-trained TF models overlap an Alu element (a primate repeat), against 21% of
  unbound sites (Cochran et al.). Two things here are different. The salmon-trout step is about four times shorter.
  And both species' ATAC comes from one consortium's sampling design and the same pipeline (AQUA-FAANG BodyMap,
  nf-core/atacseq 1.2.1), whereas Cochran et al. saw "apparent nonbiological differences in experimental protocol or quality" between their
  human and mouse data shape the cross-species profiles. Whether trout-specific repeats make false peaks is not
  tested by test 1 (peaks only); the predicted tracks below look at whole stretches of sequence.

**Divergence between orthologs (test 2's analogue).** Kaplow et al. 2022
([doi:10.1186/s12864-022-08450-7](https://doi.org/10.1186/s12864-022-08450-7)) predicted which brain and liver open
chromatin regions stay open in other mammals from mouse-trained models: accurate, but "for clades and species not used
in training ... not as good as performance on the full test set". Minnoye et al. 2020
([doi:10.1101/gr.260844.120](https://doi.org/10.1101/gr.260844.120)) took orthologous melanoma enhancers open in only
one species: the predicted difference between species ranked the accessibility difference with Spearman 0.43. Here
the models pick the open copy of an ortholog pair 61-64% of the time and of a homeolog pair 67-72%, the same in salmon
and trout; over all the orthologous peaks of the predicted-track region (below), most of which change little, the
predicted difference follows the observed one at Spearman 0.24-0.25. All three find what changed between species to be harder to predict than how open regions are, and
predictable all the same. (The tests differ: theirs unpaired AUROC or a rank correlation, ours a paired call.)

**Training on both species.** Kelley 2020 trained one model on human and mouse together: test-set correlation rose for
55% of human and 96% of mouse DNase, ATAC and ChIP datasets, and the mouse outputs, run on human sequence, matched
human CAGE nearly as well as the human outputs (above). It split the two genomes so that "homologous regions from
different genomes did not cross splits", the leakage control that test 1 makes by fold (the salmon ortholog's
chromosome held out); without it, the trout r here was about 0.02 higher. Kaplow et al. 2022 found a model trained on
several species better than a mouse-only one on a clade neither had seen. Cochran et al.'s domain adaptation cut the
Alu false positives in 46 of 53 further datasets, but its gain was "modest in comparison to the full cross-species
gap". For salmon and trout this means: the salmon-only models already transfer, so a model trained on salmon and trout
ATAC together is a way to improve both later, not a precondition for scoring trout. ChromBPNet trains on one genome
per model, so joint training would need the two genomes and their tracks merged into one input set, with orthologous
regions kept on the same side of each split.

**Variant effects across species.** Kelley 2020 scored human variants with mouse-trained single-cell ATAC models, and
the predicted effects matched GTEx eQTL statistics in the expected tissues ("Mouse cell type accessibility predictions
show a strong and specific statistical relationship with human eQTLs"). Scoring trout SNPs with the salmon models
(next step 2) is the same use over a shorter distance. Neither the pilot nor the region test checks single-SNP
effects in trout.

## What it means

- **The salmon Liver and Brain models transfer to rainbow trout.** They rank trout peaks by openness about 95% as well
  as unseen salmon peaks, and in trout copy pairs they pick the open copy about as often as in salmon pairs, with the
  same tissue specificity.
- **Predicted trout tracks work at the regulatory sites** (one 10-Mb region): at peaks they match trout's data as well
  as salmon's predicted tracks match salmon's, and they keep the tissue differences. Along the whole track they are
  flatter than real ATAC and weaker in trout than in salmon, so they mark where and how open the sites are rather
  than replace ATAC. The Gill model behaves like Liver on every indirect check; its tracks are low-contrast in both
  species because the salmon gill data are.
- How this compares with human-mouse transfer: above.
- Limits: the pilot tests openness and sequence differences between whole copies, not single SNPs; a direct test of
  trout SNP effects would need trout allelic-imbalance or caQTL data, not looked for yet. Two tissues only.
- **Not extended.** G (2026-12-08): **"Don't extend the cross-species pilot, let's keep it to this level of testing
  for now, for the last reports."** The pilot stays at Liver and Brain, with the one-region track check, in the final
  reports. The next steps it would have led to, none of them planned, are kept here for later:
  1. the same pilot for the other models with trout ATAC on Orion: Testis and Ovary (trout BodyMap gonad), Muscle,
     the five DevMap stages (trout DevMap has all five; the comparison table has their conditions), and the three
     head kidney models (trout ImmunoMap has the same in vivo pbs, polyIC and vibrio groups, six libraries each;
     test 1 only, as the table has no head kidney columns); about 1.5 GPU-hours and an hour of CPU per model. Not
     Gill: trout BodyMap gill ATAC (12 libraries, nf-core run of 2023) is on Orion, but G (2026-12-08): "gill for
     trout is bad and not useable, don't consider it";
  2. then the salmon models' scores of trout SNPs in trout peaks, for salmo-snp's trout release. Estimate (G,
     2026-12-08: "How long do you think it'll take to score the trout snps within atac peaks, based on the salmon
     trained model?"): of the release's 18,801,055 public SNPs (rainbow_trout-USDA_OmykA_1.1-2026-11-26), 3,069,009
     (16.3%; salmon's stage 1, 17.0%) lie in a peak of at least one of AQUA-FAANG's six usable trout ATAC peak sets
     (nf-core's consensus peaks of BodyMap brain, gonad, liver and muscle, DevMap and ImmunoMap). Trout gill is left
     out (G, 2026-12-08: "gill for trout is bad and not useable, don't consider it"): the first count, job 1582809,
     had its peaks (3,211,127 SNPs with them); job 1583370 counted again without them (1 min 23 s; each set's count
     the same as before). Both scripts are beside their logs in `<results>/logs/`. At stage 1's rate (18.8-19.9
     GPU-hours per million SNPs per model, five folds; `reports/step13_public_snps.md`):

     | SNPs and models | GPU-hours | On six GPUs |
     |---|---|---|
     | every in-peak SNP, all 14 models (as salmon's stage 1) | 810-856 | 5.6-5.9 days |
     | each model on its own tissue's trout peaks (none for Gill) | 231-244 | 1.6-1.7 days |
     | every in-peak SNP, Liver and Brain | 116-122 | about 20 hours |
     | Liver and Brain on their own tissue's trout peaks | 35-37 | about 6 hours |

     The Gill model's share of the first row is 58-61 GPU-hours; its trout scores could not be checked against trout
     data. The CPU nodes can take a share, as in stage 1 (about 8,200-8,700 CPU-hours per million SNPs per model).
     SNPs per peak set: liver 1,063,974 (our pooled peaks 1,085,036), brain 808,702 (797,692), gonad 833,992, muscle
     703,822, DevMap 777,386, ImmunoMap 1,370,791. The six sets' union is 905,851 intervals covering 354 Mb;
  3. trout models of their own only where a tissue fails the pilot;
  4. predicted trout tracks, if wanted: about 5 GPU-hours per model and fold for the whole trout genome. A trout gill
     track would be the Gill model's prediction alone, with no trout gill data to check it against.

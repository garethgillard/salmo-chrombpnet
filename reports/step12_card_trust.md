# Step 12: the model cards' trust and warnings sections (2026-12-01)

G (2026-11-27): "We'll just give warnings for how well the models work in the end, how much they can be trusted."
G (2026-12-01 08:25): "Wait until all the nulls are finished." They were, at 13:48 on 1 December (step 11 report).

Drafted 13:59 for G's review; G, after reading it: **"Yes, build them"**. Built at 14:39 (last section); the upload to
salmobase waits for G's go-ahead. The plan, as drafted:

1. Each model's section below goes into `cards/trust/<Model>.md`; `scripts/release_card.py` adds it to the card, with
   the wording fixes at the end of this report.
2. The 14 releases are rebuilt (`07_release.sbatch`, seconds each; only `MODEL_CARD.md` and `SHA256SUMS` change),
   checked, dry-run, and uploaded with G's go-ahead (same upload rules as before).

Sources: the step 5 report (training, QC, Tn5, TF-MoDISco, Ss4R leakage) and the step 6 report (benchmark), and each
release's `qc.tsv` and `benchmark/summary.tsv`.

## Where it goes on the card

- A new section, **"## How far to trust this model"**, after "Benchmark" (or after "Quality on held-out chromosomes"
  for the eight models without a benchmark), before "Score your own SNPs".
- One line under the card's opening paragraph, so nobody misses it: **Trust:** the section's "In short" sentence,
  then "(see *How far to trust this model*)".
- Each section has the model's own points, then the same closing list for every model ("For every model", below).

Left out on purpose: the p-values (step 11; not published until G says so), the Synchrosmolt eQTL test (internal),
and the DeepFARM comparisons (in the step 6 report; G may want them). If the p-value files are published, each of the
five models gets one more bullet on how its null behaves (step 11's table).

## For every model (the same closing list on all 14 cards)

- **Accuracy is not variant accuracy.** Counts r says how well the model predicts how open a region is on chromosomes
  it never saw. It does not say whether a SNP's predicted effect is right. Only the BodyMap models were tested on
  SNPs (allelic imbalance, caQTL); their results are on each card.
- **Large effects are the reliable ones.** In the allelic-imbalance tests of Liver, Brain, Testis and Muscle, the
  share of SNPs with the right direction rose with the size of the predicted effect, from near chance (49-58%) in the
  smallest quarter of |logFC| to 65-89% in the largest. Small predicted effects are close to noise.
- **A high score is not proof that a SNP is causal.** At caQTL lead SNPs the predicted allele effect alone ranked
  leads above matched controls only weakly (|logFC| AUC 0.47-0.57 over the liver, brain, gonad and muscle caQTL),
  while how open the region is did better (0.64-0.68). Lead SNPs are often only linked to the causal variant, so this
  test is hard for any model, but it means the scores should rank SNPs for follow-up, not replace it.
- **What the model can't see:** the score comes from the reference sequence around the SNP (2,114 bp) with only that
  SNP changed, so other variants nearby, indels, and effects outside chromatin accessibility (coding, splicing, RNA
  stability) are not part of it. Each model averages over the cells of a tissue or embryo and over several fish, so
  an effect confined to a rare cell type may be diluted or missed.

## The 14 sections

### Gill

**In short:** predicts gill accessibility fairly well, but its SNP effects are untested in gill: the gill libraries
were too shallow for the allelic-imbalance test, and there is no gill caQTL set. Treat its scores as unvalidated.

- **Accessibility:** counts r 0.58-0.63 on held-out chromosomes (mean 0.60), with Muscle and MidSomitogenesis the
  lowest of the 14 models (the others 0.61-0.68).
- **Profile shape:** the full model's profile JSD (0.553-0.558) is barely better than the Tn5 bias model's alone
  (0.562-0.565), so the model learnt little of the gill signal's shape beyond Tn5's. Trust JSD scores less than logFC.
- **Allelic imbalance:** of 1,899 fish-sites tested in the six gill libraries, only 10 were significant (direction
  right at 5), too few to judge. Over all tested fish-sites the predicted logFC follows the observed allele ratio only
  weakly (r 0.07).
- **Fold agreement:** the five folds' logFC correlate at 0.65-0.73 (mean 0.67; Liver 0.75, Brain 0.77).
- No other warnings: Tn5 bias corrected in all five folds (3% of TF-MoDISco's seqlets Tn5-like, as for most
  models), no sign of leakage between the duplicated (Ss4R) chromosome copies.

### Liver

**In short:** the best-supported model. Its predicted allele effects agree with allelic imbalance in the liver ATAC
reads of 12 genotyped fish, strongly so for large effects.

- **Accessibility:** counts r 0.63-0.65 on held-out chromosomes.
- **Allelic imbalance (12 fish, 2,949 significant fish-sites):** predicted direction right at 70.1% (68.4-71.7%):
  57.8% in the smallest quarter of |logFC|, 88.5% in the largest. Predicted and observed allele ratios correlate at
  r 0.36.
- **caQTL (291 liver caQTL leads):** |logFC| AUC 0.57 (0.54-0.61), the best of the caQTL tests but modest.
- **Tissue-specific:** on the same liver fish-sites the Gill model is right at only 57.5%. Use the model of the
  tissue you care about.
- **Fold agreement:** 0.73-0.77.
- No other warnings: Tn5 corrected (3% Tn5-like seqlets), no sign of Ss4R leakage; HNF4 and FOXA, the hepatocyte
  regulators, are among its motifs.

### Brain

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

### Testis

**In short:** predicts testis accessibility well, but its allele effects have the weakest support of the tested
models: agreement with allelic imbalance is close to chance except for the largest effects.

- **Accessibility:** counts r 0.65-0.68, the highest of the tissue models.
- **Allelic imbalance (5 fish, 336 significant fish-sites):** right at 54.5% (49.1-59.7%); by quarter of |logFC|
  48.8%, 50.0%, 53.6% and 65.5%. Correlation with the observed allele ratio r 0.14.
- **caQTL (208 gonad caQTL leads, shared with Ovary):** |logFC| AUC 0.47 (0.42-0.51).
- **Not testis-specific on this test:** on the same fish-sites the Brain model does as well (57.7%).
- **Fold agreement:** 0.65-0.68.
- **A mislabelled library:** the library listed as Gonad_Mature_Male R3 (fish A22) does not match fish A22's
  genotypes, nor any of the 12 BodyMap fish (49% of A22's heterozygous sites show only one allele). It is testis ATAC
  from an unidentified fish: it stays in the training data, but was left out of the allelic-imbalance test.
- Tn5 corrected (2% Tn5-like seqlets); DMRT1 and the NR5A family, gonad regulators, are among its motifs.

### Ovary

**In short:** its allele effects look promising (67% direction agreement) but rest on only 82 sites, and the model did
not fully remove the Tn5 enzyme's sequence bias, so SNPs that make or break a Tn5-like sequence may get spurious
effects.

- **Accessibility:** counts r 0.645-0.673 on held-out chromosomes.
- **Tn5 bias not fully removed:** all five folds fail ChromBPNet's Tn5 check (largest response 0.003-0.005; it
  passes below 0.003), and 22% of TF-MoDISco's seqlets in fold 4 are in Tn5-like motifs (2-4% for Gill, Liver, Brain
  and Testis). The model has learnt part of Tn5's insertion preference as if it were regulatory sequence. Be wary of
  a large effect when the SNP's alleles make or break a Tn5-like motif (fold 4's `motifs_fold4.txt` lists them), and
  compare with the Testis model.
- **Allelic imbalance (6 fish, 82 significant fish-sites of 13,525 tested):** right at 67.1% (56.3-76.3%). The ovary
  libraries are the shallowest of the BodyMap tissues, hence so few sites. Over all tested fish-sites, r 0.10 with
  the observed allele ratio.
- **caQTL (208 gonad caQTL leads):** |logFC| AUC 0.54 (0.50-0.58).
- **Fold agreement:** 0.69-0.74.
- No sign of Ss4R leakage; NR5A2 and GATA4, gonad regulators, are among its motifs.

### Muscle

**In short:** the weakest of the tissue models in accuracy and fold agreement, and it kept part of the Tn5 enzyme's
sequence bias; yet its allele effects agree with allelic imbalance in muscle (62%; 74% for the largest effects).

- **Accessibility:** counts r 0.56-0.63, the lowest of the 14 models (fold 4: 0.562).
- **Tn5 bias not fully removed:** folds 0-3 fail ChromBPNet's Tn5 check narrowly (0.003); fold 4 passes, yet 30% of
  its TF-MoDISco seqlets are in Tn5-like motifs, the most of any model. Take all five folds to carry part of Tn5's
  insertion preference, and be wary of a large effect when the SNP's alleles make or break a Tn5-like motif.
- **Allelic imbalance (12 fish, 282 significant fish-sites of 13,985 tested):** right at 61.7% (55.9-67.2%); by
  quarter of |logFC| 57.8%, 50.0%, 65.3% and 74.2%. One fish (A19) gives 145 of the 282 sites.
- **caQTL (125 muscle caQTL leads):** |logFC| AUC 0.51 (0.45-0.56).
- **Fold agreement:** 0.55-0.61, the lowest of the tested models: the five folds often disagree on the size of an
  effect, so a SNP's score depends more than usual on which fold scored it.
- **Tissue-specific:** on the muscle fish-sites the other tissues' models are right at 49-57%.
- MYOG, MEF2 and SIX1, the muscle regulators, are among its motifs; no sign of Ss4R leakage.

### HeadKidney_invivo_pbs, HeadKidney_invivo_polyIC, HeadKidney_invivo_vibrio

The three head kidney cards share most of their text; each names its own numbers.

**In short:** predicts head kidney accessibility well, but its SNP effects are untested (there are no genotyped fish
or caQTL for head kidney), and this release has no scorer.

- **Accessibility:** counts r 0.645-0.681 (pbs), 0.655-0.676 (polyIC), 0.653-0.674 (vibrio) on held-out
  chromosomes, among the best of the 14, from one condition of six fish.
- **Comparing treatments:** the three models were trained separately, each on one treatment's six fish. A SNP that
  scores differently in two of them is not yet evidence of a treatment-specific effect: part of any difference is the
  models' own training noise, which has not been measured. The motifs do differ as expected (IRF patterns, the
  interferon response: 2.0% of seqlets for poly I:C, 1.6% vibrio, 1.3% PBS), but that rests on one TF-MoDISco run
  each.
- **Scoring SNPs:** no `scorer/` here (its percentiles need held-out scores of 100,000 random SNPs, made only for the
  benchmarked models). Score with variant-scorer (below); there are no percentiles to compare against.
- No other warnings: Tn5 corrected in all five folds (Tn5-like seqlets 1% pbs, none polyIC and vibrio), no sign of
  Ss4R leakage.

### LateBlastulation, MidGastrulation, EarlySomitogenesis, MidSomitogenesis, LateSomitogenesis

The five DevMap cards share most of their text; each names its own numbers and points.

**In short:** predicts this embryo stage's accessibility fairly well, but its SNP effects are untested (no genotyped
embryos or caQTL), and this release has no scorer.

- **Data:** three pools of whole embryos, so each library mixes many genotypes and every cell type of the embryo.
  52-86 million reads and 88,000-126,000 peaks: the least data of the 14 models.
- **Accessibility:** counts r on held-out chromosomes: LateBlastulation 0.615-0.641, MidGastrulation 0.629-0.653,
  EarlySomitogenesis 0.613-0.638, MidSomitogenesis 0.588-0.634, LateSomitogenesis 0.608-0.634.
- **Comparing stages:** as for the head kidney treatments, each stage's model was trained separately; differences
  between stages for one SNP include training noise that has not been measured.
- **Scoring SNPs:** no `scorer/` here (as for head kidney). Score with variant-scorer (below).
- Model-specific points:
  - **MidGastrulation:** fold 4 shows a small lift in held-out accuracy for peaks whose duplicated (Ss4R LORe) copy
    was in training (+0.035, against +0.011 for peaks with no duplicated copy), possibly slight leakage; it does not
    change the variant scores.
  - **MidSomitogenesis:** folds 1, 2 and 4 (0.588-0.600) are less accurate than EarlySomitogenesis on the same
    chromosomes (0.613-0.636), so SNPs on chromosomes 2, 5, 6, 7, 9, 10, 11, 12, 14, 15, 17, 18, 23, 25, 26, 27 and
    29 are predicted a little less well.
  - **LateSomitogenesis:** fold 3 (0.608) is below the other somitogenesis models on the same chromosomes
    (0.633-0.634): chromosomes 3, 13, 16, 19, 21 and 28.
  - **EarlySomitogenesis and MidSomitogenesis:** one TF-MoDISco pattern each (2% of seqlets) is a weak match to Tn5
    (q 0.1 and 1); both pass the Tn5 check in all folds. LateBlastulation, MidGastrulation and LateSomitogenesis have
    no Tn5-like pattern.
- Tn5 corrected in all five folds of all five stages.

## Wording fixes in every card (`scripts/release_card.py`)

Found while building the releases (step 6 report); made with the trust sections.

1. **The Tn5 note.** Now: "'corrected' when every Tn5 motif's mean response of the bias-free model is below 0.003".
   ChromBPNet (`marginal_footprinting.py`) inserts each of five Tn5 motifs into background regions, averages the
   bias-free model's predicted profile over the regions, and takes that profile's maximum, rounded to three decimals.
   New: "Tn5 bias: ChromBPNet's check inserts each of five Tn5 motifs into background regions of the test chromosomes
   and takes the largest value of the bias-free model's profile, averaged over the regions (rounded to three
   decimals; a flat profile is 0.001). 'corrected' when all five are below 0.003; the column gives the largest." This
   also explains Ovary fold 0's "uncorrected (at most 0.003)".
2. **The licence line** says "The models and the scorer" on the eight cards without a scorer (the three head kidney
   and five DevMap models). New: "The models" there.
3. **Background regions.** The data section says "ChromBPNet's GC-matched non-peak regions per fold" on every card,
   but Liver, Testis and Ovary match their background to 150,000 of their training peaks and Muscle to 60,000
   (step 5 report, "the background"): their full peak sets are too many or too GC-rich to match closely. New for
   those four: "ChromBPNet's non-peak regions per fold, GC-matched to <n> randomly sampled training peaks (for a close
   GC match)".
4. **Testis's data table** gives Gonad_Mature_Male as R1-R3 (fish A19, A20, A22). New: a line under the table,
   "R3's library does not match fish A22's genotypes (see *How far to trust this model*)."

## Built (2026-12-01)

- **Files:** `cards/trust/<Model>.md` (14; each model's section from the draft above, its own numbers filled in for the
  head kidney and DevMap models), `cards/common_trust.md` (the closing list) and `cards/data_notes/Testis.md` (the A22
  line under Testis's data table). `scripts/release_card.py` adds them: the **Trust:** line under the opening
  paragraph, "## How far to trust this model" after the benchmark (or after the quality notes), then "**For every
  model:**" and the closing list; it stops if a model has no trust file. With the four wording fixes (Tn5 note,
  licence line, background wording, Testis's note). Commit 82f4eb9.
- **Two small changes from the draft's wording:** the closing list's first bullet ends "their results are on their
  cards" (the draft's "on each card" read oddly on the cards without a benchmark), and the Trust line drops the
  sentence's full stop before "(see *How far to trust this model*)".
- **salmobase/README.md** now sends readers to the trust section ("read the model card's "How far to trust this
  model" section first") and lists it among the card's contents.
- **Preview** (in the scratchpad, before any rebuild): the 14 cards, each with one trust section; "and the scorer" only
  on the six cards with a scorer; the matched-peak background on Liver, Testis, Ovary (150,000) and Muscle (60,000);
  no Orion paths, user names or eQTL mentions; `qc.tsv` byte-identical to the releases'. Before rebuilding, each
  model's scorer files and benchmark tables were checked identical to its release's, and each release's SHA256SUMS
  to the salmobase share's copy (what the server has).
- **Rebuilt:** `scripts/submit.sh --nice=1000 scripts/07_release.sbatch <model>`, jobs 1564089-1564102 (Gill, Liver,
  Brain, Testis, Ovary, Muscle, the three head kidney and the five DevMap models in that order), all COMPLETED on
  cn-37 in 13-17 s, submitted 14:39, done 14:39:31.
- **Checks** (all 14 pass): `sha256sum -c` OK; every SHA256SUMS line but MODEL_CARD.md's equals the salmobase share's
  copy, with the same number of files (30-31 and 15), so only the card changed; each card equals its preview apart
  from the commit line (82f4eb9); one trust section; no private paths.
- **Dry runs** (login-03): `scripts/08_salmobase_sync.sh <the 14>` (log
  `<results>/logs/salmobase_sync_dry_cards_20261201_1441.log`): checksums OK for each; every file is listed, because
  the rebuild gave the copies new timestamps (`<f..t......`, same size); rsync's delta transfer sends only checksums
  for those, so little beyond the 14 cards crosses the network (the staging copy in the share rewrites about 7.7 GB
  on Orion); nothing deleted; the server has 1.2 TB free. `MODE=dry scripts/08_salmobase_readme.sh`: README.md and
  README.html changed.
- **Upload: waits for G's go-ahead.** Then, on a login node, as background tasks:
  `setsid -w env MODE=run scripts/08_salmobase_sync.sh <the 14> > <results>/logs/salmobase_sync_cards_<YYYYMMDD_HHMM>.log 2>&1`
  and `MODE=run scripts/08_salmobase_readme.sh`; then MODEL_CARD.md and SHA256SUMS of each model checked over HTTPS.

## ENA accessions on the cards (2026-12-01)

G (after the build above): "Can you add also to the model card the ena accession numbers to samples for traceability".

- **`scripts/ena_libraries.py`** (run on login-03; it reads ENA's portal API) writes `cards/ena_libraries.tsv`: each
  training library's ENA project, run, experiment and BioSample, with ENA's library name and sample alias. It matches
  each library (samples.tsv's condition and replicate) through the design file of its BAM's nf-core run: BodyMap
  (PRJEB47408) by the NMBU library code in the FASTQ name (ENA's library_name), DevMap (PRJEB51854) and ImmunoMap
  (PRJEB50077) by the run accession in the FASTQ name.
- **87 libraries** in the 27 conditions the models use: 81 with an ENA run (48 BodyMap, 18 ImmunoMap in vivo, 15
  DevMap). The six 2026 gill libraries (the Gill model) are not in ENA yet; each gets its fish's BodyMap gill
  BioSample (sample alias `SSA_NMBU_<fish>_Gi`) and no run.
- **Checks, all passed:** every library matched once and to its dataset's project; for BodyMap, ENA's fish and tissue
  equal conditions.tsv's fish in replicate order and the condition's tissue (so Gonad_Mature_Male R3 is A22's library
  in ENA too: the mismatch with A22's genotypes, on the Testis card, is in the reads, not the labels); for ImmunoMap,
  ENA's fish number equals the replicate. The DevMap samples are pools of 40, 30, 20, 10 and 5 embryos (LateBlastulation
  to LateSomitogenesis).
- **The card:** under the data table (and Testis's A22 line), "Libraries, with their raw reads in ENA (<project>):" and
  a table of condition, replicate, fish (or pool), ENA run, experiment and BioSample, each linked to the ENA browser.
  Gill's says the libraries were made in 2026 from the same fish and are not in ENA yet, with each fish's gill
  BioSample. Commit 6cd66ed.
- **Preview:** the 14 cards differ from the 14:39 build only by the table; no Orion paths, user names or eQTL mentions.
- **Rebuilt:** jobs 1564215-1564228 (same order as before), all COMPLETED 14:52 in 18-22 s. Checks as before, all 14
  pass (checksums; only MODEL_CARD.md differs from the salmobase share; each card equals its preview).
- **Dry runs** (14:53, log `<results>/logs/salmobase_sync_dry_cards_ena_20261201_1453.log`): checksums OK for all 14,
  nothing deleted; the README's dry run as before.

## On salmobase (2026-12-01 15:01)

G: **"Yes, upload them"** (the 14 cards and the README).

- **Releases:** `setsid -w env MODE=run scripts/08_salmobase_sync.sh <the 14>` on login-03 as a background task,
  14:57:33-15:00:57, exit 0 (log `<results>/logs/salmobase_sync_cards_20261201_1457.log`). Each release was staged in
  the salmobase share and sent; rsync's delta transfer sent 0.29-0.42 MB per model (the cards and checksums of
  unchanged files). Every server copy matches its SHA256SUMS; nothing was deleted.
- **README:** `MODE=run scripts/08_salmobase_readme.sh` on login-03, 14:57:40 (log
  `<results>/logs/salmobase_readme_20261201_1457.log`): README.md and README.html sent; the server's copies match the
  share's.
- **Over HTTPS:** for all 14 models, MODEL_CARD.md and SHA256SUMS equal Orion's release, the card's checksum is the
  one in SHA256SUMS, and the card has one trust section and a BioSample link per library (3-12). README.md and
  README.html equal the share's copies, and README.md points to the trust section.
- **A second dry run** (15:01, log `<results>/logs/salmobase_sync_dry_after_cards_20261201_1501.log`) transfers 0
  files for every model and deletes nothing.

## DOI links and Muscle's P-values bullet (2026-12-01 21:42)

- The P-values bullet of the five cards with nulls now cites Marderstein, Kundu et al. with DOI links (bioRxiv 2025,
  [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6); found on PubMed). 058001a.
- Muscle's card gained its P-values bullet (2.1% held out, 1.0% mean of five). Its extra sentence: an effect from the
  Tn5 bias can still reach a small p-value. 5931e7f.
- All six cards were rebuilt and uploaded at 21:42, and checked over HTTPS (step 11 report, "Muscle's p-values on
  salmobase").
- Still to come: the eight head kidney and DevMap cards. Their trust texts say "this release has no scorer". That
  changes with their scorer files and nulls (step 6 report, last section).


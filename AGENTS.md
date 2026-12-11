# salmo-chrombpnet: starting brief (2026-11-21)

This brief starts a new repository and a new chat on Orion, NMBU's HPC cluster. Copy it into the new repository as
`AGENTS.md`, and add a `CLAUDE.md` containing the single line `@AGENTS.md`, as salmo-snp does. It holds everything
known when the work started: the goal, the decisions made, the data and where it is, the plan, and what to hand back
to salmo-snp. Keep it up to date as the work goes on: this file is the project's memory, because a new chat knows
nothing else.

Owner: NMBU. Maintainer and decision-maker: Gareth Gillard (G). Main project:
[garethgillard/salmo-snp](https://github.com/garethgillard/salmo-snp), which scores salmon SNPs and runs the web
portal. This repository only makes the scores; salmo-snp shows them.

## Goal

Score every public Atlantic salmon SNP (assembly Ssal_v3.1) for its predicted effect on chromatin accessibility in
each of the 27 AQUA-FAANG conditions. The scores come from ChromBPNet models, one per condition, trained on the
AQUA-FAANG ATAC-seq. salmo-snp then shows them as a variant-score layer (its ROADMAP I15 and I16). They feed SNP chip
and panel design, fine-mapping priors and breeding work: they rank which SNPs are likely to change regulation, and in
which tissue.

Why ChromBPNet (G, 2026-11-21, after comparing it with retraining DeepFARM and with a CADD-like score):
- It models ATAC read counts at single-base resolution.
- It removes the Tn5 enzyme's sequence bias with a separate bias model, so a variant's effect reflects the TF binding
  sites it breaks rather than the enzyme.
- It is small, yet competitive with much larger models at predicting variant effects on accessibility, including
  caQTLs.
- Its contribution scores show which base of which motif a SNP hits.
- Models transfer poorly between cell types, so one model per condition is the right design, and AQUA-FAANG has 27.

Done means:
1. Each condition's model passes ChromBPNet's own QC on held-out chromosomes. Its bias model shows no TF motifs.
2. The scores enrich for caQTL lead SNPs and agree with allelic imbalance, measurably better than salmo-snp's current
   evidence (chromatin states and the JASPAR motif rule). Details are under "Evaluation" below.
3. The score files are handed back in salmo-snp's format, with a method note, a citation and a licence (see "What to
   hand back to salmo-snp").

Not part of this work:
- No breeder data is used here: no company genotypes and no GWAS results. Those stay with G.
- salmo-snp never runs TensorFlow. The public SNPs are precomputed here and loaded as files. Since 2026-11-24 (G),
  SNPs missing from them are scored with this repository's scorer, which runs the models through ONNX.
- DeepFARM retraining and a CADD-like score come later. The CADD-like score may then use these scores as features.

## Decided (G, 2026-11-21)

- ChromBPNet first; retrained DeepFARM and a CADD-like score later.
- The work runs on Orion, in its own git repository, with its own chat. The data are on Orion.
- Assembly Ssal_v3.1 with chromosomes named "1" to "29" (Ensembl naming), the same as the AQUA-FAANG data and
  salmo-snp.
- ChromBPNet needs read alignments: BAM files, fragment files or tagAlign files. The salmobase bigWigs will not work.
  - nf-core's bigWigs are fragment coverage scaled to a million reads. Each fragment is spread over its whole length
    and the counts are no longer whole numbers.
  - ChromBPNet learns from the exact Tn5 cut sites (the read ends, shifted) and their integer counts. Its bias model
    and its profile output depend on both.
  - Its training commands accept only `-ibam`, `-ifrag` or `-itag`. A bigWig is only used as the observed data for its
    QC.
- **Repository** (question 1, G, 2026-11-21): `garethgillard/salmo-chrombpnet`, private; G made it. The licence is
  still open (see question 1).
- **Where things live** (G, 2026-11-21):
  - Git repository: `~/git/salmo-chrombpnet/` (`/mnt/users/garethg/git/salmo-chrombpnet`, remote
    `git@github.com:garethgillard/salmo-chrombpnet.git`). Only code, config, `samples.tsv` and small reports go here.
  - Results: `/mnt/project/ELIXIR/salmo-chrombp/`. Anything later steps reuse or that we keep goes here: merged BAMs,
    peaks, folds, the ChromBPNet image, models, QC reports, variant scores and the files for salmo-snp.
  - Temporary files while running: `/mnt/ScratchProjects/ELIXIR/salmo-chrombp/`. Job working files, caches
    (`APPTAINER_CACHEDIR` and `TMPDIR` point there) and anything a job can recreate. Copy results to the project folder
    when a job finishes; assume scratch can be cleaned.
  - The three paths are defined once, in `config.yaml`, and every script reads them from there through
    `scripts/lib.sh`.
- **Gill lab** (G, 2026-11-21): the 2026 gill ATAC libraries were made at CIGENE, NMBU.
- **Weak replicates stay** (G, 2026-11-21): Gonad_Mature_Male R2, Muscle_Mature_Female R3 and Muscle_Mature_Male R2
  (TSS enrichment 1.09 to 1.33) are kept, as the table says. Only the gill replicates are chosen by quality.
- **Never copy AQUA-FAANG files into the ELIXIR project folder** (G, 2026-11-21), to save space there: link to them.
  Only files made here are stored in `<results>`.
  - `<results>/bams/<condition>.bam` (and `.bai`) is a symbolic link:
    - to nf-core's merged-replicate BAM (`mergedReplicate/*.mRp.clN.sorted.bam`) where it holds exactly the chosen
      replicates (25 conditions, checked by read group and read count);
    - to the replicate BAM where only one is used (Gill_Mature_Male R3).
  - Only Gill_Immature_Female (R2 and R3 of 3) is a real `samtools merge`, stored in `<results>/bams/`.
  - `<results>/bams/replicates/<condition>_R<n>.bam` links to each replicate BAM used.
  - The links need the AQUA-FAANG nf-core results to stay where they are. If they move, rerun
    `scripts/01_inventory.sbatch` and `scripts/01_condition_bams.sh`.
- **Bias models** (question 2, G, 2026-11-21; replaced the same day by "One standard bias model" below, and now
  the fallback): one bias model per lab and protocol, each checked by its QC:
  - BodyMap 2020 (NMBU);
  - the re-made gill libraries of 2026 (CIGENE, NMBU, new protocol);
  - DevMap (Roslin);
  - ImmunoMap (Aberdeen).

  If a group's own bias model fails QC, use the BodyMap one or a pretrained ENCODE ATAC bias model, and say so.
- **One standard bias model, from all conditions** (G, 2026-11-21): "go ahead with one standard bias model from
  all condition".
  - Read as: one bias model, trained on reads pooled from all 27 conditions and used for all 27. If G meant
    BodyMap + DevMap only as the source, change `bias.pool_datasets` in `config.yaml` and rerun the pool steps.
  - How it got here:
    - G first said "one bias model per lab and protocol is fine" (question 2).
    - G then said "BodyMap and DevMap will be the standard dataset for a background. If we can't take both, then
      only BodyMap", and asked what the expected thing to do is.
    - The check (`reports/step3_tn5_check.md`) showed the Tn5 cut-site preference is the same in all four groups.
      ChromBPNet's documentation says to reuse one bias model across experiments done under similar settings.
  - The pool: 25 M reads from each condition (675 M in all), seed 42; peaks and background regions made from the
    pool; one model per fold. Settings: `bias` in `config.yaml`.
  - Fallbacks, in order:
    - If the model fails its check (it must learn the Tn5 motif and no TF motif), lower the bias threshold factor
      as ChromBPNet's FAQ says.
    - Then pool only BodyMap + DevMap, then only BodyMap (G's earlier rule).
    - A group gets its own bias model only if its pilot model still shows Tn5 bias.
- **Pilot on fold 4** (question 7, G, 2026-11-21): fold 4 has the most test peaks in LORe regions whose partner is in
  training (24.6%; fold 0 has 1.5%), so the pilot can measure Ss4R leakage.
- **SLURM account `biovit_elixir`** (question 8, G, 2026-11-21) for all of this project's jobs (`slurm.account` in
  `config.yaml`; `scripts/submit.sh` adds it).
- **Parquet reader: DuckDB** (question 9, G, 2026-11-21): the simplest option for now. DuckDB's official
  command-line binary, pinned, in `<results>/tools/`.
- **Raw SNP counts from the source datasets** (G, 2026-11-21): add a step that gets the variant sites and their
  allele counts from the public datasets the way salmo-snp's `snpdata fetch` does (see step 2b in the Plan), rather
  than only reading the salmo-snp release tables.
- **Full run alongside the variant tests** (G, 2026-11-24, "Run both in parallel"): after the pilot's QC and
  leakage check, the full training (27 conditions x 5 folds) started at once, while the pilot's variant tests (caQTL
  leads, allelic imbalance, scoring speed) run. Scoring the full variant set waits for those tests and question 4.
- **Allelic-imbalance settings** (G, 2026-11-24, the recommended options; `allelic_imbalance` in `config.yaml`):
  - het sites: DR2 >= 0.8 in the 12-fish VCF, and GP(0/1) >= 0.9 in that fish;
  - at least 10 reads of the two alleles in that fish; binomial test against 50:50 per fish and site,
    Benjamini-Hochberg FDR 10%;
  - reference mapping bias: the in-silico allele check (reads carrying each allele, mapped with nf-core's bwa; keep
    only sites where both alleles map back equally), not WASP remapping.
- **salmo-snp integration** (G, 2026-11-24: G's plan, recorded with Claude's notes on G's "Yes, add it"; details in
  "What to hand back to salmo-snp", items 6-11, Plan step 7 and question 10):
  - Precompute the public SNPs in each salmo-snp build, and score SNPs added in later builds with the same models.
  - Add a genome-wide track of what is affordable: contribution scores over the peaks (ChromBPNet has no attention
    scores; contribution scores are its equivalent). Scoring every possible base change is not affordable: 2.5 Gb x
    3 changes x 27 models at 13.65 ms is about 770,000 GPU-h.
  - On the server: a user can score one SNP at a time on the server's CPU, for SNPs missing from the public table.
  - In the local package: an snpscore option scores the user's own SNPs with our models on the user's GPUs (for
    companies, or a small set from an experiment).
- **This repository's role, and new data** (G, 2026-11-24):
  - It serves the models, the test data, the validation metrics and reports, the scored SNP dataset, the track data,
    and a function for salmo-snp to run the models (hand-back items 6-11).
  - New ATAC data must be addable as it arrives, without redoing the existing models (hand-back item 10).
  - It needs a good benchmarking dataset and test (Evaluation, "Benchmark and QC plan").
- **Models per tissue** (G, 2026-11-24): one model per tissue with its conditions' reads merged, except where merging
  loses biology G wants: the gonads split into Ovary and Testis, the three head kidney in vivo treatments apart, and
  the five DevMap stages apart. 14 models x 5 folds (`models.tsv`, config.yaml `train.models`), run `tissue`.
  - Order for training and testing: BodyMap and gill first, then ImmunoMap, DevMap last.
  - G first asked whether the four liver condition models were within about an hour of finishing, to compare them.
    They were not (at least 17 hours until one fold had all four), so the per-condition run was stopped as G said
    (2026-11-24 14:26). Its finished models stay in `<results>/models/main`.
  - Merged inputs without merged BAMs (no copies of AQUA-FAANG BAMs): the bigwig is the sum of the conditions'
    bigwigs, and MACS2 calls the peaks on all their BAMs at once with nf-core's command
    (`scripts/05_model_inputs.sbatch`).
- **No DeepFARM retraining** (G, 2026-11-24): DeepFARM is compared only as published, on the chromosomes it held out.
- **Assembly: Ssal_v3.1** (G, 2026-11-24: "Continue with v3.1, as all our other data for testing is to that genome").
  - The models transfer to fSalSal1 (AQUA-FAANG's remap, published 2026-11-23) by sequence: cut the windows from
    fSalSal1. Coordinates, peaks, tracks and score tables are redone, and alleles are swapped where fSalSal1's base
    is v3.1's alt.
  - An fSalSal1-trained model only if a later one-model check shows a gain.
- **Stop before scoring the public SNPs** (G, 2026-11-24): G will add to the SNP set first. Lifted 2026-12-02 evening
  (G: "Yes start the public SNP scoring then", with salmo-snp's brief): the SNPs of salmo-snp release
  atlantic_salmon-Ssal_v3.1-2026-11-26, all 14 models, step 13 report. The brief asks for the estimate to G before
  any long run: stage 1 (the 1,581,500 in-peak SNPs, 447 GPU-hours) waits for G's word after the pilot.
- **GPU use, order and releases** (G, 2026-11-24: "try not to hog all the gpus if there are queued jobs. Be efficient
  and respectful"; "gill especially"; "publish the models as we go in steps"):
  - training uses at most 6 GPUs at once (`train.max_running`, about half of Orion's), at Nice 1000, so other users'
    queued jobs and this project's short jobs take freed GPUs first;
  - Gill trains first (its own wave), then the rest of BodyMap, then ImmunoMap, DevMap last;
  - each model is scored, tested and packaged as soon as its five folds finish (`scripts/06_bench_submit.sh`,
    `07_release.sbatch`). Publishing outside Orion waits for G's go-ahead.
- **Licence of the released models** (G, 2026-11-24: "PolyForm NC, as salmo-snp"): PolyForm Noncommercial 1.0.0,
  copyright NMBU, with salmo-snp's Required Notice (`LICENSE_MODELS`, a copy of salmo-snp's LICENSE, goes into every
  release folder as LICENSE). Free for noncommercial use; commercial use (e.g. breeding companies) needs NMBU's
  permission, as for salmo-snp. The model cards say so.
- **Licence of the repository** (G, 2026-12-11: "Go with the polyform noncommericial like the salmo-snp repo"): the
  code is under PolyForm Noncommercial 1.0.0, copyright NMBU (`LICENSE`, the same text as `LICENSE_MODELS` and
  salmo-snp's LICENSE). Contributions come under `CLA.md`, salmo-snp's agreement for this project, accepted by a
  comment on the first pull request; there is no automated check like salmo-snp's `cla.yml`. `CONTRIBUTING.md` says
  how to contribute, and the README's Licence section sums it up.
- **Serving the data products** (G, 2026-11-24: "the data produce we'll serve by uploading to the salmobase server
  datafiles location"): models, score tables and tracks go to the salmobase server's datafiles, by
  `scripts/08_salmobase_sync.sh`, into `datafiles/datasets/chrombpnet/AtlanticSalmon/<version>/<model>/` (G,
  2026-11-24: "Put it under datasets/ChromBPNet instead" of the proposed datasets/Aqua-Faang/chrombpnet, "or you can
  use lowercase for this"; "Add to the path AtlanticSalmon before a model version").
  - Each upload only with G's go-ahead; MODE=dry first. From a login node, as a background task. Stage 1's score
    files went up without asking, each model's once its checks passed (G, 2026-12-04: "When a tissue is
    successfully finished you can upload it to salmobase as you go"; `reports/step13_public_snps.md`); other
    uploads still wait for G's word.
  - rsync -rlt --chmod=D755,F644, never --delete; staged in the salmobase share on Orion; the server's copy checked
    against each release's SHA256SUMS.
- **Fish A22's testis library is left out of the tests** (G, 2026-11-27: "Rerun the tests without the A22 testis
  sample, then upload that"): `AtlanticSalmon_ATAC_Gonad_Mature_Male_R3`, labelled fish A22, matches none of the 12
  fish's genotypes (Testis's tests, `reports/step6_benchmark.md`). The benchmark's allelic-imbalance test skips it
  (config.yaml `allelic_imbalance.exclude_libraries`; the summary table and the card name it). Training keeps it: its
  reads are still testis ATAC.
- **Warnings, not retraining** (G, 2026-11-27: "We'll just give warnings for how well the models work in the end, how
  much they can be trusted"): when all the models are done, each model card gets a section on how far to trust the
  model, from its QC and benchmark (for example Testis's weak allelic imbalance, Ovary's Tn5 check, Brain's weak LORe
  hint, caQTL and eQTL results near chance). Weak spots found along the way are recorded for it, not fixed by
  retraining. The uploaded releases are then updated with the new cards (same upload rules). G kept this after
  TF-MoDISco found 22% (Ovary) and 30% (Muscle) of seqlets in Tn5-like motifs: "Upload both" (2026-11-28, Ovary and head
  kidney (pbs)), so Ovary went up with its Tn5 warning still to come; Muscle too ("Yes, upload it", 2026-11-28). When: G
  (2026-12-01 08:25), "Wait until all the nulls are finished": draft the sections (for G's review) once the null array's
  25 tasks and Testis's and Ovary's summary and scorer files are done, not before. All were done 13:48 on 2026-12-01.
  **Drafted (2026-12-01 13:59): `reports/step12_card_trust.md`**, the 14 sections, a closing list shared by every card,
  where they go, and four wording fixes (Tn5 note, licence line without a scorer, background wording, Testis's A22
  line). G (1 December, after the draft): "Yes, build them". Built 14:39: `cards/trust/<Model>.md`,
  `cards/common_trust.md`, `cards/data_notes/Testis.md`, `release_card.py` (commit 82f4eb9); releases rebuilt (jobs
  1564089-1564102), checked (only MODEL_CARD.md changed) and dry-run with the salmobase README's update. G then asked
  for ENA accessions on the cards ("for traceability"): `scripts/ena_libraries.py` -> `cards/ena_libraries.tsv` (87
  libraries, 81 with an ENA run; the 2026 gill libraries get their fish's gill BioSample), a table under each card's
  data (commit 6cd66ed); releases rebuilt again (jobs 1564215-1564228, 14:52), checked and dry-run. G: "Yes, upload
  them": **on salmobase 15:01** (14 releases, 0.3-0.4 MB each by delta transfer, server copies match SHA256SUMS; the
  README too); checked over HTTPS (step 12 report, last section).
- **Scorer of your own SNPs** (G, 2026-11-25: "prepare the git repo to be ready to use to run the prediction
  function on user data for the gill model and output simple clear results for downstream analysis and visualization
  by the user and by the salmo-snp portal"). Built as Plan step 7's scorer (`reports/step7_scorer.md`, `README.md`):
  - `scripts/chrombpnet_predict.py` scores as variant-scorer 0e1e341 does, with each SNP's held-out fold by default
    (`--folds all`: the five-fold mean). It runs the ONNX models with onnxruntime (no TensorFlow), or Keras;
  - each release gets `scorer/`: ONNX models, the peak and background references, test SNPs with variant-scorer's
    scores, `manifest.json` (`09_scorer_bundle.sbatch`, which fails unless the scorer reproduces them);
  - outputs: one table (logFC, JSD, active-allele quantile, |logFC| and JSD percentiles among the benchmark's
    100,000 random public SNPs, peak context), a salmo-snp score file (score = |logFC|) with its layers.yaml entry, a
    BED track, profiles and plots of the top SNPs, a README of the columns;
  - technical choices, not biology; which score goes into salmo-snp releases stays G's (question 5).
  - **In the releases, under the same licence** (G, 2026-11-25: "Add the scorer script to the releases under the same
    licence"): each release's `scorer/` carries `chrombpnet_predict.py`, PolyForm Noncommercial 1.0.0, NMBU, with
    the `Required Notice:` line in its header and credit to variant-scorer (MIT) for the scoring rules. The copy is
    the version that passed that model's checks (`scorer_bundle.py` copies it).
- **How to work** (G, 2026-11-21):
  - Nothing heavy on the login node: anything more than a quick look goes through `sbatch`, submitted with
    `scripts/submit.sh`. Log each job's ID and outcome in the step's report (`reports/`).
  - Plain bash and sbatch scripts in `scripts/`, settings in `config.yaml`.
  - Commit to main and push at the end of each step.
  - Ask the questions for G when they come up, not all at once: the bias models before step 3, gill before step 4,
    the variant set and layers before step 5.
  - SLURM time limits (G, 2026-11-27: "You can add time to jobs where appropriate to fit them in the queue faster.
    But for long jobs where we don't want to risk them stopping, leave out the time"; it replaces G's 2026-11-20
    rule of no time limits at all). The `orion` and `GPU` partitions have no default or maximum time, and SLURM
    can backfill only jobs with a limit:
    - short jobs with a known run time get `--time`, well above their longest run: tests, cross tables, releases,
      scorer files and scorer tests 30 min-1 h (in their `#SBATCH` lines); held-out scoring 6 h (at most 1 h so
      far) and agreement scoring 1 h (`06_bench_submit.sh`); public SNP scoring tasks 1:30 on a GPU (54.5-65 min
      each; `17_public_array.sbatch`), 0:45 for the short last chunks and 30 h on CPU nodes (10.2-17.6 h), as
      stage 1 ran from 4 December (with 6 h none could start, as SLURM's backfill only fits a job into the time
      before another job's planned start on that node); contribution-score tasks 1:30 on a GPU (about 55 min for
      10,000 peaks; given at submission, `19_contrib_array.sbatch`);
    - long jobs, or any without a known run time, get none: training (`05_train.sbatch`), TF-MoDISco, and
      one-off jobs. A job cut off by its limit breaks the `afterok` chain behind it.

## Questions for G

Each has a recommendation. Ask G before acting on any of them, and record the answer here under Decided.

1. **Repository.** Recommended: `garethgillard/salmo-chrombpnet`, private until the results are checked. Later, the
   same licence as salmo-snp: PolyForm Noncommercial 1.0.0, copyright NMBU, with CLA.md. ChromBPNet and variant-scorer
   are MIT licensed, so they can be used.
   - The models' licence is answered (G, 2026-11-24): PolyForm Noncommercial 1.0.0, NMBU, as salmo-snp (Decided).
     The scorer script goes into the releases under the same licence (G, 2026-11-25; Decided). The repository is
     public, and its code is under the same licence, with salmo-snp's CLA (G, 2026-12-11; Decided).
2. **Bias models.** Answered (G, 2026-11-21): one per lab and protocol; see Decided.
3. **Gill.** Answered (G, 2026-11-23, "Start the pilot" on this recommendation): train the 2026 gill libraries,
   flag them as weaker data, and drop a gill model that fails QC.
4. **Which variants to score.** Recommended: the 7,572,808 public sites in salmo-snp release 2026-11-20
   (`public_af.parquet`: biallelic SNPs of the 504-fish panel, MAF at least 0.01). EVA rs IDs could be added later.
   If the scoring speed measured in the pilot makes this too slow, score only the sites within 1 kb of a unified peak.
   The scored set must be stated, because salmo-snp shows variants outside it as "not scored".
   - Measured in the pilot (2026-11-24): 13.7 ms per SNP per model. GPU-hours for 27 conditions, with all 5 folds /
     with each SNP's held-out fold only:
     - all public sites: 3,916 / 815;
     - within 1 kb of a peak (4.37 M): 2,276 / 487;
     - in a peak (1.14 M): 622 / 156.
   - Updated recommendation: all public sites, each scored by the fold that held its chromosome out. That is about
     4 days, and every score is out of sample, as the tests are.
   - Then measure how well the five liver folds agree on the same SNPs. If they agree closely, averaging adds
     little; if not, add the 5-fold average for SNPs in peaks (about 470 GPU-h more).
   - G (2026-11-24): stop before the scoring; G will add to the SNP set first. With 14 models instead of 27 the
     figures above scale by about 14/27: all public sites with each SNP's held-out fold about 420 GPU-h, with all 5
     folds about 2,000.
5. **Turning the 14 models into salmo-snp layers.** salmo-snp's score format holds one score per variant per layer.
   Recommended:
   - Hand back the full table (every model's logFC, JSD and active-allele quantile).
   - Add one layer `chrombpnet` whose score is the largest |logFC| across the 14 models.
   - Optionally add one layer per model: with models per tissue (Decided) they match salmo-snp's tissue presets.

   G decides which layers go into a release.
6. **Weights.** The scores are shown but don't count towards tiers until G sets a weight from the benchmark
   (salmo-snp DECISIONS #33). G, 2026-12-11: salmo-snp decides ("That's for salmo-snp to decide, and I think we do
   score for it now").
7. **Pilot fold.** Answered (G, 2026-11-21): fold 4; see Decided.
8. **SLURM account.** Answered (G, 2026-11-21): `biovit_elixir`; see Decided.
9. **Parquet reader.** Answered (G, 2026-11-21): DuckDB for now, plus a step for the raw SNP counts; see Decided.
10. **salmo-snp integration details** (the plan in Decided, 2026-11-24). Ask before Plan step 7. Recommended:
    - **Server:** G names the server for single-SNP scoring (salmo-snp's public demo or salmobase) and its CPUs. Time
      the scorer there before promising response times (8 cores of an EPYC 9684X: about 3.5 s for all 14 models).
    - **Privacy on the server:** don't keep the SNPs users score there, in line with salmo-snp's promise that
      confidential lists stay on the user's computer.
    - **Track:** all 14 models (roughly 300 GPU-h; recompute once the merged models' peak counts are known), unless G
      names a subset.
    - **Hosting:** answered (G, 2026-11-24): the salmobase server's datafiles; see Decided, "Serving the data
      products".

## Biology decisions belong to G

Don't invent thresholds, cut-offs, condition groupings or trait links: ask G, then record the answer here. ChromBPNet's
own defaults are fine to use when stated, for example its bias threshold factor or its input and output lengths
(2114 and 1000 bp).

## Data

All of it should be on Orion. The AQUA-FAANG nf-core runs were made under `/mnt/project/Aqua-Faang/` (the paths in
salmobase's design files say so). Check what is still there before downloading anything.

### Genome

- **Sequence:** Ensembl Ssal_v3.1, soft-masked:
  `https://salmobase.org/datafiles/genomes/AtlanticSalmon/Ssal_v3.1/sequence_Ensembl/Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz`.
  It is also in salmo-snp's genome download: `salmo-snp-genome-Ssal_v3.1.tar` in the GitHub release `data-2026-11-20`.
  - nf-core used "the Ensembl genome of each species". Check which file the BAMs were aligned to (their `@SQ`
    header).
  - Use only chromosomes "1" to "29" in the chromosome sizes file. Leave out the unplaced scaffolds and MT.
- **Duplicated genome:** salmon had a whole-genome duplication (Ss4R), and its paired chromosome arms are still
  similar. The LORe regions (late rediploidized) are near-identical between their two copies.
  - Short reads map poorly in LORe regions, and nf-core removed multi-mapping reads.
  - Homeologous arms can leak between training and test chromosomes; see "Folds" under the plan.
  - The data: salmo-snp release tables `synteny.parquet` (174 homeologous blocks: chrom, start, end, partner, aore,
    lore) and `lore.parquet` (16 regions).

### ATAC-seq: the 27 conditions

- **Processing:** nf-core/atacseq 1.2.1, bwa, paired-end.
- **BAM files:** one per replicate, named
  `results/bwa/mergedLibrary/<group>_R<n>.mLb.clN.sorted.bam`, where `<group>` is
  `AtlanticSalmon_ATAC_<condition>`. They are filtered already ("clN": duplicates, mitochondrial and blacklisted
  reads, multi-mappers and improper pairs removed); check the pipeline's documentation for the exact filters.
- **Merged BAMs:** `results/bwa/mergedReplicate/<group>.mRp.clN.sorted.bam` has all replicates of a condition.
- **Peaks:** MACS2 narrowPeak files with summits, per condition, in `results/bwa/mergedReplicate/macs/narrowPeak/`.
- **Expected folders**, mirroring salmobase's
  [nfcore folder](https://salmobase.org/datafiles/datasets/Aqua-Faang/nfcore/AtlanticSalmon/):
  - `nfcore/AtlanticSalmon/BodyMap/ATAC/<Tissue>/results/`
  - `nfcore/AtlanticSalmon/DevMap/ATAC/results/`
  - `nfcore/AtlanticSalmon/ImmunoMap/ATAC/results/`
- **BAMs on salmobase:** salmobase still has the BodyMap and DevMap BAMs (about 2.7 GB each), but not those of the
  ImmunoMap or the 2026 gill run.
- **Raw reads in ENA:** BodyMap PRJEB47408, DevMap PRJEB51854, ImmunoMap PRJEB50077. The 2026 gill reads are not in ENA
  yet. Their FASTQs were read from `/mnt/labfiles/LiceRESIST/coho_tissue_panel/atac/fastq/`. Each training library's ENA
  run, experiment and BioSample: `cards/ena_libraries.tsv` (`scripts/ena_libraries.py`).

The condition names are salmo-snp's, and so are the output column names. The read counts are of filtered reads, both
mates, with all of a condition's replicates merged, taken from salmobase's flagstat files. Divide by two for
fragments.

| Condition (salmo-snp) | Dataset, lab | Replicates to use | Filtered reads, all replicates merged |
|---|---|---|---|
| Brain_Immature_Female | BodyMap, NMBU | R1-R3 | 160 M |
| Brain_Immature_Male | BodyMap | R1-R3 | 177 M |
| Brain_Mature_Female | BodyMap | R1-R3 | 153 M |
| Brain_Mature_Male | BodyMap | R1-R3 | 151 M |
| Gonad_Immature_Female | BodyMap | R1-R3 | 138 M |
| Gonad_Immature_Male | BodyMap | R1-R3 | 116 M |
| Gonad_Mature_Female | BodyMap | R1-R3 | 138 M |
| Gonad_Mature_Male | BodyMap | R1-R3 | 126 M |
| Liver_Immature_Female | BodyMap | R1-R3 | 139 M |
| Liver_Immature_Male | BodyMap | R1-R3 | 141 M |
| Liver_Mature_Female | BodyMap | R1-R3 | 164 M |
| Liver_Mature_Male | BodyMap | R1-R3 | 133 M |
| Muscle_Immature_Female | BodyMap | R1-R3 | 121 M |
| Muscle_Immature_Male | BodyMap | R1-R3 | 117 M |
| Muscle_Mature_Female | BodyMap | R1-R3 | 133 M |
| Muscle_Mature_Male | BodyMap | R1-R3 | 158 M |
| Gill_Immature_Female | BodyMap gill, re-made 2026 | **R2, R3 only** | 100 M (all three) |
| Gill_Immature_Male | BodyMap gill 2026 | R1-R3 | 120 M |
| Gill_Mature_Male | BodyMap gill 2026 | **R3 only** | 96 M (all three) |
| HeadKidney_invivo_pbs | ImmunoMap, Aberdeen | R1-R6 (6 fish) | 238 M |
| HeadKidney_invivo_polyIC | ImmunoMap | R1-R6 | 251 M |
| HeadKidney_invivo_vibrio | ImmunoMap | R1-R6 | 220 M |
| LateBlastulation | DevMap, Roslin | R1-R3 (embryo pools) | 80 M |
| MidGastrulation | DevMap | R1-R3 | 86 M |
| EarlySomitogenesis | DevMap | R1-R3 | 64 M |
| MidSomitogenesis | DevMap | R1-R3 | 57 M |
| LateSomitogenesis | DevMap | R1-R3 | 52 M |

Notes on the table:
- **Gill replicates:** the replicates were chosen by quality (AQUA-FAANG README, note 2). The gill merged BAMs hold
  all replicates, so merge the chosen replicate BAMs yourself.
- **Not used:**
  - gill Mature Female, which has no usable library;
  - the original 2022 gill run, which was discarded;
  - the 18 in vitro head kidney leukocyte samples, 15 of which failed QC.
- **BodyMap fish:** 12 fish, AquaGen commercial strain, sampled in September 2020 (BioSamples SAMEA9253105 to
  SAMEA9253116). The replicate numbers are these fish: Immature Female R1-R3 = J8, J9, J10; Immature Male = J15, J16,
  J18; Mature Female = A14, A15, A24; Mature Male = A19, A20, A22. The gill libraries are from the same fish.
- **ImmunoMap fish:** juvenile parr. The replicate numbers are fish numbers, the same fish in the ImmunoMap's ATAC-,
  ChIP- and RNA-seq.
- **DevMap samples:** pools of embryos, so they cannot be used for allelic imbalance.
- **Description of all of it:** the [AQUA-FAANG README](https://salmobase.org/datafiles/datasets/Aqua-Faang/README.html)
  on salmobase (updated 2026-11-20).
- **Citation:** Baudement M-O, Perojil Morata D, Gillard GB, ..., Kent MP, Lien S, Macqueen DJ. *Salmonids reveal
  principles of regulatory evolution following autotetraploidization.* bioRxiv 2025, doi:10.64898/2025.12.18.695160.

### Peaks, background and blacklist

- **Training peaks:** use the per-condition MACS2 narrowPeak files (they have summits in column 10, as ChromBPNet
  requires), with blacklisted regions removed. ChromBPNet's examples use relaxed peaks (its Preprocessing wiki says
  how). Calling them again from the merged BAMs is an option; compare the counts first.
- **Gill:** call the gill peaks again from only the chosen replicates.
- **Background regions:** make them with `chrombpnet prep nonpeaks` (GC-matched).
- **Blacklist:** the AQUA-FAANG blacklist (4,365 regions):
  `https://salmobase.org/datafiles/datasets/Aqua-Faang/blacklist/AtlanticSalmon_blacklist.bed`. It is also
  `blacklist.parquet` in the release.
- **Unified robust peaks v3:** 328,894 peaks, each with its ChromHMM state in every condition. salmo-snp scores with
  these; they are `chromatin.parquet` in the release. Use them for evaluation and for choosing variants, not for
  training.

### Variants to score

- `public_af.parquet` in salmo-snp release 2026-11-20 has the 7,572,808 sites, with columns chrom, start, end (= the
  1-based position), ref, alt, af and maf.
  - ref is the Ssal_v3.1 reference base, and salmo-snp joins on (chrom, position, ref, alt). Keep the alleles exactly
    as they are: variant-scorer's allele1 = ref and allele2 = alt, so a positive logFC means alt is more accessible.
- To get the release, download `salmo-snp-data-2026-11-20.tar` from the GitHub release `data-2026-11-20` of
  salmo-snp. salmo-snp's `tools/get_data.sh` does this through `gh api`. Or install salmo-snp and run
  `salmo-snp download`.
- The release is about 400 MB of Parquet tables, zstd-compressed. Here they are read with DuckDB's command-line tool
  (`<results>/tools/duckdb-1.1.3/duckdb`, set in `config.yaml`); Orion's R arrow can't read zstd. The release is
  unpacked in `<results>/salmo-snp/data-2026-11-20/` (`scripts/02_salmosnp.sbatch`).

### Evaluation data

- **caQTL lead SNPs:** `molqtl.parquet` in the release, from nf-RASQUAL on the 12 BodyMap fish.
  - 1,057 caQTL leads (kinds 'ca') with eigenMT-adjusted p (BF) below 0.1, in brain, gonad, liver and muscle. There is
    no gill ATAC caQTL.
  - The `features` column gives the tissue, the peak and RASQUAL's pi; pi's allele direction is not confirmed.
  - The source is [datngu/nf-RASQUAL_paper](https://github.com/datngu/nf-RASQUAL_paper): Nguyen DT, Sandve SR, Lien S,
    Grønvold L. BMC Genomics 2025;26:1070.
  - Lead SNPs only, from 12 fish: low power and a winner's curse, so expect wide confidence intervals.
- **Genotypes of the 12 BodyMap fish**, for allelic imbalance:
  `https://salmobase.org/datafiles/datasets/nf-rasqual-data/12_samples_genotype_filtered_on_504.vcf.gz`.
  - They are imputed against the 504-fish panel; the DR2 INFO field gives imputation quality.
  - Checked 2026-11-21: the chromosomes are named 1 to 29 (not ssa01 to ssa29), and the samples are `<fish>_AF`
    (`A14_AF` ... `J9_AF`), so the fish names J8 ... A22 can be read off directly. The FORMAT fields are GT, DS and GP.
  - The ImmunoMap fish have no public genotypes. They could be called from their own reads later, as nf-RASQUAL did.
- **Known loci:** `catalog/known_loci.tsv` in the release (vgll3, six6 and others), as a sanity check, not a
  benchmark.
- **Baselines** to compare against:
  - salmo-snp's tiers and evidence: annotate the same variants with `snpscore annotate`;
  - the JASPAR motif rule (`motif.parquet`);
  - optionally DeepFARM's pretrained salmon DanQ model (github.com/datngu/DeepFARM). Checked 2026-11-24 from its
    README and preprint:
    - It uses Ssal_v3.1 and a 1,000-bp input. It predicts 301 binary ChIP-seq and ATAC-seq profiles in brain,
      liver, gill, gonad and muscle.
    - The model is a TensorFlow 2.12 Keras `.h5` (`salmon_DanQ.h5`, github.com/datngu/data release v.0.0.4). No
      licence is stated.
    - Its variant score is |P(ref) - P(alt)|.
    - It held out only chr25 (test) and chr21 (validation). So a fair comparison is on chr25 with our fold 2 (and
      chr21 with fold 3); it was trained on the other chromosomes.
    - Compared 2026-11-24 (G: "Next we need to do a comparison to deepfarm"); see Status and
      `reports/step4_deepfarm.md`.

## Plan

Work in steps. Report to G after steps 1, 4 and 6, and don't start the full run (step 5) before G has seen the pilot.

0. **Set up Orion.**
   - Find the GPU partition and its GPUs (`sinfo`, `scontrol show partition`) and the CUDA driver.
   - ChromBPNet pins TensorFlow 2.8, which needs CUDA 11.2 and cuDNN 8.1. Its README installs it with Python 3.8.
   - Use the Docker image `kundajelab/chrombpnet` through Apptainer or Singularity (with `--nv`), pinned to a digest.
     Or use a conda environment as the README says. Check that TensorFlow 2.8 runs on Orion's GPUs: very new GPUs
     may need a newer build.
   - Put large outputs on Orion's scratch or project storage, never in the git repository.
   - Never run heavy jobs on a login node: use SLURM (`sbatch`).
1. **Inventory.**
   - Find each condition's BAMs on Orion and check their reference (`@SQ` lines, chromosome names).
   - Collect QC per replicate: TSS enrichment and FRiP from nf-core's MultiQC.
   - Merge the chosen replicates per condition (`samtools merge`).
   - Write `samples.tsv`: condition, dataset, lab, BAMs used, reads and peaks. Report it to G.
2. **Inputs.**
   - Make the chromosome sizes file (1 to 29), the peaks (blacklist removed) and the background regions.
   - **Folds:** five folds of whole chromosomes (`chrombpnet prep splits`). Watch for Ss4R leakage: a test
     chromosome's homeologous arm may be in training. Use `synteny.parquet` to measure it: compare test metrics in
     LORe blocks, AORe blocks and non-duplicated sequence. If LORe test regions score clearly better, keep the
     homeologous partners of a fold's test chromosomes out of its training set.
2b. **Variant sites and raw allele counts** (G, 2026-11-21), the way salmo-snp's `snpdata fetch` and `build` make
    `public_af` (its `snpdata/README.md` and `layers.yaml`):
    - Stream each public VCF and keep only the sites and the INFO counts (AF, MAF, AC, AN, NS). Genotypes and sample
      names never reach the disk.
    - Where a VCF has no counts (`count_gt`, e.g. the Synchrosmolt parents), count AC, AN and NS from the genotypes
      as it streams.
    - Keep biallelic SNPs on chromosomes 1-29, with salmo-snp's `min_an` and `min_maf` where it sets them.
    - Sources: the 504-fish panel, `ALL_chrome_phased_filtered_HWE_1e6_biSNPs_MAF_0.01.vcf.gz` on salmobase
      (`nf-rasqual-data`, 975 MB), and the 12 AQUA-FAANG fish (AF and DR2, also for allelic imbalance).
    - Check the result against `public_af.parquet`: same sites, alleles and counts.
    - Which set is scored is still question 4.
3. **Bias model:** one standard model from all conditions pooled, per fold (G, 2026-11-21; see Decided).
   - Use `chrombpnet bias pipeline` on background regions.
   - Check the QC report: the bias model should learn the Tn5 motif and no TF motifs. Look at `bw_shift_qc.png`: the
     pipeline assumes unshifted reads, which nf-core/atacseq 1.2.1 should give.
4. **Pilot.** Fold 4 (G, 2026-11-21: it has the most LORe exposure) for four conditions: Liver_Immature_Female,
   HeadKidney_invivo_pbs, Gill_Immature_Male and MidGastrulation.
   - Check the counts Pearson r and profile JSD on test peaks, and the motifs and footprints.
   - Score the caQTL leads and matched controls, and the allelic-imbalance sites of liver.
   - Measure training time and variant-scoring speed, and estimate the full run in GPU-hours.
   - Report to G before step 5.
5. **Full run.**
   - Train the 14 models of `models.tsv` × 5 folds (G, 2026-11-24: one model per tissue, with ovary and testis, the
     head kidney treatments and the DevMap stages apart; BodyMap and gill first, then ImmunoMap, DevMap last). It
     replaced the first plan of 27 conditions × 5 folds.
   - Score the variant set with variant-scorer for each fold (`variant_scoring.per_chrom.py`, `--no_hdf5`), each SNP
     by its held-out fold or averaged over folds (question 4). Not before G has added to the SNP set (G, 2026-11-24).
   - Make every step resumable: one SLURM job per model and fold, outputs kept when done.
6. **Benchmark** (see below) and **hand back to salmo-snp**.
   - Each model is benchmarked and packaged as soon as its five folds finish (G, 2026-11-24: "publish the models as
     we go in steps"): `scripts/07_release.sbatch` writes `<results>/release/<release.version>/<model>/` (the five
     fold models, training peaks, per-fold QC, TF-MoDISco summary, benchmark tables, MODEL_CARD.md, SHA256SUMS).
     Licence: PolyForm Noncommercial 1.0.0, NMBU (Decided). Publishing outside Orion waits for G's go-ahead.
7. **salmo-snp integration** (G, 2026-11-24; see Decided, "What to hand back to salmo-snp" items 6-11, and question
   10), after the full scoring:
   - export the bias-free models to ONNX and check that their scores equal variant-scorer's (done for Gill,
     2026-11-25; queued for the other BodyMap models: `09_scorer_bundle.sbatch`);
   - write the reference scorer and its test SNPs with expected scores (done: `scripts/chrombpnet_predict.py`, each
     release's `scorer/test_variants.tsv`);
   - compute the contribution-score tracks;
   - hand all of it to salmo-snp.

## Evaluation

- **Model quality:** ChromBPNet's metrics on held-out chromosomes, per condition and fold: counts Pearson r and profile
  JSD in peaks, and the bias model's QC. Report them as a table.
- **caQTL enrichment:**
  - Compare the top 10% and top 1% of scores among caQTL leads with matched control SNPs. salmo-snp matches controls
    on distance to the nearest gene and on MAF bins (`snpscore benchmark`).
  - Use the model of the caQTL's own tissue, and also the largest score across conditions.
  - Compare with salmo-snp's current evidence over the same SNPs.
- **Allelic imbalance:** this is the strongest test, because it is within the same fish and the same assay, and has
  far more sites than the caQTLs.
  - At heterozygous sites of the BodyMap fish, count each allele's reads in each condition's ATAC BAMs.
  - Control for reference mapping bias, for example by remapping with WASP or by checking that both alleles map
    equally.
  - Test whether the sign of the predicted logFC agrees with the observed allelic ratio at significant sites, and how
    the two correlate.
  - Keep the test chromosomes held out: score with the fold whose test set holds the site.
- **Benchmark and QC plan** (G, 2026-11-24: "plan out what's the most useful benchmarking and QCing to do with the
  available data, just plan for what is worth it"; it replaces the "benchmark v1" list of the same day). Run in the
  training order: BodyMap and gill first, then ImmunoMap, DevMap last. Recommended, most useful first:
  1. **Model QC of every model and fold** (inside the training array): test-chromosome counts r and profile JSD against
     the bias model alone, Tn5 footprints, the Ss4R leakage check; for fold 4 also contribution scores and TF-MoDISco,
     checked for the tissue's expected motifs and for no Tn5 motif. One table for all 70 models
     (`scripts/model_qc_table.py`). It decides whether a model is used.
  2. **Merged against per-condition, in liver** (checks the per-tissue decision): the merged Liver model against
     Liver_Mature_Female's per-condition models (folds 0, 1, 2 and 4 exist) on the held-out liver allelic-imbalance
     sites and in test-chromosome accuracy.
  3. **Allelic imbalance in the 12 genotyped fish, for every BodyMap and gill model** (the primary test): Liver, Brain,
     Muscle, Ovary, Testis and Gill. Each fish's reads in its own tissue's library, each site scored by the fold that
     held it out, with the liver settings (Decided).
  4. **Fold agreement:** the five folds' logFC on the same SNPs. It settles question 4's choice between each SNP's
     held-out fold and the 5-fold average.
  5. **Synchrosmolt gill eQTLs** (github.com/celiand/eQTL_WGD_salmo, the data of "Large-scale eQTL analyses in
     Atlantic salmon reveals persistent dosage compensation 100 million years after genome duplication"; 2,732 fish;
     cis fine-mapping of 1,726 genes, 996 with a SNP at posterior probability >= 0.9), with the Gill model:
     - likely-causal SNPs against unlikely ones in the same genes, so the region cancels out; also within gill peaks;
     - lead-SNP direction against the eQTL slope, once the allele the slope refers to is confirmed;
     - alleles from the Synchrosmolt parents' VCF (ENA PRJEB114348); only 366,437 imputed SNPs were tested, so the
       fine-mapped SNP is often a marker rather than the causal variant;
     - the repository has no licence: an internal test until the authors (Sandve lab) agree to its use.
  5b. **LD-expanded Synchrosmolt gill eQTLs** (G, 2026-11-26: "Yes, build it"; then, 16:50: "Let's hold off on this
     test for now. Just record what we can do." The hold was lifted on 2026-12-08: "if there's room on the cluster do
     the LD-expanded gill eQTL test too"; run that day as "What we can do" in `reports/step6_benchmark.md`, item 1,
     says (jobs 1582042, 1582043): no gain, every block statistic at chance with Gill and Liver, the fine-mapped SNP
     alone 0.524 as before; internal). The fine-mapping saw only the
     offspring's 366,437 imputed SNPs; in the chr14 hub region the parents carry 900 SNPs where it saw 53, and 62 of
     the 80 SNPs in strong LD with the top SNP were never tested. So a "likely" SNP is usually a marker for a variant
     the eQTL analysis never saw, and ChromBPNet, which scores the base itself, can't recognise it.
     - Each fine-mapped SNP becomes an LD block: itself and the parent SNPs at r2 >= 0.8 within 1 Mb, from the 112
       sequenced parents (`MOWI_synchro_phased_parents_wgs.vcf.gz`, 3,993,949 SNPs, in salmo-snp's private data;
       read in place, PLINK's genotype files deleted after use, results internal; parent MAF >= 0.05).
     - Likely blocks (PIP >= 0.9) against control blocks of the same gene: unlikely SNPs (PIP < 0.01) with r2 < 0.2
       to every likely SNP of the gene, sharing no SNP with its likely blocks, of similar size (1/2 to 2 times), up to
       5 per likely block. Within-gene AUCs (genes resampled): the fine-mapped SNP alone (the current test), the
       block's largest |logFC| (all SNPs; in gill peaks), the combined score, a size-adjusted largest |logFC|, and
       openness alone; also the share of blocks with a strong effect (top 1% of random SNPs) in a gill peak.
     - Gill, with Liver as a wrong-tissue comparison. Scripts: `04_eqtl_ld_sets.sbatch` (`eqtl_ld_sets.py`),
       `scripts/predict.sh --gpu`, `06_eqtl_ld_test.sbatch` (`eqtl_ld_test.py`); `<results>/benchmark/eqtl_ld/`.
     - Better still, but the authors' to do: their fine-mapping rerun on offspring genotypes imputed to the parents'
       SNPs, and which allele their slopes refer to.
  6. **caQTL leads** (brain, gonad, liver, muscle; 1,057): only within peaks and against the region-only controls,
     since genome-wide they mostly measure the region (`reports/step4_deepfarm.md`).
  7. **Baselines on the same sites:** salmo-snp's chromatin and motif layers, the region-only controls (predicted
     openness without the allele), and DeepFARM as published, on chromosomes 21 and 25 where it is held out (it has
     ATAC for gill, gonad, liver and muscle, none for brain or head kidney).
  - **Freeze** the sets as benchmark v1 (site lists, matched controls, allele counts, seeds, folds), with one script
    that runs it all on a model version, and test SNPs with expected scores for salmo-snp's scorer.
  - **Not worth it now:**
    - ChIP allelic imbalance in the BodyMap fish: a second assay, but less direct than ATAC, and the ChIP fish would
      first have to be matched to the genotyped ones;
    - allele-specific expression in the 12 fish: weaker than the Synchrosmolt eQTLs;
    - calling head kidney genotypes from its reads: much work, and the same reads would then be tested;
    - DevMap beyond model QC: its embryo pools have no individual genotypes;
    - the known-loci catalogue beyond a sanity check.
  - **Cost:** about 20-30 GPU-h to score the benchmark SNPs with every model; the rest is CPU.
  - **Later: training across species** (G, 2026-12-08, after the cross-species pilot: "Later on we should do some
    testing on if a model trained with both salmon and trout data, preforms better than a single species one. Also,
    if a trout trained model bets the salmon trained model for trout predictions (i.e. is the salmon data good
    enough to be better than the trout data). Keep these things in the plan for testing and benchmarking."). Not
    started; after the tracks and the reports. The pilot's measures are the yardstick (`reports/step15_crossspecies.md`:
    counts r at trout peaks, the copy pairs, tissue specificity, predicted tracks against observed ones).
    8. **A trout-trained model against the salmon-trained one, on trout:** trout models of the same tissues (Liver
       and Brain first, whose trout inputs the pilot made), trained as the salmon models were: five folds of whole
       trout chromosomes, and the standard bias model if the trout reads pass step 3's Tn5 check (a trout bias model
       if not). Both models are then scored on the trout model's held-out chromosomes, keeping to trout peaks whose
       salmon ortholog the salmon fold also held out, so neither model has seen the place. About 40-75 GPU-hours of
       training a model (step 5).
    9. **A model trained on both species against single-species ones:** per tissue, one model trained on salmon and
       trout peaks together, with each ortholog pair held out together (Kelley 2020's homologous splits), against the
       salmon-only and trout-only models on each species' held-out chromosomes. ChromBPNet trains on one genome, so
       this needs a two-genome data loader or another published method (the step 15 report's section on human-mouse
       transfer); its design goes to G first.
  - **On hold: the tracks at the benchmark SNPs** (proposed 2026-12-09 when G asked whether the tracks could
    replace the scored SNPs; G: "don't run tests yet, focus on finishing the tracks"). The tracks can't replace the
    scores: they hold only the reference base's contribution, only in each model's peaks, and so can't show what the
    other allele does or catch a SNP that makes a new motif. The test would read each model's track at the
    allelic-imbalance sites and the caQTL leads and controls. It would ask whether a SNP on a high-contribution base
    adds anything beyond predicted openness, which beat |logFC| in the caQTL test, and beyond |logFC| itself. Any use
    would be an extra column next to the scores. CPU only. Not started until G asks.
- **Rules:** never tune on the caQTL or allelic-imbalance sets; they are tests. State every choice in the report.

## What to hand back to salmo-snp

**Status (2026-12-11):** handed back are each release's `scorer/` (the scorer and its references, which
salmo-snp's Predict fetches) and, in its `scores/`, the model's scores of 1,581,477 SNPs (step 13): the TSV in
salmo-snp's per-variant format and the Parquet with every fold's scores and p-values. salmo-snp took the 14 as one
layer, `chrombpnet` (its DECISIONS #83), in release atlantic_salmon-Ssal_v3.1-2026-12-07. The contribution-score
tracks (item 7) followed on 2026-12-11, in each release's `tracks/` (`chrombpnet_<key>.contrib_counts.bw`, step 14);
salmo-snp is preparing a build with them (G, 2026-12-11). Item 7's optional motif-site BED is not made, and
salmobase's trackhub gets them only if G asks. The list below is the plan of 2026-11-24; salmo-snp's later briefs changed
parts of it (one score per model, the mean of five folds, p-values).

1. **Score files** in salmo-snp's format (its `snpdata/README.md`, "A per-variant score"):
   - a tab-separated file, gzipped, with the header `chrom pos ref alt score`;
   - pos is 1-based, Ssal_v3.1, chromosomes "1" to "29", one row per variant;
   - alleles exactly as in `public_af.parquet`;
   - a bigger score means a stronger predicted effect, because salmo-snp ranks scores into percentiles. Use |logFC|,
     or the integrative score (`abs_logfc_x_jsd_x_active_allele_quantile`) if the benchmark favours it;
   - variants that weren't scored are left out.
2. **A layers.yaml entry** for each file, written for G to add:
   ```yaml
     - name: chrombpnet
       type: point
       format: variant_scores
       file: chrombpnet_scores.tsv.gz
       label: ChromBPNet
       description: predicted effect of the alt allele on ATAC accessibility, largest |logFC| over the 27 AQUA-FAANG conditions (mean of 5 folds); scored set = ...
       citation: ...
       licence: PolyForm Noncommercial 1.0.0, NMBU (the models; G, 2026-11-24)
   ```
   ROADMAP I15 also names `model`, `version` and `scored_set`; put them in the description if the build doesn't
   read them yet.
3. **The full per-condition table** (Parquet: chrom, pos, ref, alt, and per condition logfc, jsd and active-allele
   quantile), for G to choose further layers from.
4. **A method note:**
   - software and versions, image digest, peaks, folds, bias models, QC table, benchmark results, the scored set,
     and known caveats (gill quality, LORe mappability, 12-fish caQTLs);
   - citations: ChromBPNet (Pampari A, et al., bioRxiv 2024, doi:10.1101/2024.12.25.630221; check whether it is
     published by now), variant-scorer (github.com/kundajelab/variant-scorer), AQUA-FAANG (above) and nf-RASQUAL
     (above).
5. **Where the files go:** G puts them where salmo-snp's `snpdata build` reads raw data, and they go into the next
   salmo-snp release. In salmo-snp, scores are shown and never counted until G sets a weight (`weights.yaml`
   `variant_scores: {}`, DECISIONS #33).

Items 6-11 are the salmo-snp integration (Decided, 2026-11-24; Plan step 7).

6. **One model version** for everything handed back (training run, image digest, repository commit), stated in every
   file:
   - SNPs added in later salmo-snp builds are scored with the same models; a retrain means rescoring everything.
   - A quantile table of each layer's public scores goes with it, so SNPs scored later or on demand get percentiles
     comparable with the public ones, and the published percentiles don't shift.
7. **Contribution-score tracks** (the genome-wide track):
   - per-base contribution scores of the counts head over each condition's training peaks, each peak scored by the
     fold that held its chromosome out;
   - as bigWigs for salmobase's trackhub, so salmo-snp's locus browser can show them like the AQUA-FAANG signal
     tracks;
   - at the rate measured in the pilot's QC (3 GPU-h per 30,000 peaks): about 430 GPU-h for the 27 conditions; for
     the 14 models, recompute once the merged models' peak counts are known (roughly 300 GPU-h);
   - optionally, motif sites called from them with the TF-MoDISco motifs, as a BED track;
   - they show which reference bases matter, not what a given allele does: an allele that creates a motif doesn't
     show.
8. **On-demand scoring** of SNPs missing from the public table, with the same scores as the tables:
   - **Server:** one SNP at a time on the server's CPU, as a user action, with a queue. On 8 cores of an EPYC 9684X a
     SNP takes about 0.24 s per model (job 1541747), so about 3.5 s for all 14 models, with the models kept loaded
     (1.8 GB). The page says that the SNP is sent to the server.
   - **Local package:** an snpscore option that uses the user's GPU, or the CPU without one. 1,000 SNPs in all 14
     models take about 3 min on a GPU and about 1 h on 8 CPU cores. The models download as a checked bundle:
     1.8 GB for all 70, 130 MB per model.
   - **One scorer for both:** TensorFlow 2.8 runs on Python 3.10 at most, and salmo-snp needs 3.11 or newer.
     - Export the bias-free models to ONNX and score with onnxruntime (CPU or GPU), once its scores equal
       variant-scorer's.
     - It scores as variant-scorer does: 2,114-bp windows centred on the SNP, both strands averaged; logFC and JSD;
       active-allele quantiles from each model's peak predictions, shipped with the models.
   - **Folds:** with each SNP's held-out fold (question 4's recommendation), a SNP needs one fold model per model. A
     5-fold average needs five, so on-demand scoring would take 5 times as long.
   - The models read sequence, not coordinates, so they carry over to a new assembly (such as fSalSal1) without
     retraining; the tables and tracks would be redone.
9. **Who does what:** this repository provides the ONNX models, a reference scorer with test SNPs and their expected
   scores, the score tables and the tracks. salmo-snp adds the server page and the snpscore option.
10. **Adding new ATAC data** (G, 2026-11-24). Recommended:
    - Keep the 5 chromosome folds and the standard bias models fixed. Each model is trained on its own, so a new
      tissue (a new row of `models.tsv`) adds 5 fold models and leaves the others unchanged. New conditions or
      replicates of an existing tissue retrain only that tissue's model.
    - New data from another lab or protocol first gets step 3's Tn5 check against the standard bias model. It gets a
      new bias model only if it fails.
    - Per new or retrained model: about 40-75 GPU-h of training (more peaks take longer), 30 GPU-h to score the public
      SNPs (held-out folds) and 15-30 GPU-h for its track, one or two days on 4 GPUs.
    - Every addition makes a new model-set version. Other models' scores don't change, but layers that combine models
      (the largest |logFC|) and their percentiles do.
    - A new model joins the benchmark if its individuals are genotyped.
11. **Where the files live.** Recommended:
    - Code, reports, metrics, the benchmark sets and the test SNPs in this repository.
    - The large files (models about 7 GB with both model files per fold, score tables, tracks) on the salmobase
      server's datafiles, in versioned release folders with sha256 checksums (G, 2026-11-24; Decided, "Serving
      the data products").

## Rules for this repository

- **Never commit data:** no BAMs, FASTQs, genotypes, model weights or score tables. Commit code, configuration,
  `samples.tsv` and small reports (QC tables, plots). Add `.gitignore` entries for the work folders on the first day.
- **No breeder data,** not even for testing.
- **Keep it small:**
  - plain bash and `sbatch` scripts, one per step, driven by `samples.tsv` and one `config.yaml`;
  - add a workflow manager only if G agrees;
  - log each SLURM job's ID and outcome in the step's report.
- **Pin versions:** the ChromBPNet image digest or package version, variant-scorer's commit, and the genome file's
  checksum.
- **SLURM keeps a job's script as it was at submission:** after changing an sbatch script, resubmit its queued jobs
  (2026-11-25: Gill's first release lacked the LICENSE that a later edit added).
- **Record decisions:** put each of G's answers under Decided in this file, with the date.

## Orion setup (step 0, 2026-11-21)

Details and job logs: `reports/step0_setup.md`.

- **Repository layout:**
  - `config.yaml`: all settings, including the three paths;
  - `conditions.tsv`: the 27 conditions and the replicates to use, from the table above;
  - `samples.tsv`: made by step 1, one row per condition, with its BAMs, reads, QC and `merged_bam`;
  - `scripts/`: one script per task, numbered by step;
  - `reports/`: one report per step.
- **Running jobs:** submit with `scripts/submit.sh [sbatch options] scripts/<script> [arguments]`. It submits from the
  repository root, writes the log to `<results>/logs/<job name>-<job id>.out` and adds the job to
  `<results>/logs/jobs.tsv`. Scripts start with `source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"`, which reads
  `config.yaml` (`cfg section.key`), sets `RESULTS`, `SCRATCH`, `SIF` and puts `TMPDIR` and Apptainer's cache on
  scratch.
- **Partitions:** `orion` for CPU jobs (6 nodes); `GPU` for GPU jobs: 4 nodes `gn-[0-3]`, 3 × Quadro RTX 8000 (48 GB,
  Turing sm_75) each. No partition time limit (no default, no maximum), and no per-user GPU limit.
- **GPU availability** (sacct, 2026-08-21 to 11-21):
  - On average 1.7 of 12 GPUs were booked, and 9.5 were free on a node with free CPUs.
  - Only 4% of hours had none free. The last month was busier: 5.8 free on average, 9% of hours with none.
  - On 2026-11-21 all were taken: two jobs booked a whole node's 32 CPUs for 1 GPU each.
  - Keep GPU jobs to a few CPUs, and run at most about 4-6 at once.
- **Orion or Sigma2** (assessment for G, 2026-11-21; G decides after the pilot):
  - Orion suits this work. An RTX 8000 is about a V100 for ChromBPNet's FP32; an A100 is about 2-3× faster (TF32).
  - Estimate, on RTX 8000s:

    | Work | GPU-hours |
    |---|---|
    | 135 models (27 conditions × 5 folds) | 550-1,350 |
    | Scoring all 7.57 M variants with every model | 1,350-2,700 |
    | Scoring only variants within 1 kb of a peak | 400-800 |

    That is 1-5 weeks on 4-6 GPUs. The pilot measures the real numbers.
  - Sigma2 fallback: Saga `a100` (8 nodes × 4 A100 80 GB) or Betzy `accel` (4 × 4 A100 40 GB). Both are x86, so the
    same image runs.
  - Olivia's GH200 nodes are ARM, where the x86 TensorFlow 2.8 image doesn't run.
  - Move only if the pilot measures well over about 3,000 GPU-hours, or if Orion's GPUs stay full.
- **Container:** `kundajelab/chrombpnet@sha256:6f41e0f5…` (`latest` on 2026-11-21) as a SIF in
  `<results>/containers/`: ChromBPNet 1.0.1, TensorFlow 2.8.0 (CUDA 11.2, cuDNN 8.1), samtools 1.23.1,
  bedtools 2.31.1, MEME 4.11.2; no MACS2. Run it only through `in_image` from `scripts/lib.sh`: it adds `--cleanenv`,
  `PYTHONNOUSERSITE=1` and `--nv` in GPU jobs, and `--no-mount /mnt/archiveprojects` (Orion's `apptainer.conf`
  binds it; on 2026-12-10 it went stale and every container start failed, on login and compute nodes alike). G's `~/.local/lib/python3.9` has numpy, pandas, pyfaidx, pyBigWig and more
  that would otherwise load inside the image, whose Python is 3.9 (tested: a bare `apptainer exec` loads them).
- **Modules:** `SAMtools/1.18-GCC-12.3.0` (`use_module samtools`); BEDTools up to 2.30.0; Apptainer 1.5.4 is a
  system program.
- **Network:** login and compute nodes reach GitHub over HTTPS and ssh.github.com:443, Docker Hub, salmobase.org,
  Ensembl and EBI. Port 22 to github.com is blocked.
- **Git:** SSH deploy key `~/.ssh/id_ed25519_salmo-chrombpnet` (write access, this repository only); `~/.ssh/config`
  sends `github.com` to `ssh.github.com` port 443.
- **Storage:** group `elixir` quotas: project 5 TB (2.83 TB used on 2026-11-21), scratch 10 TB (3.95 TB used).
  Check with `/mnt/orion/scripts/myquota -g elixir`.

## Status

- 2026-11-21, step 0 (`reports/step0_setup.md`): done, except two things.
  - The ChromBPNet image pull (job 1533770) was still running.
  - The GPU tests (jobs 1533769 and 1533771) were queued: every GPU was busy.
  - Fill in their results when they finish.
- 2026-11-21, step 1 (`reports/step1_inventory.md`): done.
  - All 27 conditions' BAMs are on Orion and on Ensembl Ssal_v3.1.
  - `samples.tsv` is written.
  - The condition BAMs in `<results>/bams/` are links to nf-core's BAMs, except the Gill_Immature_Female merge.
  - Weak replicates kept (G, 2026-11-21): Gonad_Mature_Male R2, Muscle_Mature_Female R3,
    Muscle_Mature_Male R2; TSS enrichment 1.09 to 1.33.
- 2026-11-21, step 2 (`reports/step2_inputs.md`): done.
  - Made: reference files, training peaks, five folds with their Ss4R exposure, and background regions per condition
    and fold.
  - Step 2b: variant sites and allele counts from the source VCFs, identical to salmo-snp's `public_af`.
- G answered questions 2 (one bias model per lab and protocol), 7 (pilot on fold 4), 8 (`biovit_elixir`) and 9
  (DuckDB).
- 2026-11-21, before step 3 (`reports/step3_tn5_check.md`): the Tn5 bias is the same in all four groups.
- 2026-11-23, step 3 done (`reports/step3_bias.md`): the standard bias model, one per fold, in
  `<results>/bias/standard/fold_<k>/models/bias.h5`.
  - The pool: 25 M reads from each of the 27 conditions, 502,086 training peaks, and background regions GC-matched
    to a 150,000-peak sample (matching all of them is impossible).
  - All five folds pass ChromBPNet's checks: counts r in background 0.22-0.34 and in peaks 0.04-0.09; Tn5 motifs
    only in the profile scores. The counts scores show sequence composition (A/T tracts, G/C runs, repeats), not TF
    motifs.
  - GPU: 15-17 min of training per fold, but 5.3 h per job because of the QC (contribution scores, then
    TF-MoDISco on one CPU core). Split training (GPU) from QC (CPU) for the main models.
- 2026-11-23, step 4 started (`reports/step4_pilot.md`).
  - G: start the pilot; gill is trained, flagged, and dropped if it fails QC (question 3).
  - Four models train on fold 4 (jobs 1538221-1538224, GPUs gn-2 and gn-3, `<scratch>/work/models/pilot/`).
  - Quick QC at 10:15 on 2-4-epoch checkpoints: ChromBPNet works. Tn5 bias is removed in all four; counts r in test
    peaks is 0.45-0.51 (gill 0.28) against 0.09-0.24 for the bias model alone; tissue TF motifs are learnt (liver
    HNF4A/FOXA/HNF1, head kidney ETS).
  - Training finished 2026-11-23 (early stop): gill 15 epochs (2.7 h), MidGastrulation 24 (4.6 h), liver 26 (9.1 h),
    head kidney 30 (9.6 h). Models in `<results>/models/pilot/<cond>/fold_4/`.
  - Full QC submitted 21:50 (G: wait for all four): `scripts/04_full_qc.sbatch` (GPU; test metrics, Tn5 footprints
    in all test background regions, contribution scores on 30,000 peaks from all chromosomes, as `chrombpnet qc`)
    then `scripts/04_modisco.sbatch` (CPU, afterok). Output `<results>/models/pilot/<cond>/fold_4/qc/`; summarise
    with `scripts/model_qc_table.py`. Jobs 1539660-1539667.
  - Full QC of liver and head kidney (2026-11-23 22:00): counts r in test peaks 0.630 and 0.657 (bias alone 0.20),
    profile JSD 0.532. Gill and MidGastrulation wait for a GPU.
  - **Ss4R leakage** (`scripts/04_leakage.sbatch`): none in liver, head kidney and gill (LORe peaks with the partner
    in training score no better than AORe peaks or peaks in no block). Small in MidGastrulation: counts r +0.035
    (0.011-0.057) and lower MSE in LORe only. The whole-chromosome folds stay; the full run's per-fold leakage check
    shows whether the DevMap models share it. Details in `reports/step4_pilot.md`.
  - Final gill and MidGastrulation: counts r in test peaks 0.490 and 0.653 (bias alone 0.09, 0.24); all four
    models Tn5-corrected on every test background region.
  - Training cost of the full run: about 1,100 GPU-hours (700-1,350), about 5 days on Orion's free GPUs.
- **Step 5 started 2026-11-24 01:12** (G: "Run both in parallel"):
  - 22 missing bigwigs (jobs 1539919-1539940); then the training array 1539942 (131 tasks: `scripts/05_tasks.sh`
    lists them, liver first, then the others largest first; at most `train.max_running` = 8 on GPUs at once;
    `scripts/05_train.sbatch` trains, runs the per-fold QC and the leakage check). The pilot's four fold-4 models are
    linked into `<results>/models/main/`, not retrained.
  - TF-MoDISco of each condition's fold 4 (`train.motif_fold`) on CPU after its task: jobs 1539943-1539965.
  - **Stopped 2026-11-24 14:26** for models per tissue (G; see Decided): array 1539942 and the TF-MoDISco jobs
    1539943-1539965 cancelled. Finished: Liver_Mature_Female folds 0, 1, 2 and 4 (in `<results>/models/main`).
- **Step 5, models per tissue, started 2026-11-24 14:34** (run `tissue`, `reports/step5_tissue_models.md`):
  - inputs of the six merged models (bigwig sum, MACS2 on the conditions' BAMs, training peaks, background regions):
    array 1542670 (`scripts/05_model_inputs.sbatch`);
  - the first training array 1542671 (68 tasks) never started: it was cancelled at 15:48 to put gill first and keep
    to 6 GPUs (G). Now two waves (`scripts/05_tasks.sh <wave> [models]`, `05_submit.sh <wave> <throttle> [dependency]`;
    `<results>/models/tissue/arrays.tsv`):
    - **gill**: array 1543176, Gill's 5 folds, started 15:50 on 5 GPUs;
    - **main**: array 1543178, the other 63 tasks (Liver, Brain, Testis, Ovary, Muscle, then head kidney, then
      DevMap), at most 1 at once while gill trains, then 6 (job 1543201 raises it when gill ends). Since 23:36 it
      also takes each GPU a gill fold frees once that fold's scoring is done (jobs 1544872-1544875,
      `05_throttle.sbatch 1543178 6 1543176`); Liver fold 0 started 23:37. Tasks start in `models.tsv` order (Nice
      1000 x (row - 1), set by `05_submit.sh`): at one Nice, SLURM's age factor and job-ID ties had put Brain, head
      kidney, a DevMap task and Muscle ahead of Liver. G (2026-11-24 23:45): "Don't stress about the order now.
      Everything needs to be done in the end." So leave the order as it is; don't tune it further.
      HeadKidney_invivo_pbs and MidGastrulation fold 4 are the pilot's models, linked;
  - TF-MoDISco of each model's fold 4: `<results>/models/tissue/modisco_jobs.tsv` (Gill 1543177, main 1543184-1543189
    and 1543194-1543198; 1543190-1543193 are gill's array tasks, so never cancel this as a range).
  - My mistake: cancelling the first array's TF-MoDISco jobs by a job-ID range also cancelled the Liver inputs task
    (array task 1542670_1 had job ID 1542683). Its bigwig, peaks and fold 0 background were done; the rest reran as
    1543312_2, and the main wave's dependency was moved to it.
  - Background regions of the large models (2026-11-24 18:00-21:00): ChromBPNet's matching of 2 regions to every peak
    ran out of closed sequence. Ovary and Muscle failed at the 3-hour stop (1542670_4, 1542670_3), and that left the
    main wave DependencyNeverSatisfied. Liver and Testis finished, but with background GC unlike the peaks' (difference
    0.11-0.13 and 0.04; Gill and Brain at most 0.006). Now Liver, Testis and Ovary match their background to 150,000
    sampled peaks and Muscle to 60,000 (`models.tsv` column `nonpeaks`), as the bias pool did; every peak is still
    trained on. Rerun as arrays 1543863 (Liver, Testis, Ovary: difference 0.002-0.009) and 1543926 (Muscle: 150,000
    still left 0.14-0.16). Each main-wave task now waits only for its own model's inputs, and Muscle is back at 64 GB.
    Brain fold 0 started at 21:00.
  - **Gill fold 2, the first finished fold model (2026-11-24 22:56):** 14 epochs (early stop), counts r 0.582 in test
    peaks (bias model alone 0.042), profile JSD 0.555 (bias 0.562), Tn5 corrected, no Ss4R leakage.
  - **All five gill folds trained and QC'd (2026-11-25 03:07):** counts r 0.58-0.63 in test peaks (bias model alone
    0.00-0.07), profile JSD 0.553-0.558 (bias 0.562-0.565), Tn5 corrected; fold 4 beats the per-condition pilot
    gill model on the same chromosomes (r 0.584 against 0.490, JSD 0.558 against 0.616). No leakage seen in LORe;
    AORe peaks with their partner in training score 0.03-0.08 higher, but peaks in no homeologous block also score
    higher (0.00 to +0.06), so at most about 0.02 could come from the partner. TF-MoDISco (fold 4) from 03:05, so
    Gill's tests and release (automatic) come about 04:30-06:30. The main wave runs 6 tasks from 03:07.
  - **Main wave (2026-12-01 02:35):** all five Liver folds done by 04:04 (18-25 epochs; counts r 0.634-0.655 in test
    peaks, bias model alone 0.109-0.167; profile JSD 0.460-0.465; no leakage; fold 4 beats the pilot liver model, r
    0.646 against 0.630, JSD 0.465 against 0.532). Liver's tests (05:06): allelic-imbalance direction 70.1% (largest
    quarter of |logFC| 88.5%; DeepFARM 59.7%); the merged model beats per-condition Liver_Mature_Female on the same
    fish-sites (70.8% against 66.9%, p 0.0004); caQTL |logFC| AUC 0.57. Scorer files pass (05:10). TF-MoDISco (3 h 15
    min: HNF4 and FOXA among the largest motifs), then the release, built 07:19 (627 MB, 32 files; dry run OK): on
    salmobase from 11:20 (G: "Yes upload it"; the server's copy and public downloads match SHA256SUMS). Brain folds 0
    and 1 done (r 0.651 and 0.637, bias alone 0.068 and 0.070; no leakage); folds 2 and 4 training, fold 3 requeued
    (next bullet). Testis folds 0 and 1 done 10:51 and 14:01 (24 and 26 epochs; r 0.678 and 0.660, bias alone 0.117 and
    0.136; no leakage); folds 2-4 training. Brain fold 3 restarted 14:05. Brain fold 4 done 15:08 (26 epochs; r 0.650,
    bias alone 0.097), with a weak hint of the Ss4R leakage pattern in peaks only (LORe +0.029, AORe +0.018, no block
    -0.008; noted, as the pilot recommended; a rerun with LORe partners held out would be G's call). Testis fold 2 done
    15:11 (r 0.661; no leakage); Brain fold 2 done 15:59 (36 epochs; r 0.654, bias alone 0.054), with the same weak LORe
    pattern in peaks as fold 4 (+0.021). Testis fold 3 done 16:20 (r 0.680; no leakage) and fold 4 23:18 (16 epochs; r
    0.653; no leakage): Testis's tests (00:00): allelic-imbalance direction only 53.1% (largest quarter 62.6%; DeepFARM
    55.4%), caQTL |logFC| AUC 0.47. Fish A22's testis library (`AtlanticSalmon_ATAC_Gonad_Mature_Male_R3`) gives 1,043
    of the 1,494 significant fish-sites and matches none of the 12 fish's genotypes (one allele only at 49% of its het
    sites; every other gonad and liver library 0.3-4.2%): probably another fish's library. Without it 53.9% (largest
    quarter 68.1%), so Testis is weaker than Liver anyway. G (08:58): leave it out of the tests, then upload Testis.
    Rerun without it (config.yaml `allelic_imbalance.exclude_libraries`; jobs 1554256-1554258, 10:01-10:04): 54.5% at
    336 significant fish-sites of 12,183 (largest quarter 65.5%; DeepFARM 54.2%), so Testis stays the weakest. Scorer
    files pass (00:03). TF-MoDISco done 01:31 (54 motifs; DMRT1 and NR5A2 among them), and the release rebuilt 10:04
    without A22 in its tests (624 MB, 32 files; checks and dry run OK; its scorer files are the ones that passed at
    01:41) and uploaded to salmobase at 10:06 (checked over HTTPS); the scorer tests on the new folder pass too
    (1554259, 10:49). Ovary folds 0-3 started 15:08-16:20, fold 4 23:18. Ovary fold 2 done 05:59 (14 epochs; r 0.645,
    bias alone 0.024; no leakage) but it is the first fold of any model to fail ChromBPNet's Tn5 check: largest response
    0.005 (needs < 0.003; every other fold 0.001-0.002, including the other tissues' fold 2 with the same bias model),
    with a sharp Tn5 footprint in its plot. Ovary fold 0 done 08:58 (18 epochs; r 0.672; no leakage) fails it too,
    narrowly: four motifs at 0.003 (ChromBPNet rounds before comparing, so a motif fails from 0.0025), and fold 3 done
    09:41 (18 epochs; r 0.673; no leakage) fails it with 0.004, and fold 1 done 12:31 (21 epochs; r 0.657; LORe no
    excess, AORe +0.046, the highest so far) with 0.005: all four fail, worst on the first Tn5 motif. Ovary fold 4
    trained to 23:40 (26 epochs, best 21) and fails the Tn5 check too (0.005, on the fourth motif; the first 0.004), so
    all five Ovary folds fail. Fold 4 done 02:49 (r 0.662; no leakage): all five Ovary folds are done (r 0.645-0.673,
    bias alone -0.014 to 0.047; JSD 0.535-0.540). Ovary's tests (03:50): allelic-imbalance direction 67.1% (56.3-76.3%)
    but on only 82 significant fish-sites of 13,525 (the shallowest libraries: median 13 reads at tested sites), beating
    DeepFARM on the same sites (52.4%, McNemar p 0.029); gonad caQTL |logFC| AUC 0.54; fold agreement r 0.716. Scorer
    files pass (03:53). TF-MoDISco done 04:18: 43 motifs, 22% of seqlets in Tn5-like motifs (the second-largest pattern
    among them; other models 2-4%), so the bias-free model kept part of Tn5's preference; NR5A2 and GATA4 among the
    rest. Release built 04:19 (629 MB, 32 files; checks, scorer tests and dry run OK; card has no warning yet, as for
    the others). Uploaded to salmobase 18:29 (G, 2026-11-28: "Upload both"; checked over HTTPS). Head kidney (pbs) fold
    0 (task 26) started 02:53 on gn-0. G (08:58): "We'll just give warnings for how well the models work in the end, how
    much they can be trusted": no retraining; it goes into Ovary's card warning. Muscle fold 1 started 05:59, fold 2
    08:59, fold 3 09:41, fold 4 12:31 (80-87 min an epoch; 10-15 epochs done by 02:50; fold 4 can stop from about
    04:25). Muscle fold 4 done 07:17 (12 epochs, best 7; Tn5 corrected; no leakage) but with the lowest counts r of any
    fold so far, 0.562 (bias alone -0.065; others 0.58-0.68); its scoring and Muscle's TF-MoDISco (1543188) started
    07:17. Muscle's TF-MoDISco (08:32): 30% of seqlets in Tn5-like motifs (more than Ovary's 22%), although fold 4
    passes the Tn5 footprint check; MYOG, MEF2 and SIX1 among the rest. Muscle fold 3 done 08:57 (17 epochs; r 0.614; no
    leakage) narrowly fails the Tn5 check (0.003). Head kidney (pbs) fold 2 (task 28) started 08:57. Head kidney (pbs)
    fold 0 done 10:24 (23 epochs at about 20 min; r 0.681, the highest fold so far; Tn5 corrected; no leakage); fold 3
    (task 29) started 10:24; its release (1547343) waits for folds 1-3 (fold 4 is the pilot's). Fold 1 done 13:52 (19
    epochs; r 0.664; Tn5 corrected; no clear leakage); head kidney (polyIC) fold 0 (task 30) started 13:52. Fold 2 done
    15:23 (19 epochs; r 0.645; Tn5 corrected; no leakage); head kidney (polyIC) fold 1 (task 31) started 15:23; Head
    kidney (pbs) fold 3 done 16:44 (r 0.674): all five folds done (r 0.645-0.681; Tn5 corrected; 1% Tn5-like in
    TF-MoDISco); release built 16:44 (496 MB, 16 files, no benchmark or scorer; checks and dry run OK; uploaded 18:29
    with Ovary, checked over HTTPS). Muscle fold 0 done 16:44 (25 epochs; r 0.628; no leakage), Tn5 narrowly not
    corrected (0.003); its scoring started 16:44; head kidney (polyIC) fold 2 (task 32) started 16:48. Muscle fold 1
    done 18:04 (26 epochs; r 0.601; no leakage), Tn5 narrowly not corrected (0.003): three of Muscle's four finished
    folds fail narrowly. Head kidney (polyIC) fold 3 (task 33) started 18:03. Muscle fold 2 done 19:40 (25 epochs; r
    0.599; Tn5 narrowly not corrected; no leakage): all five Muscle folds done (r 0.562-0.628, the lowest tissue; folds
    0-3 narrowly fail the Tn5 check, fold 4 has 30% Tn5-like seqlets). Muscle's tests (21:05): allelic-imbalance
    direction 61.7% at 282 significant fish-sites of 13,985 (largest quarter 74.2%; all 12 muscle libraries match their
    fish), beating DeepFARM (51.1%, McNemar p 0.0095); muscle caQTL |logFC| AUC 0.51; fold agreement r 0.591, the lowest
    so far; on Muscle's fish-sites the Muscle model beats the other tissues' (49-57%). Scorer files pass (21:03).
    Release built 21:05 (634 MB, 32 files; checks, scorer tests and dry run OK); uploaded to salmobase 00:18 on 29
    November (G: "Yes, upload it"; checked over HTTPS). Head kidney (polyIC) fold 0 done 21:35 (23 epochs; r 0.676; Tn5
    corrected; no leakage); head kidney (vibrio) folds 0 and 1 (tasks 35-36) started 21:03 and 21:35. PolyIC fold 1 done
    22:36 (r 0.655; Tn5 corrected; no leakage); vibrio fold 2 (task 37) started 22:36. PolyIC fold 4 can stop from about
    00:15, then 3 h of QC, TF-MoDISco and the release. PolyIC fold 3 done 00:16 (r 0.675; Tn5 corrected; no leakage);
    vibrio fold 3 (task 38) started 00:16. PolyIC fold 2 done 00:56 (r 0.661; Tn5 corrected; no leakage), so only polyIC
    fold 4 is left (can stop from about 02:05, then 3 h of QC); vibrio fold 4 (task 39) started 00:56. PolyIC fold 4
    trained to 01:59 (20 epochs; Tn5 corrected), QC ends about 05:00. Vibrio fold 0 done 02:42 (r 0.674; Tn5 corrected;
    no leakage); the DevMap models start: LateBlastulation fold 0 (task 40) started 02:42 (13 min an epoch). Vibrio fold
    1 done 04:43 (r 0.669; Tn5 corrected; no leakage); its GPU went to another user's job. PolyIC fold 4 done 05:03 (r
    0.667; Tn5 corrected; no leakage): all five polyIC folds done (r 0.655-0.676); TF-MoDISco (1543189) from 05:03, then
    the release (1547344). Freed GPUs go to another user's nf-core run (38 short tasks queued at higher priority), so 4
    of our tasks run until it drains; left as it is. Vibrio fold 2 done 06:07 (r 0.653; Tn5 corrected; no leakage), and
    its GPU went to that queue too, so 3 run; LateBlastulation fold 0 done 06:17 (16 epochs; r 0.628; Tn5 corrected; no
    leakage; profile JSD 0.581, the highest so far, its bias model's too, 0.619); its GPU also went to that queue, so 2
    run. Vibrio fold 3 done 06:47 (r 0.667; Tn5 corrected; no leakage); its GPU went to that queue too, so only vibrio
    fold 4 runs; it trained to 08:02 (23 epochs), QC until about 11:00. PolyIC's TF-MoDISco done 07:59 (62 motifs, none
    Tn5-like; ETS and CTCF largest; an IRF motif, 2% of seqlets, larger than pbs's 1%) and its release built 07:59 (496
    MB, 16 files, no benchmark or scorer; checks and dry run OK): G (09:45): "Wait till all head kidney results are
    ready, then upload them", so polyIC and vibrio go up together once vibrio's release (1547345) is built, checked and
    dry-run; ask G again if its checks fail. Vibrio fold 4 done 11:15 (r 0.673; Tn5 corrected; no leakage): all five
    vibrio folds done (r 0.653-0.674), so all three head kidney models are trained; vibrio's TF-MoDISco (1543194) from
    11:15, then its release (1547345). No task of ours runs: other users' jobs hold every usable GPU, one more waits
    ahead of ours; task 41 showed JobArrayTaskLimit with none running, a stale label: it started at 11:24 on gn-0
    (LateBlastulation fold 1); fold 2 (task 42) started 11:32 and fold 3 (task 43) 11:38, both on gn-1 (12 min an
    epoch). Vibrio's TF-MoDISco done 14:07 (50 motifs, none Tn5-like; IRF 1.6%), release built 14:07 (496 MB, 16 files;
    checks and dry run OK); polyIC and vibrio uploaded together at 14:10 (G's 09:45 go-ahead; checked over HTTPS): 9 of
    14 models on salmobase, the five DevMap ones left. Estimate (step 5 report): training ends about Tuesday 1 December
    01:30-11:00 with 3-4 GPUs, Monday 15:00 with six; TF-MoDISco and releases about 3 h more. LateBlastulation fold 3
    done 14:46 (14 epochs; r 0.638; Tn5 corrected; no leakage); its GPU went to another user's job. LateBlastulation
    fold 4 (task 44) started 15:03 on gn-0. LateBlastulation fold 2 done 15:19 (18 epochs; r 0.615; Tn5 corrected; no
    leakage); MidGastrulation fold 0 (task 45) started 15:19 on gn-1. LateBlastulation fold 1 done 15:41 (20 epochs; r
    0.635; Tn5 corrected; no leakage), so folds 0-3 are done (r 0.615-0.638); MidGastrulation fold 1 (task 46) started
    15:42 on gn-0, fold 2 (task 47) 16:20 on gn-1 (12-13 min an epoch, as estimated), fold 3 (task 48) 16:41 on gn-0:
    all four MidGastrulation folds training. EarlySomitogenesis fold 0 (task 49) started 16:51 on gn-1: six of our tasks
    running, the limit. LateBlastulation fold 4 trained to 19:07 (19 epochs), QC until about 22:10. MidGastrulation fold
    0 done 19:33 (21 epochs; r 0.636; profile JSD 0.550, lower than LateBlastulation's 0.58; Tn5 corrected; no leakage);
    EarlySomitogenesis fold 1 (task 50) started 19:33 on gn-1 (17 min an epoch for fold 0). MidGastrulation fold 1 done
    20:13 (22 epochs; r 0.637; JSD 0.551; Tn5 corrected; no leakage); EarlySomitogenesis fold 2 (task 51) started 20:13
    on gn-0. MidGastrulation fold 2 done 20:20 (20 epochs; r 0.629; JSD 0.554; Tn5 corrected; no leakage);
    EarlySomitogenesis fold 3 (task 52) started 20:20 on gn-1. Only MidGastrulation fold 3 is left of MidGastrulation
    (can stop from about 20:45), then its release (1547347). MidGastrulation fold 3 done 20:59 (21 epochs; r 0.652; Tn5
    corrected; no leakage): all five MidGastrulation folds done (r 0.629-0.653; the pilot's fold 4 has a weak LORe hint,
    +0.035); release built 20:59 (495 MB, 16 files, no benchmark or scorer; checks and dry run OK). G (21:09): "Wait for
    all DevMap": the five DevMap releases go up together once all are built, checked and dry-run (as head kidney's); ask
    G again if a check fails. Its GPU went to the significance pilot (job 1559124; `reports/step11_significance.md`),
    done 21:48 (49 min); EarlySomitogenesis fold 4 (task 53) started 21:48 on gn-0. The full null run (about 145
    GPU-hours): G (22:00): "Two GPUs now, Gill first", so training's array is limited to 4 tasks at once from 22:00 (was
    6) and the null array (job 1559129, 25 tasks, at most 2 at once; Gill folds 0-4 first, each with the gill layer's
    216,592 SNPs) takes the next two GPUs freed; when training ends, the null array may take six. LateBlastulation fold
    4 done 22:13 (19 epochs; r 0.641; Tn5 corrected; LORe +0.027, level with no block, no clear leakage): all five
    LateBlastulation folds done (r 0.615-0.641); its TF-MoDISco (1543195) from 22:13, then its release (1547346). Its
    GPU went to the first null task (1559129_1, Gill fold 0, done about 03:30). EarlySomitogenesis fold 0 done 23:20 (22
    epochs; r 0.638; profile JSD 0.600, the highest so far, its bias model's too; Tn5 corrected; no leakage); its GPU
    went to the second null task (1559129_2, Gill fold 1). Four training tasks run (EarlySomitogenesis 1-4), the limit;
    MidSomitogenesis fold 0 (task 54) is next. LateBlastulation's TF-MoDISco done 23:45 (39 motifs, none Tn5-like;
    SP/KLF, CTCF, NFY, AP-1, T-box, SOX) and its release built 23:45 (495 MB, 16 files; checks and dry run OK): two of
    the five DevMap releases wait on Orion for the joint upload. EarlySomitogenesis fold 1 done 01:04 on 30 November (19
    epochs; r 0.613; Tn5 corrected; no leakage); MidSomitogenesis fold 0 (task 54) started 01:04 on its GPU.
    EarlySomitogenesis fold 2 done 02:14 (21 epochs; r 0.623; Tn5 corrected; no leakage); MidSomitogenesis fold 1 (task
    55) started 02:14 on its GPU. EarlySomitogenesis fold 3 done 02:30 (22 epochs; r 0.633; Tn5 corrected; no leakage),
    so only its fold 4 is left (can stop from about 03:40, then 3 h of QC); MidSomitogenesis fold 2 (task 56) started
    02:30. MidSomitogenesis fold 0 done 07:16 (22 epochs; r 0.624; Tn5 corrected; no leakage); fold 3 (task 57) started
    07:16 on its GPU. MidSomitogenesis fold 1 done 07:31 (18 epochs; r 0.593, the lowest DevMap fold so far, a card
    warning; Tn5 corrected; no leakage); fold 4 (task 58) started 07:31 on its GPU. EarlySomitogenesis fold 4 done 07:45
    (26 epochs; r 0.636; Tn5 corrected; no leakage): all five EarlySomitogenesis folds done (r 0.613-0.638; JSD
    0.600-0.606); its TF-MoDISco (1543196) started 07:45, then the release (1547348). LateSomitogenesis fold 0 (task
    59), the last DevMap model, started 07:45. MidSomitogenesis fold 2 done 07:53 (19 epochs; r 0.588, lower still; Tn5
    corrected; no leakage); LateSomitogenesis fold 1 (task 60) started 07:53. EarlySomitogenesis's TF-MoDISco done 09:03
    (44 motifs, 2% Tn5-like; CTCF, SP/KLF, NFY, AP-1, ETS, NRF1) and its release built 09:03 (495 MB, 16 files; checks
    and dry run OK): three of the five DevMap releases wait on Orion for the joint upload. MidSomitogenesis fold 3 done
    13:08 (21 epochs; r 0.634, its best fold; Tn5 corrected; no leakage); LateSomitogenesis fold 2 (task 61) started
    13:08 on its GPU. MidSomitogenesis fold 4 trained to 13:16 (22 epochs), QC with contribution scores until about
    16:15. LateSomitogenesis fold 0 done 14:39 (24 epochs; r 0.634; profile JSD 0.568, lower (better) than any Early- or
    MidSomitogenesis fold; Tn5 corrected; no leakage); fold 3 (task 62) started 14:39 on its GPU, so only fold 4 (task
    63) waits. LateSomitogenesis fold 1 done 16:03 (29 epochs; r 0.613, as EarlySomitogenesis fold 1 on the same
    chromosomes; Tn5 corrected; no leakage); its GPU went to another user's job, so fold 4 still waits. MidSomitogenesis
    fold 4 done 16:17 (22 epochs; r 0.600; Tn5 corrected; no leakage): all five MidSomitogenesis folds done (r
    0.588-0.634, folds 1, 2 and 4 below EarlySomitogenesis's on the same chromosomes, a card warning; JSD 0.592-0.599);
    its TF-MoDISco (1543197) from 16:19, then the release (1547349). LateSomitogenesis fold 4 (task 63, job 1543178),
    the last training task, started 16:17 on its GPU. MidSomitogenesis's TF-MoDISco done 17:42 (44 motifs, 2% Tn5-like;
    SP/KLF, CTCF, NFY, ETS, AP-1, ZNF143) and its release built 17:42 (495 MB, 16 files; checks and dry run OK): four of
    the five DevMap releases wait on Orion for the joint upload. LateSomitogenesis fold 2 done 18:18 (18 epochs; r
    0.620; Tn5 corrected; no leakage); its GPU went to the null array. LateSomitogenesis fold 3 done 21:16 (23 epochs; r
    0.608, below Early- and MidSomitogenesis's 0.633-0.634 on the same chromosomes; Tn5 corrected; no leakage); its GPU
    went to the null array too. Fold 4, the last training task, stopped at 22:11 (22 epochs, best 17) and its QC ended
    01:10 on 1 December (r 0.627; Tn5 corrected; no leakage): training is over, all 63 tasks done. LateSomitogenesis r
    0.608-0.634, JSD 0.568-0.574 (best of the three somitogenesis models); fold 3 below the others on its chromosomes, a
    card warning. Its TF-MoDISco done 02:24 (1 h 14 min; 35 motifs, none Tn5-like; SP/KLF, CTCF, NFY, bHLH, AP-1, ETS,
    AP-2) and its release built 02:24 (496 MB, 16 files; checks and dry run OK). All five DevMap releases built, checked
    and dry-run together (80 files, 2.59 GB, nothing deleted); uploaded together 02:29-02:30 (G: "Wait for all DevMap";
    the server's copies match SHA256SUMS; public downloads checked over HTTPS; step 6 report). All 14 models are on
    salmobase. The folder's README (G, 1 December 11:00: brief, for people discovering the data, linking the now public
    GitHub repository): source salmobase/README.md, rendered and sent by scripts/08_salmobase_readme.sh to
    datafiles/datasets/chrombpnet/ (README.md and README.html) at 11:18-11:19; checked over HTTPS (step 6 report). Left:
    the cards' trust and warnings sections and wording fixes, then a re-upload with G's go-ahead. Head kidney (polyIC)
    fold 4 (task 34) started 19:26. Muscle folds 0-2 still improving at 13:30-13:55 (best epochs 20-21): can stop from
    about 16:25, 17:50 and 19:25. Head kidney (pbs) fold 1 (task 27) started 07:17; fold 0 trains at 19 min an epoch.
    Brain's TF-MoDISco done 17:44 (40 motifs; CTCF, NEUROD1, RFX, ASCL1 among the largest); Brain fold 3 done 04:27 (21
    epochs; r 0.666, bias alone 0.065; LORe +0.013, within noise), so all five Brain folds are done; Brain's tests
    (05:10): allelic-imbalance direction 61.9% (largest quarter 79.8%; all 12 brain libraries match their fish, A22's
    included), caQTL |logFC| AUC 0.50 (no-allele control 0.68), fold agreement r 0.774, the highest so far; on Brain's
    fish-sites the Brain model beats Testis, Liver and Gill (61.9% against 56-58%). No DeepFARM brain tracks. Scorer
    files pass (05:14), and the release built 05:14 (624 MB, 32 files; checks, scorer tests and dry run OK); uploaded to
    salmobase at 08:59 (G's go-ahead; checked over HTTPS). Muscle fold 0 started 04:27 on its GPU. Details:
    `reports/step5_tissue_models.md`.
  - **Significance (2026-12-01 15:55; `reports/step11_significance.md`):** G asked for empirical p-values against a
    dinucleotide-shuffled null, made exactly as Marderstein, Kundu et al. 2025 with variant-scorer (salmo-snp
    docs/CHROMBPNET.md on its branch `claude/amazing-mendel-yr01wa`). Pilot (Gill fold 0, 10,000 null variants; job
    1559124): 49 min; full run about 145 GPU-hours. G (22:00): "Two GPUs now, Gill first": null array 1559129 (25 tasks,
    2 at once; Gill folds 0-4 first, each with the gill layer's 216,592 SNPs), training's array limited to 4. Then
    Gill's summary (job 1559138: held-out and mean-of-five p-values, shares, and the published chrombpnet_gill.tsv.gz
    with pvalue and jsd_pvalue) and scorer files (job 1559139: null.npz, manifest null block, test_variants.tsv with
    p-values, chrombpnet_predict.py 1.1.0; self-tests) run when its five nulls are done. Gill fold 0 done 04:22 (6 h 9
    min, 45 GB; the null, the random SNPs and the layer's 216,586 SNPs, the published file's set); fold 2 (task 3)
    started on its GPU; fold 1 done 05:13 (5 h 53 min) and fold 3 (task 4) started on its GPU; fold 2 done 10:29 (6 h 7
    min, 52 GB) and fold 4 (task 5, the last of Gill's) started on its GPU; fold 3 done 11:06 (5 h 52 min) and Liver
    fold 0 (task 6) started on its GPU. Training's last task started 16:17, so the null array's limit went up to 3 at
    16:22 (training holds 3). Liver fold 0 done 16:29 (5 h 24 min, 38 GB); Liver fold 1 (task 7) started on its GPU;
    Gill fold 4 done 16:37 (6 h 8 min): all five Gill nulls done; Liver folds 2 and 3 (tasks 8-9) started 16:37-16:38,
    so three null tasks run. Gill's summary (1559138) gave the shares but rewrote one published row's 0 as 0.0, and the
    scorer files (1559139) failed their check of null.npz against variant-scorer (up to 12 null variants apart): float32
    ties (the null's logFC lies on a 1e-7 grid; fold 0 has 580,477 distinct values in 1,000,000), which variant-scorer
    breaks by text rounding. Fixed (5ababa6: the check allows each SNP's ties; the score file keeps the published lines
    byte for byte) and rerun: summary 1559968 and scorer 1559969 (both backends PASS), done 16:53. Gill's p-values are
    ready in <results>/null/v1/Gill/ (gill_layer/chrombpnet_gill.tsv.gz with pvalue and jsd_pvalue, sha256 b9f6fd22...;
    scorer/). Random public SNPs |logFC| P < 0.01 2.74% held out (1.54% mean of five), gill layer 2.34% (1.32%); JSD
    1.46% and 3.13%. Null limit 4 at 18:19 (LateSomitogenesis fold 2 ended); Liver fold 4 (task 10) started 18:20. Null
    limit 5 at 21:17 (LateSomitogenesis fold 3 ended); Brain fold 0 (task 11, job 1561629) started 21:18. Liver fold 1
    done 21:54 (5 h 25 min, 49 GB); Brain fold 1 (task 12) started on its GPU. Liver fold 3 done 21:56 (5 h 18 min, 52
    GB); Brain fold 2 (task 13) started on its GPU. Liver's summary (1561733) and scorer files (1561734) queued behind
    Liver folds 2 and 4 (tasks 8 and 10). Liver fold 2 done 22:15 (5 h 38 min, 41 GB); Brain fold 3 (task 14) started on
    its GPU. Liver fold 4 done 23:36 (5 h 17 min, 45 GB): all five Liver nulls done; Brain fold 4 (task 15) started on
    its GPU, so all five Brain nulls run. Liver's summary (1561733, 21 s) and scorer files (1561734, 4 min 41 s; both
    backends PASS) done 23:41, in <results>/null/v1/Liver/: random public SNPs |logFC| P < 0.01 1.27% held out (0.64%
    mean of five), P < 0.05 5.07%; JSD 0.75%; Liver's null is near nominal, unlike Gill's (2.74%). Publishing waits for
    G, as Gill's. Brain's summary (1561758) and scorer files (1561759) queued behind Brain's nulls (tasks 11-15).
    Training ended 01:10, so the null limit went to 6 at 01:15 (all six of our GPUs); Testis fold 0 (task 16) started
    01:15. Brain fold 0 done 02:23 (5 h 6 min, 42 GB); Testis fold 1 (task 17) started on its GPU. Brain fold 2 done
    02:58 (5 h 1 min, 38 GB); Testis fold 2 (task 18) started on its GPU. Brain fold 1 done 03:04 (5 h 10 min, 39 GB);
    Testis fold 3 (task 19) started on its GPU. Brain fold 3 done 03:38 (5 h 23 min, 42 GB); Testis fold 4 (task 20)
    started on its GPU: all five Testis nulls running. Brain fold 4 done 04:39 (5 h 2 min, 45 GB): all five Brain nulls
    done; Ovary fold 0 (task 21) started on its GPU. Brain's summary (1561758, 21 s) done 04:39: random public SNPs
    |logFC| P < 0.01 1.41% held out (0.69% mean of five), P < 0.05 5.88%; JSD 0.87%. Brain's scorer files (1561759, 5
    min 31 s; both backends PASS) done 04:45, in <results>/null/v1/Brain/; publishing waits for G, as Gill's and
    Liver's. Testis's summary (1561804) and scorer files (1561805) queued behind Testis's nulls (tasks 16-20). Testis
    fold 0 done 06:15 (5 h 1 min, 38 GB); Ovary fold 1 (task 22) started on its GPU. Testis fold 1 done 07:30 (5 h 6
    min, 40 GB); Ovary fold 2 (task 23) started on its GPU. Testis fold 2 done 07:58 (5 h 0 min, 39 GB); Ovary fold 3
    (task 24) started on its GPU. Testis fold 3 done 08:11 (5 h 7 min, 39 GB); Ovary fold 4 (task 25, the last) started
    on its GPU: all 25 tasks started. Ovary (441,527 peaks) about 5.5 h a run: the last end about 13:45. Testis fold 4
    done 09:01 (5 h 23 min, 44 GB): all five Testis nulls done; five tasks left (Ovary folds 0-4). Testis's summary
    (1561804, 21 s) and scorer files (1561805, 4 min 39 s; both backends PASS) done 09:06, in <results>/null/v1/Testis/:
    random public SNPs |logFC| P < 0.01 1.63% held out (0.82% mean of five), P < 0.05 5.62%; JSD 0.92%; publishing waits
    for G. Ovary's summary (1561840) and scorer files (1561841) queued behind Ovary's nulls (tasks 21-25). Ovary fold 0
    done 10:02 (5 h 23 min, 39 GB); four tasks left, the last ending about 13:35. Ovary fold 1 done 11:40 (5 h 25 min,
    39 GB). Ovary fold 2 done 12:58 (5 h 29 min, 39 GB); Ovary fold 3 done 13:25 (5 h 27 min, 43 GB). Ovary fold 4 done
    13:41 (5 h 30 min, 42 GB): the null array's 25 tasks are all done (22:12 on 29 November to 13:41 on 1 December; 136
    GPU-hours). Ovary's summary (1561840, 23 s) and scorer files (1561841, 6 min 48 s; both backends PASS) done 13:48,
    in <results>/null/v1/Ovary/: random public SNPs |logFC| P < 0.01 1.86% held out (0.97% mean of five), P < 0.05
    6.67%; JSD 0.94%. All five models' p-values are ready (Gill, Liver, Brain, Testis, Ovary). **Published 15:49 on
    2026-12-01** (G: "Upload the gill p-values", "Mean of five first" after salmo-snp's brief changed to DECISIONS #82,
    then "Get everything up to date, and delivered live on salmobase datafiles for salmo-snp to use them"): the five
    releases gained scorer/null.npz and background_mean.npz (scorer 1.2.0, P-values bullet on the cards) and
    Gill/scores/chrombpnet_gill.tsv.gz is the mean of five with pvalue and jsd_pvalue (sha256 0da409ca); step 11 report,
    last section. Muscle's nulls (array 1564569 from 15:29) done 21:16-21:21 (5 h 47 min-5 h 52 min, 41-48 GB); its
    summary (1564570, 23 s) done 21:21: random public SNPs |logFC| P < 0.01 2.06% held out (1.03% mean of five), P <
    0.05 7.09%; JSD 1.24%. Its scorer files (1564571; both PASS) were published and uploaded 21:42 with the six
    BodyMap releases (the five others' cards now cite Marderstein, Kundu et al. with DOI links), checked over HTTPS,
    and the salmobase README went up at 21:43 (step 11 report, "Muscle's p-values on salmobase"). The scoring array 1566829 raised to six at 21:23 and the null array 1566830 to six (it
    starts after the scoring array). When training's last tasks have all started, raise the null array's limit (`scontrol update
    JobId=1559129 ArrayTaskThrottle=<n>`) as training's GPUs free, keeping ours at six; the other models' nulls end
    about Tuesday evening; Gill's p-values ready about 17:30-18:00 on 30 November. Tell G when the gill results are
    checked and usable for salmo-snp (G, 22:25); publishing them on salmobase needs G's go-ahead.
  - **The same release data for every model (G, 2026-12-01 evening: "make sure all the release data is the same for
    every model"):** the three head kidney and five DevMap releases had no `benchmark/`, `scorer/` or null. Queued
    20:20 by `scripts/15_catchup_submit.sh` (job IDs in `<results>/benchmark/chain_jobs_catchup.tsv`; step 6 report,
    last section): the benchmark scoring array 1566829 (80 tasks, `scripts/06_bench_array.sbatch`: each model's five
    held-out and five agreement scorings), then per model its tests, scorer files and release; the null array 1566830
    (40 tasks) after the whole scoring array, then per model its null summary and null scorer files. Both arrays start
    at %1 (with Muscle's five nulls, six GPUs): raise them with `scontrol update JobId=<array> ArrayTaskThrottle=<n>`
    as Muscle's tasks end, keeping ours at six. No genotyped fish or caQTL for these models, so their benchmark is fold
    agreement, per-fold QC and the cross-model tables. About 19 GPU-hours of scoring and 210 of nulls: done about
    midday Thursday 3 December at six GPUs. Then their trust texts (P-values bullet, no more "no scorer"), the same
    publishing as the other six (G's "delivered live on salmobase datafiles"), and both READMEs.
    Benchmark scoring done 00:19 on 2 December (80 tasks; none failed). All eight have tests, scorer files (both
    backends PASS) and releases with `benchmark/` and `scorer/`. Fold agreement r: 0.70-0.72 for head kidney and
    0.75-0.78 for DevMap. On the brain and liver allelic-imbalance sites they are right at 0.54-0.59, above chance but
    below the matching tissue's model (step 6 report, last section). The null array 1566830 runs six at once from
    00:19. The first four (PBS folds 0, 2 and 4, polyIC fold 0) were done by 05:09 (about 4 h 47 min each), so the
    last end about 10:00 on Thursday 3 December.
    The three head kidney models (trust texts 48933e3, ab47917, 344905e) and the six BodyMap cards (the new
    `cards/common_trust.md` text) uploaded 14:58-15:01 on 2 December, checked over HTTPS; READMEs (8553dce) sent 15:03
    (step 11 report, "The head kidney and DevMap models' p-values"). LateBlastulation's nulls done 19:16 on 2 December
    (about 4 h 40 min-5 h each); trust text 8e2fda7, release 1571572 and its test 1571573 (all pass) at 19:25-19:32.
    MidGastrulation's nulls done 23:53 on 2 December; summary 1566854, scorer 1566855 (both backends PASS), trust text
    c45e362, published 00:05 on 3 December; release 1571765 and its test 1571766 (all pass) at 00:05-00:11. EarlySomitogenesis's nulls done 01:36;
    summary 1566859, scorer 1566860 (PASS), trust text 79bf314, published 01:45; release 1571771 and its test
    1571772 (all pass) at 01:45-01:50. MidSomitogenesis's nulls done 05:10; summary 1566864, scorer 1566865 (PASS),
    trust text cfc6cc5, published 05:19; release 1571777 and its test 1571778 (all pass) at 05:19-05:25. LateSomitogenesis's nulls done 09:44 (all 40 done);
    summary 1566869, scorer 1566870 (PASS), trust text 7b2e6f9, published 09:53; release 1571890 and its test 1571891
    (all pass) at 09:53-09:58. Uploaded 10:01-10:03, checked over HTTPS, second dry
    run empty; READMEs (fc1bb6c) sent 10:04 and checked. All 14 releases on salmobase now carry `scorer/`, the nulls,
    `benchmark/` and matching cards: this catch-up is done. Don't rebuild a
    DevMap release while its own nulls run (they read its `scorer/`). Check each with
    `<scratchpad>/check_catchup_releases.sh` (only MODEL_CARD.md changes against the share; `benchmark/` and `scorer/`
    new).
  - **Public SNP scoring (G, 2026-12-02 evening: "Yes start the public SNP scoring then", with salmo-snp's brief; step
    13 report):** SNP list 1571642 done 21:02 (9,287,924 SNPs; 1,581,500 in a model's peaks, the brief's 1,581,498
    plus two known_loci SNPs; 7 chunks). Estimate from the gill layer's runs (14.55 ms a SNP per fold model): stage 1,
    the in-peak SNPs with all 14 models, 447 GPU-hours, 3.1 days on six GPUs; stage 2, the other 7.7 million, 2,181.
    Pilot 1571643 (Gill fold 0, 98,844 SNPs) waits for null tasks 31-35 to end (about 05:00 on 3 December), so our
    GPU jobs stay at six. Stage 1 approved (G, 2 December: "Yes, stage 1"): array 1571647 (490 tasks) queued held;
    after the pilot checks out (`<scratchpad>/check_pilot.sh`), `scontrol release 1571647`, at %1 while the DevMap
    nulls run, raised with `scontrol update JobId=1571647 ArrayTaskThrottle=<n>` as they end (all our GPU jobs at
    most six). Merges 1571648-1571661 afterok each model's 35 tasks (`<results>/public/v1/jobs_stage1.tsv`);
    uploads only when G says: ask before each model's, even once its checks pass (G, 3 December: "Ask me first";
    replaced on 4 December, below).
    Pilot done 05:34 on 3 December: 14.64 ms a SNP, 4.9 GB, scores as the gill layer's
    (two SNPs near chromosome starts can't be scored). Array memory lowered to 24 GB and released 05:37 at %1; task 1
    started 05:37. Raised to %2 at 06:44 (null task 36 ended 06:40), %3 at 09:20 (task 37 ended), %4 at 09:26 (task 38), %5 at 09:32 (task 39), %6 at 09:47 (task 40, the last null, ended 09:44); keep it at %6. 14:32: 26 tasks done (58 min each, 8 GB),
    none failed, but only two run: another user's array holds three GPUs until about Friday evening and whole-node
    jobs hold gn-2 and gn-3; end Monday 7 to Wednesday 9 December. Check each model's files with
    `<scratchpad>/check_handback.sh <model> <key>` when its merge ends. Gill's files done 16:47 (merge 1571648; 30.6 GPU-h) and every check passes: the same values as the
    live gill layer on its 216,586 SNPs. Uploaded 18:27-18:28 (G: "Yes, upload Gill"), checked over HTTPS: releases now carry `scores/` (f626949;
    07_release.sbatch copies them in, with a `.sha256` each, and the card lists them), so the layer salmo-snp reads
    has all 1,581,477 SNPs. Each next model: after its merge, `check_handback.sh`, rebuild its release
    (`scripts/submit.sh scripts/07_release.sbatch <model>`), dry run, ask G (until 4 December), upload,
    `<scratchpad>/check_https_scores.sh <model>`, second dry run. Neither README described `scores/` yet (done
    7 December). Liver's files done 09:39 on 4 December
    (merge 1571649; 30.7 GPU-h): every check passes, and `<scratchpad>/check_vs_step11.sh liver Liver` matches step
    11's Liver scores of the random public SNPs in the list (18,786). Only one task runs since about 09:10 (other
    users hold the GPUs); end about Tuesday 8 to Thursday 10 December. Liver's release rebuilt (1575065, 09:48) and
    dry run 09:49: only the card, SHA256SUMS and the new `scores/` change. Uploaded 10:43 (G: "Yes upload liver"),
    checked over HTTPS; a second dry run sends nothing. From 10:26 none of our tasks ran (no time limit, so SLURM
    could not backfill them): 3 h set on tasks 72-490 at 10:58 (6 h at 10:50 was not enough), and task 72 started.
    G, 4 December: "Prioritize managing the jobs efficiently and quickly through the slurm queue. When a tissue is
    successfully finished you can upload it to salmobase as you go. Report when salmobase has all the results
    needed for salmo-snp. We will lastly update documentation and reports and push to the repo"; and on the CPU
    nodes: "Don't flood the server though, be mindful and considerate of other users", "Use what is free though".
    So:
    - limits of 1:30 on the GPU tasks and 0:45 on the last chunks (11:31);
    - the DevMap models on a CPU array at 32 CPUs a task, at most 24 at once (1575196; the scores equal the
      GPU's);
    - models moved between the lanes to balance them (`<results>/public/v1/jobs_stage1.tsv`);
    - each model uploaded as soon as its checks passed.
    **Stage 1 done 7 December 05:20:**
    - All 14 models' scores are on salmobase in each release's `scores/`: 1,581,477 SNPs each. The other 23 lie
      within 1,057 bp of the start of chromosomes 2, 6 and 15.
    - Each model was checked against step 11's scores and over HTTPS, and a final sweep found no mismatch.
    - Compute: 321.8 GPU-hours and 46,736 CPU-hours.
    - READMEs for the release and each `scores/` folder were sent at 07:52 (G: "Write appropriate readmes and add
      them to data directories on salmobase"; `scripts/salmobase_readmes.py`, `scripts/08_salmobase_readme.sh`).
    - salmo-snp's release atlantic_salmon-Ssal_v3.1-2026-12-07 carries the 14 as one layer, `chrombpnet`. This
      chat built and published it on Orion at G's request, 21:16, checked value for value against these files.
    - The record is the step 13 report and `<results>/public/v1/notes_stage1.md`.
    The per-fold tables (`<results>/public/v1/<model>/chunk_*`, 88.1 GB) and the scoring pilots' folders were
    removed on 8 December (G: "Do the clean up now"). The file list and the kept logs are in `<results>/logs/`
    (`cleanup_stage1_20261208.*`, `stage1_scoring_logs_20261208.tar.gz`). Stage 2 (the other 7.7 million SNPs) is
    G's decision.
  - **Three priorities, before other work (G, 2026-12-08):** "Run the cross-species pilot, but only select
    conditions. Start with bodymap liver and brain for testing. Do in parallel the contribution-score tracks. Then if
    there's room on the cluster do the LD-expanded gill eQTL test too. These 3 tasks are the priority before other
    work." So, run from one chat to keep our GPU jobs at six:
    1. **Contribution-score tracks** (hand-back item 7; `reports/step14_tracks.md`): every model's training peaks,
       each scored by the fold that held its chromosome out, with ChromBPNet's interpret (counts head, bias-free
       model), in 351 tasks of up to 10,000 peaks (`scripts/19_contrib_tasks.sh`, `19_contrib_array.sbatch`); then
       one bigWig per model (`20_contrib_merge.sbatch`). Timing array 1582031 (6 tasks, 11:16), then 1582044
       (tasks 7-351, five at a time, 1:30 limit). About 55 minutes per 10,000 peaks (the timing tasks), so about 290
       GPU-hours: two and a half days at five GPUs. **Gill done (15:47):** its 25 tasks took 18.9 GPU-hours (0.32 s
       a peak, so about 283 GPU-hours for all 14); merge 1582724 (5 min 13 s, CHECK=1: ChromBPNet's writer and ours
       agree at all 18,761,093 positions of one chunk); 212,432 of 212,433 peaks in the bigWig (the one left out runs
       off the start of chr15). Each other model is merged, without CHECK, as its tasks finish. Six at a time from
       16:11 (the pilot over, the sixth GPU free and no other user's GPU job waiting): about 262 GPU-hours were left,
       so the last tasks end about midday on Thursday 10 December if six keep running. **Liver done (21:59):** its
       42 tasks took 34.9 GPU-hours (0.320 s a peak). Merge 1583497 waited for memory on orion and was moved to the
       overflow partition with 30 minutes and 20G. It ran 7 min 25 s on cn-36 and peaked at 10.2 GiB. The bigWig
       has 392,221 of 392,222 peaks (the one left out is at the start of chr15, as Gill's). Merges now ask for 16G
       (Ovary 24G, Muscle 32G) and `--time=0:30:00`, in orion or overflow. `scripts/contrib_spot_check.py` checks
       each track. **Brain done (01:34, 9 December):** 30 tasks, 24.5 GPU-hours; merge 1583809 (5 min 29 s on
       cn-36, 7.6 GiB); all 275,643 peaks in the bigWig, checks OK. **Testis done (05:46):** 29 tasks, 23.5
       GPU-hours; merge 1583882 (6 min 22 s on cn-37, 7.2 GiB); 263,641 of 263,642 peaks (the one left out at the
       start of chr15, as Gill's and Liver's), checks OK. **Ovary done (12:17):** 47 tasks, 39.3 GPU-hours; merge
       1584257 (`--mem=24G`, 8 min 19 s on cn-37, 11.5 GiB); 441,526 of 441,527 peaks (the one left out again at
       the start of chr15), checks OK. **Muscle done (21:50):** 65 tasks, 56.1 GPU-hours; merge 1586876
       (`--mem=32G`, 11 min 30 s on cn-37, 15.2 GiB); 624,195 of 624,196 peaks (the one left out again at the
       start of chr15), checks OK. **HeadKidney_invivo_pbs done (23:47):** 15 tasks, 12.8 GPU-hours; merge 1587432
       (3 min 1 s on cn-37, 2.1 GiB); 144,325 of 144,326 peaks (the one left out again at the start of chr15),
       checks OK. **HeadKidney_invivo_polyIC done (02:36, 10 December):** 18 tasks, 13.4 GPU-hours; merge 1588153
       (3 min 9 s on cn-37, 4.3 GiB); 149,490 of 149,491 peaks (the one left out again at the start of chr15),
       checks OK. **HeadKidney_invivo_vibrio done (06:33):** 15 tasks, 11.7 GPU-hours; merge 1589144 (2 min 45 s
       on cn-37, 3.8 GiB); 130,986 of 130,987 peaks (the one left out again at the start of chr15), checks OK. All
       three head kidney tracks have lowest values much nearer zero (-0.075 to -0.156) than the six before them.
       **LateBlastulation done (09:26):** 10 tasks, 8.2 GPU-hours; merge 1589809 (1 min 55 s on cn-37, 1.4 GiB);
       all 91,294 peaks in the bigWig, checks OK; its lowest value (-0.103) is near zero too. **MidGastrulation
       done (11:57):** 10 tasks, 7.9 GPU-hours; merge 1589870 (1 min 56 s on cn-37, 1.4 GiB); all 87,681 peaks,
       checks OK. **EarlySomitogenesis done (15:40):** 15 tasks, 11.2 GPU-hours; all 124,487 peaks, checks OK. Its
       merge failed twice at container start (1590137 on cn-37, 1590138 on cn-31: `/mnt/archiveprojects` "stale
       file handle"); `in_image` now skips that mount, and 1590139 ran (2 min 39 s on cn-37, 3.6 GiB).
       **MidSomitogenesis done (19:18):** 15 tasks, 11.1 GPU-hours; merge 1590231 (3 min 9 s on cn-37, 3.6 GiB);
       all 123,990 peaks, checks OK. **LateSomitogenesis done (22:50):** 15 tasks, 11.2 GPU-hours (gn-1 freed up
       at 21:52 and ran the last three); merge 1590244 (2 min 40 s on cn-37, 3.6 GiB); 125,575 of 125,576 peaks
       (the one left out at the start of chr6, for the same reason), checks OK. **All 14 tracks merged and checked
       (22:52 on 10 December):** 351 tasks, 284.8 GPU-hours, 23.3 GB of bigWigs. Releases rebuilt (jobs
       1590245-1590258): each differs from the share's copy only by `tracks/` and the card's tracks and commit lines.
       Dry run OK (22:58; the server had 592 GB free). **On salmobase** (G, 2026-12-11: "Push data to
       salmobase and make the documentation and git up to date"): uploaded 13:35-14:09 on 11 December, 23.3 GB;
       every server copy matches its `SHA256SUMS`; over HTTPS the sizes, cards, checksum files and one whole bigWig
       check out; a second dry run had nothing to send. READMEs sent 14:22 (74 files, 28 of them the new `tracks/`
       pages). Details: `reports/step14_tracks.md`, "To salmobase". The chunks' scores
       (93 GB on scratch, with the four-base scores that motif calling would need) stay until G decides.
    2. **Cross-species pilot, Liver and Brain** (`reports/step15_crossspecies.md`): the salmon models on rainbow
       trout ATAC (AQUA-FAANG's trout BodyMap, all 12 libraries of each tissue, as on salmobase's trackhub). Trout
       inputs: `scripts/21_trout_inputs.sbatch` (jobs 1582040 Liver, 1582041 Brain). Test 1: do the models predict
       how open trout peaks are (counts r, against salmon's own held-out r)? Test 2: in copy pairs from AQUA-FAANG's
       comparison table where one copy is open in the tissue and the other isn't (salmon and trout orthologs; the two
       Ss4R copies in each species), does the model predict the open copy higher? Pairs: 22_crossspecies_pairs.sbatch
       (job 1582047, 36 s: 462,207 windows in pairs discordant in Liver or Brain); predictions on a GPU:
       23_crossspecies_predict.sbatch, test 2 first as it needs no trout inputs (1582082 Liver, 1582083 Brain), then
       test 1 (1582084 Liver, 1582085 Brain; 1582056 and 1582057, both parts in one job, were cancelled before they
       started); results: 24_crossspecies_eval.sbatch (1582086; again 1582425, 1582429). While they ran (2 h 49 min of
       GPU), the track array ran four at a time (back to five at 13:38). **Result (14:08): the models transfer.**
       Trout peaks' counts r 0.624 (Liver) and 0.615 (Brain) with no fold that saw the salmon ortholog, against 0.659
       and 0.655 on held-out salmon peaks; the open copy of a trout homeolog pair picked at 0.665 and 0.716 (balanced
       accuracy; the two salmon copies 0.688 and 0.707; GC baseline 0.53-0.55), the tissue's own model above the
       other's on every pair type. **Not extended** (G, 2026-12-08: "Don't extend the cross-species pilot, let's
       keep it to this level of testing for now, for the last reports."): the other models with trout ATAC, trout SNP
       scores and whole-genome trout tracks are not planned; the report's "What it means" keeps them for later, with
       the trout SNP estimate G asked for, without trout gill (G, 2026-12-08: "gill for trout is bad and not
       useable, don't consider it"; job 1583370, after 1582809 had counted its peaks too and 1582807 failed on a
       column type): 3,069,009 of the trout release's 18,801,055 public SNPs lie in one of the six usable trout ATAC
       peak sets; 810-856 GPU-hours with all 14 models (5.6-5.9 days on six GPUs), 231-244 with each model on its own
       tissue's trout peaks. Trout gill ATAC is left out of every trout plan. The
       report also compares the transfer with published human-mouse transfer (G: "Discuss in the report how this
       compares with human to mouse transfer of training and prediction"; section "Compared with human-mouse
       transfer", numbers checked in the papers' full texts).
       **Predicted tracks on one region** (G: "Run the check for those 3 tissues, Liver, Brain and Gill, on trout. Do
       for one chromosome region. Run as well for the salmon orthologous region ... Make this a quick test"): fold 1's
       full Liver, Brain and Gill models over salmon chr9:65-75 Mb and its trout ortholog chr31:25-35 Mb
       (`crossspecies.track_*`; `25_crossspecies_tracks.sbatch`, job 1582666, 8 min on one GPU;
       `26_crossspecies_tracks_eval.sbatch`, job 1582667; again 1582700, 1582714), against the observed liver, brain
       and gill tracks. **Result (15:33):** at peaks the trout tracks match trout data as well as the salmon tracks
       match salmon data (r 0.589 against 0.639 liver, 0.553 against 0.547 brain); along the whole track they are
       flatter than real ATAC and weaker in trout (r 0.487 against 0.569, 0.491 against 0.655); tissue differences
       carry over (liver-only against brain-only places, AUROC 0.79 trout, 0.82 salmon). Gill, with no trout gill
       data, behaves like Liver on every indirect check; its tracks are low-contrast in both species because the
       salmon gill data are (16% of cut sites in peak bins, against 46% liver and 60% brain).
    3. **LD-expanded gill eQTL test** (Evaluation 5b; on hold since 2026-11-26, now lifted): the built blocks'
       60,119 SNPs scored with Gill and Liver (`10_predict.sbatch`, job 1582042, on a GPU after the timing array),
       then `06_eqtl_ld_test.sbatch` (job 1582043). Internal, like every Synchrosmolt result. **Done 12:37:** no
       gain; every block statistic at chance (Gill's block largest |logFC| AUC 0.504, 0.480-0.530), the fine-mapped
       SNP alone 0.524 as in the current test (`reports/step6_benchmark.md`).
  - **The last data for salmo-snp, then the reports** (G, 2026-12-08, after the pilot was not extended): "Tell me
    when the final data that salmo-snp is waiting on is ready, and we can push it to salmobase, and collect the rest
    of the results into reports just for the salmo-chrombpnet repo/project"; "Yes just the contribution-score tracks
    are left that could go into salmo-snp". So:
    - when all 14 tracks are merged and checked, tell G; with G's word each release gets `tracks/`
      (`07_release.sbatch`, the card, the salmobase READMEs), dry run first, then the upload and the HTTPS check.
      The packaging is ready (fe03356; tested on Gill, release job 1582853: only the card changed, plus `tracks/`;
      `reports/step14_tracks.md`, "To salmobase");
    - every other result stays in this repository, in its reports (figures included), not on salmobase.
      **Done 8 December, about 20:10:** `reports/results.md` sums up every step's results with figures
      (`reports/figures/`): fig1-fig4 from the benchmark tables by `scripts/results_figures.py`
      (`27_results_figures.sbatch`, job 1583382; the numbers they show in `<results>/report/figures.tsv`), and three of
      step 15's trout figures. It ends with an index of the step reports; the README links it. **Tracks done 11
      December:** on salmobase with their READMEs; `reports/results.md` section 7 and the compute table have their
      final numbers.
  - **Work paused (G, 2026-12-11: "This will be all the work for now"):** everything asked for is done and pushed.
    Open, each waiting for G:
    - stage 2 of the public SNPs (the other 7.7 million);
    - trout SNP scores with the salmon models;
    - benchmark items 8 and 9 (trout-trained against salmon-trained; a joint salmon and trout model);
    - the tracks at the benchmark SNPs ("On hold" above);
    - motif sites called from the tracks, as a BED track: the chunks' four-base scores it would need stay in
      `<scratch>/tracks/v1/` (93 GB; G, 2026-12-11: "Keep them for now").

    Not wanted unless G asks: the tracks in salmobase's trackhub (G, 2026-12-11: "Don't worry about the track hub
    unless I ask for it"). salmo-snp knows of the tracks and is preparing a build with them (G, 2026-12-11).
  - **gn-1 and gn-2 kept free (G, 2026-11-25 about 21:15: "Make room"), lifted 2026-11-26 04:10:** another user's
    job needed two whole GPU nodes (6 GPUs); our jobs' unlimited run times kept SLURM from planning a start for it.
    From 21:17 our queued GPU jobs excluded gn-1 and gn-2, and Brain fold 3 was requeued after 68 min (it now starts
    after Testis fold 4). The job started at 04:04 when Liver fold 4 ended, and failed after 2 min (its own error);
    no other job waited, so the exclusions were lifted. If a job like it waits again, the same steps apply.
  - Resume after a failure: `scripts/05_tasks.sh <wave> [models]` (lists only unfinished models), then
    `scripts/05_submit.sh`.
- **Variant tests (pilot, liver fold 4)**, `<results>/variant_tests/` and `<results>/allelic_imbalance/`:
  - Tools: variant-scorer at 0e1e341 (`<results>/tools/variant-scorer`; the image lacks pybedtools, so
    `scripts/pyshim` stands in: scoring never uses it); salmo-snp's public code at 58267fe (`<results>/tools/salmo-snp`)
    with snpscore in a Python 3.13 venv (`<results>/tools/snpscore-venv`), for its pool and benchmark matching.
  - caQTL: `scripts/04_vt_pool.sbatch` (salmo-snp's pool, 3,436,671 common public sites), `04_vt_sets.sbatch`
    (`caqtl_sets.py`: 291 liver caQTL leads + 2,910 matched controls; held out on fold 4's test chromosomes: 62 + 620;
    100,000 background sites), `04_vt_score.sbatch` (variant-scorer), `04_caqtl_test.sbatch` (`caqtl_test.py`).
  - Allelic imbalance: `scripts/ai_fish.sh` (fish = replicate), `04_ai_counts.sbatch` (per fish),
    `04_ai_mappability.sbatch` (in-silico check), `04_vt_score.sbatch`, `04_ai_test.sbatch` (`ai_test.py`).
  - **caQTL result (liver fold 4, 2026-11-24):**
    - ChromBPNet's effect scores are only modestly enriched among liver caQTL leads on all chromosomes: |logFC| top
      10% 1.46x (1.11-1.94), AUC 0.56. With the active-allele quantile: 2.25x, AUC 0.64.
    - salmo-snp's chromatin layer does better on the same SNPs: 4.0x.
    - Inside the model's peaks, |logFC| separates leads from controls (AUC 0.65, 0.56-0.74, 65 v 68), about as well
      as salmo-snp's motif-change rule.
    - Held out (62 leads) is too few to tell; retest with all five liver folds.
  - **Allelic-imbalance result (liver fold 4, 2026-11-24): a clear yes.**
    - 55,149 fish-sites tested; 2,949 significant, 542 of them held out.
    - On held-out chromosomes the predicted direction matches at 68.8% (64.8-72.6); for the largest quarter of
      |logFC|, 89.0%. Pearson r with the observed allele ratio: 0.40.
    - On the same sites it beats salmo-snp's motif rule, 82% against 68% (paired McNemar p = 0.007), and gives a
      direction where the rule gives none.
    - Files: `<results>/allelic_imbalance/Liver/ai_test_pilot_Liver_Immature_Female_fold_4.*`; report
      `reports/step4_variant_tests.md`.
  - **Scoring speed:** 13.7 ms per SNP on one RTX 8000 (4 CPUs, both strands), plus 0.3 h of peak predictions per
    model. Batch size does not change it (512, 2,048, 8,192: 13.5-13.7 ms; `scripts/04_vt_speed.sbatch`, job
    1540016). The GPU is compute-bound in FP32 (about 20 GFLOP per prediction). All 7.6 M public SNPs x 135 models
    is about 3,900 GPU-h; with the held-out fold only, about 815 GPU-h. Details and the other candidate sets:
    `reports/step4_variant_tests.md`.
  - **On CPU** (job 1541747, `scripts/04_vt_speed_cpu.sbatch`, AMD EPYC 9684X): 348, 237 and 179 ms per SNP on 4, 8
    and 16 cores (25, 17 and 13 times the GPU); the scores equal the GPU's. One SNP in all 27 conditions takes about
    6 s on 8 cores, and 1,000 SNPs about 1.8 h. For G's question on scoring users' own SNPs on demand.
  - **DeepFARM comparison (2026-11-24, `reports/step4_deepfarm.md`): ChromBPNet is clearly better on the allele.**
    - On chromosome 25, which both models held out, ChromBPNet predicts the more open allele at 79% of 56 significant
      fish-sites; DeepFARM is at chance (48%; only ChromBPNet right 19, only DeepFARM 2, McNemar p = 0.0002).
    - On fold 4's six chromosomes, where DeepFARM was trained: 69% against 61% (542 fish-sites, p = 0.008).
    - DeepFARM separates caQTL leads better (AUC 0.69 against 0.51 for |logFC|), but its predicted openness alone,
      with no allele, gives 0.66: region evidence, as in salmo-snp's chromatin layer.
    - The five-fold Liver_Mature_Female comparison was cancelled with the per-condition run (folds 0-2 were scored).
      It is redone with the tissue models in the benchmark (Evaluation, "Benchmark and QC plan", item 7).
- **Benchmark preparation started 2026-11-24 ~14:50** (G: "Decide the next steps and what can be run in parallel";
  `reports/step6_benchmark.md`). Running in parallel with the training:
  - allele counts and mapping checks in the 12 fish for Brain, Gonad, Muscle and Gill (Liver was done in step 4):
    counts arrays 1542815, 1542817, 1542819, 1542821, mapping checks 1542816, 1542818, 1542820, 1542822;
  - caQTL sets for Liver, Brain, Gonad and Muscle in `<results>/benchmark/caqtl/` (job 1542827): 291, 469, 208 and
    125 leads with 10 matched controls each, and the 100,000-SNP background;
  - the Synchrosmolt gill eQTL sets in `<results>/benchmark/eqtl_synchrosmolt/` (job 1542848);
  - Liver_Mature_Female fold 4 scores of the liver test SNPs, for the merged-against-per-condition check (job
    1542826, on a GPU that the waiting training array left free).
  - The training array 1542671 runs at Nice 1000, so the short benchmark GPU jobs go first.
  - All done by 15:35: allele sites kept Brain 52,476, Gonad 16,216, Muscle 7,769, Gill 1,513 (Liver 22,279); eQTL
    sets: 996 genes, 3,305 likely and 75,562 unlikely rows, 7,425 cis leads, 72,179 SNPs; Liver_Mature_Female fold 4
    scored. Then:
    - one benchmark list for all six BodyMap and gill models (`scripts/06_bench_lists.sh`: 241,881 SNPs in
      `<results>/benchmark/lists/`), so each tissue can also be tested with the other tissues' models;
    - DeepFARM scores it (job 1542971);
    - `scripts/06_bench_submit.sh 1542671` queued its scoring for every model and fold, each after its training task
      (jobs 1542973-1543002).
  - The merged models' training peaks: Liver 392,222, Brain 275,643, Muscle 624,196, Ovary 441,527, Testis 263,642,
    Gill 212,433. Muscle needs about 70 GB, so its training tasks were raised to 100 GB. Training is about 800
    GPU-hours, about 5-6 days at 6 GPUs (`reports/step5_tissue_models.md`).
- **Benchmark and release pipeline set up 2026-11-24 ~16:30** (G: "go ahead and write the benchmark tests";
  `reports/step6_benchmark.md`). Everything is queued behind each model's training, so models are tested and packaged
  one by one as they finish:
  - `scripts/06_bench_submit.sh 1543203 1542971` queued, per BodyMap and gill model, 10 scoring jobs (held-out
    benchmark SNPs; agreement SNPs by every fold), the tests (`06_bench_model.sbatch`), the cross-model tables
    (`06_bench_cross.sbatch`) and the release (`07_release.sbatch`); head kidney and DevMap get the release only. Job
    IDs: `<results>/benchmark/chain_jobs.tsv`. The agreement scoring now waits for list job 1543305 (1543203 failed:
    the image has no parquet reader, so the caQTL sets are now read from TSV copies).
  - Tested on the per-condition Liver_Mature_Female scores (results/Liver_Mature_Female_as_Liver): step 4's
    allelic-imbalance counts are reproduced exactly; direction agreement 66.9% over its four folds.
  - **Gill's tests (2026-11-25 03:45, `reports/step6_benchmark.md`):** too few significant allelic-imbalance sites
    to test direction (10 of 1,899 fish-sites; r 0.07 over all of them); Synchrosmolt eQTL likely against unlikely SNPs,
    |logFC| AUC 0.523, below the no-allele control (0.559) and DeepFARM (0.547-0.563), 0.641 in training peaks
    (DeepFARM 0.712; 48 genes); cis-lead direction at chance (49%); fold agreement r 0.674. No gill caQTL set.
  - **Gill's release (2026-11-25 04:26):** `<results>/release/v1/Gill/`, 497 MB. TF-MoDISco (fold 4): SP/KLF, CTCF,
    ETS, NFY, grainyhead and p53-family motifs; 3% of seqlets Tn5-like. Releases leave out the Synchrosmolt eQTL
    results (config.yaml `release.include_eqtl: false`, until the authors agree). The queued release jobs were
    resubmitted with the fixed script (1547182-1547194, `chain_jobs.tsv`).
  - **Gill on salmobase (2026-11-25 07:39, G's go-ahead):**
    <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Gill/>; the server's copy matches
    SHA256SUMS (`reports/step6_benchmark.md`).
  - **Scorer of your own SNPs (2026-11-25, `reports/step7_scorer.md`):** Gill's scorer files in
    `<results>/scorer/v1/Gill/` (job 1547329): ONNX equals Keras to 4e-6, and the scorer equals variant-scorer on
    200 test SNPs to 5e-6 (both backends; also in Python 3.13 without TensorFlow, job 1547332). Orion:
    `scripts/predict.sh <variants> <out dir>`; elsewhere `scripts/predict_download.sh` and the README. Scorer jobs
    queued for Liver, Brain, Testis, Ovary and Muscle (`chain_jobs.tsv`, column 5); the 13 release jobs were
    resubmitted with the new `07_release.sbatch` (1547334-1547350). Head kidney and DevMap have no benchmark scoring,
    so no scorer files yet. Gill's release with `scorer/` is on salmobase (2026-11-25 09:56, G's go-ahead); its
    download and self-test outside Orion pass (job 1547392). Since 10:17 (G's go-ahead) it also carries the scorer
    itself, `scorer/chrombpnet_predict.py`, under the models' licence.
- Next:
  1. each model's tests, scorer files and release as it finishes (Liver and Brain are training); the cross-model
     tables update after each;
  2. publishing: for each finished release, a dry run of `scripts/08_salmobase_sync.sh` (login node), then the upload
     to the salmobase server's datafiles after G's go-ahead (licence decided: PolyForm Noncommercial, as salmo-snp;
     the folder is `datasets/chrombpnet/AtlanticSalmon/`);
  3. stop before scoring the public SNPs: G adds to the SNP set first (question 4). After the scoring, the salmo-snp
     integration (Plan step 7; ask question 10 first).

## Conventions for ChromBPNet inputs (step 2, 2026-11-21)

Technical choices, not biology. Details in `reports/step2_inputs.md`.

- **Chromosome names:** `chr1` to `chr29` in every ChromBPNet input (`genome.prefix` in `config.yaml`): FASTA,
  `chrom.sizes`, blacklist, peaks, folds and background regions.
  - ChromBPNet reads BED and sizes files with pandas, which turns "1" into the integer 1. `prep splits` then fails,
    fold filtering matches nothing, and pyfaidx looks sequences up by record index (the wrong chromosome, silently).
  - The BAMs keep "1" to "29": bigwigs made from them must add the prefix.
  - Scores go back to salmo-snp as "1" to "29".
- **Genome for ChromBPNet:** `<results>/genome/Ssal_v3.1.chr1-29.fa`, chromosomes 1-29 only, uncompressed. The image
  has no Biopython, so its pyfaidx can't read bgzip.
- **Training peaks:** `<results>/peaks/<condition>.narrowPeak` (samples.tsv `peaks`).
  - Source: the nf-core MACS2 peaks called on exactly the chosen replicates. Gill_Immature_Female was re-called from
    R2 and R3 with nf-core's container and command (`scripts/02_call_peaks.sbatch`).
  - Filters: chromosomes 1-29, and no peak within 1,057 bp of the blacklist (ChromBPNet's preprocessing).
- **Folds:** `folds.tsv` and `<results>/folds/fold_<k>.json`.
  - Five test groups of near-equal length; each chromosome is tested in exactly one fold, so each variant is scored
    by the fold that holds it out.
  - Validation is about 10%, taken from the next group.
  - `<results>/folds/fold_<k>.test_classes.bed` labels the test sequence by Ss4R class, for the pilot.
- **Background regions:** `chrombpnet prep nonpeaks` with its defaults (2:1 in training, 1:1 in test, seed 1234), per
  condition and fold, in `<results>/nonpeaks/<condition>/`.
  - Merged models with a number in `models.tsv`'s `nonpeaks` column (Liver, Testis, Ovary 150,000; Muscle 60,000):
    matched to that many sampled training peaks, still avoiding every peak. Matching all of them ran out of closed
    sequence of their GC content (`reports/step5_tissue_models.md`). A new model gets a number when the default fails or
    leaves its GC difference well above the bias pool's (at most 0.006). Pick the largest sample that matches about as
    closely; the report shows how to predict it from one fold's candidates.
- **Cut-site bigwigs** (step 3): one per dataset, `<results>/bigwigs/<name>_unstranded.bw`, made once by
  `scripts/03_bigwig.sbatch` with ChromBPNet's own `reads_to_bigwig`.
  - The reads on chromosomes 1-29 are first written as a tagAlign with `chr` names on scratch: ChromBPNet drops reads
    whose chromosome is not in its FASTA, and the BAMs say "1".
  - The tool detects the reads' shift (+0/+0 for nf-core's BAMs, so unshifted) and moves the 5' ends by +4/−4.
  - ChromBPNet's pipelines would remake the bigwig in every job. Run them through
    `scripts/chrombpnet_with_bigwig.py`, which replaces that first step with a link to the finished bigwig.
- **Standard bias model** (step 3): everything is in `<results>/bias/standard/`:
  - `pool.tsv`: the pooled conditions and reads;
  - `macs2/` and `peaks.narrowPeak`: the pool's peaks;
  - `nonpeaks/fold_<k>_negatives.bed`: its background regions;
  - `fold_<k>/`: ChromBPNet's output, with `models/bias.h5` and `evaluation/overall_report.html`.

  The pooled reads themselves are on scratch and can be remade from the seed (`scripts/03_pool.sbatch`).
- **GPU or CPU:** `scripts/03_bias_train.sbatch` runs on a GPU (48 GB memory is enough; two fit per node), or on a
  CPU node with `--partition=orion --gres=none --cpus-per-task=64` (oneDNN on).
  - Measured: a training step takes 0.076 s on an RTX 8000 and 0.79 s on 64 CPUs. Contribution scores run at about
    860 sequences a minute on the GPU and 200 on CPU.
  - ChromBPNet's pipelines then run TF-MoDISco on one CPU core for hours while still holding the GPU.
- **Checking a bias model:** `in_image python scripts/bias_qc_table.py <run folders>` (metrics, TOMTOM matches) and
  `scripts/bias_motif_sequences.py` (each motif's consensus and composition). TOMTOM gives TF names to poly-A or
  G/C runs; read the sequence before calling a motif a TF.
- **ChromBPNet's quirks:**
  - It ignores the exit codes of its own bedtools calls, so check its outputs.
  - The image's pandas is 2.3.3, newer than ChromBPNet was written for.

## Links

- ChromBPNet: [repository](https://github.com/kundajelab/chrombpnet) (MIT),
  [wiki](https://github.com/kundajelab/chrombpnet/wiki) (preprocessing, training, output format, FAQ),
  [preprint](https://www.biorxiv.org/content/10.1101/2024.12.25.630221v1)
- variant-scorer: [repository](https://github.com/kundajelab/variant-scorer) (MIT)
- AQUA-FAANG on salmobase: [README](https://salmobase.org/datafiles/datasets/Aqua-Faang/README.html) and the
  [nf-core results](https://salmobase.org/datafiles/datasets/Aqua-Faang/nfcore/)
- DeepFARM: [preprint](https://www.biorxiv.org/content/10.1101/2025.02.21.639224) (a possible baseline)
- salmo-snp: `snpdata/README.md` ("Release format", "A per-variant score"), `docs/ROADMAP.md` (I15, I16) and
  `docs/DECISIONS.md` (#33)

"""The ENA accessions of every ATAC-seq library the models were trained on (G, 2026-12-01: "add also to the model card the
ena accession numbers to samples for traceability"). Writes cards/ena_libraries.tsv, which scripts/release_card.py turns
into each card's library table.

How each library (condition, replicate in samples.tsv) is matched: its BAM's nf-core run folder has the design file the
run used (design.csv for results/, design_salmobase.csv for results_salmobase/); the design row of the condition's group
and replicate gives the FASTQ names, and those name the ENA record:
  - BodyMap (PRJEB47408): the NMBU library code (C1110201_1.fq.gz), ENA's library_name;
  - DevMap (PRJEB51854) and ImmunoMap (PRJEB50077): the run accession in the FASTQ name (fetched from ENA);
  - BodyMap's 2026 gill libraries (Gill model) are not in ENA: the FASTQ name gives the fish (ATAC_J9_...), and the row
    gets that fish's BodyMap gill BioSample (sample alias SSA_NMBU_<fish>_Gi), with no run.
Checks: every library matched once; for BodyMap, ENA's fish and tissue equal conditions.tsv's fish (in replicate order)
and the condition's tissue; for ImmunoMap, ENA's fish number equals the replicate (conditions.tsv: replicate = fish).

Usage (a login node; it reads ENA's portal API): python3 scripts/ena_libraries.py [<folder with <project>.tsv files>]
"""
import csv
import os
import re
import sys
import urllib.request

repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROJECTS = {"BodyMap": "PRJEB47408", "BodyMap_gill_2026": "PRJEB47408", "DevMap": "PRJEB51854", "ImmunoMap": "PRJEB50077"}
FIELDS = "run_accession,experiment_accession,sample_accession,library_name,sample_alias,sample_title"
TISSUE = {"Brain": "Br", "Gill": "Gi", "Liver": "Li", "Muscle": "Mu", "Gonad": "Go"}
cache = sys.argv[1] if len(sys.argv) > 1 else None


def ena(project):
    if cache and os.path.isfile(os.path.join(cache, f"{project}.tsv")):
        text = open(os.path.join(cache, f"{project}.tsv")).read()
    else:
        url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={project}&result=read_run&fields={FIELDS}"
               "&format=tsv")
        text = urllib.request.urlopen(url, timeout=120).read().decode()
    return list(csv.DictReader(text.splitlines(), delimiter="\t"))


def read_tsv(name):
    return list(csv.DictReader(open(os.path.join(repo, name)), delimiter="\t"))


records = {p: ena(p) for p in sorted(set(PROJECTS.values()))}
by_run = {r["run_accession"]: (p, r) for p, rs in records.items() for r in rs}
by_lib = {r["library_name"]: (p, r) for p, rs in records.items() for r in rs}
by_alias = {r["sample_alias"]: (p, r) for p, rs in records.items() for r in rs}
conds = {r["condition"]: r for r in read_tsv("conditions.tsv")}
models = read_tsv("models.tsv")
used = {c for m in models for c in m["members"].split(",")}

out, problems = [], []
for s in read_tsv("samples.tsv"):
    cond = s["condition"]
    if cond not in used:
        continue
    dataset, reps, bams = s["dataset"], s["replicates"].split(","), s["bams"].split(",")
    fish_note = re.search(r"fish ([A-Z]\d+(?:,[A-Z]\d+)*)", conds[cond]["note"])
    fish_list = fish_note.group(1).split(",") if fish_note else None
    for i, (rep, bam) in enumerate(zip(reps, bams)):
        k = rep[1:]
        run_dir, results = re.match(r"(.*)/(results[^/]*)/bwa/", bam).groups()
        design = os.path.join(run_dir, "design.csv" if results == "results" else f"design_{results.split('_', 1)[1]}.csv")
        rows = [r for r in csv.DictReader(open(design)) if r["group"] == f"AtlanticSalmon_ATAC_{cond}" and r["replicate"] == k]
        if not rows:
            problems.append(f"{cond} {rep}: no row in {design}"); continue
        names = [os.path.basename(r["fastq_1"]) for r in rows]
        hits = []
        for n in names:
            if dataset == "BodyMap_gill_2026":
                fish = re.match(r"ATAC_([A-Z]\d+)_", n).group(1)
                p, r = by_alias[f"SSA_NMBU_{fish}_Gi"]
                hits.append((p, {"run_accession": "", "experiment_accession": "", "sample_accession": r["sample_accession"],
                                 "library_name": "", "sample_alias": r["sample_alias"], "sample_title": r["sample_title"]}))
            elif dataset == "BodyMap":
                hits.append(by_lib[n.split("_")[0]])
            else:
                hits.append(by_run[re.search(r"(ERR\d+)", n).group(1)])
        hits = list({h[1]["run_accession"] or h[1]["sample_accession"]: h for h in hits}.values())  # lanes of one library
        for p, r in hits:
            if p != PROJECTS[dataset]:
                problems.append(f"{cond} {rep}: {r['run_accession']} is in {p}, not {PROJECTS[dataset]}")
            alias = r["sample_alias"]
            if dataset.startswith("BodyMap"):
                fish, tissue = re.match(r"SSA_NMBU_([A-Z]\d+)_(\w+)$", alias).groups()
                if fish_list and fish_list[i] != fish:
                    problems.append(f"{cond} {rep}: ENA fish {fish}, conditions.tsv {fish_list[i]}")
                if TISSUE[cond.split("_")[0]] != tissue:
                    problems.append(f"{cond} {rep}: ENA tissue {tissue}")
                label = f"fish {fish}"
            elif dataset == "ImmunoMap":
                f = re.search(r"_f(\d+)$", alias).group(1)
                if f != k:
                    problems.append(f"{cond} {rep}: ENA fish {f}")
                label = f"fish {f}"
            else:
                n = re.search(r"pool of embryos \((\d+)\)", r["sample_title"])
                label = f"pool of {n.group(1)} embryos" if n else r["sample_title"]
            out.append({"condition": cond, "replicate": rep, "sample": label, "ena_project": p,
                        "run": r["run_accession"], "experiment": r["experiment_accession"],
                        "biosample": r["sample_accession"], "library_name": r["library_name"],
                        "sample_alias": alias,
                        "note": "" if r["run_accession"] else "2026 library, not in ENA yet; the fish's BodyMap gill BioSample"})

runs = [o["run"] for o in out if o["run"]]
if len(runs) != len(set(runs)):
    problems.append("a run is matched twice")
if problems:
    sys.exit("\n".join(problems))
path = os.path.join(repo, "cards", "ena_libraries.tsv")
with open(path, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(out)
print(f"{path}: {len(out)} libraries ({len(runs)} with an ENA run) of {len(used)} conditions; all checks passed")

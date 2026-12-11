#!/usr/bin/env python3
"""Per-genome RNA-seq support table for BFD predictions (read-only).

Reads genome_annotation/<out>/logfiles/{funannotate-predict.log, funannotate-train.log,
train_rnaseq_gate.tsv, predict_training_gate.tsv, training_decisions.tsv} and joins the
ANI/representative table. Writes one row per genome folder that has a predict log.
"""
import csv, os, re, sys
from multiprocessing import Pool

R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs"
GA = f"{R}/genome_annotation"
num = lambda s: int(s.replace(",", ""))

samples = {}
with open(f"{R}/samples.csv") as f:
    for row in csv.DictReader(f):
        samples[row["LOCUSTAG"]] = row
repr_ = {}
with open(f"{GA}/_reuse_assignments/repr_assignments.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        repr_[row["out"]] = row
override = {}
with open(f"{R}/rnaseq_representative_override.csv") as f:
    for row in csv.DictReader(f):
        override[row["species_tag"]] = row["out"]
skip = {}
with open(f"{R}/rnaseq_skip.csv") as f:
    for row in csv.DictReader(f):
        skip[row["out"]] = "rnaseq_skip.csv"

def first(rx, txt, conv=num):
    m = re.search(rx, txt)
    return conv(m.group(1)) if m else ""

def one(out):
    lg = f"{GA}/{out}/logfiles"
    try:
        p = open(f"{lg}/funannotate-predict.log", errors="replace").read()
    except OSError:
        return None
    try:
        t = open(f"{lg}/funannotate-train.log", errors="replace").read()
    except OSError:
        t = ""
    tag = first(r"--name (\S+)", p, str)
    s = samples.get(tag, {})
    species = s.get("SPECIES", "")
    r = repr_.get(out, {})
    sp_tag = species.replace(" ", "_")
    rec = dict(out=out, asmid=s.get("ASMID", ""), species=species,
               predict_date=p[1:9],
               rnaseq_in_predict="yes" if "--pasa_gff" in p else "no")
    # RNA-seq anchor
    rep_out = r.get("representative_out", "")
    rec["ani_representative"] = rep_out
    rec["is_ani_representative"] = r.get("is_representative", "")
    rec["ani_to_representative"] = r.get("ani_to_representative", "")
    rec["abinitio_reuse_eligible"] = r.get("reuse_eligible", "")
    anchor = override.get(sp_tag, rep_out)
    rec["rnaseq_anchor"] = anchor
    rec["anchor_source"] = "override" if sp_tag in override else ("ani_representative" if rep_out else "")
    rec["trinity_file"] = first(r"--trinity (\S+)", t, str)
    rec["in_rnaseq_skip_csv"] = "yes" if out in skip else ""
    # RNA-seq gate
    try:
        g = list(csv.DictReader(open(f"{lg}/train_rnaseq_gate.tsv"), delimiter="\t"))[0]
        rec["reads_map_pct"] = g["map_rate_pct"]
    except Exception:
        rec["reads_map_pct"] = first(r"RNA-seq reads mapping to the genome \(%\) = ([\d.]+)", t, str)
    # transcripts
    rec["trinity_transcripts_in_pasa"] = first(r"Running PASA alignment step using ([\d,]+) transcripts", t)
    rec["transcripts_assigned_to_loci"] = first(r"PASA assigned ([\d,]+) transcripts to", t)
    rec["pasa_loci"] = first(r"PASA assigned [\d,]+ transcripts to ([\d,]+) loci", t)
    rec["pasa_models_written"] = first(r"Wrote ([\d,]+) PASA gene models", t)
    rec["transcript_alignments_in_evm"] = first(r"Parsed ([\d,]+) transcript alignments", p)
    # predict-side training
    m = re.search(r"complete-ORF models in the PASA GFF3 = (\d+).*?\n", p)
    rec["pasa_complete_orf"] = int(m.group(1)) if m else ""
    m = re.search(r"([\d,]+) of ([\d,]+) PASA training models are complete ORFs", p)
    rec["pasa_total_models"] = num(m.group(2)) if m else ""
    rec["final_training_models"] = first(r"final_training_source.*?augustus trains from.*?([\d,]+) models in", p) or \
        first(r"PASA training models\s+([\d,]+)\s", p)
    m = re.search(r"Training Augustus using (\w+) gene models", p)
    rec["augustus_trained_on"] = m.group(1) if m else ""
    m = re.search(r"Summary of gene models: (\{.*\})", p)
    pasa_evm = ""
    if m:
        mm = re.search(r"'pasa': (\d+)", m.group(1))
        pasa_evm = int(mm.group(1)) if mm else ""
    rec["evm_pasa_models"] = pasa_evm
    rec["final_genes"] = first(r"Collecting final annotation files for ([\d,]+)", p)
    return rec

COLS = ["out", "asmid", "species", "predict_date", "rnaseq_in_predict", "augustus_trained_on",
        "ani_representative", "is_ani_representative", "ani_to_representative", "abinitio_reuse_eligible",
        "rnaseq_anchor", "anchor_source", "trinity_file", "in_rnaseq_skip_csv", "reads_map_pct",
        "trinity_transcripts_in_pasa", "transcripts_assigned_to_loci", "pasa_loci", "pasa_models_written",
        "transcript_alignments_in_evm", "pasa_total_models", "pasa_complete_orf", "final_training_models",
        "evm_pasa_models", "final_genes"]

if __name__ == "__main__":
    outs = sorted(x for x in os.listdir(GA) if not x.startswith("_") and ".pre_rc6" not in x)
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 4))) as pool, open(sys.argv[1], "w") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t"); w.writeheader()
        for n, r in enumerate(pool.imap_unordered(one, outs, chunksize=20), 1):
            if r: w.writerow(r)
            if n % 2000 == 0: print(f"{n}/{len(outs)}", flush=True)

#!/usr/bin/env python3
"""Add derived columns and build the species table from genome_rnaseq_support.tsv."""
import os, re, pandas as pd
R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs"
d = pd.read_csv("genome_rnaseq_support.tsv", sep="\t", low_memory=False)
d["species_tag"] = d.species.str.replace(r"\s+", "_", regex=True)
size = {t: (os.path.getsize(f"{R}/rnaseq_data/{t}.trinity-GG.fasta")
            if os.path.exists(f"{R}/rnaseq_data/{t}.trinity-GG.fasta") else -1) for t in d.species_tag.unique()}
d["shared_trinity_file"] = d.species_tag.map(lambda t: "missing" if size[t] < 0 else ("empty" if size[t] == 0 else "nonempty"))

def tier(r):  # derived from the pasaTierFor() rule; not read from a log
    if r.rnaseq_in_predict != "yes": return ""
    a = r.ani_to_representative
    if pd.isna(a): return "unknown"
    return "stringent" if a >= 97 else ("relaxed" if a >= 90 else "unknown")
d["pasa_tier_derived"] = d.apply(tier, axis=1)

def why(r):
    if r.rnaseq_in_predict == "yes": return ""
    if r.in_rnaseq_skip_csv == "yes": return "rnaseq_skip.csv"
    if r.shared_trinity_file != "nonempty": return "no usable species RNA-seq (Trinity file empty/missing)"
    if pd.isna(r.is_ani_representative): return "singleton species; Trinity exists but predict ran without PASA"
    if r.is_ani_representative is False or str(r.is_ani_representative) == "False":
        a = r.ani_to_representative
        if pd.isna(a): return "no ANI to representative (skip tier)"
        if a < 90: return "ANI to representative < 90 (skip tier)"
    p = f"{R}/genome_annotation/{r.out}/logfiles/funannotate-train.log"
    if os.path.exists(p):
        t = open(p, errors="replace").read()
        if re.search(r"rnaseq_gate:.*-> FAIL", t): return "train RNA-seq read-concordance gate failed (<10% reads map)"
        return "train log exists, gate passed, but predict ran without PASA (unexplained)"
    return "Trinity exists; no train log; predict ran without PASA (unexplained)"
d["no_rnaseq_reason"] = d.apply(why, axis=1)
d.to_csv("genome_rnaseq_support.tsv", sep="\t", index=False)

y = d[d.rnaseq_in_predict == "yes"]
rows = []
for sp, g in d.groupby("species"):
    gy = g[g.rnaseq_in_predict == "yes"]
    if gy.empty: continue
    anc = gy.rnaseq_anchor.dropna().mode()
    a = gy[gy.out == (anc.iloc[0] if len(anc) else "")]
    rows.append(dict(species=sp, genomes_total=len(g), genomes_with_rnaseq=len(gy),
        rnaseq_anchor=anc.iloc[0] if len(anc) else "", anchor_source=gy.anchor_source.mode().iloc[0] if gy.anchor_source.notna().any() else "",
        shared_trinity_transcripts=int(gy.trinity_transcripts_in_pasa.max()) if gy.trinity_transcripts_in_pasa.notna().any() else "",
        anchor_reads_map_pct=a.reads_map_pct.iloc[0] if len(a) else "",
        median_reads_map_pct=gy.reads_map_pct.median(),
        median_pasa_models=gy.pasa_models_written.median(),
        median_transcript_alignments_in_evm=gy.transcript_alignments_in_evm.median(),
        median_ani_to_rep=gy.ani_to_representative.median(),
        n_stringent=(gy.pasa_tier_derived == "stringent").sum(), n_relaxed=(gy.pasa_tier_derived == "relaxed").sum()))
pd.DataFrame(rows).sort_values("species").to_csv("species_rnaseq_support.tsv", sep="\t", index=False)
print(len(rows), "species rows")
print(d.no_rnaseq_reason.value_counts())
print(y.pasa_tier_derived.value_counts())

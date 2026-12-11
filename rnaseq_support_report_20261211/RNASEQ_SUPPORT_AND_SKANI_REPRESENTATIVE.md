# RNA-seq support and shared-parameter gene calling in BFD predictions

Date of data: 2026-12-11. Source: `genome_annotation/<out>/logfiles/` and `_reuse_assignments/`.
Code: `Fungi_BFD/nextflow` (`FUNANNOTATE_RNASEQ.nf`, `pick_representative_strain.py`).
Design reference: `Fungi_BFD/nextflow/docs/DATA_FLOW_ANI_REPRESENTATIVE_RNASEQ_TRAINING.md` (written 2026-08-28).

## Files

| File | Rows | Content |
|---|---|---|
| `genome_rnaseq_support.tsv` | 24,375 | One row per genome folder with a predict log. All genomes, with and without RNA-seq. |
| `species_rnaseq_support.tsv` | 777 | One row per species that has at least one genome predicted with RNA-seq. |
| `extract_rnaseq_support.py`, `summarize.py` | | Scripts that made the tables. Read-only on the run data. Run `run.sh` (SLURM), then `summarize.py`. |

## Summary numbers

| Item | Count |
|---|---|
| Genome folders with a predict log | 24,375 |
| Species | 7,549 |
| Genomes predicted with RNA-seq (PASA GFF3 given to `funannotate predict`) | 11,893 |
| Species with at least one RNA-seq genome | 777 |
| Genomes predicted without RNA-seq | 12,482 |
| Species with 2 or more genomes (have an ANI representative) | 1,864 |

Median values for the 11,893 RNA-seq genomes (5th to 95th percentile in brackets):

| Measure | Median (5th–95th) |
|---|---|
| Sampled reads that map to the genome (%) | 96.6 (10.3–99.4) |
| Transcripts in the shared Trinity assembly given to PASA | 20,568 (4,753–39,781) |
| PASA gene models written | 6,950 (2,822–10,953) |
| Transcript alignments given to EVM | 18,316 (4,376–33,486) |

## How the process works

### 1. SKANI and the representative strain

1. ANI is computed with skani, one group per species. The method is `ani_method = 'skani'` with `skani_min_af = 15`. The module runs `skani sketch` then `skani triangle -E` (`SKANI_COMPARE/main.nf`).
2. Results are merged into `results/ANI/skani/SPECIES/all_pairs_merged.tsv`.
3. `pick_representative_strain.py` chooses one representative for each species with 2 or more genomes. It uses these steps:
   1. Keep only genomes that have at least one ANI pair.
   2. Prefer genomes that pass the predict pre-flight check (not too small, not too fragmented). This step was committed on 2026-10-30. The assignment table in use is older (2026-10-07), so it was probably built without this step.
   3. Rank by BUSCO complete % (high first). Break ties by N50 (high first). Break remaining ties by name.
4. For every other genome, the table records `ani_to_representative`. The representative has 100.0.
5. `reuse_eligible` is true when ANI to the representative is at least `ani_reuse_threshold = 99.0`. These genomes can reuse the representative's AUGUSTUS, SNAP and GeneMark parameters. This switch is `share_abinitio_params = true`.
6. The assignment table in use is `genome_annotation/_reuse_assignments/repr_assignments.tsv`. Its date is 2026-10-07. It has 18,012 rows. Species with one genome are not in it.

### 2. How RNA-seq is shared inside a species

1. One RNA-seq set is chosen per species. It is the "anchor". The anchor is the ANI representative, unless `rnaseq_representative_override.csv` names a different strain. In the 777 species with RNA-seq, 72 anchors come from the override file.
2. Genome-guided Trinity runs once, on the anchor genome and reads. The result is `rnaseq_data/<species>.trinity-GG.fasta`.
3. If the assembly has fewer than 2,000 transcripts (`train_min_trinity_transcripts`), a standalone Trinity step is used instead.
4. Every genome of the species runs `funannotate train` with that shared Trinity file. PASA aligns the shared transcripts to that genome.
5. Before PASA, `funannotate train` maps 200,000 sampled reads to the genome. It stops the genome if fewer than 10% map (the read-concordance gate).
6. The PASA tier depends on ANI to the representative (`pasaTierFor`):

   | ANI to representative | Tier | Result |
   |---|---|---|
   | 97 or higher | stringent | PASA default thresholds |
   | 90 to below 97 | relaxed | `pasa_shared_min_avg_per_id=85`, `min_pct_aligned=70` |
   | Below 90, or no ANI value | skip | No PASA. Prediction is ab initio only. |

   A genome listed in `rnaseq_skip.csv` is always skip.
7. `funannotate predict` receives `--pasa_gff` and `--transcript_alignments`. PASA models go into EVM with weight 4. The PASA gate needs at least 1,000 complete-ORF models (`min_pasa_complete_models`) before Augustus trains on PASA models. If the gate fails, Augustus trains on BUSCO models.

The tier column in the TSV (`pasa_tier_derived`) is computed from this rule and the ANI value. It is not read from a log.

## What the columns mean

"Gene models in training" and "transcripts that support it" have several possible measures. All are in the TSV.

| Column | Meaning |
|---|---|
| `rnaseq_in_predict` | `yes` if `--pasa_gff` is in the predict command. |
| `reads_map_pct` | Percent of 200,000 sampled reads that map (train gate). |
| `trinity_transcripts_in_pasa` | Transcripts in the shared Trinity assembly given to PASA ("Running PASA alignment step using N transcripts"). |
| `transcripts_assigned_to_loci` | Transcripts that PASA assigned to loci. |
| `pasa_loci` | Loci that PASA formed. |
| `pasa_models_written` | PASA gene models written by `funannotate train`. |
| `transcript_alignments_in_evm` | Transcript alignments parsed by predict and given to EVM. |
| `pasa_total_models`, `pasa_complete_orf` | PASA models checked by the predict gate, and how many are complete ORFs. Blank when predict did not run the gate (see caveats). |
| `final_training_models` | Models in the final training set for Augustus and SNAP. Blank when no training ran. |
| `evm_pasa_models` | PASA models entering EVM. |
| `augustus_trained_on` | `PASA` or `BUSCO`. Blank when the genome reused shared parameters and did not train. |
| `final_genes` | Final gene count. |
| `ani_representative`, `is_ani_representative`, `ani_to_representative`, `abinitio_reuse_eligible` | From `repr_assignments.tsv`. |
| `rnaseq_anchor`, `anchor_source` | Strain whose reads built the Trinity assembly, and how it was chosen (`ani_representative` or `override`). |
| `no_rnaseq_reason` | For genomes without RNA-seq. Derived by `summarize.py`. |

## Why 12,482 genomes have no RNA-seq

| Reason | Genomes |
|---|---|
| No usable species RNA-seq (Trinity file empty or missing) | 9,647 |
| Singleton species. A non-empty Trinity file exists, but predict ran without PASA. | 1,622 |
| Read-concordance gate failed (fewer than 10% of reads map) | 657 |
| ANI to representative below 90 (skip tier) | 326 |
| No ANI value to the representative (skip tier) | 204 |
| Gate passed, but predict ran without PASA (not explained) | 15 |
| No train log, Trinity exists, predict ran without PASA (not explained) | 4 |
| Listed in `rnaseq_skip.csv` | 7 |

## Open points and caveats

1. **Singleton species lose their RNA-seq (needs your decision).** 1,622 genomes are the only genome of their species. Each has a non-empty shared Trinity file. None was predicted with PASA. Example: `Aaosphaeria_arxii_CBS_175.79` has 29,102 Trinity transcripts. Its predict log (2026-10-08) shows "no transcript-derived models: train from BUSCO gene models".
   - The code is consistent with a cause. `pasaTierFor` returns `skip` when there is no ANI value (`FUNANNOTATE_RNASEQ.nf:387`). Singletons are not in the assignment table, so they have no ANI value.
   - I did not confirm this as the cause. I did not run the pipeline. I also did not check that these Trinity assemblies would pass the read-concordance gate.
2. **657 genomes in 54 species failed the read-concordance gate.** This list is a candidate list for checking RNA-seq and genome match. I did not review individual cases.
3. **ANI and representative columns are dated 2026-10-07.** Predictions made after that date may use a newer assignment. The picker code changed after the table was written (pre-flight preference, 2026-10-30).
4. **skani preset.** `profile_funannotate.config` sets `skani_preset = 'medium'`. `nextflow.config` and `profile_ANI.config` set `'fast'` (unified 2026-10-27). I did not find which preset made the ANI results in use.
5. **Blank `pasa_complete_orf` and `final_training_models` (about 5,500 RNA-seq genomes).** Those genomes reused shared ab initio parameters. Predict did not run the PASA training gate for them. Their PASA models still entered EVM (`evm_pasa_models`).
6. **Counts are from logs.** The 24,375 rows come from the predict log in each folder, with `*.pre_rc6` folders excluded. Final gene counts per genome were not re-checked against the GFF3 files. Per-gene transcript support in the final GFF3 was not measured.
7. The `anchor_source` column is blank for 1 RNA-seq genome that has no assignment row.

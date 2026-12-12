# BFD annotation runs: data layout (for agents)

Last verified: 2026-10-21. Paths below were checked with `ls` on that date. Items marked UNVERIFIED were not opened.

Root: `/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs` (this folder, a git repo).
Code: `/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD` (Nextflow pipeline, Mycelium repo). Here `nextflow -> ../Fungi_BFD/nextflow` is a symlink. Every `do_annotation_*/nextflow` symlink points to that same code.

## 1. Rules for reading this tree

- `genome_annotation/` holds about 23,600 folders. `ls` and Python `os.listdir` on it take over one minute. Run scans in the background (`nohup`, or `run_in_background`). Never run `ls genome_annotation/*`.
- Do not delete files, swap `.sif` images, or remove bind-mount sources while a Nextflow run is live. See memory note `nextflow_live_session_frozen_script`.
- Wave folders share one output tree. `do_annotation_wave1/genome_annotation` and `do_annotation_wave2/genome_annotation` are both symlinks to `../genome_annotation`.

## 2. The genome key: `out`

Every per-genome folder is named `out`. The pipeline builds it from `samples.csv` as `makeSampleTag(SPECIES, STRAIN)` in `Fungi_BFD/nextflow/modules/common/utils.nf`:

- Use the `SPECIES` column. Do NOT use `SPECIES_IN`; it gives a different name.
- Strain cleaning: use the first `;` token, replace `:` with a space, drop `*` at either end, and replace an inner `*` with `-`.
- Remove quote characters. Collapse runs of whitespace, `/`, `#`, `[`, `]`, `?`, `{`, `}` into one `_`.
- Example: `Abortiporus biennis` + `LGAM 436` gives `Abortiporus_biennis_LGAM_436`.
- `ASMID` (for example `GCA_022606235.1_Abobie1`) is the assembly key. Suppress lists use `ASMID`.

## 3. Where finished results are

### Final per-genome predictions: `genome_annotation/<out>/`

| Path | Content |
|---|---|
| `predict_results/<out>.gff3.gz` | Gene models. A `.gff3(.gz)` file means predict finished. It does not prove the models are good. |
| `predict_results/<out>.proteins.fa.gz`, `.cds-transcripts.fa.gz`, `.mrna-transcripts.fa.gz`, `.gbk.gz`, `.tbl.gz` | Sequences and GenBank/NCBI tables |
| `predict_results/<out>.stats.json`, `*.parameters.json` | Counts and parameters used |
| `predict_results/<out>.validation.txt.gz`, `.error.summary.txt.gz`, `.discrepency.report.txt.gz`, `.models-need-fixing.txt.gz` | QC reports |
| `predict_results/<out>.scaffolds.fa` | Masked scaffolds used for predict |
| `training/` | PASA and Trinity outputs (`funannotate_train.pasa.gff3`, `trinity.fasta`, BAM files, `kallisto.tsv`) |
| `predict_misc/`, `logfiles/` | Intermediate files and funannotate logs. Look here first when predict fails. |

A genome with no `predict_results/` may be a deliberate skip, not a failure. Predict writes an empty marker `<out>/<out>.predict.skipped_too_small` and one row in `genome_annotation/predict_skipped_too_small.tsv` (columns `out`, `asmid`, `locustag`, `reason`, `total_bp`, `contigs`, `N50`). Reasons seen on 2026-10-21: `preflight_small_fragmented`, `preflight_too_small`, `preflight_no_training_contigs`, `funannotate_too_few_models`. Other tables there: `genemark_skipped_too_small.tsv`, `predict_blocked_awaiting_representative.tsv`, `genemark_reuse_decisions.tsv`, `genemark_chunked.tsv`.

Older files may be uncompressed. Test for both `.gff3` and `.gff3.gz`.

Loose files in `genome_annotation/`: `abinitio_own_reuse.tsv` (columns `out`, `parameters_json`) and `_reuse_assignments/` (ab initio reuse tables).

### Other shared stores (all at the root)

| Folder | Key | Content |
|---|---|---|
| `genemark_store/` | `<out>/` | GeneMark pre-run: `<out>.genemark.gtf`, `.genemark.mod`, `.other.gff3`. Predict reuses these so it does not train GeneMark again. |
| `genemark_store_staging/`, `genemark_store_quarantine_20261003/` | | Staging and quarantined models. Do not use as inputs. |
| `gene_prediction_shared_abinitio/` | `<Species>/` (no strain) | Species-level ab initio models: `<Species>.genemark.mod`, `.snap.hmm`, `glimmerhmm_stub/`, `parameters.json`, `provenance.json`, and a lowercase Augustus folder (UNVERIFIED contents). Strains of one species can share these. |
| `genome_annotation_training/` | `<out>/training/` | Training copies kept apart from `genome_annotation/`. |
| `input_clean_genomes/` | | Cleaned input FASTA files (UNVERIFIED layout). |
| `rnaseq_reads/`, `rnaseq_data/` | | RNA-seq inputs and derived data. |
| `rnaseq_blacklist.csv`, `rnaseq_skip.csv`, `rnaseq_force_no_rnaseq.csv`, `rnaseq_representative_override.csv` | | RNA-seq selection controls, repeated in each wave folder. Check which copy the run's `params_*.yaml` points to. |

### Old snapshots (before the rc.6 release)

`genome_annotation.pre_rc6/`, `genome_annotation_training.pre_rc6/`, `gene_prediction_shared_abinitio.pre_rc6/` hold earlier predictions. Decision of 2026-10-05: re-predict every `pre_rc6` genome with rc.6, then compare to the old set. See `docs/FINAL_COMPOSITE_RERUN_PLAN.md`. Do not treat `pre_rc6` as current.

## 4. Run folders

| Folder | Purpose |
|---|---|
| `do_annotation_wave1/` | Wave 1 (`samples_wave1.csv`, about 12,900 genomes) |
| `do_annotation_wave2/` | Wave 2 (`samples_wave2.csv`, about 10,700 genomes). Wave 1 and wave 2 do not overlap. |
| `do_annotation_nrp_wave_01/` | GeneMark-only wave for NRP genomes (see memory note `nrp_genemark_only_wave`) |
| `do_annotation_wave0/`, `do_annotation_neurospora/`, `do_annotation_triagePASArerun/`, `do_annotation/`, `do_annotation_asco/` | Earlier or special runs. Purpose UNVERIFIED. |
| `BFD_function/` | **BFD protein/function analyses are launched here** (`run_BFD.sh`, `--pipeline BFD`). `genome_annotation`, `input`, `results`, `tables` are symlinks to the root folders of the same names, so results go to `Fungi_BFD_runs/results/` and `tables/`. Its `samples.csv` has 23,682 rows. Last launch seen: 2026-09-15 (`logs/bfd_launch.28424802.log`). |
| `do_ANI/`, `do_earlgrey/`, `do_telomeres/`, `BFD_Comparative/` | Downstream analyses (UNVERIFIED) |

Inside a wave folder:

| Item | Meaning |
|---|---|
| `run_waveN.sh` | The launch script. Submit with `sbatch` from inside the wave folder. It runs `nextflow run nextflow/main.nf -profile funannotate -params-file params_waveN.yaml -resume`. |
| `params_waveN.yaml` (+ `.bak_<date>`) | Run parameters. The `.bak_*` files are earlier versions. |
| `samples_waveN.csv` | The genomes in that wave. `samples.csv` is the full list (23,682 rows). |
| `suppress.txt`, `suppress_waveN.txt` | `ASMID` values that the run skips |
| `logs/waveN_launch.<jobid>.log` | Nextflow stdout. The last lines hold `[FAILED] completed=N failed=N` and the failed task with its `workdir`. |
| `.nextflow.log` (+ numbered older copies) | Detailed Nextflow log. The newest has no number. |
| `work/` | Task work dirs. The `workdir:` path in a failure message points here. Read `.command.err` and `.command.log` there. |
| `results/`, `tables/` | Downstream outputs (ANI, function, genome stats, parquet tables). Wave 2 only; wave 1 `results/` is empty. |
| `failed_genomes_*.tsv`, `*_missing_predict_results.txt`, `*_incomplete_predict_results.txt` | Hand-made failure lists. Check the file date. |

## 5. How to check what is done

1. Build `out` for each row of `samples_waveN.csv` (section 2). Drop rows whose `ASMID` is in the suppress files.
2. Check `genome_annotation/<out>/predict_results/*.gff3(.gz)`. Run this in the background (section 1).
3. For a genome with a folder but no `.gff3`, find the failed task in `logs/waveN_launch.*.log` or `.nextflow.log`. Open its `workdir`.
4. Check `squeue -u $USER` first. A running job can still add results.

Other docs: `docs/` (plans and reports; `COMPLETION_REPORT.txt` and `FAILED_GENOMES.txt` are from August and are stale), `Fungi_BFD/README_BFD.md` (downstream BFD pipeline), `Fungi_BFD/README_funannotate.md`.

## 6. Hand edits to input genomes

Rule: never edit an input file in place without a backup and a log row.

- Put the original in `input_clean_genomes_edits/originals/<file>.orig` with an `.md5`.
- Add one row to `input_clean_genomes_edits/EDIT_LOG.tsv` (asmid, file, contig, action, reason, date, backup path).
- Edit only the file the failing step reads. For predict this is `input_clean_genomes/<ASMID>.masked.fasta.gz`. The `.fa.gz` and `clean/*.purge.fasta.gz` copies were NOT changed.
- Rerun only the affected genome with a one-row samples sheet and a copy of the wave `params` file (example: `do_annotation_wave1/samples_rerun_cp1602.csv`, `params_rerun_cp1602.yaml`, `run_rerun_cp1602.sh`).

Edits so far (see `EDIT_LOG.tsv`): contig `JBTHHO010000543.1` removed from `GCA_056882115.1_ASM5688211v1` (Nothopassalora_personata_Cp1602), 2026-10-21.

## 7. Planned fixes for the 2027 rebuild

See `docs/NEXT_REBUILD_2027.md`. It lists the known problems to fix before the next full rebuild (representatives and RNA-seq sharing, inputs and data, pipeline tooling). The RNA-seq and representative report is in `rnaseq_support_report_20261211/`.

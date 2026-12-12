# Fix list for the next full rebuild (planned 2027: new annotation, new genomes)

Started 2026-12-11. Items marked **(today)** come from the 2026-12-11 RNA-seq report session.
Items marked **(pointer)** are only pointers to existing notes. I did not re-check them.
Status words: "not confirmed" means evidence exists but the cause is not proven.

Until the rebuild, the current tables stay as they are.

## A. Representatives and RNA-seq sharing

1. **Singleton species lose RNA-seq (today).** 1,622 genomes are the only genome of their species and have a non-empty shared Trinity file. None was predicted with PASA. In the 2026-09-25 sweep, 671 of the 964 singletons found there had PASA evidence in their earlier predictions. Likely cause, not confirmed: `pasaTierFor` returns `skip` when there is no ANI value (`Fungi_BFD/nextflow/subworkflows/local/FUNANNOTATE_RNASEQ.nf:387`), and singletons are not in `repr_assignments.tsv`. Fix: give singletons their own anchor, or treat them as representatives with ANI 100. Test on 10 genomes before a full run. Report: `rnaseq_support_report_20261211/`.
2. **Rebuild `repr_assignments.tsv` (today).** The table in use is dated 2026-10-07. A rebuild in `repr_rebuild_20261211/new/` changes 26 of 1,866 species (297 genomes), 36 `reuse_eligible` values and 15 PASA tiers. In 23 of the 26, the old representative is the RNA-seq anchor. Rebuild only after the new ANI run (item 4), and pin RNA-seq anchors in `rnaseq_representative_override.csv` if you want to keep them.
3. **Representatives that predict skips (today).** 6 current representatives are in `genome_annotation/predict_skipped_too_small.tsv`. 3 stay representatives in the rebuilt table because their species has no better candidate. Decide a rule for species whose only candidates fail pre-flight.
4. **skani preset (today).** `profile_funannotate.config` sets `medium`. `nextflow.config` and `profile_ANI.config` set `fast` (unified 2026-10-27). I did not find which preset made `results/ANI/skani/SPECIES/all_pairs_merged.tsv` (dated 2026-10-07). Pick one preset and record it in the run's `params`.
5. **Missing ANI pairs (today).** The rebuild logged many species with missing intra-species pairs, for example Rhizopus delemar (342 of 380 pairs) and Rhodotorula glutinis (6 of 12). Those representatives were chosen on BUSCO and N50 alone. 416 genomes have no ANI to their representative and so get the skip tier. Check whether `skani_min_af = 15` drops real pairs.
6. **Read-concordance gate failures (today).** 657 genomes in 54 species stopped at the 10% read-mapping gate. Review whether the anchor strain, the reads or the genome is wrong. Related: the pre-Trinity gate idea in the Phoma YAFEF320 note (pointer).
7. **Unexplained no-PASA cases (today).** 19 genomes have a Trinity file and no PASA input, and the logs do not explain why (15 passed the gate; 4 have no train log). List is in `genome_rnaseq_support.tsv` (`no_rnaseq_reason`).
8. **Anchor failures that need a manual choice.** Albifimbria verrucaria has no usable RNA-seq for any strain (`docs/NOTES_TO_FOLLOW.md`). Collybia sordida NBRC 112841 aligns about 85% identity (`rnaseq_skip.csv`). Known gap: a representative's own tier is always `stringent`, even if its alignments are poor (`nextflow/docs/DIVERGENT_REPRESENTATIVE_RNASEQ_PLAN.md`).
9. **Trinity fallback.** Add a Trinity-only (not genome-guided) run when Trinity-GG fails or has fewer than 2,000 transcripts, or retry with a different reference genome (`Fungi_BFD_runs/todo.md`).
10. **Small microsporidia.** Spraguea lophii strains went through RNA-seq training and failed on a missing `<out>.pasa_train_failed.tsv`. Skip PASA for small microsporidia and use the Prodigal route. Mitosporidium daphniae UGP3 needs its own training (`Fungi_BFD_runs/todo.md`, 2026-10-21).
11. **Hybrid species.** Genus_x_Genus hybrids are treated as ordinary species (`nextflow/docs/HYBRID_SPECIES_RNASEQ_SKIP_PLAN.md`).
12. **PASA weak training (pointer).** Partial PASA models can weaken Augustus and EVM. 2,572 rerun candidates are listed in `qc_training_sweep_20260925/rerun_candidates_v2.tsv`. See memory note `pasa_weak_training_evm_undercall`.

## B. Inputs and data

13. **NCBI freeze (pointer).** `samples.csv` and the NCBI master are frozen until a new download after 2027-01-01. 5 assemblies have newer versions and about 2,388 are missing. See memory note `ncbi_freeze_until_jan_2027`. The memory note also describes a Pb18/Pb01 samples swap; the staged file it names is not on disk now, so check whether the swap was applied.
14. **Small genomes (todo).** Screen out too-small genomes in the clean step and add them to the suppress list (`Fungi_BFD_runs/todo.md`).
15. **Nothopassalora personata Cp1602.** Rerun with the filtered FASTA: `cd do_annotation_wave1 && sbatch run_rerun_cp1602.sh` (2026-10-21).
16. **rc.6 re-prediction (pointer).** The plan to re-predict everything in `pre_rc6` and compare is in `docs/FINAL_COMPOSITE_RERUN_PLAN.md`.

## C. Pipeline and tooling

17. **Nextflow schema.** 20 params warn in nf-schema. Names are in `Fungi_BFD_runs/todo.md` (2026-10-21).
18. **AAFTF utility patch (pointer).** Remove the temporary bind in `GENOME_CLEAN(_BATCH)` once AAFTF 0.8.2 is built. See memory note `aaftf_utility_patch_backout`.
19. **asm_stats re-merge (pointer).** The final run needs `skip_merge false` and `merge_all true`, then re-merge before the catalog is regenerated.
20. **BUSCO lineage for Saccharomycotina.** Add a lineage-specific BUSCO run (`docs/NOTES_TO_FOLLOW.md`, 2026-11-23).
21. **EVM 1.9.1-beta and InterProScan (pointer).** See memory notes `evm_rust_optimize_and_1_9_1_beta` and `interproscan_for_bfd_deferred`.
22. **Local environment.** Replace modules with a local env build for stand-alone distribution; rescue missing tRNAscan results; EarlGrey and RepeatMasker for giant genomes such as Phakopsora (`Fungi_BFD/TODO.md`).
23. **Other notes.** Fungi_BFD has older plans in `Fungi_BFD/todo/` (not reviewed; `species_level_abinitio_reuse.md` may be relevant).

## Where this list came from
- `Fungi_BFD_runs/todo.md`, `Fungi_BFD/TODO.md`, `Fungi_BFD_runs/docs/NOTES_TO_FOLLOW.md`
- `Fungi_BFD/nextflow/docs/*` (DATA_FLOW, DIVERGENT_REPRESENTATIVE, HYBRID_SPECIES)
- Claude memory index for this project (titles only)
- Session of 2026-12-11 (`rnaseq_support_report_20261211/`, `repr_rebuild_20261211/`)

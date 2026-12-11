# Fungi_BFD_runs

Run data for the BFD funannotate waves. The pipeline code is in `../Fungi_BFD`.

Read `README_DATA_LAYOUT.md` first. It explains the genome key (`out`), where finished predictions are, how the wave folders are laid out, and how to check status.

Key points:
- `genome_annotation/` has about 23,600 folders. Scan it in the background; a plain `ls` takes over a minute.
- Final results: `genome_annotation/<out>/predict_results/`. Do not use `*.pre_rc6` folders as current results.
- Do not change files under a live Nextflow run.

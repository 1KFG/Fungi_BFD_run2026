#!/usr/bin/bash -l
#SBATCH -p epyc -c 16 --mem 16G -t 4:00:00 -J rnaseqrep -o logs/%x_%j.out -e logs/%x_%j.err
cd /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/rnaseq_support_report_20261211
python3 extract_rnaseq_support.py genome_rnaseq_support.tsv

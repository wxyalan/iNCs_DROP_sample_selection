#!/usr/bin/env bash
set -uo pipefail
cd /storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/DROP_iNC_74_15_120825

snakemake aberrantExpression --cores 30 --rerun-incomplete --keep-going --latency-wait 60 -p \
  2>&1 | tee outrider.log

snakemake aberrantSplicing --cores 6 -j 1 \
--set-threads AberrantSplicing_pipeline_Counting_01_1_countRNA_splitReads_samplewise_R=1\
--rerun-incomplete --keep-going --latency-wait 60 -p \
  2>&1 | tee fraser2.log

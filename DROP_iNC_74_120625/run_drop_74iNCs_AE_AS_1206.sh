#!/usr/bin/env bash
set -uo pipefail
cd /storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/DROP_iNC_74_120625

snakemake aberrantExpression --cores 30 --rerun-incomplete --keep-going --latency-wait 60 -p \
  2>&1 | tee outrider.log

snakemake aberrantSplicing --cores 30 --rerun-incomplete --keep-going --latency-wait 60 -p \
  2>&1 | tee fraser2.log
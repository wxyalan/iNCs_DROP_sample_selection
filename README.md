# This project aims to select new samples for DROP analysis

/storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/sampleID_mapping_file_path.tsv contains the mapping between sample IDs, run IDs and data file path.

In SL's excel sample list '/Users/xinyuwang/Downloads/annotated_outrider 3.xlsx', he excluded the sample 'UDN594825-RBR1-RU1'.


# Direcotory info
## /storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/DROP_iNC_74_120625
Use default yaml to run by DROP 1.4
The results seems good but is 1.4

## /storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/DROP_iNC_74_15_120825
Use yaml similar to old R script with looser filter criteria
But in fraser2 failed.
Ourider results cannot match positive control

## /storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/DROP_iNC_74_15_by14para_121225
Use yaml:
1.Ourider: similar to 1.4 default drop but keep 'useOHTtoObtainQ: true'
2.Fraser: similar to old R script with looser filter criteria


# Code info

## /storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/code/Sen_old_code/fraser_cohort_updata_121225.R
The old code from Sen will open port on server, therefore I updated this version to better run on lab server.



# Parameters

## Outrider
The iNCs outrider should stick to the following parameters:

Especially q, if not manually write, the q will be 15.


```bash
nohup Rscript /storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/code/Update_combine_code_121425/outrider/outrider_combined.R \
  --mode cohort \
  --sample_info /storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/data/metadata/sampleID_mapping_file_path.tsv \
  --qc_dir /storage/liu/SW/ShinyTaco/freze2024Sep/qc_data \
  --gtf /storage/liu/home/u255590/Phoenix_reference/mgml/database/gencode/gencode-39/gencode.v39.GRCh38.genes.collapsed_only.gtf \
  --out /storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/results/outrider/test_q_010826/old_outrider/cohort.outrider.tsv \
  --threads 30 \
  --min_row_sum 50 \
  --iterations 5 \
  --alternative two.sided \
  --padj_method BY \
  --padj_cutoff 1 \
  --tpm_median_mode leave_one_out \
  --use_oht FALSE \
  --q 16 \
  > cohort_old_outrider_010826.log 2>&1 &
```

### outrider version difference
outrider 1.17.2 cannot accept `ods <- estimateBestQ(ods)`
Therefore, the only script it can use is `/storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/code/Update_combine_code_121425/outrider/outrider_combined.R` and cannot use the script after this version.
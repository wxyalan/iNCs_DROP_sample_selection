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


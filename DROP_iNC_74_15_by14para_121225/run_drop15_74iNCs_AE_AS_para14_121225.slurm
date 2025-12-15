#!/usr/bin/env bash
#SBATCH --job-name=DROP15_iNCs
#SBATCH --output=/storage/liu/home/u255590/project/slurm_logs/%j.out
#SBATCH --error=/storage/liu/home/u255590/project/slurm_logs/%j.err
#SBATCH --time=96:00:00
#SBATCH --cpus-per-task=30
#SBATCH --mem=200000

set -euo pipefail

# --- paths ---
WORKDIR="/storage/liu/home/u255590/Shenglan/DROP_sample_selection_111725/DROP_iNC_74_15_by14para_121225"
CONDA_BASE="/storage/liu/home/u255590/miniconda3"
ENV_NAME="DROP_1.5.0"
ENV_BIN="${CONDA_BASE}/envs/${ENV_NAME}/bin"

mkdir -p /storage/liu/home/u255590/project/slurm_logs
cd "$WORKDIR"

# （可选）避免集群 module/环境污染
# module purge || true

# --- conda init + activate (保证 batch 环境也能用 conda) ---
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate "${ENV_NAME}"

# --- hard force: 任何 R / samtools / bcftools / gatk / snakemake 都优先用 conda env ---
export PATH="${ENV_BIN}:$PATH"

# --- sanity check: 写进日志，确认到底用了谁 ---
echo "==== PATH head ===="
echo "$PATH" | tr ':' '\n' | head
echo "==== binaries ===="
echo "snakemake: $(command -v snakemake)"
echo "R        : $(command -v R)"
echo "Rscript  : $(command -v Rscript)"
echo "samtools : $(command -v samtools)"
echo "bcftools : $(command -v bcftools)"
echo "gatk     : $(command -v gatk)"
echo "==== versions ===="
snakemake --version || true
R --version | head -n 2 || true
samtools --version | head -n 2 || true
bcftools --version | head -n 2 || true
gatk --version 2>/dev/null | head -n 2 || true
echo "==============="

# 用 20 个 cores；如果内存或 I/O 压力大，可以调小
CORES=30


# --- run AE then AS ---
echo "[`date`] Start aberrantExpression ..."
if ! snakemake aberrantExpression --cores "${CORES}" \
  --rerun-incomplete --keep-going --latency-wait 60 -p \
  2>&1 | tee outrider.log; then
  echo "[`date`] WARNING: aberrantExpression failed, continue to aberrantSplicing..." >&2
fi

echo "[`date`] Start aberrantSplicing ..."
snakemake aberrantSplicing --cores "${CORES}" \
  --rerun-incomplete --keep-going --latency-wait 60 -p \
  2>&1 | tee fraser2.log

echo "[`date`] All done."
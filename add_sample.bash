#!/bin/bash

# =================配置区域=================
# 输入列表文件 (格式: SampleID  S3_URL)
INPUT_LIST="$1"

# 输出总目录
OUTPUT_DIR="/storage/liu/SW/ShinyTaco/freze2024Sep/qc_data"

# Conda环境路径
CONDA_ENV_PATH="/storage/liu/home/u255590/miniconda3/envs/aws"
# ==========================================

# 1. 检查参数
if [ -z "$INPUT_LIST" ]; then
    echo "Usage: bash $0 <sample_list.txt>"
    exit 1
fi

# 2. 激活 Conda 环境
echo "Activating conda environment: $CONDA_ENV_PATH"
source $(dirname $(dirname $CONDA_ENV_PATH))/etc/profile.d/conda.sh
conda activate $CONDA_ENV_PATH

# 检查 AWS CLI
if ! command -v aws &> /dev/null; then
    echo "Error: AWS CLI could not be found. Check conda activation."
    exit 1
fi

# 3. 确保输出目录存在
mkdir -p "$OUTPUT_DIR"

# 4. 循环处理
while read -r SAMPLE_ID S3_URL; do
    # 跳过空行
    [ -z "$SAMPLE_ID" ] && continue

    echo "------------------------------------------------"
    echo "Checking Sample: $SAMPLE_ID"
    
    TARGET_FOLDER="$OUTPUT_DIR/$SAMPLE_ID"

    # === 新增逻辑：检查目标文件夹是否存在且非空 ===
    if [ -d "$TARGET_FOLDER" ]; then
        if [ "$(ls -A "$TARGET_FOLDER")" ]; then
            echo "Skip: $TARGET_FOLDER exists and is NOT empty."
            continue
        else
            echo "Info: Folder exists but is empty. Will re-process..."
            rm -rf "$TARGET_FOLDER" # 删除空文件夹以便重新开始
        fi
    fi
    # ============================================

    # 提取文件名信息
    ZIP_FILENAME=$(basename "$S3_URL")
    UUID=${ZIP_FILENAME%.qc_data.zip} 
    
    # 定义临时目录
    TEMP_WORK_DIR="${OUTPUT_DIR}/temp_work_${SAMPLE_ID}"
    mkdir -p "$TEMP_WORK_DIR"

    # A. 下载
    echo "Downloading from S3..."
    aws s3 cp "$S3_URL" "$TEMP_WORK_DIR/" --quiet

    if [ ! -f "$TEMP_WORK_DIR/$ZIP_FILENAME" ]; then
        echo "Error: Download failed for $SAMPLE_ID"
        rm -rf "$TEMP_WORK_DIR"
        continue
    fi

    # B. 解压
    echo "Unzipping..."
    unzip -q "$TEMP_WORK_DIR/$ZIP_FILENAME" -d "$TEMP_WORK_DIR"
    rm "$TEMP_WORK_DIR/$ZIP_FILENAME"

    # 定位解压后的源文件夹
    SOURCE_FOLDER="$TEMP_WORK_DIR/$UUID"
    if [ ! -d "$SOURCE_FOLDER" ]; then
        # 容错：如果解压出来的文件夹名不是UUID，则取第一个文件夹
        SOURCE_FOLDER=$(find "$TEMP_WORK_DIR" -mindepth 1 -maxdepth 1 -type d | head -n 1)
    fi

    # C. 移动到目标位置
    mv "$SOURCE_FOLDER" "$TARGET_FOLDER"
    rm -rf "$TEMP_WORK_DIR"

    # D. 深度重命名 (保留 rsem.stat 内部原样)
    echo "Reorganizing structure..."
    
    find "$TARGET_FOLDER" -depth -name "*$UUID*" \
        | grep -v "rsem.stat/" \
        | while read OLD_PATH; do
        
        DIR_NAME=$(dirname "$OLD_PATH")
        OLD_FILE_NAME=$(basename "$OLD_PATH")
        
        # 替换 UUID 为 SampleID
        NEW_FILE_NAME="${OLD_FILE_NAME//$UUID/$SAMPLE_ID}"
        
        mv "$OLD_PATH" "$DIR_NAME/$NEW_FILE_NAME"
    done

    echo "Done: $SAMPLE_ID"

done < "$INPUT_LIST"

echo "------------------------------------------------"
echo "All tasks finished."
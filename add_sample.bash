#!/bin/bash

# ================= 配置区域 =================
# 输入列表文件
INPUT_LIST="$1"

# 输出总目录
OUTPUT_DIR="/storage/liu/SW/ShinyTaco/freze2024Sep/qc_data"

# Conda环境路径
CONDA_ENV_PATH="/storage/liu/home/u255590/miniconda3/envs/aws"
# ============================================

# 颜色设置
GREEN='\033[0;32m'
RED='\033[0;31m'
NC='\033[0m'

# 1. 检查参数
if [ -z "$INPUT_LIST" ]; then
    echo -e "${RED}Usage: bash $0 <sample_list.txt>${NC}"
    exit 1
fi

# 2. 激活 Conda 环境
echo "Activating conda environment..."
source $(dirname $(dirname $CONDA_ENV_PATH))/etc/profile.d/conda.sh
conda activate $CONDA_ENV_PATH

# 3. 确保输出目录存在
mkdir -p "$OUTPUT_DIR"

# 4. 循环处理
while read -r SAMPLE_ID S3_URL; do
    # 跳过空行或注释
    [[ -z "$SAMPLE_ID" || "$SAMPLE_ID" =~ ^# ]] && continue

    echo "------------------------------------------------"
    echo -e "Processing: ${GREEN}$SAMPLE_ID${NC}"
    
    TARGET_FOLDER="$OUTPUT_DIR/$SAMPLE_ID"
    TEMP_WORK_DIR="${OUTPUT_DIR}/temp_work_${SAMPLE_ID}"

    # === 强制清理旧数据 (修复模式) ===
    if [ -d "$TARGET_FOLDER" ]; then
        echo "Warning: Target folder exists. Removing to re-process..."
        rm -rf "$TARGET_FOLDER"
    fi
    # 清理可能残留的临时目录
    rm -rf "$TEMP_WORK_DIR"
    mkdir -p "$TEMP_WORK_DIR"

    # 提取信息
    ZIP_FILENAME=$(basename "$S3_URL")
    UUID=${ZIP_FILENAME%.qc_data.zip} 

    # A. 下载
    echo "Downloading $ZIP_FILENAME ..."
    aws s3 cp "$S3_URL" "$TEMP_WORK_DIR/" --quiet

    if [ ! -f "$TEMP_WORK_DIR/$ZIP_FILENAME" ]; then
        echo -e "${RED}Error: Download failed for $SAMPLE_ID${NC}"
        rm -rf "$TEMP_WORK_DIR"
        continue
    fi

    # B. 解压
    echo "Unzipping..."
    unzip -q "$TEMP_WORK_DIR/$ZIP_FILENAME" -d "$TEMP_WORK_DIR"
    rm "$TEMP_WORK_DIR/$ZIP_FILENAME" # 删除压缩包

    # C. 智能识别目录结构 (修正的核心逻辑)
    # 检查临时目录里是否只有一个名为 UUID 的文件夹
    if [ -d "$TEMP_WORK_DIR/$UUID" ]; then
        # 情况1：标准的 UUID 包裹结构
        # 结构是 temp/UUID/fastqc...
        echo "Detected nested structure. Moving inner folder."
        mv "$TEMP_WORK_DIR/$UUID" "$TARGET_FOLDER"
    else
        # 情况2：扁平结构 (你的第二个样本可能是这种情况)
        # 结构是 temp/fastqc...
        # 这种情况下，TEMP_WORK_DIR 本身就是我们要的根目录
        echo "Detected flat structure. Moving temp folder content."
        mv "$TEMP_WORK_DIR" "$TARGET_FOLDER"
    fi

    # 确保之前的 temp 目录被移除 (如果是情况1，mv后它不仅空了而且还在；如果是情况2，mv后它已经变成了 TARGET_FOLDER，无需删除)
    if [ -d "$TEMP_WORK_DIR" ]; then
        rm -rf "$TEMP_WORK_DIR"
    fi

    # D. 深度重命名 (逻辑保持不变)
    echo "Reorganizing structure..."
    
    find "$TARGET_FOLDER" -depth -name "*$UUID*" | while read OLD_PATH; do
        # 1. 检查是否在 rsem.stat 文件夹内部，如果是则跳过
        if [[ "$OLD_PATH" == *".rsem.stat/"* ]]; then
            continue
        fi

        DIR_NAME=$(dirname "$OLD_PATH")
        OLD_FILE_NAME=$(basename "$OLD_PATH")
        
        # 替换 UUID 为 SampleID
        NEW_FILE_NAME="${OLD_FILE_NAME//$UUID/$SAMPLE_ID}"
        
        if [ "$OLD_FILE_NAME" != "$NEW_FILE_NAME" ]; then
            mv "$OLD_PATH" "$DIR_NAME/$NEW_FILE_NAME"
        fi
    done

    echo -e "Done: ${GREEN}$SAMPLE_ID${NC}"

done < "$INPUT_LIST"

echo "------------------------------------------------"
echo "All tasks finished."
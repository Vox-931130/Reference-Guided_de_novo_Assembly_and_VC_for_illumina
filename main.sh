#!/bin/bash

# ==============================================================================
# Pipeline Main Entry Script
# Description: Master script to orchestrate all pipeline stages located in 07_Code/
# ==============================================================================

# 啟用嚴格錯誤檢查模式
set -Eeuo pipefail

# 1. 建立並設定日誌儲存路徑
LOG_DIR="06_Report/06-3_Logs"
mkdir -p "$LOG_DIR"
LOG_FILE="$LOG_DIR/pipeline_main.log"

# 將標準輸出與錯誤導向至日誌檔案並同步顯示在螢幕上
exec > >(tee -a "$LOG_FILE") 2>&1

echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] === Pipeline Started ==="

# 2. 引入全域設定檔
CONFIG_PATH="07_Code/config.sh"
if [ -f "$CONFIG_PATH" ]; then
    source "$CONFIG_PATH"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] Loaded config from $CONFIG_PATH"
else
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [WARNING] config.sh not found, continuing without config sourcing..."
fi

# 3. 階段一：執行環境與前置依賴檢查
echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] === Stage 1: Environment Preflight Check ==="
if [ -f "07_Code/env_check.sh" ]; then
    bash 07_Code/env_check.sh
else
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [ERROR] env_check.sh not found in 07_Code/"
    exit 1
fi

# 4. 階段二：高品質過濾與切除 (fastp)
echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] === Stage 2: Quality Filtering and Trimming (fastp) ==="
if [ -f "07_Code/fastp_filtering.sh" ]; then
    bash 07_Code/fastp_filtering.sh
else
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [ERROR] fastp_filtering.sh not found in 07_Code/"
    exit 1
fi

# 4.5 階段二點五：雙端定序檔案同步修復 (Repair Paired-End FASTQ)
echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] === Stage 2.5: Synchronizing Paired-End FASTQ Files (repair) ==="
if [ -f "07_Code/repair_batch.sh" ]; then
    bash 07_Code/repair_batch.sh
else
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [WARNING] repair_batch.sh not found, skipping sync repair."
fi

# 5. 階段三：參考基因庫準備與索引建立
echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] === Stage 3: Reference Genome Preparation & Indexing ==="
if [ -f "07_Code/ref_prepare.sh" ]; then
    bash 07_Code/ref_prepare.sh
else
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [ERROR] ref_prepare.sh not found in 07_Code/"
    exit 1
fi

# 6. 階段四：疊代組裝與變異位點分析 (Iterative Assembly & Variant Calling)
echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] === Stage 4: Iterative Assembly & Variant Calling ==="
if [ -f "07_Code/iterative_assembly.sh" ]; then
    bash 07_Code/iterative_assembly.sh
else
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [ERROR] iterative_assembly.sh not found in 07_Code/"
    exit 1
fi

# 7. 階段五：後處理與標準化
echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] === Stage 5: Post-Processing & Normalization ==="
if [ -f "07_Code/post_processing.sh" ]; then
    # 這裡可依實際變數傳入參數，若您的 post_processing.sh 吃命令列參數，請在此調整
    # bash 07_Code/post_processing.sh -i ...
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] post_processing.sh is available."
fi

# 8. 階段六：全流程計算完整性稽核
echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] === Stage 6: Computational Integrity Audit ==="
if [ -f "07_Code/validation_check.sh" ]; then
    bash 07_Code/validation_check.sh
else
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [WARNING] validation_check.sh not found, skipping final audit."
fi

echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] === Pipeline Completed Successfully ==="
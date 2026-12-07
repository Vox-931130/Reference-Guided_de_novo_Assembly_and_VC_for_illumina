#!/bin/bash
# ==========================================
# Configuration File for Viral illumina Pipeline
# ==========================================

# 專案根目錄路徑
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")"/.. && pwd)"

# 執行緒與運算資源設定
THREADS=8

# 資料與參考基因組路徑
REF_DIR="${PROJECT_DIR}/04_Reference/04-1_Merged_Reference(FASTA)"
REF_GENOME="${REF_DIR}/reference.fasta"

# 新增：動態萃取單一最佳參考株的暫存路徑
TEMP_REF_DIR="${PROJECT_DIR}/04_Reference/04-3_Temp_Selected_Ref"

# 輸出與結果路徑
OUTPUT_DIR="${PROJECT_DIR}/05_Assembly(FASTA_and_FASTQ)/05-2_Intermediate_product"
LOG_DIR="${PROJECT_DIR}/06_Logs"

# 建立必要目錄
mkdir -p "${REF_DIR}" "${TEMP_REF_DIR}" "${OUTPUT_DIR}" "${LOG_DIR}"
#!/usr/bin/env bash

# ==============================================================================
# Script Name: validation_check.sh
# Description: Pipeline Computational Integrity & Data Validity Auditor
# ==============================================================================

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(dirname "${SCRIPT_DIR}")"
CONFIG_FILE="${PROJECT_ROOT}/07_Code/config.sh"

if [[ -f "${CONFIG_FILE}" ]]; then
    source "${CONFIG_FILE}"
else
    echo "[ERROR] config.sh not found!" >&2
    exit 1
fi

REPORT_DIR="${PROJECT_ROOT}/06_Report/06-3_Logs"
mkdir -p "${REPORT_DIR}"
AUDIT_LOG="${REPORT_DIR}/validation_audit_$(date '+%Y%m%d_%H%M%S').txt"

log_msg() {
    local msg="[AUDIT] $(date '+%Y-%m-%d %H:%M:%S') - $1"
    echo "${msg}"
    echo "${msg}" >> "${AUDIT_LOG}"
}

log_msg "=== Starting Pipeline Computational Integrity Audit ==="

# ------------------------------------------------------------------------------
# 1. 檢查 04-1 合併參考基因組 (Reference FASTA) 的生物學與數學正確性
# ------------------------------------------------------------------------------
log_msg "--- [Check 1] Auditing Merged Reference Genome ---"
if [[ -f "${REF_GENOME}" ]]; then
    ref_len=$(grep -v ">" "${REF_GENOME}" | tr -d '\n' | wc -c)
    log_msg "Reference File: ${REF_GENOME}"
    log_msg "Total Reference Length: ${ref_len} bp"
    
    # 統計 ATGC 與非標準字元比例
    seq_content=$(grep -v ">" "${REF_GENOME}" | tr -d '\n' | fold -w 1 | sort | uniq -c)
    log_msg "Base Composition & Ambiguities:"
    while IFS= read -r line; do
        log_msg "  ${line}"
    done <<< "${seq_content}"
else
    log_msg "[WARNING] Reference genome not found at ${REF_GENOME}"
fi

# ------------------------------------------------------------------------------
# 2. 檢查 03_Clean_FASTQ 清洗後檔案的存在性與基本結構
# ------------------------------------------------------------------------------
log_msg "--- [Check 2] Auditing Clean FASTQ Files ---"
CLEAN_DIR="${PROJECT_ROOT}/03_Clean_FASTQ"
if [[ -d "${CLEAN_DIR}" ]]; then
    for fq in "${CLEAN_DIR}"/*_1.fastq; do
        [[ -f "${fq}" ]] || continue
        sample_name=$(basename "${fq}" _1.fastq)
        line_count=$(wc -l < "${fq}")
        total_reads=$((line_count / 4))
        log_msg "Sample: ${sample_name} | Clean Read 1 Total Reads: ${total_reads}"
    done
else
    log_msg "[WARNING] Clean FASTQ directory not found."
fi

# ------------------------------------------------------------------------------
# 3. 檢查 05_Assembly 的對齊品質 (BAM Mapping & Flagstat)
# ------------------------------------------------------------------------------
log_msg "--- [Check 3] Auditing Alignment & Mapping Quality (Samtools Flagstat) ---"
ASSEMBLY_DIR="${PROJECT_ROOT}/05_Assembly(FASTA_and_FASTQ)"
if [[ -d "${ASSEMBLY_DIR}" ]]; then
    while IFS= read -r -d '' bam_file; do
        sample_dir=$(basename "$(dirname "${bam_file}")")
        log_msg "Auditing Sample Alignment: ${sample_dir}"
        
        # 執行 samtools flagstat 並記錄摘要
        flagstat_out=$(samtools flagstat "${bam_file}")
        while IFS= read -r stat_line; do
            log_msg "  [Flagstat] ${stat_line}"
        done <<< "${flagstat_out}"
        
        # 計算平均覆蓋深度
        depth_file="${REPORT_DIR}/${sample_dir}_depth_stats.tmp"
        samtools depth "${bam_file}" > "${depth_file}" 2>/dev/null || true
        if [[ -s "${depth_file}" ]]; then
            avg_depth=$(awk '{sum+=$3; count++} END {if(count>0) print sum/count; else print 0}' "${depth_file}")
            log_msg "  [Depth Metric] Average Coverage Depth: ${avg_depth} X"
        else
            log_msg "  [Depth Metric] Insufficient alignment to calculate depth (0 mapped)."
        fi
        rm -f "${depth_file}"
        
    done < <(find "${ASSEMBLY_DIR}" -name "*.sorted.bam" -print0)
else
    log_msg "[WARNING] Assembly directory not found."
fi

# ------------------------------------------------------------------------------
# 4. 檢查 05-1 共識序列 (Consensus FASTA) 的完整性
# ------------------------------------------------------------------------------
log_msg "--- [Check 4] Auditing Consensus FASTA Files ---"
consensus_files=$(find "${ASSEMBLY_DIR}" -name "*.fa" -o -name "*.fasta" 2>/dev/null || true)
if [[ -n "${consensus_files}" ]]; then
    for con_fa in ${consensus_files}; do
        # 排除 reference 本身
        if [[ "${con_fa}" == *"${REF_GENOME}"* ]]; then
            continue
        fi
        con_name=$(basename "${con_fa}")
        con_len=$(grep -v ">" "${con_fa}" | tr -d '\n' | wc -c)
        log_msg "Consensus File: ${con_name} | Length: ${con_len} bp"
    done
else
    log_msg "[INFO] No separate consensus FASTA files detected outside registry."
fi

log_msg "=== Audit Complete. Full audit log saved to: ${AUDIT_LOG} ==="
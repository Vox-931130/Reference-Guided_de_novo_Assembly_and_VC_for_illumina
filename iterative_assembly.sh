#!/usr/bin/env bash

# ==============================================================================
# Script Name: iterative_assembly.sh
# Description: Reference-guided iterative assembly with loop mechanism,
#              dynamic reference updating, and convergence detection.
# ==============================================================================

# Enable strict mode
set -Eeuo pipefail

# 1. Reliable Project Root Resolution
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

# Source config if available
CONFIG_FILE="${CODE_DIR:-${PROJECT_ROOT}/07_Code}/config.sh"
[[ -f "${CONFIG_FILE}" ]] && source "${CONFIG_FILE}"

# Define paths based on contract
CLEAN_DIR="${PROJECT_ROOT}/03_Clean_FASTQ"
REF_MERGED_DIR="${PROJECT_ROOT}/04_Reference/04-1_Merged_Reference(FASTA)"
TEMP_REF_DIR="${PROJECT_ROOT}/04_Reference/04-3_Temp_Selected_Ref"
ASSEMBLY_DIR="${PROJECT_ROOT}/05_Assembly(FASTA_and_FASTQ)"
ASSEMBLY_FASTA_DIR="${ASSEMBLY_DIR}/05-1_Merged_FASTA_files"
ASSEMBLY_INTER_DIR="${ASSEMBLY_DIR}/05-2_Intermediate_product"
ASSEMBLY_VC_DIR="${ASSEMBLY_DIR}/05-3_VC"

mkdir -p "${TEMP_REF_DIR}" "${ASSEMBLY_FASTA_DIR}" "${ASSEMBLY_INTER_DIR}" "${ASSEMBLY_VC_DIR}"

MERGED_REF="${REF_MERGED_DIR}/reference.fasta"

# 設定最大迭代次數 (可依需求調整，通常 2-3 次即可收斂)
MAX_ITERATIONS=3

# 初始化對應總表
MAPPING_FILE="${PROJECT_ROOT}/sample_reference_mapping.tsv"
echo -e "Sample\tBest_Contig" > "${MAPPING_FILE}"

echo "=== Stage 5: True Iterative Assembly & Variant Calling ==="
echo "=== Scanning for clean FASTQ samples in 03_Clean_FASTQ ==="

# 2. Discover samples by looking for R1 files with robust matching
shopt -s nullglob
R1_FILES=("${CLEAN_DIR}"/*_R1*.fastq.gz "${CLEAN_DIR}"/*_R1*.fq.gz)
shopt -u nullglob

if [ ${#R1_FILES[@]} -eq 0 ]; then
    echo "  [ERROR] No clean R1 FASTQ files found in ${CLEAN_DIR}" >&2
    exit 1
fi

for r1 in "${R1_FILES[@]}"; do
    [[ -f "$r1" ]] || continue
    filename="$(basename "$r1")"
    
    # Extract sample name dynamically
    if [[ "$filename" =~ ^(.+)_R1_001_trimmed ]]; then
        sample_name="${BASH_REMATCH[1]}"
    elif [[ "$filename" =~ ^(.+)_R1_trimmed ]]; then
        sample_name="${BASH_REMATCH[1]}"
    elif [[ "$filename" =~ ^(.+)_R1 ]]; then
        sample_name="${BASH_REMATCH[1]}"
    else
        sample_name="${filename%%_R1*}"
    fi
    
    # Locate corresponding R2 file precisely
    r2="${r1/_R1/_R2}"
    
    if [[ ! -f "$r2" ]]; then
        echo "  [WARNING] Could not find matching R2 file for ${filename}, skipping."
        continue
    fi

    echo "--------------------------------------------------"
    echo "Processing Sample: ${sample_name}"
    echo "--------------------------------------------------"

    # Create sample-specific intermediate work directory
    SAMPLE_OUT_DIR="${ASSEMBLY_INTER_DIR}/${sample_name}"
    mkdir -p "${SAMPLE_OUT_DIR}"
    cd "${SAMPLE_OUT_DIR}"

    # === Step 1: Initial alignment against Merged Reference to find best contig ===
    echo "=== Step 1: Initial alignment against Merged Reference ==="
    bwa mem -t 4 "${MERGED_REF}" "${r1}" "${r2}" 2>/dev/null | \
        samtools view -bS - | \
        samtools sort -o initial_align.bam
    samtools index initial_align.bam

    best_contig=$(samtools idxstats initial_align.bam | sort -k3,3nr | head -n1 | cut -f1)
    
    if [[ -z "$best_contig" || "$best_contig" == "*" ]]; then
        echo "  [ERROR] Failed to identify a valid matching reference contig for ${sample_name}." >&2
        cd "${PROJECT_ROOT}"
        continue
    fi
    echo "Best matching reference identified: ${best_contig}"

    # 記錄對應關係至總表
    echo -e "${sample_name}\t${best_contig}" >> "${MAPPING_FILE}"

    # Extract initial single reference for iteration loop (Header: >best_contig)
    CURRENT_REF="${TEMP_REF_DIR}/${sample_name}_iter0.fasta"
    samtools faidx "${MERGED_REF}" "${best_contig}" > "${CURRENT_REF}"
    
    # Clean sequence header to universal format: >best_contig
    sed -i "s/^>.*/>${best_contig}/" "${CURRENT_REF}"
    bwa index "${CURRENT_REF}" >/dev/null 2>&1
    samtools faidx "${CURRENT_REF}"

    # === Step 2: Iterative Assembly Loop ===
    PREV_VCF_HASH=""
    FINAL_CONSENSUS=""
    FINAL_VCF=""

    for ((i=1; i<=MAX_ITERATIONS; i++)); do
        echo ">>> [Iteration ${i}/${MAX_ITERATIONS}] Aligning and calling variants against current reference..."
        
        iter_bam="align_iter_${i}.bam"
        raw_vcf="raw_calls_iter_${i}.vcf.gz"
        iter_vcf="calls_iter_${i}.vcf.gz"
        iter_consensus="consensus_iter_${i}.fasta"

        # 1. High-precision alignment with Read Group
        bwa mem -t 4 -R "@RG\tID:${sample_name}\tSM:${sample_name}\tPL:ILLUMINA" "${CURRENT_REF}" "${r1}" "${r2}" 2>/dev/null | \
            samtools view -bS - | \
            samtools sort -o "${iter_bam}"
        samtools index "${iter_bam}"

        # 2. Variant Calling & Injecting proper ##contig header line
        bcftools mpileup -f "${CURRENT_REF}" "${iter_bam}" | \
            bcftools call -mv -Oz -o "${raw_vcf}"
        
        # 取得當前參考基因組的長度
        ref_length=$(awk '$1=="'+${best_contig}+'" {print $2}' "${CURRENT_REF}.fai" 2>/dev/null || samtools faidx "${CURRENT_REF}" "${best_contig}" | tail -n +2 | tr -d '\n' | wc -c)
        # 建立 contig 標頭設定檔
        echo "##contig=<ID=${best_contig},length=${ref_length}>" > "contig_header_${i}.txt"
        
        # 使用 bcftools reheader 將正確的 contig 長度與 ID 寫入 VCF
        bcftools reheader -h "contig_header_${i}.txt" -o "${iter_vcf}" "${raw_vcf}"
        bcftools index "${iter_vcf}"
        
        # 3. Consensus Generation
        bcftools consensus -f "${CURRENT_REF}" "${iter_vcf}" > "${iter_consensus}"

        # Fix consensus header to maintain universal format: >best_contig
        sed -i "s/^>.*/>${best_contig}/" "${iter_consensus}"

        # 4. Convergence Check (Compare VCF content hash with previous iteration)
        curr_vcf_hash=$(zcat "${iter_vcf}" | grep -v "^#" | md5sum | awk '{print $1}')
        
        if [[ "${curr_vcf_hash}" == "${PREV_VCF_HASH}" ]]; then
            echo "[INFO] Convergence reached at iteration ${i} (No change in variants). Stopping loop."
            FINAL_CONSENSUS="${iter_consensus}"
            FINAL_VCF="${iter_vcf}"
            break
        fi

        PREV_VCF_HASH="${curr_vcf_hash}"
        FINAL_CONSENSUS="${iter_consensus}"
        FINAL_VCF="${iter_vcf}"

        # If not the last iteration, prepare the current consensus as the reference for the next iteration
        if [ $i -lt ${MAX_ITERATIONS} ]; then
            NEXT_REF="${TEMP_REF_DIR}/${sample_name}_iter${i}.fasta"
            cp "${iter_consensus}" "${NEXT_REF}"
            bwa index "${NEXT_REF}" >/dev/null 2>&1
            samtools faidx "${NEXT_REF}"
            CURRENT_REF="${NEXT_REF}"
        fi
    done

    echo "  [SUCCESS] Iterative assembly loop finished for ${sample_name}."

    # === Step 3: Organizing and exporting final outputs ===
    echo "=== Step 3: Organizing and exporting final outputs ==="
    FINAL_CONSENSUS_NAME="${sample_name}_consensus.fasta"
    cp "${FINAL_CONSENSUS}" "${ASSEMBLY_FASTA_DIR}/${FINAL_CONSENSUS_NAME}"
    
    # Export final VCF and its index to 05-3_VC directory
    cp "${FINAL_VCF}" "${ASSEMBLY_VC_DIR}/${sample_name}.vcf.gz"
    cp "${FINAL_VCF}.csi" "${ASSEMBLY_VC_DIR}/${sample_name}.vcf.gz.csi"

    cd "${PROJECT_ROOT}"
    echo "=== Finished processing: ${sample_name} ==="
done

echo "--------------------------------------------------"
echo "=== All Iterative Assemblies Completed Successfully ==="
echo "所有多輪迭代後的 Consensus FASTA 已存放至: ${ASSEMBLY_FASTA_DIR}"
echo "各樣本與參考 Contig 對應總表已儲存至: ${MAPPING_FILE}"
echo "各樣本詳細中間產物已分類存放至: ${ASSEMBLY_INTER_DIR}"
echo "各樣本最終 VCF 變異位點檔已存放至: ${ASSEMBLY_VC_DIR}"
#!/usr/bin/env bash

# ==============================================================================
# Script Name: ref_prepare.sh
# Description: Production-grade reference genome preparation, indexing, and 
#              directory structuring module for Reference-guided Iterative Assembly.
# ==============================================================================

# Enable strict mode
set -Eeuo pipefail

# 1. Reliable Project Root Resolution using script location (BASH_SOURCE)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

# Define directory paths contract (matching env_check.sh single source of truth)
REF_DIR="${PROJECT_ROOT}/04_Reference"
REF_MERGED_DIR="${REF_DIR}/04-1_Merged_Reference(FASTA)"
REF_DATA_DIR="${REF_DIR}/04-2_Reference_Data(FASTA)"
LOCATION_REPORT_DIR="${PROJECT_ROOT}/06_Report/06-1_All_sample_location"
LOGS_DIR="${PROJECT_ROOT}/06_Report/06-3_Logs"

# Ensure mandatory output and log directories exist (Defensive preflight check)
for dir in "${REF_MERGED_DIR}" "${REF_DATA_DIR}" "${LOCATION_REPORT_DIR}" "${LOGS_DIR}"; do
    if [[ ! -d "$dir" ]]; then
        echo "[ERROR] Required directory not found: $dir" >&2
        echo "Please run 'env_check.sh' first to initialize the project architecture." >&2
        exit 1
    fi
done

# Generate unique run timestamp with PID to avoid collision
RUN_TIMESTAMP="$(date '+%Y%m%d_%H%M%S')_$$"
LOG_FILE="${LOGS_DIR}/ref_prepare_${RUN_TIMESTAMP}.log"
REF_LOCATION_FILE="${LOCATION_REPORT_DIR}/reference_locations_${RUN_TIMESTAMP}.txt"

# Initialize execution log
{
    echo "=================================================="
    echo "Reference Preparation Module Execution Log"
    echo "Timestamp: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "=================================================="
} > "$LOG_FILE"

echo "=================================================================="
echo " Starting Reference Genome Preparation & Indexing..."
echo " Execution Timestamp: $(date '+%Y-%m-%d %H:%M:%S')"
echo "=================================================================="

# 2. Check required bioinformatics tools (bwa, samtools)
echo "[1/4] Verifying required indexing tools..."

REQUIRED_TOOLS=("bwa" "samtools")
for tool in "${REQUIRED_TOOLS[@]}"; do
    if ! command -v "$tool" &> /dev/null; then
        echo "  [ERROR] Required tool '${tool}' not found. Please verify environment preflight." >&2
        exit 1
    else
        echo "  [OK] Found tool: $tool"
    fi
done

# 3. Discover input reference FASTA files in 04-2_Reference_Data(FASTA)
echo "[2/4] Scanning for reference FASTA files in ${REF_DATA_DIR}..."

shopt -s nullglob
REF_FILES=("${REF_DATA_DIR}"/*.fasta "${REF_DATA_DIR}"/*.fa "${REF_DATA_DIR}"/*.fna)
shopt -u nullglob

if [ ${#REF_FILES[@]} -eq 0 ]; then
    echo "  [ERROR] No reference FASTA files found in ${REF_DATA_DIR}." >&2
    echo "  Please place your reference genome file(s) into 04_Reference/04-2_Reference_Data(FASTA) before running." >&2
    exit 1
fi

echo "  [OK] Found ${#REF_FILES[@]} reference file(s)."

# Initialize reference location audit log
{
    echo "=================================================="
    echo "Reference Location Audit Record"
    echo "Timestamp: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "=================================================="
} > "$REF_LOCATION_FILE"

for file in "${REF_FILES[@]}"; do
    ABS_PATH="$(realpath "$file")"
    echo "Reference File: ${ABS_PATH}" >> "$REF_LOCATION_FILE"
    echo "  - Found: $(basename "$file")"
done

# 4. Handle reference merging or direct single-reference processing into 04-1
echo "[3/4] Processing and merging reference sequences into ${REF_MERGED_DIR}..."

MERGED_REF_FASTA="${REF_MERGED_DIR}/reference.fasta"

# Defensive cleanup: remove old merged reference and its indices if they exist from previous runs
rm -f "${MERGED_REF_FASTA}" "${MERGED_REF_FASTA}.amb" "${MERGED_REF_FASTA}.ann" "${MERGED_REF_FASTA}.bwt" "${MERGED_REF_FASTA}.pac" "${MERGED_REF_FASTA}.sa" "${MERGED_REF_FASTA}.fai"

if [ ${#REF_FILES[@]} -eq 1 ]; then
    echo "  -> Single reference detected. Copying to primary merged path..."
    cp "${REF_FILES[0]}" "${MERGED_REF_FASTA}"
else
    echo "  -> Multiple reference files detected. Concatenating into unified multi-contig reference..."
    cat "${REF_FILES[@]}" > "${MERGED_REF_FASTA}"
fi

echo "  [OK] Final reference prepared at: ${MERGED_REF_FASTA}"
echo "Merged Reference: $(realpath "$MERGED_REF_FASTA")" >> "$REF_LOCATION_FILE"

# 5. Build BWA and Samtools indices for the reference
echo "[4/4] Building indices (BWA index & Samtools faidx)..."

echo "  -> Running bwa index..."
if bwa index "${MERGED_REF_FASTA}" >> "$LOG_FILE" 2>&1; then
    echo "     [SUCCESS] BWA indexing completed."
else
    echo "     [ERROR] BWA index failed. Check log: ${LOG_FILE}" >&2
    exit 1
fi

echo "  -> Running samtools faidx..."
if samtools faidx "${MERGED_REF_FASTA}" >> "$LOG_FILE" 2>&1; then
    echo "     [SUCCESS] Samtools fasta index completed."
else
    echo "     [ERROR] samtools faidx failed. Check log: ${LOG_FILE}" >&2
    exit 1
fi

# 6. Final Summary Generation
echo ""
echo "=================================================="
echo " Reference Preparation Summary"
echo "=================================================="
echo " Merged Reference Path  : ${MERGED_REF_FASTA}"
echo " Reference Location Log : ${REF_LOCATION_FILE}"
echo " Execution Log          : ${LOG_FILE}"
echo " Status                 : REF_PREPARE PASSED"
echo "=================================================="
echo "Reference genome preparation and indexing completed successfully."
#!/usr/bin/env bash

# ==============================================================================
# Script Name: fastp_filtering.sh
# Description: Production-grade quality filtering and trimming module using fastp
#              for Reference-guided Iterative Assembly (supports PE and SE data).
# ==============================================================================

# Enable strict mode
set -Eeuo pipefail

# 1. Reliable Project Root Resolution using script location (BASH_SOURCE)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

# Define directory paths contract (matching env_check.sh single source of truth)
DATA_DIR="${PROJECT_ROOT}/01_Data_FASTQ"
CLEAN_DIR="${PROJECT_ROOT}/03_Clean_FASTQ"
FASTQC_CLEAN_DIR="${PROJECT_ROOT}/02_FastQC/02-1_clean"
LOCATION_REPORT_DIR="${PROJECT_ROOT}/06_Report/06-1_All_sample_location"
LOGS_DIR="${PROJECT_ROOT}/06_Report/06-3_Logs"

# Ensure mandatory output and log directories exist (Defensive preflight check)
for dir in "${CLEAN_DIR}" "${FASTQC_CLEAN_DIR}" "${LOCATION_REPORT_DIR}" "${LOGS_DIR}"; do
    if [[ ! -d "$dir" ]]; then
        echo "[ERROR] Required directory not found: $dir" >&2
        echo "Please run 'env_check.sh' first to initialize the project architecture." >&2
        exit 1
    fi
done

# Generate unique run timestamp with PID to avoid collision
RUN_TIMESTAMP="$(date '+%Y%m%d_%H%M%S')_$$"
LOG_FILE="${LOGS_DIR}/fastp_filtering_${RUN_TIMESTAMP}.log"
CLEAN_LOCATION_FILE="${LOCATION_REPORT_DIR}/clean_sample_locations_${RUN_TIMESTAMP}.txt"

# Initialize execution log
{
    echo "=================================================="
    echo "fastp Filtering Module Execution Log"
    echo "Timestamp: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "=================================================="
} > "$LOG_FILE"

echo "=================================================================="
echo " Starting Quality Filtering & Trimming (fastp)..."
echo " Execution Timestamp: $(date '+%Y-%m-%d %H:%M:%S')"
echo "=================================================================="

# 2. Check if fastp and fastqc are available
if ! command -v fastp &> /dev/null; then
    echo "  [ERROR] 'fastp' command not found. Please verify environment preflight." >&2
    exit 1
fi

if ! command -v fastqc &> /dev/null; then
    echo "  [ERROR] 'fastqc' command not found. Please verify environment preflight." >&2
    exit 1
fi

# 3. Discover input FASTQ files in 01_Data(FASTQ) and auto-detect Paired-End / Single-End
echo "[1/4] Scanning and pairing raw FASTQ files in ${DATA_DIR}..."

shopt -s nullglob
ALL_RAW_FILES=("${DATA_DIR}"/*.fastq "${DATA_DIR}"/*.fastq "${DATA_DIR}"/*.fq "${DATA_DIR}"/*.fq.gz)
shopt -u nullglob

if [ ${#ALL_RAW_FILES[@]} -eq 0 ]; then
    echo "  [ERROR] No raw FASTQ files found in ${DATA_DIR}." >&2
    exit 1
fi

# Initialize audit log for clean files
{
    echo "=================================================="
    echo "Clean Sample Location Audit Record"
    echo "Timestamp: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "=================================================="
} > "$CLEAN_LOCATION_FILE"

declare -A PE_PAIRS
SE_FILES=()

for file in "${ALL_RAW_FILES[@]}"; do
    filename="$(basename "$file")"
    if [[ "$filename" =~ ^(.+)(_R[12]|_1|_2|\.1|\.2)\.(fastq|fq)(\.gz)?$ ]]; then
        sample_prefix="${BASH_REMATCH[1]}"
        PE_PAIRS["${sample_prefix}"]+="${file} "
    else
        SE_FILES+=("$file")
    fi
done

echo "  [OK] Discovered paired-end groups and single-end files."

# Track successfully generated clean files for targeted FastQC execution
NEW_CLEAN_FILES=()

# 4. Run fastp filtering & trimming loop
echo "[2/4] Executing fastp quality filtering..."

# Process Paired-End Samples
for sample in "${!PE_PAIRS[@]}"; do
    read -ra files <<< "${PE_PAIRS[$sample]}"
    
    # Strict contract check: PE sample must have exactly 2 files (R1 and R2)
    if [ ${#files[@]} -ne 2 ]; then
        echo "  [ERROR] Sample '${sample}' has ${#files[@]} paired file(s) instead of exactly 2. Aborting to prevent structural mismatch." >&2
        exit 1
    fi
    
    IFS=$'\n' sorted_files=($(sort <<< "${files[*]}"))
    unset IFS
    
    r1="${sorted_files[0]}"
    r2="${sorted_files[1]}"
    
    r1_name="$(basename "$r1")"
    r2_name="$(basename "$r2")"
    
    out_r1="${CLEAN_DIR}/${sample}_val_1.fq.gz"
    out_r2="${CLEAN_DIR}/${sample}_val_2.fq.gz"
    json_report="${LOGS_DIR}/${sample}_fastp.json"
    html_report="${LOGS_DIR}/${sample}_fastp.html"
    
    echo "  -> Processing PE Sample: ${sample}"
    echo "     R1: ${r1_name}"
    echo "     R2: ${r2_name}"
    
    if fastp -i "$r1" -I "$r2" -o "$out_r1" -O "$out_r2" \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 30 \
        --length_required 50 \
        --json "$json_report" \
        --html "$html_report" >> "$LOG_FILE" 2>&1; then
        
        echo "     [SUCCESS] fastp completed for PE sample ${sample}"
        echo "Clean PE R1: $(realpath "$out_r1")" >> "$CLEAN_LOCATION_FILE"
        echo "Clean PE R2: $(realpath "$out_r2")" >> "$CLEAN_LOCATION_FILE"
        NEW_CLEAN_FILES+=("$out_r1" "$out_r2")
    else
        echo "     [ERROR] fastp failed for PE sample ${sample}. Check log: ${LOG_FILE}" >&2
        exit 1
    fi
done

# Process Single-End Samples
for se_file in "${SE_FILES[@]}"; do
    se_name="$(basename "$se_file")"
    sample_base="${se_name%%.*}"
    out_se="${CLEAN_DIR}/${sample_base}_trimmed.fq.gz"
    json_report="${LOGS_DIR}/${sample_base}_fastp.json"
    html_report="${LOGS_DIR}/${sample_base}_fastp.html"
    
    echo "  -> Processing SE Sample: ${se_name}"
    
    if fastp -i "$se_file" -o "$out_se" \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 30 \
        --length_required 50 \
        --json "$json_report" \
        --html "$html_report" >> "$LOG_FILE" 2>&1; then
        
        echo "     [SUCCESS] fastp completed for SE sample ${se_name}"
        echo "Clean SE File: $(realpath "$out_se")" >> "$CLEAN_LOCATION_FILE"
        NEW_CLEAN_FILES+=("$out_se")
    else
        echo "     [ERROR] fastp failed for SE sample ${se_name}. Check log: ${LOG_FILE}" >&2
        exit 1
    fi
done

# 5. Run FastQC precisely on newly generated clean files only
echo "[3/4] Running FastQC on filtered clean datasets (Output -> ${FASTQC_CLEAN_DIR})..."

for clean_file in "${NEW_CLEAN_FILES[@]}"; do
    c_filename="$(basename "$clean_file")"
    echo "  -> Running FastQC on clean: ${c_filename}"
    
    if fastqc -o "${FASTQC_CLEAN_DIR}" "$clean_file" >> "$LOG_FILE" 2>&1; then
        echo "     [SUCCESS] FastQC completed for clean file ${c_filename}"
    else
        echo "     [ERROR] FastQC failed for clean file ${c_filename}. Check log: ${LOG_FILE}" >&2
        exit 1
    fi
done

# 6. Final Summary Generation
echo "[4/4] Generating Fastp Filtering Summary..."
echo ""
echo "=================================================="
echo " Fastp Filtering & QC Summary"
echo "=================================================="
echo " Clean Files Output Dir : ${CLEAN_DIR}"
echo " FastQC Clean Output Dir: ${FASTQC_CLEAN_DIR}"
echo " Clean Locations Log    : ${CLEAN_LOCATION_FILE}"
echo " Execution Log          : ${LOG_FILE}"
echo " Status                 : FASTP_FILTERING PASSED"
echo "=================================================="
echo "Quality filtering and clean data quality control completed successfully."
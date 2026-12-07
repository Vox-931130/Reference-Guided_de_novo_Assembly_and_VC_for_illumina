#!/usr/bin/env bash

# ==============================================================================
# Script Name: post_processing.sh
# Description: Production-grade V3.4 RC post-processing pipeline.
#              Logic: Normalization -> Indexing -> Identity Validation.
#              Error Handling: Strict propagation via separate assignment.
# ==============================================================================

set -euo pipefail
IFS=$'\n\t'

# --- Global Constants ---
readonly SCRIPT_VERSION="3.4.0-RC"
readonly BLUE='\033[0;34m'
readonly GREEN='\033[0;32m'
readonly RED='\033[0;31m'
readonly NC='\033[0m'

# --- Default Parameters ---
INPUT_FASTA=""
INPUT_BAM=""
INPUT_VCF=""
OUTPUT_DIR=""
MIN_DEPTH_THRESHOLD=10
MIN_QUAL_THRESHOLD=30
THREADS=$(nproc)

# --- Utilities ---
log_info() { echo -e "${BLUE}[INFO]${NC} $1"; }
log_success() { echo -e "${GREEN}[SUCCESS]${NC} $1"; }
log_error() { echo -e "${RED}[ERROR]${NC} $1" >&2; exit 1; }

usage() { echo "Usage: $0 -i <fasta> -b <bam> -v <vcf> -o <outdir> [-d depth] [-q qual] [-t threads]"; exit 1; }

# --- Parse Arguments ---
while getopts ":i:b:v:o:d:q:t:h" opt; do
    case ${opt} in
        i) INPUT_FASTA="${OPTARG}" ;;
        b) INPUT_BAM="${OPTARG}" ;;
        v) INPUT_VCF="${OPTARG}" ;;
        o) OUTPUT_DIR="${OPTARG}" ;;
        d) MIN_DEPTH_THRESHOLD="${OPTARG}" ;;
        q) MIN_QUAL_THRESHOLD="${OPTARG}" ;;
        t) THREADS="${OPTARG}" ;;
        h) usage ;;
        *) usage ;;
    esac
done

# --- 1. Validation Logic ---
if [[ -z "${INPUT_FASTA}" || -z "${INPUT_BAM}" || -z "${INPUT_VCF}" || -z "${OUTPUT_DIR}" ]]; then
    log_error "Missing mandatory arguments."
fi

[[ "${THREADS}" =~ ^[1-9][0-9]*$ ]] || log_error "Invalid thread count (must be >= 1)."
[[ "${MIN_DEPTH_THRESHOLD}" =~ ^[0-9]+$ ]] || log_error "Invalid depth threshold."
[[ "${MIN_QUAL_THRESHOLD}" =~ ^[0-9]+$ ]] || log_error "Invalid quality threshold."

[[ -f "${INPUT_FASTA}" ]] && [[ -f "${INPUT_BAM}" ]] && [[ -f "${INPUT_VCF}" ]] || log_error "Input files missing."
mkdir -p "${OUTPUT_DIR}/qc" "${OUTPUT_DIR}/variants"

# --- 2. Identity Validation Module ---
validate_identity() {
    local fa_ids
    local bam_ids
    local vcf_ids

    fa_ids=$(awk '/^>/{sub(/^>/,"",$1); print $1}' "${1}" | sort -u)
    bam_ids=$(samtools idxstats "${2}" | cut -f1 | grep -v '^\*' | sort -u)
    vcf_ids=$(bcftools query -f '%CHROM\n' "${3}" | sort -u)

    if [[ "$fa_ids" != "$bam_ids" ]]; then
        log_error "Identity mismatch: FASTA and BAM Contig IDs must be exactly equal."
    fi

    while IFS= read -r chrom; do
        [[ -z "$chrom" ]] && continue
        if ! echo "$fa_ids" | grep -qFx "$chrom"; then
            log_error "Identity mismatch: VCF contains Contig ID '$chrom' not present in FASTA/BAM."
        fi
    done <<< "$vcf_ids"
    
    log_success "Identity validation passed (FASTA == BAM, VCF ⊆ FASTA)."
}

# --- 3. Processing Pipeline ---
main() {
    log_info "Starting Post-Processing (v${SCRIPT_VERSION})"
    
    local base_name
    base_name=$(basename "${INPUT_FASTA%.*}")
    
    local final_fasta="${OUTPUT_DIR}/${base_name}.polished.fa"
    local filtered_vcf="${OUTPUT_DIR}/variants/${base_name}.filtered.vcf.gz"

    # Standardization -> Indexing -> Validation
    awk '/^>/{print $1; next} {print}' "${INPUT_FASTA}" > "${final_fasta}"
    samtools faidx "${final_fasta}"
    samtools index -@ "${THREADS}" "${INPUT_BAM}"
    validate_identity "${final_fasta}" "${INPUT_BAM}" "${INPUT_VCF}"

    # Depth & Coverage Metrics
    local depth_stats="${OUTPUT_DIR}/qc/${base_name}.depth_stats.txt"
    samtools depth -aa "${INPUT_BAM}" > "${depth_stats}"
    
    local qc_report="${OUTPUT_DIR}/qc/${base_name}.qc_summary.txt"
    awk -v min_d="${MIN_DEPTH_THRESHOLD}" '
    BEGIN { total=0; covered=0; sum_depth=0; }
    { total++; sum_depth += $3; if ($3 >= min_d) covered++; }
    END {
        printf "Total_Length: %d\nAverage_Depth: %.2f\nBreadth_At_Depth_%d_Pct: %.2f%%\n", 
               total, (total>0 ? sum_depth/total : 0), min_d, (total>0 ? (covered/total)*100 : 0);
    }' "${depth_stats}" > "${qc_report}"

    # VCF Filtering & Indexing
    bcftools view -i "QUAL >= ${MIN_QUAL_THRESHOLD}" -Oz -o "${filtered_vcf}" "${INPUT_VCF}"
    bcftools index -t "${filtered_vcf}"
    
    echo "--- QC Report ---" > "${OUTPUT_DIR}/Manifest.log"
    cat "${qc_report}" >> "${OUTPUT_DIR}/Manifest.log"
    log_success "Pipeline completed."
}

main "$@"
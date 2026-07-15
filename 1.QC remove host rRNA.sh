#!/bin/bash 
# Script Description: Quality control, rRNA depletion, and host sequence filtering for NGS data
# Version 1.2, added --rrna feature

usage() {
    echo "Usage: $0 [--host <host_type>] [--rrna] <path_file> <sample_list_file>"
    exit 1
}

# ---------- PATH CONFIGURATION ----------
declare -A HOST_INDEX=(
    [sheep]="/mnt/data/database/bowtie/sheep/sheepgenome"
    [goat]="/mnt/data/database/bowtie/goat/goatgenome"
    [cattle]="/mnt/data/database/bowtie/cattle/cattlegenome"
)
SSU_INDEX="/mnt/data/database/bowtie/SSU/SSU"
LSU_INDEX="/mnt/data/database/bowtie/LSU/LSU"

# Initialize variables
HOST=""
REMOVE_RRNA=false
INPUT_FILE=""
SAMPLE_LIST=""

# Enhanced argument parsing
while [[ $# -gt 0 ]]; do
    case "$1" in
        --host)
            # Host type validation
            if [[ ! " sheep goat cattle " =~ " $2 " ]]; then
                echo "Error: Invalid host type '$2'. Available options: sheep/goat/cattle"
                exit 1
            fi
            HOST="$2"
            shift 2 ;;
        --rrna)
            REMOVE_RRNA=true
            shift ;;
        --help)
            usage ;;
        -*)
            echo "Error: Unknown option $1"
            usage ;;
        *)
            # Positional arguments processing
            if [[ -z $INPUT_FILE ]]; then
                INPUT_FILE="$1"
            elif [[ -z $SAMPLE_LIST ]]; then
                SAMPLE_LIST="$1"
            else
                echo "Error: Superfluous argument $1"
                usage
            fi
            shift ;;
    esac
done

# Validate required arguments
if [[ -z $INPUT_FILE || -z $SAMPLE_LIST ]]; then
    echo "Error: Missing required arguments!"
    usage
fi

# Read and validate input directory
INPUT_DIR=$(cat "$INPUT_FILE")
if [[ ! -d $INPUT_DIR ]]; then
    echo "Error: Directory $INPUT_DIR specified in the path file does not exist."
    exit 1
fi

# Validate host index
if [[ -n $HOST ]]; then
    INDEX="${HOST_INDEX[$HOST]}"
    if [[ ! -f "${INDEX}.1.bt2" ]]; then
        echo "Error: Host index file ${INDEX}.1.bt2 does not exist."
        exit 1
    fi
fi

# ---------- DIRECTORY CREATION OPTIMIZATION ----------
CLEAN_DIR=$(dirname "$INPUT_DIR")/cleandata
mkdir -p "$CLEAN_DIR" || { echo "Error: Failed to create directory $CLEAN_DIR"; exit 1; }

# ---------- SAMPLE PROCESSING PIPELINE ----------
process_sample() {
    local sample=$1
    local raw_1="${INPUT_DIR}/${sample}_raw_1.fq.gz"
    local raw_2="${INPUT_DIR}/${sample}_raw_2.fq.gz"
    local clip_1="${CLEAN_DIR}/${sample}.clip.1.fq.gz"
    local clip_2="${CLEAN_DIR}/${sample}.clip.2.fq.gz"
    
    # Step 1: Quality Control (using fastp default parameters)
    echo "[$(date)] Processing sample $sample: Running quality control..."
    fastp -i "$raw_1" -I "$raw_2" -o "$clip_1" -O "$clip_2" -j /dev/null -h /dev/null || {
        echo "Error: fastp execution failed!"
        exit 1
    }

    # Step 2: Host Depletion
    if [[ -n $HOST ]]; then
        echo "[$(date)] Depleting host ($HOST) sequences..."
        bowtie2 -p 192 -x "$INDEX" --quiet \
            -1 "$clip_1" -2 "$clip_2" \
            --un-conc-gz "${CLEAN_DIR}/${sample}.clean.fq.gz" \
            --al-conc-gz "${CLEAN_DIR}/${sample}.host.fq.gz" \
            -S /dev/null > "${CLEAN_DIR}/${sample}.bowtie2.log" || exit 1
        mv "${CLEAN_DIR}/${sample}.clean.fq.1.gz" "$clip_1"
        mv "${CLEAN_DIR}/${sample}.clean.fq.2.gz" "$clip_2"
    fi
    
    # Step 3: rRNA Depletion
    if $REMOVE_RRNA; then
        echo "[$(date)] Depleting rRNA sequences (SSU+LSU)..."

        # SSU filtering
        bowtie2 -p 192 -x "$SSU_INDEX" --quiet \
            -1 "$clip_1" -2 "$clip_2" \
            --un-conc-gz "${CLEAN_DIR}/${sample}.clean.fq.gz" \
            --al-conc-gz "${CLEAN_DIR}/${sample}.SSU.fq.gz" \
            -S /dev/null > "${CLEAN_DIR}/${sample}.SSU.log" || exit 1
        mv "${CLEAN_DIR}/${sample}.clean.fq.1.gz" "$clip_1"
        mv "${CLEAN_DIR}/${sample}.clean.fq.2.gz" "$clip_2"
        
        # LSU filtering
        bowtie2 -p 192 -x "$LSU_INDEX" --quiet \
             -1 "$clip_1" -2 "$clip_2" \
            --un-conc-gz "${CLEAN_DIR}/${sample}.clean.fq.gz" \
            --al-conc-gz "${CLEAN_DIR}/${sample}.LSU.fq.gz" \
            -S /dev/null > "${CLEAN_DIR}/${sample}.LSU.log" || exit 1
        mv "${CLEAN_DIR}/${sample}.clean.fq.1.gz" "$clip_1"
        mv "${CLEAN_DIR}/${sample}.clean.fq.2.gz" "$clip_2"
    fi
}

# Iterate through sample list
while IFS= read -r sample; do
    [[ -z $sample ]] && continue  # Skip empty lines
    process_sample "$sample"
done < "$SAMPLE_LIST"

# Organize outputs into subdirectories
mkdir -p ${CLEAN_DIR}/host ${CLEAN_DIR}/rRNA ${CLEAN_DIR}/log
mv ${CLEAN_DIR}/*host\.fq* ${CLEAN_DIR}/host/ 2>/dev/null
mv ${CLEAN_DIR}/*SU\.fq* ${CLEAN_DIR}/rRNA/ 2>/dev/null
mv ${CLEAN_DIR}/*log ${CLEAN_DIR}/log/ 2>/dev/null

echo "[$(date)] Processing complete! Results are saved in: $CLEAN_DIR"

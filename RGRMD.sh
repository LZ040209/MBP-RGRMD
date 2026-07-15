#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Database Update + CheckM2 QC + dRep Dereplication + GTDB Taxonomy + GEM Indexing
#   - Prokaryotes: Dual dRep dereplication (99% / 95% ANI) + GTDB-Tk profiling.
#   - Indexing: Combines prokaryotic MAGs at selected ANI level (95/99%) with 
#               eukaryotic genomes to build a unified GEM index.
# ==============================================================================

# ---------------- PARAMETERS & DEFAULTS ----------------
BASE_DIR="/mnt/project/zsd/pipeline"    # Main working directory (can be modified via -b)
DB_DIR="/mnt/data/database"             # Root directory for databases (CheckM2/GTDB/GEM)
THREADS=192                             # Default CPU threads (can be modified via -t)

# Whether to perform 99% ANI dereplication on eukaryotic MAGs (0=No, 1=Yes; toggle via -E)
EUK_ANI_DEDUP=0

# ANI threshold for prokaryotes used in GEM indexing: 95 or 99 (default: 95)
ANI_LEVEL=95

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

Workflow Description:
  1) Integrate new MAGs from 'new_MAGs'/'new_Eukaryote' into 'all_MAGs'/'Eukaryote'.
  2) Run CheckM2 quality control on all prokaryotic MAGs and filter for high-quality ones.
  3) Perform prokaryotic dereplication at both 99% and 95% ANI using dRep.
  4) Run GTDB-Tk taxonomic classification on both 99% and 95% dereplicated prokaryotic sets.
  5) (Optional) Run dRep at 99% ANI to dereplicate eukaryotic MAGs (controlled by -E).
  6) Build a unified GEM index using the prokaryotic genomes at the selected ANI level 
     and eukaryotic genomes (either raw or dereplicated):
       -a 95 -> Uses drep95 + Eukaryotes to generate 'ref95.gem'
       -a 99 -> Uses drep99 + Eukaryotes to generate 'ref99.gem'

Available Options:
  -b  BASE_DIR    Main working directory (default: ${BASE_DIR})
                  Expected directory structure:
                    \$BASE_DIR/all_MAGs
                    \$BASE_DIR/new_MAGs
                    \$BASE_DIR/checkm
                    \$BASE_DIR/Eukaryote
                    \$BASE_DIR/new_Eukaryote
  -D  DB_DIR      Database root directory (default: ${DB_DIR})
                  Must contain:
                    \$DB_DIR/CheckM2_database
                    \$DB_DIR/gtdb/release220/
                    \$DB_DIR/refmag/  (Output directory for GEM indices)
  -t  THREADS     Number of threads to use (default: ${THREADS})
  -E              Perform 99% ANI dereplication on eukaryotic MAGs using dRep
                  prior to combining them with prokaryotic genomes for GEM indexing.
  -a  ANI_LEVEL   Prokaryotic ANI level for indexing. Options: {95, 99} (default: 95).
                    -a 95 -> Builds 'ref95.gem' using drep95 and eukaryotes.
                    -a 99 -> Builds 'ref99.gem' using drep99 and eukaryotes.
  -h              Show this help message and exit.

Examples:
  1) Run default pipeline to construct a 95% ANI index (ref95.gem):
       $(basename "$0")

  2) Run with 128 threads, enabling 99% eukaryotic dereplication, for a 95% index:
       $(basename "$0") -t 128 -E -a 95

  3) Run to construct a 99% ANI index with eukaryotic dereplication enabled:
       $(basename "$0") -a 99 -E

Notes:
  - Prokaryotic dRep output directories:
      \$BASE_DIR/drep99, \$BASE_DIR/drep95
  - Eukaryotic dRep output directory (active only with -E):
      \$BASE_DIR/drepEuk99
  - GEM index output location:
      \$DB_DIR/refmag/ref95.gem OR \$DB_DIR/refmag/ref99.gem
EOF
    exit 0
}

# ---------------- COMMAND-LINE ARGUMENT PARSING ----------------
while getopts ":b:D:t:Ea:h" opt; do
    case "$opt" in
        b) BASE_DIR="$OPTARG" ;;
        D) DB_DIR="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        E) EUK_ANI_DEDUP=1 ;;
        a) ANI_LEVEL="$OPTARG" ;;
        h) usage ;;
        \?) echo "[ERROR] Invalid option: -$OPTARG" >&2; usage ;;
        :)  echo "[ERROR] Option -$OPTARG requires an argument." >&2; usage ;;
    esac
done

# Validate ANI level parameter
if [[ "$ANI_LEVEL" != "95" && "$ANI_LEVEL" != "99" ]]; then
    echo "[ERROR] -a ANI_LEVEL must be 95 or 99, received: $ANI_LEVEL" >&2
    exit 1
fi

# ---------------- PATH DEFINITIONS ----------------
ALL_MAG_DIR="${BASE_DIR}/all_MAGs"
NEW_MAG_DIR="${BASE_DIR}/new_MAGs"
CHECKM_DIR="${BASE_DIR}/checkm"
CHECKM_NEW_DIR="${BASE_DIR}/checkm_new"
EUK_DIR="${BASE_DIR}/Eukaryote"
NEW_EUK_DIR="${BASE_DIR}/new_Eukaryote"
REFMAG_DIR="${DB_DIR}/refmag2"

DATE_SUFFIX="$(date +%Y%m%d)"

mkdir -p "${ALL_MAG_DIR}" "${NEW_MAG_DIR}" "${CHECKM_DIR}" \
         "${EUK_DIR}" "${NEW_EUK_DIR}" "${REFMAG_DIR}"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

log "Configuration Parameters:"
log "  BASE_DIR       = ${BASE_DIR}"
log "  DB_DIR         = ${DB_DIR}"
log "  THREADS        = ${THREADS}"
log "  EUK_ANI_DEDUP  = ${EUK_ANI_DEDUP} (1=Eukaryotes dereplicated at 99% ANI)"
log "  ANI_LEVEL      = ${ANI_LEVEL} (Selected prokaryotic threshold for GEM index)"
echo

# ===== Helper Utility Functions =====
# Appends and formats FASTA headers to '>FileName|OriginalHeader' format.
# Splices any single scaffold/chromosome sequence exceeding 30,000,000 bp 
# into smaller chunks to circumvent the 32Mb length limitation of the GEM mapper.
reheader_and_append() {
  local in_fa="$1"
  local out_fa="$2"
  local prefix
  prefix="$(basename "$in_fa")"
  awk -v prefix="$prefix" -v maxlen=30000000 '
    BEGIN{hdr=""; seq=""}
    function flush_chunk(id, chunk, part,    i, L, line) {
      if (chunk == "") return
      printf(">%s|%s_part%d\n", prefix, id, part) >> out
      L = length(chunk)
      for (i=1; i<=L; i+=60) {
        line = substr(chunk, i, 60)
        print line >> out
      }
    }
    function flush_seq(id, s,    L, part, start, end, i, line) {
      if (s == "") return
      L = length(s)
      if (L <= maxlen) {
        printf(">%s|%s\n", prefix, id) >> out
        for (i=1; i<=L; i+=60) {
          line = substr(s, i, 60)
          print line >> out
        }
      } else {
        part = 1
        for (start=1; start<=L; start+=maxlen) {
          end = start + maxlen - 1
          if (end > L) end = L
          flush_chunk(id, substr(s, start, end-start+1), part)
          part++
        }
      }
    }
    BEGINFILE{ out="'"$out_fa"'" }
    /^>/ {
      if (hdr != "") { flush_seq(hdr, seq) }
      hdr = substr($0,2); seq=""
      next
    }
    { gsub(/\r/,""); seq = seq $0 }
    END { if (hdr != "") { flush_seq(hdr, seq) } }
  ' "$in_fa"
}

# ===== Step 1. Detect New Prokaryotic MAGs =====
log "Step 1. Inspecting for new prokaryotic MAG files..."
shopt -s nullglob
NEW_FILES=( "${NEW_MAG_DIR}"/*.fa )
if [ ${#NEW_FILES[@]} -eq 0 ]; then
  log "No new prokaryotic MAGs detected."
else
  log "Detected ${#NEW_FILES[@]} new prokaryotic MAGs."
  # Step 2. Move and Rename New MAGs
  log "Step 2. Integrating and appending date suffixes to new MAGs..."
  for file in "${NEW_FILES[@]}"; do
    base="$(basename "$file" .fa)"
    new_name="${base}_${DATE_SUFFIX}.fa"
    # Resolve duplicate names by appending a timestamp
    if [ -f "${ALL_MAG_DIR}/${new_name}" ]; then
      new_name="${base}_${DATE_SUFFIX}_$(date +%H%M%S).fa"
    fi
    mv -f "$file" "${ALL_MAG_DIR}/${new_name}"
    log "Integrated: $file -> ${ALL_MAG_DIR}/${new_name}"
  done
fi

# ===== Step 3. CheckM2 Quality Control =====
log "Step 3. Running CheckM2 quality assessment..."
export CHECKM2DB="${DB_DIR}/CheckM2_database/uniref100.KO.1.dmnd"
mkdir -p "${CHECKM_NEW_DIR}"

if compgen -G "${ALL_MAG_DIR}/*.fa" > /dev/null; then
  conda run -n checkm2 checkm2 predict \
    --threads "${THREADS}" \
    --input "${ALL_MAG_DIR}/" \
    --output-directory "${CHECKM_NEW_DIR}" \
    -x fa --force
else
  log "No FASTA files found in ALL_MAG_DIR. Skipping CheckM2 execution."
fi

# ===== Step 4. Filter High-Quality MAGs =====
log "Step 4. Filtering for high-quality MAGs..."
input_file_new="${CHECKM_NEW_DIR}/quality_report.tsv"
output_file_new="${CHECKM_NEW_DIR}/newlist_new"
if [ -f "${input_file_new}" ]; then
  # Sift MAGs with Completeness >= 80% and Contamination <= 10%
  awk 'BEGIN{FS="\t"} NR==1{next} {if($2>=80 && $3<=10) print $1}' "${input_file_new}" > "${output_file_new}"
  HQ_COUNT=$(wc -l < "${output_file_new}" || echo 0)
  log "Number of high-quality MAGs identified: ${HQ_COUNT}"
else
  log "Warning: Quality report ${input_file_new} not found. Creating an empty filter list."
  : > "${output_file_new}"
fi

# ===== Step 5. Copy Filtered Genomes =====
log "Step 5. Copying filtered high-quality genomes..."
mkdir -p "${CHECKM_DIR}/combined_filteredfa"
if [ -s "${output_file_new}" ]; then
  while IFS= read -r line; do
    src="${ALL_MAG_DIR}/${line}.fa"
    dst="${CHECKM_DIR}/combined_filteredfa/${line}.fa"
    if [ -f "$src" ]; then
      cp -f "$src" "$dst"
    else
      log "Warning: ${line}.fa not found in ${ALL_MAG_DIR}" >&2
    fi
  done < "${output_file_new}"
else
  log "Filtered genome list is empty. Skipping file copying."
fi

# ===== Step 6. dRep Dereplication (Prokaryotes) =====
log "Step 6. Executing dRep dereplication on prokaryotic genomes..."
for ANI in 99 95; do
  DREP_OUT="${BASE_DIR}/drep${ANI}"
  mkdir -p "${DREP_OUT}"
  GENOME_LIST="${CHECKM_DIR}/combined_filteredfa/genome_list_${ANI}.txt"
  find "${CHECKM_DIR}/combined_filteredfa" -type f -name "*.fa" > "${GENOME_LIST}"

  if [ ! -s "${GENOME_LIST}" ]; then
    log "Genome file list is empty. Skipping dRep ${ANI}%."
    continue
  fi

  log "Running dRep dereplication at ${ANI}% ANI..."
  dRep dereplicate "${DREP_OUT}" \
    --genomes "${GENOME_LIST}" \
    -p "${THREADS}" \
    --ignoreGenomeQuality \
    -sa 0.${ANI} || true
done

# ===== Step 7. GTDB-Tk Classification (Prokaryotes) =====
log "Step 7. Running GTDB-Tk taxonomic assignment (Prokaryotes)..."
export GTDBTK_DATA_PATH="${DB_DIR}/gtdb/release220/"
for ANI in 99 95; do
  DREP_DIR="${BASE_DIR}/drep${ANI}/dereplicated_genomes"
  if compgen -G "${DREP_DIR}/*.fa" > /dev/null; then
    log "Assigning taxonomy for dRep ${ANI}% genomes..."
    gtdbtk classify_wf \
      --skip_ani_screen \
      --genome_dir "${DREP_DIR}" \
      --out_dir "${BASE_DIR}/gtdb${ANI}" \
      -x fa --cpus "${THREADS}"
  else
    log "No genomes found in ${DREP_DIR}/*.fa. Skipping GTDB-Tk ${ANI}% processing."
  fi
done

# ===== Step 8. Organize CheckM2 Outputs =====
log "Step 8. Updating CheckM2-related database records..."
mkdir -p "${CHECKM_DIR}/diamond_output" "${CHECKM_DIR}/protein_files"

if [ -d "${CHECKM_NEW_DIR}/diamond_output" ]; then
  shopt -s nullglob
  for file in "${CHECKM_NEW_DIR}/diamond_output"/*; do
    base="$(basename "$file")"
    if [[ -f "${CHECKM_DIR}/diamond_output/$base" ]]; then
      mv -f "$file" "${CHECKM_DIR}/diamond_output/${base%.*}_new.${base##*.}"
    else
      mv -f "$file" "${CHECKM_DIR}/diamond_output/"
    fi
  done
fi

if [ -d "${CHECKM_NEW_DIR}/protein_files" ]; then
  shopt -s nullglob
  mv -f "${CHECKM_NEW_DIR}/protein_files"/* "${CHECKM_DIR}/protein_files/" 2>/dev/null || true
fi

[ -f "${CHECKM_NEW_DIR}/quality_report.tsv" ] && cp -f "${CHECKM_NEW_DIR}/quality_report.tsv" "${CHECKM_DIR}/quality_report.tsv"
[ -f "${CHECKM_NEW_DIR}/newlist_new" ] && cp -f "${CHECKM_NEW_DIR}/newlist_new" "${CHECKM_DIR}/newlist"

rm -rf "${CHECKM_NEW_DIR}" || true
log "Database records successfully updated and merged."

# ===== Step 9. Eukaryotic MAG Update =====
log "Step 9. Checking and updating eukaryotic genomes..."
if compgen -G "${NEW_EUK_DIR}/*.fa" > /dev/null; then
  for file in "${NEW_EUK_DIR}"/*.fa; do
    base="$(basename "$file" .fa)"
    new_name="${base}_${DATE_SUFFIX}.fa"
    if [ -f "${EUK_DIR}/${new_name}" ]; then
      new_name="${base}_${DATE_SUFFIX}_$(date +%H%M%S).fa"
    fi
    mv -f "$file" "${EUK_DIR}/${new_name}"
    log "Integrated Eukaryotic MAG: $file -> ${EUK_DIR}/${new_name}"
  done
else
  log "No new eukaryotic MAGs detected."
fi

# ===== Step 9b. Eukaryotic Dereplication (Optional, controlled by -E) =====
EUK_SRC_DIR="${EUK_DIR}"
if [ "${EUK_ANI_DEDUP}" -eq 1 ]; then
  log "Step 9b. Performing dRep 99% ANI dereplication on eukaryotic genomes..."
  if compgen -G "${EUK_DIR}/*.fa" > /dev/null; then
    EUK_DREP_OUT="${BASE_DIR}/drepEuk99"
    mkdir -p "${EUK_DREP_OUT}"
    EUK_GENOME_LIST="${EUK_DREP_OUT}/euk_genome_list_99.txt"
    find "${EUK_DIR}" -type f -name "*.fa" > "${EUK_GENOME_LIST}"

    if [ -s "${EUK_GENOME_LIST}" ]; then
      dRep dereplicate "${EUK_DREP_OUT}" \
        --genomes "${EUK_GENOME_LIST}" \
        -p "${THREADS}" \
        --ignoreGenomeQuality \
        -sa 0.99 || true

      if compgen -G "${EUK_DREP_OUT}/dereplicated_genomes/*.fa" > /dev/null; then
        EUK_SRC_DIR="${EUK_DREP_OUT}/dereplicated_genomes"
        log "Eukaryotic dereplication complete. Using ${EUK_SRC_DIR} for GEM index building."
      else
        log "Warning: dRep did not yield files in 'dereplicated_genomes'. Reverting to raw directory: ${EUK_DIR}"
        EUK_SRC_DIR="${EUK_DIR}"
      fi
    else
      log "Eukaryotic genome list file is empty. Skipping dereplication."
      EUK_SRC_DIR="${EUK_DIR}"
    fi
  else
    log "No FASTA files found in ${EUK_DIR}. Skipping eukaryotic dereplication."
    EUK_SRC_DIR="${EUK_DIR}"
  fi
else
  log "Eukaryotic dereplication (-E) not requested. Directing raw ${EUK_DIR} to index building."
fi

# ===== Step 10. Build GEM Index (Target Prokaryotic ANI + Eukaryotic Set) =====
log "Step 10. Generating unified GEM index (Selected Prokaryotic ANI = ${ANI_LEVEL}%)..."

ANI="${ANI_LEVEL}"
REF_DIR="${BASE_DIR}/ref${ANI}"
TMP_DIR="${BASE_DIR}/tmp_ref${ANI}_${DATE_SUFFIX}"
MERGED_FA="${REF_DIR}/ref${ANI}.nr.fa"
mkdir -p "${REF_DIR}" "${TMP_DIR}"

# Stage prokaryotic genomes
if compgen -G "${BASE_DIR}/drep${ANI}/dereplicated_genomes/*.fa" > /dev/null; then
  cp -f "${BASE_DIR}/drep${ANI}/dereplicated_genomes/"*.fa "${TMP_DIR}/"
else
  log "Warning: No prokaryotic genomes found for drep${ANI}. Creating index with remaining available sequences."
fi

# Stage eukaryotic genomes (either raw or dereplicated)
if compgen -G "${EUK_SRC_DIR}/*.fa" > /dev/null; then
  cp -f "${EUK_SRC_DIR}/"*.fa "${TMP_DIR}/"
fi

# Merge, reheader, and chunk long scaffolds
: > "${MERGED_FA}"
shopt -s nullglob
for f in "${TMP_DIR}"/*.fa; do
  log "Merging and formatting reference: $(basename "$f")"
  reheader_and_append "$f" "${MERGED_FA}"
done

# Build the GEM mapper index
mkdir -p "${REFMAG_DIR}"
log "Running gem-indexer on consolidated database..."
gem-indexer -i "${MERGED_FA}" -o "${REFMAG_DIR}/ref${ANI}" -t "${THREADS}"
log "[DONE] GEM ${ANI}% index successfully generated: ${REFMAG_DIR}/ref${ANI}.gem"

# Clean up temporary staging directory
rm -rf "${TMP_DIR}"

log "All pipeline stages executed successfully."

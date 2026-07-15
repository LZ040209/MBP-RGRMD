#!/usr/bin/env bash
set -euo pipefail

########################################
# DEFAULT PARAMETERS (Overridable via command-line arguments)
########################################

INPUT_DIR=""
OUTPUT_DIR=""
NUM_DATASETS=1        # Number of simulated datasets
DEPTH=50              # Target sequencing depth (calculated post-clipping)
READ_LENGTH=150       # Sequencing read length

# Base name for output files (e.g., data -> data1.clip.1.fq[.gz])
BASENAME="dataset"

# Toggle gzip compression (1: Compress to .gz; 0: No compression)
COMPRESS=1

# Within each MAG:
# 1) Randomly select a custom percentage range of contigs
MIN_CONTIG_FRAC=20    # Minimum percentage of contigs to select
MAX_CONTIG_FRAC=80    # Maximum percentage of contigs to select

# 2) For each selected contig, randomly clip a continuous sub-segment
MIN_FRAG_FRAC=20      # Sub-segment must span at least 20% of the contig
MAX_FRAG_FRAC=80      # Sub-segment must span at most 80% of the contig

# wgsim simulation error parameters
ERROR_RATE=0.01       # -e sequencing error rate
MUTATION_RATE=0.001   # -r mutation rate
INDEL_FRACTION=0.15   # -R fraction of indels
INDEL_EXTEND=0.25     # -X probability of indel extension

########################################
# HELP MENU / USAGE
########################################
usage() {
    cat <<EOF
Usage: $(basename "$0") -i <input_dir> -o <output_dir> [options]

Description:
  For each .fa (MAG/contig file) in <input_dir>, this script will:
    - Randomly select a custom proportion of contigs within each MAG.
    - Randomly extract a continuous sub-fragment of a random length proportion from each selected contig.
    - Generate simulated paired-end metagenomic reads from the clipped sequences using wgsim.

Outputs:
  The following files will be generated in <output_dir>:
    <basename>1.clip.1.fq[.gz]
    <basename>1.clip.2.fq[.gz]
    <basename>1_abundance.log
    ...
    relative_abundance_table.csv   # Relative abundance matrix (%) of MAGs across all datasets

Required Arguments:
  -i  Input directory containing *.fa files (each representing one MAG)
  -o  Output directory (will be created automatically if it does not exist)

Optional Arguments:
  -n  Number of datasets to simulate (default: ${NUM_DATASETS})
  -d  Target sequencing depth (X) (default: ${DEPTH})
  -l  Read length (default: ${READ_LENGTH})
  -c  Minimum contig selection fraction (percentage) (default: ${MIN_CONTIG_FRAC})
  -C  Maximum contig selection fraction (percentage) (default: ${MAX_CONTIG_FRAC})
  -p  Minimum fragment length fraction (percentage) (default: ${MIN_FRAG_FRAC})
  -P  Maximum fragment length fraction (percentage) (default: ${MAX_FRAG_FRAC})
  -b  Base name for output files (default: ${BASENAME})
      E.g., -b data -> data1.clip.1.fq(.gz), data2.clip.1.fq(.gz) ...
  -u  Disable gzip compression (outputs plain .fq instead of .fq.gz)

  -h  Show this help message and exit

Examples:
  Generate compressed reads (data1.clip.1.fq.gz / data1.clip.2.fq.gz):
    $(basename "$0") -i /mnt/project/zsd/test_contigs/rawdata1 \\
                     -o /mnt/project/zsd/test_contigs/sim1 \\
                     -b data -n 3 -d 50 -l 150

  Generate uncompressed reads (data1.clip.1.fq / data1.clip.2.fq):
    $(basename "$0") -i /mnt/project/zsd/test_contigs/rawdata1 \\
                     -o /mnt/project/zsd/test_contigs/sim1 \\
                     -b data -n 3 -d 50 -l 150 -u
EOF
    exit 1
}

########################################
# COMMAND-LINE ARGUMENT PARSING
########################################
while getopts ":i:o:n:d:l:c:C:p:P:b:uh" opt; do
    case "$opt" in
        i) INPUT_DIR="$OPTARG" ;;
        o) OUTPUT_DIR="$OPTARG" ;;
        n) NUM_DATASETS="$OPTARG" ;;
        d) DEPTH="$OPTARG" ;;
        l) READ_LENGTH="$OPTARG" ;;
        c) MIN_CONTIG_FRAC="$OPTARG" ;;
        C) MAX_CONTIG_FRAC="$OPTARG" ;;
        p) MIN_FRAG_FRAC="$OPTARG" ;;
        P) MAX_FRAG_FRAC="$OPTARG" ;;
        b) BASENAME="$OPTARG" ;;
        u) COMPRESS=0 ;;
        h) usage ;;
        \?) echo "[ERROR] Invalid option: -$OPTARG" >&2; usage ;;
        :)  echo "[ERROR] Option -$OPTARG requires an argument." >&2; usage ;;
    esac
done

if [[ -z "$INPUT_DIR" || -z "$OUTPUT_DIR" ]]; then
    echo "[ERROR] Both -i <input_dir> and -o <output_dir> are required parameters." >&2
    usage
fi

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "[ERROR] Input directory not found: $INPUT_DIR" >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

# Basic dependency validation
command -v python3 >/dev/null 2>&1 || { echo "[ERROR] python3 is required but not found in PATH"; exit 1; }
command -v wgsim   >/dev/null 2>&1 || { echo "[ERROR] wgsim is required but not found in PATH";   exit 1; }

########################################
# DETECT MAG FILES
########################################
shopt -s nullglob
mag_files=("$INPUT_DIR"/*.fa)
shopt -u nullglob

if [ ${#mag_files[@]} -eq 0 ]; then
  echo "[ERROR] No .fa files detected in $INPUT_DIR" >&2
  exit 1
fi

echo "[INFO] Detected ${#mag_files[@]} MAG files in $INPUT_DIR"
echo "[INFO] OUTPUT_DIR      = $OUTPUT_DIR"
echo "[INFO] NUM_DATASETS    = $NUM_DATASETS"
echo "[INFO] BASENAME        = $BASENAME"
echo "[INFO] COMPRESS        = $COMPRESS (1=gzip, 0=plain fq)"
echo "[INFO] DEPTH           = $DEPTH"
echo "[INFO] READ_LENGTH     = $READ_LENGTH"
echo "[INFO] MIN_CONTIG_FRAC = $MIN_CONTIG_FRAC"
echo "[INFO] MAX_CONTIG_FRAC = $MAX_CONTIG_FRAC"
echo "[INFO] MIN_FRAG_FRAC   = $MIN_FRAG_FRAC"
echo "[INFO] MAX_FRAG_FRAC   = $MAX_FRAG_FRAC"
echo

########################################
# GENERATE EMBEDDED PYTHON SCRIPT FOR CLIPPING
########################################

helper_script="$OUTPUT_DIR/random_subseq_from_fasta.py"

cat > "$helper_script" << 'PYCODE'
#!/usr/bin/env python3
import sys
import random
from textwrap import wrap

if len(sys.argv) != 8:
    print("Usage: random_subseq_from_fasta.py <input.fa> <output.fa> "
          "<min_contig_frac> <max_contig_frac> <min_frag_frac> <max_frag_frac> <read_length>",
          file=sys.stderr)
    sys.exit(1)

in_fasta = sys.argv[1]
out_fasta = sys.argv[2]
min_contig_frac = float(sys.argv[3])   # e.g. 20
max_contig_frac = float(sys.argv[4])   # e.g. 80
min_frag_frac   = float(sys.argv[5])   # e.g. 20
max_frag_frac   = float(sys.argv[6])   # e.g. 80
read_len        = int(sys.argv[7])

# Ensure sub-fragment length is at least >= 2 * read_length
MIN_LEN = max(2 * read_len, 100)

# Load all contigs
contigs = []
seq_id = None
seq_chunks = []

with open(in_fasta) as fin:
    for line in fin:
        line = line.rstrip()
        if not line:
            continue
        if line.startswith(">"):
            if seq_id is not None:
                contigs.append((seq_id, "".join(seq_chunks)))
            seq_id = line[1:].split()[0]
            seq_chunks = []
        else:
            seq_chunks.append(line)
    if seq_id is not None:
        contigs.append((seq_id, "".join(seq_chunks)))

n = len(contigs)
if n == 0:
    # No sequence found, output empty file and return
    open(out_fasta, "w").close()
    sys.exit(0)

# Randomly select a custom percentage of contigs
contig_pct = random.uniform(min_contig_frac, max_contig_frac)
num_pick = int(round(n * contig_pct / 100.0))
if num_pick < 1:
    num_pick = 1
if num_pick > n:
    num_pick = n

selected_indices = set(random.sample(range(n), num_pick))

with open(out_fasta, "w") as fout:
    for idx in selected_indices:
        cid, seq = contigs[idx]
        L = len(seq)
        if L <= 0:
            continue

        # Randomly choose a fragment size proportion for the current contig
        frag_pct = random.uniform(min_frag_frac, max_frag_frac)
        frag_len = int(L * frag_pct / 100.0)

        if frag_len < MIN_LEN:
            frag_len = MIN_LEN
        if frag_len > L:
            frag_len = L

        if frag_len <= 0:
            continue

        if L > frag_len:
            start = random.randint(0, L - frag_len)
        else:
            start = 0
        end = start + frag_len

        subseq = seq[start:end]
        # Append 1-based original coordinate boundaries to header
        fout.write(f">{cid}_sub_{start+1}_{end}\n")
        for chunk in wrap(subseq, 60):
            fout.write(chunk + "\n")

# Print logging to stderr for tracking
print(f"[INFO] {in_fasta}: picked {num_pick}/{n} contigs (~{contig_pct:.2f}%)",
      file=sys.stderr)
PYCODE

chmod +x "$helper_script"

########################################
# MAIN ITERATIVE DATASET GENERATION LOOP
########################################

for ((i=1; i<=NUM_DATASETS; i++)); do
    echo "====== Generating Dataset $i (Target Depth ≈ ${DEPTH}X) ======"

    base_name="${BASENAME}${i}"                      # E.g., dataset1
    output_prefix="$OUTPUT_DIR/${base_name}"

    tmp_read1="${output_prefix}.tmp.1.fq"
    tmp_read2="${output_prefix}.tmp.2.fq"

    if [[ "$COMPRESS" -eq 1 ]]; then
        output_read1="${output_prefix}.clip.1.fq.gz"
        output_read2="${output_prefix}.clip.2.fq.gz"
    else
        output_read1="${output_prefix}.clip.1.fq"
        output_read2="${output_prefix}.clip.2.fq"
    fi

    output_log="${output_prefix}.log"
    output_abundance="${output_prefix}_abundance.log"

    : > "$tmp_read1"
    : > "$tmp_read2"
    : > "$output_log"
    : > "$output_abundance"

    total_reads=0
    declare -A mag_read_counts

    for mag in "${mag_files[@]}"; do
        mag_name=$(basename "$mag" .fa)

        echo "  [${base_name}] Processing MAG: $mag_name" | tee -a "$output_log"

        temp_fasta="${output_prefix}_temp_${mag_name}.fasta"

        # Execute embedded Python script to extract random contigs & random continuous sub-fragments
        "$helper_script" "$mag" "$temp_fasta" \
            "$MIN_CONTIG_FRAC" "$MAX_CONTIG_FRAC" \
            "$MIN_FRAG_FRAC" "$MAX_FRAG_FRAC" \
            "$READ_LENGTH" >> "$output_log" 2>&1

        if [ ! -s "$temp_fasta" ]; then
            echo "    [WARN] MAG $mag_name generated no sub-fragments. Skipping." | tee -a "$output_log"
            rm -f "$temp_fasta"
            continue
        fi

        genome_size=$(awk '/^>/ {next} {sum += length($0)} END {print sum+0}' "$temp_fasta")
        if [ "$genome_size" -le 0 ]; then
            echo "    [WARN] Sub-fragment length for MAG $mag_name is zero. Skipping." | tee -a "$output_log"
            rm -f "$temp_fasta"
            continue
        fi

        # Calculate read output targets based on the processed post-clipping genome length
        reads_needed=$(( (genome_size * DEPTH) / (2 * READ_LENGTH) ))
        if [ "$reads_needed" -lt 1 ]; then
            reads_needed=1
        fi

        echo "    [DEBUG] genome_size=$genome_size bp, reads_needed=$reads_needed" >> "$output_log"

        temp_read1="${output_prefix}_temp_${mag_name}_1.fq"
        temp_read2="${output_prefix}_temp_${mag_name}_2.fq"

        wgsim -N "$reads_needed" -1 "$READ_LENGTH" -2 "$READ_LENGTH" \
            -e "$ERROR_RATE" -r "$MUTATION_RATE" -R "$INDEL_FRACTION" -X "$INDEL_EXTEND" \
            "$temp_fasta" "$temp_read1" "$temp_read2" >> "$output_log" 2>&1

        if [ -s "$temp_read1" ]; then
            cat "$temp_read1" >> "$tmp_read1"
            cat "$temp_read2" >> "$tmp_read2"
            read_count=$(($(wc -l < "$temp_read1") / 4))
        else
            read_count=0
        fi

        mag_read_counts["$mag_name"]=$read_count
        total_reads=$((total_reads + read_count))

        rm -f "$temp_fasta" "$temp_read1" "$temp_read2"
    done

    echo "[INFO] ${base_name} total_reads=$total_reads" | tee -a "$output_log"

    if [ "$total_reads" -eq 0 ]; then
        echo "[ERROR] ${base_name} total_reads=0. Something went wrong with the clipping logic or wgsim. Check $output_log." >&2
        exit 1
    fi

    # Write out calculated MAG abundances (percentage calculation based on read counts)
    for mag in "${mag_files[@]}"; do
        mag_name=$(basename "$mag" .fa)
        read_count=${mag_read_counts["$mag_name"]:-0}
        abundance=$(echo "scale=8; $read_count / $total_reads" | bc)
        echo "Reads $mag_name Depth $DEPTH Abundance $abundance%" >> "$output_abundance"
    done

    # Output reads based on selected compression toggle
    if [[ "$COMPRESS" -eq 1 ]]; then
        gzip -c "$tmp_read1" > "$output_read1"
        gzip -c "$tmp_read2" > "$output_read2"
        rm -f "$tmp_read1" "$tmp_read2"
    else
        mv "$tmp_read1" "$output_read1"
        mv "$tmp_read2" "$output_read2"
    fi

    unset mag_read_counts
done

########################################
# RELATIVE ABUNDANCE MATRIX CONSOLIDATION
########################################

output_table="$OUTPUT_DIR/relative_abundance_table.csv"
printf "MAG" > "$output_table"
for ((i=1; i<=NUM_DATASETS; i++)); do
    printf ",%s%d" "$BASENAME" "$i" >> "$output_table"
done
printf "\n" >> "$output_table"

for mag in "${mag_files[@]}"; do
    mag_name=$(basename "$mag" .fa)
    printf "%s" "$mag_name" >> "$output_table"

    for ((i=1; i<=NUM_DATASETS; i++)); do
        base_name="${BASENAME}${i}"
        file="$OUTPUT_DIR/${base_name}_abundance.log"
        abundance=$(awk -v m="$mag_name" '$2==m { sub(/%/, "", $6); print $6; exit }' "$file")
        
        # Ensure non-detected or empty targets default to 0
        if [[ -z "${abundance}" ]]; then
            abundance="0"
        fi
        
        printf ",%s" "$abundance" >> "$output_table"
    done

    printf "\n" >> "$output_table"
done

# Cleanup helper script
rm -f "$helper_script"

echo "[DONE] All simulations completed successfully. Consolidated tables saved in: $OUTPUT_DIR"

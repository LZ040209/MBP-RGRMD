#!/usr/bin/env bash

# Mapping-based pipeline: MAG-level abundance profiling and GTDB taxonomic annotation
set -euo pipefail

# Increase file descriptor limit to handle large-scale sorting
ulimit -n 100000

########################################
# DEFAULT PARAMETERS
########################################
REFINDEX="/mnt/data/database/refmag/ref95.gem"
GTDB_BAC="/mnt/project/zsd/pipeline/gtdb95/gtdbtk.bac120.summary.tsv"
GTDB_AR="/mnt/project/zsd/pipeline/gtdb95/gtdbtk.ar53.summary.tsv"
GTDB_PRO="/mnt/project/zsd/pipeline/Eukaryote/pro.tsv"

THREADS=64
RAWDIR=""
OUTDIR="$(pwd)"

usage() {
    cat <<EOF
Usage: $(basename "$0") -i <reads_dir> [-o <out_dir>] [-t <threads>] [-h]

  -i   Input directory containing paired-end reads (Required).
       Expected file names in the directory:
         <sample>.clip.1.fq.gz  / <sample>.clip.2.fq.gz
         <sample>.1.fq          / <sample>.2.fq
         <sample>.1.fq.gz       / <sample>.2.fq.gz
         <sample>_1.fq.gz       / <sample>_2.fq.gz
         <sample>.1.fastq       / <sample>.2.fastq
         <sample>.1.fastq.gz    / <sample>.2.fastq.gz

  -o   Output root directory (Optional, default: current directory $(pwd))
       Results will be written to: <out_dir>/magabd/

  -t   Number of CPU threads (Optional, default: 64)

  -h   Show this help message and exit

Internal Constant Parameters (Edit the script directly to modify):
  REFINDEX : $REFINDEX
  GTDB_BAC : $GTDB_BAC
  GTDB_AR  : $GTDB_AR
  GTDB_PRO : $GTDB_PRO

Example:
  $(basename "$0") -i /mnt/project/zsd/study_pro/Sim -o /mnt/project/zsd/mag_abd -t 192

EOF
    exit 1
}

while getopts ":i:o:t:h" opt; do
    case "$opt" in
        i) RAWDIR="$OPTARG" ;;
        o) OUTDIR="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        h) usage ;;
    esac
done

[[ -z "$RAWDIR" ]] && usage
[[ ! -d "$RAWDIR" ]] && exit 1

########################################
# PREPARE OUTPUT DIRECTORIES & TEMPORARY REDIRECTION
########################################
MAGABD_DIR="$OUTDIR/magabd"
TMPDIR="$MAGABD_DIR/tmp"

mkdir -p "$TMPDIR"
rm -f "$MAGABD_DIR/mappingrate"

# Force redirection of temporary variables to prevent system disk space exhaustion
export TMPDIR="$TMPDIR"
export TEMP="$TMPDIR"
export TMP="$TMPDIR"

# Clean up preexisting temporary directories
rm -rf "$TMPDIR"/sambamba-* 2>/dev/null || true

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

log "Starting Mapping Pipeline..."
log "TMPDIR redirected to: $TMPDIR"

########################################
# SCAN INPUT DIRECTORY
########################################
declare -A R1_FILES
declare -A R2_FILES
for f in "$RAWDIR"/*; do
    [[ -f "$f" ]] || continue
    base=$(basename "$f")
    case "$base" in
        *.clip.1.fq.gz) sample="${base%.clip.1.fq.gz}"; R1_FILES["$sample"]="$f" ;;
        *.clip.2.fq.gz) sample="${base%.clip.2.fq.gz}"; R2_FILES["$sample"]="$f" ;;
        *.1.fq.gz)     sample="${base%.1.fq.gz}";     R1_FILES["$sample"]="$f" ;;
        *.2.fq.gz)     sample="${base%.2.fq.gz}";     R2_FILES["$sample"]="$f" ;;
        *_1.fq.gz)     sample="${base%_1.fq.gz}";     R1_FILES["$sample"]="$f" ;;
        *_2.fq.gz)     sample="${base%_2.fq.gz}";     R2_FILES["$sample"]="$f" ;;
        *.1.fastq.gz)  sample="${base%.1.fastq.gz}";  R1_FILES["$sample"]="$f" ;;
        *.2.fastq.gz)  sample="${base%.2.fastq.gz}";  R2_FILES["$sample"]="$f" ;;
        *.1.fq)        sample="${base%.1.fq}";        R1_FILES["$sample"]="$f" ;;
        *.2.fq)        sample="${base%.2.fq}";        R2_FILES["$sample"]="$f" ;;
        *.1.fastq)     sample="${base%.1.fastq}";     R1_FILES["$sample"]="$f" ;;
        *.2.fastq)     sample="${base%.2.fastq}";     R2_FILES["$sample"]="$f" ;;
    esac
done

mapfile -t all_samples < <(printf "%s\n" "${!R1_FILES[@]}" | sort)

########################################
# READ MAPPING & SORTING
########################################
processed_samples=()
for s in "${all_samples[@]}"; do
    R1="${R1_FILES[$s]:-}"
    R2="${R2_FILES[$s]:-}"
    [[ -z "${R2:-}" ]] && continue

    log "Mapping sample: $s"
    # Execute mapping and sorting; sample-level errors (e.g., corrupt FASTQ) are safely skipped
    if gem-mapper -I "$REFINDEX" -t "$THREADS" -z -1 "$R1" -2 "$R2" \
       | sambamba view -S -f bam /dev/stdin \
       | sambamba sort -t "$THREADS" -m 24G --tmpdir="$TMPDIR" -o "$TMPDIR/$s.bam" /dev/stdin; then

        log "Success: $s mapped and sorted."
        sambamba index "$TMPDIR/$s.bam"
        samtools idxstats "$TMPDIR/$s.bam" > "$TMPDIR/$s.abd"

        { echo "$s"; sambamba flagstat "$TMPDIR/$s.bam"; } >> "$MAGABD_DIR/mappingrate"
        processed_samples+=("$s")
    else
        log "Error: Mapping failed for sample $s (potential corrupt FASTQ). Skipping..." >&2
        # Clean up partial or broken files
        rm -f "$TMPDIR/$s.bam" "$TMPDIR/$s.bam.bai" "$TMPDIR/$s.abd"
    fi
done

smp_joined=$(printf '"%s",' "${processed_samples[@]}")
smp_joined=${smp_joined%,}

########################################
# R SCRIPT: CALCULATE TPM
########################################
cat > "$TMPDIR/calc.R" <<'EOF'
setwd(Sys.getenv("TMPDIR"))
library(data.table)
library(dplyr)

# Retrieve sample array from shell variables
SMP <- c(REPLACE_WITH_SMP)

a0 <- fread(paste0(SMP[1], ".abd"), header = FALSE)
if (nrow(a0) == 0) stop("Parsed ABD file is empty")
setnames(a0, c("V1","V2","V3","V4"))
a0 <- a0[V1 != "*"]
a0[, MAG := sub("\\|.*$", "", V1)]
a <- a0[, .(len = sum(V2)), by = MAG]
setkey(a, MAG)

for (i in SMP) {
  b <- fread(paste0(i, ".abd"), header = FALSE)
  if (nrow(b) == 0) next
  setnames(b, c("V1","V2","V3","V4"))
  b <- b[V1 != "*"]
  b[, MAG := sub("\\|.*$", "", V1)]
  b_mag <- b[, .(count = sum(V3)), by = MAG]
  setkey(b_mag, MAG)
  setnames(b_mag, "count", i)
  a <- merge(a, b_mag, by = "MAG", all.x = TRUE)
}

for (i in SMP) {
  if (! i %in% colnames(a)) a[, (i) := 0] else a[is.na(get(i)), (i) := 0]
}

write.table(a, "../reads.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

count_mat <- as.matrix(a[, ..SMP])
len_vec <- a$len
rpk <- sweep(count_mat, 1, len_vec / 1000, "/")
tpm <- sweep(rpk, 2, colSums(rpk) / 1e6, "/")
tpm_df <- data.frame(MAG = a$MAG, tpm, check.names = FALSE)
write.table(tpm_df, "../magtpm.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
EOF

# Replace sample placeholder in the R script
sed -i "s/REPLACE_WITH_SMP/$smp_joined/g" "$TMPDIR/calc.R"

log "Executing R script: Calculating MAG abundance (TPM)..."
Rscript "$TMPDIR/calc.R"

########################################
# R SCRIPT: TAXONOMIC ANNOTATION
########################################
cat > "$TMPDIR/annotate.R" <<EOF
library(data.table)
library(dplyr)
library(tidyr)

bac <- fread("$GTDB_BAC")
ar  <- fread("$GTDB_AR")
pro <- fread("$GTDB_PRO")
ann <- bind_rows(bac, ar, pro)

abd <- fread("$MAGABD_DIR/magtpm.tsv", header = TRUE, sep = "\t")
abd <- abd %>% mutate(MAG = gsub("\\\\.fa$", "", MAG))

data <- inner_join(abd, ann, by = c("MAG" = "user_genome")) %>%
  filter(classification != "")

s_abd <- data %>%
  group_by(classification) %>%
  summarise(across(where(is.numeric), sum), .groups = "drop")

num_cols <- s_abd %>% select(where(is.numeric)) %>% colnames()
s_abd[num_cols] <- sweep(as.matrix(s_abd[num_cols]), 2, colSums(s_abd[num_cols]), "/")

write.table(s_abd, "$MAGABD_DIR/species_abundance.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
EOF

log "Executing R script: Appending taxonomic annotations..."
Rscript "$TMPDIR/annotate.R"

log "Pipeline execution completed successfully."

# Mapping-Based Pipeline with RGRMD

This repository provides a high-performance, mapping-based metagenomic profiling pipeline utilizing the "RGRMD (Ruminant Gastrointestinal Reference Microbiome Database)".


## 1. Get Pre-built Index (Quick Start)

You can directly download our pre-built 95% ANI RGRMD reference index (`ref95.gem`) from the National Genomics Data Center (NGDC) CNCB:

Download Link:[OMIX013186 Index Download Portal](https://www.google.com/search?q=https://ngdc.cncb.ac.cn/omix/release/OMIX013186)


## 2. Dependencies

Ensure the following tools are installed in your `$PATH`:

Quality Control & Assembly: 'fastp', 'megahit', 'fairy', 'metabat2'
QC & Dereplication: 'checkm2', 'dRep', 'gtdbtk'
Alignment & Processing: 'gem-mapper' (gem-indexer), 'bowtie2', 'sambamba', 'samtools'
R (>= 4.0): with libraries 'data.table', 'dplyr', 'tidyr'


## 3. Usage

### Step 1: Database Management & Index Building (RGRMD.sh)

This script automates quality control (CheckM2), dereplication (dRep), taxonomic classification (GTDB-Tk), and builds the final unified GEM index.

bash
# Example: Run pipeline with 128 threads to build a 95% ANI index
./RGRMD.sh -b /path/to/workdir -D /path/to/databases -t 128 -a 95


### Step 2: Read Mapping & Abundance Profiling ('MBP.sh')

This script maps raw metagenomic reads against the RGRMD GEM index, calculates abundance (TPM), and generates species-level abundance profiles.

bash
# Example: Map reads and profile abundance with 192 threads
./MBP.sh -i /path/to/fastq_dir -o /path/to/output_dir -t 192

*Note: Make sure to open `MBP.sh` and update the paths to your database files ('REFINDEX', 'GTDB_BAC', 'GTDB_AR', 'GTDB_PRO') at the beginning of the script before running.*


## 4. Key Outputs

Results will be saved in `<out_dir>/magabd/`:
* 'reads.tsv': Raw mapping count matrix for all MAGs.
* 'magtpm.tsv': Normalized abundance matrix (TPM) for all MAGs.
* 'species_abundance.tsv': Final taxonomy abundance table aggregated at the species level.

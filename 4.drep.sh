samplelist=$1
rawpath=$2
samplelist=$(cat $samplelist)
cd $(cat $rawpath) # Directory containing clipdata

# Run CheckM2 prediction for quality assessment
conda run -n checkm2 checkm2 predict --threads 96 --input ../05bin/rawbin/ --output-directory ../05bin/checkm -x fa --force --database_path /mnt/data/database/CheckM2_database/uniref100.KO.1.dmnd

input_file=../05bin/checkm/quality_report.tsv
output_file=../05bin/checkm/newlist

# Filter bins based on completeness (>=80%) and contamination (<=10%)
awk 'BEGIN{FS="\t"} NR==1{for(i=1;i<=NF;i++) col[i]=$i} NR>1{if($2>=80 && $3<=10) print $1}' $input_file > $output_file
mkdir -p ../05bin/checkm/filteredfa

# Copy high-quality bins to the filtered directory
while IFS= read -r line
do
    source_file="../05bin/rawbin/${line}.fa"
    target_file="../05bin/checkm/filteredfa/${line}.fa"
    cp "$source_file" "$target_file"
done < "../05bin/checkm/newlist"

echo "CheckM2 processing completed at $(date)"

# Dereplicate genomes using dRep at 99% average nucleotide identity (ANI)
dRep dereplicate ../05bin/derep/ -g ../05bin/checkm/filteredfa/*fa -p 40 --ignoreGenomeQuality -sa 0.99 

# Assign taxonomy using GTDB-Tk
export GTDBTK_DATA_PATH=/mnt/data/database/gtdb/release226/
gtdbtk classify_wf --skip_ani_screen --genome_dir ../05bin/derep/dereplicated_genomes/ --out_dir ../05bin/gtdb -x fa --cpus 192

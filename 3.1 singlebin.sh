## 2singleassemble.sh
# Prepare the sample list file (one sample per line).
# Input argument 1: File containing the list of sample names.
# Input argument 2: File containing the path to the raw data directory.
samplelist=$1
rawpath=$2
samplelist=$(cat $samplelist)
cd $(cat $rawpath) # Directory containing clipdata
cd ../fa
mkdir -p ../01assembly/single
mkdir -p ../01assembly/bowtiedb/

# Check if sketch files already exist to skip sketch creation step
if ls "sketch_dir"/*bcsp* 1> /dev/null 2>&1; then
    echo "Files with .bcsp suffix found. Skipping sketch creation step."
else
    echo "No files with .bcsp suffix found. Initializing sketch creation."
    fairy sketch -1 *1.fa -2 *2.fa -d "sketch_dir"
fi

# Run coverage calculation and binning for each sample
for i in $samplelist
do
    fairy coverage sketch_dir/$i.1.fa.paired.bcsp ../01assembly/single/$i/final.contigs.fa -t 80 -o ../01assembly/bowtiedb/$i.depth
    metabat2 -t 196 -m 1500 -i ../01assembly/single/$i/final.contigs.fa -a ../01assembly/bowtiedb/$i.depth -o ../05bin/rawbin/$i.bin -v > ../sh/$i-bin.log
    echo "$i is binned" >> ../sh/log
done

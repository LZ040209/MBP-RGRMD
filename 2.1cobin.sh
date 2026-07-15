# 1.1 cobin
samplelist=$1
rawpath=$2
cat $samplelist
samplelist=$(cat $samplelist)
cd $(cat $rawpath) # Directory containing clipdata
cd ../fa

# Check if script directory exists, create if not
if [ ! -d "../sh" ]; then
    mkdir ../sh
    echo "Directory ../sh has been created"
else
    echo "Directory ../sh already exists"
fi

# Check if sketch files already exist to skip sketch creation step
if ls "sketch_dir"/*bcsp* 1> /dev/null 2>&1; then
    echo "Files with .bcsp suffix found. Skipping sketch creation step."
else
    echo "No files with .bcsp suffix found. Initializing sketch creation."
    mkdir -p sketch_dir
    fairy sketch -1 *1.fa -2 *2.fa -d sketch_dir
fi

# Calculate coverage using fairy and perform binning with metabat2
fairy coverage sketch_dir/*.bcsp ../01assembly/co/co/final.contigs.fa -t 190 -o ../01assembly/bowtiedb/coverage.tsv
metabat2 -t 196 -m 1500 -i ../01assembly/co/co/final.contigs.fa -a ../01assembly/bowtiedb/coverage.tsv -o ../05bin/rawbin/cobin -v >> ../sh/log
echo "coalignment" >> ../sh/log
date >> ../sh/log

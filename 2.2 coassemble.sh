#!/bin/bash

samplelist=$1
rawpath=$2

# Check input arguments
if [ -z "$samplelist" ] || [ -z "$rawpath" ]; then
    echo "Usage: $0 <samplelist> <rawpath>"
    exit 1
fi

# Switch to the data directory
cd $(cat $rawpath) || exit 1

# Create required directories
mkdir -p ../01assembly/co
mkdir -p ../05bin/rawbin
mkdir -p ../01assembly/bowtiedb
mkdir -p ../sh/

# Concatenate paired-end reads across all samples
cat ../fa/*1.fa > ../01assembly/co/1.fa
cat ../fa/*2.fa > ../01assembly/co/2.fa 

# Execute co-assembly using megahit
megahit --kmin-1pass -m 0.9 --k-list 27,37,47,57,67,77,87 --min-contig-len 1000 -t 196 -1 ../01assembly/co/*1.fa -2 ../01assembly/co/*2.fa -o ../01assembly/co/co
rm -r ../01assembly/co/co/intermediate_contigs

# Record operational log
{ time command_to_time; } 2>> ../sh/log
echo "Coassembly completed" >>../sh/log

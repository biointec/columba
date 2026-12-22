#!/usr/bin/env bash
set -eu
for m in dna rna; do
 curl -fsSL --retry 3 "https://raw.githubusercontent.com/FRED-2/OptiType/407872e0eaf49fa3bc3112ebb71c4d739f0d6330/data/hla_reference_$m.fasta" -o "$m.fa"
 if [[ $m = dna ]];then s=exome/NA11995_SRR766010; else s=rna/CRC_81_N; fi
 for i in 1 2; do
 curl -fsSL --retry 3 "https://raw.githubusercontent.com/lrenders/OptiType-Columba/cd87fae67e2526f5ae0182f41db64ba7632f4598/test/${s}_${i}_fished.fastq" -o "$m$i.fq"
 done
done
wc -lc {dna,rna}*

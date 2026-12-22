#!/usr/bin/env bash
# In a fresh workspace, after unpacking the FASTQs and reference files.
set -eu
ln -s read_files/SRR17981962_1_sampled.fastq chr.fq
ln -s read_files/SRR17981962_2_sampled.fastq chr2.fq
ln -s sample1M.fastq human.fq
ln -s sample1M_2.fastq human2.fq
ln -s sampled_illumina_reads.fastq ill.fq
ln -s sampled_pacbio_seeds.fastq pac100k.fq
gzip -dc bact_reads.fastq.gz >bact.full.fq
head -400000 bact.full.fq >bact.fq
head -40000 bact.fq >bact10.fq
head -4000 bact.fq >val.fq
head -40000 ill.fq >off.fq
for n in 10 20 40; do head -n "$((n*4000))" chr.fq >"c$n.fq";done
head -40000 chr2.fq >c10b.fq
for n in 25 100; do
 head -n "$((n*4000))" human.fq >"h$n.fq"
 head -n "$((n*4000))" human2.fq >"h${n}b.fq"
done
for pair in '20 5000' '100 1000' '1 100' '5 20'; do
 read -r label step <<<"$pair"
 awk -v stride="$step" '(NR-1)%(4*stride)<4' pac100k.fq >"pac$label.fq"
done
python3 panels.py
head -128 b1024.fa >first64.fa
python3 tiny.py
bash hla.sh
for f in v r; do
 bash index.sh "$f" chr reference_files/{HG00096,HG00097}.1.19.fasta
 bash index.sh "$f" b64 first64.fa
 for key in ec256 tiny dna rna;do bash index.sh "$f" "$key" "$key.fa";done
done
bash index.sh l ec256 ec256.fa
bash index.sh l b1024 b1024.fa
gzip -dc hs.grch38.fa.gz >hs.fa
bash index.sh v hg hs.fa

#!/bin/bash
# Supplementary Table S3, step 1: one row per aligned read of each main dataset.
#
# USAGE
#   bash Supp_TableS3_step1_read_table_from_modbam.sh /path/to/input_dir /path/to/output_dir
#   THREADS=8 bash Supp_TableS3_step1_read_table_from_modbam.sh /path/to/input_dir /path/to/output_dir
#
# INPUT FILES (in input_dir)
#   IDS_52-R9-ASM294v2.mod.bam
#   IDS_65-R9-ASM294v2.mod.bam
#   IDS_126-R9-ASM294v2.mod.bam
#
# OUTPUT FILES (written to output_dir; read by Supp_TableS3_step2_nuclear_read_counts_and_N50.py)
#   read_table-IDS_52-R9-ASM294v2.tsv.gz
#   read_table-IDS_65-R9-ASM294v2.tsv.gz
#   read_table-IDS_126-R9-ASM294v2.tsv.gz
#   Tab-separated, no header: read_id, reference sequence, alignment start (1-based), mapping quality, read length.
#   Unmapped, secondary and supplementary alignments are excluded (samtools view -F 0x904), so each read appears once.
#
# REQUIREMENTS  samtools, awk, gzip. Each mod.bam is read once from start to end (minutes per file).
set -euo pipefail
if [ "$#" -ne 2 ]; then sed -n '2,20p' "$0"; exit 1; fi
IN="$1"; OUT="$2"; THREADS="${THREADS:-4}"
command -v samtools >/dev/null 2>&1 || { echo "samtools not found on PATH"; exit 1; }
mkdir -p "$OUT"
for ds in IDS_52 IDS_65 IDS_126; do
  bam="$IN/${ds}-R9-ASM294v2.mod.bam"; out="$OUT/read_table-${ds}-R9-ASM294v2.tsv.gz"
  [ -s "$bam" ] || { echo "missing input file: $bam"; exit 1; }
  samtools view -@ "$THREADS" -F 0x904 "$bam" | awk 'BEGIN{OFS="\t"}{print $1,$3,$4,$5,length($10)}' | gzip > "$out"
  echo "$out  $(gzip -dc "$out" | wc -l | tr -d ' ') reads"
done

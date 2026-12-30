#!/usr/bin/env bash
# Offline, single-sample preprocessing. Use a fresh output directory per sample.
set -euo pipefail
umask 077
cd /out
ref=/ref/primary.fa
case "${1:-}" in
  index)
    cd /ref
    test ! -e primary.fa || { echo "primary.fa already exists" >&2; exit 1; }
    gzip -dc hg38.fa.gz | awk '/^>/{keep=($1 !~ /_alt$/)} keep' > primary.fa
    samtools faidx primary.fa
    bwa index primary.fa
    exit 0 ;;
  reads|bam) ;;
  *) echo "Expected index, reads R1 R2 [old.vcf], or bam sample.bam [old.vcf]" >&2; exit 2 ;;
esac
mkdir panel-run
cd panel-run
if [[ $1 == reads ]]; then
    bwa mem -K 60000000 -t 10 -R '@RG\tID:read1\tSM:SAMPLE' "$ref" "$2" "$3" 2>align.log |
        samtools fixmate -m -u - - |
        samtools sort -@ 3 -m 750M -u -T /tmp/sort - |
        samtools markdup -@ 3 -s -f duplicate.stats - sample.bam
    bam=sample.bam
    shift 3
else
    bam=$2
    shift 2
fi
samtools quickcheck "$bam"
samtools flagstat -@ 4 "$bam" > flagstat.txt
python3 /tools/panel.py targets | bgzip -@ 4 > targets.tsv.gz
tabix -s1 -b2 -e2 targets.tsv.gz
bcftools mpileup -Ou -f "$ref" -T targets.tsv.gz -q 30 -Q 20 -d 1000 -I -a FORMAT/AD,FORMAT/DP "$bam" |
    bcftools call -Ou -m -A -C alleles -T targets.tsv.gz -f GQ |
    bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT' -Oz -o allcalls.vcf.gz
python3 /tools/panel.py filter "$@" > qc.json
cat qc.json

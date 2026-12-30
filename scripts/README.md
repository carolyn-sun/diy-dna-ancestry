# Genotype covered panel sites from reads

Optional, single-sample workflow for paired short reads or an existing
coordinate-sorted, duplicate-marked BAM aligned to the same hg38 reference.
Use the repository root as the working directory. First prepare the
[HGDP + 1KG panel](../README.md#get-the-reference-panel). This script expects
the Zenodo BIM layout with sorted chr-prefixed positions and REF/ALT in the ID.

## Prepare the reference once

Build the preprocessing image on the host's native architecture. Allow space
for the genome, BWA index, temporary sort files and the resulting BAM. The
example run used a Docker engine with 14 CPUs and 16 GB of memory.

```sh
docker build -t dna-panel:local scripts
mkdir -p data/grch38 input results/reads
curl -fL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz -o data/grch38/hg38.fa.gz
```

Compare the file's MD5 with the [UCSC checksum list](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/md5sum.txt)
before continuing. Use `md5 data/grch38/hg38.fa.gz` on macOS. The index step
excludes alternate haplotype sequences and creates `primary.fa` and its indices.

```sh
docker run --rm --network none -v "$PWD/data/grch38:/ref" dna-panel:local index
```

## Run offline

Place synchronized paired reads in `input/`. Use matching sample and hg38
coordinates for an optional original VCF. Remove the last argument if there
is no VCF. An incorrect comparison VCF can discard valid genotypes.

```sh
docker run --rm --network none \
  -v "$PWD/input:/input:ro" -v "$PWD/data/grch38:/ref:ro" \
  -v "$PWD/data/hgdp:/panel:ro" -v "$PWD/results/reads:/out" \
  dna-panel:local reads /input/R1.fq.gz /input/R2.fq.gz /input/original.vcf
```

For an existing BAM, replace the last line with
`dna-panel:local bam /input/sample.bam /input/original.vcf`. Use a fresh host
output directory each time. The script creates `panel-run/` and stops if it
already exists. Keep intermediate BAM and VCF files private.

Read `results/reads/panel-run/qc.json` before proceeding. Check the counts
of each genotype and the agreement with any supplied original VCF. Then run
the main image built in the [quick start](../README.md#quick-start).

```sh
docker compose run --rm dna run \
  --vcf results/reads/panel-run/panel.vcf --out results/reads/pca-run
```

## Filtering choices in the paired comparison

BWA-MEM aligns reads. SAMtools fixes mate fields, sorts and marks duplicates.
The script selects unique autosomal panel positions with a matching reference
base and excludes A/T and C/G sites. BCFtools calls the panel alleles at covered
sites with mapping quality at least 30 and base quality at least 20.

The example filters require depth 10–500, at least 90% of depth accounted
for by the two alleles, a gap of at least 20 between the two smallest PLs,
and a call matching the most likely genotype. Heterozygotes require 25–75%
alternate support. Homozygotes require at least 90% support for the called
allele. These are experimental choices for this dataset.

When supplied, the original VCF is compared at shared biallelic SNPs by
chromosome, position, REF and ALT. Discordant calls are dropped regardless
of FILTER status. An absent record never supplies a genotype. Both runs use
the same person's data, so agreement measures consistency only.

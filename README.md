# diy-dna-ancestry

Compare one person's hg38 genotypes with the HGDP + 1000 Genomes reference
panel, locally. Start with two PCA scatter plots and a table of nearby
reference samples. The white star marks your sample.

**Default change:** `dna run` now runs PCA without ADMIXTURE. Request clustering
with `--k 5,7,9`. The default report omits regional percentages, even with
clustering enabled. Existing files in a reused output directory are left in place.
Use a fresh directory for each analysis.

## Quick start

Use Docker Compose with Linux AMD64 support, including OrbStack on Apple
Silicon. See [Docker setup](DOCKER.md) for emulation and proxy troubleshooting.

```sh
mkdir -p input data results
docker compose build dna
docker compose run --rm dna init
docker compose run --rm dna download
# Place a single-sample hg38 VCF in input/
docker compose run --rm dna run --vcf /input/sample.vcf --out results/sample
```

Alternatively, install with Conda and run the CLI directly.

```sh
bash setup.sh
conda activate dna-ancestry
dna init
dna download
dna run --vcf input/sample.vcf --out results/sample
```

The provided environments install PLINK 1.9 and ADMIXTURE 1.3. With a custom
installation, PCA needs Python 3.11+, the dependencies in `pyproject.toml`
and PLINK 1.9 on PATH. The Apple Silicon Conda setup uses Intel binaries
and requires working x86 translation.

### Choose an input

Prefer a single-sample VCF with called genotypes at covered panel sites,
including homozygous reference calls (`0/0` or `0|0`). A variant-only export
selects sites based on the person's genotype and can shift the PCA position.
The CLI warns when it finds no homozygous reference SNP calls. Finding some
such calls does not establish complete coverage. Never fill absent sites with
`0/0`. Check the genome build before matching by position.

Have paired FASTQ reads or a coordinate-sorted BAM? The optional
[panel genotyping workflow](scripts/README.md) reproduces the second run
below. It writes a VCF for the same CLI. If you only have a variant export,
you can still explore the plots with the selection bias in mind.

### Get the reference panel

`dna download` prepares the [HGDP + 1KG files from gnomAD v3.1.2](https://zenodo.org/records/14286454)
under `data/hgdp/`. For a manual download, put both files in that directory
and run `dna download` again, using these local names.

| Zenodo file | Local name |
| --- | --- |
| HGDP+1KG_SNPData.tar.gz | HGDP+1KG_SNPData.tar.gz |
| hgdp_1kg_sample_info.unrelateds.pca_outliers_removed.with_project.tsv | hgdp_pop_labels.tsv |

Check the published MD5 values before extraction. The downloader removes its
local archive after extraction. Keep a separate copy if needed.

## Read the default results

| File under the output directory | What to look for |
| --- | --- |
| `pca_PC1_PC2.png` | Locate the white star relative to the reference point clouds. |
| `pca_PC3_PC4.png` | Check the same sample on the next two axes. |
| `pca_neighbors.tsv` | Compare the nearest 30 reference labels with the number available per region. |
| `pca/pca.eigenvec`, `pca/pca.eigenval` | Coordinates and eigenvalues for inspection or replotting. |

PLINK filters autosomal SNPs and merges your sample with the panel. The
single-sample path defers allele-frequency filtering and LD pruning until
after the merge. The default post-merge settings are `--geno 0.05`,
`--maf 0.01` and PLINK `--indep-pairwise 50 10 0.2`. The code excludes
strand-ambiguous reference SNPs and can match by chromosome and position
when IDs differ.

PCA uses the merged samples. Axis percentages are relative to the ten
computed eigenvalues. Signs can flip between runs. Compare positions
relative to the reference points. Neighbor ranking uses squared PC distances
weighted by the corresponding eigenvalues, across all ten PCs. Unmatched
labels count as Unknown. Larger reference groups can contribute more neighbors.
Counts describe this panel and cannot establish genealogy.

## What changed after two runs

We compared two inputs from **one sample** with the same 3,280 reference
samples. This is a sensitivity check. It cannot establish population-wide
accuracy or validate the sample's genealogy.

| Measure | Variant-only VCF | Genotyped from reads |
| --- | ---: | ---: |
| Shared SNPs before merge filtering | 34,555 | 54,176 |
| SNPs after population QC and LD pruning | 10,178 | 14,085 |
| Homozygous reference calls among final SNPs | 0 | 7,279 |
| Neighbors in the leading region | 30 of 30 | 30 of 30 |
| Lowest CV error among K = 5, 7, 9 | K = 5 | K = 5 |
| Regions displayed by the experimental pie | 4 | 2 |

The leading neighborhood stayed the same. The smaller pie slices changed
with the input. The new run also changed filtering and site selection, so
we cannot isolate a single cause. In this panel 108 reference samples lacked
matching region labels. Both clustering runs used the same 500 reference
samples, including 71 with unknown labels. These limitations motivate showing
the scatter plots and raw counts first.

## How stable are the nearest references?

Run the [PCA sensitivity experiments](docs/sensitivity.md) on the saved
`work/merged.{bed,bim,fam}` from a single-sample run. Start with a short check.

```sh
dna sensitivity --results results/sample --repeats 3
# Or rebuild the Docker image and run the same check
docker compose build dna
docker compose run --rm dna sensitivity --results results/sample --repeats 3
```

Open `results/sample/sensitivity/index.html` locally. Compare the nearest
reference labels across PC counts, random SNP subsets and equal-sized groups
with a matched random control. The standard labels support global and Asian
panels. For East Asian subgroups, supply the [optional detailed labels](docs/sensitivity.md#reference-labels).
The calculation runs offline and the report contains sensitive sample coordinates in plots.

## Optional diagnostics

```sh
dna init --with-admixture
dna run --vcf input/sample.vcf --out results/clusters --k 5,7,9 --threads 4
dna plot --results results/sample
dna plot --results results/clusters --with-admixture
```

With Docker, replace `dna` with `docker compose run --rm dna` and use
`/input/sample.vcf`. Use `--ref-dir` for a different panel. See
`dna run --help` for QC thresholds, `--skip-plot` and custom binaries.

- `--k` requests component bars for each K and a CV curve when two or more
  errors are available. K counts model components. Compare CV errors within
  the same dataset. The lowest tested error does not validate regional labels.
- `--regional-scores` on `run` or `plot` explicitly enables experimental
  charts. The legacy `pca_ancestry_knn.png` uses Gaussian similarity to region
  centroids, distinct from the nearest-neighbor table. With clustering and
  a reported CV error, the lowest-error K also gets a pie. It redistributes
  component weights using regional means. Both charts discard small scores
  around a 1% cutoff and renormalize. Even a displayed 100% cannot establish
  a family ancestry fraction.
- `--nmf-fallback` opts into an approximate fallback if ADMIXTURE crashes.
  It has no CV score and cannot substitute for a validated model.

## Privacy and development

Inputs, intermediate genotypes, plots and logs are sensitive. They remain
on disk under the selected paths. Keep them private. The Docker build uses
an allowlist. Reference preparation requires network access for downloads.
No personal input belongs in a public example or issue.

Run tests with `python -m pip install -e '.[dev]'` and `python -m pytest -q`.
This project is for exploration and has no medical use.

The project source uses the [MIT license](LICENSE). [PLINK](https://www.cog-genomics.org/plink/1.9/)
and [ADMIXTURE](https://dalexander.github.io/admixture/) have separate
licenses. Check their terms before using or redistributing images.

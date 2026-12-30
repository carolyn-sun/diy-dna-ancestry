# PCA sensitivity experiments

How often do the same reference individuals remain nearby when the available
markers or the reference panel change? Do the leading labels stay the same
even when the individuals change? These are separate questions. Read the
overlap counts and group counts together.

## Run on existing results

Use a single-sample `dna run` output directory. The command reads the
SNP-major PLINK files `work/merged.bed`, `work/merged.bim` and
`work/merged.fam`. It requires exactly one USER family row, unique reference
IIDs and at least 30 references. Keep the three files from the same run
in their original order. ADMIXTURE output is optional.

```sh
dna sensitivity --results results/sample
```

The default sweep uses 50 repeats and seed 20261231. It draws 2,000, 5,000,
8,000, 10,000 and 14,000 SNPs, omitting levels larger than the input. Below
2,000 markers the defaults are roughly one quarter, one half and the full
set, subject to the ten-PC minimum. Use `--sizes 2000,5000 --repeats 3`
for a shorter run with enough markers. Avoid small subsets when many
sites become monomorphic within a panel.

Memory use grows with both the sample-by-marker matrix and the square of
the number of samples. The computation can be slow on emulated CPUs. If
BLAS uses too many threads, try `OPENBLAS_NUM_THREADS=4`. All processing
is local. You can run the analysis without a network connection after
preparing dependencies and labels.

On Apple Silicon, a native Python environment can read results produced
by the AMD64 Docker image. This command needs the Python dependencies only,
so you can avoid emulating the linear algebra kernels for repeated fits.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -e .
.venv/bin/dna sensitivity --results results/sample
```

## Reference labels

By default the CLI reads `data/hgdp/hgdp_pop_labels.tsv`. Set `--labels`
to change it. The supported TSV schemas are:

- `Sample`, `SuperPop`, and optionally `Population`.
- `s`, `hgdp_tgp_meta.Genetic.region`, `hgdp_tgp_meta.Population` from
  [gnomAD HGDP + 1KG metadata](https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/secondary_analyses/hgdp_1kg_v2/metadata_and_qc/gnomad_meta_updated.tsv).

For the detailed comparison, download that public file separately and keep
the original region labels intact.

```sh
mkdir -p data/populations
curl -fL https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/secondary_analyses/hgdp_1kg_v2/metadata_and_qc/gnomad_meta_updated.tsv -o data/populations/meta.tsv
dna sensitivity --results results/sample --labels data/populations/meta.tsv
```

For Docker Compose use `docker compose run --rm dna sensitivity` with the
same options. Paths under `data/` and `results/` are mounted by Compose.

The tool joins on reference IID. Missing labels count as Unknown in the
baseline and SNP draws. They are excluded from both reference draws.
Unmatched labels can change panel membership. Panels with fewer than
30 references or fewer than two known labels are skipped. A usable global
panel is required.

| Scope | Reference selection | Labels counted |
| --- | --- | --- |
| Global | All merged references | SuperPop |
| Asia | EAS, CSA and MID | SuperPop |
| East Asia | EAS | Population |
| Five groups | EAS with CHB, CHS, CDX, KHV or JPT, requiring all five | Population |

The last two comparisons require detailed labels. These regional choices
follow the labels available in the [reference study](https://gnomad.broadinstitute.org/news/2021-10-gnomad-v3-1-2-minor-release/).
For a different panel, check the coding and group sizes before interpreting results.

## Experiment design

1. **Regional PCA.** Refit with the user and each reference subset. The
   global fit uses the polymorphic sites in the merged input. Within
   regional panels require minor allele frequency at least 1% and missingness
   at most 5%. The prior LD pruning is retained. Frequencies are estimated
   within each fit including the query. Standardize dosage by subtracting
   twice the allele frequency and dividing by the square root of
   `2p(1-p)`. Average pairwise products over jointly called sites and
   compute the ten largest eigenpairs. Axes can change sign or rotate
   between fits. Compare relative position within a plot.
2. **PC sensitivity.** Rank distances from the query by summing squared
   coordinate differences weighted by the corresponding eigenvalues.
   Compare label counts for the nearest 30 references using 2, 4 and 10 PCs.
   The remaining experiments use 10 PCs.
3. **SNP sensitivity.** Shuffle the full marker list once per repeat. Take
   nested prefixes without replacement and share the draws across scopes
   before regional filters. Each prefix gets a new PCA fit. Near-full draws
   necessarily overlap strongly with the baseline. Repeats reuse one sample.
4. **Balanced references.** Within each scope draw the smallest known group
   size from every known group without replacement. Compare with a random
   sample of the same total size from the same pool. Refit using all eligible
   markers for each draw. Skip balancing if fewer than 30 references would
   remain. Small quotas cap any one group's contribution to the nearest 30.
   Changes include shifts in allele frequencies and usable marker counts.

With four scopes, five marker levels and 50 repeats, this gives 1,000
marker refits and 400 reference refits in addition to the four baselines.

## Output and interpretation

Each run writes into `<results>/sensitivity/`. Save a copy before repeating
with different labels or settings.

| File | Contents |
| --- | --- |
| `index.html` | Self-contained report with PCA plots, group counts, overlap and skipped comparisons |
| `neighbors.csv` | Panel counts, three baseline PC comparisons and mean counts for balanced and control draws |
| `runs.jsonl` | One record per refit with counts, all tied leaders, marker and reference totals |
| `settings.json` | Seed, repeats, marker levels, input marker count and skipped comparisons |

In the refit log, `target` counts SNPs before regional filtering and `used`
counts retained SNPs. `available` counts original neighbors still in the
drawn panel. `overlap` counts how many of those remain in the new nearest 30.
When interpreting low overlap, check how many could have been retained.
The band in the report is the empirical 10th–90th percentile across
repeats. It measures sensitivity to these choices. It cannot certify
genealogical accuracy, infer a birthplace or quantify ancestry fractions.
Keep the report and all intermediate results private.

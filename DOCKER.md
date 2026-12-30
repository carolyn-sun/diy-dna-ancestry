# Running with Docker Compose

Use a Docker engine with Linux AMD64 support. On Apple Silicon, check emulation
with `docker run --rm --platform linux/amd64 alpine:3.22 uname -m`. Expect `x86_64`.

Run the following from the repository root. If Docker injects a proxy such as
`127.0.0.1:7890` that containers cannot reach, and direct access is available,
run `export COMPOSE_FILE=compose.yaml:compose.direct.yaml` in this shell first.
This clears proxy variables for the build and container. Use `unset COMPOSE_FILE`
to return to the default configuration.

```sh
docker compose build dna
docker compose run --rm dna init
docker compose run --rm dna download
```

The image uses Python 3.11 and Bioconda's Linux PLINK and ADMIXTURE binaries.
The optional Conda activation check may show MISSING because the container runs
Python directly. Check that PLINK shows OK. Run `docker compose run --rm dna init --with-admixture` for clustering.

Place your VCF in `input/` and substitute its filename below.

```sh
docker compose run --rm dna run --vcf /input/sample.vcf
```

Compose mounts `input/` read-only. The downloaded reference panel persists in
`data/hgdp/`. Outputs and intermediate genotypes persist in `results/`. Keep
these directories private. For a second sample, use a distinct output path such
as `--out results/sample2`. Rebuild after editing the Python source.

FROM mambaorg/micromamba:2.3.2 AS tools
RUN micromamba create -y -p /opt/conda/envs/tools -c conda-forge -c bioconda \
        'plink=1.90*' 'admixture=1.3.0' && micromamba clean --all --yes

FROM python:3.11-slim-bookworm
COPY --from=tools /opt/conda/envs/tools /opt/conda/envs/tools
ENV PATH="/opt/conda/envs/tools/bin:${PATH}" MPLBACKEND=Agg
WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY dna/ dna/
RUN pip install --no-cache-dir . && plink --version && dna --version
WORKDIR /work
ENTRYPOINT ["dna"]
CMD ["--help"]

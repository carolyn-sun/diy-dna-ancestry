FROM debian:bookworm-slim
RUN apt-get update && apt-get install -y --no-install-recommends \
    bwa samtools bcftools python3 tabix && rm -rf /var/lib/apt/lists/*
WORKDIR /out
COPY panel.sh panel.py /tools/
ENTRYPOINT ["bash", "/tools/panel.sh"]

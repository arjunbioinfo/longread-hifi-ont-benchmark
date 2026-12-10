FROM condaforge/miniforge3:24.9.2-0

RUN mamba install -y -c conda-forge -c bioconda \
    snakemake=8.25.5 \
    python=3.11 \
    pandas=2.2.3 \
    matplotlib=3.9.2 \
    pyyaml=6.0.2 \
    && mamba clean -afy

WORKDIR /workspace
COPY . /workspace

ENTRYPOINT ["snakemake"]
CMD ["--cores", "4", "--use-conda", "-n"]

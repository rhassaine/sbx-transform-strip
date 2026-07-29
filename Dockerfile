FROM mambaorg/micromamba:2.8.1
RUN micromamba install -y -n base -c conda-forge -c bioconda \
      samtools=1.22.1 parallel=20220722 gawk procps-ng && \
    micromamba clean --all --yes
USER root

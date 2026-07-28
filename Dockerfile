FROM quay.io/biocontainers/samtools:1.22.1--h96c455f_0
RUN conda install -y -c conda-forge parallel=20220722 gawk && conda clean -afy

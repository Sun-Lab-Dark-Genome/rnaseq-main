FROM debian:bookworm

# update 
RUN apt-get update -y 

# install required packages from repositories
RUN DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends\
  python3 python-is-python3 python3-biopython python3-pysam gawk vim-nox\
  pigz sed samtools default-jre libpicard-java fastp rna-star subread\
  bedtools libssl3 zlib1g gnu-which\
  r-cran-optparse r-cran-viridislite r-cran-gplots r-cran-ggplot2\
  r-cran-ggrepel r-cran-openxlsx\
  r-bioc-rsubread r-bioc-edger r-bioc-limma r-bioc-deseq2 r-bioc-dexseq\
  r-bioc-gsva r-bioc-biocparallel

# environment variables
ENV LANG=C.UTF-8
ENV LC_ALL=C.UTF-8
ENV TERM=xterm

# prebuilt binaries
WORKDIR /

ADD files/go.tgz /usr/local/share

RUN ln -s /usr/share/java/picard.jar /usr/local/share && \
  mkdir -p /install/{squire,code}

ADD files/python27.tgz /
ADD files/squire-binaries.tgz /
ADD files/squire.tgz /install/squire
ADD files/rnaseq.tgz /install/code

RUN cd /install/code && /bin/bash install.sh && cd /install/squire &&\
  /opt/squire/bin/pip install . && cd / && rm -rf /install

# default interactive shell
CMD ["/bin/bash"]

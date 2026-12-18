# Pin an LTS release instead of "latest" so rebuilds are reproducible
FROM ubuntu:24.04
ENV PIP_DISABLE_PIP_VERSION_CHECK=1
ARG RELEASE_VERSION=2026.12.18
LABEL org.opencontainers.image.title="NAL RNA-Seq Annotation Pipeline" \
      org.opencontainers.image.version="${RELEASE_VERSION}" \
      org.opencontainers.image.source="https://github.com/NAL-i5K/NAL_RNA_seq_annotation_pipeline"
ENV DEBIAN_FRONTEND=noninteractive
ARG SAMTOOLS_VERSION=1.24
ARG SRATOOLKIT_VERSION=3.4.1

# System packages in one layer; apt cache cleaned to reduce image size
# (unzip: FastQC and Trimmomatic are zip archives, and the Ubuntu base image has no unzip)
RUN apt-get update && apt-get install -y \
      ca-certificates \
      rsync \
      nano vim \
      python3 python3-venv python3-dev python-is-python3 \
      perl libxml-libxml-perl liburi-perl \
      default-jre-headless \
      git cmake \
      wget bzip2 unzip make gcc \
      zlib1g-dev libbz2-dev liblzma-dev libcurl4-gnutls-dev libssl-dev libncurses-dev \
      libxml2-dev \
      ncbi-entrez-direct \
      rsem \
 && rm -rf /var/lib/apt/lists/*

# samtools: use the release tarball, which bundles HTSlib
RUN wget -q https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2 \
 && tar -xjf samtools-${SAMTOOLS_VERSION}.tar.bz2 \
 && cd samtools-${SAMTOOLS_VERSION} \
 && ./configure --prefix=/usr/local \
 && make -j"$(nproc)" \
 && make install \
 && cd / && rm -rf samtools-${SAMTOOLS_VERSION}*

# SRA Toolkit
RUN wget -q https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/${SRATOOLKIT_VERSION}/sratoolkit.${SRATOOLKIT_VERSION}-alma_linux64.tar.gz \
 && tar -xzf sratoolkit.${SRATOOLKIT_VERSION}-alma_linux64.tar.gz -C /opt \
 && rm sratoolkit.${SRATOOLKIT_VERSION}-alma_linux64.tar.gz
ENV PATH="/opt/sratoolkit.${SRATOOLKIT_VERSION}-alma_linux64/bin:${PATH}"

# wigToBigWig
RUN rsync -a rsync://hgdownload.soe.ucsc.edu/genome/admin/exe/linux.x86_64/wigToBigWig /usr/local/bin/wigToBigWig \
 && chmod 755 /usr/local/bin/wigToBigWig \
 && (/usr/local/bin/wigToBigWig 2>&1 || true) | grep -q "wigToBigWig v"

# Python virtual environment (avoids PEP 668 "externally-managed-environment")
ENV VIRTUAL_ENV=/opt/venv
RUN python3 -m venv ${VIRTUAL_ENV}
ENV PATH="${VIRTUAL_ENV}/bin:${PATH}"
RUN pip install --no-cache-dir --upgrade pip setuptools wheel \
 && pip install --no-cache-dir pysam
# pysam must still provide the deprecated names bam_to_bigwig.py uses
RUN python3 -c "import pysam; pysam.Samfile; pysam.index; print('pysam', pysam.__version__)"

# ---------------------------------------------------------------------------
# Long-read (Iso-Seq) tools: minimap2 + PacBio lima / isoseq / ccs from Bioconda
# Installed into their own environment so nothing in it can shadow the
# pipeline's samtools, Java or Python. Only the needed binaries are linked
# into /usr/local/bin.
# Leave a version ARG empty to take the newest build, then pin it from the
# "micromamba list" output printed in the build log.
# ---------------------------------------------------------------------------
ARG MINIMAP2_VERSION=2.31
ARG ISOSEQ_VERSION=
ARG LIMA_VERSION=
ARG PBCCS_VERSION=
ENV MAMBA_ROOT_PREFIX=/opt/micromamba
RUN wget -qO- https://micro.mamba.pm/api/micromamba/linux-64/latest \
      | tar -xj -C /usr/local bin/micromamba \
 && pin() { if [ -n "$2" ]; then echo "$1=$2"; else echo "$1"; fi; } \
 && micromamba create -y -p /opt/longread \
      -c conda-forge -c bioconda --strict-channel-priority \
      "$(pin minimap2 "${MINIMAP2_VERSION}")" \
      "$(pin isoseq   "${ISOSEQ_VERSION}")" \
      "$(pin lima     "${LIMA_VERSION}")" \
      "$(pin pbccs    "${PBCCS_VERSION}")" \
 && micromamba clean --all --yes \
 && micromamba list -p /opt/longread | grep -E '^ *(minimap2|k8|isoseq|lima|pbccs) ' \
 && for t in minimap2 paftools.js k8 lima ccs isoseq isoseq3; do \
      if [ -e /opt/longread/bin/$t ]; then ln -sf /opt/longread/bin/$t /usr/local/bin/$t; fi; \
    done
# Fail the build if any long-read tool is missing or won't start
RUN minimap2 --version \
 && { command -v paftools.js >/dev/null || echo "WARNING: paftools.js not installed (needed only for GTF/GFF -> BED conversion)"; } \
 && lima --version | head -1 \
 && ccs --version | head -1 \
 && { isoseq --version 2>/dev/null || isoseq3 --version; } | head -1

# Install the pipeline
RUN mkdir -p /opt/RNA_repo
ARG FASTQC_VERSION=0.12.1
ARG TRIMMOMATIC_VERSION=0.39
ARG HISAT2_VERSION=2.2.1
ARG BBMAP_VERSION=39.33
ARG PICARD_VERSION=3.4.0
ARG REGTOOLS_VERSION=1.0.0
ENV RNANNOT_LIB=/opt/RNA_repo/rnannot/lib
WORKDIR ${RNANNOT_LIB}

# FastQC
RUN wget -q https://www.bioinformatics.babraham.ac.uk/projects/fastqc/fastqc_v${FASTQC_VERSION}.zip \
 && unzip -q fastqc_v${FASTQC_VERSION}.zip && rm fastqc_v${FASTQC_VERSION}.zip \
 && chmod 755 FastQC/fastqc

# Trimmomatic
RUN wget -q https://github.com/usadellab/Trimmomatic/releases/download/v${TRIMMOMATIC_VERSION}/Trimmomatic-${TRIMMOMATIC_VERSION}.zip \
 && unzip -q Trimmomatic-${TRIMMOMATIC_VERSION}.zip && rm Trimmomatic-${TRIMMOMATIC_VERSION}.zip

# HISAT2 2.2.1 prebuilt binary
RUN wget -q -O hisat2.zip https://cloud.biohpc.swmed.edu/index.php/s/oTtGWbWjaxsQ2Ho/download \
 && unzip -q hisat2.zip && rm hisat2.zip \
 && chmod 755 hisat2-${HISAT2_VERSION}/hisat2*

# BBMap
RUN wget -q -O bbmap.tar.gz https://sourceforge.net/projects/bbmap/files/BBMap_${BBMAP_VERSION}.tar.gz/download \
 && tar -xzf bbmap.tar.gz && rm bbmap.tar.gz

# Picard
RUN wget -q -O picard.jar https://github.com/broadinstitute/picard/releases/download/${PICARD_VERSION}/picard.jar

# regtools (1.0.0 adds long-read support to "junctions extract")
RUN git clone --depth 1 --branch ${REGTOOLS_VERSION} https://github.com/griffithlab/regtools \
 && mkdir regtools/build && cd regtools/build && cmake .. && make -j"$(nproc)"

# bam_to_bigwig (pinned commit)
RUN git clone https://github.com/NAL-i5K/bam_to_bigwig.git \
 && cd bam_to_bigwig && git checkout 715778648040763912e7fe048a8957d77cb6a1ff

# Dependency check for bam_to_bigwig.py: runs after the clone and after RNANNOT_LIB
# is set. With no args it imports the script and runs its dependency check.
RUN test -f ${RNANNOT_LIB}/bam_to_bigwig/bam_to_bigwig.py \
 && out="$(python3 ${RNANNOT_LIB}/bam_to_bigwig/bam_to_bigwig.py 2>&1)"; \
    echo "$out" | tail -5; \
    ! echo "$out" | grep -q -e "Missing dependency" -e "Traceback"

COPY . /opt/RNA_repo/
WORKDIR /opt/RNA_repo
RUN pip install --no-cache-dir -e .

# Bundled Iso-Seq primer sets: present, and every header ends in 5p or 3p
RUN python3 -c "from rnannot.utils import list_isoseq_primer_sets as l; s = l(); print('Primer sets:', s); assert s" \
 && for f in /opt/RNA_repo/rnannot/data/isoseq_primers/*.fasta; do \
      bad=$(grep '^>' "$f" | grep -v -E '(5p|3p)$' || true); \
      if [ -n "$bad" ]; then echo "Bad primer names in $f: $bad"; exit 1; fi; \
    done

# Pipeline imports and starts
RUN RNAseq_annotate.py --help > /dev/null \
 && python3 -c "import rnannot.RNAseq_annotate as r; assert hasattr(r, 'run_isoseq_sample')"

# Output folder for bind-mounting
RUN mkdir -p /opt/output
WORKDIR /opt/output

# syntax=docker/dockerfile:1
# test is devel only (the package repos' CI image). BASE_TAG lets the
# workflow pin the base:devel built in the same run (devel@sha256:...).
ARG BASE_TAG=devel
# SUITE_TAG: the suite image the reference data is copied from (see the end).
ARG SUITE_TAG=devel
FROM immcantation/suite:${SUITE_TAG} AS suite
FROM immcantation/base:${BASE_TAG}
LABEL maintainer="Jason Anthony Vander Heiden [jason.vanderheiden@yale.edu], \
                  Susanna Marquez [susanna.marquez@yale.edu]" \
      description="Test environment for the Immcantation framework."

# Version
COPY Version.yaml /Version.yaml

# Define R package installation parameters
# ARG R_RCPP="0.12.16"
ARG R_DEPS="c('bibtex', \
              'captioner', \
              'diagram', \
              'diptest', \
              'fastcluster', \
              'foreach', \
              'gridExtra', \
              'gtools', \
              'hexbin', \
              'openxlsx', \
              'phangorn', \
              'phylotate', \
              'SDMTools', \
              'seqinr', \
              'versions')"

# Setup R environment
#RUN Rscript -e "install.packages('devtools', clean=TRUE)" \
#    && Rscript -e "devtools::install_version('Rcpp', '${R_RCPP}', quiet=FALSE, clean=TRUE)" \
#    && Rscript -e "install.packages(${R_DEPS}, clean=TRUE)"
#RUN Rscript -e "for (lib in .libPaths()) { installed_in_lib <- rownames(installed.packages(lib.loc=lib)); to_remove <- intersect('rcmdcheck', installed_in_lib); if (length(to_remove) > 0) { remove.packages(to_remove, lib=lib) } }"
RUN --mount=type=secret,id=github_token,env=GITHUB_PAT echo "GitHub token: $([ -n "$GITHUB_PAT" ] && echo set || echo not set)" \
    && Rscript -e "\
    devtools::install_cran(${R_DEPS}, upgrade='never', dependencies= T);\
    devtools::install_github('javh/markr', upgrade='never')"

# Install muscle
RUN MUSCLE=$(versions get -n muscle) \
    && wget2 -q --force-progress --no-check-certificate \
       http://www.drive5.com/muscle/muscle${MUSCLE}_binaries.tar.gz \
	&& tar -zxf muscle${MUSCLE}_binaries.tar.gz muscle${MUSCLE}_i86linux64 \
	&& mv muscle${MUSCLE}_i86linux64 /usr/local/bin/muscle \
	&& rm muscle${MUSCLE}_binaries.tar.gz

# Install vsearch
RUN VSEARCH=$(versions get -n vsearch) \
    && wget2 -q --force-progress --no-check-certificate \
       https://github.com/torognes/vsearch/releases/download/v${VSEARCH}/vsearch-${VSEARCH}-linux-x86_64.tar.gz \
    && tar -zxOf vsearch-${VSEARCH}-linux-x86_64.tar.gz vsearch-${VSEARCH}-linux-x86_64/bin/vsearch > /usr/local/bin/vsearch \
    && chmod 755 /usr/local/bin/vsearch \
    && ln -s /usr/local/bin/vsearch /usr/local/bin/usearch \
    && rm vsearch-${VSEARCH}-linux-x86_64.tar.gz

# Install BLAST+ executables
RUN BLAST=$(versions get -n blast) \
    && wget2 -q --force-progress --no-check-certificate \
       https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/${BLAST}/ncbi-blast-${BLAST}+-x64-linux.tar.gz \
    && bsdtar -zxf ncbi-blast-${BLAST}+-x64-linux.tar.gz \
    && mv ncbi-blast-${BLAST}+/bin/* /usr/local/bin \
    && rm -r ncbi-blast-${BLAST}+-x64-linux.tar.gz ncbi-blast-${BLAST}+

# Install IgBLAST executables
RUN IGBLAST=$(versions get -n igblast) \
    && wget2 -q --force-progress --no-check-certificate \
       https://ftp.ncbi.nlm.nih.gov/blast/executables/igblast/release/${IGBLAST}/ncbi-igblast-${IGBLAST}-x64-linux.tar.gz \
    && bsdtar -zxf ncbi-igblast-${IGBLAST}-x64-linux.tar.gz \
    && mv ncbi-igblast-${IGBLAST}/bin/* /usr/local/bin \
    && mkdir -p /usr/local/share/igblast \
    && mv ncbi-igblast-${IGBLAST}/internal_data ncbi-igblast-${IGBLAST}/optional_file /usr/local/share/igblast \
    && rm -r ncbi-igblast-${IGBLAST}-x64-linux.tar.gz ncbi-igblast-${IGBLAST}

# Install CD-HIT
# Uses bsdtar instead of tar: GNU tar's CVE-2025-45582 hardening extracts
# via openat2(), which the Docker Hub build sandbox's seccomp profile
# rejects with ENOSYS ("Function not implemented"). bsdtar (libarchive)
# predates openat2 and isn't affected. Same fix as BLAST+/IgBLAST below.
RUN CDHIT=$(versions get -n cd-hit) \
    && wget2 -q --force-progress --no-check-certificate \
       https://github.com/weizhongli/cdhit/archive/V${CDHIT}.tar.gz \
    && mkdir -p cdhit-${CDHIT} \
    && bsdtar -zxf V${CDHIT}.tar.gz -C cdhit-${CDHIT} --strip-components 1 \
    && (cd cdhit-${CDHIT} && make && make install) \
    && rm -r V${CDHIT}.tar.gz cdhit-${CDHIT}

# Install PHYLIP
# Temporary fix for makebox, added following the patch for debian:
# https://bugs.debian.org/cgi-bin/bugreport.cgi?bug=1066595
RUN PHYLIP=$(versions get -n phylip) \
    && wget2 -q --force-progress --no-check-certificate \
       https://phylipweb.github.io/phylip/download/phylip-${PHYLIP}.tar.gz \
    && bsdtar -zxf phylip-${PHYLIP}.tar.gz \
    && (cd phylip-${PHYLIP}/src && sed -i '/double computeAngle/a void makebox(char *, double *, double *, double *, long);' draw.h && make -f Makefile.unx install CFLAGS='-fcommon') \
    && mv phylip-${PHYLIP}/exe/* /usr/local/bin \
    && rm -r phylip-${PHYLIP}.tar.gz phylip-${PHYLIP}

# Install IgPhyML
RUN IGPHYML=$(versions get -n igphyml) \
    && wget2 -q --force-progress --no-check-certificate \
       https://github.com/immcantation/igphyml/archive/refs/tags/${IGPHYML}.tar.gz -O igphyml-${IGPHYML}.tar.gz \       
    && mkdir -p /usr/local/share/igphyml \
    && bsdtar -zxf igphyml-${IGPHYML}.tar.gz -C /usr/local/share/igphyml --strip-components 1 \
    && sed -i 's/t_tree \*Make_Tree();/t_tree *Make_Tree(int n_otu);/' /usr/local/share/igphyml/src/utilities.h \
    && (cd /usr/local/share/igphyml && ./make_phyml_blas_omp) \
    && rm -r igphyml-${IGPHYML}.tar.gz

# Install AIRR reference libraries
RUN AIRR_PY=$(versions get -n airr-py) \
    && AIRR_R=$(versions get -n airr-r) \
    # && pip3 install airr==${AIRR_PY} \
    && pip3 install -e "git+https://github.com/airr-community/airr-standards.git@v${AIRR_PY}#egg=airr&subdirectory=lang/python" \
    # && Rscript -e "devtools::install_version('airr', '${AIRR_R}', quiet=FALSE, clean=TRUE)" \
    # && Rscript -e "devtools::install_github('airr-community/airr-standards', ref='v${AIRR_R}', subdir='lang/R', upgrade='never')" \
    && git clone --depth 1 --branch v${AIRR_R} https://github.com/airr-community/airr-standards.git /tmp/airr-standards \
    && Rscript -e "devtools::install_cran('readr', upgrade='never')" \
    && Rscript -e "devtools::document('/tmp/airr-standards/lang/R')" \
    && Rscript -e "devtools::install_local('/tmp/airr-standards/lang/R', upgrade='never')" \
    && rm -rf /tmp/airr-standards \
    && Rscript -e "library('airr', character.only = TRUE)"
        

# Reference data, copied from suite instead of downloaded again: IMGT
# germlines, PhiX, and IgBLAST's databases and FASTA files. IgBLAST's own
# internal_data and optional_file stay from the install above. suite uses the
# same BLAST and IgBLAST versions (see Version.yaml in both).
COPY --from=suite /usr/local/share/germlines /usr/local/share/germlines
COPY --from=suite /usr/local/share/phix /usr/local/share/phix
COPY --from=suite /usr/local/share/igblast/database /usr/local/share/igblast/database
COPY --from=suite /usr/local/share/igblast/fasta /usr/local/share/igblast/fasta
RUN builds write -n refs -v "$(sed -n 's/^date: *//p' /usr/local/share/germlines/imgt/IMGT.yaml)"

# Patch IgBLAST database
#RUN wget2 -q --force-progress --no-check-certificate \
#    ftp://ftp.ncbi.nih.gov/blast/executables/igblast/release/patch/optional_file/mouse_gl.aux \
#    && mv -f mouse_gl.aux /usr/local/share/igblast/optional_file

# Protocol data and utility scripts from the immcantation repo.
# Near the end on purpose: IMMCANTATION_COMMIT changes with every commit,
# so this step and every step after it are rebuilt each time; the package
# and tool steps above stay cached. No step above uses these files.
ARG IMMCANTATION_COMMIT
RUN PACKAGE="immcantation" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${IMMCANTATION_COMMIT}" \
    && mv /tmp/${PACKAGE}/scripts/* /usr/local/bin/ \
    && mv /tmp/${PACKAGE}/protocols /usr/local/share/protocols \
    && builds write -n ${PACKAGE} -v "$(versions get -n immcantation) ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Build date. Last step, so a cached build still records when it was built.
# Empty if unset (`make build` sets it).
ARG BUILD_DATE
RUN builds write -n date -v "${BUILD_DATE}"

# Set commands
CMD ["printf", "%s\n", \
     "Report version information:", \
     "  versions report", \
     "Report build details:", \
     "  builds report"]

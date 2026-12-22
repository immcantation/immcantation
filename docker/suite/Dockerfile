# syntax=docker/dockerfile:1
ARG BASE_TAG=devel

# Three stages (BuildKit builds refs in parallel with the image's packages):
#   tools  base + Version.yaml + BLAST and IgBLAST, shared by the two below
#   refs   downloads the reference data (IgBLAST databases, IMGT, PhiX,
#          IgBLAST patch). Depends on no package, so a package change doesn't
#          download anything. It rebuilds only when base, Version.yaml (every
#          release), the fetch scripts or REFS_REFRESH change.
#   (last) the image: the packages, then a copy of the data from refs.
# Keep every reference download in the refs stage.

########## tools: shared by refs and the image
FROM immcantation/base:${BASE_TAG} AS tools

# Version
COPY Version.yaml /Version.yaml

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

########## refs: reference data
FROM tools AS refs

# Fetch scripts from the repo's scripts/ folder, passed as the build context
# "scripts" (make build and docker-bake.hcl do this; plain `docker build`
# needs --build-context scripts=../scripts). The copy is cached by file
# content, so the downloads below only run again when one of these files
# changes, not on every immcantation commit.
COPY --from=scripts fetch_igblastdb.sh fetch_imgtdb.sh imgt2igblast.sh \
     clean_imgtdb.py fetch_phix.sh /usr/local/bin/

# REFS_REFRESH: any new value downloads the references again, including 0
# (manual refresh: the workflow's refs_refresh input, make REFS_REFRESH=1;
# both pass a fresh value). Empty by default.
ARG REFS_REFRESH

# Download and build references databases
RUN echo "REFS_REFRESH: ${REFS_REFRESH:-none}" \
    && fetch_igblastdb.sh -o /usr/local/share/igblast \
    && fetch_imgtdb.sh -o /usr/local/share/germlines/imgt \
    && imgt2igblast.sh -i /usr/local/share/germlines/imgt -o /usr/local/share/igblast \
    && fetch_phix.sh -o /usr/local/share/phix

# Patch IgBLAST database
ARG IGBLAST_PATCH_URL="https://ftp.ncbi.nih.gov/blast/executables/igblast/release/patch"
RUN mkdir -p /tmp/igblast_patch && \
    wget2 -q --force-progress --no-check-certificate --no-robots --cut-dirs=5 -np -nH -r -l 2 --reject "index.html" ${IGBLAST_PATCH_URL} -P /tmp/igblast_patch/ && \
    if [ -d /tmp/igblast_patch/internal_data ]; then \
      cp -r /tmp/igblast_patch/internal_data/* /usr/local/share/igblast/internal_data/; \
    fi; \
    if [ -d /tmp/igblast_patch/optional_file ]; then \
      cp -r /tmp/igblast_patch/optional_file/* /usr/local/share/igblast/optional_file/; \
    fi

########## the image
FROM tools
LABEL maintainer="Jason Anthony Vander Heiden [jason.vanderheiden@yale.edu], \
                  Susanna Marquez [susanna.marquez@yale.edu]" \
      description="Full suite of the Immcantation framework tools and dependencies."
ARG BASE_TAG

# Build arguments (set by the GitHub Actions workflow and `make build`)
#
# <PKG>_COMMIT  Commit to install for each package cloned from GitHub. Used
#               only when the immcantation version in Version.yaml is "devel":
#               `versions update -c` refuses a commit for a release build, and
#               an empty value means "use the tag from Version.yaml".
#               Needed because the workflow builds with a layer cache: a
#               `git clone` step whose text hasn't changed would be reused and
#               keep the old code. A new commit changes the step and forces a
#               fresh clone of that package and every step after it.
# BUILD_DATE    Recorded by the last step, so a cached build still reports
#               when it was built. Empty if unset (`make build` sets it).
#
# Each package step records, for `builds report`, the version actually
# installed (R packageVersion, pip show; immcantation: Version.yaml) and the
# commit it was built from, e.g. `alakazam: 1.6.0.999 (f347285681b2)`.

# Pipelines (Version.yaml is copied in the tools stage)
COPY Pipeline.yaml /Pipeline.yaml

# Install muscle
RUN MUSCLE=$(versions get -n muscle) \
    && wget2 -q --force-progress --no-check-certificate \
       http://www.drive5.com/muscle/muscle${MUSCLE}_binaries.tar.gz \
    && tar -zxf muscle${MUSCLE}_binaries.tar.gz muscle${MUSCLE}_i86linux64 \
    && mv muscle${MUSCLE}_i86linux64 /usr/local/bin/muscle \
    && rm muscle${MUSCLE}_binaries.tar.gz

# Install muscle5
#RUN MUSCLE='5.1.0' \
#    && MUSCLE_SHORT=$(sed 's/\.0$//g' <<<"$MUSCLE") \
#    && wget2 -q --force-progress --no-check-certificate \
#       https://github.com/rcedgar/muscle/releases/download/${MUSCLE}/muscle${MUSCLE_SHORT}.linux_intel64 \
#    && chmod +x muscle${MUSCLE_SHORT}.linux_intel64 \
#	 && mv muscle${MUSCLE_SHORT}.linux_intel64 /usr/local/bin/muscle5

# Install vsearch
RUN VSEARCH=$(versions get -n vsearch) \
    && wget2 -q --force-progress --no-check-certificate \
       https://github.com/torognes/vsearch/releases/download/v${VSEARCH}/vsearch-${VSEARCH}-linux-x86_64.tar.gz \
    && tar -zxOf vsearch-${VSEARCH}-linux-x86_64.tar.gz vsearch-${VSEARCH}-linux-x86_64/bin/vsearch > /usr/local/bin/vsearch \
    && chmod 755 /usr/local/bin/vsearch \
    && ln -s /usr/local/bin/vsearch /usr/local/bin/usearch \
    && rm vsearch-${VSEARCH}-linux-x86_64.tar.gz

# Install CD-HIT
# Uses bsdtar instead of tar: GNU tar's CVE-2025-45582 hardening extracts
# via openat2(), which the Docker Hub build sandbox's seccomp profile
# rejects with ENOSYS ("Function not implemented"). bsdtar (libarchive)
# predates openat2 and isn't affected. Same fix as BLAST+/IgBLAST (tools stage).
RUN CDHIT=$(versions get -n cd-hit) \
    && wget2 -q --force-progress --no-check-certificate \
       https://github.com/weizhongli/cdhit/archive/V${CDHIT}.tar.gz \
    && mkdir -p cdhit-${CDHIT} \
    && bsdtar -zxf V${CDHIT}.tar.gz -C cdhit-${CDHIT} --strip-components 1 \
    && (cd cdhit-${CDHIT} && make && make install) \
    && rm -r V${CDHIT}.tar.gz cdhit-${CDHIT}

# # Install IgBLAST data
# RUN IGBLAST="1.19.0" \
#     && wget2 -q --force-progress --no-check-certificate \
#        ftp://ftp.ncbi.nih.gov/blast/executables/igblast/release/${IGBLAST}/ncbi-igblast-${IGBLAST}-x64-linux.tar.gz \
#     && tar -zxf ncbi-igblast-${IGBLAST}-x64-linux.tar.gz \
#     && mkdir -p /usr/local/share/igblast \
#     && fetch_igblastdb.sh -o /usr/local/share/igblast \
#     && mv ncbi-igblast-${IGBLAST}/internal_data ncbi-igblast-${IGBLAST}/optional_file /usr/local/share/igblast \
#     && rm -r ncbi-igblast-${IGBLAST}-x64-linux.tar.gz ncbi-igblast-${IGBLAST}
#
# # Install IgBLAST executables
# COPY ncbi-igblast-1.19.0-fedora36-x64.zip /ncbi-igblast-1.19.0-fedora36-x64.zip
# RUN dnf install -y redhat-lsb-core sqlite-devel cmake
# RUN unzip -q /ncbi-igblast-1.19.0-fedora36-x64.zip \
#     && (cd ncbi-igblast-1.19.0-src/c++; make install) \
#     && rm -r ncbi-igblast-1.19.0-src \
#     && rm /ncbi-igblast-1.19.0-fedora36-x64.zip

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

# Install RAxML-NG
RUN RAXMLNG=$(versions get -n raxml-ng) \
    && wget2 -q --force-progress --no-check-certificate \
       https://github.com/amkozlov/raxml-ng/releases/download/${RAXMLNG}/raxml-ng_v${RAXMLNG}_linux_x86_64.zip \
    && unzip -q raxml-ng_v${RAXMLNG}_linux_x86_64.zip \
    && mv raxml-ng /usr/local/bin/raxml-ng \
    && chmod +x /usr/local/bin/raxml-ng \
    && rm -r raxml-ng_v${RAXMLNG}_linux_x86_64.zip

# Install tbl2asn, version 2023-07-13
# Important Announcement:
# Source: ftp://ftp.ncbi.nih.gov/toolbox/ncbi_tools/converters/by_program/tbl2asn/README
# tbl2asn is no longer available for download. We encourage you
# to check out our updated version table2asn
# at https://ftp.ncbi.nlm.nih.gov/asn1-converters/by_program/table2asn/
# See its documentation at
# https://ftp.ncbi.nih.gov/toolbox/ncbi_tools/converters/by_program/table2asn_GFF/DOCUMENTATION/table2asn_readme.txt
RUN wget2 -q --force-progress --no-check-certificate \
    https://ftp.ncbi.nlm.nih.gov/toolbox/ncbi_tools/converters/versions/2023-07-13/by_program/tbl2asn/linux64.tbl2asn.gz \
    && gunzip linux64.tbl2asn.gz \
    && mv linux64.tbl2asn /usr/local/bin/tbl2asn \
    && chmod +x /usr/local/bin/tbl2asn

# Install AIRR reference libraries
RUN --mount=type=secret,id=github_token,env=GITHUB_PAT echo "GitHub token: $([ -n "$GITHUB_PAT" ] && echo set || echo not set)" \
    && AIRR_PY=$(versions get -n airr-py) \
    && AIRR_R=$(versions get -n airr-r) \
    # && pip3 install airr==${AIRR_PY} \
    && pip3 install -e "git+https://github.com/airr-community/airr-standards.git@v${AIRR_PY}#egg=airr&subdirectory=lang/python" \
    # && Rscript -e "devtools::install_version('airr', '${AIRR_R}', quiet=FALSE, clean=TRUE)" \
    && Rscript -e "devtools::install_github('airr-community/airr-standards', ref='v${AIRR_R}', subdir='lang/R', upgrade='never')" \
    && Rscript -e "library('airr', character.only = TRUE)"

# Install presto
ARG PRESTO_COMMIT
RUN PACKAGE="presto" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${PRESTO_COMMIT}" \
    && pip3 install --no-cache-dir /tmp/${PACKAGE} \
    && builds write -n ${PACKAGE} -v "$(pip3 show ${PACKAGE} | sed -n 's/^Version: //p') ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Install changeo
ARG CHANGEO_COMMIT
RUN PACKAGE="changeo" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${CHANGEO_COMMIT}" \
    && pip3 install --no-cache-dir /tmp/${PACKAGE} \
    && builds write -n ${PACKAGE} -v "$(pip3 show ${PACKAGE} | sed -n 's/^Version: //p') ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Install immvoke
RUN IMMVOKE=$(versions get -n immvoke) \
    && pip3 install --no-cache-dir immvoke==${IMMVOKE}

# Install alakazam
ARG ALAKAZAM_COMMIT
# Token: install_deps checks installed GitHub packages (airr) through the GitHub API.
RUN --mount=type=secret,id=github_token,env=GITHUB_PAT echo "GitHub token: $([ -n "$GITHUB_PAT" ] && echo set || echo not set)" \
    && PACKAGE="alakazam" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${ALAKAZAM_COMMIT}" \
    && rinstall -p /tmp/${PACKAGE} -u never \
    && Rscript -e "library('${PACKAGE}', character.only = TRUE)" \
    && builds write -n ${PACKAGE} -v "$(Rscript -e "cat(as.character(packageVersion('${PACKAGE}')))") ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Install shazam
ARG SHAZAM_COMMIT
# Token: install_deps checks installed GitHub packages (airr) through the GitHub API.
RUN --mount=type=secret,id=github_token,env=GITHUB_PAT echo "GitHub token: $([ -n "$GITHUB_PAT" ] && echo set || echo not set)" \
    && PACKAGE="shazam" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${SHAZAM_COMMIT}" \
    && rinstall -p /tmp/${PACKAGE} -u never \
    && Rscript -e "library('${PACKAGE}', character.only = TRUE)" \
    && builds write -n ${PACKAGE} -v "$(Rscript -e "cat(as.character(packageVersion('${PACKAGE}')))") ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Install tigger
ARG TIGGER_COMMIT
# Token: install_deps checks installed GitHub packages (airr) through the GitHub API.
RUN --mount=type=secret,id=github_token,env=GITHUB_PAT echo "GitHub token: $([ -n "$GITHUB_PAT" ] && echo set || echo not set)" \
    && PACKAGE="tigger" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${TIGGER_COMMIT}" \
    && rinstall -p /tmp/${PACKAGE} -u never \
    && Rscript -e "library('${PACKAGE}', character.only = TRUE)" \
    && builds write -n ${PACKAGE} -v "$(Rscript -e "cat(as.character(packageVersion('${PACKAGE}')))") ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Install SCOPer
ARG SCOPER_COMMIT
# Token: install_deps checks installed GitHub packages (airr) through the GitHub API.
RUN --mount=type=secret,id=github_token,env=GITHUB_PAT echo "GitHub token: $([ -n "$GITHUB_PAT" ] && echo set || echo not set)" \
    && PACKAGE="scoper" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${SCOPER_COMMIT}" \
    && rinstall -p /tmp/${PACKAGE} -u never \
    && Rscript -e "library('${PACKAGE}', character.only = TRUE)" \
    && builds write -n ${PACKAGE} -v "$(Rscript -e "cat(as.character(packageVersion('${PACKAGE}')))") ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Install dowser
ARG DOWSER_COMMIT
# Token: install_deps checks installed GitHub packages (airr) through the GitHub API.
RUN --mount=type=secret,id=github_token,env=GITHUB_PAT echo "GitHub token: $([ -n "$GITHUB_PAT" ] && echo set || echo not set)" \
    && PACKAGE="dowser" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${DOWSER_COMMIT}" \
    && rinstall -p /tmp/${PACKAGE} -u never \
    && Rscript -e "library('${PACKAGE}', character.only = TRUE)" \
    && builds write -n ${PACKAGE} -v "$(Rscript -e "cat(as.character(packageVersion('${PACKAGE}')))") ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Install enchantr
ARG ENCHANTR_COMMIT
# Token: enchantr's Remotes (piglet) are resolved through the GitHub API.
RUN --mount=type=secret,id=github_token,env=GITHUB_PAT echo "GitHub token: $([ -n "$GITHUB_PAT" ] && echo set || echo not set)" \
    && PACKAGE="enchantr" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${ENCHANTR_COMMIT}" \
    && rinstall -p /tmp/${PACKAGE} -u never \
    && Rscript -e "library('${PACKAGE}', character.only = TRUE)" \
    && builds write -n ${PACKAGE} -v "$(Rscript -e "cat(as.character(packageVersion('${PACKAGE}')))") ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Install prestor
# Note: Package ‘captioner’ was removed from the CRAN repository.
# Archived on 2023-08-18
ARG PRESTOR_COMMIT
# Token: install_github (captioner).
RUN --mount=type=secret,id=github_token,env=GITHUB_PAT echo "GitHub token: $([ -n "$GITHUB_PAT" ] && echo set || echo not set)" \
    && PACKAGE="prestor" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/prestor /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${PRESTOR_COMMIT}" \
    && Rscript -e "devtools::install_github('adletaw/captioner')" \
    && rinstall -p /tmp/${PACKAGE} -u never \
    && Rscript -e "library('${PACKAGE}', character.only = TRUE)" \
    && builds write -n ${PACKAGE} -v "$(Rscript -e "cat(as.character(packageVersion('${PACKAGE}')))") ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Install IgPhyML
RUN IGPHYML=$(versions get -n igphyml) \
    && wget2 -q --force-progress --no-check-certificate \
       https://github.com/immcantation/igphyml/archive/refs/tags/${IGPHYML}.tar.gz -O igphyml-${IGPHYML}.tar.gz \
    && mkdir -p /usr/local/share/igphyml \
    && bsdtar -zxf igphyml-${IGPHYML}.tar.gz -C /usr/local/share/igphyml --strip-components 1 \
    && sed -i 's/t_tree \*Make_Tree();/t_tree *Make_Tree(int n_otu);/' /usr/local/share/igphyml/src/utilities.h \
    && (cd /usr/local/share/igphyml && ./make_phyml_blas_omp) \
    && rm -r igphyml-${IGPHYML}.tar.gz

# Install rdi
# From CRAN: the Bitbucket repository (cbolen1/rdicore) was deactivated
# (403, December 2026). CRAN has the same version, 1.0.0.
RUN RDI=$(versions get -n rdi) \
    && Rscript -e "devtools::install_version('rdi', '${RDI}', quiet=FALSE, clean=TRUE, upgrade='never')" \
    && Rscript -e "library('rdi', character.only = TRUE)"

# Install RAbHIT
RUN RABHIT=$(versions get -n rabhit) \
    && Rscript -e "devtools::install_version('rabhit', '${RABHIT}', quiet=FALSE, clean=TRUE, upgrade = 'never')" \
    && Rscript -e "library('rabhit', character.only = TRUE)" 

# Install piglet
RUN PIGLET=$(versions get -n piglet) \
    && Rscript -e "devtools::install_version('piglet', '${PIGLET}', quiet=FALSE, clean=TRUE, upgrade='never')" \
    && Rscript -e "library('piglet', character.only = TRUE)"

# Install Seurat
RUN SEURAT=$(versions get -n seurat) \
    && Rscript -e "devtools::install_version('Seurat', '${SEURAT}', quiet=FALSE, clean=TRUE, upgrade='never')" \
    && Rscript -e "library('Seurat', character.only = TRUE)"

# Install receptor-utils
RUN RECEPTOR_UTILS=$(versions get -n receptor-utils) \
    && pip3 install receptor-utils==${RECEPTOR_UTILS}

# Reference data from the refs stage (~18 MB). `refs` in `builds report` is
# the download date written by fetch_imgtdb.sh to IMGT.yaml.
COPY --from=refs /usr/local/share/germlines /usr/local/share/germlines
COPY --from=refs /usr/local/share/igblast /usr/local/share/igblast
COPY --from=refs /usr/local/share/phix /usr/local/share/phix
RUN builds write -n refs -v "$(sed -n 's/^date: *//p' /usr/local/share/germlines/imgt/IMGT.yaml)"

# Setup environment
ENV PATH="${PATH}:/usr/local/share/igphyml/src"

# Setup users and permissions
RUN useradd magus -u 1000 -g users \
    && echo "magus ALL=(root) NOPASSWD:ALL" > /etc/sudoers.d/magus \
    && chmod 0440 /etc/sudoers.d/magus \
    && echo "umask 000" >> /home/magus/.bashrc \
    && echo "umask 000" >> /root/.bashrc
# USER magus

# Protocol data, utility scripts and pipelines from the immcantation repo.
# Near the end on purpose: IMMCANTATION_COMMIT changes with every commit,
# so this step and every step after it are rebuilt each time; the package
# and tool steps above stay cached. No step above uses these files.
ARG IMMCANTATION_COMMIT
RUN PACKAGE="immcantation" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${IMMCANTATION_COMMIT}" \
    && pipelines copy -s /tmp/${PACKAGE}/pipelines/ -t /usr/local/bin/ \
    && mv /tmp/${PACKAGE}/scripts/* /usr/local/bin/ \
    && mv /tmp/${PACKAGE}/protocols /usr/local/share/protocols \
    && builds write -n ${PACKAGE} -v "$(versions get -n immcantation) ($(git -C /tmp/${PACKAGE} rev-parse --short=12 HEAD))" \
    && rm -r /tmp/${PACKAGE}

# Build date. Last step, so a cached build still records when it was built.
ARG BUILD_DATE
RUN builds write -n date -v "${BUILD_DATE}"

CMD ["printf", "%s\n", \
     "Version information:", \
     "  versions report", \
     "Build stamps:", \
     "  builds report", \
     "Description of available pipelines:", \
     "  pipelines report"]

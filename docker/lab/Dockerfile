ARG BASE_TAG=devel
ARG RS_USER=magus
ARG UID=1000
ARG GID=100
FROM immcantation/suite:${BASE_TAG}
LABEL maintainer="Susanna Marquez [susanna.marquez@yale.edu]" \
      description="Immcantation + RStudio"

ARG BASE_TAG
ARG RS_USER
ARG UID
ARG GID
ENV RS_USER=$RS_USER

USER magus

RUN Rscript -e "dir.create(path = Sys.getenv('R_LIBS_USER'), showWarnings = FALSE, recursive = TRUE)"

###### RStudio #######
USER root

# Needed for RStudio server to open DESCRIPTION AND NAMESPACE
# Missing will yield error "File is binary rather than text so 
# cannot be opened by the source editor"
RUN echo "excludepkgs=packagename" /etc/dnf/dnf.conf
RUN dnf install -y \
            chkconfig \
            file \
            procps \
            pwgen \
            R-rstudioapi
RUN wget https://download2.rstudio.org/server/rhel9/x86_64/rstudio-server-rhel-2025.05.1-513-x86_64.rpm \
    && dnf install -y rstudio-server-rhel-2025.05.1-513-x86_64.rpm \
    && rm rstudio-server-rhel-2025.05.1-513-x86_64.rpm
ARG R_REPO="https://cloud.r-project.org/"
ARG R_DEPS="c('readxl', \
              'shiny', \
              'rstudioapi')"
RUN echo "options(repos='${R_REPO}')" >> /usr/lib64/R/library/base/R/Rprofile \
    && mkdir -p /usr/share/doc/R/html \
    && Rscript -e "install.packages(${R_DEPS}, clean=TRUE)"
  
## Make RStudio compatible with case when R is built from source
## (and thus is at /usr/local/bin/R), because RStudio doesn't obey
## path if a user apt-get installs a package    
RUN R_BIN=$(which R) \
    && mkdir -p /etc/rstudio \
    && echo "rsession-which-r=${R_BIN}" > /etc/rstudio/rserver.conf

#RUN cp /usr/lib/systemd/system/rstudio-server.service /etc/systemd/system/rstudio-server.service \
#   && sed -i '/Type=forking/a StartLimitIntervalSec=0' /etc/systemd/system/rstudio-server.service
# Create rstudio user
# useradd ${RS_USER} -u ${UID} --non-unique \
RUN PASSWD=$(pwgen 16 1) \
    && echo "${RS_USER}:${PASSWD}" | chpasswd \
    && usermod -G ${GID} ${RS_USER} \
    && echo "setwd('~/notebooks')" > /home/${RS_USER}/.Rprofile \
    && echo "if (Sys.getenv('RSTUDIO_TERM') != '') { rstudioapi::filesPaneNavigate(getwd())}" >> /home/${RS_USER}/.Rprofile \
    && touch /etc/rstudio/rsession.conf \
    && echo "session-default-working-dir=~/notebooks" >> /etc/rstudio/rsession.conf \
    && echo "session-default-new-project-dir=~/notebooks" >>  /etc/rstudio/rsession.conf

# Fix for ERROR system error 13 (Permission denied) 
RUN mkdir -p /home/${RS_USER}/.local/share/rstudio \
    && chown -R ${RS_USER}:${GID} /home/${RS_USER}

COPY rstudio-server.sh /usr/bin/rstudio-server.sh
COPY run-rstudio.sh /usr/bin/run-rstudio.sh

RUN chmod +x /usr/bin/run-rstudio.sh
RUN chmod +x /usr/bin/rstudio-server.sh
RUN mkdir -p /var/log/rstudio-server
RUN export PATH=$PATH:/usr/local/bin

###### End RStudio #######

###### Tutorials #######

# Create databases without this allele, for tigger to be able to find it in the tutorial
RUN cp -r /usr/local/share/germlines/imgt /usr/local/share/germlines/imgt_test_tigger && \
    cp -r /usr/local/share/igblast /usr/local/share/igblast_test_tigger && \
    sudo sed -i -e '/IGHV3-20\*04/{N;d;}' /usr/local/share/igblast_test_tigger/fasta/imgt_human_ig_v.fasta && \
    sed -i -e '/IGHV3-20\*04/{N;d;}' /usr/local/share/germlines/imgt_test_tigger/human/vdj/imgt_human_IGHV.fasta && \
    imgt2igblast.sh -i /usr/local/share/germlines/imgt_test_tigger -o /usr/local/share/igblast_test_tigger

ENV HOME=/home/${RS_USER}
ENV NB_USER=${RS_USER}
 
RUN mkdir ${HOME}/notebooks && \
    mkdir ${HOME}/data && \
    mkdir ${HOME}/results

# Get notebooks from repo
# IMMCANTATION_COMMIT: commit to take the tutorials from (devel only; empty
# means master for devel, the tag from Version.yaml for a release). Set by
# the GitHub Actions workflow, so a cached build still gets new tutorials.
ARG IMMCANTATION_COMMIT
RUN PACKAGE="immcantation" \
    && rm -rf /tmp/${PACKAGE} \
    && git clone https://github.com/immcantation/${PACKAGE} /tmp/${PACKAGE} \
    && versions update -n ${PACKAGE} -r /tmp/${PACKAGE} -d immcantation -c "${IMMCANTATION_COMMIT}" \
    && mv /tmp/${PACKAGE}/training/*.[Rr]md ${HOME}/notebooks/. \
    && mv /tmp/${PACKAGE}/training/assets ${HOME}/notebooks/ \
    && rm -rf /tmp/${PACKAGE}

# Download Zenodo data
# Files are fetched individually: Zenodo's /files-archive endpoint
# no longer works for these records (returns 403/404).
# Intro
RUN cd ${HOME}/data && \
    for f in input.fasta; do \
        wget2 -v -O "${f}" "https://zenodo.org/api/records/10046916/files/${f}/content" || exit 1; \
    done
# 10x
RUN cd ${HOME}/data && \
    for f in BCR_data.tsv filtered_contig.fasta filtered_contig_annotations.csv \
             BCR.data_08112023.rds GEX.data_08112023.rds BCR_data_sample1.tsv; do \
        wget2 -v -O "${f}" "https://zenodo.org/api/records/10028129/files/${f}/content" || exit 1; \
    done


RUN chown -R ${RS_USER}:${GID} ${HOME}/notebooks \
    && chown -R ${RS_USER}:${GID} ${HOME}/data \
    && chown -R ${RS_USER}:${GID} ${HOME}/results

##### End Tutorials ########

##### Sphinx #######
RUN pip install sphinx sphinx_rtd_theme jupytext nbsphinx nbsphinx_link ipykernel

# Build date. Last build step, so a cached build still records when it was
# built; replaces the date inherited from suite. Empty if unset
# (`make build` sets it).
ARG BUILD_DATE
RUN builds write -n date -v "${BUILD_DATE}"

VOLUME ${HOME}/results
# WORKDIR ${HOME}/notebooks
ENV PASSWORD rstudio
CMD ["/usr/bin/run-rstudio.sh"]
# TODO https://stackoverflow.com/questions/25281992/alternatives-to-ssh-x11-forwarding-for-docker-containers/25334301#25334301
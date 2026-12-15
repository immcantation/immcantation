# Build and check the Immcantation images in one BuildKit run.
#
# Each child builds FROM the parent target of the same run (`contexts`), not
# from Docker Hub, and nothing is pushed or loaded in between (unless
# BASE_CONTEXT/SUITE_CONTEXT point to a published parent, see below). Used by the
# build-only runs of .github/workflows/docker.yml (manual runs and pull
# requests), which can't push a parent for the next job to use. Publishing
# runs and `make build` don't use this file.
#
# Local use, from this folder (builds the parents too):
#   docker buildx bake check-suite
#   docker buildx bake --print check     # show the resolved configuration
#
# Note: HCL interpolates "${...}". Shell variables in the inline Dockerfiles
# below are written without braces ($p) to avoid that.

variable "TAG" {
  default = "devel"
}

variable "BUILD_DATE" {
  default = ""
}

# Empty: master for devel, the tag for a release (see suite/Dockerfile).
variable "IMMCANTATION_COMMIT" {
  default = ""
}

# Any new value makes suite's refs stage download the references again.
variable "REFS_REFRESH" {
  default = ""
}

# Where a child's parent comes from. Default: built in this run. The
# workflow sets docker-image://immcantation/<parent>:devel when the parent is
# unchanged, so e.g. a lab-only change doesn't rebuild suite.
variable "BASE_CONTEXT" {
  default = "target:base"
}

variable "SUITE_CONTEXT" {
  default = "target:suite"
}

target "_common" {
  args = {
    BASE_TAG            = TAG
    BUILD_DATE          = BUILD_DATE
    IMMCANTATION_COMMIT = IMMCANTATION_COMMIT
    REFS_REFRESH        = REFS_REFRESH
  }
}

########## Images

target "base" {
  inherits   = ["_common"]
  context    = "base"
  tags       = ["immcantation/base:${TAG}"]
  cache-from = ["type=registry,ref=immcantation/base:buildcache"]
}

target "suite" {
  inherits   = ["_common"]
  context    = "suite"
  contexts = {
    "immcantation/base:${TAG}" = BASE_CONTEXT
    # The fetch scripts for the refs stage, from this checkout.
    scripts = "../scripts"
  }
  tags       = ["immcantation/suite:${TAG}"]
  cache-from = ["type=registry,ref=immcantation/suite:buildcache"]
}

target "lab" {
  inherits   = ["_common"]
  context    = "lab"
  contexts   = { "immcantation/suite:${TAG}" = SUITE_CONTEXT }
  tags       = ["immcantation/lab:${TAG}"]
  cache-from = ["type=registry,ref=immcantation/lab:buildcache"]
}

# test is devel only, and copies its reference data from suite (SUITE_TAG).
target "test" {
  inherits = ["_common"]
  context  = "test"
  contexts = {
    "immcantation/base:${TAG}"  = BASE_CONTEXT
    "immcantation/suite:${TAG}" = SUITE_CONTEXT
  }
  tags       = ["immcantation/test:${TAG}"]
  cache-from = ["type=registry,ref=immcantation/test:buildcache"]
}

########## Checks (plan: Workflow design -> Verification)
# Each runs inside BuildKit on top of its image and fails the build if a
# check fails. Output is cacheonly: nothing is exported or loaded.

target "check-base" {
  contexts          = { image = "target:base" }
  output            = ["type=cacheonly"]
  dockerfile-inline = <<EOT
FROM image
RUN versions -h > /dev/null \
    && builds -h > /dev/null \
    && pipelines -h > /dev/null \
    && R --version | head -1 \
    && python3 --version
EOT
}

target "check-suite" {
  contexts          = { image = "target:suite" }
  output            = ["type=cacheonly"]
  dockerfile-inline = <<EOT
FROM image
RUN versions report \
    && builds report \
    && for p in immcantation presto changeo alakazam shazam tigger scoper dowser enchantr prestor; do \
         builds report | grep -Eq "^$p: .+ \([0-9a-f]{12}\)$" \
           || { echo "builds report: no '$p: <version> (<commit>)' line"; exit 1; }; \
       done \
    && builds report | grep -Eq '^refs: [0-9]{4}\.[0-9]{2}\.[0-9]{2}$' \
    && builds report | grep -Eq '^date: .+' \
    && ls /usr/local/share/igblast/database/imgt_human_ig_v.* > /dev/null \
    && ls /usr/local/share/germlines/imgt/human/vdj > /dev/null
EOT
}

target "check-lab" {
  contexts          = { image = "target:lab" }
  output            = ["type=cacheonly"]
  dockerfile-inline = <<EOT
FROM image
RUN ls /home/magus/notebooks/*.Rmd \
    && Rscript -e 'for (p in c("alakazam", "shazam", "tigger", "scoper", "dowser", "enchantr")) suppressPackageStartupMessages(library(p, character.only = TRUE))' \
    && builds report | grep -Eq '^date: .+'
EOT
}

target "check-test" {
  contexts          = { image = "target:test" }
  output            = ["type=cacheonly"]
  dockerfile-inline = <<EOT
FROM image
RUN builds report \
    && builds report | grep -Eq '^immcantation: .+ \([0-9a-f]{12}\)$' \
    && builds report | grep -Eq '^refs: [0-9]{4}\.[0-9]{2}\.[0-9]{2}$' \
    && ls /usr/local/share/igblast/database/imgt_human_ig_v.* > /dev/null
EOT
}

group "check" {
  targets = ["check-base", "check-suite", "check-lab", "check-test"]
}

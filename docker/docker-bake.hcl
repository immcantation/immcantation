# Build and check the Immcantation images in one BuildKit run.
#
# Each child builds FROM the parent target of the same run (`contexts`), not
# from Docker Hub, and nothing is pushed or loaded in between (unless
# BASE_CONTEXT/SUITE_CONTEXT point to a published parent, see below). Used by
# the pull request runs of .github/workflows/docker.yml, which can't push a
# parent for the next job to use. The publishing jobs (one per image) and
# `make build` don't use this file; they share the check scripts in checks/.
#
# Local use, from this folder (builds the parents too):
#   docker buildx bake check-suite
#   docker buildx bake --print check     # show the resolved configuration
#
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
  secret = ["id=github_token,env=GITHUB_TOKEN"]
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
# Each runs the image's script from checks/ inside BuildKit, on top of its
# image, and fails the build if a check fails. The publishing jobs run the
# same scripts on the image before pushing it. Output is cacheonly: nothing
# is exported or loaded.

target "_check" {
  output = ["type=cacheonly"]
}

target "check-base" {
  inherits          = ["_check"]
  contexts          = { image = "target:base", checks = "checks" }
  dockerfile-inline = "FROM image\nRUN --mount=type=bind,from=checks,target=/checks bash /checks/base.sh\n"
}

target "check-suite" {
  inherits          = ["_check"]
  contexts          = { image = "target:suite", checks = "checks" }
  dockerfile-inline = "FROM image\nRUN --mount=type=bind,from=checks,target=/checks bash /checks/suite.sh\n"
}

target "check-lab" {
  inherits          = ["_check"]
  contexts          = { image = "target:lab", checks = "checks" }
  dockerfile-inline = "FROM image\nRUN --mount=type=bind,from=checks,target=/checks bash /checks/lab.sh\n"
}

target "check-test" {
  inherits          = ["_check"]
  contexts          = { image = "target:test", checks = "checks" }
  dockerfile-inline = "FROM image\nRUN --mount=type=bind,from=checks,target=/checks bash /checks/test.sh\n"
}

group "check" {
  targets = ["check-base", "check-suite", "check-lab", "check-test"]
}

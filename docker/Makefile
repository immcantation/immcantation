
# Immcantation Docker Makefile

# bash with pipefail, so a failed docker build fails the recipe
# even though its output is piped to tee
SHELL := /bin/bash
.SHELLFLAGS := -o pipefail -c

.PHONY: build clean release help
help:
	@echo "=================================="
	@echo "   Immcantation Docker Makefile   "
	@echo "=================================="
	@echo ""
	@echo "This Makefile is used to build the Immcantation Docker images."
	@echo "It provides:"
	@echo "  - a generic build target for any supported image"
	@echo "  - a release target to build base, suite and lab"
	@echo "  - a clean target to delete the log files"
	@echo ""
	@echo "Usage: make build IMAGE=<image> [TAG=<tag>] [NO_CACHE=1]"
	@echo "       make release [TAG=<tag>] [NO_CACHE=1]"
	@echo "Default values: TAG=devel, NO_CACHE=0 (build uses cache by default)"
	@echo "NO_CACHE=1 adds --no-cache: every step runs again. It doesn't"
	@echo "rebuild the parent image or pull a newer one (BUILD_OPTS=--pull)."
	@echo "BUILD_DATE: recorded in 'builds report'. Default: now."
	@echo "REFS_REFRESH: when it changes, suite re-downloads its reference data"
	@echo "  (IgBLAST databases, IMGT, PhiX); otherwise the cached copy is kept."
	@echo "  Default: the current half-month, YYYY-MM-a (days 1-15) or YYYY-MM-b"
	@echo "  (16 to end), e.g. 2026-12-a, so references are at most ~15 days old."
	@echo "  Force a refresh with REFS_REFRESH=<new value>."
	@echo "Possible IMAGE values: base, suite, lab, test"
	@echo "test is devel only (package CI): make build IMAGE=test"
	@echo ""
	@echo "Examples:"
	@echo "  make build IMAGE=base TAG=devel NO_CACHE=1"
	@echo "  make release                    # base, suite, lab with TAG=devel"
	@echo "  make release TAG=4.9.0          # base, suite, lab with TAG=4.9.0"
	@echo "  make clean"

TAG ?= devel
BUILD_OPTS ?=
# Build args, with the same values the GitHub Actions workflow uses for
# devel builds.
#
# BUILD_DATE: the build time, written by the last step of suite/Dockerfile
# and shown by `builds report`.
#
# REFS_REFRESH: decides when suite downloads its reference data again.
# The downloads (IgBLAST databases, IMGT germlines, PhiX, IgBLAST patch) sit
# at the end of suite/Dockerfile, after `ARG REFS_REFRESH`. Docker reuses
# those cached steps as long as the value is unchanged, and re-runs them
# (fresh downloads) when it changes. The value itself means nothing beyond
# that; it is also recorded as `refs` in `builds report`.
# Default: the half-month, YYYY-MM-a (days 1-15) or YYYY-MM-b (16 to end),
# so the first build in each half-month refreshes the references.
# To force a refresh now, pass any new value: make build ... REFS_REFRESH=now
BUILD_DATE ?= $(shell date +'%Y-%m-%d %T %Z')
REFS_REFRESH ?= $(shell if [ $$(date +%d) -le 15 ]; \
                        then date +%Y-%m-a; else date +%Y-%m-b; fi)
NO_CACHE_ARG =
ifeq ($(NO_CACHE),1)
  NO_CACHE_ARG = --no-cache
endif

build:
	@if [ -z "$(IMAGE)" ]; then \
	  echo "Error: IMAGE variable not set."; \
	  echo "Usage: make build IMAGE=base [TAG=...] [NO_CACHE=1]"; \
	  exit 1; \
	fi
	@case " $(IMAGE) " in \
	  " base "|" suite "|" lab "|" test ") ;; \
	  *) echo "Error: IMAGE must be one of: base, suite, lab, test"; exit 1 ;; \
	esac
	@docker build $(IMAGE)/. \
	  -f $(IMAGE)/Dockerfile \
	  -t immcantation/$(IMAGE):$(TAG) \
	  $(NO_CACHE_ARG) \
	  --network=host \
	  --progress=plain \
	  --build-arg BASE_TAG=$(TAG) \
	  --build-arg BUILD_DATE="$(BUILD_DATE)" \
	  --build-arg REFS_REFRESH=$(REFS_REFRESH) \
	  $(BUILD_OPTS) \
	  2>&1 | tee $(IMAGE)-$(TAG).log

# test is not released: it is devel only (the package repos' CI image).
release:
	$(MAKE) build IMAGE=base \
	  && $(MAKE) build IMAGE=suite \
	  && $(MAKE) build IMAGE=lab

clean:
	rm -f base-*.log suite-*.log lab-*.log test-*.log

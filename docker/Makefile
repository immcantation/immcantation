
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
# BUILD_DATE: the build time, written by the last step of the suite, lab
# and test Dockerfiles and shown by `builds report`. The GitHub Actions
# workflow sets it the same way.
BUILD_DATE ?= $(shell date +'%Y-%m-%d %T %Z')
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
	  $(BUILD_OPTS) \
	  2>&1 | tee $(IMAGE)-$(TAG).log

# test is not released: it is devel only (the package repos' CI image).
release:
	$(MAKE) build IMAGE=base \
	  && $(MAKE) build IMAGE=suite \
	  && $(MAKE) build IMAGE=lab

clean:
	rm -f base-*.log suite-*.log lab-*.log test-*.log

#!/usr/bin/env bash
# Checks run inside immcantation/base before it is published (and in PR
# builds, through docker-bake.hcl). Not `versions report` / `builds report`:
# base has no /Version.yaml or /Build.yaml.
set -eu
versions -h > /dev/null
builds -h > /dev/null
pipelines -h > /dev/null
R --version | head -1
python3 --version

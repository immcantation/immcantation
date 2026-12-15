#!/usr/bin/env bash
# Checks run inside immcantation/test before it is published (and in PR
# builds, through docker-bake.hcl).
set -eu
builds report
builds report | grep -Eq '^immcantation: .+ \([0-9a-f]{12}\)$'
builds report | grep -Eq '^refs: [0-9]{4}\.[0-9]{2}\.[0-9]{2}$'
ls /usr/local/share/igblast/database/imgt_human_ig_v.* > /dev/null

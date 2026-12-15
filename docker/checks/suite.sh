#!/usr/bin/env bash
# Checks run inside immcantation/suite before it is published (and in PR
# builds, through docker-bake.hcl).
set -eu
versions report
builds report
for p in immcantation presto changeo alakazam shazam tigger scoper dowser enchantr prestor; do
    builds report | grep -Eq "^$p: .+ \([0-9a-f]{12}\)$" \
        || { echo "builds report: no '$p: <version> (<commit>)' line"; exit 1; }
done
builds report | grep -Eq '^refs: [0-9]{4}\.[0-9]{2}\.[0-9]{2}$'
builds report | grep -Eq '^date: .+'
ls /usr/local/share/igblast/database/imgt_human_ig_v.* > /dev/null
ls /usr/local/share/germlines/imgt/human/vdj > /dev/null

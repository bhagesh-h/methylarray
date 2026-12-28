#!/usr/bin/env bash
# Renders the workflow diagram and checks that every process of the pipeline has a
# station (%%metro process: lines of assets/metro_map.mmd). Run by a prek hook, so
# a new module fails the commit until it is on the map or in the list below.
set -euo pipefail

# Processes without a station: caches, input checks, tables for other steps, and options
unmapped='^(SESAME_CACHE|KYCG_CACHE|IDAT_CHECK|SAMPLEQC_SUMMARY|MEQTL_PREPARE|CELLTYPES_REFERENCE|REFACTOR_COMPONENTS|EXPORT_GEO)$'

processes="$(mktemp)"
trap 'rm -f "$processes"' EXIT
grep -rhoE '^process [A-Z0-9_]+' modules --include=main.nf | cut -d' ' -f2 | sort -u > "$processes"
# The check also fails when a process has several stations, which is right here: the
# stations are tools, and one process can run two of them. So only that case is accepted.
if ! report="$(nf-metro check-mapping assets/metro_map.mmd --processes "$processes" --ignore "$unmapped" 2>&1)"; then
    if grep -qE 'no station \(invisible\)|matching no process \(stale\)' <<< "$report" ||
        ! grep -q 'matching more than one station' <<< "$report"; then
        echo "$report"
        exit 1
    fi
fi
nf-metro render assets/metro_map.mmd -o docs/images/metro_map.svg --embed-font --validate

#!/usr/bin/env bash
# The whole gvcal pipeline: chr22 first (for timing), then genome-wide.
#
#   scripts/run_full.sh config/local.yaml            # chr22, then everything
#   scripts/run_full.sh config/local.yaml --chr22    # stop after the chr22 timing run
#   scripts/run_full.sh --fixture                    # the synthetic fixture, into ./gvcal_fixture_out
#
# Long: run detached on the server, e.g.
#   nohup scripts/run_full.sh config/local.yaml > gvcal_full.log 2>&1 &
# Every stage is resumable: the census caches each chunk, so a rerun continues where it stopped.
set -euo pipefail

if [[ "${1:-}" == "--fixture" ]]; then
  CFG="tests/fixtures/fixture.yaml"
  OUT=(--out ./gvcal_fixture_out)
  shift
else
  CFG="${1:?usage: run_full.sh <config.yaml> [--chr22] | --fixture}"
  OUT=()
  shift
fi
CHR22_ONLY=0
[[ "${1:-}" == "--chr22" ]] && CHR22_ONLY=1

step() { echo; echo "=== $(date -u +%FT%TZ) gvcal $*"; }
G=(--config "$CFG" "${OUT[@]}")

step validate;        gvcal validate
step doctor;          gvcal doctor "${G[@]}"
step panel;           gvcal panel "${G[@]}"
step labels;          gvcal labels "${G[@]}"
if [[ "$CFG" != "tests/fixtures/fixture.yaml" ]]; then
  step "census chr22";  time gvcal census "${G[@]}" --region chr22
  if [[ $CHR22_ONLY == 1 ]]; then
    step "spread/power/gates/report on chr22 only"
    gvcal spread "${G[@]}"; gvcal power "${G[@]}"; gvcal gates "${G[@]}"; gvcal report "${G[@]}"
    exit 0
  fi
fi
step "census genome-wide"; time gvcal census "${G[@]}"
step kinship;         gvcal kinship "${G[@]}"
step spread;          gvcal spread "${G[@]}"
step power;           gvcal power "${G[@]}"
step gates;           gvcal gates "${G[@]}"
step report;          gvcal report "${G[@]}"

#!/bin/sh
set -eu
cd "$(dirname "$0")"
for test in AHDC_GNN_Step[BC]_v1_1/tests/check_*.py; do
  python3 -B "$test"
done

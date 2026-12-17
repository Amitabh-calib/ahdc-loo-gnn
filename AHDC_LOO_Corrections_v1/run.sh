#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
case "${1:-}" in
 --status) sh "$here/loo/run.sh" --status; exec sh "$here/fits/run.sh" --status ;;
 --check|--run|--resume|--loo-only|--fits-only) (cd "$here" && sha256sum --quiet -c SHA256SUMS.txt) ;;
 *) echo 'Choose --check, --run, --resume, --loo-only, --fits-only or --status'; exit 2 ;;
esac
case "$1" in
 --check) exec sh "$here/loo/run.sh" --check ;;
 --loo-only) exec sh "$here/loo/run.sh" --run ;;
 --fits-only) exec sh "$here/fits/run.sh" --run ;;
 --run|--resume) sh "$here/loo/run.sh" "$1"; exec sh "$here/fits/run.sh" "$1" ;;
esac

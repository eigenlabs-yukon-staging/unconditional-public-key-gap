#!/bin/sh
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
cc -O3 -Wall -Wextra -o "$TMP/sums" "$DIR/sums.c"
python3 -B "$DIR/check.py" "$TMP/sums" "$@"

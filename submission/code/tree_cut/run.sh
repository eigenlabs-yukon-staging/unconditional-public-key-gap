#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cc -O3 -std=c11 -Wall -Wextra -o "$tmp/sums" sums.c
python3 -B check.py "$tmp/sums" "$@"

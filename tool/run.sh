#!/bin/sh
set -eu

if [ "$#" -ne 3 ]; then
    echo "usage: run.sh <proteomes.tar> <out.tsv> <threads>" >&2
    exit 2
fi

HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec "$HERE/sylvanog" "$1" "$2" "$3"

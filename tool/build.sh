#!/bin/sh
set -eu

HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
${CXX:-g++} -O3 -DNDEBUG -std=c++20 -pthread \
    "$HERE/sylvanog.cpp" -o "$HERE/sylvanog"

#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cxx=${CXX:-c++}
"$cxx" -O3 -std=c++17 -pthread -static-libstdc++ -static-libgcc -o "$here/treebuild" "$here/main.cpp" -lm

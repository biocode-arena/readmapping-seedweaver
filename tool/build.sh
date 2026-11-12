#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd -- "$(dirname -- "$0")" && pwd)
exec g++ -O3 -DNDEBUG -std=c++17 -march=native -fopenmp -pthread "$HERE/map.cpp" -o "$HERE/map"

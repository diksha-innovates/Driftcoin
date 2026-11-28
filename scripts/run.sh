#!/usr/bin/env bash
set -e
cd "$(dirname "$0")/.."
mkdir -p build
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release > /dev/null
cmake --build build -j > /dev/null
echo "Build complete. Running Driftcoin..."
echo
./build/driftcoin

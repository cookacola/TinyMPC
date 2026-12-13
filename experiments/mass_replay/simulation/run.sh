#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
out=experiments/mass_replay/simulation
g++ -O3 -DNDEBUG -DTINY_USE_FLOAT -std=c++17 -Iinclude/Eigen -Isrc "$out/benchmark.cpp" src/tinympc/admm.cpp src/tinympc/tiny_api.cpp src/tinympc/rho_benchmark.cpp src/tinympc/model_cache_grid.cpp -o "$out/mass_benchmark"
"$out/mass_benchmark" "$out"

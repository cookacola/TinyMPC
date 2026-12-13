#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
TASK_TMP=$(mktemp -d "${TMPDIR:-/tmp}/mass-replay-host.XXXXXX")
trap 'rm -rf "$TASK_TMP"' EXIT
${CXX:-g++} -O3 -std=c++17 -DTINY_USE_FLOAT -DTINY_EMBEDDED_NO_IO -DEIGEN_DONT_PARALLELIZE -DEIGEN_MAX_ALIGN_BYTES=0 -DNDEBUG \
 -DMASS_REPLAY_WARM_TOL="${WARM_TOL:-1e-6}" -I../../../include/Eigen -Isrc -I../../../src -I../simulation \
 host_replay.cpp src/replay_core.cpp -I../../../src/tinympc src/replay_api.cpp ../../../src/tinympc/{admm,rho_benchmark,model_cache_grid}.cpp -o "$TASK_TMP/replay"
"$TASK_TMP/replay"

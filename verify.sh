#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

TMPDIR_BUILD="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_BUILD"' EXIT

# 1. Strictly compile zero-dep ISO C++17 engine and verify byte-identical deterministic rebuild
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror "$SCRIPT_DIR/src/pc2234_solver.cpp" -o "$TMPDIR_BUILD/pc2234_solver"
"$TMPDIR_BUILD/pc2234_solver" "$TMPDIR_BUILD/sim_out" >/dev/null

for f in twin_wall_profiles.csv polar_screening_scan.csv polar_softmode_spectrum.csv \
         sc_gl_phase_diagram.csv dislocation_vs_twin_wall.csv interior_mechanisms.csv \
         squid_psf_comparison.csv sim_summary.json; do
    diff -u "$SCRIPT_DIR/data/$f" "$TMPDIR_BUILD/sim_out/$f"
done
echo "CPP17_DETERMINISTIC_REBUILD=8/8_BYTE_IDENTICAL"

# 2. Run strict Python verifier (refuses python3 -O / PYTHONOPTIMIZE=1)
python3 -B "$SCRIPT_DIR/verify.py" "$@"

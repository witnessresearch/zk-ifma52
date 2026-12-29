#!/usr/bin/env bash
set -euo pipefail


# Reproduce ZK-IFMA52 v2 verification & live upstream blst benchmarks
# Requires: Linux x86_64 with AVX-512IFMA (Sapphire Rapids / Ice Lake+), g++ >= 12, python3, git


SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BLST_DIR="${SCRIPT_DIR}/../blst"


if [ ! -f "${BLST_DIR}/libblst.a" ]; then
    echo "[1/3] Cloning and building live upstream supranational/blst (-O3 -march=native)..."
    git clone --depth 1 https://github.com/supranational/blst.git "${BLST_DIR}"
    (cd "${BLST_DIR}" && CFLAGS="-O3 -march=native" ./build.sh)
fi


echo "[2/3] Running exhaustive cryptographic & ASan/UBSan verification..."
python3 "${SCRIPT_DIR}/verify_exhaustive.py" | tee "${SCRIPT_DIR}/VERIFICATION_LOG.txt"


echo "[3/3] Building and running live upstream blst vs zk_ifma52 v2 benchmarks..."
g++ -O3 -march=native -std=c++20 -fopenmp -pthread -Wall -Wextra -Werror \
    -I"${SCRIPT_DIR}" -I"${BLST_DIR}/bindings" \
    "${SCRIPT_DIR}/bench_vs_blst_arkworks.cpp" "${BLST_DIR}/libblst.a" \
    -o "${SCRIPT_DIR}/bench_v2"
"${SCRIPT_DIR}/bench_v2"
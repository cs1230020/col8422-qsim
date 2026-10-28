#!/usr/bin/env bash
# COL8422 Part 1 — build, verify and (optionally) benchmark everything.
#
#   ./run.sh            build + correctness harness (all 4 backends) + unit tests
#   ./run.sh bench      ... then scaling benchmarks vs Qiskit Aer, correctness
#                       table, plots, and report.pdf (needs qiskit, qiskit-aer,
#                       matplotlib, reportlab)
#   ./run.sh gpu        build the optional CUDA statevector library and test it
#
# Run it from anywhere; it works relative to this file (no hardcoded paths).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}

echo "== build"
make

echo "== correctness harness (instructor)"
$PY integration.py --check-all

echo "== unit tests"
for t in tests/test_statevector.py tests/test_stabilizer.py tests/test_mps.py \
         tests/test_dd.py tests/test_integration.py; do
  echo "-- $t"
  $PY "$t"
done

case "${1:-}" in
  bench)
    echo "== benchmarks (same gate list on our backend and on Qiskit Aer)"
    $PY scripts/bench_compare.py --all
    echo "== correctness table (fidelity vs exact reference, n <= 20)"
    $PY scripts/correctness_table.py
    echo "== plots + report"
    $PY scripts/make_plots.py
    $PY scripts/build_report.py
    ;;
  gpu)
    echo "== optional GPU statevector"
    make gpu
    QSIM_SV_GPU=1 $PY tests/test_statevector.py
    QSIM_SV_GPU=1 $PY harness.py --backend statevector
    ;;
esac
echo "== done"

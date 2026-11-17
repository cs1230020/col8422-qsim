#!/usr/bin/env bash
# COL8422 — build, verify and benchmark Project Parts 1 & 2.
#
#   ./run.sh            build + correctness harness (all 4 backends) + all unit tests (incl. router)
#   ./run.sh bench      Part 1: scaling benchmarks vs Qiskit Aer, correctness table, plots, report.pdf
#   ./run.sh part2      Part 2: route harness (baseline + improved), ablation, stress study, part2_report.pdf
#   ./run.sh all        run both Part 1 and Part 2 pipelines end-to-end
#   ./run.sh gpu        build optional CUDA statevector library and test it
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
         tests/test_dd.py tests/test_integration.py tests/test_router.py; do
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
  part2)
    echo "== Part 2: route harness (baseline + improved)"
    $PY part2/grader/route_harness.py --router router --improved router_improved --csv results/mine.csv
    echo "== Part 2: ablation study"
    $PY ablation_study.py
    echo "== Part 2: simulator stress study"
    $PY stress_study.py
    echo "== Part 2: report generation"
    $PY build_part2_report.py
    ;;
  all)
    echo "== Part 1: benchmarks & report"
    $PY scripts/bench_compare.py --all
    $PY scripts/correctness_table.py
    $PY scripts/make_plots.py
    $PY scripts/build_report.py
    echo "== Part 2: route harness, ablation, stress & report"
    $PY part2/grader/route_harness.py --router router --improved router_improved --csv results/mine.csv
    $PY ablation_study.py
    $PY stress_study.py
    $PY build_part2_report.py
    ;;
  gpu)
    echo "== optional GPU statevector"
    make gpu
    QSIM_SV_GPU=1 $PY tests/test_statevector.py
    QSIM_SV_GPU=1 $PY harness.py --backend statevector
    ;;
esac
echo "== done"

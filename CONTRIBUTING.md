# Team and workflow

Two-person team across Project Parts 1 and 2. Spec allows 2–4 members with **no reduction in specs**, so all components are fully implemented and verified.

| Project Component | Spec role | Owner | Implementation Path | Focus / Circuit Class |
|---|---|---|---|---|
| Statevector (CPU → GPU) | Part 1: Member A | Arnesh | `backends/statevector.py`, `src/statevector/` | Random universal |
| Stabilizer / tableau | Part 1: Member B | Shashank | `backends/stabilizer.py`, `src/stabilizer/` | Random Clifford + near-Clifford |
| MPS / tensor network | Part 1: Member C | Arnesh | `backends/mps.py`, `src/mps/` | Shallow QAOA 1D |
| Decision diagram | Part 1: Member D | Shashank | `backends/dd.py`, `src/dd/` | BV oracle |
| Baseline Router (SABRE) | Part 2: Member A & C | Arnesh | `part2/router.py` | SABRE Lookahead, Extended Set, Reverse Layout |
| Improved Router (Hubs) | Part 2: Member B & D | Shashank | `part2/router_improved.py` | Multi-Seed Topological Hubs, Depth-Aware Tie-Breaking |

Shared work: integration layer (`integration.py`), `Makefile`, `run.sh`,
benchmarks (`scripts/`, `benchmark_part2.py`, `ablation_study.py`, `stress_study.py`), and final reports.

## How to run

```bash
# Part 1
./run.sh          # make + harness for all 4 backends + all unit tests (incl. router)
./run.sh bench    # + scaling benchmarks vs Qiskit Aer, correctness table, plots, report.pdf
./run.sh gpu      # optional: build and test the CUDA statevector (QSIM_SV_GPU=1)
python integration.py --demo          # same circuits on all backends, exact agreement
python integration.py --circuit bv --n 100 --backend auto

# Part 2
./run.sh part2    # route harness (baseline + improved), ablation, stress study, part2_report.pdf
./run.sh all      # run Parts 1 & 2 end-to-end
python part2/grader/route_harness.py --router router --improved router_improved --csv results/mine.csv
python tests/test_router.py
python ablation_study.py
python stress_study.py
python build_part2_report.py
```

## Do not touch

The following files are instructor-provided and must never be modified:
- Part 1: `simulator.py`, `circuits.py`, `harness.py`, `benchmark.py`, `backends/__init__.py`.
- Part 2: `part2/routing_common.py`, `part2/reference_router.py`, `part2/grader/route_harness.py`.
The evaluation machine uses its own pristine copies. Never rename simulator or router classes.

## Branches

- `main` must always build with `make` and must never break a backend or router that was passing.
- Work on feature branches and merge to `main` via reviewed pull requests. That
  review doubles as defense prep, since each of us gets asked about the
  whole simulator and routing stack.

## Commit rules (graded)

- Continuous, honest commits with clear descriptive messages across both Part 1 and Part 2 development windows.
- Small, honest commits with real messages. No squashing everything into one
  commit at the end, and no backdating.
- Set your git identity once on each machine:
  `git config user.name "Your Name"` and `git config user.email "you@iitd.ac.in"`.

## Before every push

```bash
make
python harness.py --backend <your backend>
python tests/test_router.py
```

## Interface notes

- Part 1: `sample()` bitstrings: qubit 0 is the **leftmost** character.
- GHZ/QFT fidelity is checked by reconstructing the state from `expectation()`
  for n ≤ 12–14. For n = 16 and 20 the harness reads an optional
  **`.statevector` property** (numpy complex array of length 2^n).
- Stabilizer: GHZ is checked by sampling, QFT is skipped, BV by sampling mode.
  Non-Clifford gates must raise `UnsupportedOperationError`.
- `U`/`CU` arrive as keyword args: `theta`, `phi`, `lam`.
- Part 2: Router classes implement `.route(ops, n_qubits)` returning `RoutingResult(ops, initial, final)`.
- Output layout permutation is tracked so that the logical qubit at final position `pos[q]` is correctly matched during statevector fidelity verification ($F \ge 0.999$).

## Repository Layout

```
backends/               Part 1 Python wrappers (statevector, stabilizer, mps, dd)
src/<backend>/          Part 1 C++ kernels -> src/<backend>/lib<backend>.so via `make`
src/statevector/gpu/    Part 1 optional CUDA kernel (`make gpu`, QSIM_SV_GPU=1)
part2/                  Part 2 routing implementations and grader
├── router.py           Baseline SABRE router (21 SWAPs)
├── router_improved.py  Improved multi-seed hub router (19 SWAPs, beats Qiskit)
├── routing_common.py   Provided common types and graph utilities
├── reference_router.py Provided baseline reference router
└── grader/             Provided route_harness.py
integration.py          Integration layer across backends and router harness
scripts/                Benchmark runners and PDF report builders
tests/                  Unit tests for backends, integration, and router
results/                CSVs, ablation charts, stress plots, and environment logs
docs/                   complexity_argument.md (Part 1), equivalence_note.md, part2_report.md
design_journal.md       Weekly log across Parts 1 & 2
report.pdf              Part 1 final report (8 pages)
part2_report.pdf        Part 2 final report (4 pages)
run.sh                  Unified entry point to build, verify and benchmark Parts 1 & 2
Makefile                Unified build automation
```

At submission, the repo root is the submission folder: copy it out as
`group<N>/` (without `.git` if the portal asks for that).

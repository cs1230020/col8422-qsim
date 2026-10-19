# Team and workflow

Two-person team. Spec allows 2–4 members with **no reduction in specs**, so all
four backends are still required. Each person owns two backends end to end
(code, unit tests, journal entries, oral defense).

| Backend | Spec role | Owner | Python | C++ | Circuit class to win on |
|---|---|---|---|---|---|
| Statevector (CPU → GPU) | A | _Partner_ | `backends/statevector.py` | `src/statevector/` | Random universal |
| Stabilizer / tableau | B | Shashank | `backends/stabilizer.py` | `src/stabilizer/` | Random Clifford + near-Clifford |
| MPS / tensor network | C | _Partner_ | `backends/mps.py` | `src/mps/` | Shallow QAOA 1D |
| Decision diagram | D | Shashank | `backends/dd.py` | `src/dd/` | BV oracle |

Shared work: integration layer, `Makefile`, benchmarks on JupyterHub, report.

## Do not touch

`simulator.py`, `circuits.py`, `harness.py`, `benchmark.py`, `backends/__init__.py`
are instructor-provided. The evaluation machine uses its own copies anyway.
Never rename the four simulator classes.

## Branches

- `main` must always build with `make` and must never break a backend that
  was passing.
- Work on a branch per backend: `stabilizer`, `dd`, `statevector`, `mps`.
- Merge to `main` through a pull request; the other person skims it. That
  review doubles as defense prep, since each of us gets asked about the
  whole simulator.

## Commit rules (graded)

- At least one commit every 2–3 days **per person**, from now to Oct 28.
- Small, honest commits with real messages. No squashing everything into one
  commit at the end, and no backdating.
- Set your git identity once on each machine:
  `git config user.name "Your Name"` and `git config user.email "you@iitd.ac.in"`.

## Before every push

```bash
make
python harness.py --backend <your backend>
```

## Interface notes from reading `harness.py`

- `sample()` bitstrings: qubit 0 is the **leftmost** character.
- GHZ/QFT fidelity is checked by reconstructing the state from `expectation()`
  for n ≤ 12–14. For n = 16 and 20 the harness reads an optional
  **`.statevector` property** (numpy complex array of length 2^n). Without it
  those tests are skipped or fail, so the statevector, MPS and DD backends
  should expose it as a backend-specific extra. It is not part of the common
  interface.
- Stabilizer: GHZ is checked by sampling, QFT is skipped, BV by sampling mode.
  Non-Clifford gates must raise `UnsupportedOperationError`.
- `U`/`CU` arrive as keyword args: `theta`, `phi`, `lam`.

## Layout

```
backends/       Python wrappers (one class each, names fixed)
src/<backend>/  C++ kernels -> src/<backend>/lib<backend>.so via `make`
tests/          our own unit tests (GHZ, QFT, assigned class up to n = 20)
results/        benchmark CSVs from the evaluation machine
docs/           complexity argument (commit BEFORE benchmarking)
design_journal.md  weekly log, both members
report.pdf      final report, ≤ 8 pages
```

At submission, the repo root is the submission folder: copy it out as
`group<N>/` (without `.git` if the portal asks for that).

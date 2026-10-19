# Design journal — COL8422 Project Part 1

Weekly log of implementation decisions, dead ends and LLM usage, one section per
member per week. Keep it honest: this is cross-checked against the oral defense.

For each week, note:
- what was built or changed, and why that design;
- what didn't work (dead ends, bugs that took a while);
- how an LLM was used (what was generated, what was rewritten, what was checked by hand);
- what's next.

---

## Week of Oct 19, 2026

### Shashank — Stabilizer (B) and Decision Diagram (D)

- Set up the team repository from the Part 1 release: provided files
  unchanged, `src/<backend>/` folders, a generic `Makefile` that compiles each
  backend's `.cpp` files into `src/<backend>/lib<backend>.so` and skips
  backends with no sources yet.
- Read `harness.py`: stabilizer is checked by GHZ sampling and BV mode (QFT is
  skipped); DD needs fidelity on GHZ/QFT up to n = 20, which needs a
  `.statevector` property for n > 14.
- LLM usage: used Claude to scaffold the repo layout, Makefile and CI workflow.
- Next: …

### _Partner_ — Statevector (A) and MPS (C)

- …

#!/usr/bin/env python3
"""Build part2_report.pdf from the scripts directory.
COL8422 Quantum Computing Systems -- Project Part 2 Final Report.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from build_part2_report import build_pdf

if __name__ == "__main__":
    out_pdf = ROOT / "part2_report.pdf"
    build_pdf(str(out_pdf))

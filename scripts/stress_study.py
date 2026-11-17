#!/usr/bin/env python3
"""Run simulator stress study from scripts directory."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from stress_study import run_stress_study

if __name__ == "__main__":
    run_stress_study()

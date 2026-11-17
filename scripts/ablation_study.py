#!/usr/bin/env python3
"""Run ablation study from scripts directory."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ablation_study import run_ablation

if __name__ == "__main__":
    run_ablation()

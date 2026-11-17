#!/usr/bin/env python3
"""Run Part 2 full benchmarks from scripts directory."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from benchmark_part2 import run_benchmarks

if __name__ == "__main__":
    run_benchmarks()

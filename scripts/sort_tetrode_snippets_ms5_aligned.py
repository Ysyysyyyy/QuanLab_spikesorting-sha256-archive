#!/usr/bin/env python3
"""Thin CLI wrapper forwarding to protected engine `neuroflow_ephys.engines.sort_tetrode_snippets_ms5_aligned`."""
from __future__ import annotations

import runpy
import sys
from pathlib import Path

_ENGINE = Path(__file__).resolve().parents[1] / "src" / "neuroflow_ephys" / "engines" / "sort_tetrode_snippets_ms5_aligned.py"
if __name__ == "__main__":
    sys.argv[0] = str(_ENGINE)
    runpy.run_path(str(_ENGINE), run_name="__main__")

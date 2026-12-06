#!/usr/bin/env python3
"""Thin CLI wrapper forwarding to protected engine `neuroflow_ephys.engines.sort_tetrode_snippets_waveclus3`."""
from __future__ import annotations

import os
import runpy
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]
_ENGINE = _ROOT / "src" / "neuroflow_ephys" / "engines" / "sort_tetrode_snippets_waveclus3.py"
_WC = _ROOT / "third_party" / "wave_clus"
if __name__ == "__main__":
    if _WC.is_dir() and "WAVECLUS_PATH" not in os.environ:
        os.environ["WAVECLUS_PATH"] = str(_WC)
    sys.argv[0] = str(_ENGINE)
    runpy.run_path(str(_ENGINE), run_name="__main__")

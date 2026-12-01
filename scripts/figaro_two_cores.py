#!/usr/bin/env python3
"""Run unmodified upstream FIGARO with only its worker-count function overridden."""
import runpy
import sys
from pathlib import Path

entry = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(entry.parent))
import easyMultiprocessing
easyMultiprocessing.calculateAvailableCores = lambda: 2
sys.argv = [str(entry)] + sys.argv[2:]
runpy.run_path(str(entry), run_name="__main__")

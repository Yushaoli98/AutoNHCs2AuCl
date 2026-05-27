#!/usr/bin/env python3
"""Development convenience entry point (no ``pip install`` required)."""

import sys
import os

# Ensure the ``src`` directory is on the import path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from nhc_gen.__main__ import main

if __name__ == "__main__":
    main()

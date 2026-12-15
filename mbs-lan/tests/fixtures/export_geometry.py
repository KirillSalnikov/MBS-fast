#!/usr/bin/env python3
"""CLI fixture for upload-to-dispatch tests that don't require a compiled solver."""
from pathlib import Path
import shutil
import sys

source = Path(sys.argv[sys.argv.index('--particle-file') + 1])
destination = Path(sys.argv[sys.argv.index('--save-geometry') + 1])
shutil.copyfile(source, destination)

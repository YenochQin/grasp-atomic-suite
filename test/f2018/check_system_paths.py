"""Run real platform wrappers in a disposable directory."""
from __future__ import annotations

import subprocess
import sys
import tempfile


with tempfile.TemporaryDirectory(prefix="suite-paths-") as temporary:
    subprocess.run([sys.argv[1]], cwd=temporary, check=True, timeout=30)

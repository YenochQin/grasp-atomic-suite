"""Exercise the three radial orbital interpolation interfaces with valid and invalid arrays."""

import subprocess
import sys
from pathlib import Path


def main(binary: Path) -> None:
    for orbital_set in ("ordinary", "initial", "final"):
        for scenario in ("regular", "short"):
            subprocess.run([binary, orbital_set, scenario], check=True, timeout=10)
        for scenario, diagnostic in (
            ("mismatch-large", "source arrays must have the same length"),
            ("mismatch-small", "source arrays must have the same length"),
            ("short-support", "fewer than three supported target points"),
            ("zero-norm", "orbital norm must be positive"),
            ("nonfinite", "nonfinite source data"),
            ("repeated-grid", "source grid must increase strictly"),
            ("singleton", "source grid must have at least two points"),
        ):
            result = subprocess.run(
                [binary, orbital_set, scenario],
                check=False,
                capture_output=True,
                text=True,
                timeout=10,
            )
            if result.returncode <= 0 or diagnostic not in result.stderr:
                raise RuntimeError(
                    f"{orbital_set} {scenario}: exit={result.returncode}\n{result.stderr}"
                )


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())

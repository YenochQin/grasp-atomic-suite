"""Require a controlled exit at the CI stage that produced the zero vector."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def check(command: list[str]) -> None:
    for mode, expected in (
        ("damping", "damping, block 1, root 1"),
        ("crossing", "Schmidt projection, block 1, root 2"),
        ("raw-zero", "diagonalization, block 3, root 7"),
    ):
        with TemporaryDirectory(dir=Path.cwd()) as directory:
            result = subprocess.run([*command, mode], cwd=directory, capture_output=True, text=True)
        message = f"Zero-norm CI vector after {expected}"
        if result.returncode <= 0 or message not in result.stderr:
            raise AssertionError(f"{mode} exited {result.returncode}\n{result.stdout}\n{result.stderr}")


if __name__ == "__main__":
    check(sys.argv[1:])

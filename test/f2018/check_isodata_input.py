"""Exercise the production isodata reader with and without an available file descriptor."""
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import tempfile


def check(probe: Path, fixture: Path) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix="isodata input ") as scratch:
        directory = Path(scratch)
        path = directory / "nickel nucleus.isodata"
        shutil.copyfile(fixture, path)
        env = os.environ | {"TMPDIR": scratch}
        normal = subprocess.run([probe, path], cwd=directory, env=env, text=True, capture_output=True, check=True)
        assert [float(field) for field in normal.stdout.split()] == [
            2, 28, 57.919981762715999, 4.1774940282010959, 0.52338755531043146, 1, 1, 1,
        ], normal.stdout

        soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
        if soft == resource.RLIM_INFINITY or soft > 64:
            resource.setrlimit(resource.RLIMIT_NOFILE, (64, hard))
        missing = directory / "missing nucleus.isodata"
        for file, mode, message in (
            (path, "exhaust", f"Error opening isodata file: {path}"),
            (missing, "read", f"read_isotope_data- file: {missing} does not exist"),
        ):
            result = subprocess.run([probe, file, mode], cwd=directory, env=env, text=True, capture_output=True)
            assert result.returncode > 0, (result.returncode, result.stderr)
            assert message in [line.strip() for line in result.stderr.splitlines()], result.stderr
            assert not result.stdout.strip(), result.stdout


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())

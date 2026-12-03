"""Exercise the generator, production loading and MPI distribution of isotope data."""
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import tempfile


FINITE_NUCLEUS = [2, 28, 57.919981762715999, 4.1774940282010959, 0.52338755531043146, 1, 1, 1]


def check_serial(probe: Path, fixture: Path, generator: Path) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix="nucleus data input ") as scratch:
        directory = Path(scratch)
        path = directory / "nickel nucleus.nml"
        shutil.copyfile(fixture, path)
        env = os.environ | {"TMPDIR": scratch}
        normal = subprocess.run([probe, path], cwd=directory, env=env, text=True, capture_output=True, check=True)
        assert [float(field) for field in normal.stdout.split()] == FINITE_NUCLEUS, normal.stdout

        generated = directory / "nucleus.nml"
        positional = (
            "Atomic number:\n1\nMass number:\n0\nFermi a:\n0\nFermi c:\n0\n"
            "Mass:\n0\nSpin:\n0\nDipole:\n0\nQuadrupole:\n0\n"
        )
        for name, contents in (("isodata", positional), ("isodata.nml", fixture.read_text())):
            (directory / name).write_text(contents)
            result = subprocess.run([probe, generated], cwd=directory, text=True, capture_output=True)
            assert result.returncode > 0 and not result.stdout.strip(), result.stderr
            assert f"Opening nucleus data file: {generated}" in result.stderr, result.stderr

        for answers, expected in (
            ("28\n58\n0.52338755531043146\n4.1774940282010959\n57.919981762715999\n1\n1\n1\n", FINITE_NUCLEUS),
            ("28\n0\n0\n0\n0\n0\n", [0, 28, 0, 0, 0, 0, 0, 0]),
        ):
            subprocess.run([generator], input=answers, cwd=directory, text=True, capture_output=True, check=True)
            result = subprocess.run([probe, generated], cwd=directory, text=True, capture_output=True, check=True)
            assert [float(field) for field in result.stdout.split()] == expected, result.stdout
            original = generated.read_bytes()
            result = subprocess.run([generator], input=answers, cwd=directory, text=True, capture_output=True)
            assert result.returncode > 0 and generated.read_bytes() == original, result.stderr
            generated.unlink()

        generated.write_text(positional)
        invalid = subprocess.run([probe, generated], cwd=directory, text=True, capture_output=True)
        assert invalid.returncode > 0 and "Reading &isodata NAMELIST" in invalid.stderr, invalid.stderr

        generated.write_text("&isodata nuclear_charge=1 /\n")
        invalid = subprocess.run([probe, generated], cwd=directory, text=True, capture_output=True)
        assert invalid.returncode > 0 and "Specify finite nuclear_charge, nuclear_mass_number" in invalid.stderr

        soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
        if soft == resource.RLIM_INFINITY or soft > 64:
            resource.setrlimit(resource.RLIMIT_NOFILE, (64, hard))
        missing = directory / "missing nucleus.nml"
        for file, mode in ((path, "exhaust"), (missing, "read")):
            result = subprocess.run([probe, file, mode], cwd=directory, env=env, text=True, capture_output=True)
            assert result.returncode > 0, (result.returncode, result.stderr)
            assert f"Opening nucleus data file: {file}" in result.stderr, result.stderr
            assert not result.stdout.strip(), result.stdout


def replace_field(records: list[str], name: str, value: str) -> list[str]:
    return [f"{name} = {value}\n" if record.partition("=")[0].strip() == name else record for record in records]


def check_mpi(command: list[str], fixture: Path) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix="nucleus data MPI ") as scratch:
        directory = Path(scratch)
        path = directory / "nucleus.nml"
        records = fixture.read_text().splitlines(keepends=True)
        point_records = replace_field(records, "nuclear_mass_number", "0")
        point_records = replace_field(point_records, "nuclear_mass_u", "0")
        for contents, expected in (
            (records, FINITE_NUCLEUS),
            (point_records, [0, 28, 0, 0, 0, 1, 1, 1]),
        ):
            path.write_text("".join(contents))
            result = subprocess.run([*command, path], cwd=directory, capture_output=True, text=True, check=True)
            rank_data = sorted([float(field) for field in line.split()] for line in result.stdout.splitlines())
            assert rank_data == [[0, *expected], [1, *expected]], result.stdout

        for contents, message in (
            (None, f"Opening nucleus data file: {path}"),
            (["Invalid header\n", *records[1:]], "Input I/O failure"),
            (replace_field(records, "nuclear_mass_u", "invalid"), "Input I/O failure"),
            (records[:-2], "Input I/O failure"),
        ):
            if contents is None:
                path.unlink()
                shutil.copyfile(fixture, directory / "isodata.nml")
            else:
                path.write_text("".join(contents))
            result = subprocess.run([*command, path], cwd=directory, capture_output=True, text=True, timeout=10, check=False)
            assert result.returncode > 0, (result.returncode, result.stderr)
            assert result.stderr.count(message) == 1, result.stderr
            if contents is not None:
                assert f"Input file: {path}" in result.stderr, result.stderr
            assert not result.stdout.strip(), result.stdout


if __name__ == "__main__":
    fixture = Path(sys.argv[1]).resolve()
    if sys.argv[2] == "mpi":
        check_mpi(sys.argv[3:], fixture)
    else:
        check_serial(Path(sys.argv[3]).resolve(), fixture, Path(sys.argv[4]).resolve())

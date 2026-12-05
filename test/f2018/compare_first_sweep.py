"""Compare fixed one-sweep runs, including complete records and diagnostics.

The supplied builds must have matching compiler, math library and options.
Binary hashes record identity; they do not independently certify provenance.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "rmcdhf"))
from mixing_stream import read_stream
from native_fixture import descriptors
from compare_rwfn import read_radial_stream, read_record

NUCLEUS = (
    "&isodata\n    nuclear_charge = 10\n    nuclear_mass_number = 20\n"
    "    fermi_diffuseness_fm = 0.52338755531043146\n    fermi_half_density_radius_fm = 3.0\n"
    "    nuclear_mass_u = 0\n    nuclear_spin = 0\n"
    "    nuclear_magnetic_dipole_moment = 0\n    nuclear_electric_quadrupole_moment = 0\n/\n"
)
CSF = "Core subshells:\n\nPeel subshells:\n  1s\nCSF(s):\n  1s ( 2)\n\n         0+\n"
BINARY_FILES = {"sweep.initial.wfn", "sweep.wfn", "sweep.mix", "mcp.30", "mcp.31", "mcp.32", "mcp.33"}
NATIVE_TEXT_FILES = {"sweep.rangular.log", "sweep.rmcdhf.log", "sweep.rmcdhf.summary"}
INPUT_FILES = ("nucleus.nml", "sweep_header.toml", "sweep_desc.parquet")
MCP_RECORD_SIZES = {
    "mcp.30": [12, 4, 8, 15, 80, 12, 11, 4, 8],
    "mcp.31": [15, 80, 12, 15, 8],
    "mcp.32": [15, 80, 12, 15, 8],
    "mcp.33": [15, 80, 12, 15, 8],
}
THREADS = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_DYNAMIC": "FALSE"}
# Only these anchored, complete metadata records may differ. Scientific lines,
# warnings, stopping messages, iteration counts and runtime diagnostics stay.
METADATA = (
    r"\s*Date \(Yr/Mon/Day\): \d{4}/\d{2}/\d{2}\s*",
    r"\s*Time \(Hr/Min/Sec\): \d{2}/\d{2}/\d{2}\.\d+\s*",
    r"\s*Zone: [+-]\d{4}\s*",
)
RUN_TIMESTAMP = re.compile(r"(Date and Time:|Finish Date and Time:|Start Calculation :|Calculation Completed :) "
                           r"\d{4}-\d{2}-\d{2} "
                           r"\d{2}:\d{2}:\d{2}\.\d{3} [+-]\d{4}")


def solver_inputs(iteration_limit: int) -> str:
    # Explicit finite-nucleus grid; one EOL level has no weight-menu prompt.
    return (
        "sweep\nn\nn\ny\nn\ny\n2d-7\n0.05\n0\n590\ny\n1.5625d-8\n"
        f"1\n1s\n\n{iteration_limit}\nn\n1\n"
    )


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def normalize(text: str) -> str:
    result: list[str] = []
    wall_time = False
    for line in text.splitlines(keepends=True):
        timestamp = RUN_TIMESTAMP.fullmatch(line.rstrip("\n"))
        if re.fullmatch(r"Wall time: \d+ seconds\n?", line):
            result.append("Wall time: <wall seconds>\n")
        elif wall_time and re.fullmatch(r"\s*\d+ seconds\s*", line):
            result.append("<wall seconds>\n")
        elif timestamp:
            label = {"Start Calculation :": "Date and Time:",
                     "Calculation Completed :": "Finish Date and Time:"}.get(timestamp[1], timestamp[1])
            result.append(f"{label} <date/time metadata>\n")
        elif any(re.fullmatch(pattern, line) for pattern in METADATA):
            result.append("<date/time metadata>\n")
        elif line.strip() in ("Output files: sweep.mcp.30, sweep.mcp.31, ...",
                              "Output files: sweep.spin-angular.30, sweep.spin-angular.31, ...",
                              "Output files: spin-angular.30, spin-angular.31, ..."):
            result.append(line.replace("sweep.", "").replace("spin-angular.", "mcp."))
        else:
            result.append(line)
        wall_time = line.strip() == "Wall time:"
    return "".join(result)


def check_diagnostics(text: str) -> None:
    if re.search(r"(?<![A-Za-z])(?:NaN|[+-]?Inf(?:inity)?)(?![A-Za-z])", text, re.I):
        raise ValueError("Nonfinite diagnostic")
    if re.search(r"Fortran runtime error|ERROR STOP|IEEE_(?:INVALID|ZERO|OVERFLOW)_FLAG", text, re.I):
        raise ValueError("Runtime failure diagnostic")


def executable_path(bindir: Path, program: str) -> Path:
    current_name = {"rwfnestimate": "wfn-estimator", "rangular": "spin-angular", "rmcdhf": "mcdhf"}[program]
    current = bindir / current_name
    return current if current.is_file() else bindir / program


def run(binary: Path, program: str, stdin: str, work: Path) -> dict[str, object]:
    (work / f"{program}.stdin").write_text(stdin)
    try:
        result = subprocess.run([str(binary)], input=stdin, text=True, capture_output=True,
                                cwd=work, env=os.environ | THREADS, timeout=90)
    except subprocess.TimeoutExpired as error:
        for name, data in (("stdout", error.stdout), ("stderr", error.stderr)):
            (work / f"{program}.{name}.log").write_bytes(data.encode() if isinstance(data, str) else data or b"")
        raise RuntimeError(f"{binary.name} timed out: {work}") from error
    for name, data in (("stdout", result.stdout), ("stderr", result.stderr)):
        (work / f"{program}.{name}.log").write_text(data)
    for data in (result.stdout, result.stderr):
        check_diagnostics(data)
    if result.returncode:
        raise RuntimeError(f"{binary.name} exited {result.returncode}: {work}")
    combined = result.stdout + result.stderr
    if not any(f"{name}: Execution complete." in combined for name in (program.upper(), binary.name)):
        raise ValueError(f"{binary.name}: missing completion marker")
    if program == "rmcdhf":
        if re.findall(r"Iteration number\s+(\d+)", combined) != ["1"]:
            raise ValueError("Expected exactly one SCF iteration")
        limit_messages = ("Maximum iterations in SCF Exceeded.", "Self-consistent field did not converge within maximum_scf_iterations")
        if sum(combined.count(marker) for marker in limit_messages) != 1:
            raise ValueError("Expected the fixed one-iteration limit, not a convergence claim")
    return {"returncode": result.returncode, "stdout": normalize(result.stdout), "stderr": normalize(result.stderr)}


def check_binary_files(work: Path) -> dict[str, Path]:
    patterns = ("mcp.*", "sweep.mcp.*", "sweep.spin-angular.*", "spin-angular.*")
    actual = {p.name for pattern in patterns for p in work.glob(pattern)}
    for prefix in ("spin-angular", "sweep.spin-angular", "sweep.mcp", "mcp"):
        channel_paths = {name: work / (prefix + name[3:]) for name in MCP_RECORD_SIZES}
        if actual == {p.name for p in channel_paths.values()}:
            break
    else:
        raise ValueError(f"Incomplete/unexpected spin-angular file set: {sorted(actual)}")
    paths = {name: channel_paths.get(name, work / name) for name in BINARY_FILES}
    basis_id = sha256((work / "sweep_desc.parquet").read_bytes()).encode("ascii")
    for name in BINARY_FILES:
        path = paths[name]
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing/empty required output: {name}")
        if name in MCP_RECORD_SIZES:
            records = []
            with path.open("rb") as stream:
                while (record := read_record(stream, "<")) is not None:
                    records.append(record)
            if [len(record) for record in records] != MCP_RECORD_SIZES[name]:
                raise ValueError(f"Incomplete/unexpected MCP records for the frozen single-CSF fixture: {name}")
            channel = int(name.removeprefix("mcp."))
            identity_record = records[4 if channel == 30 else 1]
            if struct.unpack("<4i64s", identity_record) != (2, 1, 1, channel, basis_id):
                raise ValueError(f"Incorrect MCP basis identity for the frozen single-CSF fixture: {name}")
        if path.suffix == ".wfn":
            orbitals = read_radial_stream(path)
            if set(orbitals) != {(1, -1)}:
                raise ValueError(f"Unexpected orbital identity: {name}")
            orbital = orbitals[1, -1]
            if not orbital.r or not all(math.isfinite(v) for v in (orbital.energy, *orbital.r, *orbital.p, *orbital.q)):
                raise ValueError(f"Nonfinite/empty orbital: {name}")
        if name == "sweep.mix":
            block, = read_stream(path, work / "sweep_desc.parquet")
            if (block.csf_count, block.roots, block.two_j, block.parity) != (1, [1], 0, 1):
                raise ValueError("Wrong mixing block or root identity")
            values = block.energies + list(struct.unpack("<d", block.coefficients))
            if not all(map(math.isfinite, values)):
                raise ValueError("Nonfinite mixing coefficients/energy")
    return paths


def prepare_inputs(work: Path) -> dict[str, str]:
    work.mkdir()
    (work / "nucleus.nml").write_text(NUCLEUS)
    source = work / "sweep.c"
    source.write_text(CSF)
    descriptors(source)
    return {name: sha256((work / name).read_bytes()) for name in INPUT_FILES}


def exercise(bindir: Path, solver: str, work: Path, inputs: Path, input_hashes: dict[str, str]) -> dict:
    work.mkdir(parents=True)
    for name in INPUT_FILES:
        shutil.copyfile(inputs / name, work / name)
    runs = {}
    for binary, stdin in (("rwfnestimate", "sweep\ny\n2\n*\n"), ("rangular", "sweep\ny\n"), (solver, solver_inputs(1))):
        runs[binary] = run(executable_path(bindir, binary), binary, stdin, work)
    binaries = check_binary_files(work)
    texts = {}
    for name in sorted(NATIVE_TEXT_FILES):
        path = work / name
        if not path.is_file():
            raise ValueError(f"Missing scientific text output: {name}")
        text = path.read_text()
        check_diagnostics(text)
        texts[name] = normalize(text)
    if any(sha256((work / name).read_bytes()) != digest for name, digest in input_hashes.items()):
        raise ValueError(f"Production input changed: {work}")
    expected = {path.name for path in binaries.values()} | NATIVE_TEXT_FILES | set(INPUT_FILES)
    for binary in runs:
        expected |= {f"{binary}.stdin", f"{binary}.stdout.log", f"{binary}.stderr.log"}
    actual = {p.name for p in work.iterdir()}
    if actual != expected:
        raise ValueError(f"Unexpected output inventory: missing={expected-actual}, extra={actual-expected}")
    return {"binaries": {name: sha256(binaries[name].read_bytes()) for name in sorted(BINARY_FILES)},
            "runs": runs, "scientific_text": texts}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-bindir", type=Path, required=True)
    parser.add_argument("--candidate-bindir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--solvers", nargs="+", choices=("rmcdhf",), default=["rmcdhf"],
                        help="Compare the serial rmcdhf solver")
    args = parser.parse_args()
    output = args.output.resolve()
    reference, candidate = args.reference_bindir.resolve(), args.candidate_bindir.resolve()
    if reference == candidate:
        parser.error("Reference and candidate must be independent build directories")
    output.mkdir(parents=True, exist_ok=False)
    report: dict = {"status": "running", "solvers": args.solvers, "full_serial_scope": "rmcdhf" in args.solvers,
                    "threads": THREADS, "results": {}}
    try:
        inputs = output / "inputs"
        input_hashes = prepare_inputs(inputs)
        report["inputs"] = input_hashes | {
            "sweep.c": sha256(CSF.encode()), "scf_stdin": sha256(solver_inputs(1).encode())
        }
        report["executables"] = {
            side: {name: sha256(executable_path(bindir, name).read_bytes()) for name in ["rwfnestimate", "rangular", *args.solvers]}
            for side, bindir in (("reference", reference), ("candidate", candidate))}
        for solver in args.solvers:
            old = exercise(reference, solver, output / solver / "reference", inputs, input_hashes)
            new = exercise(candidate, solver, output / solver / "candidate", inputs, input_hashes)
            report["results"][solver] = {"reference": old, "candidate": new, "equal": old == new}
            if old != new:
                raise ValueError(f"Scientific output/diagnostic difference for {solver}")
            print(f"{solver}: seven binary outputs and all scientific text/diagnostics match")
        report["status"] = "passed"
        return 0
    except (OSError, RuntimeError, ValueError, struct.error) as error:
        report.update(status="failed", error=str(error))
        print(str(error), file=sys.stderr)
        return 1
    finally:
        (output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    sys.exit(main())

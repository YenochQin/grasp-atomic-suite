"""Build a legacy application with installed-layout modules and archives."""
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def check(app: str, executable: str, make: str, modules: Path, archives: Path, fc: str, mpifc: str, lapack: str) -> None:
    lib = Path(__file__).resolve().parents[1] / "src/lib"
    original = lib.parent / "apps" / app
    # Regeneration must keep every application source that CMake compiles.
    build_config = (original / "BUILDCONF.sh").read_text()
    assert f"EXE={executable}\n" in build_config
    config = build_config.split('FILES="', 1)[1].split('"', 1)[0]
    sources = re.sub(r"#[^\n]*", "", config).split()
    cmake_sources = re.findall(r"^\s+(\w+\.f90)$", (original / "CMakeLists.txt").read_text(), re.M)
    assert sources == cmake_sources, (app, sources, cmake_sources)
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temporary:
        root = Path(temporary)
        src = root / "src/apps" / app
        src.mkdir(parents=True)
        (root / "src/lib").symlink_to(lib)
        for filename in ["Makefile", *sources]:
            shutil.copyfile(original / filename, src / filename)
        installed = root / "prefix/lib"
        installed.mkdir(parents=True)
        for directory in modules.iterdir():
            if directory.is_dir():
                (installed / directory.name).symlink_to(directory)
        for archive in archives.glob("*.a"):
            (installed / archive.name).symlink_to(archive)

        retired = {
            "biorthtransform_mpi": ("sort_biorthogonal_mcp_interface", "invert_dense_submatrix_interface",
                                    "build_subshell_transformation_matrix_interface"),
            "rtransition_mpi": ("sort_transition_angular_coefficients_interface", "transition_lsj_probability"),
        }
        command = [make, "-j4", f"GRASP={installed.parent}", f"FC={fc}", f"FC_MPI={mpifc}", f"LAPACK_LIBS={lapack}"]
        subprocess.run(command, cwd=src, check=True)
        if app in retired:
            marker = src / "unrelated.mod"
            marker.write_bytes(b"keep")
            for name in retired[app]:
                (src / f"{name}.mod").write_bytes(b"obsolete module")
            subprocess.run(command, cwd=src, check=True)
            assert all(not (src / f"{name}.mod").exists() for name in retired[app])
            assert marker.read_bytes() == b"keep"
        assert (installed.parent / "bin" / executable).is_file()
        subprocess.run([*command, "-q"], cwd=src, check=True)


if __name__ == "__main__":
    app, executable, make, modules, archives, fc, mpifc, lapack = sys.argv[1:]
    version = subprocess.run([make, "--version"], capture_output=True, text=True)
    if "GNU Make" not in version.stdout:
        sys.exit(77)
    check(app, executable, make, Path(modules), Path(archives), fc, mpifc, lapack)

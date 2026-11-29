"""Exercise each transition subdirectory's install entry against an older layout."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def main(cmake: str, ar: str, build: Path, common: Path, serial_enabled: bool) -> None:
    modules = ("load_initial_lsj_labels_interface.mod", "load_final_lsj_labels_interface.mod",
               "write_lsj_transition_probability_interface.mod")
    entries = ("transition_common", "transition_serial") if serial_enabled else ("transition_common",)
    for entry in entries:
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as directory:
            prefix = Path(directory)
            lib = prefix / "lib"
            former = lib / "transition_serial"
            former.mkdir(parents=True)
            serial_archive = lib / common.name.replace("transition_common", "transition_serial")
            # The old serial archive owned the LSJ objects and their .mod files.
            shutil.copyfile(common, serial_archive)
            if serial_enabled:
                archive_time = (common.parent / serial_archive.name).stat().st_mtime_ns
                os.utime(serial_archive, ns=(archive_time, archive_time))
            for name in modules:
                shutil.copyfile(build / "modules/transition_common" / name, former / name)
            keep = former / "unrelated.mod"
            keep.write_bytes(b"keep")
            install = [cmake, "--install", str(build / "src/lib" / entry), "--prefix", directory]
            if not serial_enabled:
                rejected = subprocess.run(install, capture_output=True, text=True)
                assert rejected.returncode and "GRASP_BUILD_SERIAL_APPS=ON" in rejected.stderr
                assert all((former / name).is_file() for name in modules)
                assert not (lib / common.name).exists()
                serial_archive.unlink()
            # A partial prior install may already have left a stale common interface.
            current = lib / "transition_common" / modules[-1]
            current.parent.mkdir()
            current.write_bytes(b"stale interface")
            provider = build / "modules/transition_common" / current.name
            stamp = provider.stat().st_mtime_ns
            os.utime(current, ns=(stamp, stamp))
            subprocess.run(install, check=True)
            assert current.read_bytes() == provider.read_bytes()
            assert keep.read_bytes() == b"keep"
            assert (lib / common.name).is_file()
            assert all((lib / "transition_common" / name).is_file() for name in modules)
            assert all(not (former / name).exists() for name in modules)
            if serial_enabled:
                members = subprocess.check_output([ar, "t", serial_archive], text=True)
                assert "read_transition_options.f90.o" in members
                assert not any(name.removesuffix("_interface.mod") + ".f90.o" in members for name in modules)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4]), sys.argv[5] == "1")

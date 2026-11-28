# F2018 compatibility regressions

These are software checks. They do not establish atomic-model convergence or
physical accuracy. The strict `check.py` runner requires GNU Fortran 16 and
ships a warning budget for the 16.2 series, including the server's 16.2.1.
For toolchain setup, see the [Suite build instructions](../../README.md#build).

The regular CMake/CTest flow registers:

- `f2018_nmtejj_parity`: 22,701 integer lookup
  inputs per implementation, compared with a frozen stdout SHA-256 from the
  d1260ba GNU 15.3.0 legacy libraries. The fixture records the original source
  hashes. These cover hits, misses, all three table branches and the upper guard.
- `f2018_storage_bytes`: scalar, empty, multidimensional, strided and packed
  intrinsic payloads. Arrays must be allocated/associated when passed.
- `f2018_system_paths`: real production POSIX/MPI helper interfaces in a
  disposable directory; no MPI launcher is required for the successful helper
  path. Tests include quoted paths, failure states, short buffers, shell wait
  status, exit status and buffered file output. Run on Linux/POSIX.

The separate baseline comparison uses two independent builds that accept V3
descriptors and write the current radial and mixing streams. It prepares a
synthetic finite-nucleus Z=10 `1s^2` descriptor and header with the V3
`RCSFS_TEST_CLI`, copies the same input bytes to each run directory, runs
preparation followed by **one SCF iteration**, and compares binary
wavefunction/mixing/MCP outputs for the two retained original serial RMCDHF variants. Match compiler,
math library, options and thread counts; the script does not certify the supplied
binary directories' provenance automatically.

```fish
set suite_venv (realpath ../graspkit-tools/.venv)
set -gx RCSFS_TEST_CLI "$suite_venv/bin/rcsfs"
set -gx TMPDIR (realpath ../temp/tests)
"$suite_venv/bin/python" test/f2018/compare_first_sweep.py \
  --reference-bindir ../temp/tests/suite-f2018-reference/bin \
  --candidate-bindir ../temp/tests/suite-f2018-candidate/bin \
  --output ../temp/tests/suite-f2018-first-sweep
```

The output directory must not already exist. Inputs, stdout/stderr and per-file
hashes remain there for diagnosis. Success is byte equality; tolerances are not
relaxed if a difference occurs. This check does not cover CI damping, multi-root
SCF convergence, full RCI or transition properties.

The interface stage additionally registers `f2018_linear_algebra_contracts`,
`f2018_interface_rejections`, and `f2018_mpi_contracts_1/2/4`. These exercise
LP64 BLAS/LAPACK values, rejected invalid call patterns, and actual MPI payloads.
`f2018_blas_lapack_config` exercises the configure-time LP64 checks with
same-symbol static fixtures. It reconfigures a previously successful build
and verifies rejection of a requested ILP64 interface, a 64-bit default
integer caller, and ILP64 in either library position. The project runs the
same probes against the libraries selected for each actual build.
The MPI contracts use `mpi_f08` datatypes and statuses, with point-to-point
messages and a variable-count gather containing zero-length contributions.
`f2018_mpi_count_overflow_2/4` require a diagnostic and nonzero exit when only
rank 1 exceeds the default MPI count range. The indexed MCP sparse writer
regressions cover occupied and empty ranks at 2 and 4 processes.
The orbopt programs are retired; their old binaries are not current test targets.

`f2018_davidson_contracts` and `f2018_davidson_mpi_1/2/4` call production
`initialize_real_vector`, `estimate_davidson_sparse_eigenpairs`, `estimate_sparse_initial_basis`,
`multiply_sparse_symmetric_matrix`, and `solve_davidson_eigenpairs`. They check stride/guard values, diagonal
initial estimates, sparse multiplication, and the lowest eigenpair of a fully
coupled 6-by-6 tridiagonal matrix against its analytic eigenvalue and residual
(1e-12). These protect the callback interfaces and the MGS zero-column boundary.
`f2018_davidson_early` and `f2018_davidson_early_mpi_1/2/4` additionally exercise
an isolated 2-by-2 block with analytic lowest eigenvalue 1. A directly converged
residual must be accepted before preconditioning/MGS, even in the first loops;
the energy/coefficient three-loop guards remain unchanged. Both cases check
finite values, eigenvalues, explicit residuals and normalization at 1e-12.
`f2018_sparse_empty_rank` calls the indexed RANGULAR_MPI sparse writer with occupied
and empty partitions and checks its MCP records. Only this diagnostic test
compilation poisons local integers (`-finit-integer=-999999`) to catch the former
uninitialized empty-rank index deterministically. The BLAS contract also checks
SLAMCH/DLAMCH return types. NP path cases live in `test/npol`, including the
legacy static-storage configuration that originally returned an empty path.

The rejected strict/diagnostic solvers and their exclusive tests have been removed;
see [retirement scope](../../docs/implemented/adr-0002-retire-strict-and-diagnostic-rmcdhf.md).

The current suite also registers:

- `f2018_weights_*`: four production RMCDHF weight readers, with equal, standard,
  custom and retry inputs. A test-only integer poison exposes the former undefined
  read extent; no production default initialization is added.
- `f2018_rk_count_*`: the serial and MPI RCI Slater-integral tabulation routines with a counted SLATER seam,
  simulated rank layouts 1–4, empty partitions, repeated calls and integer-boundary
  arithmetic. These are cache-partition checks, not full RCI or large-count MPI tests.
- `f2018_interp_contracts`: finite polynomial values, first node, short/zero tables,
  singleton extrapolation with an explicit unavailable-accuracy message, exact
  singleton lookup, empty-table rejection, and 71 regular points. ACCY is unchanged.
- `f2018_dgemvmpi_1/2/4`: actual N/T/C products, guards, an empty rank/dimension,
  and rejection of unsupported strides before data access/communication.

The existing Davidson tests also check preservation of earlier projected columns
and another root's convergence flag. A removed unreachable branch is distinguished
from a demonstrated numerical bug in the [compatibility guide](../../docs/implemented/design-0004-f2018-compatibility.md).

## Acceptance profiles and mandatory runner

Load GNU Fortran 16.2, the compatible MPI and BLAS/LAPACK environment, and put a
V3-capable `rcsfs` on `PATH`. Set `FC` and `OMPI_FC` to the same compiler and
configure a new directory. Use `gfortran-16` if the host uses versioned names.

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC $FC
$FC -dumpfullversion
mpifort -dumpfullversion
set build_dir ../temp/tests/suite-gf16-check
./configure.sh --debug --profile f2018-check --build-dir "$build_dir" \
  -DRCSFS_TEST_CLI=(command -v rcsfs)
../graspkit-tools/.venv/bin/python test/f2018/check.py "$build_dir" --jobs 4
```

Current production defaults to `f2018-release` with O2 and target OpenMP only.
Use `f2018-check`/Debug for standard/interface/runtime diagnostics and
`f2018-audit`/Release for optimized standard/interface/warning diagnostics.
For Audit, omit `--debug`, use `--profile f2018-audit`, and configure a separate build directory.
All use automatic local storage; the legacy profile, implicit-SAVE switches and
the former `check.py --audit` compatibility mode are retired. CSFG targets and
their dedicated tests have been removed. See [current build policy](../../docs/implemented/design-0002-fortran-build-profiles.md).
Before those solvers were retired, the strict normalization stage passed both all-target profiles with 74/74
tests; its two restart cases converge in 11 cycles with unchanged inputs,
assertions and thresholds. That record, the earlier Linux 71/73 and macOS 64/68
results remain historical evidence. The matrix/warning stage added one Python
infrastructure test; the repair batch adds 18 regression entries, giving 93 tests
in the historical full configuration. That 32-configuration run passed, totaling 1,960 CTest executions with no failures
or skips and no warning-budget increases. Current registered-scope acceptance
is not full P0–P9 certification.

`check.py` refreshes configuration, verifies `required.json`, compiler identity,
all compile commands and target coverage, builds all targets, verifies the
per-file warning budget in Check/Audit, and checks every CTest result. Production
reports warning collection as not performed rather than declaring warnings clear. Missing diagnostic warning records,
new/increased warnings, missing tests, failures, and skips fail the run. `--inventory-only`
does not run a build or tests and reports that limited status. Logs, source,
compiler and object identities are retained under the build directory;
see [compatibility and validation limits](../../docs/implemented/design-0004-f2018-compatibility.md).
The required list covers current programs/tests, not the still-missing F00–F10
suite. Labels are `f2018_unit`, `f2018_serial`, `f2018_mpi`,
`f2018_properties`, and `f2018_io`; no real-case test is registered yet.

`configure.sh` defaults to all ordinary serial, MPI and OpenMP applications,
with CSFG disabled. It updates compatible existing build caches; repeat opt-out
options when reconfiguring a reduced build. It accepts `--no-serial`, `--no-mpi`, `--no-csfg`, `--no-openmp`,
`--prefix PATH`, and quoted `-D...` arguments. Targets write modules separately;
`gj` no longer copies into source `bin/` during a build. Default installation
is `<build>/install`, or the explicit prefix. Validation does not install.

## Complete configuration matrix and warning baseline

`matrix.py` enumerates Check, Audit and production Release over
`GRASP_BUILD_SERIAL_APPS`, `GRASP_ENABLE_MPI` and `GRASP_JJ2LSJ_OPENMP`:
**24 ordinary builds**, with eight combinations per profile. The rangular OpenMP
implementation and its matrix axis were removed on 2026-11-16. Warning budgets
retain their historical IDs with angular OpenMP disabled (`-a0` where needed).
The active GNU 16 baseline covers all 16 Check/Audit configurations.
`GRASP_BUILD_CSFG=OFF` in every active matrix case. Serial/MPI both disabled still
builds the shared libraries, jj2lsj and their applicable tests. A partial
`--case` selection never reports full-matrix acceptance.

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC $FC
set matrix_dir ../temp/tests/suite-gf16-matrix
../graspkit-tools/.venv/bin/python test/f2018/matrix.py "$matrix_dir" \
  --rcsfs-cli (command -v rcsfs) \
  --parallel-configs 2 --jobs 3
```

This configures, builds and tests every case, checks enabled/disabled target
groups, checks actual OpenMP flags and CSFG exclusion, and enforces the warning baseline for Check/Audit. Each
case retains its CTest XML and acceptance summary; `matrix-validate.json`
reports the full result. MPI execution requires local process communication.
The run is a correctness regression, not a performance benchmark.

Diagnostic profiles default to `GRASP_CAPTURE_WARNINGS=ON`; production uses OFF. A diagnostic compiler launcher
records GNU SARIF diagnostics separately for every object, including zero-warning
compilations, and preserves any existing compiler launcher. Records contain the
command and source/object hashes. Parallel log interleaving cannot attach a
warning to the wrong file. `check.py` rejects missing/stale records; after enabling
capture on an older build, use a fresh directory or rebuild with `--clean-first`.
The launcher adds only diagnostic-format flags, preserving numerical options.

The [GNU 16.2 JSON baseline](../../docs/reference/f2018/gfortran16-warning-baseline.json)
was collected for Suite `0f35673` with GNU Fortran 16.2.1 on Linux x86-64.
It covers the indexed MPI MCP source and test targets. The earlier 16.2.0
macOS arm64 observation remains in Git at `0ca7970e`.
[Current per-file index](../../docs/reference/f2018/evidence-0019-gnu16-warning-baseline.md)
The biorthogonal transform entries use the current `biorthtransform` and
`biorthtransform_mpi` paths and targets with their recorded warning counts and source hashes.
Diagnostic identity includes target, source, position, warning option and message;
counts are separate for each configuration. A new diagnostic cannot be offset by
removing another, or by removing it from another target. The default budget
accepts 16.2 patch releases, including 16.2.1, and applies the same source,
target, and warning checks on each. Platform-specific diagnostics can still
differ and require review when they exceed the budget. The runner records the
exact compiler version used.
`-w` and `-Wno-*` cannot hide warnings in strict acceptance.

`correctness-review` flags potential uninitialized values, bounds, narrowing,
truncation, interface mismatch and implicit static-storage risks. These are
**unresolved review items**, not a list of proven bugs or accepted exceptions.
A warning-regression pass says there is no increase relative to the recorded
baseline; it does not satisfy P3's separate correctness-warning clearance gate.
An uninitialized value is read before a defined value has been established by
assignment, input, initialization or a procedure result; a Fortran declaration
alone does not guarantee zero. `-Wmaybe-uninitialized` can also mean that the
compiler cannot prove the assignment path or that a branch is unreachable.
Diagnostic counts are not counts of variables or confirmed bugs: one issue can
appear at several positions or in several targets. Verify the dataflow and valid
inputs, and repair the actual contract rather than initializing everything to zero.
Linker diagnostics and compiler calls made inside disposable Python test fixtures
remain in their logs and are outside this CMake Fortran compilation baseline.

To explicitly establish a replacement candidate, first collect all builds without
claiming test acceptance. The recorder requires all 16 ordinary diagnostic cases and refuses to
overwrite an existing baseline:

```fish
../graspkit-tools/.venv/bin/python test/f2018/matrix.py "$matrix_dir" \
  --rcsfs-cli (command -v rcsfs) \
  --stage build --parallel-configs 2 --jobs 3
../graspkit-tools/.venv/bin/python test/f2018/warning_inventory.py record \
  "$matrix_dir" --output "$matrix_dir/candidate-warnings.json"
../graspkit-tools/.venv/bin/python test/f2018/matrix.py "$matrix_dir" \
  --rcsfs-cli (command -v rcsfs) \
  --baseline "$matrix_dir/candidate-warnings.json"
```

Review source/diagnostic differences before intentionally replacing the checked-in
baseline, including reductions after fixes; no validation command updates it
automatically. Rebuild the Markdown index with `warning_inventory.py report`.
The former `--audit` compatibility mode is removed; production validation never certifies strict
acceptance. The infrastructure regression `f2018_matrix_warnings_driver` checks
the independent OpenMP combinations, checked-in baseline coverage for every
diagnostic case, and negative parser, coverage, hash, version and budget cases
without running atomic calculations.

```fish
../graspkit-tools/.venv/bin/python test/f2018/warning_inventory.py report \
  --output docs/reference/f2018/evidence-0019-gnu16-warning-baseline.md
```

## Production CI damping branch

`ci_damping.F90` compiles the four retained RMCDHF matrix implementations with controlled
assembly/eigensolver/input seams and the real BLAS library. It checks FIRST,
nonzero two-root damping/Schmidt orthogonalization, a zero-damping control,
nonzero block offsets and finite normalized orthogonal outputs. The full MPI
configuration registers eight tests, with two serial cases and two MPI variants
at 1/2/4 ranks. The fixture also exercises the MPI IENDC allocation's required
zero lower bound. End-to-end validation uses separate SCF and RCI fixtures.

## Complete first-sweep comparison

The comparator requires exactly seven binary outputs and the frozen MCP record
shape, decodes complete finite wavefunction/mixing records, and checks program
completion and the expected single-iteration limit. All stdout/stderr and native
scientific text are compared. Only the anchored date/time and duration records
are normalized, including the legacy seconds line following `Wall time:`. Warnings, scientific
values and stop states remain significant. Every failure leaves a structured
`comparison.json` and the available input/output logs.

The default comparison exercises both solvers. The current serial memory solver
also runs on macOS. To compare an older build that requires Linux
`/proc/meminfo`, use Linux or apply the same host-memory logging change to
both builds and record that adjustment.
Reference and candidate binary directories must be different. Their compiler,
math library and flags still need independent verification; executable hashes
are identities, not an automatic proof of matching build provenance.

## RCI Davidson storage paths

The `f2018_rci_{sparse,disk}_serial` tests and the
`f2018_rci_{sparse,dense,disk}_mpi_{1,2,4}` tests run the RCI block solver
on the same 12-column symmetric tridiagonal matrix. Each rank writes its
own restart records. The fixture supplies a leading-block limit of three,
uses a zero memory limit for disk, and stores explicit zero entries to select
MPI dense memory. It checks the storage diagnostic, energies, phase-aligned
coefficients, normalized residuals and orthogonality for roots 1 and 3
against the analytic sine modes. The production applications pass limits of
2,000 CSFs and 268,435,456 matrix elements.

## RCI restart records

`rci_restart_serial` and `rci_restart_mpi_{1,2,4}` use `rwfnestimate` and
the production RCI writer to prepare a four-CSF block with two selected roots.
Each test compares a fresh calculation, a restart with a complete matrix and
a restart where one file ends cleanly before its matrix block. Each layout
also rejects a descriptor with two CSFs swapped in the same block. The serial
and two-rank tests cover missing files, invalid signatures, legacy `R92RES`
files, malformed or mismatched basis digests, out-of-range counts and short
records. In the two-rank test, each file fault affects only one shard. A
failure must exit nonzero and report the relevant record and filename before
the timeout.

The restart tests also recover partially written self-energy matrices with a
nondefault orbital cutoff, reject a conflicting self-energy answer and reject
legacy `R92RS2` headers. The two-rank case mixes shards from two cold runs on
the same basis and checks that the failed restart preserves the original files.
`f2018_rci_matrix_summary` checks the printed serial count and density at the
Zn I AS6 dimensions without allocating the matrix.

# AGENTS.md — MOCCa

MOCCa is a 3D mesh solver for Skyrme mean-field and linear response physics. There is no single "source code of the solver": the Fortran in `src_orig/` are templates that Hephaestos specialises per build configuration. User-facing documentation lives in `README.md` and `docs/`; this file is for agents who edit and build the code.

The chief rule: prefer asking the user rather than trying to rederive mathematics.

## Editable vs generated

| Path | What it is | Edit? |
|---|---|---|
| `src_orig/*.f90` | The true sources, with `$`-markers for Hephaestos | YES — always here |
| `src_heph/*.py`, `src_heph/fortran_templates/*.py` | The Hephaestos generator itself | YES, but only for generator changes |
| `configs/*.py` | Build configurations (select symmetries, functional, ...). One file = one executable name | YES |
| `functionals/*.func` | EDF parameter sets referenced by configs | YES |
| `Makefile`, `make_include/make.inc.*` | Build machinery and machine templates | YES |
| `testing/**`, `scripts/**` | Integration/unit tests, hooks | YES |
| `build/<CONFIG>/{src_mf,src_fam}/` | Hephaestos output, per CONFIG | NO — generated |
| `build/<CONFIG>/{obj_*,mod_*}/` | Objects and module files | NO — generated |
| `exec/*.exe` | Compiled executables | NO — binary output |

`make clean` removes everything generated under `build/` (`.f90`, `.o`, `.mod`) and it is regenerated on the next build. This includes `make CONFIG=<X> clean`: it is GLOBAL - it wipes every config's `build/` tree, not just X (executables in `exec/` survive) - so never run it in a loop over configs. The per-config incremental `make CONFIG=<X> mf|fam` is safe after changes to module internals: only the touched files and their dependents recompile. Nothing in `exec/` is tracked by git (see `.gitignore`), nor is the local `make.inc`.

## Code map

`docs/map.md` is the thin map of the code base: a generated module index (machine-owned) plus hand-maintained contracts and gotchas. Regenerate the index after adding, removing or renaming modules or their procedures: `python3 scripts/gen_map.py`.

Everything between the GENERATED markers of that file is machine-owned - never hand-edit it. The contracts and gotchas sections are hand-maintained: when a change moves, breaks or establishes a contract (a routine signature, a side-effect contract, marker semantics, an indexing convention), update the map entry in the same commit. `python3 scripts/gen_map.py --check` fails when the index is stale and is safe to wire into CI.

## Hephaestos and the `$`-markers

The Makefile generates each variant with

```
python3 Hephaestos.py <CONFIG> mf|fam <DENSUM> build/<CONFIG>/src_mf|src_fam <file>|dry-run
```

triggered automatically whenever any of these change: the matching `src_orig/*.f90` file, `configs/<CONFIG>.py`, any `src_heph/*.py` / `Hephaestos.py`, or the functional file referenced by the config.

`src_orig/` code carries `$`-markers, e.g. `$TR`, `$NTR`, `$PBROKEN`, `$OMP`, `$FAM`, `$REDUX/Y/Z`, `$N2*`/`$N3*`, `$TAUSCALAR`/`$TAUTENSOR`. They gate code per symmetry scenario and functional order: `$TR` regions only exist in time-reversal-conserving builds, `$NTR` only in TR-broken ones, `$FAM` only in the FAM executable, and so on.

Consequences when editing near markers:

- A change that compiles and passes tests for one CONFIG does not prove the others. The variants that matter most are kept/broken time-reversal (`NLO` vs `NLO-T`) and parity (`NLO-P`, `NLO-TP`); build more than one CONFIG when touching marked regions.
- Analyze what a marker activates with the dry-run: it processes all files and prints Hephaestos' report. Marker semantics live in `src_heph/heph_substitute.py` and `src_heph/heph_symmetries.py`.
- Adding a new `src_orig/*.f90` file: it must be listed in `MF_SRC`/`FAM_SRC` in the Makefile and in `no_process_files` in `src_heph/preprocess.py` (plus `FORTRANFILES` in `Hephaestos.py` for the dry-run report), or the per-file generation silently skips it (empty output file, compile failure).
- Editing a `functional_*.f90` submodule alone does NOT regenerate it: Hephaestos only writes them when invoked on `functional.f90` (they share one marker dictionary); invoked on a submodule filename it exits without writing. After editing only a submodule, `touch src_orig/functional.f90` (or `make clean`) before building, or you will compile and test stale code.

## Building

- `make.inc` (root, gitignored, machine-local) holds the toolchain: `CXX` (gfortran here), `OPTFLAGS`, `USE_MPI`, `USE_HDF5`, `HDF5_LIB`, `LINEAR_ALGEBRA_LIB`, directory locations. Templates for other machines live in `make_include/make.inc.*`; `make INCLUDE=gnu-serial` builds without a root `make.inc`.
- Accelerate compilation when testing by using `make INCLUDE=gnu-debug`, the resulting executable will be slow.
- `make mf` and `make fam` build the mean-field and FAM executables; `make` defaults to `mf` and `CONFIG=default`.
- `make CONFIG=NLO mf` uses `configs/NLO.py` and produces `exec/MOCCa.NLO.exe`; the FAM variant produces `fam.NLO.exe`.
- Gotcha: rebuild checks are content-based. Every object's rule gates on `build/<CONFIG>/stamps/`: `inputs.stamp` hashes `make.inc`, the config, the generator sources and the functional, and one `*.srcstamp` per source file hashes its `src_orig` original. A fresh git checkout (all mtimes equal) therefore recompiles nothing, and a content change anywhere recompiles exactly its consumers. Deleting `build/<CONFIG>/stamps/` costs one full rebuild; `make clean` removes the stamps with the tree.
- The version banner printed at runtime (commit, compiler, flags) is injected by the Makefile from `git show` and the compiler version.

## Language

- Be concise yet precise.
- Use nuclear physics terminology - not terms borrowed from other fields. Example: "good quantum numbers" instead of "gradings".
- Prefer simple English over software engineering terms.

## Testing

All scripts are run from inside their containing directory:

```
cd testing/integration && bash minimal.sh NLO    # run one test
```

- Integration tests (`testing/integration/*.sh`) follow the conventions of `testing/functions.sh`: an executable suffix argument; a transient `work/` directory destroyed at teardown; STDOUT logs written to `logs/<test>.<suffix>.out`. The `logs/` tree is gitignored.
- Unit tests: `testing/unit/fam_unit_tests.sh` runs the FAM module's standalone checks. The FAM sources also carry in-code validation tests: the `fam_testing` module (`src_orig/fam_testing.f90`), triggered by `unit_test = .true.` in the `&fam` namelist; the run stops after the tests. See `docs/user-guide/tests.md` for the full test inventory.
- CI (`.github/workflows/CI.yml`) compiles gfortran and ifx builds in `ghcr.io/iaa-ulb/mocca-ci` containers and runs `minimal.sh`, the integration batch scripts (fission, cranking, blocking, fam_*, ...) and the unit suites above.

When adding a test, follow `docs/user-guide/test-writing.md` for the script conventions (precision statement, expected output, reference commit, authorship) — agents must meet those, not approximate them. Additionally, a new test must be added to the CI batch it belongs to or it will only ever run on your machine.

## Agent tooling gotchas

- Editing tracked docs with string-replacement tools: old_strings containing the section sign or Fortran backslash sequences (`\nabla`) fail to match on a byte-encoding mismatch, not a bad anchor. Anchor the edit on a nearby line without those characters, or use `sed -i`; keep the same characters out of the sed pattern too by matching surrounding words.
- Long builds and test runs: start them as background processes, single-quoted `bash -lc '...'`, no shell variables (an unquoted `$C` config loop once silently no-op'd), logging to `/tmp` files.
- A/B or multi-scenario comparisons: copy the freshly built executable into every scenario directory right before running it, and check the run's version banner against `git rev-parse --short HEAD` — a test directory holding the previous build's binary silently reruns old code while looking like a verification of the new. `setup_test_env` warns when an executable predates the sources (`testing/functions.sh`); treat that warning as a stop sign, and note that a branch switch itself makes sources newer than any prebuilt binary.
- Hephaestos regenerates the four `functional_{energy,potentials,fields,io,coefs}.f90` submodules only when the recipe is invoked for `functional.f90`; a build triggered by a change in one of the others runs Hephaestos on that file alone, which matches no dispatch entry and silently leaves the generated file stale. Regenerate with `python3 Hephaestos.py <CONFIG> mf|fam <DENSUM> build/<CONFIG>/src_mf|src_fam src_orig/functional.f90` or touch `src_orig/functional.f90`.
- Environment-specific tooling notes (the remote sandbox's network asymmetry, its command guard, and the gfortran bootstrap recipe) live in `docs/agents-environment.md` — consult it when working in that environment, not here.

## Style

- Formatting: fprettify with `.fprettify.rc` — indent 2, line length 132. Check: `fprettify -d -r -c .fprettify.rc src_orig/`; fix with `-r`.
- Linting: fortitude with `.fortitude.toml`. Check: `fortitude --config-file .fortitude.toml check src_orig/`.
- House comment style: `#`-fenced banners and `- - - -` separators, as found throughout the sources and `testing/`.
- In-code documentation is bounded by information content, not routine size.
- Two-tier documentation structure: MODULE HEADERS carry the full physics treatment - the classification of the objects handled, encodings as bit tables, selection rules, conventions the rest of the code assumes, and a "caveats" section for non-obvious traps. Type and constant DECLARATIONS get one-line comments only; a field's status (mandatory init input / derived / descriptive metadata) and its consumers belong in the relevant routine banner, not in a per-field banner. Expand a declaration comment past one line only when the information is load-bearing: index schemes, initialisation markers, bit layouts.
- Routine banners state the routine's PURPOSE in one to three plain sentences for a human reader ("rotate = transform the operator with a unitary matrix that respects the symmetries"), not the body's mechanism narrative - how partners behave, which invariant guarantees what. The module header carries the physics treatment once; do not repeat it per routine, and do not cite consumer call sites, design sections or decision IDs inside banners.
- Statement comments sit on the line they comment: one short trailing clause naming the fact about that value ("qn = 15 ! Default: all spatial symmetries good, time-reversal broken"). Stacked multi-line comment blocks above assignments are the removed pattern.
- In-code comments cross-reference places that exist ("the kind table in the module header"), never section titles a later edit may delete.
- Comment the why and the conventions, never the what. No revision dates, commit hashes, or design-summary restatements inside code comments - the commit message and the design summary are those records. Do not imitate a verbose legacy banner when editing near it, and do not rewrite existing banners without other cause (minimal diff wins); the conciseness rules bind NEW and MOVED code.
- Self-check before committing: if a comment line can be deleted without a routine's user losing information they need, delete that line.
- An example of the target economy:

```fortran
subroutine set_spwf_symmetries(sx,sy,sz,blocks)
  !---------------------------------------------------------------------------
  ! Assigns the x/y/z reflection signs of all spwf spinor components;
  ! Hephaestos fills them via the $SXab marker key:
  !   X = direction, a = symmetry-block index, b = spinor component.
  !---------------------------------------------------------------------------
  ! Input:  blocks - spwf counts per symmetry block (may be a subset
  !                  when reading from file)
  ! Output: sx, sy, sz - per-component reflection signs
  !---------------------------------------------------------------------------
```

- Commits: subject line ≤ 60 chars, verb first, imperative mood. Body ≤ 5 lines, only the *why* — never restate the diff or the test output. No environment narration ("verified locally", etc.).

### Capture mandate

If figuring something out cost you a failed attempt or more than a couple of tool calls, assume the next agent pays the same price: write it down in the same session. Routing: repo-level tooling traps go in this file, code contracts and gotchas in `docs/map.md` (see the Code map section above), environment-specific traps in `docs/agents-environment.md`, physics/numerics findings in the relevant sprint or user-guide doc. One line beats a paragraph; nothing that restates the code.

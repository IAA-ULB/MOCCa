# AGENTS.md — MOCCa

MOCCa is a 3D mesh solver for Skyrme mean-field and linear response physics. There is no single "source code of the solver": the Fortran in `src_orig/` are templates that Hephaestos specialises per build configuration. User-facing documentation lives in `README.md` and `docs/`; this file is for agents who edit and build the code.

The chief rule: prefer asking the user rather than trying to rederive mathematics, and point out inconsistencies in prompts and conventions rather than working around them. If this file disagrees with the code, the code wins — update this file.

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

`src_orig/` code carries `$`-markers gating code per symmetry scenario and functional order: `$TR` regions only exist in time-reversal-conserving builds, `$NTR` only in TR-broken ones, `$FAM` only in the FAM executable, and so on.

Consequences when editing near markers:

- A change that compiles and passes tests for one CONFIG does not prove the others. The variants that matter most are kept/broken time-reversal (`NLO` vs `NLO-T`) and parity (`NLO-P`, `NLO-TP`); build more than one CONFIG when touching marked regions.
- Analyze what a marker activates with the dry-run: it processes all files and prints Hephaestos' report. Marker semantics live in `src_heph/heph_substitute.py` and `src_heph/heph_symmetries.py`.
- Adding a new `src_orig/*.f90` file: it must be listed in `MF_SRC`/`FAM_SRC` in the Makefile and in `no_process_files` in `src_heph/preprocess.py` (plus `FORTRANFILES` in `Hephaestos.py` for the dry-run report), or the per-file generation silently skips it (empty output file, compile failure).

## Building

- `make.inc` (root, gitignored, machine-local) holds the toolchain: `CXX` (gfortran here), `OPTFLAGS`, `USE_MPI`, `USE_HDF5`, `HDF5_LIB`, `LINEAR_ALGEBRA_LIB`, directory locations. Templates for other machines live in `make_include/make.inc.*`; `make INCLUDE=gnu-serial` builds without a root `make.inc`.
- Accelerate compilation when testing by using `make INCLUDE=gnu-debug`, the resulting executable will be slow.
- `make mf` and `make fam` build the mean-field and FAM executables; `make` defaults to `mf` and `CONFIG=default`.
- `make CONFIG=NLO mf` uses `configs/NLO.py` and produces `exec/MOCCa.NLO.exe`; the FAM variant produces `fam.NLO.exe`.
- Gotcha: `make.inc` is not part of the dependency graph. Changing optimisation flags or USE_MPI does NOT recompile anything. Run `make clean` (or touch the sources) after touching `make.inc`, or you will compare stale binaries against your edits.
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

- Integration tests (`testing/integration/*.sh`) follow the conventions of `testing/functions.sh`: an executable suffix argument; a transient `work/` directory destroyed at teardown; STDOUT logs written to `logs/<test>.<suffix>.out`. The `logs/` tree is gitignored except `*.reference.out` (committed golden references).
- Unit tests: `testing/unit/fam_unit_tests.sh` and `testing/unit/moments_unit_tests.sh` (the moments suite takes the CI suffix scheme through an optional three-suffix interface, `moments_unit_tests.sh SUFFIX [SUFFIX_T SUFFIX_P]` - locally the -T/-P suffixes derive from the base; it runs in CI as the `moments_unit_tests` job on the gfortran NLO/NLO-T/NLO-P artifacts).
- Also `testing/unit/block_matrix_unit_tests.sh`: the standalone unit suite of `block_matrix_module` itself (compiles the module on the fly, no MOCCa executable needed), including the refusal scenarios of the rotation structure guards; its CI job `block_matrix_unit_tests` needs nothing but lint-and-format, so it gives the fastest feedback of the whole workflow.
- Sprint unit arms (moments suite, the angular-momentum and linear-momentum arms of the matrix_refactor refactor): armed by the `unit_test` flag in `&mesh/` and run per executable from `Run_MOCCa` / `mocca.f90`. Sprint status, scenario recipes and caveats live in `SPRINT.md`, cross-sprint issues in the personal notes registry.
- CI (`.github/workflows/CI.yml`) compiles gfortran and ifx builds in `ghcr.io/iaa-ulb/mocca-ci` containers and runs `minimal.sh`, the integration batch scripts (fission, cranking, blocking, fam_*, ...) and the unit suites above.

When adding a test, follow `docs/user-guide/test-writing.md` for the script conventions (precision statement, expected output, reference commit, authorship) — agents must meet those, not approximate them. Additionally, a new test must be added to the CI batch it belongs to or it will only ever run on your machine.

### Golden regression harness

`golden_diff.sh [TEST] [WORKSUFFIX] [REFSUFFIX]` reruns an integration test with the working executable and compares its STDOUT, token by token and number by number, against `logs/<TEST>.<REFSUFFIX>.out` — stripping the volatile version banner and timers table, and allowing tolerances for refactor-induced reassociation drift. `--no-run` re-diffs an existing log, `--update` promotes the current log deliberately. Golden references are ordinary test logs produced by a trusted executable under the `<SUFFIX>.reference` convention and are committed; never silence a golden failure by widening tolerances without understanding the diff it reports. References are keyed to the machine that produced them (the current NLO reference is keyed to astropc19); on another toolchain, A/B against a parked pre-migration binary instead.

Locale warning: on machines with a non-C `LC_NUMERIC` (e.g. `nl_BE.UTF-8`), mawk truncates string-to-number conversion at the decimal point. Any awk that parses numbers out of MOCCa output must be invoked as `LC_ALL=C awk`. `golden_diff.sh` does this; keep doing it in new scripts.

Fortran is case-insensitive and `grep` is not: reference inventories must use `grep -i` (a case-sensitive grep undercounts - a 2026-12-08 dead-import verdict based on it was wrong: `CompNablaMelements` calls the lowercase `transfer_psi` in its body).

"Dead import" verdicts must account for submodules: `functional_energy` etc. are `submodule (functional)` bodies, so the PARENT's module-level `use` statements reach them by host association - a grep that finds no call in the sibling file does not make the parent's import dead (removing `use linear_momentum` from `functional.f90` on 2026-12-08 broke `functional_energy` exactly this way).

## Agent tooling gotchas (session-proven)

- Editing tracked docs with string-replacement tools: old_strings containing the section sign or Fortran backslash sequences (`\nabla`) fail to match on a byte-encoding mismatch, not a bad anchor. Anchor the edit on a nearby line without those characters, or use `sed -i`; keep the same characters out of the sed pattern too by matching surrounding words.
- Long builds and test runs: start them as background processes, single-quoted `bash -lc '...'`, no shell variables (an unquoted `$C` config loop once silently no-op'd), logging to `/tmp` files. The resulting exes and the gate logs outlive the session via `NOTES.local.md`.
- Environment-specific tooling notes (the remote sandbox's network asymmetry, its command guard, and the gfortran bootstrap recipe) live in `docs/agents-environment.md` — consult it when working in that environment, not here.

## Style

- Formatting: fprettify with `.fprettify.rc` — indent 2, line length 132. Check: `fprettify -d -r -c .fprettify.rc src_orig/`; fix with `-r`. Match the committed house style (`enddo`, `endif`, single-quoted formats); the check's output depends on the installed fprettify version, and its fix mode can reformat whole files beyond intent — keep diffs minimal.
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

## MPI

- Serial by default here (`USE_MPI=0` in `make.inc`); enabling MPI uses the same sources (`-DUSE_MPI` for the preprocessor) with an MPI-capable compiler.
- Data model: single-particle wavefunctions are rank-local; see `rank_map`, `spwf_map`, `spwf_inverse` in `src_orig/wavefunctions.f90`. Global quantities are merged over ranks.
- New code should stay MPI-plausible: guard communication through the existing patterns; do not introduce bare rank-dependent logic. Testing validity with MPI remains the developer's explicit choice.

## Sprint documentation map

The refactor sprint on this branch keeps its state in four companion documents at the repo root. AGENTS.md carries evergreen repo facts only — no step-by-step, no per-commit state:

| Document | Lifetime | Contents |
|---|---|---|
| `mocca-symmetry-block-matrix-design-summary.md` | permanent | The authoritative design: intent, conventions, amendments, measured records. Read first when touching `block_matrix_module` or any generator/consumer of `block_matrix` |
| `SPRINT.md` | rewritten per step | Live status: one row per landed step (commits + gates), the NEXT UP pointer, sprint conventions, operational workflow |
| `DECISIONS.md` | until decided | Wouter's decision queue: open user decisions, pending adjudications, and the resolved record |
| `NOTES.local.md` (gitignored) | per machine | Parked executables, validation status of local binaries, scratch locations. Never quote as repo fact |

## Documentation protocol (binding for agents)

1. Before any sprint step, read `SPRINT.md` (status, NEXT UP, conventions), `DECISIONS.md` (the queue — do not re-litigate closed entries) and the design sections your step touches. This file is not a source of sprint state.
2. Git is the record of what happened; the docs record why and what is decided. A landed step gets a commit plus ONE `SPRINT.md` table row. Never restate the narrative in a second document.
3. `SPRINT.md` is rewritten, never appended to as a diary: flip the status column when a step lands, move the NEXT UP pointer, and leave the rest alone.
4. Measured conventions and amendments go into the design summary at the sections they amend, dated and commit-referenced. Every measured number lives in exactly one place; the SPRINT row points at it.
5. New out-of-scope findings get registered in the personal cross-sprint notes registry (see the agent's personal instructions for its location; never copy that path into tracked files) when found; new user decisions get a `DECISIONS.md` entry. Close entries by flipping their status — never delete them.
6. Machine-local facts (executables, which binaries are validated) belong in `NOTES.local.md`, never in tracked documents.
7. If a document disagrees with the code, the code wins — fix the document in the same commit that changed the code.

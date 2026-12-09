# MOCCa agent environment notes

Facts about a specific working environment, not about MOCCa: they are
wrong on other machines, in CI, and on other agent surfaces. Consult
this file only when working in the environment it describes; evergreen
agent guidance lives in AGENTS.md.

## Remote sandbox tooling

- Network access is asymmetric: curl and wget are tool-level blocked,
  but pip and Python `urllib` (through the sandbox proxy) reach PyPI
  and GitHub. Test downloads with `urllib.request`, not curl.
- Heredocs and multi-line commands: a line starting with `at` is
  rejected by the job-scheduling guard - the whole command dies (an
  English sentence in a commit-message heredoc once did this). Reword
  or indent such lines.

## Bootstrapping gfortran in the remote sandbox

The remote sandbox has no gfortran, no root/sudo (apt is unusable),
and curl/wget are blocked. pip and Python `urllib` (through the
sandbox proxy) reach PyPI and GitHub. Working recipe, ~2 minutes:

1. Fetch the micromamba static binary with Python `urllib`:
   `https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64`,
   `chmod +x`.
2. `MAMBA_ROOT_PREFIX=/tmp/mamba micromamba create -y -p /tmp/fortran-env -c conda-forge gfortran_linux-64 libopenblas`
   gives gfortran and OpenBLAS under `/tmp/fortran-env`.
3. `pip install numpy scipy` for the system `python3` - Hephaestos
   needs both.
4. `make.inc` (gitignored): point `CXX` at
   `/tmp/fortran-env/bin/x86_64-conda-linux-gnu-gfortran` and link with
   `-L/tmp/fortran-env/lib -Wl,-rpath,/tmp/fortran-env/lib -lopenblas`.
   Conda ships no `libopenblas.so` symlink - create it:
   `ln -s ../libopenblasp-r*.so` under `/tmp/fortran-env/lib`.

Start from `make_include/make.inc.gnu-serial`; keep `DEBUG_LEVEL = 0`
for timed runs. OpenMP and HDF5 are available from conda-forge the
same way if a test needs them.

## Reconstructing the ifx (oneAPI) CI environment locally

For debugging ifx-only failures (the CI jobs `minimal (ifx)`,
`memory_leak (ifx)`, `parallel (NLO, ifx)`), reproduce on this machine
with docker; no ifx install needed.

1. The CI container image is built from
   `.github/docker/Dockerfile.oneapi` - build it locally:
   `docker build -t mocca-ci-oneapi:local -f .github/docker/Dockerfile.oneapi .`
   (the base image `intel/oneapi-toolkit:2026.1.0-devel-ubuntu26.04`
   is public on Docker Hub; the build takes a few minutes).
2. Pulling `ghcr.io/iaa-ulb/mocca-ci-oneapi:latest` fails locally with
   `denied` even after `docker login ghcr.io` - the org package is not
   readable by personal accounts. Building from the Dockerfile is the
   workaround. (`docker login ghcr.io` itself succeeds with the gh CLI
   token; do not print it - pipe it: `gh auth token | docker login
   ghcr.io -u <user> --password-stdin`.)
3. Work in a scratch copy, never the repo checkout (a docker build
   writes root-owned files into the mounted tree):
   ```
   tar cf - --exclude=build --exclude=exec --exclude=.git . | tar xf - -C /tmp/mocca_ifx
   cp make_include/make.inc.intel-serial /tmp/mocca_ifx/make.inc   # no HDF5, like CI serial ifx
   ```
   For a traceback on crash, append `-g -traceback` to `OPTFLAGS`.
4. Build and test inside the container (each `docker run` is a fresh
   shell - source setvars.sh first, it is NOT in the image env):
   ```
   docker run --rm -v /tmp/mocca_ifx:/workspace -w /workspace mocca-ci-oneapi:local \
     bash -lc 'source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1; \
     make -j8 mf CONFIG=NLO EXENAME=MOCCa.NLO.ifx.NUCLEI.serial.exe CALCTYPE=NUCLEI'
   docker run --rm -v /tmp/mocca_ifx:/workspace -w /workspace/testing/integration \
     mocca-ci-oneapi:local bash -lc 'source /opt/intel/oneapi/setvars.sh \
     >/dev/null 2>&1; bash minimal.sh NLO.ifx.NUCLEI.serial'
   ```
   The integration scripts need the whole repo mounted (they source
   `../functions.sh` and expect `exec/` and `logs/` in place). The exe
   name convention is `MOCCa.<SUFFIX>.exe` with
   `SUFFIX = <CONFIG>.ifx.NUCLEI.serial`.
5. Gotchas, all session-proven:
   - `make.inc` is outside the dependency graph: after changing
     `OPTFLAGS` run `make CONFIG=<X> clean` (global, but harmless in
     the scratch copy) or the rebuild compares stale objects.
   - Files written by a root container stay root-owned; fix with
     `docker run --rm -v <dir>:/workspace alpine chown -R $(id -u):$(id -g) /workspace`.
   - Regenerated Hephaestos output lands under `build/<CONFIG>/src_mf/`
     with fresh timestamps: line numbers in forrtl tracebacks refer to
     the GENERATED file, which can drift from `src_orig/` - check the
     generated file first.
   - Edit-and-retry on the generated file works for quick probes: it
     is newer than its `src_orig` input, so make will not regenerate
     it until the input changes again.

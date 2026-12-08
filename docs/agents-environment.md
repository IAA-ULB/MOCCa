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

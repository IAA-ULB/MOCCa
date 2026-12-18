# MOCCa agent environment notes

Facts about a specific working environment, not about MOCCa: they are
wrong on other machines, in CI, and on other agent surfaces. Consult
this file only when working in the environment it describes; evergreen
agent guidance lives in AGENTS.md.

## Remote sandbox tooling

- Network access runs through an intercepting proxy. Tools using the
  system trust store (curl, wget, git, pip) work out of the box;
  statically linked tools with a bundled CA store (micromamba) reject
  the proxy CA - point them at it: `micromamba config set ssl_verify
  /tmp/sandbox-proxy/sandbox-proxy-ca-bundle.crt` (env-var variants of
  this do not work).
- Heredocs and multi-line commands: a line starting with `at` is
  rejected by the job-scheduling guard - the whole command dies (an
  English sentence in a commit-message heredoc once did this). Reword
  or indent such lines.

## Bootstrapping gfortran in the remote sandbox

The remote sandbox has no gfortran and no root/sudo (apt is unusable).
Working recipe, ~2 minutes, validated end-to-end with two full mf
builds (BXL and NLO) whose executables then run unaided:

1. `curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest -o
   mm.tar.bz2`, then unpack `bin/micromamba` (the sandbox `tar` lacks
   bzip2; Python's `bz2`+`tarfile` extract it), `chmod +x`.
2. One conda-forge environment provides everything a serial build
   needs: `MAMBA_ROOT_PREFIX=/tmp/mamba micromamba create -y -p
   /tmp/fortran-env -c conda-forge gfortran make lapack "python=3.11"
   numpy scipy` (the `lapack` package provides BLAS and LAPACK via
   OpenBLAS; the env's `python3` carries numpy/scipy for Hephaestos).
3. `export PATH=/tmp/fortran-env/bin:$PATH` and build with the stock
   include: `make mf CONFIG=NLO INCLUDE=gnu-serial`. No `make.inc` and
   no extra link flags: the executable links against the env's
   BLAS/LAPACK and finds them at run time by itself.

Start from `INCLUDE=gnu-serial`; keep `DEBUG_LEVEL = 0` for timed runs.
OpenMP and HDF5 are available from conda-forge the same way if a test
needs them (use an `-omp`/`-hdf5` include).

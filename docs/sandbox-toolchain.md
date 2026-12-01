# Sandbox toolchain notes: Fortran and LAPACK for build verification

How the gfortran + LAPACK toolchain used to verify the
`vibe/derivatives-submodule-f0dd85` branch (PR #158) was provisioned inside
the development sandbox. This tooling lives *outside* the repository
(`/workspace/mamba`, `/workspace/.fakelibs`); nothing in the build depends on
it, and these notes exist only to make the verification reproducible.

## Starting point

The sandbox had no Fortran compiler, no BLAS/LAPACK and no write access to
system locations (no root, no sudo; `apt-get` fails on the dpkg lock).
`python3` (3.12) and `pip` were available, and pip reached PyPI directly —
which also proved that direct HTTPS to package hosts works.

## 1. gfortran via conda-forge (micromamba, no root needed)

A single static micromamba binary is enough; it installs into the user's
workspace:

    curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest -o mm.tar.bz2
    python3 -c "import tarfile; tarfile.open('mm.tar.bz2','r:bz2').extractall('/tmp/mmroot')"

    export MAMBA_ROOT_PREFIX=/workspace/mamba
    /tmp/mmroot/bin/micromamba create -y -p /workspace/mamba/envs/fortran \
        -c conda-forge gfortran gcc libgomp openblas

This gives gfortran 16.2.0 (conda-forge gcc 16.2.0-7) with OpenBLAS 0.3.34 in
`/workspace/mamba/envs/fortran`:

    export PATH=/workspace/mamba/envs/fortran/bin:$PATH
    gfortran --version

## 2. LAPACK/BLAS shim for the MOCCa link line

`make.inc.gnu-serial` links with `LINEAR_ALGEBRA_LIB = -llapack -lblas`, but
conda-forge ships only `libopenblas` (no `liblapack`/`libblas` names). A
directory of symlinks satisfies both the link-time and the run-time lookup:

    mkdir -p /workspace/.fakelibs
    ln -sf /workspace/mamba/envs/fortran/lib/libopenblas.so \
           /workspace/.fakelibs/liblapack.so
    ln -sf /workspace/mamba/envs/fortran/lib/libopenblas.so \
           /workspace/.fakelibs/libblas.so

and the build is invoked with the library directory passed on the make
command line (command-line variables override `make.inc`):

    export LD_LIBRARY_PATH=/workspace/.fakelibs:/workspace/mamba/envs/fortran/lib
    make mf  LINEAR_ALGEBRA_LIB="-L/workspace/.fakelibs -llapack -lblas"
    make fam LINEAR_ALGEBRA_LIB="-L/workspace/.fakelibs -llapack -lblas"

Linking OpenBLAS in place of reference LAPACK/BLAS is sufficient here: the
MOCCa link line only needs the symbols to resolve for a smoke build, and
OpenBLAS provides a (tuned) LAPACK implementation.

## 3. Python dependencies of Hephaestos

Hephaestos needs numpy and scipy. Two gotchas:

- the first `pip3 install scipy` pulled scipy 1.16+, which no longer provides
  `sph_harm` (renamed `sph_harm_y`); `src_heph/heph_multipoles.py` imports
  `sph_harm`, so Hephaestos failed at preprocessing;
- pinning `scipy<1.15` gives scipy 1.14.1 and downgrades numpy to 2.2.6, with
  which everything works:

    pip3 install numpy "scipy<1.15"

#!/usr/bin/env python3
#-------------------------------------------------------------------------------
# Consistency check of the standalone MOCCa HDF5 files written by one
# converged run: the density file (<ofn>.dens.hdf5), the potentials file
# (<ofn>.pot.hdf5), the snapshot file (<ofn>.snapshot.hdf5) and the full
# wavefunction restart file (<ofn>.hdf5).
#
# Checks (see docs/user-guide/densfile.md for the file formats):
#   1. every file carries the common metadata with the right file_type and
#      format_version, and the metadata agrees across files (mesh, spacings,
#      N/Z, functional, parameterization, SYM_CODE);
#   2. the density datasets of the density file are present and BIT-IDENTICAL
#      in the snapshot and full files (density ⊂ snapshot ⊂ full);
#   3. the potential datasets of the potentials file are present and
#      bit-identical in the snapshot and full files;
#   4. Constraint_I_I agrees between snapshot and full file;
#   5. the multipoles (values, constraints, multipliers) agree between
#      snapshot and full file;
#   6. the energy attributes (variational_energy, routhian) agree between
#      snapshot and full file;
#   7. the pairing densities (kappa-tilde), when the run has pairing at all,
#      are present in the full restart file and ABSENT from the density and
#      snapshot files (the documented nesting; pairing densities are not
#      covered by the standalone files).
#
# Usage: python3 snapshot_check.py <base>   (i.e. OutputFilename without its
# .hdf5 extension; the files <base>.dens.hdf5 etc. must exist)
#
# Skipped gracefully when h5py is not available (the bash test guards on the
# import); dependencies: h5py, numpy.
#-------------------------------------------------------------------------------
import sys
import numpy as np
import h5py

def die(msg):
    print("FAIL (snapshot_check): " + msg)
    sys.exit(1)

base = sys.argv[1] if len(sys.argv) > 1 else "ref"
files = {
    "density":      base + ".dens.hdf5",
    "potentials":   base + ".pot.hdf5",
    "snapshot":     base + ".snapshot.hdf5",
    "wavefunction": base + ".hdf5",
}

hf = {}
for ftype, fname in files.items():
    try:
        hf[ftype] = h5py.File(fname, "r")
    except OSError:
        die("cannot open " + fname)

# 1. common metadata: right type, same version, agreeing content
meta_keys = ["format_version", "nx", "ny", "nz", "dx", "dy", "dz",
             "neutrons", "protons", "func_name", "name_param", "SYM_CODE"]
def asstr(x):
    return x.decode() if isinstance(x, bytes) else x

for ftype, f in hf.items():
    if "file_type" not in f.attrs:
        die(ftype + " file lacks the file_type attribute")
    if asstr(f.attrs["file_type"]) != ftype:
        die(ftype + " file declares file_type=" + asstr(f.attrs["file_type"]))
    for key in meta_keys:
        if key not in f.attrs:
            die(ftype + " file lacks the common metadata attribute " + key)
def norm(x):
    x = asstr(x) if isinstance(x, bytes) else x
    if isinstance(x, np.ndarray) and x.dtype.kind in "SU":
        x = np.array([asstr(v) for v in x])
    return x

ref = hf["wavefunction"]
for key in meta_keys:
    val = norm(ref.attrs[key])
    for ftype in ("density", "potentials", "snapshot"):
        other = norm(hf[ftype].attrs[key])
        if isinstance(val, str) or isinstance(other, str):
            if val != other:
                die("metadata mismatch: " + key + " (" + ftype + " vs full)")
        elif not np.array_equal(val, other):
            die("metadata mismatch: " + key + " (" + ftype + " vs full)")

# 2. density datasets: density file ⊆ snapshot ⊆ full, bit-identical
dens_ref = hf["density"]["/fields/densities"]
if len(dens_ref) == 0:
    die("density file has no density datasets")
for name in dens_ref:
    d = dens_ref[name][()]
    for ftype in ("snapshot", "wavefunction"):
        group = hf[ftype]["/fields/densities"]
        if name not in group:
            die("dataset fields/densities/" + name + " missing from the " + ftype + " file")
        if not np.array_equal(d, group[name][()]):
            die("dataset fields/densities/" + name + " differs in the " + ftype + " file")

# 7. pairing densities (kappa-tilde): present in the full restart file,
#    absent from the density AND snapshot files (pairing densities are not
#    covered by the standalone files)
pairing = [n for n in hf["wavefunction"]["/fields/densities"] if n.startswith("DP")
           or n.startswith("CP")]
for name in pairing:
    if name not in hf["wavefunction"]["/fields/densities"]:
        die("pairing density " + name + " missing from the full file")
for ftype in ("density", "snapshot"):
    for name in pairing:
        if name in hf[ftype]["/fields/densities"]:
            die("pairing density " + name + " unexpectedly present in the " + ftype + " file")

# 3. potential datasets: potentials file ⊆ snapshot ⊆ full, bit-identical
pot_ref = hf["potentials"]["/fields/potentials"]
if len(pot_ref) == 0:
    die("potentials file has no potential datasets")
for name in pot_ref:
    p = pot_ref[name][()]
    for ftype in ("snapshot", "wavefunction"):
        group = hf[ftype]["/fields/potentials"]
        if name not in group:
            die("dataset fields/potentials/" + name + " missing from the " + ftype + " file")
        if not np.array_equal(p, group[name][()]):
            die("dataset fields/potentials/" + name + " differs in the " + ftype + " file")

# 4. Constraint_I_I agrees between snapshot and full file
if "/fields/Constraint_I_I" not in hf["snapshot"]:
    die("snapshot file lacks fields/Constraint_I_I")
if not np.array_equal(hf["snapshot"]["/fields/Constraint_I_I"][()],
                      hf["wavefunction"]["/fields/Constraint_I_I"][()]):
    die("Constraint_I_I differs between snapshot and full file")

# 5. multipoles agree between snapshot and full file
for name in ("value", "constraint", "deviation", "multiplier"):
    if "/multipoles/" + name not in hf["snapshot"]:
        die("snapshot file lacks multipoles/" + name)
    if not np.allclose(hf["snapshot"]["/multipoles/" + name][()],
                       hf["wavefunction"]["/multipoles/" + name][()]):
        die("multipoles/" + name + " differs between snapshot and full file")

# 6. energy attributes agree between snapshot and full file
for name in ("variational_energy", "routhian"):
    if name not in hf["snapshot"].attrs:
        die("snapshot file lacks the " + name + " attribute")
    if name not in hf["wavefunction"].attrs:
        die("full file lacks the " + name + " attribute")
    if hf["snapshot"].attrs[name] != hf["wavefunction"].attrs[name]:
        die(name + " differs between snapshot and full file")

for f in hf.values():
    f.close()
print("snapshot_check: all files consistent (densities, potentials, "
      "constraint fields, multipoles, energies, metadata).")

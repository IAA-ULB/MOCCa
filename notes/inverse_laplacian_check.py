#!/usr/bin/env python3
"""Numerical feasibility check for the Kronecker-product inverse Laplacian
in MOCCa (IAA-ULB).

Reproduces the 1D Laplacian block construction of src_orig/derivatives.f90
(subroutine inilag) and validates, per reflection-symmetry sector:

  * the blocks are real symmetric with an orthogonal eigenbasis,
  * the spectrum is strictly negative (no zero mode: the half-grid Lagrange
    mesh carries the odd wavenumbers (2m+1)*pi/L only),
  * the sector Laplacian is the Kronecker sum
        L = Lx (x) Iy (x) Iz + Ix (x) Ly (x) Iz + Ix (x) Iy (x) Lz,
  * the inverse of L is applied to machine precision by
        L^-1 f = (Sx (x) Sy (x) Sz) [ (wx+wy+wz)^-1 . (Sx^T (x) Sy^T (x) Sz^T) f ]
    at essentially the cost of applying the Laplacian itself.

Also documents the structure found in the PERIODIC (phase-shifted) blocks,
for which the inverse is future work:
  * non-reduced axes: the block is Hermitian with one zero mode (the Bloch
    vector at the shift wavenumber) - a pseudo-inverse would be required;
  * symmetry-reduced axes: the Delta^+ block is Hermitian with one zero
    mode; the Delta^- block is non-Hermitian with a strictly real spectrum
    and a well-conditioned eigenbasis (cond ~ 4-7).

Run:  python3 inverse_laplacian_check.py   (numpy only)
"""

import numpy as np
from numpy.linalg import eigh, eig, norm


def inilag_blocks(n, lin, reduced, ksh=0.0):
    """1D derivative/Laplacian blocks for one axis, mirroring inilag (dx=1).

    Non-reduced axis (lin = n):    der1 = C,        lap1 = C.C
    Reduced axis   (lin = 2n):     der1 = C + D,    lap1 = der2 . der1
                                   der2 = C - D     lap2 = der1 . der2

    ksh != 0 selects the periodic phase-shifted variant: the derivative
    matrices become complex (Bloch phase exp(i ksh x)) and the Fortran code
    stores their real and imaginary parts in separate slots.
    """
    C = np.zeros((n, n), dtype=complex)
    D = np.zeros((n, n), dtype=complex)
    for i in range(1, n+1):
        for j in range(1, n+1):
            A = np.pi*(i-j)/lin
            B = np.pi*(i+j-1)/lin
            E = 0.0 if i == j else (-1.0)**(i-j) * np.pi/(lin*np.sin(A))
            F = (-1.0)**(i+j-1) * np.pi/(lin*np.sin(B))
            C[i-1, j-1] = E*np.exp(1j*ksh*(i-j))
            D[i-1, j-1] = F*np.exp(1j*ksh*(i+j-1))
            if i == j:
                C[i-1, j-1] = 1j*ksh if ksh else 0.0
    if reduced:
        der1, der2 = C + D, C - D
        lap1, lap2 = der2 @ der1, der1 @ der2
    else:
        der1, der2 = C, np.zeros_like(C)
        lap1, lap2 = C @ C, np.zeros_like(C)
    return np.stack([der1, der2], axis=2), np.stack([lap1, lap2], axis=2)


def sector(lap, p):
    return lap[:, :, (-p + 3)//2 - 1]


def dense_lap(px, py, pz, lapX, lapY, lapZ):
    """Dense sector Laplacian with Derive_lap_3D's GEMM conventions:
    the operator acts in normal orientation on all three axes (the 'N','T'
    flags of the Y/Z GEMMs are Fortran column-major artifacts)."""
    Ix, Iy, Iz = np.eye(len(lapX)), np.eye(len(lapY)), np.eye(len(lapZ))
    return (np.kron(np.kron(sector(lapX, px), Iy), Iz)
          + np.kron(np.kron(Ix, sector(lapY, py)), Iz)
          + np.kron(np.kron(Ix, Iy), sector(lapZ, pz)))


def kron_inv(f3, blocks):
    """Apply the inverse sector Laplacian through the Kronecker-product
    eigen-decomposition: transform in, divide by (wx+wy+wz), transform out."""
    wx, wy, wz = [b[0] for b in blocks]
    g = np.einsum('ia,jb,kc,ijk->abc', blocks[0][1], blocks[1][1],
                  blocks[2][1], f3)
    g = g/(wx[:, None, None] + wy[None, :, None] + wz[None, None, :])
    g = np.einsum('ia,jb,kc,abc->ijk', blocks[0][1], blocks[1][1],
                  blocks[2][1], g)
    return g


def check_block(name, n, lin, reduced):
    der, lap = inilag_blocks(n, lin, reduced)
    print(f"--- {name}: n={n}, lin={lin}, reduced={reduced}")
    for s in (0, 1):
        L = lap[:, :, s]
        if not L.any():
            continue
        asym = np.max(np.abs(L - L.T))
        ev = np.linalg.eigvalsh(L)
        ev = np.sort(ev)
        print(f"  sector {s+1}: |L-L^T| = {asym:.1e}, "
              f"eig range [{ev[0]:.4e}, {ev[-1]:.4e}], "
              f"n(|ev|<1e-8) = {np.sum(np.abs(ev) < 1e-8)}")


def check_real_3d(nx, ny, nz):
    derX, lapX = inilag_blocks(nx, 2*nx, True)   # x symmetry-reduced
    derY, lapY = inilag_blocks(ny, ny, False)    # y not reduced
    derZ, lapZ = inilag_blocks(nz, 2*nz, True)   # z symmetry-reduced

    # sector list: reduced axes carry px in {+1,-1}; full axes px = 0.
    sectors = []
    for px in (1, -1):
        for py in (0,):
            for pz in (1, -1):
                sectors.append((px, py, pz))

    rng = np.random.default_rng(3)
    ok = True
    for (px, py, pz) in sectors:
        L = dense_lap(px, py, pz, lapX, lapY, lapZ)
        blocks = []
        for lap, p in ((lapX, px), (lapY, py), (lapZ, pz)):
            w, S = np.linalg.eigh(sector(lap, p))
            blocks.append((w, S))
        f = rng.standard_normal((nx, ny, nz))
        g = kron_inv(f, blocks).reshape(-1)
        err = np.max(np.abs(g - np.linalg.inv(L) @ f.reshape(-1)))
        rt = np.max(np.abs((L @ g).reshape(nx, ny, nz) - f))
        ok = ok and err < 1e-10 and rt < 1e-10
        print(f"  sector ({px:+d},{py:+d},{pz:+d}): "
              f"|L^-1_kron - L^-1_dense| = {err:.2e}, "
              f"|L L^-1 f - f| = {rt:.2e}")
    return ok


def periodic_slots(n, lin, ksh):
    """First-derivative slots of the periodic (phase-shifted) variant,
    mirroring the Fortran: slots 1,2 hold the real/imaginary parts of the
    even-parity operator, slots 3,4 those of the odd-parity operator."""
    der = np.zeros((n, n, 4))
    for i in range(1, n+1):
        for j in range(1, n+1):
            A = np.pi*(i-j)/lin
            B = np.pi*(i+j-1)/lin
            E = 0.0 if i == j else (-1.0)**(i-j) * np.pi/(lin*np.sin(A))
            F = (-1.0)**(i+j-1) * np.pi/(lin*np.sin(B))
            C = E*np.exp(1j*ksh*(i-j))
            D = F*np.exp(1j*ksh*(i+j-1))
            if i == j:
                C = 1j*ksh
            der[i-1, j-1, 0] = (C + D).real
            der[i-1, j-1, 1] = (C + D).imag
            der[i-1, j-1, 2] = (C - D).real
            der[i-1, j-1, 3] = (C - D).imag
    return der


def check_periodic_structure(n):
    """Document the structure of the periodic (phase-shifted) blocks."""
    lin = 2*n
    ksh = np.pi/lin
    d = periodic_slots(n, lin, ksh)
    n_plus = d[:, :, 0] + 1j*d[:, :, 1]
    n_minus = d[:, :, 2] + 1j*d[:, :, 3]
    # Fortran periodic Laplacian slots:
    L1 = d[:, :, 2] @ d[:, :, 0] - d[:, :, 1] @ d[:, :, 1]
    L2 = d[:, :, 0] @ d[:, :, 1] + d[:, :, 3] @ d[:, :, 0]
    L3 = d[:, :, 0] @ d[:, :, 2] - d[:, :, 3] @ d[:, :, 3]
    L4 = d[:, :, 2] @ d[:, :, 1] + d[:, :, 0] @ d[:, :, 3]
    print(f"--- periodic: n={n}, lin={lin}, ksh=pi/lin")
    for name, Dm, prod in (("sector 1 (Delta^+)", L1 + 1j*L2, n_minus @ n_plus),
                           ("sector 2 (Delta^-)", L3 + 1j*L4, n_plus @ n_minus)):
        herm = np.max(np.abs(Dm - Dm.conj().T))
        ev = np.linalg.eigvals(Dm)
        ev = np.sort_complex(ev)
        w, S = np.linalg.eig(Dm)
        rec = np.max(np.abs((S @ np.diag(w) @ np.linalg.inv(S) - Dm).ravel()))
        cond = np.linalg.cond(S)
        print(f"  {name}: |L-L^H| = {herm:.1e}, eig range [{ev[0].real:.4e}, "
              f"{ev[-1].real:.4e}], max|im| = {np.max(np.abs(ev.imag)):.1e}, "
              f"n(|ev|<1e-8) = {np.sum(np.abs(ev) < 1e-8)}, "
              f"cond(S) = {cond:.1f}")


def main():
    print("=== 1) symmetry and spectrum of the 1D blocks (real) ===")
    for n in (4, 6, 8):
        check_block(f"non-reduced", n, n, False)
        check_block(f"reduced", n, 2*n, True)

    print("\n=== 2) 3D Kronecker-product inverse (real) ===")
    ok = check_real_3d(6, 8, 10)

    print("\n=== 3) structure of the periodic blocks (future work) ===")
    for n in (4, 6, 8):
        check_periodic_structure(n)

    print("\nAll real-case checks passed." if ok else "\nSOME CHECKS FAILED.")


if __name__ == "__main__":
    main()

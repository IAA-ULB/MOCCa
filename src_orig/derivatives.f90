!===============================================================================
!     __  __  ___   ____ ____
!    |  \/  |/ _ \ / ___/ ___|__ _
!    | |\/| | | | | |  | |   / _` |
!    | |  | | |_| | |__| |__| (_| |
!    |_|  |_|\___/ \____\____\__,_|
!
!    Copyright (C) 2026 W. Ryssens and M. Bender
!
!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU Affero General Public License as published
!    by the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU Affero General Public License for more details.
!
!    You should have received a copy of the GNU Affero General Public License
!    along with this program.  If not, see <https://www.gnu.org/licenses/>.
!
!===============================================================================
module derivatives
 !==============================================================================
 !
 ! Module that defines the derivatives of functions on the mesh.
 !
 ! Many changes are made by Hephaestos to this source code.
 !
 ! LINESIZE   : total box size as a function of nx/ny/nz
 ! LINESIZEX  = $LINESIZEX
 ! LINESIZEY  = $LINESIZEY
 ! LINESIZEZ  = $LINESIZEZ
 !
 ! Flags to decide which derivatives of the spwfs get calculated exclamation
 ! marks means they are commented out
 ! - LO or NLO functionals: only diagonal second order derivatives
 !      N2 = '' and N2ALL = '!' and N3ALL = '!'
 ! - (cleverly constructed N2LO functionals): all second order derivatives
 !      N2 = '' and N2ALL = ' ' and N3ALL = '!'
 ! - more general functionals: all third order derivatives
 !      N2 = '!' and N2ALL = '!' and N3ALL = ''
 !
 ! What Hephaestos filled in:
 !  N2    = $N2
 !  N2ALL = $N2ALL
 !  N3ALL = $N3ALL
 !==============================================================================
 ! Technical notes:
 ! - - - - - - - - - - -
 !
 ! * At the moment MOCCa will only allow you to use symmetry combinations
 !   that give rise to 'local' derivatives, i.e. symmetry combinations that will
 !   let you relate
 !
 !   f(-i, j, k) => f(i,j,k)
 !   f( i,-j, k) => f(i,j,k)
 !   f( i, j,-k) => f(i,j,k)
 !
 !   If this is not the case, the matrix multiplications become 'nonlocal'
 !   in the memory-storage meaning of the word.
 !
 ! * For historical and readability reasons, the derivatives are all implemented
 !   with respect to 3D functions, i.e. f(nx,ny,nz). However, all wavefunctions
 !   and densities are defined as vectors on the mesh (i.e. f(nx*ny*nz)) for
 !   speed reasons and to keep the number of indices down. This disparity is
 !   currently solved using pointer remapping.
 !
 ! * However, the previous point places some constraints on the structure of
 !   routines in terms of the vectorisation that can be achieved by compilers.
 !   In particular, pointer remapping can "break" intent statements.
 !   Consider for example:
 !
 !     function example(f)
 !        real(KIND=dp),intent(in), target:: f(:)
 !        real(KIND=dp),pointer           :: f3(:,:,:)
 !        f3(1:nx,1:ny,1:nz) => f(1:nx*ny*nz)
 !
 !        [some loop over f3]
 !     end function
 !
 !   Compilers will not know that f3 will not be changed during the execution
 !   of the function, even if f was declared as "intent(in)". The gotcha is
 !   of course that the pointer can still be reassigned ....
 !
 !   For CRAY compilers at least, and possibly for other compilers as well,
 !   this kind of structure makes vectorization of the loop impossible.
 !
 !   One can avoid this issue by adding an extra layer, i.e. do the pointer
 !   remapping in one routine, which then calls a second routine to actually
 !   perform the loop. This can be vectorized, since now we can declare the
 !   inputs to the second routine (=the remapped pointers) to be "intent(in)"
 !   themselves, allowing for easy vectorisation! This is the reason the
 !   derive_X/Y/Z functions come in triplets.
 !
 !
 ! * Another optimisation trick is to avoid any explicit allocatable arrays
 !   inside "small" routines. If there are such explicit allocates, then
 !   CRAY compilers (and likely others too) can refuse to inline such routines.
 !   Don't write
 !       A = derX(:,:,sx)
 !       [Some loop involving A]
 !   But rather write the loop explicitly with derX; the compiler will be more
 !   free to inline.
 !
 !==============================================================================
 ! Dense-algebra scheme (implemented)
 !
 ! The hot kernels (Derive_tot, Derive_lap_3D, Derive_X/Y/Z_single_3D) apply
 ! the operator matrices with zero-copy DGEMM products through
 ! bounds-remapped contiguous pointers: X on the flat (nx, ny*nz) mesh view,
 ! Y per z-plane as C = F * A^T, Z on the (nx*ny, nz) box view. Second and
 ! third orders are chained products on the lower-order slots. No packing,
 ! no temporaries. In the periodic (pasta) routines the complex operators and
 ! fields are stored as separate contiguous real/imag blocks; one complex
 ! product becomes four of the same real DGEMMs per direction. The
 ! non-periodic complex kernels (FAM/cranking) instead keep the true
 ! interleaved complex storage and apply ZGEMM against the complexified
 ! operator copies derXc/derYc/derZc/laplaXc/... (built once in inilag,
 ! 2x the strictly necessary flops, see the declarations below). The payoff
 ! requires an optimized BLAS (OpenBLAS/MKL); against a netlib-grade BLAS
 ! the previous hand loops were competitive.
 !==============================================================================

 ! The mesh geometry of GenInfo is the only dependency of this module on
 ! the rest of MOCCa; the explicit only-list keeps GenInfo's other entities
 ! from leaking to every consumer of the derivatives module.
 ! k_shx/y/z back the phase shift of the periodic LF derivative matrices.
 use geninfo, only: nx, ny, nz, dx, pi
#if(USE_Periodic>0)
 use geninfo, only: k_shx, k_shy, k_shz
#endif
 use timing

 implicit none

 external dgemm
 external zgemm

 !------------------------------------------------------------------------------
 ! Contains the matrix elements to perform a derivation on the mesh, in either
 ! the X-, Y- or Z-direction.
 !
 ! There are two matrices for every direction.
 !   When the direction is not affected by any symmetry
 !       A(:,:,1) => derivative matrix
 !       A(:,:,2) => 0, and never used
 !
 !   When symmetry is relevant, but derivatives are 'local'
 !       A(:,:,1) => derivation matrix when reflection quantum number is -1
 !       A(:,:,2) => derivation matrix when reflection quantum number is +1
 !
 !   When symmetry is relevant, but derivatives are 'non-local'
 !       A(:,:,1) => matrix to multiply the vector with
 !       A(:,:,2) => matrix to multiply the symmetric variant with
 !
 !------------------------------------------------------------------------------
 real*8, allocatable ::   derX(:,:,:),  derY(:,:,:),  derZ(:,:,:)
 !------------------------------------------------------------------------------
 ! Contains the matrix elements to perform the operation of second order
 ! (diagonal) derivatives on the mesh.
 !------------------------------------------------------------------------------
 real*8, allocatable :: laplaX(:,:,:),laplaY(:,:,:),laplaZ(:,:,:)
 !------------------------------------------------------------------------------
 ! Eigen-decompositions of the Laplacian blocks above, built in inilag for the
 ! non-periodic case only: ilap(:,:,s) = orthogonal eigenvector matrix S of
 ! lapla(:,:,s), wil(:,s) = its eigenvalues (strictly negative, odd half-grid
 ! wavenumbers, no zero mode). Only the sectors Derive_lap applies are filled:
 ! both parities on a symmetry-reduced axis, the full-line operator on a
 ! non-reduced one (slot 2 remains zero and singular there). They back the
 ! Kronecker-product inverse Laplacian, Derive_inv_lap_3D.
 !------------------------------------------------------------------------------
 real*8, allocatable :: ilapX(:,:,:),ilapY(:,:,:),ilapZ(:,:,:)
 real*8, allocatable :: wilX(:,:),wilY(:,:),wilZ(:,:)
 ! Mesh-sized work arrays of Derive_inv_lap_3D: the transform per axis cannot
 ! run in place without BLAS aliasing.
 real*8, allocatable, target :: inv_work1(:,:,:), inv_work2(:,:,:)
 !------------------------------------------------------------------------------
 ! Complex copies of the operators above (zero imaginary part), used by the
 ! complex kernels below: the FAM/cranking fields are stored interleaved as
 ! true complex arrays, so the real operators enter ZGEMM as complex ones.
 ! NOTE: ZGEMM on a purely real (imag=0) operator computes four real GEMMs
 ! of which two are multiplied against zeros: this is 2x the strictly
 ! necessary flops. That cost is accepted because the complex storage is
 ! interleaved and cannot be reinterpreted as real views without copies;
 ! the BLAS-3 machinery still outperforms the hand loops by far.
 !------------------------------------------------------------------------------
 complex(KIND=dp), allocatable :: derXc(:,:,:), derYc(:,:,:), derZc(:,:,:)
 complex(KIND=dp), allocatable :: laplaXc(:,:,:), laplaYc(:,:,:), laplaZc(:,:,:)

 !------------------------------------------------------------------------------
 ! Interfaces to the different derivative routines.
 ! derive_tot & derive_tot_periodic: calculate all relevant derivatives of
 !                                   single-particle wavefunctions
 ! derive_X/Y/Z                    : calculate one specific derivative of a
 !                                   single function on the mesh OR a spwf.
 !------------------------------------------------------------------------------
 interface derive_tot
    module procedure derive_tot_1D
    module procedure derive_tot_3D
 end interface

 interface derive_tot_periodic
    module procedure Derive_tot_periodic_1D
    module procedure Derive_tot_periodic_3D
 end interface

 interface derive_lap
    module procedure derive_lap_1D
    module procedure derive_lap_1D_complex
    module procedure derive_lap_3D
    module procedure derive_lap_3D_complex
 end interface

 ! Inverse of the discrete Laplacian on a symmetry sector (real case only):
 ! f -> (Sx (x) Sy (x) Sz) diag(1/(wx_i+wy_j+wz_k)) (Sx (x) Sy (x) Sz)^T f,
 ! i.e. the inverse of exactly what Derive_lap applies (negative definite).
 interface derive_inv_lap
    module procedure derive_inv_lap_1D
    module procedure derive_inv_lap_3D
 end interface

 interface derive_X
    module procedure derive_X_single_1D
    module procedure derive_X_single_1D_complex
    module procedure derive_X_single_3D
    module procedure derive_X_single_3D_complex
    module procedure derive_X_spwf
    module procedure derive_X_spwf_acc
 end interface

 interface derive_Y
    module procedure derive_Y_single_1D
    module procedure derive_Y_single_1D_complex
    module procedure derive_Y_single_3D
    module procedure derive_Y_single_3D_complex
    module procedure derive_Y_spwf
    module procedure derive_Y_spwf_acc
 end interface

 interface derive_Z
    module procedure derive_Z_single_1D
    module procedure derive_Z_single_1D_complex
    module procedure derive_Z_single_3D
    module procedure derive_Z_single_3D_complex
    module procedure derive_Z_spwf
    module procedure derive_Z_spwf_acc
 end interface

 !------------------------------------------------------------------------------
 ! Finite-difference machinery for the Coulomb solver, implemented in the
 ! submodule derivatives_fd. It follows the same usage pattern as the
 ! Lagrange derivatives above:
 !
 !   1. initialize_fd_laplacian(order) : build the coefficients of the
 !      centred finite-difference stencil that discretises the second
 !      derivatives up to the requested order, and fix the number of
 !      boundary points of the enlarged Coulomb box;
 !   2. coulomb_laplacian(f,sx,sy,sz)  : apply the resulting operator to a
 !      function defined on the enlarged box.
 !
 ! The geometry of the enlarged Coulomb box is module data of this module:
 ! every routine that uses the operator, or that needs to build functions on
 ! the enlarged box, reaches BC and the coul_offset_* variables by use
 ! association. The stencil coefficients themselves remain private to the
 ! submodule.
 !------------------------------------------------------------------------------
 ! Number of boundary points that the finite-difference stencil adds to
 ! every side of the physical mesh to form the enlarged Coulomb box.
#if(USE_Periodic==1)
 integer :: BC = 0
#else
 integer :: BC = 2
#endif
 !------------------------------------------------------------------------------
 ! Offsets of the physical mesh inside the enlarged Coulomb box. These are
 ! zero for axes whose symmetry is imposed, where the physical mesh starts
 ! directly at the symmetry plane; the Coulomb module sets them.
 !------------------------------------------------------------------------------
 integer :: coul_offset_x = 0
 integer :: coul_offset_y = 0
 integer :: coul_offset_z = 0

 interface
    !---------------------------------------------------------------------------
    ! Build the stencil of the Coulomb discretisation for the requested order
    ! (the half-width of the stencil; the discretisation of the second
    ! derivative is then accurate to order 2*order in dx).
    ! Repeated calls are no-ops.
    !---------------------------------------------------------------------------
    module subroutine initialize_fd_laplacian(order)
      integer, intent(in) :: order
    end subroutine initialize_fd_laplacian

    !---------------------------------------------------------------------------
    ! Apply the finite-difference Laplacian to a function f that is defined
    ! on the enlarged Coulomb box. The boundary planes of the box are not
    ! touched by this procedure.
    !---------------------------------------------------------------------------
    module function coulomb_laplacian(f, sx, sy, sz) result(lf)
      real(KIND=dp), intent(in)  :: f(:,:,:)
      integer, intent(in)        :: sx, sy, sz
      real(KIND=dp)              :: lf(nx+BC+coul_offset_x,           &
    &                                   ny+BC+coul_offset_y,           &
    &                                   nz+BC+coul_offset_z)
    end function coulomb_laplacian

    !---------------------------------------------------------------------------
    ! Apply the Kronecker-product pseudo-inverse of the interior part of the
    ! finite-difference Coulomb laplacian: f and df live on the physical mesh
    ! (nx,ny,nz), the interior of the enlarged Coulomb box. Homogeneous
    ! Dirichlet planes / reflections are assumed: inhomogeneous boundary data
    ! must be folded into f by the caller, as coulomb_bound does for the CG
    ! source. Zero modes of the operator (the constant, in periodic builds)
    ! are dropped from the result.
    !---------------------------------------------------------------------------
    module function coulomb_inv_laplacian(f, sx, sy, sz) result(df)
      real(KIND=dp), intent(in), target :: f(nx,ny,nz)
      integer, intent(in)        :: sx, sy, sz
      real(KIND=dp), target      :: df(nx,ny,nz)
    end function coulomb_inv_laplacian

    !---------------------------------------------------------------------------
    ! The interior right-hand-side correction exerted by the Dirichlet
    ! boundary planes of phi: the stencil terms of the finite-difference
    ! laplacian that read plane values. Only the boundary planes of phi are
    ! read; the fold on the physical mesh is returned. This is the
    ! boundary-data fold the Coulomb solver applies in front of
    ! coulomb_inv_laplacian.
    !---------------------------------------------------------------------------
    module function coulomb_boundary_fold(phi) result(b)
      real(KIND=dp), intent(in)  :: phi(:,:,:)
      real(KIND=dp)              :: b(nx,ny,nz)
    end function coulomb_boundary_fold

    ! Release the stencil of the finite-difference Laplacian.
    module subroutine clean_fd_laplacian()
    end subroutine clean_fd_laplacian

    !---------------------------------------------------------------------------
    ! Band-limited (spectral) extension of mesh functions to the mesh with
    ! half the spacing, and the adjoint restriction back onto the physical
    ! mesh. The pair implements the exact band-limited (Nyquist) projection:
    ! for a function assembled on the fine mesh from band-limited inputs,
    ! restrict_3D returns its band-limited representative on the physical
    ! mesh, which is the variational (Galerkin) density the collocation
    ! scheme should carry.
    !
    ! initialize_extension builds the per-axis operators once (repeated
    ! calls are no-ops); extend_3D maps (nx,ny,nz) -> (2nx,2ny,2nz),
    ! restrict_3D is its adjoint w.r.t. the uniform mesh inner products;
    ! the composition restrict_3D(extend_3D(f)) reproduces f to machine
    ! precision. sx/sy/sz are the reflection sectors of the input on
    ! symmetry-reduced axes (+1 even / -1 odd), exactly as passed to
    ! Derive_tot; on full axes the signs are ignored.
    !---------------------------------------------------------------------------
    module subroutine initialize_extension()
    end subroutine initialize_extension

    module function extend_3D(f, sx, sy, sz) result(ff)
      real(KIND=dp), intent(in)  :: f(nx,ny,nz)
      integer, intent(in)        :: sx, sy, sz
      real(KIND=dp)              :: ff(2*nx,2*ny,2*nz)
    end function extend_3D

    module function restrict_3D(ff, sx, sy, sz) result(f)
      real(KIND=dp), intent(in)  :: ff(2*nx,2*ny,2*nz)
      integer, intent(in)        :: sx, sy, sz
      real(KIND=dp)              :: f(nx,ny,nz)
    end function restrict_3D

    module subroutine clean_extension()
    end subroutine clean_extension
 end interface

contains

 subroutine inilag
    !---------------------------------------------------------------------------
    ! Computes the Lagrange derivative coefficients for this particular
    ! symmetry combination.
    ! NS: modified for correct sign
    !---------------------------------------------------------------------------

    integer       :: i,j, linX, linY, linZ
    real(KIND=dp) :: sinA, A, B, sinB, C, D

#if(USE_Periodic>0)
    real(KIND=dp) :: E, F
#endif

    ! Allocate the arrays
    allocate(derX(nx,nx,4), laplaX(nx,nx,4))
    allocate(derY(ny,ny,4), laplaY(ny,ny,4))
    allocate(derZ(nz,nz,4), laplaZ(nz,nz,4))

    derX   = 0.0d0 ; derY   = 0.0d0 ; derZ   = 0.0d0
    laplaX = 0.0d0 ; laplaY = 0.0d0 ; laplaZ = 0.0d0

    linX = $LINESIZEX
    linY = $LINESIZEY
    linZ = $LINESIZEZ

#if(USE_Periodic==0)
    do i=1,nx
        do j=1,nx
            A           = (pi * (i - j))/linX
            sinA        = sin(A)
            B           = (pi * (i + j-1))/linX
            sinB        = sin(B)

            C = (-1)**(i-j)  *pi/(linX*dx*sinA)
            D = (-1)**(i+j-1)*pi/(linX*dx*sinB) !check the sign

            if(i.eq.j) C = 0

            derX(i,j,1) = $DERX_ONE
            derX(i,j,2) = $DERX_TWO
        enddo
    enddo

    !---------------------------------------------------------------------------
    ! Attention: this construction for the laplacian needs doublechecking for
    ! non-local derivative combinations
    if(linX .eq. 2*nx) then
      ! X-axis is symmetry reduced:
      !     Delta^+_xx = Nabla^-_x \cdot Nabla^+_x
      !     Delta^-_xx = Nabla^+_x \cdot Nabla^-_x
      LaplaX(:,:,1) = matmul(derX(:,:,2),derX(:,:,1))
      LaplaX(:,:,2) = matmul(derX(:,:,1),derX(:,:,2))
    else
      ! X-axis is not symmetry reduced: Delta_xx = Nabla_x * Nabla_x
      LaplaX(:,:,1) = matmul(derX(:,:,1),derX(:,:,1))
      LaplaX(:,:,2) = 0.0
    endif

    do i=1,ny
        do j=1,ny

            A           = (pi * (i - j))/linY
            sinA        = sin(A)
            B           = (pi * (i + j-1))/linY
            sinB        = sin(B)

            C = (-1)**(i-j)       *pi/(linY*dx*sinA)
            D = (-1)**(i+j-1)*pi/(linY*dx*sinB)

            if(i.eq.j) C = 0

            derY(i,j,1) = $DERY_ONE
            derY(i,j,2) = $DERY_TWO
        enddo
    enddo

    if(linY .eq. 2*ny) then
      ! Y-axis is symmetry reduced:
      !     Delta^+_yy = Nabla^-_y \cdot Nabla^+_y
      !     Delta^-_yy = Nabla^+_y \cdot Nabla^-_y
      LaplaY(:,:,1) = matmul(derY(:,:,2),derY(:,:,1))
      LaplaY(:,:,2) = matmul(derY(:,:,1),derY(:,:,2))
    else
      ! Y-axis is not symmetry reduced: Delta_yy = Nabla_y * Nabla_y
      LaplaY(:,:,1) = matmul(derY(:,:,1),derY(:,:,1))
      LaplaY(:,:,2) = 0.0
    endif

    do i=1,nz
        do j=1,nz
            A           = (pi * (i - j))/linZ
            sinA        = sin(A)
            B           = (pi * (i + j-1))/linZ
            sinB        = sin(B)

            C = (-1)**(i-j)       *pi/(linZ*dx*sinA)
            D = (-1)**(i+j-1)*pi/(linZ*dx*sinB)


            if(i.eq.j) C = 0

            derZ(i,j,1) = $DERZ_ONE
            derZ(i,j,2) = $DERZ_TWO
        enddo
    enddo

    if(linZ .eq. 2*nz) then
      ! Z-axis is symmetry reduced:
      !     Delta^+_zz = Nabla^-_z \cdot Nabla^+_z
      !     Delta^-_zz = Nabla^+_z \cdot Nabla^-_z
      LaplaZ(:,:,1) = matmul(derZ(:,:,2),derZ(:,:,1))
      LaplaZ(:,:,2) = matmul(derZ(:,:,1),derZ(:,:,2))
    else
      ! Z-axis is not symmetry reduced: Delta_zz = Nabla_z * Nabla_z
      LaplaZ(:,:,1) = matmul(derZ(:,:,1),derZ(:,:,1))
      LaplaZ(:,:,2) = 0.0
    endif

    !---------------------------------------------------------------------------
    ! Eigen-decompositions backing the Kronecker-product inverse Laplacian
    ! (Derive_inv_lap_3D): per axis and existing sector, S and w of
    ! lapla = S diag(w) S^T. The blocks are exactly symmetric (the notes of
    ! the inverse-laplacian analysis: C antisymmetric, D symmetric), so DSYEV
    ! on the stored block reproduces exactly the operator Derive_lap applies.
    !---------------------------------------------------------------------------
    allocate(ilapX(nx,nx,4), ilapY(ny,ny,4), ilapZ(nz,nz,4))
    allocate(wilX(nx,4), wilY(ny,4), wilZ(nz,4))
    allocate(inv_work1(nx,ny,nz), inv_work2(nx,ny,nz))
    ilapX = 0.0d0 ; ilapY = 0.0d0 ; ilapZ = 0.0d0
    wilX  = 0.0d0 ; wilY  = 0.0d0 ; wilZ  = 0.0d0

    if(linX .eq. 2*nx) then
      ilapX(:,:,1) = laplaX(:,:,1)
      call diag_lap_block(ilapX(:,:,1), nx, wilX(:,1))
      ilapX(:,:,2) = laplaX(:,:,2)
      call diag_lap_block(ilapX(:,:,2), nx, wilX(:,2))
    else
      ilapX(:,:,1) = laplaX(:,:,1)
      call diag_lap_block(ilapX(:,:,1), nx, wilX(:,1))
    endif

    if(linY .eq. 2*ny) then
      ilapY(:,:,1) = laplaY(:,:,1)
      call diag_lap_block(ilapY(:,:,1), ny, wilY(:,1))
      ilapY(:,:,2) = laplaY(:,:,2)
      call diag_lap_block(ilapY(:,:,2), ny, wilY(:,2))
    else
      ilapY(:,:,1) = laplaY(:,:,1)
      call diag_lap_block(ilapY(:,:,1), ny, wilY(:,1))
    endif

    if(linZ .eq. 2*nz) then
      ilapZ(:,:,1) = laplaZ(:,:,1)
      call diag_lap_block(ilapZ(:,:,1), nz, wilZ(:,1))
      ilapZ(:,:,2) = laplaZ(:,:,2)
      call diag_lap_block(ilapZ(:,:,2), nz, wilZ(:,2))
    else
      ilapZ(:,:,1) = laplaZ(:,:,1)
      call diag_lap_block(ilapZ(:,:,1), nz, wilZ(:,1))
    endif

#else
    !---------------------------------------------------------------------------
    !NS:
    ! This part acts in case of periodic boundary conditions
    ! Computes the Lagrange derivative coefficients for this particular
    ! symmetry combination.
    ! Employs phase shift to make even-N LF functions strictly periodic
    ! So now the derivative matrices are complex
    ! Therefore for reduced symmetries:
    !          der(:,:,1)-real part with even proj
    !          der(:,:,2)-imag part with even proj
    !          der(:,:,3)-ireal part with odd proj
    !          der(:,:,4)-imag part with odd proj
    ! else:
    !          der(:,:,1)-real part
    !          der(:,:,2)-imag part
    !---------------------------------------------------------------------------
    do i=1,nx
        do j=1,nx
            A           = (pi * (i-j))  /linX
            sinA        = sin(A)
            B           = (pi * (i+j-1))/linX
            sinB        = sin(B)

            E = (-1)**(i-j)  *pi/(linX*dx*sinA)
            F = (-1)**(i+j-1)*pi/(linX*dx*sinB)

            !adding phase shifts reals
            C=E*cos(k_shx*(i-j)  *dx)
            D=F*cos(k_shx*(i+j-1)*dx)

            if(i.eq.j) C = 0

            derX(i,j,1) = $DERX_ONE
            derX(i,j,3) = $DERX_TWO

            !adding phase shifts imag
            C=E*sin(k_shx*(i-j)  *dx)
            D=F*sin(k_shx*(i+j-1)*dx)

            if(i.eq.j) C = k_shx

            derX(i,j,2) = $DERX_ONE
            derX(i,j,4) = $DERX_TWO

        enddo
    enddo

    !---------------------------------------------------------------------------
    ! Attention: this construction for the laplacian needs doublechecking for
    ! non-local derivative combinations
    if(linX .eq. 2*nx) then
      ! X-axis is symmetry reduced:
      !e.g., for even wf f(x)=f*(-x):
      !     Re{Delta^+_xx} = Re{Nabla^-_x} \cdot Re{Nabla^+_x} -
      !     Im{Nabla^+_x} \cdot Im{ Nabla^+_x}
      !     Im{Delta^+_xx} = Re{Nabla^+_x} \cdot Im{Nabla^+_x} +
      !     Im{Nabla^-_x} \cdot Re{ Nabla^+_x}
      LaplaX(:,:,1) = matmul(derX(:,:,3),derX(:,:,1)) -                        &
      &               matmul(derX(:,:,2),derX(:,:,2))
      LaplaX(:,:,2) = matmul(derX(:,:,1),derX(:,:,2)) +                        &
      &               matmul(derX(:,:,4),derX(:,:,1))
      LaplaX(:,:,3) = matmul(derX(:,:,1),derX(:,:,3)) -                        &
      &               matmul(derX(:,:,4),derX(:,:,4))
      LaplaX(:,:,4) = matmul(derX(:,:,2),derX(:,:,3)) +                        &
      &               matmul(derX(:,:,3),derX(:,:,4))
    else
      ! X-axis is not symmetry reduced: Delta_xx = Nabla_x * Nabla_x
      LaplaX(:,:,1) = matmul(derX(:,:,1),derX(:,:,1)) -                        &
      &               matmul(derX(:,:,2),derX(:,:,2))
      LaplaX(:,:,2) = matmul(derX(:,:,2),derX(:,:,1)) +                        &
      &               matmul(derX(:,:,1),derX(:,:,2))
      LaplaX(:,:,3) = 0.d0
      LaplaX(:,:,4) = 0.d0
    endif

    do i=1,ny
        do j=1,ny
            A           = (pi * (i - j))  /linY
            sinA        = sin(A)
            B           = (pi * (i + j-1))/linY
            sinB        = sin(B)

            E = (-1)**(i-j)  *pi/(linY*dx*sinA)
            F = (-1)**(i+j-1)*pi/(linY*dx*sinB)

            !adding phase shifts reals
            C=E*cos(k_shy*(i-j)  *dx)
            D=F*cos(k_shy*(i+j-1)*dx)

            if(i.eq.j) C = 0

            derY(i,j,1) = $DERY_ONE
            derY(i,j,3) = $DERY_TWO

            !adding phase shifts imag
            C=E*sin(k_shy*(i-j)  *dx)
            D=F*sin(k_shy*(i+j-1)*dx)

            if(i.eq.j) C = k_shy

            derY(i,j,2) = $DERY_ONE
            derY(i,j,4) = $DERY_TWO

        enddo
    enddo

    !---------------------------------------------------------------------------
    ! Attention: this construction for the laplacian needs doublechecking for
    ! non-local derivative combinations
    if(linY .eq. 2*ny) then
      ! Y-axis is symmetry reduced:
      !e.g., for even wf f(y)=f*(-y):
      !     Re{Delta^+_yy} = Re{Nabla^-_y} \cdot Re{Nabla^+_y} -
      !     Im{Nabla^+_y} \cdot Im{ Nabla^+_y}
      !     Im{Delta^+_yy} = Re{Nabla^+_y} \cdot Im{Nabla^+_y} +
      !     Im{Nabla^-_y} \cdot Re{ Nabla^+_y}
      LaplaY(:,:,1) = matmul(derY(:,:,3),derY(:,:,1)) -                        &
      &               matmul(derY(:,:,2),derY(:,:,2))
      LaplaY(:,:,2) = matmul(derY(:,:,1),derY(:,:,2)) +                        &
      &               matmul(derY(:,:,4),derY(:,:,1))
      LaplaY(:,:,3) = matmul(derY(:,:,1),derY(:,:,3)) -                        &
      &               matmul(derY(:,:,4),derY(:,:,4))
      LaplaY(:,:,4) = matmul(derY(:,:,2),derY(:,:,3)) +                        &
      &               matmul(derY(:,:,3),derY(:,:,4))
    else
      ! X-axis is not symmetry reduced: Delta_xx = Nabla_x * Nabla_x
      LaplaY(:,:,1) = matmul(derY(:,:,1),derY(:,:,1)) -                        &
      &               matmul(derY(:,:,2),derY(:,:,2))
      LaplaY(:,:,2) = matmul(derY(:,:,2),derY(:,:,1)) +                        &
      &               matmul(derY(:,:,1),derY(:,:,2))
      LaplaY(:,:,3) = 0.d0
      LaplaY(:,:,4) = 0.d0
    endif


    do i=1,nz
        do j=1,nz
            A           = (pi * (i - j))  /linZ
            sinA        = sin(A)
            B           = (pi * (i + j-1))/linZ
            sinB        = sin(B)

            E = (-1)**(i-j)  *pi/(linZ*dx*sinA)
            F = (-1)**(i+j-1)*pi/(linZ*dx*sinB)

            !adding phase shifts reals
            C=E*cos(k_shz*(i-j)  *dx)
            D=F*cos(k_shz*(i+j-1)*dx)

            if(i.eq.j) C = 0

            derZ(i,j,1) = $DERZ_ONE
            derZ(i,j,3) = $DERZ_TWO

            !adding phase shifts imag
            C=E*sin(k_shz*(i-j)  *dx)
            D=F*sin(k_shz*(i+j-1)*dx)

            if(i.eq.j) C = k_shz

            derZ(i,j,2) = $DERZ_ONE
            derZ(i,j,4) = $DERZ_TWO

        enddo
    enddo

    !---------------------------------------------------------------------------
    ! Attention: this construction for the laplacian needs doublechecking for
    ! non-local derivative combinations
    if(linZ .eq. 2*nz) then
      ! Z-axis is symmetry reduced:
      !e.g., for even wf f(z)=f*(-z):
      !     Re{Delta^+_zz} = Re{Nabla^-_z} \cdot Re{Nabla^+_z} -
      !     Im{Nabla^+_z} \cdot Im{ Nabla^+_z}
      !     Im{Delta^+_zz} = Re{Nabla^+_z} \cdot Im{Nabla^+_z} +
      !     Im{Nabla^-_z} \cdot Re{ Nabla^+_z}
      LaplaZ(:,:,1) = matmul(derZ(:,:,3),derZ(:,:,1)) -                        &
      &               matmul(derZ(:,:,2),derZ(:,:,2))
      LaplaZ(:,:,2) = matmul(derZ(:,:,1),derZ(:,:,2)) +                        &
      &               matmul(derZ(:,:,4),derZ(:,:,1))
      LaplaZ(:,:,3) = matmul(derZ(:,:,1),derZ(:,:,3)) -                        &
      &               matmul(derZ(:,:,4),derZ(:,:,4))
      LaplaZ(:,:,4) = matmul(derZ(:,:,2),derZ(:,:,3)) +                        &
      &               matmul(derZ(:,:,3),derZ(:,:,4))
    else
      ! X-axis is not symmetry reduced: Delta_xx = Nabla_x * Nabla_x
      LaplaZ(:,:,1) = matmul(derZ(:,:,1),derZ(:,:,1)) -                        &
      &               matmul(derZ(:,:,2),derZ(:,:,2))
      LaplaZ(:,:,2) = matmul(derZ(:,:,2),derZ(:,:,1)) +                        &
      &               matmul(derZ(:,:,1),derZ(:,:,2))
      LaplaZ(:,:,3) = 0.d0
      LaplaZ(:,:,4) = 0.d0
    endif
#endif

    ! Complex copies for the ZGEMM-based kernels: zero imaginary part.
    ! (2x flops vs two real GEMMs, see the module header.)
    allocate(derXc(nx,nx,4),   derYc(ny,ny,4),   derZc(nz,nz,4))
    allocate(laplaXc(nx,nx,4), laplaYc(ny,ny,4), laplaZc(nz,nz,4))
    derXc   = cmplx(derX,   0.0d0, KIND=dp)
    derYc   = cmplx(derY,   0.0d0, KIND=dp)
    derZc   = cmplx(derZ,   0.0d0, KIND=dp)
    laplaXc = cmplx(laplaX, 0.0d0, KIND=dp)
    laplaYc = cmplx(laplaY, 0.0d0, KIND=dp)
    laplaZc = cmplx(laplaZ, 0.0d0, KIND=dp)

 end subroutine inilag

 subroutine diag_lap_block(A, n, w)
    !---------------------------------------------------------------------------
    ! Diagonalizes one symmetric Laplacian block with DSYEV, destroying A and
    ! returning its eigenvector matrix in place; w receives the eigenvalues
    ! ascending (most negative first). Workspace via the standard size query.
    !---------------------------------------------------------------------------
    integer, intent(in)          :: n
    real(KIND=dp), intent(inout) :: A(n,n)
    real(KIND=dp), intent(out)   :: w(n)

    real(KIND=dp)                :: qwork(1)
    real(KIND=dp), allocatable   :: work(:)
    integer                      :: lwork, info

    external dsyev

    lwork = -1
    call dsyev('V','U',n,A,n,w,qwork,lwork,info)
    lwork = int(qwork(1))
    allocate(work(lwork))
    call dsyev('V','U',n,A,n,w,work,lwork,info)
    if(info .ne. 0) then
      write(*,'(a,i0,a)') 'ERROR: DSYEV failed on a Laplacian block, info = ', info, &
                          ' (inverse-Laplacian initialization)'
      stop
    endif
    deallocate(work)

 end subroutine diag_lap_block


$N2 subroutine Derive_tot_3D(f, px, py, pz, df, ddf)
$N2    !---------------------------------------------------------------------------
$N2    ! Subroutine that computes the following derivatives on the mesh
$N2    !
$N2    ! first order derivatives              : x,y,z
$N2    ! diagonal second order derivatives    : xx, yy, zz
$N2    ! optionally, non-diagonal second order: xy, xz and zz
$N2    !
$N2    ! df(:,1)    = First order derivative in the x direction
$N2    ! df(:,1)    = First order derivative in the y direction
$N2    ! df(:,1)    = First order derivative in the z direction
$N2    ! ddf(:,i,j) = Second order derivative in the (i,j) direction.
$N2    !
$N2    ! px = sign of the symmetry transformation in the x-direction
$N2    ! py = sign of the symmetry transformation in the y-direction
$N2    ! pz = sign of the symmetry transformation in the z-direction
$N2    !
$N2    ! Note that higher-order derivative tensors are stored in lexicographical order
$N2    ! in order to cut down on the number of indices and wasted computation.
$N2    !            1    2    3    4    5    6    7    8    9    10
$N2    ! 1st order: Dx   Dy   Dz
$N2    ! 2nd order: Dxx  Dxy  Dxz  Dyy  Dyz  Dzz
$N2    ! 3rd order: Dxxx Dxxy Dxxz Dxyy Dxyz Dxzz Dyyy Dyyz Dyzz Dzzz
$N2    !---------------------------------------------------------------------------
$N2
$N2    real(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
$N2    real(KIND=dp), intent(out), target, contiguous :: df(:,:,:,:), ddf(:,:,:,:)
$N2    integer, intent(in)        :: px,py,pz
$N2
$N2    integer                    :: k, sx, sy,sz
$N2    real(KIND=dp), pointer, contiguous :: fxp(:,:), gx1(:,:), gx2(:,:)
$N2    real(KIND=dp), pointer, contiguous :: fy(:,:), gy1(:,:), gy2(:,:)
$N2    real(KIND=dp), pointer, contiguous :: fz(:,:), gz1(:,:), gz2(:,:)
$N2
$N2    sx = (-px + 3)/2 ! These are equal to
$N2    sy = (-py + 3)/2 !    1    if pi =   -1  or 0
$N2    sz = (-pz + 3)/2 !    2    if pi =   +1
$N2
$N2    ! All products below go straight onto the flat mesh storage through
$N2    ! bounds-remapped pointers - no packing, no temporaries. The operator
$N2    ! columns derX(1,1,s) etc. are dense views already (column stride n).
$N2    ! X-direction: operator acts on the first index; f and the df/ddf
$N2    ! slots ARE (nx,ny*nz) matrices in memory.
$N2    fxp(1:nx,1:ny*nz) => f
$N2    gx1(1:nx,1:ny*nz) => df(:,:,:,1)
$N2    gx2(1:nx,1:ny*nz) => ddf(:,:,:,1)
$N2    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX  (1,1,sx),nx, fxp,nx, 0.0d0,gx1,nx)
$N2    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, laplaX(1,1,sx),nx, fxp,nx, 0.0d0,gx2,nx)
$N2
$N2    ! Y-direction: one small product per z-plane, C_k = F_k * A^T.
$N2    do k=1,nz
$N2     fy(1:nx,1:ny)  => f(:,:,k)
$N2     gy1(1:nx,1:ny) => df(:,:,k,2)
$N2     gy2(1:nx,1:ny) => ddf(:,:,k,4)
$N2     call dgemm('N','T',nx,ny,ny, 1.0d0, fy,nx, derY  (1,1,sy),ny, 0.0d0,gy1,nx)
$N2     call dgemm('N','T',nx,ny,ny, 1.0d0, fy,nx, laplaY(1,1,sy),ny, 0.0d0,gy2,nx)
$N2    enddo
$N2
$N2    ! Z-direction: the box viewed as (nx*ny,nz), one product.
$N2    fz(1:nx*ny,1:nz)  => f
$N2    gz1(1:nx*ny,1:nz) => df(:,:,:,3)
$N2    gz2(1:nx*ny,1:nz) => ddf(:,:,:,6)
$N2    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fz,nx*ny, derZ  (1,1,sz),nz, 0.0d0,gz1,nx*ny)
$N2    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fz,nx*ny, laplaZ(1,1,sz),nz, 0.0d0,gz2,nx*ny)
$N2ALL !---------------------------------------------------------------------------
$N2ALL ! Off-diagonal second order derivatives: Y applied to the x-derivative,
$N2ALL ! Z applied to the x- and y-derivatives. Same zero-copy pattern.
$N2ALL do k=1,nz
$N2ALL  fy(1:nx,1:ny) => df(:,:,k,1)
$N2ALL  gy2(1:nx,1:ny) => ddf(:,:,k,2)
$N2ALL  call dgemm('N','T',nx,ny,ny, 1.0d0, fy,nx, derY(1,1,sy),ny, 0.0d0,gy2,nx)
$N2ALL enddo
$N2ALL
$N2ALL fz(1:nx*ny,1:nz) => df(:,:,:,1)
$N2ALL gz2(1:nx*ny,1:nz) => ddf(:,:,:,3)
$N2ALL call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fz,nx*ny, derZ(1,1,sz),nz, 0.0d0,gz2,nx*ny)
$N2ALL fz(1:nx*ny,1:nz) => df(:,:,:,2)
$N2ALL gz2(1:nx*ny,1:nz) => ddf(:,:,:,5)
$N2ALL call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fz,nx*ny, derZ(1,1,sz),nz, 0.0d0,gz2,nx*ny)
$N2ALL !---------------------------------------------------------------------------
$N2 end subroutine Derive_tot_3D

$N2 subroutine Derive_tot_1d(f, px, py, pz, df, ddf)
$N2    !---------------------------------------------------------------------------
$N2    ! Subroutine that computes the gradient of a function on the mesh, but on
$N2    ! one that is stored as a vector of nx*ny*nz points.
$N2    !----------------------------------------------------------------------------
$N2
$N2    real(KIND=dp), intent(in),target  :: f(:)
$N2    real(KIND=dp), intent(out),target,contiguous :: df(:,:), ddf(:,:)
$N2    integer, intent(in)        :: px,py,pz
$N2    real(KIND=dp), pointer, contiguous :: f3(:,:,:), df3(:,:,:,:), ddf3(:,:,:,:)
$N2
$N2    f3 (1:nx,1:ny,1:nz)      => f
$N2    df3(1:nx,1:ny,1:nz,1:3)  => df
$N2    ddf3(1:nx,1:ny,1:nz,1:6) => ddf
$N2
$N2    call Derive_tot_3d(f3, px,py,pz,df3, ddf3)
$N2
$N2 end subroutine Derive_tot_1d

$N2 subroutine Derive_tot_periodic_3D(f, px, py, pz, df, ddf)
$N2    !---------------------------------------------------------------------------
$N2    ! Subroutine that computes the following derivatives on the mesh
$N2    !
$N2    ! NS:
$N2    ! first order derivatives: x,y,z
$N2    ! diagonal second order derivatives :: xx, yy, zz
$N2    !
$N2    ! df(:,1,1)    = Real first order derivative in the x direction
$N2    ! df(:,1,2)    = Imag first order derivative in the x direction
$N2    ! df(:,2,:)    = First order derivative in the y direction
$N2    ! df(:,3,:)    = First order derivative in the z direction
$N2    ! ddf(:,1,:) = Second order derivative in the xx direction.
$N2    ! ddf(:,4,:) = Second order derivative in the yy direction.
$N2    ! ddf(:,6,:) = Second order derivative in the zz direction.
$N2    !
$N2    ! px = sign of the symmetry transformation in the x-direction
$N2    ! py = sign of the symmetry transformation in the y-direction
$N2    ! pz = sign of the symmetry transformation in the z-direction
$N2    !
$N2    ! Note that higher-order derivative tensors are stored in lexicographical order
$N2    ! in order to cut down on the number of indices and wasted computation.
$N2    !            1    2    3    4    5    6    7    8    9    10
$N2    ! 1st order: Dx   Dy   Dz
$N2    ! 2nd order: Dxx  Dxy  Dxz  Dyy  Dyz  Dzz
$N2    ! 3rd order: Dxxx Dxxy Dxxz Dxyy Dxyz Dxzz Dyyy Dyyz Dyzz Dzzz
$N2    !---------------------------------------------------------------------------
$N2
$N2    real(KIND=dp), intent(in), target, contiguous  :: f(:,:,:,:)
$N2    real(KIND=dp), intent(out), target, contiguous :: df(:,:,:,:,:), ddf(:,:,:,:,:)
$N2    integer, intent(in)        :: px(2), py(2), pz(2)
$N2    integer                    :: k
$N2    integer                    :: sx(2), sy(2), sz(2)
$N2    real(KIND=dp), pointer, contiguous :: fr(:,:), fi(:,:)
$N2    real(KIND=dp), pointer, contiguous :: gr(:,:), gi(:,:)
$N2    real(KIND=dp), pointer, contiguous :: hr(:,:), hi(:,:)
$N2
$N2    sx = (-px + 1)/2*2 ! These are equal to
$N2    sy = (-py + 1)/2*2 !    0    if pi =   +1  or 0
$N2    sz = (-pz + 1)/2*2 !    2    if pi =   -1
$N2
$N2    !---------------------------------------------------------------------------
$N2    !  First order derivatives and diagonal second-order ones.
$N2    !NS: each complex product = four zero-copy DGEMMs; the first product
$N2    !    carries beta=0, wiping the output block (no explicit zeroing).
$N2    ! X-direction: operator acts on the first index of the flat mesh view.
$N2    fr(1:nx,1:ny*nz) => f(:,:,:,1)
$N2    fi(1:nx,1:ny*nz) => f(:,:,:,2)
$N2    gr(1:nx,1:ny*nz) => df(:,:,:,1,1)
$N2    gi(1:nx,1:ny*nz) => df(:,:,:,1,2)
$N2    hr(1:nx,1:ny*nz) => ddf(:,:,:,1,1)
$N2    hi(1:nx,1:ny*nz) => ddf(:,:,:,1,2)
$N2    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX  (1,1,1+sx(1)),nx, fr,nx, 0.0d0,gr,nx)
$N2    call dgemm('N','N',nx,ny*nz,nx,-1.0d0, derX  (1,1,2+sx(2)),nx, fi,nx, 1.0d0,gr,nx)
$N2    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX  (1,1,2+sx(1)),nx, fr,nx, 0.0d0,gi,nx)
$N2    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX  (1,1,1+sx(2)),nx, fi,nx, 1.0d0,gi,nx)
$N2    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, laplaX(1,1,1+sx(1)),nx, fr,nx, 0.0d0,hr,nx)
$N2    call dgemm('N','N',nx,ny*nz,nx,-1.0d0, laplaX(1,1,2+sx(2)),nx, fi,nx, 1.0d0,hr,nx)
$N2    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, laplaX(1,1,2+sx(1)),nx, fr,nx, 0.0d0,hi,nx)
$N2    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, laplaX(1,1,1+sx(2)),nx, fi,nx, 1.0d0,hi,nx)
$N2    ! Y-direction: per z-plane products C = F * A^T.
$N2    do k=1,nz
$N2      fr(1:nx,1:ny) => f(:,:,k,1)
$N2      fi(1:nx,1:ny) => f(:,:,k,2)
$N2      gr(1:nx,1:ny) => df(:,:,k,2,1)
$N2      gi(1:nx,1:ny) => df(:,:,k,2,2)
$N2      hr(1:nx,1:ny) => ddf(:,:,k,4,1)
$N2      hi(1:nx,1:ny) => ddf(:,:,k,4,2)
$N2      call dgemm('N','T',nx,ny,ny, 1.0d0, fr,nx, derY  (1,1,1+sy(1)),ny, 0.0d0,gr,nx)
$N2      call dgemm('N','T',nx,ny,ny,-1.0d0, fi,nx, derY  (1,1,2+sy(2)),ny, 1.0d0,gr,nx)
$N2      call dgemm('N','T',nx,ny,ny, 1.0d0, fr,nx, derY  (1,1,2+sy(1)),ny, 0.0d0,gi,nx)
$N2      call dgemm('N','T',nx,ny,ny, 1.0d0, fi,nx, derY  (1,1,1+sy(2)),ny, 1.0d0,gi,nx)
$N2      call dgemm('N','T',nx,ny,ny, 1.0d0, fr,nx, laplaY(1,1,1+sy(1)),ny, 0.0d0,hr,nx)
$N2      call dgemm('N','T',nx,ny,ny,-1.0d0, fi,nx, laplaY(1,1,2+sy(2)),ny, 1.0d0,hr,nx)
$N2      call dgemm('N','T',nx,ny,ny, 1.0d0, fr,nx, laplaY(1,1,2+sy(1)),ny, 0.0d0,hi,nx)
$N2      call dgemm('N','T',nx,ny,ny, 1.0d0, fi,nx, laplaY(1,1,1+sy(2)),ny, 1.0d0,hi,nx)
$N2    enddo
$N2    ! Z-direction: the whole box as (nx*ny, nz).
$N2    fr(1:nx*ny,1:nz) => f(:,:,:,1)
$N2    fi(1:nx*ny,1:nz) => f(:,:,:,2)
$N2    gr(1:nx*ny,1:nz) => df(:,:,:,3,1)
$N2    gi(1:nx*ny,1:nz) => df(:,:,:,3,2)
$N2    hr(1:nx*ny,1:nz) => ddf(:,:,:,6,1)
$N2    hi(1:nx*ny,1:nz) => ddf(:,:,:,6,2)
$N2    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, derZ  (1,1,1+sz(1)),nz, 0.0d0,gr,nx*ny)
$N2    call dgemm('N','T',nx*ny,nz,nz,-1.0d0, fi,nx*ny, derZ  (1,1,2+sz(2)),nz, 1.0d0,gr,nx*ny)
$N2    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, derZ  (1,1,2+sz(1)),nz, 0.0d0,gi,nx*ny)
$N2    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fi,nx*ny, derZ  (1,1,1+sz(2)),nz, 1.0d0,gi,nx*ny)
$N2    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, laplaZ(1,1,1+sz(1)),nz, 0.0d0,hr,nx*ny)
$N2    call dgemm('N','T',nx*ny,nz,nz,-1.0d0, fi,nx*ny, laplaZ(1,1,2+sz(2)),nz, 1.0d0,hr,nx*ny)
$N2    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, laplaZ(1,1,2+sz(1)),nz, 0.0d0,hi,nx*ny)
$N2    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fi,nx*ny, laplaZ(1,1,1+sz(2)),nz, 1.0d0,hi,nx*ny)
$N2ALL !---------------------------------------------------------------------------
$N2ALL ! Off-diagonal second order derivatives: chained products on the
$N2ALL ! first-order slots, same four-DGEMM complex expansion.
$N2ALL do k=1,nz
$N2ALL   fr(1:nx,1:ny) => df(:,:,k,1,1)
$N2ALL   fi(1:nx,1:ny) => df(:,:,k,1,2)
$N2ALL   gr(1:nx,1:ny) => ddf(:,:,k,2,1)
$N2ALL   gi(1:nx,1:ny) => ddf(:,:,k,2,2)
$N2ALL   call dgemm('N','T',nx,ny,ny, 1.0d0, fr,nx, derY(1,1,1+sy(1)),ny, 0.0d0,gr,nx)
$N2ALL   call dgemm('N','T',nx,ny,ny,-1.0d0, fi,nx, derY(1,1,2+sy(2)),ny, 1.0d0,gr,nx)
$N2ALL   call dgemm('N','T',nx,ny,ny, 1.0d0, fr,nx, derY(1,1,2+sy(1)),ny, 0.0d0,gi,nx)
$N2ALL   call dgemm('N','T',nx,ny,ny, 1.0d0, fi,nx, derY(1,1,1+sy(2)),ny, 1.0d0,gi,nx)
$N2ALL enddo
$N2ALL
$N2ALL ! XZ-derivative: box view of df slot 1.
$N2ALL fr(1:nx*ny,1:nz) => df(:,:,:,1,1)
$N2ALL fi(1:nx*ny,1:nz) => df(:,:,:,1,2)
$N2ALL gr(1:nx*ny,1:nz) => ddf(:,:,:,3,1)
$N2ALL gi(1:nx*ny,1:nz) => ddf(:,:,:,3,2)
$N2ALL call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, derZ(1,1,1+sz(1)),nz, 0.0d0,gr,nx*ny)
$N2ALL call dgemm('N','T',nx*ny,nz,nz,-1.0d0, fi,nx*ny, derZ(1,1,2+sz(2)),nz, 1.0d0,gr,nx*ny)
$N2ALL call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, derZ(1,1,2+sz(1)),nz, 0.0d0,gi,nx*ny)
$N2ALL call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fi,nx*ny, derZ(1,1,1+sz(2)),nz, 1.0d0,gi,nx*ny)
$N2ALL ! YZ-derivative: box view of df slot 2.
$N2ALL fr(1:nx*ny,1:nz) => df(:,:,:,2,1)
$N2ALL fi(1:nx*ny,1:nz) => df(:,:,:,2,2)
$N2ALL gr(1:nx*ny,1:nz) => ddf(:,:,:,5,1)
$N2ALL gi(1:nx*ny,1:nz) => ddf(:,:,:,5,2)
$N2ALL call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, derZ(1,1,1+sz(1)),nz, 0.0d0,gr,nx*ny)
$N2ALL call dgemm('N','T',nx*ny,nz,nz,-1.0d0, fi,nx*ny, derZ(1,1,2+sz(2)),nz, 1.0d0,gr,nx*ny)
$N2ALL call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, derZ(1,1,2+sz(1)),nz, 0.0d0,gi,nx*ny)
$N2ALL call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fi,nx*ny, derZ(1,1,1+sz(2)),nz, 1.0d0,gi,nx*ny)
$N2    !---------------------------------------------------------------------------
$N2 end subroutine Derive_tot_periodic_3D

$N2 subroutine Derive_tot_periodic_1d(f, px, py, pz, df, ddf)
$N2    !---------------------------------------------------------------------------
$N2    ! Subroutine that computes the gradient of a function on the mesh, but on
$N2    ! one that is stored as a vector of nx*ny*nz points.
$N2    !----------------------------------------------------------------------------
$N2    real(KIND=dp), intent(in) ,target,contiguous  :: f(:,:)
$N2    real(KIND=dp), intent(out),target,contiguous  :: df(:,:,:)
$N2    real(KIND=dp), intent(out),target,contiguous  :: ddf(:,:,:)
$N2    integer, intent(in)        :: px(:),py(:),pz(:)
$N2    real(KIND=dp), pointer     :: f3(:,:,:,:), df3(:,:,:,:,:)
$N2    real(KIND=dp), pointer     :: ddf3(:,:,:,:,:)
$N2
$N2    f3(1:nx,1:ny,1:nz,1:2)       => f(:,:)
$N2    df3(1:nx,1:ny,1:nz,1:3,1:2)  => df(:,:,:)
$N2    ddf3(1:nx,1:ny,1:nz,1:6,1:2) => ddf(:,:,:)
$N2
$N2    call Derive_tot_periodic_3d(f3, px,py,pz,df3, ddf3)
$N2
$N2 end subroutine Derive_tot_periodic_1d

$N3ALL subroutine Derive_tot_3D(f, px, py, pz, df, ddf, dddf)
$N3ALL    !---------------------------------------------------------------------------
$N3ALL    ! Subroutine that computes the following derivatives on the mesh
$N3ALL    !
$N3ALL    ! first order derivatives: x,y,z
$N3ALL    ! all second order derivatives :: xx, xy, xz, yx, yy, yz, zx, zy, zz
$N3ALL    ! all third order derivatives  :: .....
$N3ALL    !
$N3ALL    ! df(:,1)    = First order derivative in the x direction
$N3ALL    ! df(:,1)    = First order derivative in the y direction
$N3ALL    ! df(:,1)    = First order derivative in the z direction
$N3ALL    ! ddf(:,i,j) = Second order derivative in the (i,j) direction.
$N3ALL    ! dddf(:,i,j,k) =  third order derivative (i,j,k)
$N3ALL    !
$N3ALL    ! px = sign of the symmetry transformation in the x-direction
$N3ALL    ! py = sign of the symmetry transformation in the y-direction
$N3ALL    ! pz = sign of the symmetry transformation in the z-direction
$N3ALL    !
$N3ALL    ! Note that higher-order derivative tensors are stored in lexicographical order
$N3ALL    ! in order to cut down on the number of indices and wasted computation.
$N3ALL    !            1    2    3    4    5    6    7    8    9    10
$N3ALL    ! 1st order: Dx   Dy   Dz
$N3ALL    ! 2nd order: Dxx  Dxy  Dxz  Dyy  Dyz  Dzz
$N3ALL    ! 3rd order: Dxxx Dxxy Dxxz Dxyy Dxyz Dxzz Dyyy Dyyz Dyzz Dzz
$N3ALL    !---------------------------------------------------------------------------
$N3ALL
$N3ALL    real(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
$N3ALL    real(KIND=dp), intent(out), target, contiguous :: df(:,:,:,:), ddf(:,:,:,:)
$N3ALL    real(KIND=dp), intent(out), target, contiguous :: dddf(:,:,:,:)
$N3ALL    integer, intent(in)        :: px,py,pz
$N3ALL
$N3ALL    integer                    :: k, sx, sy, sz, ax, ay, az
$N3ALL    real(KIND=dp), pointer, contiguous :: fp(:,:), gp(:,:), hp(:,:), sp(:,:), tp(:,:)
$N3ALL    real(KIND=dp), pointer, contiguous :: fl(:,:), gl(:,:), hl(:,:)
$N3ALL    real(KIND=dp), pointer, contiguous :: fb(:,:), qb(:,:), hb(:,:)
$N3ALL
$N3ALL    sx = (-px + 3)/2 ! These are equal to
$N3ALL    sy = (-py + 3)/2 !    1    if pi =   -1  or 0
$N3ALL    sz = (-pz + 3)/2 !    2    if pi =   +1
$N3ALL    ax = 3 - sx ! These are equal to
$N3ALL    ay = 3 - sy !    2    if si =    1
$N3ALL    az = 3 - sz !    1    if si =    2
$N3ALL    !---------------------------------------------------------------------------
$N3ALL    !  First order derivatives and diagonal second-order ones
$N3ALL    !  Same zero-copy scheme as the N2 variant: X on the flat mesh view,
$N3ALL    !  Y per z-plane, Z over the whole box.
$N3ALL    fp(1:nx,1:ny*nz) => f
$N3ALL    gp(1:nx,1:ny*nz) => df(:,:,:,1)
$N3ALL    hp(1:nx,1:ny*nz) => ddf(:,:,:,1)
$N3ALL    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX  (1,1,sx),nx, fp,nx, 0.0d0,gp,nx)
$N3ALL    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, laplaX(1,1,sx),nx, fp,nx, 0.0d0,hp,nx)
$N3ALL    do k=1,nz
$N3ALL      fl(1:nx,1:ny) => f(:,:,k)
$N3ALL      gl(1:nx,1:ny) => df(:,:,k,2)
$N3ALL      hl(1:nx,1:ny) => ddf(:,:,k,4)
$N3ALL      call dgemm('N','T',nx,ny,ny, 1.0d0, fl,nx, derY  (1,1,sy),ny, 0.0d0,gl,nx)
$N3ALL      call dgemm('N','T',nx,ny,ny, 1.0d0, fl,nx, laplaY(1,1,sy),ny, 0.0d0,hl,nx)
$N3ALL    enddo
$N3ALL    fb(1:nx*ny,1:nz) => f
$N3ALL    qb(1:nx*ny,1:nz) => df(:,:,:,3)
$N3ALL    hb(1:nx*ny,1:nz) => ddf(:,:,:,6)
$N3ALL    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fb,nx*ny, derZ  (1,1,sz),nz, 0.0d0,qb,nx*ny)
$N3ALL    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fb,nx*ny, laplaZ(1,1,sz),nz, 0.0d0,hb,nx*ny)
$N3ALL    !---------------------------------------------------------------------------
$N3ALL    ! Off-diagonal second order derivatives
$N3ALL    do k=1,nz
$N3ALL      fl(1:nx,1:ny) => df(:,:,k,1)
$N3ALL      gl(1:nx,1:ny) => ddf(:,:,k,2)
$N3ALL      call dgemm('N','T',nx,ny,ny, 1.0d0, fl,nx, derY(1,1,sy),ny, 0.0d0,gl,nx)
$N3ALL    enddo
$N3ALL
$N3ALL    fb(1:nx*ny,1:nz) => df(:,:,:,1)
$N3ALL    qb(1:nx*ny,1:nz) => ddf(:,:,:,3)
$N3ALL    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fb,nx*ny, derZ(1,1,sz),nz, 0.0d0,qb,nx*ny)
$N3ALL    fb(1:nx*ny,1:nz) => df(:,:,:,2)
$N3ALL    qb(1:nx*ny,1:nz) => ddf(:,:,:,5)
$N3ALL    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fb,nx*ny, derZ(1,1,sz),nz, 0.0d0,qb,nx*ny)
$N3ALL    !---------------------------------------------------------------------------
$N3ALL    ! Third order derivatives
$N3ALL    ! Third order derivatives: chained products on the second-order slots;
$N3ALL    ! mixed slots use the opposite symmetry columns ax/ay/az.
$N3ALL    sp(1:nx,1:ny*nz) => ddf(:,:,:,1)
$N3ALL    tp(1:nx,1:ny*nz) => dddf(:,:,:,1)
$N3ALL    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,sx),nx, sp,nx, 0.0d0,tp,nx)
$N3ALL    sp(1:nx,1:ny*nz) => ddf(:,:,:,2)
$N3ALL    tp(1:nx,1:ny*nz) => dddf(:,:,:,2)
$N3ALL    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,ax),nx, sp,nx, 0.0d0,tp,nx)
$N3ALL    sp(1:nx,1:ny*nz) => ddf(:,:,:,3)
$N3ALL    tp(1:nx,1:ny*nz) => dddf(:,:,:,3)
$N3ALL    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,ax),nx, sp,nx, 0.0d0,tp,nx)
$N3ALL    sp(1:nx,1:ny*nz) => ddf(:,:,:,4)
$N3ALL    tp(1:nx,1:ny*nz) => dddf(:,:,:,4)
$N3ALL    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,sx),nx, sp,nx, 0.0d0,tp,nx)
$N3ALL    sp(1:nx,1:ny*nz) => ddf(:,:,:,5)
$N3ALL    tp(1:nx,1:ny*nz) => dddf(:,:,:,5)
$N3ALL    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,sx),nx, sp,nx, 0.0d0,tp,nx)
$N3ALL    sp(1:nx,1:ny*nz) => ddf(:,:,:,6)
$N3ALL    tp(1:nx,1:ny*nz) => dddf(:,:,:,6)
$N3ALL    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,sx),nx, sp,nx, 0.0d0,tp,nx)
$N3ALL    do k=1,nz
$N3ALL      fl(1:nx,1:ny) => ddf(:,:,k,4)
$N3ALL      gl(1:nx,1:ny) => dddf(:,:,k,7)
$N3ALL      call dgemm('N','T',nx,ny,ny, 1.0d0, fl,nx, derY(1,1,sy),ny, 0.0d0,gl,nx)
$N3ALL      fl(1:nx,1:ny) => ddf(:,:,k,5)
$N3ALL      gl(1:nx,1:ny) => dddf(:,:,k,8)
$N3ALL      call dgemm('N','T',nx,ny,ny, 1.0d0, fl,nx, derY(1,1,ay),ny, 0.0d0,gl,nx)
$N3ALL      fl(1:nx,1:ny) => ddf(:,:,k,6)
$N3ALL      gl(1:nx,1:ny) => dddf(:,:,k,9)
$N3ALL      call dgemm('N','T',nx,ny,ny, 1.0d0, fl,nx, derY(1,1,sy),ny, 0.0d0,gl,nx)
$N3ALL    enddo
$N3ALL    fb(1:nx*ny,1:nz) => ddf(:,:,:,6)
$N3ALL    qb(1:nx*ny,1:nz) => dddf(:,:,:,10)
$N3ALL    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fb,nx*ny, derZ(1,1,sz),nz, 0.0d0,qb,nx*ny)
$N3ALL
$N3ALL end subroutine Derive_tot_3D

$N3ALL subroutine Derive_tot_1D(f, px, py, pz, df, ddf, dddf)
$N3ALL    real(KIND=dp), intent(in),  target, contiguous :: f(:)
$N3ALL    real(KIND=dp), intent(out), target, contiguous :: df(:,:), ddf(:,:)
$N3ALL    real(KIND=dp), intent(out), target, contiguous :: dddf(:,:)
$N3ALL    integer, intent(in)        :: px,py,pz
$N3ALL
$N3ALL    real(KIND=dp), pointer :: f3(:,:,:), df3(:,:,:,:)
$N3ALL    real(KIND=dp), pointer :: ddf3(:,:,:,:), dddf3(:,:,:,:)
$N3ALL
$N3ALL       f3(1:nx, 1:ny, 1:nz)      => f
$N3ALL      df3(1:nx, 1:ny, 1:nz,1:3)  => df
$N3ALL     ddf3(1:nx, 1:ny, 1:nz,1:6)  => ddf
$N3ALL    dddf3(1:nx, 1:ny, 1:nz,1:10) => dddf
$N3ALL
$N3ALL    call Derive_tot_3D(f3, px, py, pz, df3, ddf3, dddf3)
$N3ALL
$N3ALL end subroutine Derive_tot_1D

 subroutine Derive_X_single_3D(f, px, fx)
    !---------------------------------------------------------------------------
    ! Compute the X-derivative of a single real function on the mesh.
    !
    ! fx = First order derivative in the x direction
    ! px = sign of the symmetry transformation in the x-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
    real(KIND=dp), intent(out), target, contiguous :: fx(:,:,:)
    integer, intent(in)        :: px
    integer                    :: sx
    real(KIND=dp), pointer, contiguous :: f2(:,:), x1(:,:)

    sx = (-px + 3)/2
    ! Operator acts on the first (contiguous) index: one zero-copy product.
    f2(1:nx,1:ny*nz) => f
    x1(1:nx,1:ny*nz) => fx
    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,sx),nx, f2,nx, 0.0d0,x1,nx)
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Old code line, not updated when loops got rewritten.
    ! $DERSYMX      fx3(:,j,k) = fx3(:,j,k) + matmul(A,f3($SYMPARTNERX))
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 end subroutine Derive_X_single_3D

 subroutine Derive_X_single_3D_complex(f, px, fx)
    !---------------------------------------------------------------------------
    ! Compute the X-derivative of a single complex function on the mesh.
    !
    ! fx = First order derivative in the x direction
    ! px = sign of the symmetry transformation in the x-direction
    !---------------------------------------------------------------------------
    complex(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
    complex(KIND=dp), intent(out), target, contiguous :: fx(:,:,:)
    integer, intent(in)        :: px
    integer                    :: sx
    complex(KIND=dp), pointer, contiguous :: f2(:,:), x1(:,:)

    sx = (-px + 3)/2
    ! One ZGEMM on the flat mesh view. The complex operators carry zero
    ! imaginary part, so this does 2x the strictly necessary flops.
    f2(1:nx,1:ny*nz) => f
    x1(1:nx,1:ny*nz) => fx
    call zgemm('N','N',nx,ny*nz,nx, (1.0d0,0.0d0), derXc(1,1,sx),nx, f2,nx, (0.0d0,0.0d0),x1,nx)
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Old code line, not updated when loops got rewritten.
    ! $DERSYMX      fx3(:,j,k) = fx3(:,j,k) + matmul(A,f3($SYMPARTNERX))
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 end subroutine Derive_X_single_3D_complex

 subroutine Derive_X_3D_periodic(f, px, fx)
    !---------------------------------------------------------------------------
    ! Compute the X-derivative of a single complex function on the mesh.
    !
    ! fx = First order derivative in the x direction
    ! px = sign of the symmetry transformation in the x-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous  ::  f(:,:,:,:)
    real(KIND=dp), intent(out), target, contiguous :: fx(:,:,:,:)
    integer, intent(in)        :: px(2)
    integer                    :: sx(2)
    real(KIND=dp), pointer, contiguous :: fr(:,:), fi(:,:), gr(:,:), gi(:,:)

    sx = (-px + 1)/2*2
    ! Real/imag parts live in separate contiguous blocks: zero-copy views.
    fr(1:nx,1:ny*nz) => f(:,:,:,1)
    fi(1:nx,1:ny*nz) => f(:,:,:,2)
    gr(1:nx,1:ny*nz) => fx(:,:,:,1)
    gi(1:nx,1:ny*nz) => fx(:,:,:,2)
    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,1+sx(1)),nx, fr,nx, 0.0d0,gr,nx)
    call dgemm('N','N',nx,ny*nz,nx,-1.0d0, derX(1,1,2+sx(2)),nx, fi,nx, 1.0d0,gr,nx)
    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,2+sx(1)),nx, fr,nx, 0.0d0,gi,nx)
    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, derX(1,1,1+sx(2)),nx, fi,nx, 1.0d0,gi,nx)
 end subroutine Derive_X_3D_periodic

 subroutine Derive_X_single_1D(f, px, fx)
    !---------------------------------------------------------------------------
    ! Compute the X-derivative of a single real 1D-function on the mesh.
    !
    ! fx = First order derivative in the x direction
    ! px = sign of the symmetry transformation in the x-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target  :: f(:)
    real(KIND=dp), intent(out),target  :: fx(:)
    integer, intent(in)                :: px
    real(KIND=dp), pointer, contiguous :: f3(:,:,:), fx3(:,:,:)

    f3 (1:nx,1:ny,1:nz) => f (1:nx*ny*nz)
    fx3(1:nx,1:ny,1:nz) => fx(1:nx*ny*nz)

    call Derive_X_single_3D(f3, px, fx3)
 end subroutine Derive_X_single_1D

 subroutine Derive_X_single_1D_complex(f, px, fx)
    !---------------------------------------------------------------------------
    ! Compute the X-derivative of a single complex 1D-function on the mesh.
    !  
    ! Note: this assumes IDENTICAL symmetry properties for the real and  
    !       imaginary parts of the function!
    ! 
    ! fx = First order derivative in the x direction
    ! px = sign of the symmetry transformation in the x-direction
    !---------------------------------------------------------------------------
    complex(KIND=dp), intent(in), target  :: f(:)
    complex(KIND=dp), intent(out),target  :: fx(:)
    integer, intent(in)                   :: px
    complex(KIND=dp), pointer             :: f3(:,:,:), fx3(:,:,:)

    f3 (1:nx,1:ny,1:nz) => f (1:nx*ny*nz)
    fx3(1:nx,1:ny,1:nz) => fx(1:nx*ny*nz)

    call Derive_X_single_3D_complex(f3, px, fx3)
 end subroutine Derive_X_single_1D_complex

 subroutine Derive_X_1D_periodic(f, px, fx)
    !---------------------------------------------------------------------------
    ! Compute the X-derivative of a single 1D-function on the mesh.
    !
    ! fx = First order derivative in the x direction
    ! px = sign of the symmetry transformation in the x-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous  :: f(:,:)
    real(KIND=dp), intent(out),target, contiguous  :: fx(:,:)
    integer, intent(in)                :: px(2)
    real(KIND=dp), pointer             :: f3(:,:,:,:), fx3(:,:,:,:)

    f3 (1:nx,1:ny,1:nz,1:2) => f (:,:)
    fx3(1:nx,1:ny,1:nz,1:2) => fx(:,:)

    call Derive_X_3D_periodic(f3, px, fx3)
 end subroutine Derive_X_1D_periodic

 subroutine Derive_X_spwf(f, px, fx)
    !---------------------------------------------------------------------------
    ! Compute the X-derivative of four 1D-functions on the mesh.
    !
    ! fx = First order derivative in the x direction
    ! px = sign of the symmetry transformation in the x-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in)  :: f(:,:)
    real(KIND=dp), intent(out) :: fx(:,:)
    integer, intent(in)        :: px(4)
    integer                    :: m

    call start_timer(T_der_kernel)
#if(USE_Periodic>0)
    do m=1,2
     call Derive_X_1D_periodic(f(:,2*m-1:2*m), px(2*m-1:2*m), fx(:,2*m-1:2*m))
    enddo
#else
    do m=1,4
     call Derive_X_single_1D(f(:,m), px(m), fx(:,m))
    enddo
#endif
    call stop_timer(T_der_kernel)
 end subroutine Derive_X_spwf

 subroutine Derive_X_spwf_acc(f, px, fx, coef)
    !---------------------------------------------------------------------------
    ! Accumulating variant of Derive_X_spwf, used by the generated action to
    ! fold its final accumulation pass into the derivative kernel:
    !   fx = fx + coef * dX f
    !
    ! The output is NOT wiped first: previous content of fx is kept.
    ! px  = sign of the symmetry transformation in the x-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous :: f(:,:)
    real(KIND=dp), intent(inout), target, contiguous :: fx(:,:)
    integer, intent(in)          :: px(4)
    real(KIND=dp), intent(in)    :: coef
    integer                      :: m, s1, s2
    real(KIND=dp), pointer, contiguous :: f2(:,:), x2(:,:), fr(:,:), fi(:,:), gr(:,:), gi(:,:)

    call start_timer(T_der_kernel)
#if(USE_Periodic>0)
    ! Component pairs (2m-1,2m) form one complex function each; real and
    ! imaginary parts live in separate contiguous blocks (zero-copy views).
    do m=1,2
     s1 = (-px(2*m-1) + 1)/2*2
     s2 = (-px(2*m)   + 1)/2*2
     fr(1:nx,1:ny*nz) => f(:,2*m-1)
     fi(1:nx,1:ny*nz) => f(:,2*m)
     gr(1:nx,1:ny*nz) => fx(:,2*m-1)
     gi(1:nx,1:ny*nz) => fx(:,2*m)
     call dgemm('N','N',nx,ny*nz,nx, coef, derX(1,1,1+s1),nx, fr,nx, 1.0d0,gr,nx)
     call dgemm('N','N',nx,ny*nz,nx,-coef, derX(1,1,2+s2),nx, fi,nx, 1.0d0,gr,nx)
     call dgemm('N','N',nx,ny*nz,nx, coef, derX(1,1,2+s1),nx, fr,nx, 1.0d0,gi,nx)
     call dgemm('N','N',nx,ny*nz,nx, coef, derX(1,1,1+s2),nx, fi,nx, 1.0d0,gi,nx)
    enddo
#else
    do m=1,4
     s1 = (-px(m) + 3)/2
     f2(1:nx,1:ny*nz) => f(:,m)
     x2(1:nx,1:ny*nz) => fx(:,m)
     call dgemm('N','N',nx,ny*nz,nx, coef, derX(1,1,s1),nx, f2,nx, 1.0d0,x2,nx)
    enddo
#endif
    call stop_timer(T_der_kernel)
 end subroutine Derive_X_spwf_acc

  subroutine Derive_Y_single_3D(f, py, fy)
    !---------------------------------------------------------------------------
    ! Compute the Y-derivative of a single 3D-function on the mesh.
    !
    ! fy = First order derivative in the y direction
    ! py = sign of the symmetry transformation in the y-direction
    !---------------------------------------------------------------------------

    real(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
    real(KIND=dp), intent(out), target, contiguous :: fy(:,:,:)
    integer, intent(in)                :: py
    integer                            :: k, sy
    real(KIND=dp), pointer, contiguous :: fyp(:,:), cyp(:,:)

    sy = (-py + 3)/2 !    1    if pi =   -1  or 0

    ! One zero-copy product per z-plane: C_k = F_k * A^T.
    do k=1,nz
     fyp(1:nx,1:ny) => f(:,:,k)
     cyp(1:nx,1:ny) => fy(:,:,k)
     call dgemm('N','T',nx,ny,ny, 1.0d0, fyp,nx, derY(1,1,sy),ny, 0.0d0,cyp,nx)
    enddo
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Old code line, not updated when loops got rewritten.
    ! $DERSYMY       fy3(i,:,k) = fy3(i,:,k) + matmul(A,f3($SYMPARTNERY))
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 end subroutine Derive_Y_single_3D
 
 subroutine Derive_Y_single_3D_complex(f, py, fy)
    !---------------------------------------------------------------------------
    ! Compute the Y-derivative of a single complex 3D-function on the mesh.
    !
    ! fy = First order derivative in the y direction
    ! py = sign of the symmetry transformation in the y-direction
    !---------------------------------------------------------------------------
    complex(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
    complex(KIND=dp), intent(out), target, contiguous :: fy(:,:,:)
    integer, intent(in)                :: py
    integer                            :: k, sy
    complex(KIND=dp), pointer, contiguous :: fp(:,:), gp(:,:)

    sy = (-py + 3)/2 !    1    if pi =   -1  or 0

    ! One ZGEMM per z-plane: C_k = F_k * A^T (2x flops, zero imag part).
    do k=1,nz
      fp(1:nx,1:ny) => f(:,:,k)
      gp(1:nx,1:ny) => fy(:,:,k)
      call zgemm('N','T',nx,ny,ny, (1.0d0,0.0d0), fp,nx, derYc(1,1,sy),ny, (0.0d0,0.0d0),gp,nx)
    enddo
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Old code line, not updated when loops got rewritten.
    ! $DERSYMY       fy3(i,:,k) = fy3(i,:,k) + matmul(A,f3($SYMPARTNERY))
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 end subroutine Derive_Y_single_3D_complex

 subroutine Derive_Y_3D_periodic(f, py, fy)
    !---------------------------------------------------------------------------
    ! Compute the Y-derivative of a single complex function on the mesh.
    !
    ! fy = First order derivative in the x direction
    ! py = sign of the symmetry transformation in the y-direction
    ! Real/imag parts of the operator sit in block pairs (1+s, 2+s).
    ! One complex product = four zero-copy DGEMMs per z-plane: beta wipes
    ! the output block, so no explicit zeroing is needed.
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous  ::  f(:,:,:,:)
    real(KIND=dp), intent(out), target, contiguous :: fy(:,:,:,:)
    integer, intent(in)        :: py(2)
    integer                    :: k, sy(2)
    real(KIND=dp), pointer, contiguous :: fr(:,:), fi(:,:), gr(:,:), gi(:,:)

    sy = (-py + 1)/2*2
    do k=1,nz
      fr(1:nx,1:ny) => f(:,:,k,1)
      fi(1:nx,1:ny) => f(:,:,k,2)
      gr(1:nx,1:ny) => fy(:,:,k,1)
      gi(1:nx,1:ny) => fy(:,:,k,2)
      call dgemm('N','T',nx,ny,ny, 1.0d0, fr,nx, derY(1,1,1+sy(1)),ny, 0.0d0,gr,nx)
      call dgemm('N','T',nx,ny,ny,-1.0d0, fi,nx, derY(1,1,2+sy(2)),ny, 1.0d0,gr,nx)
      call dgemm('N','T',nx,ny,ny, 1.0d0, fr,nx, derY(1,1,2+sy(1)),ny, 0.0d0,gi,nx)
      call dgemm('N','T',nx,ny,ny, 1.0d0, fi,nx, derY(1,1,1+sy(2)),ny, 1.0d0,gi,nx)
    enddo
 end subroutine Derive_Y_3D_periodic

 subroutine Derive_Y_single_1D(f, py, fy)
    !---------------------------------------------------------------------------
    ! Compute the Y-derivative of a single 1D-function on the mesh.
    !
    ! fy = First order derivative in the y direction
    ! py = sign of the symmetry transformation in the y-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target  :: f(:)
    real(KIND=dp), intent(out),target  :: fy(:)
    integer, intent(in)                :: py
    real(KIND=dp), pointer, contiguous :: f3(:,:,:), fy3(:,:,:)

    f3 (1:nx,1:ny,1:nz) => f (1:nx*ny*nz)
    fy3(1:nx,1:ny,1:nz) => fy(1:nx*ny*nz)

    call Derive_y_single_3D(f3, py, fy3)
 end subroutine Derive_Y_single_1D

 subroutine Derive_Y_single_1D_complex(f, py, fy)
    !---------------------------------------------------------------------------
    ! Compute the Y-derivative of a single 1D-function on the mesh.
    !
    ! fy = First order derivative in the y direction
    ! py = sign of the symmetry transformation in the y-direction
    !---------------------------------------------------------------------------
    complex(KIND=dp), intent(in), target  :: f(:)
    complex(KIND=dp), intent(out),target  :: fy(:)
    integer, intent(in)                   :: py
    complex(KIND=dp), pointer             :: f3(:,:,:), fy3(:,:,:)

    f3 (1:nx,1:ny,1:nz) => f (1:nx*ny*nz)
    fy3(1:nx,1:ny,1:nz) => fy(1:nx*ny*nz)

    call Derive_y_single_3D_complex(f3, py, fy3)
 end subroutine Derive_Y_single_1D_complex

 subroutine Derive_Y_1D_periodic(f, py, fy)
    !---------------------------------------------------------------------------
    ! Compute the Y-derivative of a single 1D-function on the mesh.
    !
    ! fy = First order derivative in the y direction
    ! py = sign of the symmetry transformation in the y-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous  :: f(:,:)
    real(KIND=dp), intent(out),target, contiguous  :: fy(:,:)
    integer, intent(in)                :: py(2)
    real(KIND=dp), pointer             :: f3(:,:,:,:), fy3(:,:,:,:)

    f3 (1:nx,1:ny,1:nz,1:2) => f (:,:)
    fy3(1:nx,1:ny,1:nz,1:2) => fy(:,:)

    call Derive_y_3D_periodic(f3, py, fy3)
 end subroutine Derive_Y_1D_periodic

 subroutine Derive_Y_spwf(f, py, fy)
    !---------------------------------------------------------------------------
    ! Compute the Y-derivative of four 1D-functions on the mesh.
    !
    ! fy = First order derivative in the y direction
    ! py = sign of the symmetry transformation in the y-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target  :: f(:,:)
    real(KIND=dp), intent(out), target :: fy(:,:)
    integer, intent(in)                :: py(4)
    integer                            :: m

    call start_timer(T_der_kernel)
#if(USE_Periodic>0)
    do m=1,2
     call Derive_Y_1D_periodic(f(:,2*m-1:2*m), py(2*m-1:2*m), fy(:,2*m-1:2*m))
    enddo
#else
    do m=1,4
     call Derive_Y_single_1D(f(:,m), py(m), fy(:,m))
    enddo
#endif
    call stop_timer(T_der_kernel)

 end subroutine Derive_Y_spwf

 subroutine Derive_Y_spwf_acc(f, py, fy, coef)
    !---------------------------------------------------------------------------
    ! Accumulating variant of Derive_Y_spwf, used by the generated action to
    ! fold its final accumulation pass into the derivative kernel:
    !   fy = fy + coef * dY f
    !
    ! The output is NOT wiped first: previous content of fy is kept.
    ! py  = sign of the symmetry transformation in the y-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous :: f(:,:)
    real(KIND=dp), intent(inout), target, contiguous :: fy(:,:)
    integer, intent(in)          :: py(4)
    real(KIND=dp), intent(in)    :: coef
    integer                      :: m, k, s1, s2
    real(KIND=dp), pointer, contiguous :: f3(:,:,:,:), fy3(:,:,:,:)
    real(KIND=dp), pointer, contiguous :: fr3(:,:,:), fyr3(:,:,:)
    real(KIND=dp), pointer, contiguous :: fyp(:,:), cyp(:,:)
    real(KIND=dp), pointer, contiguous :: fr(:,:), fi(:,:), gr(:,:), gi(:,:)

    call start_timer(T_der_kernel)
#if(USE_Periodic>0)
    ! Component pairs (2m-1,2m) form one complex function each; one
    ! accumulating product quadruple per z-plane, as in Derive_Y_spwf.
    do m=1,2
     s1 = (-py(2*m-1) + 1)/2*2
     s2 = (-py(2*m)   + 1)/2*2
     f3 (1:nx,1:ny,1:nz,1:2) => f (:,2*m-1:2*m)
     fy3(1:nx,1:ny,1:nz,1:2) => fy(:,2*m-1:2*m)
     do k=1,nz
      fr(1:nx,1:ny) => f3(:,:,k,1)
      fi(1:nx,1:ny) => f3(:,:,k,2)
      gr(1:nx,1:ny) => fy3(:,:,k,1)
      gi(1:nx,1:ny) => fy3(:,:,k,2)
      call dgemm('N','T',nx,ny,ny, coef, fr,nx, derY(1,1,1+s1),ny, 1.0d0,gr,nx)
      call dgemm('N','T',nx,ny,ny,-coef, fi,nx, derY(1,1,2+s2),ny, 1.0d0,gr,nx)
      call dgemm('N','T',nx,ny,ny, coef, fr,nx, derY(1,1,2+s1),ny, 1.0d0,gi,nx)
      call dgemm('N','T',nx,ny,ny, coef, fi,nx, derY(1,1,1+s2),ny, 1.0d0,gi,nx)
     enddo
    enddo
#else
    do m=1,4
     s1 = (-py(m) + 3)/2
     fr3(1:nx,1:ny,1:nz)  => f (:,m)
     fyr3(1:nx,1:ny,1:nz) => fy(:,m)
     do k=1,nz
      fyp(1:nx,1:ny) => fr3(:,:,k)
      cyp(1:nx,1:ny) => fyr3(:,:,k)
      call dgemm('N','T',nx,ny,ny, coef, fyp,nx, derY(1,1,s1),ny, 1.0d0,cyp,nx)
     enddo
    enddo
#endif
    call stop_timer(T_der_kernel)
 end subroutine Derive_Y_spwf_acc

  subroutine Derive_Z_single_3D(f, pz, fz)
    !---------------------------------------------------------------------------
    ! Compute the Z-derivative of a single 1D-function on the mesh.
    ! fz = First order derivative in the z direction
    ! pz = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
    real(KIND=dp), intent(out), target, contiguous :: fz(:,:,:)
    integer, intent(in)        :: pz
    integer                    :: sz
    real(KIND=dp), pointer, contiguous :: fzp(:,:), czp(:,:)

    sz = (-pz + 3)/2 !    2    if pi =   +1

    ! The box viewed as (nx*ny,nz): one zero-copy product.
    fzp(1:nx*ny,1:nz) => f
    czp(1:nx*ny,1:nz) => fz
    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fzp,nx*ny, derZ(1,1,sz),nz, 0.0d0,czp,nx*ny)
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Old code line, not updated when loops got rewritten.
    ! $DERSYMZ      fz3(i,j,:) = fz3(i,j,:) + matmul(A,f3($SYMPARTNERZ))
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 end subroutine Derive_Z_single_3D
 
 subroutine Derive_Z_single_3D_complex(f, pz, fz)
    !---------------------------------------------------------------------------
    ! Compute the Z-derivative of a single 1D-function on the mesh.
    ! fz = First order derivative in the z direction
    ! pz = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------
    complex(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
    complex(KIND=dp), intent(out), target, contiguous :: fz(:,:,:)
    integer, intent(in)        :: pz
    integer                    :: sz
    complex(KIND=dp), pointer, contiguous :: f2(:,:), x1(:,:)

    sz = (-pz + 3)/2 !    2    if pi =   +1

    ! Whole box as (nx*ny, nz): one ZGEMM C = F * A^T (2x flops again).
    f2(1:nx*ny,1:nz) => f
    x1(1:nx*ny,1:nz) => fz
    call zgemm('N','T',nx*ny,nz,nz, (1.0d0,0.0d0), f2,nx*ny, derZc(1,1,sz),nz, (0.0d0,0.0d0),x1,nx*ny)
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Old code line, not updated when loops got rewritten.
    ! $DERSYMZ      fz3(i,j,:) = fz3(i,j,:) + matmul(A,f3($SYMPARTNERZ))
    ! - - - -- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 end subroutine Derive_Z_single_3D_complex

 subroutine Derive_Z_3D_periodic(f, pz, fz)
    !---------------------------------------------------------------------------
    ! Compute the Z-derivative of a single complex function on the mesh.
    !
    ! fz = First order derivative in the x direction
    ! pz = sign of the symmetry transformation in the x-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous  ::  f(:,:,:,:)
    real(KIND=dp), intent(out), target, contiguous :: fz(:,:,:,:)
    integer, intent(in)        :: pz(2)
    integer                    :: sz(2)
    real(KIND=dp), pointer, contiguous :: fr(:,:), fi(:,:), gr(:,:), gi(:,:)

    sz = (-pz + 1)/2*2
    ! Whole box per part: C = F * A^T on the (nx*ny, nz) view.
    fr(1:nx*ny,1:nz) => f(:,:,:,1)
    fi(1:nx*ny,1:nz) => f(:,:,:,2)
    gr(1:nx*ny,1:nz) => fz(:,:,:,1)
    gi(1:nx*ny,1:nz) => fz(:,:,:,2)
    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, derZ(1,1,1+sz(1)),nz, 0.0d0,gr,nx*ny)
    call dgemm('N','T',nx*ny,nz,nz,-1.0d0, fi,nx*ny, derZ(1,1,2+sz(2)),nz, 1.0d0,gr,nx*ny)
    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fr,nx*ny, derZ(1,1,2+sz(1)),nz, 0.0d0,gi,nx*ny)
    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fi,nx*ny, derZ(1,1,1+sz(2)),nz, 1.0d0,gi,nx*ny)
 end subroutine Derive_Z_3D_periodic

 subroutine Derive_Z_single_1D(f, pz, fz)
    !---------------------------------------------------------------------------
    ! Compute the Z-derivative of a single real 1D-function on the mesh.
    !
    ! fz = First order derivative in the z direction
    ! pz = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target  :: f(:)
    real(KIND=dp), intent(out),target  :: fz(:)
    integer, intent(in)                :: pz
    real(KIND=dp), pointer, contiguous :: f3(:,:,:), fz3(:,:,:)

    f3 (1:nx,1:ny,1:nz) => f (1:nx*ny*nz)
    fz3(1:nx,1:ny,1:nz) => fz(1:nx*ny*nz)

    call Derive_z_single_3D(f3, pz, fz3)
 end subroutine Derive_Z_single_1D

 subroutine Derive_Z_single_1D_complex(f, pz, fz)
    !---------------------------------------------------------------------------
    ! Compute the Z-derivative of a single complex 1D-function on the mesh.
    !
    ! fz = First order derivative in the z direction
    ! pz = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------
    complex(KIND=dp), intent(in), target  :: f(:)
    complex(KIND=dp), intent(out),target  :: fz(:)
    integer, intent(in)                   :: pz
    complex(KIND=dp), pointer             :: f3(:,:,:), fz3(:,:,:)

    f3 (1:nx,1:ny,1:nz) => f (1:nx*ny*nz)
    fz3(1:nx,1:ny,1:nz) => fz(1:nx*ny*nz)

    call Derive_z_single_3D_complex(f3, pz, fz3)
 end subroutine Derive_Z_single_1D_complex

 subroutine Derive_Z_1D_periodic(f, pz, fz)
    !---------------------------------------------------------------------------
    ! Compute the Z-derivative of a single complex 1D-function on the mesh.
    !
    ! fz = First order derivative in the y direction
    ! pz = sign of the symmetry transformation in the y-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous  :: f(:,:)
    real(KIND=dp), intent(out),target, contiguous  :: fz(:,:)
    integer, intent(in)                :: pz(2)
    real(KIND=dp), pointer             :: f3(:,:,:,:), fz3(:,:,:,:)

    f3 (1:nx,1:ny,1:nz,1:2) => f (:,:)
    fz3(1:nx,1:ny,1:nz,1:2) => fz(:,:)

    call Derive_Z_3D_periodic(f3, pz, fz3)
 end subroutine Derive_Z_1D_periodic

 subroutine Derive_Z_spwf(f, pz, fz)
    !---------------------------------------------------------------------------
    ! Compute the Z-derivative of four functions functions on the mesh.
    ! fz = First order derivative in the z direction
    ! pz = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in)  :: f(:,:)
    real(KIND=dp), intent(out) :: fz(:,:)
    integer, intent(in)        :: pz(4)
    integer                    :: m

    call start_timer(T_der_kernel)
#if(USE_Periodic>0)
    do m=1,2
     call Derive_Z_1D_periodic(f(:,2*m-1:2*m), pz(2*m-1:2*m), fz(:,2*m-1:2*m))
    enddo
#else
    do m=1,4
     call Derive_Z_single_1D(f(:,m), pz(m), fz(:,m))
    enddo
#endif
    call stop_timer(T_der_kernel)
 end subroutine Derive_Z_spwf

 subroutine Derive_Z_spwf_acc(f, pz, fz, coef)
    !---------------------------------------------------------------------------
    ! Accumulating variant of Derive_Z_spwf, used by the generated action to
    ! fold its final accumulation pass into the derivative kernel:
    !   fz = fz + coef * dZ f
    !
    ! The output is NOT wiped first: previous content of fz is kept.
    ! pz  = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in), target, contiguous :: f(:,:)
    real(KIND=dp), intent(inout), target, contiguous :: fz(:,:)
    integer, intent(in)          :: pz(4)
    real(KIND=dp), intent(in)    :: coef
    integer                      :: m, s1, s2
    real(KIND=dp), pointer, contiguous :: f2(:,:), x2(:,:)
    real(KIND=dp), pointer, contiguous :: fr(:,:), fi(:,:)

    call start_timer(T_der_kernel)
#if(USE_Periodic>0)
    ! Component pairs (2m-1,2m) form one complex function each; the box is
    ! viewed as (nx*ny,nz), one accumulating product quadruple per pair.
    do m=1,2
     s1 = (-pz(2*m-1) + 1)/2*2
     s2 = (-pz(2*m)   + 1)/2*2
     fr(1:nx*ny,1:nz) => f(:,2*m-1)
     fi(1:nx*ny,1:nz) => f(:,2*m)
     f2(1:nx*ny,1:nz) => fz(:,2*m-1)
     x2(1:nx*ny,1:nz) => fz(:,2*m)
     call dgemm('N','T',nx*ny,nz,nz, coef, fr,nx*ny, derZ(1,1,1+s1),nz, 1.0d0,f2,nx*ny)
     call dgemm('N','T',nx*ny,nz,nz,-coef, fi,nx*ny, derZ(1,1,2+s2),nz, 1.0d0,f2,nx*ny)
     call dgemm('N','T',nx*ny,nz,nz, coef, fr,nx*ny, derZ(1,1,2+s1),nz, 1.0d0,x2,nx*ny)
     call dgemm('N','T',nx*ny,nz,nz, coef, fi,nx*ny, derZ(1,1,1+s2),nz, 1.0d0,x2,nx*ny)
    enddo
#else
    do m=1,4
     s1 = (-pz(m) + 3)/2
     f2(1:nx*ny,1:nz) => f(:,m)
     x2(1:nx*ny,1:nz) => fz(:,m)
     call dgemm('N','T',nx*ny,nz,nz, coef, f2,nx*ny, derZ(1,1,s1),nz, 1.0d0,x2,nx*ny)
    enddo
#endif
    call stop_timer(T_der_kernel)
 end subroutine Derive_Z_spwf_acc

 subroutine Derive_lap_3D(f, px, py, pz, df)
    !---------------------------------------------------------------------------
    ! Subroutine that computes the laplacian of a function on the mesh.
    !
    ! fx = First order derivative in the x direction
    ! fy = First order derivative in the y direction
    ! fz = First order derivative in the z direction
    ! df = Laplacien of the function.
    !
    ! px = sign of the symmetry transformation in the x-direction
    ! py = sign of the symmetry transformation in the y-direction
    ! pz = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------

    real(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
    real(KIND=dp), intent(out), target, contiguous ::  df(:,:,:)
    integer, intent(in)        :: px,py,pz

    integer                    :: k, sx, sy,sz
    real(KIND=dp), pointer, contiguous :: fxp(:,:), fyp(:,:)
    real(KIND=dp), pointer, contiguous :: cx(:,:), cyp(:,:), gz(:,:)

    sx = (-px + 3)/2 ! These are equal to
    sy = (-py + 3)/2 !    1    if pi =   -1  or 0
    sz = (-pz + 3)/2 !    2    if pi =   +1

    ! Zero-copy dense products straight onto the flat mesh storage; the
    ! three directions accumulate into df through the BLAS beta factor.
    ! X-direction: operator acts on the first index - one product.
    fxp(1:nx,1:ny*nz) => f
    cx(1:nx,1:ny*nz)  => df
    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, laplaX(1,1,sx),nx, fxp,nx, 0.0d0,cx,nx)

    ! Y-direction: one product per z-plane, accumulating onto df.
    do k=1,nz
     fyp(1:nx,1:ny) => f(:,:,k)
     cyp(1:nx,1:ny) => df(:,:,k)
     call dgemm('N','T',nx,ny,ny, 1.0d0, fyp,nx, laplaY(1,1,sy),ny, 1.0d0,cyp,nx)
    enddo

    ! Z-direction: the box viewed as (nx*ny,nz), one accumulating product.
    gz(1:nx*ny,1:nz) => df
    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, fxp,nx*ny, laplaZ(1,1,sz),nz, 1.0d0,gz,nx*ny)

 end subroutine Derive_lap_3D
 
 subroutine Derive_lap_3D_complex(f, px, py, pz, df)
    !---------------------------------------------------------------------------
    ! Subroutine that computes the laplacian of a complex function on the mesh.
    !
    ! fx = First order derivative in the x direction
    ! fy = First order derivative in the y direction
    ! fz = First order derivative in the z direction
    ! df = Laplacien of the function.
    !
    ! px = sign of the symmetry transformation in the x-direction
    ! py = sign of the symmetry transformation in the y-direction
    ! pz = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------

    complex(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
    complex(KIND=dp), intent(out), target, contiguous :: df(:,:,:)
    integer, intent(in)        :: px,py,pz

    integer                    :: k, sx, sy,sz
    complex(KIND=dp), pointer, contiguous :: fx(:,:), cyp(:,:), fzb(:,:)

    sx = (-px + 3)/2 ! These are equal to
    sy = (-py + 3)/2 !    1    if pi =   -1  or 0
    sz = (-pz + 3)/2 !    2    if pi =   +1

    ! Laplacian as three accumulating ZGEMMs on the standard views (X flat,
    ! Y per plane, Z whole box); the complex operators have zero imaginary
    ! part, so each product does 2x the strictly necessary flops. The first
    ! product enters with beta=0, wiping df (no explicit zeroing).
    fx(1:nx,1:ny*nz) => f
    cyp(1:nx,1:ny*nz) => df
    call zgemm('N','N',nx,ny*nz,nx, (1.0d0,0.0d0), laplaXc(1,1,sx),nx, fx,nx, (0.0d0,0.0d0),cyp,nx)
    do k=1,nz
      fx(1:nx,1:ny)  => f(:,:,k)
      cyp(1:nx,1:ny) => df(:,:,k)
      call zgemm('N','T',nx,ny,ny, (1.0d0,0.0d0), fx,nx, laplaYc(1,1,sy),ny, (1.0d0,0.0d0),cyp,nx)
    enddo
    fzb(1:nx*ny,1:nz)  => f
    cyp(1:nx*ny,1:nz)  => df
    call zgemm('N','T',nx*ny,nz,nz, (1.0d0,0.0d0), fzb,nx*ny, laplaZc(1,1,sz),nz, (1.0d0,0.0d0),cyp,nx*ny)

 end subroutine Derive_lap_3D_complex

 subroutine Derive_lap_1d(f, px, py, pz, df)
    !---------------------------------------------------------------------------
    ! Subroutine that computes the gradient of a function on the mesh, but on
    ! one that is stored as a vector of nx*ny*nz points.
    !
    ! We use a dirty trick here, by simply reshaping with pointers, which should
    ! avoid copying matrices and not impact the speed. (Let's see in practice.)
    !
    ! fx = First order derivative in the x direction
    ! fy = First order derivative in the y direction
    ! fz = First order derivative in the z direction

    ! px = sign of the symmetry transformation in the x-direction
    ! py = sign of the symmetry transformation in the y-direction
    ! pz = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------

    real(KIND=dp), intent(in), target  :: f(:)
    real(KIND=dp), intent(out), target :: df(:)
    integer, intent(in)        :: px,py,pz
    real(KIND=dp), pointer, contiguous :: f3(:,:,:), df3(:,:,:)

    call start_timer(T_der_kernel)
    f3(1:nx,1:ny,1:nz)   => f
    df3(1:nx,1:ny,1:nz)  => df

    call Derive_lap_3d(f3, px,py,pz,df3)
    call stop_timer(T_der_kernel)

 end subroutine Derive_lap_1d
 
 subroutine Derive_lap_1d_complex(f, px, py, pz, df)
    !---------------------------------------------------------------------------
    ! Subroutine that computes the gradient of a function on the mesh, but on
    ! one that is stored as a vector of nx*ny*nz points.
    !
    ! We use a dirty trick here, by simply reshaping with pointers, which should
    ! avoid copying matrices and not impact the speed. (Let's see in practice.)
    !
    ! fx = First order derivative in the x direction
    ! fy = First order derivative in the y direction
    ! fz = First order derivative in the z direction

    ! px = sign of the symmetry transformation in the x-direction
    ! py = sign of the symmetry transformation in the y-direction
    ! pz = sign of the symmetry transformation in the z-direction
    !---------------------------------------------------------------------------

    complex(KIND=dp), intent(in), target  :: f(:)
    complex(KIND=dp), intent(out), target :: df(:)
    integer, intent(in)        :: px,py,pz
    complex(KIND=dp), pointer     :: f3(:,:,:), df3(:,:,:)

    call start_timer(T_der_kernel)
    f3(1:nx,1:ny,1:nz)   => f
    df3(1:nx,1:ny,1:nz)  => df

    call Derive_lap_3d_complex(f3, px,py,pz,df3)
    call stop_timer(T_der_kernel)

 end subroutine Derive_lap_1d_complex

 subroutine Derive_inv_lap_3D(f, px, py, pz, df, shift)
    !---------------------------------------------------------------------------
    ! Applies the inverse of the discrete Laplacian of Derive_lap_3D on one
    ! symmetry sector, real case only: per axis the block is S diag(w) S^T
    ! (ilap/wil, built in inilag), so the 3D operator inverts as
    !   (Sx (x) Sy (x) Sz) diag(1/(wx_i+wy_j+wz_k)) (Sx (x) Sy (x) Sz)^T.
    ! The result is negative definite; a kinetic preconditioner (-Delta)^-1
    ! is its negative. No zero mode exists on the real mesh (the 1D spectra
    ! hold the odd half-grid wavenumbers only).
    !
    ! The optional shift c turns this into the inverse of (Delta + c), the
    ! preconditioner of a Helmholtz-type operator: the spectral denominator
    ! becomes wx+wy+wz+c. A mode whose shifted denominator vanishes within
    ! tolerance is dropped (the pseudo-inverse convention of the Coulomb
    ! solver).
    !
    ! The forward transforms use the same GEMM views and flags as
    ! Derive_lap_3D (which applies math S^T when fed ilap instead of lapla),
    ! the backward transforms flip the transpose flags.
    !---------------------------------------------------------------------------

    real(KIND=dp), intent(in), target, contiguous  :: f(:,:,:)
    real(KIND=dp), intent(out), target, contiguous :: df(:,:,:)
    integer, intent(in)        :: px,py,pz
    real(KIND=dp), intent(in), optional :: shift

    integer                    :: k, i, j, sx, sy, sz
    real(KIND=dp)              :: w, c, stol
    real(KIND=dp), pointer, contiguous :: fxp(:,:), gxp(:,:)
    real(KIND=dp), pointer, contiguous :: fyp(:,:), gyp(:,:)
    real(KIND=dp), pointer, contiguous :: gz(:,:)

#if(USE_Periodic>0)
    write(*,'(a)') 'ERROR: the inverse Laplacian is not implemented for periodic configurations'
    stop
#endif

    c = 0.0d0
    if(present(shift)) c = shift
    stol = 1.0d-12 * (maxval(abs(wilX)) + abs(c))

    sx = (-px + 3)/2
    sy = (-py + 3)/2
    sz = (-pz + 3)/2

    fxp(1:nx,1:ny*nz) => f
    gxp(1:nx,1:ny*nz) => inv_work1

    ! Forward: X on the flat mesh view, Y per z-plane, Z on the box view.
    ! (On the Y/Z views a math operator M applies as the array product
    ! f.M^T - the 'N','T' pattern of Derive_lap_3D - so math S^T is 'N','N'
    ! with the stored S, and math S is 'N','T'.)
    call dgemm('T','N',nx,ny*nz,nx, 1.0d0, ilapX(1,1,sx),nx, fxp,nx, 0.0d0,gxp,nx)
    do k=1,nz
      fyp(1:nx,1:ny) => inv_work1(:,:,k)
      gyp(1:nx,1:ny) => inv_work2(:,:,k)
      call dgemm('N','N',nx,ny,ny, 1.0d0, fyp,nx, ilapY(1,1,sy),ny, 0.0d0,gyp,nx)
    enddo
    gz(1:nx*ny,1:nz) => df
    gxp(1:nx*ny,1:nz) => inv_work2
    call dgemm('N','N',nx*ny,nz,nz, 1.0d0, gxp,nx*ny, ilapZ(1,1,sz),nz, 0.0d0,gz,nx*ny)

    ! Spectral division by the shifted Kronecker-sum eigenvalues; a
    ! vanishing shifted denominator is a dropped mode.
    do k=1,nz
      do j=1,ny
        do i=1,nx
          w = wilX(i,sx) + wilY(j,sy) + wilZ(k,sz) + c
          if(abs(w) > stol) then
            df(i,j,k) = df(i,j,k) / w
          else
            df(i,j,k) = 0.0d0
          endif
        enddo
      enddo
    enddo

    ! Backward: same three views, transpose flags flipped.
    gxp(1:nx,1:ny*nz) => df
    gyp(1:nx,1:ny*nz) => inv_work1
    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, ilapX(1,1,sx),nx, gxp,nx, 0.0d0,gyp,nx)
    do k=1,nz
      fyp(1:nx,1:ny) => inv_work1(:,:,k)
      gyp(1:nx,1:ny) => inv_work2(:,:,k)
      call dgemm('N','T',nx,ny,ny, 1.0d0, fyp,nx, ilapY(1,1,sy),ny, 0.0d0,gyp,nx)
    enddo
    gz(1:nx*ny,1:nz) => df
    gxp(1:nx*ny,1:nz) => inv_work2
    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, gxp,nx*ny, ilapZ(1,1,sz),nz, 0.0d0,gz,nx*ny)

 end subroutine Derive_inv_lap_3D

 subroutine Derive_inv_lap_1d(f, px, py, pz, df, shift)
    !---------------------------------------------------------------------------
    ! Flat-vector interface of Derive_inv_lap_3D, mirroring Derive_lap_1d.
    !---------------------------------------------------------------------------

    real(KIND=dp), intent(in), target  :: f(:)
    real(KIND=dp), intent(out), target :: df(:)
    integer, intent(in)        :: px,py,pz
    real(KIND=dp), intent(in), optional :: shift
    real(KIND=dp), pointer, contiguous :: f3(:,:,:), df3(:,:,:)

    call start_timer(T_der_kernel)
    f3(1:nx,1:ny,1:nz)   => f
    df3(1:nx,1:ny,1:nz)  => df

    call Derive_inv_lap_3d(f3, px,py,pz,df3, shift)
    call stop_timer(T_der_kernel)

 end subroutine Derive_inv_lap_1d

 subroutine clean_derivatives()
      if (allocated(derX)) then
        deallocate(derX)
      end if

      if (allocated(derY)) then
        deallocate(derY)
      end if

      if (allocated(derZ)) then
        deallocate(derZ)
      end if

      if (allocated(laplaX)) then
        deallocate(laplaX)
      end if

      if (allocated(laplaY)) then
        deallocate(laplaY)
      end if

      if (allocated(laplaZ)) then
        deallocate(laplaZ)
      end if

      if (allocated(ilapX)) then
        deallocate(ilapX)
      end if

      if (allocated(ilapY)) then
        deallocate(ilapY)
      end if

      if (allocated(ilapZ)) then
        deallocate(ilapZ)
      end if

      if (allocated(wilX)) then
        deallocate(wilX)
      end if

      if (allocated(wilY)) then
        deallocate(wilY)
      end if

      if (allocated(wilZ)) then
        deallocate(wilZ)
      end if

      if (allocated(inv_work1)) then
        deallocate(inv_work1)
      end if

      if (allocated(inv_work2)) then
        deallocate(inv_work2)
      end if

      if (allocated(derXc)) then
        deallocate(derXc)
      end if

      if (allocated(derYc)) then
        deallocate(derYc)
      end if

      if (allocated(derZc)) then
        deallocate(derZc)
      end if

      if (allocated(laplaXc)) then
        deallocate(laplaXc)
      end if

      if (allocated(laplaYc)) then
        deallocate(laplaYc)
      end if

      if (allocated(laplaZc)) then
        deallocate(laplaZc)
      end if

      call clean_extension()

 end subroutine clean_derivatives
end module derivatives

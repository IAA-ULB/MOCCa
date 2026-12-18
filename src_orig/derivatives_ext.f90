!===============================================================================
!     __  __  ___   ____ ____ ____
!    |  \/  |/ _ \ / ___/ ___|__ _ __ _ _   _  __ _ _ __
!    | |\/| | | | | |  \___ \ / _` / _` | | | |/ _` | '__|
!    | |  | | |_| | |__ ___) | (_| (_| | |_| | (_| | |
!    |_|  |_|\___/ \____|____/ \__,_|\__, |\__,_|\__,_|_|
!                                    |___/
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
submodule(derivatives) derivatives_ext
 !==============================================================================
 !
 ! Submodule of derivatives that contains the band-limited (spectral)
 ! extension machinery: the prolongation of mesh functions onto the mesh with
 ! half the spacing, and the adjoint restriction back onto the physical mesh.
 !
 ! Mesh functions on the MOCCa Lagrange mesh are band-limited: on every axis
 ! the stored values are samples of the unique trigonometric interpolant that
 ! carries no wavenumbers beyond the mesh Nyquist. extend_3D evaluates that
 ! interpolant on the half-spaced mesh; restrict_3D is its adjoint with
 ! respect to the uniform mesh inner products, i.e. the exact (Galerkin)
 ! projection back onto the band-limited subspace. The composition
 ! restrict_3D(extend_3D(f)) reproduces f to machine precision, and the
 ! extension commutes with the Lagrange derivative operators.
 !
 ! Per axis the operators are built from the periodic cardinal function
 !
 !    l(t) = sin(pi t / dx) / (M sin(pi t / Lbox)),
 !
 ! where M is the point count of the underlying periodic grid (nx for a full
 ! axis, 2*nx for a symmetry-reduced one) and Lbox = M*dx its period; the
 ! derivative matrices built by inilag belong to exactly these cardinals.
 !
 ! - Full axis (reduX == 0): the stored points are a periodic grid with
 !   x_j - x_1 = (j-1)*dx; the fine points sit at (p-1)*dx/2 from x_1.
 !
 ! - Reduced axis (reduX == 1): the band-limited function lives on the full
 !   box; the stored half carries the even/odd reflection sector of the
 !   function. inimesh places the stored points at x_j = (j-1/2)*dx from the
 !   reflection plane, so no stored point is its own mirror image and both
 !   sectors carry N degrees of freedom. The sector cardinals are the
 !   symmetrized (even) and antisymmetrized (odd) full-box cardinals,
 !       L_j^even(x) = l(x - x_j) + l(x + x_j),
 !       L_j^odd (x) = l(x - x_j) - l(x + x_j),
 !   and the fine points sit at (p-1/2)*dx/2. Both families are orthonormal
 !   on the half box with the uniform weight dx, and their fine-grid samples
 !   satisfy Prol^T Prol = 2 * identity, so the adjoint restriction (with
 !   respect to the dx and dx/2 mesh inner products) is uniformly
 !   Restr = (1/2) Prol^T on every axis and sector.
 !
 ! The prolongation matrices have shape (2*N, N, 2): slot 1 holds the even
 ! sector (and the full axis), slot 2 the odd sector, matching the sector
 ! slot convention (−s+3)/2 used throughout the parent module.
 !==============================================================================

 use geninfo, only: nx, ny, nz, dx, reduX, reduY, reduZ

 implicit none

 !------------------------------------------------------------------------------
 ! Per-axis prolongation operators (2*N, N, 2): slot 1 = even sector (or the
 ! full axis), slot 2 = odd sector. The restriction operator is
 ! (dx/2) * transpose(prolongation) and is never stored.
 !------------------------------------------------------------------------------
 real(KIND=dp), allocatable :: extX(:,:,:), extY(:,:,:), extZ(:,:,:)
 ! Mesh-sized work arrays of the three-pass applications.
 real(KIND=dp), allocatable :: workA(:,:,:), workB(:,:,:)

 logical :: ext_ready = .false.

contains

 module subroutine initialize_extension()
    !---------------------------------------------------------------------------
    ! Build the per-axis prolongation matrices. Repeated calls are no-ops.
    !---------------------------------------------------------------------------
    integer :: n(3)
    logical :: reduced(3)

    if(ext_ready) return

    allocate(extX(2*nx, nx, 2), extY(2*ny, ny, 2), extZ(2*nz, nz, 2))
    extX = 0.0_dp ; extY = 0.0_dp ; extZ = 0.0_dp

    n       = [ nx, ny, nz ]
    reduced = [ reduX == 1, reduY == 1, reduZ == 1 ]
    call build_prolongation(extX, n(1), reduced(1))
    call build_prolongation(extY, n(2), reduced(2))
    call build_prolongation(extZ, n(3), reduced(3))

    allocate(workA(2*nx, ny, nz), workB(2*nx, 2*ny, nz))
    ext_ready = .true.

  end subroutine initialize_extension

  module function extend_3D(f, sx, sy, sz) result(ff)
    !---------------------------------------------------------------------------
    ! Evaluate the band-limited interpolant of f on the half-spaced mesh.
    ! sx/sy/sz: reflection sectors of f on the symmetry-reduced axes
    ! (+1 even / -1 odd), as passed to Derive_tot; ignored on full axes.
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in)  :: f(nx,ny,nz)
    integer, intent(in)        :: sx, sy, sz
    real(KIND=dp)              :: ff(2*nx,2*ny,2*nz)

    integer :: slotx, sloty, slotz, k

    if(.not. ext_ready) call initialize_extension()

    slotx = (-sx + 3)/2 ; sloty = (-sy + 3)/2 ; slotz = (-sz + 3)/2
    if(reduX == 0) slotx = 1
    if(reduY == 0) sloty = 1
    if(reduZ == 0) slotz = 1

    ! X: f viewed as (nx, ny*nz) columns; one product.
    call dgemm('N','N', 2*nx, ny*nz, nx, 1.0_dp, extX(1,1,slotx), 2*nx,       &
    &          f, nx, 0.0_dp, workA, 2*nx)

    ! Y: per z-plane, (2nx, ny) * (ny, 2ny)^T.
    do k = 1, nz
      call dgemm('N','T', 2*nx, 2*ny, ny, 1.0_dp, workA(:,:,k), 2*nx,         &
      &          extY(1,1,sloty), 2*ny, 0.0_dp, workB(:,:,k), 2*nx)
    enddo

    ! Z: the extended box viewed as (2nx*2ny, 2nz) columns; one product.
    call dgemm('N','T', 2*nx*2*ny, 2*nz, nz, 1.0_dp, workB, 2*nx*2*ny,        &
    &          extZ(1,1,slotz), 2*nz, 0.0_dp, ff, 2*nx*2*ny)

  end function extend_3D

  module function restrict_3D(ff, sx, sy, sz) result(f)
    !---------------------------------------------------------------------------
    ! The adjoint of extend_3D: the Galerkin projection of the fine-mesh
    ! function ff onto the band-limited subspace, sampled on the physical
    ! mesh. The extension is an exact isometry between the coarse and fine
    ! mesh inner products, so restrict o extend = identity, and the coarse
    ! and fine quadratures of extended functions agree:
    ! sum(f)*dx^3 = sum(extend(f))*(dx/2)^3.
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in)  :: ff(2*nx,2*ny,2*nz)
    integer, intent(in)        :: sx, sy, sz
    real(KIND=dp)              :: f(nx,ny,nz)

    integer :: slotx, sloty, slotz, k
    real(KIND=dp) :: w

    if(.not. ext_ready) call initialize_extension()

    slotx = (-sx + 3)/2 ; sloty = (-sy + 3)/2 ; slotz = (-sz + 3)/2
    if(reduX == 0) slotx = 1
    if(reduY == 0) sloty = 1
    if(reduZ == 0) slotz = 1

    ! The adjoint carries the ratio of the fine to the coarse quadrature
    ! weights: there are two fine points per coarse interval, so the adjoint
    ! of the extension w.r.t. the dx / (dx/2) mesh inner products carries the
    ! dimensionless weight (dx/2)/dx = 1/2. The extension is an exact
    ! isometry between the two inner products (Prol^T Prol = 2*identity),
    ! so restrict o extend = identity to machine precision.
    w = 0.5_dp

    ! Z: (2nx*2ny, 2nz) * (2nz, nz).
    call dgemm('N','N', 2*nx*2*ny, nz, 2*nz, w, ff, 2*nx*2*ny,                &
    &          extZ(1,1,slotz), 2*nz, 0.0_dp, workB, 2*nx*2*ny)

    ! Y: per z-plane, (2nx, 2ny) * (2ny, ny) with weight w.
    do k = 1, nz
      call dgemm('N','N', 2*nx, ny, 2*ny, w, workB(:,:,k), 2*nx,              &
      &          extY(1,1,sloty), 2*ny, 0.0_dp, workA(:,:,k), 2*nx)
    enddo

    ! X: (nx, 2nx)^T * (2nx, ny*nz).
    call dgemm('T','N', nx, ny*nz, 2*nx, w, extX(1,1,slotx), 2*nx,            &
    &          workA, 2*nx, 0.0_dp, f, nx)

  end function restrict_3D

  module subroutine clean_extension()
    !---------------------------------------------------------------------------
    ! Release the extension operators and work arrays.
    !---------------------------------------------------------------------------

    if(allocated(extX)) deallocate(extX, extY, extZ)
    if(allocated(workA)) deallocate(workA, workB)
    ext_ready = .false.

  end subroutine clean_extension

  !-----------------------------------------------------------------------------
  ! Build one axis' prolongation matrices for both sectors.
  !-----------------------------------------------------------------------------
  subroutine build_prolongation(Prol, n, reduced)
    real(KIND=dp), intent(out) :: Prol(2*n, n, 2)
    integer, intent(in)        :: n
    logical, intent(in)        :: reduced

    integer       :: s, p, j, m_per
    real(KIND=dp) :: lbox, xf, xj, t, tm

    m_per = n
    if(reduced) m_per = 2*n
    lbox  = m_per*dx

    do s = 1, 2
      if(s == 2 .and. .not. reduced) then
        ! Full axes have a single sector; slot 2 stays zero.
        cycle
      endif
      do p = 1, 2*n
        do j = 1, n
          if(reduced) then
            ! Coordinates measured from the reflection plane (see inimesh:
            ! stored points at half-integer multiples of dx).
            xf = (p - 0.5_dp)*0.5_dp*dx
            xj = (j - 0.5_dp)*dx
            t  = xf - xj
            tm = xf + xj
            if(s == 1) then
              Prol(p,j,s) = cardinal(t, m_per, lbox) + cardinal(tm, m_per, lbox)
            else
              Prol(p,j,s) = cardinal(t, m_per, lbox) - cardinal(tm, m_per, lbox)
            endif
          else
            ! Coordinates measured from the first stored point.
            t  = (p - 1)*0.5_dp*dx - (j - 1)*dx
            Prol(p,j,s) = cardinal(t, m_per, lbox)
          endif
        enddo
      enddo
    enddo

  end subroutine build_prolongation

  !-----------------------------------------------------------------------------
  ! The periodic cardinal function l(t) of a uniform grid with spacing dx,
  ! M points and period Lbox = M*dx, evaluated at distance t from its node.
  !-----------------------------------------------------------------------------
  pure function cardinal(t, m_per, lbox) result(c)
    real(KIND=dp), intent(in) :: t, lbox
    integer, intent(in)       :: m_per
    real(KIND=dp)             :: c

    if(abs(t) < 1.0e-8_dp*dx) then
      c = 1.0_dp
    else
      c = sin(pi*t/dx) / (m_per * sin(pi*t/lbox))
    endif

  end function cardinal

end submodule derivatives_ext

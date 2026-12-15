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
submodule(derivatives) derivatives_fd
 !==============================================================================
 !
 ! Submodule of derivatives that contains the finite-difference machinery of
 ! the Coulomb solver. It complements the Lagrange derivatives of the parent
 ! module: the Poisson equation for the direct Coulomb potential is solved on
 ! the ENLARGED Coulomb box (the physical mesh with BC boundary points added
 ! to every side) with centred finite-difference stencils of the order
 ! requested by the user.
 !
 ! The stencil coefficients are private data of this submodule; they are
 ! built once by initialize_fd_laplacian and applied by coulomb_laplacian.
 !
 ! The symmetry handling is done at run time with the reduX/reduY/reduZ
 ! parameters of GenInfo (these are fixed at preprocessing time), instead of
 ! the commented-line preprocessor markers that were used when this code
 ! still lived in coulomb.f90. This makes the boundary treatment visible and
 ! testable in every compilation of the module.
 !
 !==============================================================================

 use geninfo, only: nx, ny, nz, dx, stp, reduX, reduY, reduZ

 implicit none

 !------------------------------------------------------------------------------
 ! Coefficients of the centred finite-difference stencils that discretise a
 ! second derivative on the mesh with an accuracy of order 2, 4, 6 and 8 in
 ! dx. For every stencil: the sum of the coefficients vanishes (a constant is
 ! differentiated to zero) and the sum of l^2*CoulCoefs(l) equals two.
 !------------------------------------------------------------------------------
 real(KIND=dp), parameter, dimension(3) :: CoulCoefs_3 = (/                 &
 &     1.0_dp,             -2.0_dp,              1.0_dp /)

 real(KIND=dp), parameter, dimension(5) :: CoulCoefs_5 = (/                 &
 &    -1.0_dp/12.0_dp,      4.0_dp/3.0_dp,     -5.0_dp/2.0_dp,          &
 &     4.0_dp/3.0_dp,     -1.0_dp/12.0_dp /)

 real(KIND=dp), parameter, dimension(7) :: CoulCoefs_7 = (/                 &
 &     1.0_dp/90.0_dp,   -3.0_dp/20.0_dp,      3.0_dp/2.0_dp,           &
 &   -49.0_dp/18.0_dp,     3.0_dp/2.0_dp,     -3.0_dp/20.0_dp,          &
 &     1.0_dp/90.0_dp /)

 real(KIND=dp), parameter, dimension(9) :: CoulCoefs_9 = (/                 &
 &    -9.0_dp/8064.0_dp,  128.0_dp/8064.0_dp, -1008.0_dp/8064.0_dp,      &
 &     1.0_dp,         -14350.0_dp/8064.0_dp,     1.0_dp,                 &
 &  -1008.0_dp/8064.0_dp, 128.0_dp/8064.0_dp,    -9.0_dp/8064.0_dp /)
 !------------------------------------------------------------------------------
 ! The stencil that is in use, and the half-width of that stencil.
 !------------------------------------------------------------------------------
 real(KIND=dp), allocatable :: CoulCoefs(:)
 integer                    :: fd_order = 0

 !------------------------------------------------------------------------------
 ! Eigen-decompositions of the per-axis finite-difference Coulomb operators,
 ! backing coulomb_inv_laplacian. Per axis, icoul(:,:,s) holds the orthogonal
 ! eigenvector matrix S of the 1D operator restricted to the interior points
 ! and wicoul(:,s) its eigenvalues. The sector slots follow the parent
 ! module's convention s = (-sign+3)/2: slot 1 is the even reflection on a
 ! symmetry-reduced axis or the full-line Dirichlet operator on a non-reduced
 ! one, slot 2 the odd reflection; slot 2 stays empty on a non-reduced axis.
 !
 ! The matrices are extracted in initialize_fd_laplacian by applying
 ! coulomb_laplacian to interior basis vectors, so they reproduce the operator
 ! the code applies by construction - reflections, periodic wraps and
 ! truncated Dirichlet stencils included. They are symmetric (the operators
 ! are self-adjoint under the parity boundary conditions; verified at build
 ! time), so the parent module's DSYEV driver diagonalizes them exactly.
 !------------------------------------------------------------------------------
 real(KIND=dp), allocatable :: icoulX(:,:,:), icoulY(:,:,:), icoulZ(:,:,:)
 real(KIND=dp), allocatable :: wicoulX(:,:), wicoulY(:,:), wicoulZ(:,:)
 ! Work arrays: the basis vector and its image during the construction, the
 ! two mesh buffers of the transforms in coulomb_inv_laplacian.
 real(KIND=dp), allocatable :: fd_basis(:,:,:), fd_result(:,:,:)
 real(KIND=dp), allocatable, target :: fd_work1(:,:,:), fd_work2(:,:,:)
 !------------------------------------------------------------------------------
 ! Boundary-fold operators of coulomb_boundary_fold: per axis, the interior
 ! rows whose stencil reaches a Dirichlet plane (irow*, local indices), the
 ! plane positions on the enlarged box (ipla*, box indices) and the stencil
 ! weights between them (fold*). Only rows within BC of a plane see one;
 ! the reflection terms of symmetry-reduced axes read interior points and
 ! belong to the axis operator itself, so the fold is sign-independent.
 ! Built with the same basis-vector extraction as the axis operators; the
 ! offsets used by coulomb_boundary_fold are the coul_offset_* the caller
 ! sets (the same rule values as at build time).
 !------------------------------------------------------------------------------
 integer                      :: nrowX, nrowY, nrowZ
 integer                      :: nplaX, nplaY, nplaZ
 integer, allocatable         :: irowX(:), irowY(:), irowZ(:)
 integer, allocatable         :: iplaX(:), iplaY(:), iplaZ(:)
 real(KIND=dp), allocatable   :: foldX(:,:), foldY(:,:), foldZ(:,:)
 ! Eigenvalue sums below this threshold are treated as the zero mode and
 ! dropped by coulomb_inv_laplacian. Scale: 1e-12 of the largest per-axis
 ! eigenvalue magnitude. The Dirichlet operators are negative definite with
 ! eigenvalues bounded away from zero (no mode is ever dropped there); the
 ! periodic operators carry the constant Bloch zero mode, whose coefficient
 ! is dropped - the potential is returned mean-zero.
 !------------------------------------------------------------------------------
 real(KIND=dp) :: fd_wtol = 0.0_dp

contains

 module subroutine initialize_fd_laplacian(order)
    !---------------------------------------------------------------------------
    ! Build the coefficients of the finite-difference stencil that
    ! discretises the Laplacian of the Coulomb problem, and fix the number
    ! of boundary points BC of the enlarged Coulomb box.
    !
    ! Repeated calls are no-ops: the stencil is built only once.
    !---------------------------------------------------------------------------
    integer, intent(in) :: order

    if(allocated(CoulCoefs)) return

    select case(order)
      case(1)
        BC = 1
        allocate(CoulCoefs(3)) ; CoulCoefs = CoulCoefs_3
      case(2)
        BC = 2
        allocate(CoulCoefs(5)) ; CoulCoefs = CoulCoefs_5
      case(3)
        BC = 3
        allocate(CoulCoefs(7)) ; CoulCoefs = CoulCoefs_7
      case(4)
        BC = 4
        allocate(CoulCoefs(9)) ; CoulCoefs = CoulCoefs_9
        CoulCoefs = CoulCoefs * (8064.0_dp)/(5040.0_dp) !Legacy from CR8
      case DEFAULT
        call stp('This order for the Coulomb discretisation is not supported.')
    end select

    fd_order = order

    !---------------------------------------------------------------------------
    ! If periodic boundary conditions are active, we need no additional points
    !---------------------------------------------------------------------------
#if(USE_Periodic==1)
    BC = 0
#endif

    call build_coulomb_eigens
    call set_coulomb_offsets

 end subroutine initialize_fd_laplacian

 module subroutine clean_fd_laplacian()
    !---------------------------------------------------------------------------
    ! Release the coefficients of the finite-difference stencil.
    !---------------------------------------------------------------------------

    if(allocated(CoulCoefs)) deallocate(CoulCoefs)
    if(allocated(icoulX))    deallocate(icoulX, icoulY, icoulZ)
    if(allocated(wicoulX))   deallocate(wicoulX, wicoulY, wicoulZ)
    if(allocated(fd_basis))  deallocate(fd_basis, fd_result)
    if(allocated(fd_work1))  deallocate(fd_work1, fd_work2)
    if(allocated(irowX))     deallocate(irowX, irowY, irowZ)
    if(allocated(iplaX))     deallocate(iplaX, iplaY, iplaZ)
    if(allocated(foldX))     deallocate(foldX, foldY, foldZ)
    BC       = 0
    fd_order = 0
    fd_wtol  = 0.0_dp
    nrowX = 0 ; nrowY = 0 ; nrowZ = 0
    coul_offset_x = 0 ; coul_offset_y = 0 ; coul_offset_z = 0

 end subroutine clean_fd_laplacian

 module subroutine set_coulomb_offsets()
    !---------------------------------------------------------------------------
    ! Set the offsets of the physical mesh inside the enlarged Coulomb box:
    ! BC boundary points on every represented axis, zero on symmetry-reduced
    ! axes, where the physical mesh starts directly at the symmetry plane.
    ! The single owner of this rule; the caller-side copies it replaced lived
    ! in coulomb.f90's setup_coulomb and coulomb_solver.
    !---------------------------------------------------------------------------
    use geninfo, only: reduX, reduY, reduZ

    coul_offset_x = BC ; if(reduX == 1) coul_offset_x = 0
    coul_offset_y = BC ; if(reduY == 1) coul_offset_y = 0
    coul_offset_z = BC ; if(reduZ == 1) coul_offset_z = 0

 end subroutine set_coulomb_offsets

 module function coulomb_laplacian(f, sx, sy, sz) result(lf)
    !---------------------------------------------------------------------------
    ! Apply the finite-difference Laplacian to the function f. This function
    ! should be defined on the box + BC points in every direction, as
    ! boundary conditions are necessary.
    !
    ! Note that these boundary conditions are not touched by this procedure.
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in)  :: f(:,:,:)
    real(KIND=dp)              :: lf(nx+BC+coul_offset_x,           &
  &                                   ny+BC+coul_offset_y,           &
  &                                   nz+BC+coul_offset_z)
    ! The array lf cannot be allocatable, because the function results are
    !  often assigned to non-allocatable arrays; if this happens IFORT
    !  compilers tend to generate memory leaks.

    integer, intent(in)        :: sx, sy, sz
    integer                    :: i,j,k,l, ox, oy, oz, trash

    ! Statement to stop the compiler complaining about unused dummy arguments
    trash = sx ; trash = sy ; trash = sz

    ox = coul_offset_x ; oy = coul_offset_y ; oz = coul_offset_z

    lf = 0.0_dp
#if(USE_Periodic==0)
    !---------------------------------------------------------------------------
    ! X-direction
    do k=oz+1,oz+nz
        do j=oy+1,oy+ny
            do i=1+BC,nx+ox
              do l=-BC,+BC
                 lf(i,j,k) = lf(i,j,k) + CoulCoefs(l+BC+1) * f(i+l,j,k)
              enddo
            enddo
        enddo
    enddo

    ! For axes whose symmetry is imposed, the first BC planes carry the
    ! reflected part of the stencil.
    if(reduX == 1) then
      do k=oz+1,oz+nz
        do j=oy+1,oy+ny
          do i=1,BC
            ! Forwards and backwards difference without plane reflection
            do l=-i+1,BC
              lf(i,j,k) = lf(i,j,k) +      CoulCoefs(l+BC+1)  * f(i+l,j,k)
            enddo
            ! Backwards difference (with plane reflection)
            do l=-BC,-i
              lf(i,j,k) = lf(i,j,k) + sx * CoulCoefs(l+BC+1) * f(-i-l+1,j,k)
            enddo
          enddo
        enddo
      enddo
    endif

    !---------------------------------------------------------------------------
    ! Y-direction
    do k=oz+1,oz+nz
        do j=1+BC,ny+oy
            do i=ox+1,ox+nx
              do l=-BC,+BC
                 lf(i,j,k) = lf(i,j,k) + CoulCoefs(l+BC+1) * f(i,j+l,k)
              enddo
            enddo
        enddo
    enddo

    if(reduY == 1) then
      do k=oz+1,oz+nz
        do j=1,BC
          do i=ox+1,ox+nx
            ! Forwards and backwards difference without plane reflection
            do l=-j+1,BC
              lf(i,j,k) = lf(i,j,k) +      CoulCoefs(l+BC+1)  * f(i,j+l,k)
            enddo
            ! Backwards difference (with plane reflection)
            do l=-BC,-j
              lf(i,j,k) = lf(i,j,k) + sy * CoulCoefs(l+BC+1) * f(i,-j-l+1,k)
            enddo
          enddo
        enddo
      enddo
    endif

    !---------------------------------------------------------------------------
    ! Z-direction
    !---------------------------------------------------------------------------
    do k=1+BC,nz+oz
        do j=oy+1,oy+ny
            do i=ox+1,ox+nx
              do l=-BC,+BC
                 lf(i,j,k) = lf(i,j,k) + CoulCoefs(l+BC+1) * f(i,j,k+l)
              enddo
            enddo
        enddo
    enddo

    if(reduZ == 1) then
      do k=1,BC
        do j=oy+1,oy+ny
          do i=ox+1,ox+nx
            ! Forwards and backwards difference without plane reflection
            do l=-k+1,BC
              lf(i,j,k) = lf(i,j,k) +      CoulCoefs(l+BC+1)  * f(i,j,k+l)
            enddo
            ! Backwards difference (with plane reflection)
            do l=-BC,-k
              lf(i,j,k) = lf(i,j,k) + sz * CoulCoefs(l+BC+1) * f(i,j, -k-l+1)
            enddo
          enddo
        enddo
      enddo
    endif

#else
    !NS: impose periodic BC of order=fd_order
    ! Caveat: the wraps below index the mesh directly, so every axis must
    ! carry at least 2*fd_order+1 points.
    !---------------------------------------------------------------------------
    ! X-direction
    do k=1,nz
        do j=1,ny
            do i=1+fd_order,nx-fd_order
              do l=-fd_order,+fd_order
                lf(i,j,k) = lf(i,j,k) + CoulCoefs(l+fd_order+1) * f(i+l,j,k)
              enddo
            enddo
            do i=1,fd_order
              !derivatives without extrapoints from boundary conditions
              do l=-i+1,fd_order
                lf(i,j,k)     =     lf(i,j,k)+CoulCoefs(l+fd_order+1) *f(i+l,j,k)
                lf(nx+1-i,j,k)=lf(nx+1-i,j,k)+CoulCoefs(-l+fd_order+1)*f(nx+1-i-l,j,k)
              enddo
              !Boundary conditions
              do l=-fd_order,-i
                if(reduX == 1) then
                  lf(i,j,k)     =     lf(i,j,k)+CoulCoefs(l+fd_order+1) *f(1-i-l,j,k)
                  lf(nx+1-i,j,k)=lf(nx+1-i,j,k)+CoulCoefs(-l+fd_order+1)*f(nx+i+l,j,k)
                else
                  lf(i,j,k)     =     lf(i,j,k)+CoulCoefs(l+fd_order+1) *f(nx+i+l,j,k)
                  lf(nx+1-i,j,k)=lf(nx+1-i,j,k)+CoulCoefs(-l+fd_order+1)*f(1-i-l,j,k)
                endif
              enddo
            enddo
        enddo
    enddo


    !---------------------------------------------------------------------------
    ! Y-direction
    do k=1,nz
        do i=1,nx
            do j=1+fd_order,ny-fd_order
              do l=-fd_order,+fd_order
                 lf(i,j,k) = lf(i,j,k) + CoulCoefs(l+fd_order+1) * f(i,j+l,k)
              enddo
            enddo
            do j=1,fd_order
              do l=-j+1,fd_order
                lf(i,j,k)     =     lf(i,j,k)+CoulCoefs(l+fd_order+1) *f(i,j+l,k)
                lf(i,ny+1-j,k)=lf(i,ny+1-j,k)+CoulCoefs(-l+fd_order+1)*f(i,ny+1-j-l,k)
              enddo
              do l=-fd_order,-j
                if(reduY == 1) then
                  lf(i,j,k)     =     lf(i,j,k)+CoulCoefs(l+fd_order+1) *f(i,1-j-l,k)
                  lf(i,ny+1-j,k)=lf(i,ny+1-j,k)+CoulCoefs(-l+fd_order+1)*f(i,ny+j+l,k)
                else
                  lf(i,j,k)     =     lf(i,j,k)+CoulCoefs(l+fd_order+1) *f(i,ny+j+l,k)
                  lf(i,ny+1-j,k)=lf(i,ny+1-j,k)+CoulCoefs(-l+fd_order+1)*f(i,1-j-l,k)
                endif
              enddo
            enddo
        enddo
    enddo


    !---------------------------------------------------------------------------
    ! Z-direction
    !---------------------------------------------------------------------------
    do j=1,ny
        do i=1,nx
            do k=1+fd_order,nz-fd_order
              do l=-fd_order,+fd_order
                 lf(i,j,k) = lf(i,j,k) + CoulCoefs(l+fd_order+1) * f(i,j,k+l)
              enddo
            enddo
            do k=1,fd_order
              do l=-k+1,fd_order
                lf(i,j,k)     =     lf(i,j,k)+CoulCoefs(l+fd_order+1) *f(i,j,k+l)
                lf(i,j,nz+1-k)=lf(i,j,nz+1-k)+CoulCoefs(-l+fd_order+1)*f(i,j,nz+1-k-l)
              enddo
              do l=-fd_order,-k
                if(reduZ == 1) then
                  lf(i,j,k)     =     lf(i,j,k)+CoulCoefs(l+fd_order+1) *f(i,j,1-k-l)
                  lf(i,j,nz+1-k)=lf(i,j,nz+1-k)+CoulCoefs(-l+fd_order+1)*f(i,j,nz+k+l)
                else
                  lf(i,j,k)     =     lf(i,j,k)+CoulCoefs(l+fd_order+1) *f(i,j,nz+k+l)
                  lf(i,j,nz+1-k)=lf(i,j,nz+1-k)+CoulCoefs(-l+fd_order+1)*f(i,j,1-k-l)
                endif
              enddo
            enddo
        enddo
    enddo
#endif

    !---------------------------------------------------------------------------
    lf = lf/(dx**2)

  end function coulomb_laplacian

  subroutine build_coulomb_eigens
    !---------------------------------------------------------------------------
    ! Extract and diagonalize the per-axis finite-difference operators that
    ! back coulomb_inv_laplacian.
    !
    ! Each matrix is built column by column: the basis vector of interior
    ! point n is a field that is uniform (unit) along the other two axes
    ! everywhere - their Dirichlet planes included, so their stencil
    ! contributions cancel to zero - and carries the X-axis basis line only.
    ! The image of that field under coulomb_laplacian is the n-th column of
    ! the axis operator, restricted to the interior points: homogeneous
    ! Dirichlet planes, reflection at symmetry-reduced ends, periodic wraps
    ! included, exactly as applied by the solver.
    !
    ! coul_offset_* is a runtime quantity set by the caller (coulomb.f90);
    ! it is saved, set to the value the geometry dictates here, and restored.
    !---------------------------------------------------------------------------

    integer       :: hold_x, hold_y, hold_z, ox, oy, oz
    integer       :: bx, by, bz, sect, nsect, sgn, n, m
    real(KIND=dp) :: asym

    hold_x = coul_offset_x ; hold_y = coul_offset_y ; hold_z = coul_offset_z
    coul_offset_x = BC ; if(reduX == 1) coul_offset_x = 0
    coul_offset_y = BC ; if(reduY == 1) coul_offset_y = 0
    coul_offset_z = BC ; if(reduZ == 1) coul_offset_z = 0
    ox = coul_offset_x ; oy = coul_offset_y ; oz = coul_offset_z

    bx = nx + BC + ox ; by = ny + BC + oy ; bz = nz + BC + oz

    allocate(icoulX(nx,nx,2), icoulY(ny,ny,2), icoulZ(nz,nz,2))
    allocate(wicoulX(nx,2), wicoulY(ny,2), wicoulZ(nz,2))
    allocate(fd_basis(bx,by,bz), fd_result(bx,by,bz))
    allocate(fd_work1(nx,ny,nz), fd_work2(nx,ny,nz))
    icoulX = 0.0_dp ; icoulY = 0.0_dp ; icoulZ = 0.0_dp
    wicoulX = 0.0_dp ; wicoulY = 0.0_dp ; wicoulZ = 0.0_dp

    !---------------------------------------------------------------------------
    ! X-axis
    !---------------------------------------------------------------------------
    nsect = 1 ; if(reduX == 1) nsect = 2
    do sect = 1, nsect
      sgn = 3 - 2*sect                       ! slot 1: +1, slot 2: -1
      do n = 1, nx
        fd_basis = 1.0_dp                     ! uniform in y and z, planes included
        fd_basis(1:ox,:,:)           = 0.0_dp ! X near Dirichlet planes
        fd_basis(nx+ox+1:bx,:,:)     = 0.0_dp ! X far Dirichlet planes
        fd_basis(ox+1:nx+ox,:,:)     = 0.0_dp ! X interior without the basis line
        fd_basis(n+ox,:,:)           = 1.0_dp
        fd_result = coulomb_laplacian(fd_basis, sgn, 1, 1)
        do m = 1, nx
          icoulX(m,n,sect) = fd_result(m+ox, oy+1, oz+1)
        enddo
      enddo
      call diag_fd_axis(icoulX(:,:,sect), nx, 'X', asym)
      call diag_lap_block(icoulX(:,:,sect), nx, wicoulX(:,sect))
    enddo

    !---------------------------------------------------------------------------
    ! Y-axis
    !---------------------------------------------------------------------------
    nsect = 1 ; if(reduY == 1) nsect = 2
    do sect = 1, nsect
      sgn = 3 - 2*sect
      do n = 1, ny
        fd_basis = 1.0_dp
        fd_basis(:,1:oy,:)           = 0.0_dp
        fd_basis(:,ny+oy+1:by,:)     = 0.0_dp
        fd_basis(:,oy+1:ny+oy,:)     = 0.0_dp
        fd_basis(:,n+oy,:)           = 1.0_dp
        fd_result = coulomb_laplacian(fd_basis, 1, sgn, 1)
        do m = 1, ny
          icoulY(m,n,sect) = fd_result(ox+1, m+oy, oz+1)
        enddo
      enddo
      call diag_fd_axis(icoulY(:,:,sect), ny, 'Y', asym)
      call diag_lap_block(icoulY(:,:,sect), ny, wicoulY(:,sect))
    enddo

    !---------------------------------------------------------------------------
    ! Z-axis
    !---------------------------------------------------------------------------
    nsect = 1 ; if(reduZ == 1) nsect = 2
    do sect = 1, nsect
      sgn = 3 - 2*sect
      do n = 1, nz
        fd_basis = 1.0_dp
        fd_basis(:,:,1:oz)           = 0.0_dp
        fd_basis(:,:,nz+oz+1:bz)     = 0.0_dp
        fd_basis(:,:,oz+1:nz+oz)     = 0.0_dp
        fd_basis(:,:,n+oz)           = 1.0_dp
        fd_result = coulomb_laplacian(fd_basis, 1, 1, sgn)
        do m = 1, nz
          icoulZ(m,n,sect) = fd_result(ox+1, oy+1, m+oz)
        enddo
      enddo
      call diag_fd_axis(icoulZ(:,:,sect), nz, 'Z', asym)
      call diag_lap_block(icoulZ(:,:,sect), nz, wicoulZ(:,sect))
    enddo

    fd_wtol = 1.0e-12_dp * max(maxval(abs(wicoulX)),                       &
 &                              maxval(abs(wicoulY)),                       &
 &                              maxval(abs(wicoulZ)))

    ! Boundary-fold operators of coulomb_boundary_fold.
    call build_fd_fold(nx, ox, 1, irowX, iplaX, foldX, nrowX, nplaX)
    call build_fd_fold(ny, oy, 2, irowY, iplaY, foldY, nrowY, nplaY)
    call build_fd_fold(nz, oz, 3, irowZ, iplaZ, foldZ, nrowZ, nplaZ)

    deallocate(fd_basis, fd_result)
    coul_offset_x = hold_x ; coul_offset_y = hold_y ; coul_offset_z = hold_z

  end subroutine build_coulomb_eigens

  subroutine build_fd_fold(n, off, axis, irow, ipla, W, nrow, npla)
    !---------------------------------------------------------------------------
    ! Build the boundary-fold operator of one axis by applying
    ! coulomb_laplacian to the plane basis vectors: the field is uniform
    ! along the other two axes (their Dirichlet planes included, so their
    ! stencils cancel to zero) and carries a single plane line of this
    ! axis. The interior rows that see a plane all lie within BC of one.
    !
    ! Called with the build-time offsets of build_coulomb_eigens active.
    ! Periodic builds have BC = 0: the operators come out empty.
    !---------------------------------------------------------------------------
    integer, intent(in)                     :: n, off, axis
    integer, allocatable, intent(out)       :: irow(:), ipla(:)
    real(KIND=dp), allocatable, intent(out) :: W(:,:)
    integer, intent(out)                    :: nrow, npla

    integer :: m, q, r, h

    h = BC
    nrow = h ; npla = h
    if(off > 0) then
      nrow = 2*h ; npla = 2*h
    endif
    allocate(irow(nrow), ipla(npla), W(nrow,npla))

    ! Interior rows (local indices) whose stencil reaches a plane.
    r = 0
    if(off > 0) then
      do m = 1, h
        r = r + 1 ; irow(r) = m
      enddo
    endif
    do m = n-h+1, n
      r = r + 1 ; irow(r) = m
    enddo

    ! Plane positions (box indices).
    r = 0
    if(off > 0) then
      do q = 1, off
        r = r + 1 ; ipla(r) = q
      enddo
    endif
    do q = 1, h
      r = r + 1 ; ipla(r) = n + off + q
    enddo

    do q = 1, npla
      fd_basis = 0.0_dp
      select case(axis)
      case(1)
        fd_basis(ipla(q),:,:)   = 1.0_dp
      case(2)
        fd_basis(:,ipla(q),:)   = 1.0_dp
      case(3)
        fd_basis(:,:,ipla(q))   = 1.0_dp
      end select
      fd_result = coulomb_laplacian(fd_basis, 1, 1, 1)
      do r = 1, nrow
        select case(axis)
        case(1)
          W(r,q) = fd_result(irow(r)+off, coul_offset_y+1, coul_offset_z+1)
        case(2)
          W(r,q) = fd_result(coul_offset_x+1, irow(r)+off, coul_offset_z+1)
        case(3)
          W(r,q) = fd_result(coul_offset_x+1, coul_offset_y+1, irow(r)+off)
        end select
      enddo
    enddo

  end subroutine build_fd_fold

  subroutine diag_fd_axis(A, n, axis, asym)
    !---------------------------------------------------------------------------
    ! Verify the symmetry of one extracted axis operator. DSYEV silently
    ! diagonalizes the wrong matrix otherwise, and the round trip of the unit
    ! test would be the only downstream witness.
    !---------------------------------------------------------------------------
    integer, intent(in)       :: n
    character(1), intent(in)   :: axis
    real(KIND=dp), intent(in)  :: A(n,n)
    real(KIND=dp), intent(out) :: asym

    asym = maxval(abs(A - transpose(A)))
    if(asym > 1.0e-12_dp*maxval(abs(A))) then
      write(*,'(a,a,a,es9.2)') 'ERROR: the finite-difference ', axis,      &
 &                 '-axis operator is not symmetric, asymmetry ', asym
      call stp('coulomb_inv_laplacian: asymmetric axis operator.')
    endif

  end subroutine diag_fd_axis

  module function coulomb_inv_laplacian(f, sx, sy, sz) result(df)
    !---------------------------------------------------------------------------
    ! Applies the Kronecker-product pseudo-inverse of the interior
    ! finite-difference Coulomb laplacian on one symmetry sector: per axis
    ! the operator is S diag(w) S^T (icoul/wicoul, built in
    ! initialize_fd_laplacian), so the 3D interior operator inverts as
    !   (Sx (x) Sy (x) Sz) pinv(wx_i + wy_j + wz_k) (Sx (x) Sy (x) Sz)^T f.
    !
    ! Zero modes: the Dirichlet operators of non-periodic builds are
    ! negative definite and this is a true inverse. The periodic operators
    ! carry the constant Bloch zero mode; its spectral coefficient is
    ! dropped (|w| below fd_wtol), so the returned potential is mean-zero.
    ! This is a convention choice: the direct Coulomb potential is defined
    ! up to a constant, and the mean-zero representative is the one that
    ! keeps the round trip coulomb_laplacian(coulomb_inv_laplacian(f))
    ! equal to f minus the mean of f.
    !
    ! Boundary data: f and df are the interior of the enlarged Coulomb box.
    ! Homogeneous Dirichlet planes are assumed; inhomogeneous boundary
    ! values must be folded into f beforehand (coulomb_bound's convention
    ! for the CG source term).
    !
    ! The transforms follow the GEMM pattern of Derive_inv_lap_3D.
    !---------------------------------------------------------------------------

    real(KIND=dp), intent(in), target :: f(nx,ny,nz)
    real(KIND=dp), target       :: df(nx,ny,nz)
    integer, intent(in)        :: sx, sy, sz

    integer                    :: k, i, j, mx, my, mz
    real(KIND=dp)              :: w
    real(KIND=dp), pointer, contiguous :: fxp(:,:), gxp(:,:)
    real(KIND=dp), pointer, contiguous :: fyp(:,:), gyp(:,:)
    real(KIND=dp), pointer, contiguous :: gz(:,:)

    mx = (-sx + 3)/2                          ! slot 1: sign +1 or 0 (full
    my = (-sy + 3)/2                          ! line), slot 2: sign -1
    mz = (-sz + 3)/2

    fxp(1:nx,1:ny*nz) => f
    gxp(1:nx,1:ny*nz) => fd_work1

    ! Forward: X on the flat mesh view, Y per z-plane, Z on the box view.
    call dgemm('T','N',nx,ny*nz,nx, 1.0d0, icoulX(1,1,mx),nx, fxp,nx, 0.0d0,gxp,nx)
    do k=1,nz
      fyp(1:nx,1:ny) => fd_work1(:,:,k)
      gyp(1:nx,1:ny) => fd_work2(:,:,k)
      call dgemm('N','N',nx,ny,ny, 1.0d0, fyp,nx, icoulY(1,1,my),ny, 0.0d0,gyp,nx)
    enddo
    gz(1:nx*ny,1:nz) => df
    gxp(1:nx*ny,1:nz) => fd_work2
    call dgemm('N','N',nx*ny,nz,nz, 1.0d0, gxp,nx*ny, icoulZ(1,1,mz),nz, 0.0d0,gz,nx*ny)

    ! Spectral division by the Kronecker-sum eigenvalues; the zero mode is
    ! dropped (df = 0 there).
    do k=1,nz
      do j=1,ny
        do i=1,nx
          w = wicoulX(i,mx) + wicoulY(j,my) + wicoulZ(k,mz)
          if(abs(w) > fd_wtol) then
            df(i,j,k) = df(i,j,k)/w
          else
            df(i,j,k) = 0.0d0
          endif
        enddo
      enddo
    enddo

    ! Backward: same three views, transpose flags flipped.
    gxp(1:nx,1:ny*nz) => df
    fyp(1:nx,1:ny*nz) => fd_work1
    call dgemm('N','N',nx,ny*nz,nx, 1.0d0, icoulX(1,1,mx),nx, gxp,nx, 0.0d0,fyp,nx)
    do k=1,nz
      gyp(1:nx,1:ny) => fd_work1(:,:,k)
      fxp(1:nx,1:ny) => fd_work2(:,:,k)
      call dgemm('N','T',nx,ny,ny, 1.0d0, gyp,nx, icoulY(1,1,my),ny, 0.0d0,fxp,nx)
    enddo
    gz(1:nx*ny,1:nz) => df
    gxp(1:nx*ny,1:nz) => fd_work2
    call dgemm('N','T',nx*ny,nz,nz, 1.0d0, gxp,nx*ny, icoulZ(1,1,mz),nz, 0.0d0,gz,nx*ny)

  end function coulomb_inv_laplacian

  module function coulomb_boundary_fold(phi) result(b)
    !---------------------------------------------------------------------------
    ! The interior right-hand-side correction exerted by the Dirichlet
    ! boundary planes of the enlarged Coulomb box: the stencil terms of the
    ! finite-difference laplacian that read plane values. This is the
    ! boundary-data fold the Coulomb solver needs in front of
    ! coulomb_inv_laplacian; applied through the precomputed per-axis
    ! operators of build_fd_fold it touches only the interior rows within
    ! BC of a plane, at a fraction of the cost of a full laplacian.
    !
    ! phi: a field on the enlarged box - only its boundary-plane values are
    ! read, the interior is ignored. b: the fold on the physical mesh
    ! (nx,ny,nz). Zero in periodic builds (no planes).
    !
    ! Uses the coul_offset_* the caller set; the same rule values as at
    ! build time.
    !---------------------------------------------------------------------------

    real(KIND=dp), intent(in)  :: phi(:,:,:)
    real(KIND=dp)              :: b(nx,ny,nz)

    integer                    :: q, r

    b = 0.0_dp

    do q = 1, nplaX
      do r = 1, nrowX
        b(irowX(r),:,:) = b(irowX(r),:,:)                                 &
&         + foldX(r,q)*phi(iplaX(q), coul_offset_y+1:coul_offset_y+ny,     &
&                                    coul_offset_z+1:coul_offset_z+nz)
      enddo
    enddo

    do q = 1, nplaY
      do r = 1, nrowY
        b(:,irowY(r),:) = b(:,irowY(r),:)                                 &
&         + foldY(r,q)*phi(coul_offset_x+1:coul_offset_x+nx, iplaY(q),     &
&                                    coul_offset_z+1:coul_offset_z+nz)
      enddo
    enddo

    do q = 1, nplaZ
      do r = 1, nrowZ
        b(:,:,irowZ(r)) = b(:,:,irowZ(r))                                 &
&         + foldZ(r,q)*phi(coul_offset_x+1:coul_offset_x+nx,               &
&                          coul_offset_y+1:coul_offset_y+ny, iplaZ(q))
      enddo
    enddo

  end function coulomb_boundary_fold

end submodule derivatives_fd

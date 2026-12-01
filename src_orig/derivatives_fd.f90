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

 end subroutine initialize_fd_laplacian

 module subroutine clean_fd_laplacian()
    !---------------------------------------------------------------------------
    ! Release the coefficients of the finite-difference stencil.
    !---------------------------------------------------------------------------

    if(allocated(CoulCoefs)) deallocate(CoulCoefs)
    BC       = 0
    fd_order = 0

 end subroutine clean_fd_laplacian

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

end submodule derivatives_fd

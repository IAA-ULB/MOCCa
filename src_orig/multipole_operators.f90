!===============================================================================
!     __  __  ___   ____ ____
!    |  \/  |/ _ \ / ___/ ___|__ _
!    | |\/| | | | | |  | |   / _` |
!    | |  | | |_| | |__| |__| (_| |
!    |_|  |_|\___/ \____\____|\__,_|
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
module multipole_operators
!==============================================================================
! Mesh representation and symmetry classification of the electric multipole
!  operators r^l Re Y_lm and r^l Im Y_lm.
!
! Low-level operator layer shared by the observable layer (moments) and the
!  single-particle matrix-element builders (multipole_spme):
!   - MultipoleOperator: identity and symmetry classification of one operator
!   - multipole_mesh_table / multipole_mesh_values: operator values on a
!     regular or center-of-mass-shifted mesh, including the radial special
!     cases l = -2 (r^2) and l = -4 (r^4).
!
! Spherical harmonics follow the Messiah convention of sphericalharmonics.
!==============================================================================
  use compilation, only: dp
  use sphericalharmonics
  use block_matrix_module, only: HERMITIAN, STY_EVEN, STY_ODD, TAU_EVEN

  implicit none

  ! Identity and symmetry classification of one electric multipole operator.
  type :: MultipoleOperator
    integer :: l, m
    logical :: ImPart
    integer :: symword  ! bit 0: odd m (z-signature flip), bit 1: odd l (parity)
    integer :: sty      ! STY_EVEN for Re Y_lm, STY_ODD for Im Y_lm
    integer :: tau      ! TAU_EVEN: coordinate operators are time-even
    integer :: herm     ! HERMITIAN
  end type MultipoleOperator

  public :: MultipoleOperator, multipole_operator
  public :: multipole_mesh_table, multipole_mesh_values

contains

  function multipole_operator(l, m, ImPart) result(op)
    !---------------------------------------------------------------------------
    ! Descriptor of the operator r^l Re/Im Y_lm: identity plus the symmetry
    !  classes the matrix builders need. Units are fm^l, carried by l itself.
    !---------------------------------------------------------------------------
    integer, intent(in) :: l, m
    logical, intent(in) :: ImPart
    type(MultipoleOperator) :: op

    op%l = l ; op%m = m ; op%ImPart = ImPart
    op%symword = mod(m, 2) + 2*mod(l, 2)
    op%herm = HERMITIAN
    op%tau  = TAU_EVEN
    if(ImPart) then
      op%sty = STY_ODD
    else
      op%sty = STY_EVEN
    endif
  end function multipole_operator

  subroutine multipole_mesh_table(maxl, mx, my, mz, quant_axis, second_axis, table)
    !---------------------------------------------------------------------------
    ! Values of r^l Re/Im Y_lm for all 0 <= m <= l <= maxl on the mesh
    !  (mx, my, mz); the last array index selects the real (1) or imaginary
    !  (2) part. quant_axis/second_axis are the QuantisationAxis and
    !  SecondaryAxis of the build. The output array carries explicit 0-based
    !  l/m bounds - allocatable assignment would reset them to 1.
    !---------------------------------------------------------------------------
    integer, intent(in) :: maxl, quant_axis, second_axis
    real(KIND=dp), intent(in) :: mx(:), my(:), mz(:)
    real(KIND=dp), intent(out) :: table(size(mx), size(my), size(mz), 0:maxl, 0:maxl, 2)

    call generate_spherical_harmonics(maxl, size(mx), size(my), size(mz), &
    &     mx, my, mz, table, quant_axis, second_axis)
  end subroutine multipole_mesh_table

  function multipole_mesh_values(l, m, ImPart, mx, my, mz, quant_axis, second_axis) result(vals)
    !---------------------------------------------------------------------------
    ! Flattened mesh values of the single operator r^l Re/Im Y_lm, in the
    !  column-major mesh order of Moment%SpherHarm. Valid for l >= 0 and for
    !  the radial special cases l = -2 (r^2) and l = -4 (r^4), which take
    !  m = 0 and the real part.
    !---------------------------------------------------------------------------
    integer, intent(in) :: l, m, quant_axis, second_axis
    logical, intent(in) :: ImPart
    real(KIND=dp), intent(in) :: mx(:), my(:), mz(:)
    real(KIND=dp), allocatable :: vals(:)
    real(KIND=dp), allocatable :: table(:,:,:,:,:,:)
    integer :: nx, ny, nz, i, j, k, n, im

    nx = size(mx) ; ny = size(my) ; nz = size(mz)
    allocate(vals(nx*ny*nz))

    if(l .eq. -2 .or. l .eq. -4) then
      n = 0
      do k=1,nz
        do j=1,ny
          do i=1,nx
            n = n + 1
            vals(n) = (mx(i)**2 + my(j)**2 + mz(k)**2)**(-l/2)
          enddo
        enddo
      enddo
    else
      allocate(table(size(mx), size(my), size(mz), 0:l, 0:l, 2))
      call multipole_mesh_table(l, mx, my, mz, quant_axis, second_axis, table)
      im = 1
      if(ImPart) im = 2
      vals = reshape(table(:,:,:,l,m,im), (/ nx*ny*nz /))
      deallocate(table)
    endif
  end function multipole_mesh_values

end module multipole_operators

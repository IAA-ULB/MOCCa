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
    integer :: symword  ! bit 0: Rz signature, bit 1: parity (isospin clear)
    integer :: sty      ! STy character of the operator
    integer :: tau      ! TAU_EVEN: coordinate operators are time-even
    integer :: herm     ! HERMITIAN
  end type MultipoleOperator

  public :: MultipoleOperator, multipole_operator
  public :: multipole_reflection_signs, multipole_moment_list
  public :: multipole_mesh_table, multipole_mesh_values

contains

  subroutine multipole_reflection_signs(l, m, ImPart, quant_axis, second_axis, signs)
    !---------------------------------------------------------------------------
    ! Reflection characters signs(1:3) of the real harmonic r^l Re/Im Y_lm
    !  under x -> -x, y -> -y, z -> -z, for the given quantisation and
    !  secondary axes (1=X, 2=Y, 3=Z). Real harmonics are of definite
    !  character under every Cartesian reflection, whatever the axes.
    !  Evaluated on a 2x2x2 test mesh covering every octant; the precise
    !  coordinates do not matter as long as they avoid the zeros of the
    !  harmonics.
    !---------------------------------------------------------------------------
    integer, intent(in) :: l, m, quant_axis, second_axis
    logical, intent(in) :: ImPart
    integer, intent(out) :: signs(3)
    real(KIND=dp) :: tx(2), ty(2), tz(2)
    real(KIND=dp) :: sh(2,2,2,0:l,0:l,2)
    integer :: im

    tx = (/-1.0_dp, 1.0_dp/)
    ty = (/-2.0_dp, 2.0_dp/)
    tz = (/-3.0_dp, 3.0_dp/)
    call generate_spherical_harmonics(l, 2, 2, 2, tx, ty, tz, sh, &
    &     quant_axis, second_axis)

    im = 1
    if (ImPart) im = 2
    signs(1) = int(SIGN(1.0_dp, sh(2,2,2,l,m,im) / sh(1,2,2,l,m,im)))
    signs(2) = int(SIGN(1.0_dp, sh(2,2,2,l,m,im) / sh(2,1,2,l,m,im)))
    signs(3) = int(SIGN(1.0_dp, sh(2,2,2,l,m,im) / sh(2,2,1,l,m,im)))
  end subroutine multipole_reflection_signs

  function multipole_operator(l, m, ImPart, quant_axis, second_axis) result(op)
    !---------------------------------------------------------------------------
    ! Descriptor of the operator r^l Re/Im Y_lm: identity plus the symmetry
    !  classes the matrix builders need. Units are fm^l, carried by l itself.
    !  The symmetry word and STy class follow from the reflection characters
    !  of the harmonic: Rz = Sx*Sy and P = Sx*Sy*Sz carry the characters
    !  signs(1)*signs(2) and signs(1)*signs(2)*signs(3), while STy = T*Sy
    !  carries signs(2) (T acts trivially on the real harmonics). This keeps
    !  the classification valid for any quantisation axis, not only the
    !  default one where it reduces to odd m and Re even / Im odd.
    !---------------------------------------------------------------------------
    integer, intent(in) :: l, m, quant_axis, second_axis
    logical, intent(in) :: ImPart
    type(MultipoleOperator) :: op
    integer :: signs(3)

    op%l = l ; op%m = m ; op%ImPart = ImPart
    call multipole_reflection_signs(l, m, ImPart, quant_axis, second_axis, signs)
    op%symword = 0
    if (signs(1)*signs(2) .eq. -1) op%symword = op%symword + 1
    if (signs(1)*signs(2)*signs(3) .eq. -1) op%symword = op%symword + 2
    op%herm = HERMITIAN
    op%tau  = TAU_EVEN
    if (signs(2) .eq. -1) then
      op%sty = STY_ODD
    else
      op%sty = STY_EVEN
    endif
  end function multipole_operator

  function multipole_moment_list(sx, sy, sz, maxmoment, quant_axis, second_axis) &
  &     result(moment_list)
    !---------------------------------------------------------------------------
    ! Which multipole moments of a function with reflection signatures
    !  (sx, sy, sz) can have a non-vanishing expectation value: for
    !    int d^3r f(r) Q_lm(r)
    !  to vanish by symmetry, f and Q_lm must carry opposite characters under
    !  at least one reflection. A zero signature component means f has no
    !  definite character along that axis and imposes no restriction.
    !  moment_list(l,m,k) = 0: restricted, 1: should be calculated;
    !  k = 0/1 selects the real/imaginary part. Im Y_l0 vanishes identically.
    !---------------------------------------------------------------------------
    integer, intent(in) :: sx, sy, sz, maxmoment, quant_axis, second_axis
    integer :: moment_list(0:maxmoment,0:maxmoment,0:1)
    integer :: signs(3), density(3)
    integer :: l, m, k
    logical :: ImPart

    moment_list = 0
    do k = 0, 1
      ImPart = (k .eq. 1)
      do l = 0, maxmoment
        do m = 0, l
          if (m .eq. 0 .and. k .eq. 1) cycle
          call multipole_reflection_signs(l, m, ImPart, quant_axis, &
          &     second_axis, signs)
          density = (/sx, sy, sz/)
          if (any(signs*density .lt. 0)) then
            moment_list(l,m,k) = 0
          else
            moment_list(l,m,k) = 1
          endif
        enddo
      enddo
    enddo
  end function multipole_moment_list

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

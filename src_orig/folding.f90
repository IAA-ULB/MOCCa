!===============================================================================
!     __  __  ___   ____ ____
!    |  \/  |/ _ \ / ___/ ___|__ _
!    | |\/| | | | | |  | |   / _` |
!    | |  | | |_| | |__| |__| (_| |
!    |_|  |_|\___/ \____|____\__,_|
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
module folding
  !==============================================================================
  ! Folding of functions on the mesh with nucleon form factors represented as
  ! Gaussian expansions (gaussian_expansions module).
  !
  ! Every routine takes the mesh description and the kernel data as dummy
  ! arguments: there is no module-level state and no use of geninfo.
  !
  ! Physics:
  !  - A sum of Gaussians is a sum of rank-1 separable terms and is NOT itself
  !    separable: each term is folded along the three axes and the results are
  !    accumulated after the fold. The cost is 3 DGEMM calls per Gaussian term,
  !    with each single axis fold one DGEMM of shape (ny,ny)x(ny, mx*mz).
  !  - Reflection symmetry: the 1D folding matrix of a term is built with the
  !    reflection sign p = s*redu (s = sx/sy/sz of the density block, redu the
  !    mesh reduction factor), exactly as in the 1D matrix builders of
  !    nucleon_charge_form_factors. Sign handling of the form factor itself (e.g. the
  !    subtracted Gaussian of the two-Gaussian neutron parameterization) lives
  !    in the sign of the term weights, not in the data structures.
  !  - exact_interpolation (optional, default .true.): build the 1D matrices
  !    with gamma_1D instead of gauss_1D. gamma_1D matrices are never
  !    normalized; the normalization of the gauss_1D route is controlled per
  !    expansion (normalized component). The gauss_1D route is legacy: it is
  !    kept only to reproduce older results.
  !
  ! Caveats:
  !  - The output of the fold_form_factor entry points is not allocated when
  !    neither species carries a Gaussian expansion: no folding is needed.
  !  - DGEMM carries an explicit interface: BLAS calls are rejected by the Cray
  !    ftn compiler from scopes with IMPLICIT NONE (EXTERNAL) otherwise.
  !==============================================================================
  use compilation, only: dp
  use gaussian_expansions, only: gaussian_expansion
  use nucleon_charge_form_factors, only: gauss_1D, gamma_1D

  implicit none(type, external)

  !------------------------------------------------------------------------------
  ! Explicit interface for the BLAS call used in the axis folds (Cray ftn pitfall)
  !------------------------------------------------------------------------------
  interface
    subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      import :: dp
      character(len=1), intent(in)    :: transa, transb
      integer, intent(in)             :: m, n, k, lda, ldb, ldc
      real(kind=dp), intent(in)       :: alpha, beta
      real(kind=dp), intent(in)       :: a(lda, *), b(ldb, *)
      real(kind=dp), intent(inout)    :: c(ldc, *)
    end subroutine dgemm
  end interface

  interface fold_form_factor
    module procedure fold_form_factor_real
    module procedure fold_form_factor_complex
  end interface

  interface fold_form_factor_reverse
    module procedure fold_form_factor_reverse_real
    module procedure fold_form_factor_reverse_complex
  end interface

contains

  subroutine fold_form_factor_real(f, folded, neutron, proton,      &
  &                                meshx, meshy, meshz,             &
  &                                mx, my, mz, dx, reduX, reduY, reduZ, sx, sy, sz, &
  &                                exact_interpolation)
    !--------------------------------------------------------------------------
    ! Perform the folding of a function f with neutron and proton components,
    ! with the relevant form factors for neutrons and protons; summing
    ! the contributions of protons and neutrons in the final result.
    !
    ! Input:
    ! -------
    !  f       : the function to be folded, with a neutron and proton component
    !  neutron/proton : Gaussian expansions of the nucleon form factors
    !  meshx/y/z : coordinates of the mesh points in every direction
    !  mx/my/mz : the number of mesh points along the X/Y/Z direction
    !  dx       : mesh spacing [fm]
    !  reduX/Y/Z: mesh reduction factors; the reflection sign handed to the
    !             1D matrix builders is s*redu for each axis
    !  sx/sy/sz : the symmetry sign for folding along the X/Y/Z direction
    !  exact_interpolation : optional, default .true.; build the 1D matrices
    !             with gamma_1D (exact on the Lagrange mesh) instead of the
    !             legacy gauss_1D route
    !
    ! Output:
    ! ----------
    ! Folded : the folded function
    !          with summed contributions of neutrons and protons;
    !          not allocated if neither expansion is present.
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in)               :: f(:, :, :, :)
    type(gaussian_expansion), intent(in)    :: neutron, proton
    real(kind=dp), intent(in)               :: meshx(:), meshy(:), meshz(:)
    integer, intent(in)                     :: mx, my, mz
    real(kind=dp), intent(in)               :: dx
    integer, intent(in)                     :: reduX, reduY, reduZ
    integer, intent(in)                     :: sx, sy, sz
    logical, intent(in), optional           :: exact_interpolation
    real(kind=dp), intent(out), allocatable :: folded(:, :, :)
    real(kind=dp)                           :: fn(mx, my, mz), fp(mx, my, mz)

    if (allocated(neutron%term) .or. allocated(proton%term)) then
      allocate (folded(mx, my, mz))
      folded = 0.0_dp
    else
      return ! early return if no folding is needed
    end if

    fn = 0.0_dp
    if (allocated(neutron%term)) then
      fn = fold_gaussian_terms(f(:, :, :, 1), neutron, meshx, meshy, meshz,      &
      &                        mx, my, mz, dx, reduX, reduY, reduZ, sx, sy, sz, &
      &                        exact_interpolation)
    end if

    fp = 0.0_dp
    if (allocated(proton%term)) then
      fp = fold_gaussian_terms(f(:, :, :, 2), proton, meshx, meshy, meshz,       &
      &                        mx, my, mz, dx, reduX, reduY, reduZ, sx, sy, sz, &
      &                        exact_interpolation)
    end if

    ! Sum the contributions
    folded = fn + fp
  end subroutine fold_form_factor_real

  subroutine fold_form_factor_complex(f, folded, neutron, proton,     &
  &                                   meshx, meshy, meshz,            &
  &                                   mx, my, mz, dx, reduX, reduY, reduZ, sx, sy, sz, &
  &                                   exact_interpolation)
    !--------------------------------------------------------------------------
    ! Complex version of fold_form_factor: real and imaginary parts are
    ! folded separately.
    !---------------------------------------------------------------------------
    complex(kind=dp), intent(in)               :: f(:, :, :, :)
    type(gaussian_expansion), intent(in)       :: neutron, proton
    real(kind=dp), intent(in)                  :: meshx(:), meshy(:), meshz(:)
    integer, intent(in)                        :: mx, my, mz
    real(kind=dp), intent(in)                  :: dx
    integer, intent(in)                        :: reduX, reduY, reduZ
    integer, intent(in)                        :: sx, sy, sz
    logical, intent(in), optional              :: exact_interpolation
    complex(kind=dp), intent(out), allocatable :: folded(:, :, :)

    real(kind=dp)                              :: f_re(mx, my, mz, 2)
    real(kind=dp)                              :: f_im(mx, my, mz, 2)
    real(kind=dp), allocatable                 :: folded_re(:, :, :)
    real(kind=dp), allocatable                 :: folded_im(:, :, :)

    if (allocated(neutron%term) .or. allocated(proton%term)) then
      allocate (folded(mx, my, mz))
      folded = 0.0_dp
    else
      return ! early return if no folding is needed
    end if

    ! Split the complex function into real and imaginary parts
    f_re = DBLE(f)
    f_im = AIMAG(f)

    ! Fold each part separately
    call fold_form_factor_real(f_re, folded_re, neutron, proton,       &
    &                          meshx, meshy, meshz, mx, my, mz, dx,    &
    &                          reduX, reduY, reduZ, sx, sy, sz,        &
    &                          exact_interpolation)
    call fold_form_factor_real(f_im, folded_im, neutron, proton,       &
    &                          meshx, meshy, meshz, mx, my, mz, dx,    &
    &                          reduX, reduY, reduZ, sx, sy, sz,        &
    &                          exact_interpolation)

    ! recombine complex numbers
    folded = CMPLX(folded_re, folded_im, dp)

  end subroutine fold_form_factor_complex

  subroutine fold_form_factor_reverse_real(f, folded, neutron, proton,  &
  &                                        meshx, meshy, meshz,         &
  &                                        mx, my, mz, dx, reduX, reduY, reduZ, sx, sy, sz, &
  &                                        exact_interpolation)
    !--------------------------------------------------------------------------
    ! Perform the folding of an (isoscalar) function f with the relevant form
    ! factors for neutrons and protons, returning both components separately.
    !
    ! Input/output conventions as in fold_form_factor.
    !
    ! Output:
    ! Folded : the folded function, differentiating between protons and neutrons;
    !          not allocated if neither expansion is present.
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in)               :: f(:, :, :)
    type(gaussian_expansion), intent(in)    :: neutron, proton
    real(kind=dp), intent(in)               :: meshx(:), meshy(:), meshz(:)
    integer, intent(in)                     :: mx, my, mz
    real(kind=dp), intent(in)               :: dx
    integer, intent(in)                     :: reduX, reduY, reduZ
    integer, intent(in)                     :: sx, sy, sz
    logical, intent(in), optional           :: exact_interpolation
    real(kind=dp), intent(out), allocatable :: folded(:, :, :, :)

    if (allocated(neutron%term) .or. allocated(proton%term)) then
      allocate (folded(mx, my, mz, 2))
      folded = 0.0_dp
    else
      return ! early return if no folding is needed
    end if

    if (allocated(neutron%term)) then
      folded(:, :, :, 1) = fold_gaussian_terms(f, neutron, meshx, meshy, meshz,   &
      &                        mx, my, mz, dx, reduX, reduY, reduZ, sx, sy, sz, &
      &                        exact_interpolation)
    end if

    if (allocated(proton%term)) then
      folded(:, :, :, 2) = fold_gaussian_terms(f, proton, meshx, meshy, meshz,    &
      &                        mx, my, mz, dx, reduX, reduY, reduZ, sx, sy, sz, &
      &                        exact_interpolation)
    end if

  end subroutine fold_form_factor_reverse_real

  subroutine fold_form_factor_reverse_complex(f, folded, neutron, proton,  &
  &                                           meshx, meshy, meshz,         &
  &                                           mx, my, mz, dx, reduX, reduY, reduZ, sx, sy, sz, &
  &                                           exact_interpolation)
    !--------------------------------------------------------------------------
    ! Complex version of fold_form_factor_reverse: real and imaginary parts
    ! are folded separately.
    !---------------------------------------------------------------------------
    complex(kind=dp), intent(in)               :: f(:, :, :)
    type(gaussian_expansion), intent(in)       :: neutron, proton
    real(kind=dp), intent(in)                  :: meshx(:), meshy(:), meshz(:)
    integer, intent(in)                        :: mx, my, mz
    real(kind=dp), intent(in)                  :: dx
    integer, intent(in)                        :: reduX, reduY, reduZ
    integer, intent(in)                        :: sx, sy, sz
    logical, intent(in), optional              :: exact_interpolation
    complex(kind=dp), intent(out), allocatable :: folded(:, :, :, :)

    real(kind=dp)                              :: f_re(mx, my, mz)
    real(kind=dp)                              :: f_im(mx, my, mz)
    real(kind=dp), allocatable                 :: folded_re(:, :, :, :)
    real(kind=dp), allocatable                 :: folded_im(:, :, :, :)

    if (allocated(neutron%term) .or. allocated(proton%term)) then
      allocate (folded(mx, my, mz, 2))
      folded = 0.0_dp
    else
      return ! early return if no folding is needed
    end if

    ! Separate the complex function into real and imaginary parts
    f_re = DBLE(f)
    f_im = AIMAG(f)

    ! ... and perform the folding for each part individually
    call fold_form_factor_reverse_real(f_re, folded_re, neutron, proton,   &
    &                          meshx, meshy, meshz, mx, my, mz, dx,        &
    &                          reduX, reduY, reduZ, sx, sy, sz,            &
    &                          exact_interpolation)
    call fold_form_factor_reverse_real(f_im, folded_im, neutron, proton,   &
    &                          meshx, meshy, meshz, mx, my, mz, dx,        &
    &                          reduX, reduY, reduZ, sx, sy, sz,            &
    &                          exact_interpolation)

    ! recombine complex numbers
    folded = CMPLX(folded_re, folded_im, dp)

  end subroutine fold_form_factor_reverse_complex

  function fold_gaussian_terms(f, expansion, meshx, meshy, meshz,        &
  &                            mx, my, mz, dx, reduX, reduY, reduZ,      &
  &                            sx, sy, sz, exact_interpolation) result(folded)
    !-----------------------------------------------------------------------------
    ! Fold a function f with a Gaussian expansion: every Gaussian term is
    ! separable, so its three axis folds are single DGEMM calls and the
    ! contributions are accumulated after the fold.
    !
    ! Input:
    !   f         : the function to be folded, defined on a (mx,my,mz) mesh
    !   expansion : the Gaussian expansion of the form factor
    !   meshx/y/z : coordinates of the mesh points in every direction
    !   mx/my/mz  : the number of mesh points along the X/Y/Z direction
    !   dx        : mesh spacing [fm]
    !   reduX/Y/Z : mesh reduction factors; the reflection sign handed to the
    !               1D matrix builders is s*redu for each axis
    !   sx/sy/sz  : the symmetry sign for folding along the X/Y/Z direction
    !   exact_interpolation : build the 1D matrices with gamma_1D instead of
    !             gauss_1D (never normalized); optional, default .true.
    !
    ! Output:
    !   folded : the folded function, defined on a (mx,my,mz) mesh
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in)           :: f(mx, my, mz)
    type(gaussian_expansion), intent(in):: expansion
    real(kind=dp), intent(in)           :: meshx(mx), meshy(my), meshz(mz)
    integer, intent(in)                 :: mx, my, mz
    real(kind=dp), intent(in)           :: dx
    integer, intent(in)                 :: reduX, reduY, reduZ
    integer, intent(in)                 :: sx, sy, sz
    logical, intent(in), optional       :: exact_interpolation
    logical                             :: exact_int
    real(kind=dp)                       :: folded(mx, my, mz)

    real(kind=dp), allocatable :: Gx(:, :), Gy(:, :), Gz(:, :)
    ! Fp    : f packed as (mx, my*mz), column (k-1)*my+j holds f(:,j,k)
    ! Xp    : f folded along X, same packing as Fp
    ! Yp/Yf : packed as (my, mx*mz), column (k-1)*mx+i holds (.)(:,j,k)
    ! Zp    : packed as (mz, mx*my), column (j-1)*mx+i holds (.)(:,j,k)
    ! acc   : accumulated fold along Z, packed as Zp
    real(kind=dp), allocatable :: Fp(:, :), Xp(:, :), Yp(:, :), Yf(:, :), Zp(:, :), acc(:, :)
    real(kind=dp) :: weight, beta
    integer :: iterm, i, j, k

    allocate (Gx(mx, mx), Gy(my, my), Gz(mz, mz))
    allocate (Fp(mx, my*mz), Xp(mx, my*mz))
    allocate (Yp(my, mx*mz), Yf(my, mx*mz))
    allocate (Zp(mz, mx*my), acc(mz, mx*my))

    ! Pack f as (mx, my*mz)
    do k = 1, mz
      do j = 1, my
        Fp(:, (k - 1)*my + j) = f(:, j, k)
      end do
    end do
    acc = 0.0_dp
    beta = 0.0_dp

    ! Default: exact interpolation (gamma_1D); gauss_1D is the legacy route.
    exact_int = .true.
    if (present(exact_interpolation)) exact_int = exact_interpolation

    do iterm = 1, size(expansion%term)
      weight = expansion%term(iterm)%weight
      if (exact_int) then
        call gamma_1D(Gx, meshx, mx, dx, expansion%term(iterm)%range, sx*reduX)
        call gamma_1D(Gy, meshy, my, dx, expansion%term(iterm)%range, sy*reduY)
        call gamma_1D(Gz, meshz, mz, dx, expansion%term(iterm)%range, sz*reduZ)
      else
        call gauss_1D(Gx, meshx, mx, dx, expansion%term(iterm)%range, sx*reduX, &
        &             expansion%normalized)
        call gauss_1D(Gy, meshy, my, dx, expansion%term(iterm)%range, sy*reduY, &
        &             expansion%normalized)
        call gauss_1D(Gz, meshz, mz, dx, expansion%term(iterm)%range, sz*reduZ, &
        &             expansion%normalized)
      end if

      ! Fold along X
      call dgemm('N', 'N', mx, my*mz, mx, weight*dx, Gx, mx, Fp, mx, 0.0_dp, Xp, mx)

      ! Repack (mx,my*mz) -> (my,mx*mz) for the Y fold
      do k = 1, mz
        do i = 1, mx
          Yp(:, i + (k - 1)*mx) = Xp(i, (k - 1)*my + 1:k*my)
        end do
      end do

      ! Fold along Y
      call dgemm('N', 'N', my, mx*mz, my, dx, Gy, my, Yp, my, 0.0_dp, Yf, my)

      ! Repack (my,mx*mz) -> (mz,mx*my) for the Z fold
      do j = 1, my
        do i = 1, mx
          Zp(:, i + (j - 1)*mx) = Yf(j, i:i + (mz - 1)*mx:mx)
        end do
      end do

      ! Fold along Z and accumulate the contribution of this term
      call dgemm('N', 'N', mz, mx*my, mz, dx, Gz, mz, Zp, mz, beta, acc, mz)
      beta = 1.0_dp
    end do

    ! Unpack the accumulated result
    do k = 1, mz
      do j = 1, my
        do i = 1, mx
          folded(i, j, k) = acc(k, i + (j - 1)*mx)
        end do
      end do
    end do

    deallocate (Gx, Gy, Gz, Fp, Xp, Yp, Yf, Zp, acc)

  end function fold_gaussian_terms

end module folding

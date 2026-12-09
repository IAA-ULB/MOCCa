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
module angular_momentum
  !==============================================================================
  ! Machinery for the matrix representation of angular momentum operators

  !              J_x, J_y, J_z
  !
  ! Properties:
  !    - All operators are linear and hermitian
  !    - All are time-odd and isospin-even
  !    - J_x and J_z are STy-even
  !    - J_y is STy-odd
  !
  ! Notes
  !  - this module is free of Hephaestos-$ markers deliberately.
  !     the block_matrix object carries all symmetry informatoin
  !  - the matrix elements are computed with the angmom kernels
  !     of the wavefunctions module.
  !
  !==============================================================================
  use compilation,       only: dp
  use geninfo
  use wavefunctions,     only: HFPsi, nwt
  use wavefunctions,     only: Gradient_complete_spwf
  use wavefunctions,     only: angmom_x_real, angmom_x_imag
  use wavefunctions,     only: angmom_y_real, angmom_y_imag
  use wavefunctions,     only: angmom_z_real, angmom_z_imag
  use wavefunctions,     only: angmom_xt_real, angmom_yt_imag
  use wavefunctions,     only: spin_x_real, spin_y_imag, spin_z_real
  use wavefunctions,     only: spin_xt_real, spin_yt_imag
  use wavefunctions,     only: diagsphamil
  use wavefunctions,     only: HFBlocks_global
  use wavefunctions,     only: TimeReverse
  use wavefunctions,     only: sector_stored, sector_count, sector_image_index
  use block_matrix_module, only: block_matrix, block_filler
  use block_matrix_module, only: sym_rotation
  use block_matrix_module, only: HERMITIAN, ANTILINEAR
  use block_matrix_module, only: STY_EVEN, STY_ODD

  implicit none

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
  ! Component labels of the generators: 1 = x, 2 = y, 3 = z
  integer, parameter :: AX_X = 1
  integer, parameter :: AX_Y = 2
  integer, parameter :: AX_Z = 3

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - !
  ! Time parity of angular momentum operators
  integer, parameter :: TAU_ANGFAM = -1

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - !
  ! Information that fill_matrix needs to call the correct mesh-kernel
  type :: Jm_params
    integer :: st(0:8)     ! sector bounds of the matrix under construction
    integer :: mu          ! component: AX_X / AX_Y / AX_Z
  end type Jm_params

  abstract interface
    pure function Jm_cut_weight(i) result(w)
      ! One-body cutoff weight of the state with the global index i,
      !  evaluated in the frame the caller dresses in (the HF-diagonal
      !  basis of the rotational-correction cutoff). Interface bodies
      !  have no host association - plain real(8), like block_filler.
      integer, intent(in) :: i
      real(8)             :: w
    end function Jm_cut_weight
  end interface

  private
  public :: AX_X, AX_Y, AX_Z
  public :: TAU_ANGFAM
  public :: Jm_params
  public :: Jmu_honest_matrix, Jmu_spme_matrix, get_J_block
  public :: Jmu_spme_diagonal
  public :: J_spwf_properties
  public :: Smu_honest_matrix, Smu_spme_matrix, get_S_block
  public :: Smu_spme_diagonal
  public :: S_spwf_properties
  public :: Jm_cut_weight
  public :: J_canonical_cut

contains

  !----------------------------------------------------------------------------
  subroutine Jmu_honest_matrix(mu, me)
    !---------------------------------------------------------------------------
    ! Build the matrix elements of J_\mu among all of the spwfs that are
    !  actually stored - i.e. without additional T-operations
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu : component selector, AX_X / AX_Y / AX_Z
    ! Output:
    !   me : the stored half of the matrix elements
    !---------------------------------------------------------------------------
    integer, intent(in)             :: mu
    type(block_matrix), intent(out) :: me

    call Jm_build(mu, me)
  end subroutine Jmu_honest_matrix
  !----------------------------------------------------------------------------
  subroutine Jmu_spme_matrix(mu, me)
    !---------------------------------------------------------------------------
    ! A symmetry-blind way to construct the matrix elements of J_mu.
    ! If T is conserved:  J_x, J_y incorporate an additional T
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu : component selector, AX_X / AX_Y / AX_Z
    ! Output:
    !   me : the signature-flip content the basis affords (dimensionless)
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    ! no extra handling needed if T is broken or J_z is requested
    if (mu .eq. AX_Z .or. .not. btest(goodqn, 4)) then
      call Jmu_honest_matrix(mu, me)
    else
      call Jm_composite_build(mu, me)
    endif
  end subroutine Jmu_spme_matrix
  !----------------------------------------------------------------------------
  subroutine Jmu_spme_diagonal(mu, me)
    !---------------------------------------------------------------------------
    ! Compute only the diagonal matrix elements of J_mu.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu : component selector, AX_X / AX_Y / AX_Z
    ! Output:
    !   me : the diagonal_only matrix; read the elements through diag
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    if (mu .lt. AX_X .or. mu .gt. AX_Z) then
      print *, 'angular_momentum: component selector must be AX_X, AX_Y or',  &
      &         ' AX_Z, got', mu
      call stp('Invalid component in the angular-momentum generators.')
    endif

    if (mu .eq. AX_Z) then
      call Jm_diag_init(me, 0, STY_EVEN, .false.)
      if (me%nblocks .gt. 0) call me%fill_blocks(Jm_diag_z_fill, Jm_diag_params(me, mu))
    elseif (btest(goodqn, 4)) then
      call Jm_diag_init(me, 0, Jm_sty_of(mu), .true.)
      if (me%nblocks .gt. 0) call me%fill_blocks(Jm_diag_fold_fill, Jm_diag_params(me, mu))
    else
      call Jm_diag_init(me, 0, Jm_sty_of(mu), .true.)
      if (me%nblocks .gt. 0) call me%fill_blocks(Jm_diag_t_fill, Jm_diag_params(me, mu))
    endif
  end subroutine Jmu_spme_diagonal
  !----------------------------------------------------------------------------
  function Jm_sty_of(mu) result(sty_class)
    ! The sty of the family member: STY_ODD selects the imaginary storage
    !  of J_y, STY_EVEN the real storage of J_x and J_z.
    integer, intent(in) :: mu
    integer             :: sty_class

    sty_class = STY_EVEN
    if (mu .eq. AX_Y) sty_class = STY_ODD
  end function Jm_sty_of
  !----------------------------------------------------------------------------
  subroutine Jm_diag_init(me, word, sty_class, composite)
    ! Common init of the diagonal producers: a word-0 object over the
    !  stored basis, diagonal_only - the honest J_z, or the antilinear
    !  TR composite for the flipping components.
    type(block_matrix), intent(out) :: me
    integer, intent(in)             :: word, sty_class
    logical, intent(in)             :: composite

    if (composite) then
      call me%init(HFBlocks_global, word, HERMITIAN, sty_class, TAU_ANGFAM,    &
      &            TR_composite=.true., goodqn=goodqn, lin=ANTILINEAR,          &
      &            diagonal_only=.true.)
    else
      call me%init(HFBlocks_global, word, HERMITIAN, sty_class, TAU_ANGFAM,    &
      &            goodqn=goodqn, diagonal_only=.true.)
    endif
  end subroutine Jm_diag_init
  !----------------------------------------------------------------------------
  function Jm_diag_params(me, mu) result(params)
    ! The filler state of the diagonal producers: the object's own sector
    !  bounds and the component selector.
    type(block_matrix), intent(in) :: me
    integer, intent(in)            :: mu
    type(Jm_params)                :: params

    params%st  = me%st
    params%mu  = mu
  end function Jm_diag_params
  !----------------------------------------------------------------------------
  subroutine Jm_diag_z_fill(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! Diagonal filler of J_z - offdiagonal ME's remain at zero
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: k, g
    real(KIND=dp) :: psi(mv, 4)
    real(KIND=dp) :: derpsi(mv, 3, 4)

    select type (params)
    type is (Jm_params)
      call Jm_diag_check(srow, scol, A, params)
      A = 0.0d0
      do k = 1, size(A, 2)
        g = params%st(scol) + k - 1
        psi = HFPsi(:, :, g)
        call Gradient_complete_spwf(g, derpsi)
        A(k, k) = angmom_z_real(psi, psi, derpsi)
      enddo
    end select
  end subroutine Jm_diag_z_fill
  !----------------------------------------------------------------------------
  subroutine Jm_diag_fold_fill(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! Diagonal filler of J_mu.T - offdiagonal ME's remain at zero
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: k, c, g
    real(KIND=dp) :: psi(mv, 4)
    real(KIND=dp) :: derpsi(mv, 3, 4)

    select type (params)
    type is (Jm_params)
      call Jm_diag_check(srow, scol, A, params)
      A = 0.0d0
      do k = 1, size(A, 2)
        g = params%st(scol) + k - 1
        psi = HFPsi(:, :, g)
        call Gradient_complete_spwf(g, derpsi)
        psi = TimeReverse(psi)
        do c = 1, 3
          derpsi(:, c, :) = TimeReverse(derpsi(:, c, :))
        enddo
        A(k, k) = Jm_element(params%mu, HFPsi(:, :, g), psi, derpsi)
      enddo
    end select
  end subroutine Jm_diag_fold_fill
  !----------------------------------------------------------------------------
  subroutine Jm_diag_t_fill(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! Diagonal filler of J_mu - offdiagonal ME's remain at zero
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: k, g
    real(KIND=dp) :: psi(mv, 4)
    real(KIND=dp) :: derpsi(mv, 3, 4)

    select type (params)
    type is (Jm_params)
      call Jm_diag_check(srow, scol, A, params)
      A = 0.0d0
      do k = 1, size(A, 2)
        g = params%st(scol) + k - 1
        psi = HFPsi(:, :, g)
        call Gradient_complete_spwf(g, derpsi)
        if (params%mu .eq. AX_X) then
          A(k, k) = angmom_xt_real(psi, psi, derpsi)
        else
          A(k, k) = angmom_yt_imag(psi, psi, derpsi)
        endif
      enddo
    end select
  end subroutine Jm_diag_t_fill
  !----------------------------------------------------------------------------
  subroutine Jm_diag_check(srow, scol, A, params)
    ! Shape guard of the diagonal fillers: the block must be
    !  sector-diagonal and square.
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    select type (params)
    type is (Jm_params)
      if (srow .ne. scol) then
        print *, 'Jm_diag fill: the diagonal producers store only',           &
        &        ' sector-diagonal blocks, got sectors', srow, scol
        call stp('Unexpected off-diagonal block in a diagonal fill.')
      endif
      if (size(A, 1) .ne. size(A, 2)) then
        print *, 'Jm_diag fill: the storage is not square:', size(A, 1),      &
        &        'x', size(A, 2)
        call stp('Non-square storage in a diagonal fill.')
      endif
    end select
  end subroutine Jm_diag_check
  !----------------------------------------------------------------------------
  subroutine J_spwf_properties(J, JTR, JTI, R)
    !---------------------------------------------------------------------------
    ! Calculate the diagonal matrix elements of angular momentum operators for
    !  printing/diagnostic purposes w.r.t. HFPsi or any basis associated
    !  with it through a unitary transformation.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   R   : optional basis rotation of the frame the diagonals are  taken in
    ! Input/output:
    !   J   : (3, nwt), J(3, :) overwritten
    !   JTR : (3, nwt), JTR(1, :) overwritten
    !   JTI : (3, nwt), JTI(2, :) overwritten
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(inout)   :: J(:, :), JTR(:, :), JTI(:, :)
    type(sym_rotation), intent(in), optional :: R

    integer :: mu, g
    type(block_matrix) :: M

    do mu = AX_X, AX_Z
      ! Unitary transformation asked for; first complete the full matrix
      !  in that basis
      if (present(R)) then
        if (mu .eq. AX_Z) then
          call Jmu_honest_matrix(AX_Z, M)
        elseif (btest(goodqn, 4)) then
          call Jm_composite_build(mu, M)
        else
          call Jm_tcomposite_build(mu, M)
        endif
        call M%rotate(R)
      else
        call Jmu_spme_diagonal(mu, M)
      endif
      do g = 1, nwt
        select case (mu)
        case (AX_X)
          JTR(1, g) = M%diag(g)
        case (AX_Y)
          JTI(2, g) = M%diag(g)
        case (AX_Z)
          J(3, g) = M%diag(g)
        end select
      enddo
    enddo
  end subroutine J_spwf_properties
  !----------------------------------------------------------------------------
  subroutine Jm_tcomposite_build(mu, me)
    !---------------------------------------------------------------------------
    ! Construction core of the full TR composite while T is broken
    !  (goodqn bit 4 clear): the ordinary classifiable object of design
    !  2d over the fully stored basis - word 0, antilinear-hermitian -
    !  filled by the t-kernels directly on the stored pairs, whose sign
    !  tables carry the T-fold: the verbatim arithmetic of the legacy
    !  spwf property loops and of the still-mesh-based Belyaev oracles.
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    type(Jm_params) :: params

    call me%init(HFBlocks_global, 0, HERMITIAN, Jm_sty_of(mu), TAU_ANGFAM,      &
    &            TR_composite=.true., goodqn=goodqn, lin=ANTILINEAR)

    if (me%nblocks .eq. 0) return

    params%st     = me%st
    params%mu     = mu
    call me%fill_blocks(Jm_t_fill, params)
  end subroutine Jm_tcomposite_build
  !----------------------------------------------------------------------------
  subroutine Jm_t_fill(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! block_filler callback of the full T-broken composite: one t-kernel
    !  invocation per stored pair of the sector-diagonal block.
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: si, sj, m, n, r, c, gi, gj
    real(KIND=dp) :: psi_i(mv, 4)
    real(KIND=dp) :: psi_j(mv, 4)
    real(KIND=dp) :: derpsi_j(mv, 3, 4)

    select type (params)
    type is (Jm_params)
      si = params%st(srow)
      sj = params%st(scol)
      m = params%st(srow + 1) - si
      n = params%st(scol + 1) - sj
      if (m .ne. size(A, 1) .or. n .ne. size(A, 2)) then
        print *, 'Jm_t_fill: params%st inconsistent with the block.'
        call stp('Sector bounds inconsistent in Jm_t_fill.')
      endif

      do c = 1, n
        gj = sj + c - 1
        psi_j = HFPsi(:, :, gj)
        call Gradient_complete_spwf(gj, derpsi_j)
        do r = 1, m
          gi = si + r - 1
          if (gi .eq. gj) then
            psi_i = psi_j
          else
            psi_i = HFPsi(:, :, gi)
          endif
          if (params%mu .eq. AX_X) then
            A(r, c) = angmom_xt_real(psi_i, psi_j, derpsi_j)
          else
            A(r, c) = angmom_yt_imag(psi_i, psi_j, derpsi_j)
          endif
        enddo
      enddo
    end select
  end subroutine Jm_t_fill
  !----------------------------------------------------------------------------
  !----------------------------------------------------------------------------
  subroutine Jm_build(mu, me)
    !---------------------------------------------------------------------------
    ! Construction core of the honest generators: resolve the physical
    !  classes of the 14.1 table, init from the global HFBlocks and
    !  fill through the block_filler callback.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu     : component selector, AX_X / AX_Y / AX_Z
    ! Output:
    !   me     : the built and filled matrix
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    type(Jm_params) :: params
    integer :: word, sty_class

    if (mu .lt. AX_X .or. mu .gt. AX_Z) then
      print *, 'angular_momentum: component selector must be AX_X, AX_Y or',  &
      &         ' AX_Z, got', mu
      call stp('Invalid component in the angular-momentum generators.')
    endif

    ! The honest trio's own physical classes (the 14.1 table).
    word      = 1
    sty_class = STY_EVEN
    if (mu .eq. AX_Y) sty_class = STY_ODD
    if (mu .eq. AX_Z) word = 0
    call me%init(HFBlocks_global, word, HERMITIAN, sty_class,                  &
    &            TAU_ANGFAM, goodqn=goodqn)

    ! Symmetry-forbidden objects (or an empty basis) store zero matrices
    !  through their empty block lists: nothing left to do.
    if (me%nblocks .eq. 0) return

    params%st     = me%st
    params%mu     = mu
    call me%fill_blocks(Jm_fill_block, params)
  end subroutine Jm_build
  !----------------------------------------------------------------------------
  subroutine Jm_composite_build(mu, me)
    !---------------------------------------------------------------------------
    ! Construction core of the TR-folded composite < i | J_mu T | j >
    !  (design 2d): an ordinary classifiable matrix over the stored
    !  basis - word IEOR of the honest one, hence signature-diagonal
    !  blocks, antilinear-hermitian by the fermionic-T theorem (kind =
    !  herm, symmetric storage as the mirror oracle measures), sty
    !  carried over from the honest operator, the family tau. Fill: the
    !  accessor's stored-row / image-column block (s, IEOR(s,1)) per
    !  populated sector s - the fold packaging, measured identical
    !  to the t-kernel twins.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu     : component selector, AX_X / AX_Y (the composite of J_z is
    !            structurally zero and never requested)
    ! Output:
    !   me     : the built and filled composite
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    type(Jm_params) :: params
    integer :: sty_class

    if (mu .lt. AX_X .or. mu .gt. AX_Z) then
      print *, 'angular_momentum: component selector must be AX_X, AX_Y or',  &
      &         ' AX_Z, got', mu
      call stp('Invalid component in the angular-momentum generators.')
    endif

    sty_class = STY_EVEN
    if (mu .eq. AX_Y) sty_class = STY_ODD
    call me%init(HFBlocks_global, 0, HERMITIAN, sty_class, TAU_ANGFAM,          &
    &            TR_composite=.true., goodqn=goodqn, lin=ANTILINEAR)

    if (me%nblocks .eq. 0) return

    params%st     = me%st
    params%mu     = mu
    call me%fill_blocks(Jm_composite_fill, params)
  end subroutine Jm_composite_build
  !----------------------------------------------------------------------------
  subroutine Jm_composite_fill(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! block_filler callback of the composite: one signature-diagonal
    !  block, served by the accessor as the stored-row / image-column
    !  block (srow, IEOR(srow,1)) of the complete doubled-basis matrix.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   srow, scol : sector words 0..7 of the block as handed by fill_blocks
    !   params     : type(Jm_params): sector bounds + object selector
    ! Output:
    !   A          : the block storage, overwritten entirely
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    real(KIND=dp), allocatable :: B(:, :)

    select type (params)
    type is (Jm_params)
      if (srow .ne. scol) then
        print *, 'Jm_composite_fill: the composite is signature-diagonal,',   &
        &        ' got sectors', srow, scol
        call stp('Unexpected off-diagonal block in the composite fill.')
      endif
      call get_J_block(params%mu, srow, ieor(srow, 1), B)
      if (.not. allocated(B)) then
        A = 0.0d0
        return
      endif
      if (size(B, 1) .ne. size(A, 1) .or. size(B, 2) .ne. size(A, 2)) then
        print *, 'Jm_composite_fill: accessor block is', size(B, 1), 'x',      &
        &        size(B, 2), 'but the storage is', size(A, 1), 'x', size(A, 2)
        call stp('Block shape inconsistent in the composite fill.')
      endif
      A = B
      deallocate (B)
    end select
  end subroutine Jm_composite_fill
  !----------------------------------------------------------------------------
  subroutine Jm_fill_block(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! block_filler callback of the generators: overwrite one stored block
    !  with the matrix elements of the selected object, one angmom kernel
    !  invocation per stored pair - the verbatim arithmetic of the legacy
    !  loops of calcJ2andBelyaev_HFB.
    !
    ! The block spans the global row range st(srow) : st(srow+1)-1 and the
    !  global column range st(scol) : st(scol+1)-1 of the HF basis. Every
    !  element of the dense rectangle is computed from its own pair of
    !  spinors: A(r, c) = kernel(psi_i, psi_j, derpsi_j) with i the global
    !  row index and j the global column index.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   srow, scol : sector words 0..7 of the block as handed by fill_blocks
    !   params     : type(Jm_params): sector bounds + object selector
    ! Output:
    !   A          : the block storage, overwritten entirely
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: si, sj, m, n, r, c, gi, gj
    real(KIND=dp) :: psi_i(mv, 4)
    real(KIND=dp) :: psi_j(mv, 4)
    real(KIND=dp) :: derpsi_j(mv, 3, 4)

    select type (params)
    type is (Jm_params)

      ! Global index ranges of the block's sectors, cross-checked against
      !  the shape of the storage handed over.
      si = params%st(srow)
      sj = params%st(scol)
      m = params%st(srow + 1) - si
      n = params%st(scol + 1) - sj
      if (m .ne. size(A, 1) .or. n .ne. size(A, 2)) then
        print *, 'Jm_fill_block: params%st inconsistent with the block.'
        call stp('Sector bounds inconsistent in Jm_fill_block.')
      endif

      do c = 1, n
        gj = sj + c - 1
        psi_j = HFPsi(:, :, gj)
        call Gradient_complete_spwf(gj, derpsi_j)
        do r = 1, m
          gi = si + r - 1
          if (gi .eq. gj) then
            psi_i = psi_j
          else
            psi_i = HFPsi(:, :, gi)
          endif
          A(r, c) = Jm_element(params%mu, psi_i, psi_j, derpsi_j)
        enddo
      enddo

    end select
  end subroutine Jm_fill_block
  !----------------------------------------------------------------------------
  function Jm_element(mu, psi_i, psi_j, derpsi_j) result(val)
    !---------------------------------------------------------------------------
    ! The matrix element < i | J_mu | j > of the honest operator: one
    !  dispatch to the angmom kernel of the right component and half -
    !  the verbatim kernel arithmetic, no reimplementation.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu       : component selector
    !   psi_i    : the row spinor  (mv, 4)
    !   psi_j    : the column spinor (mv, 4)
    !   derpsi_j : the complete gradient of the column spinor (mv, 3, 4)
    ! Result:
    !   val      : the matrix element
    !---------------------------------------------------------------------------
    integer, intent(in)  :: mu
    real(KIND=dp), intent(in) :: psi_i(:, :), psi_j(:, :), derpsi_j(:, :, :)
    real(KIND=dp)        :: val

    select case (mu)
    case (AX_X)
      val = angmom_x_real(psi_i, psi_j, derpsi_j)
    case (AX_Y)
      val = angmom_y_imag(psi_i, psi_j, derpsi_j)
    case (AX_Z)
      val = angmom_z_real(psi_i, psi_j, derpsi_j)
    case default
      print *, 'Jm_element: component must be AX_X, AX_Y or AX_Z.'
      call stp('Invalid component for the honest object.')
      val = 0.0d0
    end select
  end function Jm_element
  !----------------------------------------------------------------------------
  subroutine get_J_block(mu, srow, scol, A)
    !---------------------------------------------------------------------------
    ! The 15.8 retrieval contract in the J shape (design 14.3 amendment,
    !  15.9 row 2): serve any block (srow, scol) of the COMPLETE
    !  doubled-basis matrix of J_mu on demand - stored blocks from the
    !  honest generator, image-involving blocks materialised, without
    !  any object ever storing them.
    !
    ! Sector classification follows the global block counts: a populated
    !  sector holds stored states; an EMPTY sector whose T-partner
    !  IEOR(s,1) is populated holds the time-reversal images of those
    !  partner states, one image in the same order as its stored original
    !  (the stored-k <-> image-k correspondence). The block is served by
    !  the cheapest valid mechanism (design 15.8):
    !    1. both sectors stored: the honest generator's own block - a
    !       zero rectangle when the word does not pair the two sectors,
    !       filled by the generator's per-pair kernel loop directly.
    !    2. both sectors image: J_z is signature-conserving, its
    !       image-image block is A = TAU_ANGFAM * the stored counterpart
    !       block, by <Tu|O|Tv> = tau * conj(<u|O|v>) and the real
    !       single-half storage - the both-ways check of the unit arm
    !       verifies this relation against a direct honest computation
    !       before this path may serve. The signature-flipping J_x/J_y
    !       have structurally zero image-image blocks - both images
    !       carry the same z-signature, which the operator flips.
    !    3. one sector stored, one image: the honest per-pair kernels
    !       with the materialised T-image on the image side - TimeReverse
    !       is spinor-pointwise and commutes with the gradient, so the
    !       image's derivative is the reversal of the stored original's.
    !       The stored-x-image blocks ARE the fold content the retired
    !  Jt entry used to serve, packaged by the stored-k <->
    !  image-k correspondence.
    !  A block pairing two sectors that are neither stored nor image is
    !  structurally empty: A is returned unallocated.
    !  The word gate uses the EFFECTIVE masked word, init's iand rule
    !  (design 2c): parity grading bits the build has merged act
    !  diagonally also here; Rz is good in every build, so the doubled
    !  basis stays signature-graded everywhere.
    !
    !  Only $TR-marked call sites may request image-involving blocks (the
    !  caller-gates-scenarios rule): image sectors carry the T-images of
    !  the stored states exactly while the build conserves time reversal.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu        : component selector, AX_X / AX_Y / AX_Z
    !   srow, scol : sector words 0..7, rows / columns of the block
    ! Output:
    !   A         : the block, (n_row, n_col) allocated and filled; zero
    !               when the word does not pair the sectors; unallocated
    !               when the pairing is structurally empty
    !---------------------------------------------------------------------------
    integer, intent(in)          :: mu
    integer, intent(in)          :: srow, scol
    real(KIND=dp), allocatable, intent(out) :: A(:, :)

    integer :: word, word_eff, nrow, ncol, r, c, gi, gj, k
    integer :: rrow, rcol
    logical :: row_img, col_img
    real(KIND=dp) :: psi_i(mv, 4)
    real(KIND=dp) :: psi_j(mv, 4)
    real(KIND=dp) :: derpsi_j(mv, 3, 4)
    type(Jm_params) :: params
    real(KIND=dp), allocatable :: S(:, :)

    ! Sizes: an image sector counts its stored partner's states; a sector
    !  that is neither stored nor an image is structurally empty.
    nrow = sector_count(srow)
    ncol = sector_count(scol)
    if (nrow .eq. 0 .or. ncol .eq. 0) then
      if (allocated(A)) deallocate (A)
      return
    endif

    row_img = (.not. sector_stored(srow))
    col_img = (.not. sector_stored(scol))

    word = 1
    if (mu .eq. AX_Z) word = 0
    word_eff = iand(word, iand(goodqn, 7))
    if (ieor(srow, scol) .ne. word_eff) then
      allocate (A(nrow, ncol))
      A = 0.0d0
      return
    endif

    ! The stored-stored blocks are served through the generator's own
    !  fill callback, keyed on the global sector bounds.
    params%mu = mu
    params%st(0) = 1
    do k = 0, 7
      params%st(k + 1) = params%st(k) + HFBlocks_global(k + 1)
    enddo

    if ((.not. row_img) .and. (.not. col_img)) then
      ! 1. Stored-stored: the honest generator's own block.
      allocate (A(nrow, ncol))
      call Jm_fill_block(srow, scol, A, params)
      return
    endif

    if (row_img .and. col_img) then
      ! 2. Image-image: zero for the signature-flipping components; the
      !    tau sign flip of the stored counterpart for J_z.
      if (mu .eq. AX_Z) then
        rrow = ieor(srow, 1)
        rcol = ieor(scol, 1)
        allocate (A(nrow, ncol))
        allocate (S(nrow, ncol))
        call Jm_fill_block(rrow, rcol, S, params)
        A = TAU_ANGFAM * S
        deallocate (S)
      else
        allocate (A(nrow, ncol))
        A = 0.0d0
      endif
      return
    endif

    ! 3. One stored sector, one image sector: honest per-pair kernels with
    !    the T-image materialised on the image side.
    allocate (A(nrow, ncol))
    do c = 1, ncol
      gj = sector_image_index(scol, c)
      psi_j = HFPsi(:, :, gj)
      call Gradient_complete_spwf(gj, derpsi_j)
      if (col_img) then
        psi_j = TimeReverse(psi_j)
        do k = 1, 3
          derpsi_j(:, k, :) = TimeReverse(derpsi_j(:, k, :))
        enddo
      endif
      do r = 1, nrow
        gi = sector_image_index(srow, r)
        psi_i = HFPsi(:, :, gi)
        if (row_img) psi_i = TimeReverse(psi_i)
        A(r, c) = Jm_element(mu, psi_i, psi_j, derpsi_j)
      enddo
    enddo
  end subroutine get_J_block
  !----------------------------------------------------------------------------
  !----------------------------------------------------------------------------
  !
  ! The SPIN family (design 14.6): the honest trio S_x/S_y/S_z and the
  !  TR-folded composites, the exact structural mirror of the J family -
  !  same symmetry words (x/y flip the z-signature, z conserves it),
  !  Hermitian, parity- and isospin-even, tau = -1 (T S T^-1 = -S) - with
  !  the spin kernels of wavefunctions.f90 the per-pair value source and
  !  no gradients anywhere (the spin operators are algebraic in the
  !  spinor components). The kind signs are pinned by the unit arm's
  !  mirror oracle, exactly like the J family's - never assumed.
  !
  !----------------------------------------------------------------------------
  subroutine Smu_honest_matrix(mu, me)
    !---------------------------------------------------------------------------
    ! Stored half of the matrix elements of the honest S_mu, the spin
    !  analogue of Jmu_honest_matrix: Re for x/z (STY_EVEN), Im for y
    !  (STY_ODD), all Hermitian. Words: 1 for x/y, 0 for z.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu : component selector, AX_X / AX_Y / AX_Z
    ! Output:
    !   me : the stored half of the matrix elements (dimensionless)
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    call Sm_build(mu, me)
  end subroutine Smu_honest_matrix
  !----------------------------------------------------------------------------
  subroutine Smu_spme_matrix(mu, me)
    !---------------------------------------------------------------------------
    ! The scenario-blind spin request (D-8): the honest word-1 generators
    !  while T is broken, the TR-folded composite per stored sector while
    !  T is conserved, S_z honest in every build.
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    if (mu .eq. AX_Z .or. .not. btest(goodqn, 4)) then
      call Sm_build(mu, me)
    else
      call Sm_composite_build(mu, me)
    endif
  end subroutine Smu_spme_matrix
  !----------------------------------------------------------------------------
  subroutine Sm_build(mu, me)
    !---------------------------------------------------------------------------
    ! Construction core of the honest spin generators: the J family's
    !  classes (the 14.1 table's structural mirror), init from the global
    !  HFBlocks and fill through the block_filler callback.
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    type(Jm_params) :: params
    integer :: word

    if (mu .lt. AX_X .or. mu .gt. AX_Z) then
      print *, 'angular_momentum: component selector must be AX_X, AX_Y or',  &
      &         ' AX_Z, got', mu
      call stp('Invalid component in the spin generators.')
    endif

    word = 1
    if (mu .eq. AX_Z) word = 0
    call me%init(HFBlocks_global, word, HERMITIAN, Jm_sty_of(mu),               &
    &            TAU_ANGFAM, goodqn=goodqn)

    if (me%nblocks .eq. 0) return

    params%st     = me%st
    params%mu     = mu
    call me%fill_blocks(Sm_fill_block, params)
  end subroutine Sm_build
  !----------------------------------------------------------------------------
  subroutine Sm_fill_block(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! block_filler callback of the honest spin generators: one spin kernel
    !  invocation per stored pair - no gradients, the operators are
    !  algebraic in the spinor components.
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: si, sj, m, n, r, c, gi, gj
    real(KIND=dp) :: psi_i(mv, 4)
    real(KIND=dp) :: psi_j(mv, 4)

    select type (params)
    type is (Jm_params)
      si = params%st(srow)
      sj = params%st(scol)
      m = params%st(srow + 1) - si
      n = params%st(scol + 1) - sj
      if (m .ne. size(A, 1) .or. n .ne. size(A, 2)) then
        print *, 'Sm_fill_block: params%st inconsistent with the block.'
        call stp('Sector bounds inconsistent in Sm_fill_block.')
      endif

      do c = 1, n
        gj = sj + c - 1
        psi_j = HFPsi(:, :, gj)
        do r = 1, m
          gi = si + r - 1
          if (gi .eq. gj) then
            psi_i = psi_j
          else
            psi_i = HFPsi(:, :, gi)
          endif
          A(r, c) = Sm_element(params%mu, psi_i, psi_j)
        enddo
      enddo
    end select
  end subroutine Sm_fill_block
  !----------------------------------------------------------------------------
  function Sm_element(mu, psi_i, psi_j) result(val)
    !---------------------------------------------------------------------------
    ! The matrix element < i | S_mu | j > of the honest operator: one
    !  dispatch to the spin kernel of the right component and half.
    !---------------------------------------------------------------------------
    integer, intent(in)  :: mu
    real(KIND=dp), intent(in) :: psi_i(:, :), psi_j(:, :)
    real(KIND=dp)        :: val

    select case (mu)
    case (AX_X)
      val = spin_x_real(psi_i, psi_j)
    case (AX_Y)
      val = spin_y_imag(psi_i, psi_j)
    case (AX_Z)
      val = spin_z_real(psi_i, psi_j)
    case default
      print *, 'Sm_element: component must be AX_X, AX_Y or AX_Z.'
      call stp('Invalid component for the honest spin object.')
      val = 0.0d0
    end select
  end function Sm_element
  !----------------------------------------------------------------------------
  subroutine Sm_composite_build(mu, me)
    !---------------------------------------------------------------------------
    ! Construction core of the full TR composite < i | S_mu T | j >: the
    !  word-0 antilinear object of design 2d. While T is conserved the
    !  fold blocks are served by get_S_block (the honest kernels on the
    !  materialised T-images); while T is broken the t-kernels run
    !  directly on the stored pairs - the route split lives here, so
    !  S_spwf_properties needs no scenario branch.
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    type(Jm_params) :: params

    call me%init(HFBlocks_global, 0, HERMITIAN, Jm_sty_of(mu), TAU_ANGFAM,       &
    &            TR_composite=.true., goodqn=goodqn, lin=ANTILINEAR)

    if (me%nblocks .eq. 0) return

    params%st     = me%st
    params%mu     = mu
    if (btest(goodqn, 4)) then
      call me%fill_blocks(Sm_composite_fill, params)
    else
      call me%fill_blocks(Sm_t_fill, params)
    endif
  end subroutine Sm_composite_build
  !----------------------------------------------------------------------------
  subroutine Sm_composite_fill(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! block_filler callback of the T-conserved composite: the
    !  stored-row / image-column fold, served by get_S_block.
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    real(KIND=dp), allocatable :: B(:, :)

    select type (params)
    type is (Jm_params)
      if (srow .ne. scol) then
        print *, 'Sm_composite_fill: the composite is signature-diagonal,',   &
        &        ' got sectors', srow, scol
        call stp('Unexpected off-diagonal block in the spin composite fill.')
      endif
      call get_S_block(params%mu, srow, ieor(srow, 1), B)
      if (.not. allocated(B)) then
        A = 0.0d0
        return
      endif
      if (size(B, 1) .ne. size(A, 1) .or. size(B, 2) .ne. size(A, 2)) then
        print *, 'Sm_composite_fill: accessor block is', size(B, 1), 'x',      &
        &        size(B, 2), 'but the storage is', size(A, 1), 'x', size(A, 2)
        call stp('Block shape inconsistent in the spin composite fill.')
      endif
      A = B
      deallocate (B)
    end select
  end subroutine Sm_composite_fill
  !----------------------------------------------------------------------------
  subroutine Sm_t_fill(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! block_filler callback of the T-broken composite: one t-kernel
    !  invocation per stored pair, the sign tables carrying the T-fold.
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: si, sj, m, n, r, c, gi, gj
    real(KIND=dp) :: psi_i(mv, 4)
    real(KIND=dp) :: psi_j(mv, 4)

    select type (params)
    type is (Jm_params)
      si = params%st(srow)
      sj = params%st(scol)
      m = params%st(srow + 1) - si
      n = params%st(scol + 1) - sj
      if (m .ne. size(A, 1) .or. n .ne. size(A, 2)) then
        print *, 'Sm_t_fill: params%st inconsistent with the block.'
        call stp('Sector bounds inconsistent in Sm_t_fill.')
      endif

      do c = 1, n
        gj = sj + c - 1
        psi_j = HFPsi(:, :, gj)
        do r = 1, m
          gi = si + r - 1
          if (gi .eq. gj) then
            psi_i = psi_j
          else
            psi_i = HFPsi(:, :, gi)
          endif
          if (params%mu .eq. AX_X) then
            A(r, c) = spin_xt_real(psi_i, psi_j)
          else
            A(r, c) = spin_yt_imag(psi_i, psi_j)
          endif
        enddo
      enddo
    end select
  end subroutine Sm_t_fill
  !----------------------------------------------------------------------------
  subroutine get_S_block(mu, srow, scol, A)
    !---------------------------------------------------------------------------
    ! The retrieval contract in the spin shape: any block (srow, scol) of
    !  the complete doubled-basis matrix of S_mu on demand - the J
    !  accessor's structure with the spin kernels and no gradients
    !  anywhere (T is spinor-pointwise). Stored-stored: the honest
    !  generator's own fill. Image-involving: the honest kernels with
    !  the materialised T-image on the image side; S_z image-image
    !  blocks by the tau sign flip of the stored counterpart,
    !  S_x/S_y structurally zero (both images share the z-signature,
    !  which the operator flips).
    !---------------------------------------------------------------------------
    integer, intent(in)          :: mu
    integer, intent(in)          :: srow, scol
    real(KIND=dp), allocatable, intent(out) :: A(:, :)

    integer :: word, word_eff, nrow, ncol, r, c, k, gi, gj
    integer :: rrow, rcol
    logical :: row_img, col_img
    real(KIND=dp) :: psi_i(mv, 4)
    real(KIND=dp) :: psi_j(mv, 4)
    type(Jm_params) :: params
    real(KIND=dp), allocatable :: S(:, :)

    nrow = sector_count(srow)
    ncol = sector_count(scol)
    if (nrow .eq. 0 .or. ncol .eq. 0) then
      if (allocated(A)) deallocate (A)
      return
    endif

    row_img = (.not. sector_stored(srow))
    col_img = (.not. sector_stored(scol))

    word = 1
    if (mu .eq. AX_Z) word = 0
    word_eff = iand(word, iand(goodqn, 7))
    if (ieor(srow, scol) .ne. word_eff) then
      allocate (A(nrow, ncol))
      A = 0.0d0
      return
    endif

    params%mu = mu
    params%st(0) = 1
    do k = 0, 7
      params%st(k + 1) = params%st(k) + HFBlocks_global(k + 1)
    enddo

    if ((.not. row_img) .and. (.not. col_img)) then
      allocate (A(nrow, ncol))
      call Sm_fill_block(srow, scol, A, params)
      return
    endif

    if (row_img .and. col_img) then
      if (mu .eq. AX_Z) then
        rrow = ieor(srow, 1)
        rcol = ieor(scol, 1)
        allocate (A(nrow, ncol))
        allocate (S(nrow, ncol))
        call Sm_fill_block(rrow, rcol, S, params)
        A = TAU_ANGFAM * S
        deallocate (S)
      else
        allocate (A(nrow, ncol))
        A = 0.0d0
      endif
      return
    endif

    allocate (A(nrow, ncol))
    do c = 1, ncol
      gj = sector_image_index(scol, c)
      psi_j = HFPsi(:, :, gj)
      if (col_img) psi_j = TimeReverse(psi_j)
      do r = 1, nrow
        gi = sector_image_index(srow, r)
        psi_i = HFPsi(:, :, gi)
        if (row_img) psi_i = TimeReverse(psi_i)
        A(r, c) = Sm_element(mu, psi_i, psi_j)
      enddo
    enddo
  end subroutine get_S_block
  !----------------------------------------------------------------------------
  subroutine Smu_spme_diagonal(mu, me)
    !---------------------------------------------------------------------------
    ! The spin diagonals only, in the packaging of the spwf property
    !  tables: the T-folded composite diagonal for the flipping
    !  components (Re <i|S_x T|i>, Im <i|S_y T|i>) in every build, honest
    !  S_z for the conserving one - the J diagonal producer's mirror,
    !  one kernel invocation per state.
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    type(block_matrix), intent(out) :: me

    if (mu .lt. AX_X .or. mu .gt. AX_Z) then
      print *, 'angular_momentum: component selector must be AX_X, AX_Y or',  &
      &         ' AX_Z, got', mu
      call stp('Invalid component in the spin generators.')
    endif

    if (mu .eq. AX_Z) then
      call Jm_diag_init(me, 0, STY_EVEN, .false.)
      if (me%nblocks .gt. 0)                                                &
      & call me%fill_blocks(Sm_diag_z_fill, Jm_diag_params(me, mu))
    elseif (btest(goodqn, 4)) then
      call Jm_diag_init(me, 0, Jm_sty_of(mu), .true.)
      if (me%nblocks .gt. 0)                                                &
      & call me%fill_blocks(Sm_diag_fold_fill, Jm_diag_params(me, mu))
    else
      call Jm_diag_init(me, 0, Jm_sty_of(mu), .true.)
      if (me%nblocks .gt. 0)                                                &
      & call me%fill_blocks(Sm_diag_t_fill, Jm_diag_params(me, mu))
    endif
  end subroutine Smu_spme_diagonal
  !----------------------------------------------------------------------------
  subroutine Sm_diag_z_fill(srow, scol, A, params)
    ! Diagonal filler of the honest S_z: < k | S_z | k > on the stored
    !  spinor, no gradient.
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: k, g

    select type (params)
    type is (Jm_params)
      call Jm_diag_check(srow, scol, A, params)
      A = 0.0d0
      do k = 1, size(A, 2)
        g = params%st(scol) + k - 1
        A(k, k) = spin_z_real(HFPsi(:, :, g), HFPsi(:, :, g))
      enddo
    end select
  end subroutine Sm_diag_z_fill
  !----------------------------------------------------------------------------
  subroutine Sm_diag_fold_fill(srow, scol, A, params)
    ! Diagonal filler of the T-conserved spin composite: the honest
    !  kernel on the state's own materialised T-image - asserted against
    !  the t-kernel arithmetic by the unit arm.
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: k, g

    select type (params)
    type is (Jm_params)
      call Jm_diag_check(srow, scol, A, params)
      A = 0.0d0
      do k = 1, size(A, 2)
        g = params%st(scol) + k - 1
        A(k, k) = Sm_element(params%mu, HFPsi(:, :, g),                       &
        &                    TimeReverse(HFPsi(:, :, g)))
      enddo
    end select
  end subroutine Sm_diag_fold_fill
  !----------------------------------------------------------------------------
  subroutine Sm_diag_t_fill(srow, scol, A, params)
    ! Diagonal filler of the T-broken spin composite: the t-kernels
    !  directly on the stored state.
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: k, g

    select type (params)
    type is (Jm_params)
      call Jm_diag_check(srow, scol, A, params)
      A = 0.0d0
      do k = 1, size(A, 2)
        g = params%st(scol) + k - 1
        if (params%mu .eq. AX_X) then
          A(k, k) = spin_xt_real(HFPsi(:, :, g), HFPsi(:, :, g))
        else
          A(k, k) = spin_yt_imag(HFPsi(:, :, g), HFPsi(:, :, g))
        endif
      enddo
    end select
  end subroutine Sm_diag_t_fill
  !----------------------------------------------------------------------------
  subroutine S_spwf_properties(spin, STR, STI, R)
    !---------------------------------------------------------------------------
    ! The spwf property tables service in the spin shape, the mirror of
    !  J_spwf_properties: fill spin(3,:) = <i|S_z|i>, STR(1,:) = Re
    !  <i|S_x T|i>, STI(2,:) = Im <i|S_y T|i> - all other entries left
    !  untouched. Without R the stored-basis diagonal_only packaging;
    !  with R the full word-0 objects rotated into the R frame first.
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(inout)   :: spin(:, :), STR(:, :), STI(:, :)
    type(sym_rotation), intent(in), optional :: R

    integer :: mu, g
    type(block_matrix) :: M

    do mu = AX_X, AX_Z
      if (present(R)) then
        if (mu .eq. AX_Z) then
          call Sm_build(AX_Z, M)
        else
          call Sm_composite_build(mu, M)
        endif
        call M%rotate(R)
      else
        call Smu_spme_diagonal(mu, M)
      endif
      do g = 1, nwt
        select case (mu)
        case (AX_X)
          STR(1, g) = M%diag(g)
        case (AX_Y)
          STI(2, g) = M%diag(g)
        case (AX_Z)
          spin(3, g) = M%diag(g)
        end select
      enddo
    enddo
  end subroutine S_spwf_properties

  !----------------------------------------------------------------------------
  subroutine J_canonical_cut(jx, jy, jz, jx_cut, jy_cut, jz_cut, cutw,      &
  &                          dress, transfo, cantransfo)
    !---------------------------------------------------------------------------
    ! The pairing-cutoff-dressed canonical-basis J matrices (design 6a,
    !  the legs deferred from the step-22 consumer migration): rebuild
    !  the scenario-blind trio, carry it through the HF-diagonal frame
    !  when the stored basis is not the HF basis, dress the stored
    !  elements with the one-body cutoff weights cutw, rotate back,
    !  then rotate per Kramers pair into the canonical basis - and hand
    !  out the partner-reconstructed dense expansions. The class
    !  packaging stays with the producer (D-8); the caller owns only
    !  its cutoff physics, through the weight callback and the dress
    !  switch. Serial semantics like the generators.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   cutw      : one-body cutoff weight per global index, in the
    !               HF-diagonal frame
    !   dress     : .true. applies the cutoff; .false. serves the
    !               undressed matrices
    !   transfo   : the HF-diagonal transformation (HFtransfo)
    !   cantransfo : the canonical-basis transformation
    ! Output:
    !   jx, jy, jz : (nwt, nwt) the matrices in the STORED basis, the
    !               cutoff dressing baked in - the J20/J11 qp images
    !               consume exactly these (the legacy legs dressed the
    !               dense arrays in place for that purpose)
    !   jx_cut, jy_cut, jz_cut : (nwt, nwt) the same matrices rotated
    !               into the canonical basis
    !---------------------------------------------------------------------------
    procedure(Jm_cut_weight)          :: cutw
    logical, intent(in)               :: dress
    real(KIND=dp), intent(in)          :: transfo(:, :), cantransfo(:, :)
    real(KIND=dp), intent(out)         :: jx(:, :), jy(:, :), jz(:, :)
    real(KIND=dp), intent(out)         :: jx_cut(:, :), jy_cut(:, :)
    real(KIND=dp), intent(out)         :: jz_cut(:, :)

    type(block_matrix) :: Mx, My, Mz
    type(sym_rotation) :: Rpair
    integer :: B
    logical :: populated(8)

    call Jmu_spme_matrix(AX_X, Mx)
    call Jmu_spme_matrix(AX_Y, My)
    call Jmu_spme_matrix(AX_Z, Mz)

    populated(1:8) = HFBlocks_global(1:8) > 0

    if (dress) then
      if (.not. diagsphamil) then
        ! To the HF-diagonal frame: the cutoff is only meaningful there.
        do B = 1, 8, 2
          if (.not. (populated(B) .or. populated(B + 1))) cycle
          call Rpair%init_pair(HFBlocks_global, B - 1, transfo)
          call Mx%rotate(Rpair)
          call My%rotate(Rpair)
          call Mz%rotate(Rpair)
        enddo
      endif

      call Jm_dress(Mx, cutw)
      call Jm_dress(My, cutw)
      call Jm_dress(Mz, cutw)

      if (.not. diagsphamil) then
        ! Back to the stored basis.
        do B = 1, 8, 2
          if (.not. (populated(B) .or. populated(B + 1))) cycle
          call Rpair%init_pair(HFBlocks_global, B - 1, transpose(transfo))
          call Mx%rotate(Rpair)
          call My%rotate(Rpair)
          call Mz%rotate(Rpair)
        enddo
      endif
    endif

    ! The dressed stored-basis expansions: what the legacy legs left in
    !  the dense jx/jy/jz after the round trip, the J20/J11 qp images'
    !  input.
    jx = Mx%dense()
    jy = My%dense()
    jz = Mz%dense()

    ! The canonical basis, per Kramers pair (design 6a): the pair shape
    !  is deliberate, the seed of the pair-mixing successor.
    do B = 1, 8, 2
      if (.not. (populated(B) .or. populated(B + 1))) cycle
      call Rpair%init_pair(HFBlocks_global, B - 1, cantransfo)
      call Mx%rotate(Rpair)
      call My%rotate(Rpair)
      call Mz%rotate(Rpair)
    enddo

    jx_cut = Mx%dense()
    jy_cut = My%dense()
    jz_cut = Mz%dense()
  end subroutine J_canonical_cut
  !----------------------------------------------------------------------------
  subroutine Jm_dress(M, cutw)
    !---------------------------------------------------------------------------
    ! Dress one object's stored blocks with the one-body cutoff weights:
    !  every element A(i, j) picks up the factor cutw(i) * cutw(j). The
    !  dressing is symmetric in (i, j), so the partner reconstruction of
    !  the dense expansion carries it consistently - the dressed object
    !  is the dressed operator.
    !---------------------------------------------------------------------------
    class(block_matrix), intent(inout) :: M
    procedure(Jm_cut_weight)           :: cutw

    integer :: b, r, c

    do b = 1, M%nblocks
      if (.not. allocated(M%blocks(b)%A)) cycle
      do c = 1, size(M%blocks(b)%A, 2)
        do r = 1, size(M%blocks(b)%A, 1)
          M%blocks(b)%A(r, c) = M%blocks(b)%A(r, c)                          &
          &   * cutw(M%blocks(b)%is + r - 1) * cutw(M%blocks(b)%js + c - 1)
        enddo
      enddo
    enddo
  end subroutine Jm_dress

end module angular_momentum

!===============================================================================
!     __  __  ___   ____ ____
!    |  \/  |/ _ \ / ___/ ___|__ _
!    | |\/| | | | | |   | |   / _` |
!    | |  | | |_| | |___| |__| (_| |
!    |_|  |_|\___/ \____|____|\__,_|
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
module linear_momentum
  !==============================================================================
  ! Machinery for the matrix representation of the derivative operators
  !
  !              \nabla_x, \nabla_y, \nabla_z
  !
  ! which, when multiplied by i, are equal to the momentum operators.
  !
  ! Properties:
  !    - All nabla operators are linear and hermitian
  !    - All nabla are time-even, parity-odd and isospin-even
  !    - nabla_x and nabla_z are STy-even;  nabla_y is STy-odd
  !
  ! Attention: multiplying by i means that the MOMENTUM operators
  !    - Remain linear, hermitian, parity-odd and isospin-even
  !    - Become time-odd and switch STy-character
  !
  ! Notes
  !  - this module is free of Hephaestos-$ markers deliberately.
  !     the block_matrix object carries all symmetry information
  !==============================================================================
  use compilation,       only: dp
  use geninfo
  use wavefunctions,     only: HFPsi
  use wavefunctions,     only: Basis_spinor_spwf, Derive_basis_spwf
  use wavefunctions,     only: TimeReverse
  use wavefunctions,     only: HFBlocks_global
  use wavefunctions,     only: sector_stored, sector_count, sector_image_index
  use block_matrix_module, only: block_matrix, block_filler
  use block_matrix_module, only: HERMITIAN, ANTIHERMITIAN, ANTILINEAR
  use block_matrix_module, only: STY_EVEN, STY_ODD

  implicit none

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Nabla's are time-even
  integer, parameter :: TAU_NABLAFAM = +1

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Component labels of the generators: 1 = x, 2 = y, 3 = z.
  integer, parameter :: AX_X = 1
  integer, parameter :: AX_Y = 2
  integer, parameter :: AX_Z = 3

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Information that has to be handed to fill a block of the block_matrix
  type :: Nabla_params
    integer :: st(0:8)     ! sector bounds of the matrix under construction
    integer :: mu           ! component: AX_X / AX_Y / AX_Z
    logical :: folded       ! .true.: the \nabla_mu.T composite
    integer :: basis        ! 1 = 'HF', 2 = 'CAN', 3 = 'DEN'
  end type Nabla_params

  private
  public :: AX_X, AX_Y, AX_Z
  public :: TAU_NABLAFAM
  public :: Nabla_params
  public :: Nabla_spme_matrix
  public :: Nabla_half_bm
  public :: Nabla_half_fm
  public :: NablaT_half_fm
  public :: get_nabla_block

contains

  !----------------------------------------------------------------------------
  subroutine Nabla_spme_matrix(mu, spwf_basis, me)
    !---------------------------------------------------------------------------
    ! Build the matrix elements of a \nabla operator between stored spwfs.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu        : component selector, AX_X / AX_Y / AX_Z
    !   spwf_basis: 'HF' / 'CAN' / 'DEN' - the basis of the stored MEs,
    !               case-insensitive; the legacy default 'DEN' is not
    !               assumed here, every caller states its basis.
    ! Output:
    !   me        : the stored half of the matrix elements (fm^-1)
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    character(len=*), intent(in) :: spwf_basis
    type(block_matrix), intent(out) :: me

    call Nabla_build(mu, .false., spwf_basis, me)
  end subroutine Nabla_spme_matrix
  !----------------------------------------------------------------------------
  subroutine NablaT_spme_matrix(mu, spwf_basis, me)
    !---------------------------------------------------------------------------
    ! Build the matrix elements of \nabla.T
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu        : component selector, AX_X / AX_Y
    !   spwf_basis: 'HF' / 'CAN' / 'DEN', see Nabla_spme_matrix
    ! Output:
    !   me        : the stored half of the composite's matrix elements
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    character(len=*), intent(in)  :: spwf_basis
    type(block_matrix), intent(out) :: me

    if (mu .eq. AX_Z) then
      print *, 'NablaT_spme_matrix: no folded twin exists for \nabla_z',        &
      &         ' (word 2),'
      call stp('use Nabla_spme_matrix for \nabla_z.')
    endif

    call Nabla_build(mu, .true., spwf_basis, me)
  end subroutine NablaT_spme_matrix
  !----------------------------------------------------------------------------
  subroutine Nabla_build(mu, folded, spwf_basis, me)
    !---------------------------------------------------------------------------
    ! Shared construction core of the two generators: resolve the word
    !  and classes, init from the global HFBlocks and fill through the
    !  block_filler callback.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu        : component selector, AX_X / AX_Y (/ AX_Z if not folded)
    !   folded    : .true. for the \nabla_mu.T composite
    !   spwf_basis: 'HF' / 'CAN' / 'DEN'
    ! Output:
    !   me        : the built and filled matrix
    !---------------------------------------------------------------------------
    integer, intent(in)           :: mu
    logical, intent(in)           :: folded
    character(len=*), intent(in)  :: spwf_basis
    type(block_matrix), intent(out) :: me

    type(Nabla_params) :: params
    integer :: word, sty_class, ibasis

    if (mu .lt. AX_X .or. mu .gt. AX_Z) then
      print *, 'linear_momentum: component selector must be AX_X, AX_Y or',    &
      &         ' AX_Z, got', mu
      call stp('Invalid component in the gradient generators.')
    endif

    word = 3
    if (mu .eq. AX_Z) word = 2
    if (folded) word = ieor(word, 1)
    sty_class = STY_EVEN
    if (mu .eq. AX_Y) sty_class = STY_ODD

    if (folded) then
      call me%init(HFBlocks_global, word, HERMITIAN, sty_class,                &
      &            TAU_NABLAFAM, TR_composite=.true., goodqn=goodqn,           &
      &            lin=ANTILINEAR)
    else
      call me%init(HFBlocks_global, word, ANTIHERMITIAN, sty_class,            &
      &            TAU_NABLAFAM, goodqn=goodqn)
    endif

    ! Symmetry-forbidden objects (or an empty basis) store zero matrices
    !  through their empty block lists: nothing left to do.
    if (me%nblocks .eq. 0) return

    ibasis = Nabla_basis_code(spwf_basis)
    params%st     = me%st
    params%mu     = mu
    params%folded = folded
    params%basis  = ibasis
    call me%fill_blocks(Nabla_fill_block, params)
  end subroutine Nabla_build
  !----------------------------------------------------------------------------
  integer function Nabla_basis_code(spwf_basis) result(code)
    !---------------------------------------------------------------------------
    ! Map the legacy basis strings of CompNablaMelements onto an integer
    !  selector for the fill machinery - the same bases the wavefunctions
    !  module stores (HFPsi / canpsi / denpsi and their derivatives).
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   spwf_basis : 'HF' / 'CAN' / 'DEN', case-insensitive
    ! Output:
    !   code       : 1 = 'HF', 2 = 'CAN', 3 = 'DEN'
    !---------------------------------------------------------------------------
    character(len=*), intent(in) :: spwf_basis

    select case (to_upper(adjustl(spwf_basis)))
    case ('HF')
      code = 1
    case ('CAN')
      code = 2
    case ('DEN')
      code = 3
    case default
      print *, 'linear_momentum: spwf_basis must be HF, CAN or DEN, got:',      &
      &         spwf_basis
      call stp('Invalid basis in the gradient generators.')
      code = 0
    end select
  end function Nabla_basis_code
  !----------------------------------------------------------------------------
  subroutine Nabla_fill_block(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! Block_filler callback for the nabla operators.
    !
    ! The block spans the global row range st(srow) : st(srow+1)-1 and the
    !  global column range st(scol) : st(scol+1)-1 of the selected basis.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   srow, scol : sector words 0..7 of the block as handed by fill_blocks
    !   params     : type(Nabla_params): sector bounds + object selector
    ! Output:
    !   A          : the block storage, overwritten entirely
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(KIND=dp), intent(out) :: A(:, :)
    class(*), intent(in)  :: params

    integer :: si, sj, m, n, r, c, gi, gj
    real(KIND=dp) :: psi_i(mv, 4)
    real(KIND=dp) :: psi_j(mv, 4)
    real(KIND=dp) :: der_j(mv, 4)

    select type (params)
    type is (Nabla_params)

      ! Global index ranges of the block's sectors, cross-checked against
      !  the shape of the storage handed over.
      si = params%st(srow)
      sj = params%st(scol)
      m = params%st(srow + 1) - si
      n = params%st(scol + 1) - sj
      if (m .ne. size(A, 1) .or. n .ne. size(A, 2)) then
        print *, 'Nabla_fill_block: params%st inconsistent with the block.'
        call stp('Sector bounds inconsistent in Nabla_fill_block.')
      endif

      do c = 1, n
        gj = sj + c - 1
        call Basis_spinor_spwf(gj, params%basis, psi_j)
        call Derive_basis_spwf(gj, params%mu, params%basis, der_j)
        if (params%folded) der_j = TimeReverse(der_j)
        do r = 1, m
          gi = si + r - 1
          if (gi .eq. gj) then
            psi_i = psi_j
          else
            call Basis_spinor_spwf(gi, params%basis, psi_i)
          endif
          A(r, c) = Nabla_element(params%mu, psi_i, der_j)
        enddo
      enddo

    class default
      call stp('Nabla_fill_block: params is not of type Nabla_params.')
    end select
  end subroutine Nabla_fill_block
  !----------------------------------------------------------------------------
  function Nabla_element(mu, psi_i, der_j) result(val)
    !---------------------------------------------------------------------------
    ! One matrix element < i | \nabla_mu | j > for a ket whose \nabla_mu
    !  derivative der_j is already in hand (and possibly time-reversed).
    !
    !       mu = AX_X / AX_Z (Re half):
    !           val = dv * sum_c der_j(:,c) psi_i(:,c)
    !       mu = AX_Y (Im half):
    !           val = dv * ( der_j(:,2) psi_i(:,1) - der_j(:,1) psi_i(:,2)
    !                      - der_j(:,3) psi_i(:,4) + der_j(:,4) psi_i(:,3) )
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu     : component selector
    !   psi_i  : the row spinor (mv, 4)
    !   der_j  : the (possibly T-folded) mu-derivative of the ket (mv, 4)
    ! Result:
    !   val    : the matrix element, the stored half per the STy class
    !---------------------------------------------------------------------------
    integer, intent(in)  :: mu
    real(KIND=dp), intent(in) :: psi_i(:, :), der_j(:, :)
    real(KIND=dp)       :: val
    integer :: k

    val = 0.0d0
    if (mu .eq. AX_Y) then
      do k = 1, mv
        val = val + der_j(k,2) * psi_i(k,1) - der_j(k,1) * psi_i(k,2)          &
        &           - der_j(k,3) * psi_i(k,4) + der_j(k,4) * psi_i(k,3)
      enddo
    else
      do k = 1, mv
        val = val + der_j(k,1) * psi_i(k,1) + der_j(k,2) * psi_i(k,2)          &
        &           + der_j(k,3) * psi_i(k,3) + der_j(k,4) * psi_i(k,4)
      enddo
    endif
    val = dv * val
  end function Nabla_element
  !----------------------------------------------------------------------------
  function Nabla_half_bm(mu, spwf_basis) result(M)
    !---------------------------------------------------------------------------
    ! Block-valued stored half of the selected nabla: the honest generator
    !  in TR-broken builds, the folded pair when T is conserved - the
    !  scenario-blind lane, of which Nabla_half_fm is the dense shape.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu        : component selector, AX_X / AX_Y / AX_Z
    !   spwf_basis: 'HF' / 'CAN' / 'DEN'
    ! Output:
    !   M         : the stored half as a block_matrix
    !---------------------------------------------------------------------------
    integer, intent(in)          :: mu
    character(len=*), intent(in) :: spwf_basis
    type(block_matrix) :: M

    if (mu .eq. AX_Z .or. .not. btest(goodqn, 4)) then
      call Nabla_spme_matrix(mu, spwf_basis, M)
    else
      call NablaT_spme_matrix(mu, spwf_basis, M)
    endif
  end function Nabla_half_bm
  !----------------------------------------------------------------------------
  function Nabla_half_fm(mu, spwf_basis) result(me)
    !---------------------------------------------------------------------------
    ! Dense legacy shape of the stored half of the selected nabla.
    !  To be purged later.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu        : component selector, AX_X / AX_Y / AX_Z
    !   spwf_basis: 'HF' / 'CAN' / 'DEN'
    ! Output:
    !   me        : the dense stored half, real(nwt, nwt)
    !---------------------------------------------------------------------------
    integer, intent(in)          :: mu
    character(len=*), intent(in) :: spwf_basis
    real(KIND=dp), allocatable   :: me(:, :)

    type(block_matrix) :: Mtmp

    Mtmp = Nabla_half_bm(mu, spwf_basis)
    me   = Mtmp%dense()
  end function Nabla_half_fm
  !----------------------------------------------------------------------------
  function NablaT_half_fm(mu, spwf_basis) result(me)
    !---------------------------------------------------------------------------
    !  Dense legacy shape of the stored half of the selected nabla.
    !  To be purged later.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu        : component selector, AX_X / AX_Y
    !   spwf_basis: 'HF' / 'CAN' / 'DEN', see Nabla_spme_matrix
    ! Output:
    !   me        : the dense stored half of the composite
    !---------------------------------------------------------------------------
    integer, intent(in)          :: mu
    character(len=*), intent(in) :: spwf_basis
    real(KIND=dp), allocatable   :: me(:, :)

    type(block_matrix) :: M

    call NablaT_spme_matrix(mu, spwf_basis, M)
    me = M%dense()
  end function NablaT_half_fm
  !----------------------------------------------------------------------------
  subroutine get_nabla_block(mu, srow, scol, spwf_basis, A)
    !---------------------------------------------------------------------------
    ! Serve any block (srow, scol) of the COMPLETE doubled-basis matrix of
    ! \nabla_mu on demand - stored values when all spwfs are actually in memory,
    ! recalculation when some are not explicitly stored when T is conserved.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   mu        : Cartesian direction, AX_X / AX_Y / AX_Z
    !   srow, scol: sector words 0..7, rows / columns of the block
    !   spwf_basis: 'HF' / 'CAN' / 'DEN'
    ! Output:
    !   A         : the block, (n_row, n_col) allocated and filled; zero
    !               when the word does not pair the sectors; unallocated
    !               when the pairing is structurally empty
    !---------------------------------------------------------------------------
    integer, intent(in)          :: mu
    integer, intent(in)          :: srow, scol
    character(len=*), intent(in) :: spwf_basis
    real(KIND=dp), allocatable, intent(out) :: A(:, :)

    integer :: word, nrow, ncol, r, c, gi, gj, basis
    integer :: rrow, rcol
    logical :: row_img, col_img
    real(KIND=dp) :: der(mv, 4)
    real(KIND=dp) :: bra(mv, 4)
    type(block_matrix) :: M
    real(KIND=dp), allocatable :: S(:, :)

    basis = Nabla_basis_code(spwf_basis)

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

    word = 3
    if (mu .eq. AX_Z) word = 2
    word = iand(word, iand(goodqn, 7))
    if (ieor(srow, scol) .ne. word) then
      allocate (A(nrow, ncol))
      A = 0.0d0
      return
    endif

    if ((.not. row_img) .and. (.not. col_img)) then
      ! 1. Stored-stored: the honest generator's own block.
      call Nabla_spme_matrix(mu, spwf_basis, M)
      call Nabla_copy_block(M, srow, scol, A)
      return
    endif

    if (row_img .and. col_img) then
      ! 2. Image-image: zero for the signature-flipping operators; the
      !    tau sign flip of the stored counterpart for \nabla_z.
      if (mu .eq. AX_Z) then
        rrow = ieor(srow, 1)
        rcol = ieor(scol, 1)
        call Nabla_spme_matrix(mu, spwf_basis, M)
        call Nabla_copy_block(M, rrow, rcol, S)
        if (.not. allocated(S)) then
          allocate (A(nrow, ncol))
          A = 0.0d0
          return
        endif
        allocate (A(nrow, ncol))
        A = TAU_NABLAFAM * S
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
      call Derive_basis_spwf(gj, mu, basis, der)
      if (col_img) then
        ! The ket is the T-image: the legacy hidden_TR convention folds
        !  the derivative of the stored original.
        der = TimeReverse(der)
      endif
      do r = 1, nrow
        gi = sector_image_index(srow, r)
        call Basis_spinor_spwf(gi, basis, bra)
        if (row_img) then
          ! The bra is the T-image of the stored original.
          bra = TimeReverse(bra)
        endif
        A(r, c) = Nabla_element(mu, bra, der)
      enddo
    enddo
  end subroutine get_nabla_block
  !----------------------------------------------------------------------------
  subroutine Nabla_copy_block(M, srow, scol, A)
    !---------------------------------------------------------------------------
    ! Copy the block (srow, scol) - or its kind-weighted partner - out of
    !  the block_matrix M into a freshly allocated rectangle; unallocated A
    !  when no part of M covers the requested pair.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   M         : the matrix whose block list is searched
    !   srow, scol: sector words 0..7 of the requested block
    ! Output:
    !   A         : the copied block, allocated when found
    !---------------------------------------------------------------------------
    type(block_matrix), intent(in) :: M
    integer, intent(in) :: srow, scol
    real(KIND=dp), allocatable, intent(out) :: A(:, :)

    integer :: b

    do b = 1, M%nblocks
      if (M%blocks(b)%srow .eq. srow .and. M%blocks(b)%scol .eq. scol) then
        allocate (A(size(M%blocks(b)%A, 1), size(M%blocks(b)%A, 2)))
        A = M%blocks(b)%A
        return
      endif
      if (M%blocks(b)%srow .eq. scol .and. M%blocks(b)%scol .eq. srow) then
        allocate (A(size(M%blocks(b)%A, 2), size(M%blocks(b)%A, 1)))
        A = M%kind * transpose(M%blocks(b)%A)
        return
      endif
    enddo
    if (allocated(A)) deallocate (A)
  end subroutine Nabla_copy_block
  !----------------------------------------------------------------------------
end module linear_momentum

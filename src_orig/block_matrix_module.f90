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
module block_matrix_module
  !==============================================================================
  !
  ! This module contains the machinery to efficiently handle the matrix
  !  representation of (generalized) single-particle operators in the
  !  configuration space spanned by a finite set of spwfs on a MOCCa grid.
  !
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Single-particle operators acting on spwfs can be classified with the
  !  following properties
  !
  !    - z-signature (Rz): even or odd
  !    - parity (P)      : even or odd
  !    - isospin (Tz)    : even or odd
  !    - hermitianness   : hermitian or antihermitian
  !    - y-time-simplex  : even or odd
  !    - time-reversal   : even or odd
  !    - linearity       : linear or antilinear
  !    - channel         : particle-hole (one index a creation, one an
  !                        annihilation operator) or pair - both indices
  !                        of one kind: particle-particle / hole-hole
  !
  ! Single-particle quantum numbers
  ! --------------------------------
  !
  ! Only three (Rz,P,Tz) of these correspond to quantum numbers of the
  !  single-particle states; hence any set of spwfs can be divided into
  !  sectors, labelled by a single 'symmetry word' or a 3bit integer
  !  s = 0..7 with the encoding
  !
  !   bit 0 : z-signature (Rz) : 0 = q(Rz) = +i, 1 = q(Rz) = -i
  !   bit 1 : parity (P)       : 0 = even      , 1 = odd
  !   bit 2 : isospin (Tz)     : 0 = neutron   , 1 = proton
  !
  ! The matrix-representation of a single-particle operator carries
  !  exactly this encoding: it sets these bits if the operator changes
  !  the corresponding quantum number. This means that selection rules
  !  can be implemented as a single XOR operator:
  !
  !      an operator couples sector s <-> sector IEOR(s,op)
  !
  !  Because of this property,
  !   (a) there is essentially no need for any if-statements that depend
  !       on Hephaestos symmetry-decisions
  !   (b) the matrix representation of an operator has AT MOST 8
  !       dense subblocks.
  !
  ! The resulting encoding is exactly the one assumed by MOCCa everywhere
  !  else, as accounted for in HFBlocks - except for a shift by 1:
  !
  !  B = 1, s = 0;  n, P=+1, Rz = +i   B = 5: p, P=+1, +i  => s = 4
  !  B = 2, s = 1;  n, P=+1, Rz = -i   B = 6: p, P=+1, -i  => s = 5
  !  B = 3, s = 2;  n, P=+1, Rz = +i   B = 7: p, P=-1, +i  => s = 6
  !  B = 4, s = 3;  n, P=+1, Rz = -i   B = 8: p, P=-1, -i  => s = 7
  !
  !  Many-body quantum numbers, broken symmetries
  !  ------------------------------------------------------------
  !
  !  The many-body state can carry two additional symmetries:
  !
  !  - y-time-simplex, S^T_y
  !  - time-reversal, T
  !
  !  These do not result in quantum numbers and have no associated
  !  selection rule and block structure. Operators however CAN anticommute
  !  with these, hence why the matrix representation of a one-body
  !  operator carries the logical "sty" and "tau".
  !
  !  Broken symmetries in a MOCCa calculation do NOT change the properties
  !  of any operator - the mathematical object does not change. What does
  !  change is the division of spwfs into blocks: the calculation loses
  !  a quantum number and the associated bit in the operator should have
  !  no more effect. This is why an operator carries also the set
  !  goodqns = "good quantum numbers."
  !
  !  Finally, the case of conserved time-reversal symmetry: in such
  !  a setting, the code stores only half of all single-particle states.
  !  This means that the "complete" matrix representation of an operator
  !  cannot be computed naively. The block_matrix type carries an extra
  !  flag:
  !      TR_composite = .true. / .false.
  !
  !  If true, the matrix in memory corresponds to the composite
  !      O.T
  !  i.e. the operator with an extra time-reversal operation. This
  !  is necessary for the evaluations of observables when time-reversal
  !  is conserved.
  !
  ! Hermitianness and (anti)linearity
  ! -----------------------------------
  !  Operators can be either hermitian or antihermitian
  !
  !      O^\dagger = \pm O
  !
  !  and either linear
  !
  !      O a | \psi \rangle  = a   O | \psi \rangle
  !
  !  or antilinear
  !
  !      O a | \psi \rangle  = a^* O | \psi \rangle
  !
  !  for arbitrary complex numbers a.
  !
  ! The (anti)Hermitian, (anti)linearity and S^T_y classification
  !  can be combined to determine whether the operators matrix representation
  !  can be built with purely real or purely imaginary elements and
  !  with definite (anti)symmetry.
  !
  ! For linear operators:
  !
  !   hermitian, STY-even     -> real and symmetric     -> kind = +1
  !   hermitian, STY-odd      -> imag and antisymmetric -> kind = -1
  !   antihermitian, STY-odd  -> real and symmetric     -> kind = +1
  !   antihermitian, STY-even -> imag and antisymmetric -> kind = -1
  !
  ! For antilinear operators:
  !
  !   hermitian               -> symmetric
  !   anihermitian            -> antisymmetric
  !   STY-even                -> real
  !   STY-odd                 -> imaginary
  !
  ! For the pair species (design section 16) the kind is DERIVED, not an
  !  input: honest objects (TR_composite = .false.) store an antisymmetric
  !  two-index form (kind = -1, the exchange antisymmetry), folded
  !  composites (TR_composite = .true.) a symmetric one (kind = +1, the
  !  Kramers fold). There is no herm input: the adjoint of a pair object
  !  is the opposite block of the HFB supermatrix. diag refuses pair
  !  objects - the in-block diagonal vanishes by exchange.
  !
  ! ! Caveats - things that took me a while to internalize
  ! -----------------------------------------------------
  ! - the product of two (anti)hermitian matrices need not be
  !    either hermitian or antihermitian, it will generally be
  !    of mixed classification. This is one reason why this
  !    module does not include a routine to do matrix-matrix
  !    multiplication.
  !
  ! Additional remarks
  ! -------------------------------------------------------
  ! - this module is stand-alone: it can be compiled alone
  !   and unit-tested easily and possibly reused in other codes.
  ! - there is no MPI implementation here (for now), all
  !   storage is rank-local
  !==============================================================================
  implicit none

  !------------------------------------------------------------------------------
  ! The classification possibilities for an operator
  !  We store these as parameters: writing e.g. HERMITIAN is less error-prone
  !   and more easy to debug than a bunch of '+1' and '-1's.
  ! Anti-hermitianness
  integer, parameter :: HERMITIAN       =  1
  integer, parameter :: ANTIHERMITIAN   = -1
  ! Characteristic under S^T_y
  integer, parameter :: STY_EVEN =  1
  integer, parameter :: STY_ODD  = -1
  ! Storage kind of the stored real numbers
  !     A(s', s) = kind * A(s, s')^T
  integer, parameter :: KIND_SYMMETRIC      =  1
  integer, parameter :: KIND_ANTISYMMETRIC  = -1
  ! Time-reversal character
  integer, parameter :: TAU_EVEN =  1
  integer, parameter :: TAU_ODD  = -1
  ! (Anti-)Linearity
  integer, parameter :: LINEAR     =  1
  integer, parameter :: ANTILINEAR = -1
  ! Channel: the index structure of the object (design 16.4, D-15). The
  !  two pair names are one species: the choice documents the leg kind
  !  at the call site.
  integer, parameter :: PARTICLE_HOLE     =  1
  integer, parameter :: PARTICLE_PARTICLE = -1
  integer, parameter :: HOLE_HOLE         = -1

  !------------------------------------------------------------------------------
  ! Type for a single symmetry block in a block_matrix
  !  - rows    span global indices ( is : is+m-1 ) of sector srow,
  !  - columns span global indices ( js : js+n-1 ) of sector scol,
  ! with m = size(A,1), n = size(A,2), the sizes of the sectors.
  type :: sym_block
    integer :: srow, scol      ! sectors to which this submatrix corresponds
                               ! i.e. quantum numbers of the spwfs associated
                               ! with rows and columns.
    integer :: is, js          ! 1-based global start of the row/column sector
    real(8), allocatable :: A(:, :)  ! actual storage of real numbers
  end type sym_block

  !------------------------------------------------------------------------------
  ! The block_matrix: a flat list of at most 8 sym_blocks.
  type :: block_matrix
    integer :: symmetry          ! operator symmetry word, 0..7
    integer :: goodqn            ! good-quantum-number mask of the basis,
                                 ! 0..31; bits 0-2 as the sector words,
                                 ! bit 3 = STy conserved, bit 4 = T conserved
    integer :: kind              ! real-symmetric or imaginary-antisymmetric
    integer :: sty               ! characteristic under the y-time-simplex
    integer :: tau               ! time parity of the operator
    integer :: lin               ! LINEAR or ANTILINEAR: selects the kind rule
    integer :: channel           ! PARTICLE_HOLE or the pair species
    logical :: TR_composite           ! .true. = the TR composite <a|O T|b>
    logical :: diagonal_only          ! .true. = only the diagonal elements of
                                      ! the sector-diagonal blocks are filled
    integer :: n                 ! total basis size, sum(HFBlocks)
    integer :: nblocks           ! number of stored blocks, <= 8
    type(sym_block) :: blocks(8) ! actual storage of sym_blocks
    integer :: st(0:8)           ! first global index of each sector;
                                 ! st(8) = n + 1
  contains
    procedure :: init           => init_block_matrix
    procedure :: sector_of      => sector_of_block_matrix
    procedure :: fill_blocks    => fill_blocks_block_matrix
    procedure :: dense          => dense_block_matrix
    procedure :: print_dense    => print_dense_block_matrix
    procedure :: full_trace     => full_trace_block_matrix
    procedure :: contract        => contract_block_matrix
    procedure :: diag          => diag_block_matrix
    procedure :: rotate         => rotate_block_matrix
  end type block_matrix

  !----------------------------------------------------------------------------
  ! A single block of a matrix representing a unitary transformation
  type :: sector_rotation
    real(8), allocatable :: U(:, :)   ! (k, k), orthogonal: U^T U = I
  end type sector_rotation

  !----------------------------------------------------------------------------
  ! A basis rotation represented as a unitary transformation.
  ! I.e. a change of spwfs specified as
  !
  !                  psi' = C^T psi
  !
  ! where C is a unitary matrix that respects all symmetries; i.e. it
  ! only has real entries and is sector-diagonal.
  !
  ! Note: this transpose convention is exactly that of basis_transform.f90
  type :: sym_rotation
    integer :: n = 0                  ! total basis size, sum(HFBlocks)
    integer :: st(0:8) = 0            ! sector bounds; st(0) = 1 marks an
                                      !  initialised object, default 0 not
    type(sector_rotation) :: U(0:7)   ! populated sectors only
  contains
    procedure :: init            => init_sym_rotation
    procedure :: init_pair       => init_pair_sym_rotation
    procedure :: init_from_dense => init_from_dense_sym_rotation
    procedure :: set_sector      => set_sector_sym_rotation
  end type sym_rotation

  !----------------------------------------------------------------------------
  ! The HFB supermatrix: the composition type of design section 16.5, holding
  !  the Nambu slots of the HFB (or FAM) problem as block_matrix objects over
  !  the stored basis. The static supermatrix (static_mode = .true.) is the
  !  D-11 shape: the TWO independent constituents are stored, the map m11
  !  (the h of the storage basis, or its caller-side lambda shift - D-12)
  !  and the pair m12 (the Delta fold while goodqn bit 4 is set, the honest
  !  two-form otherwise). The hole-side slots m21/m22 are the mechanism-1
  !  mirrors of design 15.8: never stored, served on demand by the sign
  !  bookkeeping of dense() and apply(). The FAM supermatrix (design 16.7
  !  row 4) carries four independent members with the inherited
  !  classification of 16.3; until that row lands, everything refuses an
  !  uninitialised or general-mode object.
  !
  ! The doubled space is the stored basis x {particle, hole}, laid out per
  !  superblock pair exactly as ConstructHFBHamil lays it out: dense() is
  !  the bit-identical block-native replacement of that assembly (the D-11
  !  gate). No lambda, no omega: the eigenproblem's shifts are caller-side
  !  arithmetic (D-12), riding in the m11 input.
  type :: hfb_matrix
    logical :: static_mode = .false.  ! .true. = two stored constituents (D-11)
    type(block_matrix) :: m11         ! ph -> ph: PARTICLE_HOLE (h, or h - lambda)
    type(block_matrix) :: m12         ! pp -> ph: PARTICLE_PARTICLE (Delta)
    type(block_matrix) :: m21         ! ph -> pp: HOLE_HOLE (the -Delta* mirror)
    type(block_matrix) :: m22         ! pp -> pp: PARTICLE_HOLE (the -h* mirror)
    integer :: n      = 0             ! stored basis size, sum(HFBlocks)
    integer :: goodqn = 0             ! the injected mask, verbatim
  contains
    procedure :: init_static => init_static_hfb_matrix
    procedure :: dense       => dense_hfb_matrix
    procedure :: apply       => apply_hfb_matrix
    procedure :: rotate      => rotate_hfb_matrix
  end type hfb_matrix

  abstract interface
    subroutine block_filler(srow, scol, A, params)
      !---------------------------------------------------------------------------
      ! Overwrite one whole block of a block matrix.
      !
      ! This routine is the abstract interface for operator-specific routines
      !  that implement the matrix element calculation. Such routines should
      !  depend on
      !   (a) the quantum numbers srow/scol of the block.
      !   (b) any other parameters that can be passed in through a type "params"
      !
      ! Note that A is an intent(out) dummy: the routine must overwrite the
      !  entire block and cannot write individual variables.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Input:
      !   srow, scol : sector words 0..7 of the block
      !   params     : additional parameters
      ! Output:
      !   A          : the block storage, to be overwritten entirely
      !---------------------------------------------------------------------------
      integer, intent(in)   :: srow, scol
      real(8), intent(out)  :: A(:, :)
      class(*), intent(in)  :: params
    end subroutine block_filler
  end interface

  private

  public :: sym_block, block_matrix
  public :: sector_rotation, sym_rotation, hfb_matrix
  public :: HERMITIAN, ANTIHERMITIAN
  public :: KIND_SYMMETRIC, KIND_ANTISYMMETRIC
  public :: STY_EVEN, STY_ODD
  public :: TAU_EVEN, TAU_ODD
  public :: LINEAR, ANTILINEAR
  public :: PARTICLE_HOLE, PARTICLE_PARTICLE, HOLE_HOLE
  public :: block_filler

contains

  subroutine init_block_matrix(this, HFBlocks, symmetry, herm, sty, tau,          &
  &                           TR_composite, goodqn, lin, diagonal_only, channel)
    !---------------------------------------------------------------------------
    ! Construct a block_matrix based on the classification of the operator.
    !
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   HFBlocks(1:8) : GLOBAL spwf counts per MOCCa block (header table);
    !                   the rank-local twin must not be passed.
    !   symmetry      : operator symmetry word, 0..7
    !   herm          : required for PARTICLE_HOLE, refused for the pair
    !                   channels - HERMITIAN or ANTIHERMITIAN, i.e. +1/-1;
    !                   the adjoint class in the LINEAR or (for ANTILINEAR
    !                   objects) the antilinear sense
    !   sty           : STY_EVEN or STY_ODD       , i.e. +1/-1
    !   tau           : TAU_EVEN or TAU_ODD       , i.e. +1/-1
    !   TR_composite  : optional, default .false. - .true. marks the object
    !                   as the TR composite <a|O T|b> of design 2d;
    !                   identity metadata, no fill logic reads it
    !   goodqn        : optional good-quantum-number mask of the basis
    !   lin           : optional, default LINEAR - the species of the
    !                   operator; selects the kind rule (header table).
    !                   ANTILINEAR requires TR_composite = .true.
    !   diagonal_only : optional, default .false. - .true. keeps only the
    !                   sector-diagonal blocks (srow = scol); a signature-
    !                   flipping word keeps none, its diagonal is
    !                   structurally zero in every build. The fill must
    !                   define the in-block diagonal; the off-diagonal
    !                   elements are NOT a statement about the operator:
    !                   dense, print_dense and rotate refuse such objects.
    !   channel       : optional, default PARTICLE_HOLE - the index
    !                   structure of the object: PARTICLE_HOLE, or the pair
    !                   species PARTICLE_PARTICLE / HOLE_HOLE (two names,
    !                   one object; design 16.4/D-15). A pair object's kind
    !                   is derived - honest -1, folded +1 - and its
    !                   in-block diagonal vanishes by exchange: diag
    !                   refuses pair objects.
    !---------------------------------------------------------------------------
    class(block_matrix), intent(inout):: this
    integer, intent(in)               :: HFBlocks(8)
    integer, intent(in)               :: symmetry
    integer, intent(in), optional     :: herm
    integer, intent(in)               :: sty
    integer, intent(in)               :: tau
    logical, intent(in), optional     :: TR_composite
    integer, intent(in), optional     :: goodqn
    integer, intent(in), optional     :: lin
    logical, intent(in), optional     :: diagonal_only
    integer, intent(in), optional     :: channel

    integer :: s, sp, b, qn, word, kind, lin_, chan_
    integer :: counts(0:7)

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Guards: sector words are 3-bit integers, kinds are the module constants.
    if (symmetry < 0 .or. symmetry > 7) then
      print *, 'init_block_matrix: symmetry word must be in 0..7, got', symmetry
      stop 1
    endif
    chan_ = PARTICLE_HOLE ! Default: an ordinary particle-hole object
    if (present(channel)) chan_ = channel
    if (chan_ .ne. PARTICLE_HOLE .and. chan_ .ne. PARTICLE_PARTICLE) then
      print *, 'init_block_matrix: channel must be PARTICLE_HOLE,',             &
      &         ' PARTICLE_PARTICLE or HOLE_HOLE, got', chan_
      stop 1
    endif
    if (chan_ .eq. PARTICLE_HOLE) then
      if (.not. present(herm)) then
        print *, 'init_block_matrix: a PARTICLE_HOLE object requires herm'
        stop 1
      endif
      if (herm .ne. HERMITIAN .and. herm .ne. ANTIHERMITIAN) then
        print *, 'init_block_matrix: herm must be HERMITIAN or',               &
        &         ' ANTIHERMITIAN, got', herm
        stop 1
      endif
    else
      if (present(herm)) then
        print *, 'init_block_matrix: a pair object takes no herm input -',     &
        &         ' its adjoint is the opposite block of the HFB supermatrix'
        stop 1
      endif
      if (present(diagonal_only)) then
        if (diagonal_only) then
          print *, 'init_block_matrix: diagonal_only combined with a pair',    &
          &         ' channel would store only a vanishing diagonal'
          stop 1
        endif
      endif
      if (present(lin)) then
        if (lin .ne. LINEAR) then
          print *, 'init_block_matrix: the pair channels take no lin input'
          stop 1
        endif
      endif
    endif
    if (sty .ne. STY_EVEN .and. sty .ne. STY_ODD) then
      print *, 'init_block_matrix: sty must be STY_EVEN or STY_ODD, got', sty
      stop 1
    endif
    if (tau .ne. TAU_EVEN .and. tau .ne. TAU_ODD) then
      print *, 'init_block_matrix: tau must be TAU_EVEN or TAU_ODD, got', tau
      stop 1
    endif
    if (any(HFBlocks < 0)) then
      print *, 'init_block_matrix: HFBlocks entries must be >= 0'
      stop 1
    endif

    qn = 15 ! Default value is: all spatial symmetries, time-reversal broken
    if (present(goodqn)) qn = goodqn
    if (qn < 0 .or. qn > 31) then
      print *, 'init_block_matrix: goodqn mask must be in 0..31, got', qn
      stop 1
    endif

    lin_ = LINEAR ! Default: an ordinary linear operator
    if (present(lin)) lin_ = lin
    if (lin_ .ne. LINEAR .and. lin_ .ne. ANTILINEAR) then
      print *, 'init_block_matrix: lin must be LINEAR or ANTILINEAR, got', lin_
      stop 1
    endif
    ! Nested ifs, not `present() .and. arg`: ifx does not short-circuit
    ! .and. and would load an ABSENT optional argument (segfault).
    if (lin_ .eq. ANTILINEAR) then
      if (.not. present(TR_composite)) then
        print *, 'init_block_matrix: an ANTILINEAR object must be the',          &
        &         ' TR composite (TR_composite = .true.)'
        stop 1
      endif
      if (.not. TR_composite) then
        print *, 'init_block_matrix: an ANTILINEAR object must be the',          &
        &         ' TR composite (TR_composite = .true.)'
        stop 1
      endif
    endif

    ! The only place MOCCa's 1-based block ordering is converted to 0-based
    !  sector words: sector s = MOCCa block s + 1 (see table in module header).
    counts(0:7) = HFBlocks(1:8)

    this%symmetry = symmetry
    this%goodqn = qn
    this%n = sum(counts)

    ! kind determines whether a matrix representation is symmetric or
    !  antisymmetric. For a PARTICLE_HOLE object: kind = herm*sty for a
    !  LINEAR operator (design 2a), kind = herm for an ANTILINEAR one
    !  (the antilinear adjoint class, header table). For a pair object
    !  the kind is DERIVED (design 16.2): honest -1, the exchange
    !  antisymmetry; folded +1, the Kramers symmetry of the fold.
    this%sty  = sty
    this%lin  = lin_
    this%tau    = tau
    this%channel = chan_
    this%TR_composite = .false.
    if (present(TR_composite)) this%TR_composite = TR_composite
    if (chan_ .eq. PARTICLE_HOLE) then
      if (lin_ .eq. ANTILINEAR) then
        kind = herm
      else
        kind = herm*sty
      endif
    else
      kind = KIND_ANTISYMMETRIC
      if (this%TR_composite) kind = KIND_SYMMETRIC
    endif
    this%kind = kind
    this%diagonal_only = .false.
    if (present(diagonal_only)) this%diagonal_only = diagonal_only

    ! which of the quantum numbers of the operator can be exploited?
    word = iand(symmetry, qn)

    ! 1-based bounds: st(s) is the first global index of sector s.
    this%st(0) = 1
    do s = 0, 7
      this%st(s + 1) = this%st(s) + counts(s)
    enddo

    ! Discard any pre-existing state of the object for safety.
    do b = 1, 8
      this%blocks(b)%srow = 0
      this%blocks(b)%scol = 0
      this%blocks(b)%is = 0
      this%blocks(b)%js = 0
      if (allocated(this%blocks(b)%A)) deallocate(this%blocks(b)%A)
    enddo

    ! Append one block per surviving sector pair. The pairing is a single
    !  XOR with the (masked) word; the kind-based skipping keeps at most
    !  one block per pair for (anti-)symmetric matrices.
    b = 0
    do s = 0, 7
      sp = ieor(s, word)
      if (counts(s) .eq. 0) cycle
      if (counts(sp) .eq. 0) cycle
      if (s .gt. sp) cycle
      if (this%diagonal_only .and. s .ne. sp) cycle

      b = b + 1
      this%blocks(b)%srow = sp
      this%blocks(b)%scol = s
      this%blocks(b)%is = this%st(sp)
      this%blocks(b)%js = this%st(s)
      allocate(this%blocks(b)%A(counts(sp), counts(s)))
      this%blocks(b)%A = 0.0d0
    enddo
    this%nblocks = b
  end subroutine init_block_matrix
  !----------------------------------------------------------------------------
  pure integer function sector_of_block_matrix(this, i)
    !---------------------------------------------------------------------------
    ! Map a global spwf index to its symmetry sector. Returns -1 if the index
    !  is out of range. Exploits that the bounds array is non-decreasing.
    !---------------------------------------------------------------------------
    class(block_matrix), intent(in) :: this
    integer, intent(in)             :: i

    integer :: s

    sector_of_block_matrix = -1
    if (i < 1 .or. i > this%n) return
    do s = 7, 0, -1
      if (i .ge. this%st(s)) then
        sector_of_block_matrix = s
        exit
      endif
    enddo
  end function sector_of_block_matrix
  !----------------------------------------------------------------------------
  subroutine fill_blocks_block_matrix(this, fill, params)
    !---------------------------------------------------------------------------
    ! Populate all stored blocks through fill_block routine: one call per stored
    !  block, overwriting the storage handed out as an intent(out) dummy.
    !  Unstored partners are never touched and distinct blocks occupy disjoint
    !  storage, so the loop is safe to parallelise over blocks.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Input/output:
    !   this   : the matrix whose stored blocks are populated
    !   fill   : callback overwriting one block (interface block_filler)
    !   params : state handed to the callback, verbatim; callers without
    !            state pass any token
    !---------------------------------------------------------------------------
    class(block_matrix), intent(inout) :: this
    procedure(block_filler)           :: fill
    class(*), intent(in)              :: params

    integer :: b

    do b = 1, this%nblocks
      call fill(this%blocks(b)%srow, this%blocks(b)%scol,                        &
      &         this%blocks(b)%A, params)
    enddo
  end subroutine fill_blocks_block_matrix
  !----------------------------------------------------------------------------
  function dense_block_matrix(this) result(D)
    !---------------------------------------------------------------------------
    ! Partner-reconstructing dense expansion: the full n x n matrix with
    !  all stored blocks at their global positions, unstored partners as
    !      A(s', s) = kind * A(s, s')^T ,
    !  zero elsewhere. This is the way MOCCa used to represent such matrices.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Input:
    !   this : the matrix whose stored blocks are expanded
    ! Output:
    !   D    : the dense n x n expansion, freshly allocated
    !---------------------------------------------------------------------------
    class(block_matrix), intent(in) :: this
    real(8), allocatable :: D(:, :)

    integer :: b, m, ncol

    if (this%diagonal_only) then
      print *, 'dense: refusal - a diagonal_only object carries no',       &
      &         ' off-diagonal statement about the operator'
      stop 1
    endif

    allocate(D(this%n, this%n))
    D = 0.0d0
    do b = 1, this%nblocks
      if (.not. allocated(this%blocks(b)%A)) cycle
      m = size(this%blocks(b)%A, 1)
      ncol = size(this%blocks(b)%A, 2)
      D(this%blocks(b)%is:this%blocks(b)%is + m - 1,                              &
      &   this%blocks(b)%js:this%blocks(b)%js + ncol - 1)                           &
      &   = this%blocks(b)%A
      if (this%blocks(b)%srow .ne. this%blocks(b)%scol) then
        D(this%blocks(b)%js:this%blocks(b)%js + ncol - 1,                            &
        &   this%blocks(b)%is:this%blocks(b)%is + m - 1)                             &
        &   = this%kind * transpose(this%blocks(b)%A)
      endif
    enddo
  end function dense_block_matrix
  !----------------------------------------------------------------------------
  subroutine print_dense_block_matrix(this, lun, title)
    !---------------------------------------------------------------------------
    ! Human-friendly dump of a block_matrix as one dense n x n matrix,
    !  partners reconstructed by the dense expansion. Debug/test helper
    !  for SMALL matrices ONLY - memory and output scale as n**2.
    !
    ! Layout: a header decoding the symmetry word, the kind, the stored
    !  block list and the populated sectors, then the matrix itself, with
    !  '|' and '-' lines drawn at sector boundaries and '.' for exact
    !  zeros so the block structure can be read at a glance. Entries that
    !  do not fit the fixed F10.4 field print as asterisks.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   this  : the matrix to dump, as built by init
    !   lun   : optional output unit, defaults to stdout (unit 6)
    !   title : optional line printed verbatim above the dump
    !---------------------------------------------------------------------------
    class(block_matrix), intent(in) :: this
    integer, intent(in), optional :: lun
    character(*), intent(in), optional :: title

    character(2) :: sig
    character(4) :: par
    character(7) :: iso
    character(6) :: rowlab
    character(10) :: cell
    character(len=:), allocatable :: line
    logical, allocatable :: boundary(:)
    real(8), allocatable :: dense(:, :)
    integer :: u, i, j, b, m, ncol, s

    if (present(lun)) then
      u = lun
    else
      u = 6
    endif

    if (present(title)) write(u, '(A)') trim(title)
    if (this%diagonal_only) then
      write(u, '(A)') ' diagonal_only object: only the in-block diagonals', &
      &               ' are defined - no dense dump'
      return
    endif
    if (this%n <= 0) then
      write(u, '(A)') ' block_matrix is empty or not initialised, nothing to dump'
      return
    endif

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Header: symmetry word decoded into the bits it flips, the kind, the
    !  stored block list and the populated sectors with index ranges.
    write(u, '(A,I0)') ' block_matrix: n = ', this%n

    if (this%symmetry == 0) then
      line = 'sector-diagonal operator, flips nothing'
    else
      line = 'flips:'
      if (btest(this%symmetry, 0)) line = line//' Rz'
      if (btest(this%symmetry, 1)) line = line//' P'
      if (btest(this%symmetry, 2)) line = line//' Tz'
    endif
    write(u, '(A,I0,A,A)') '  symmetry word ', this%symmetry, ': ', trim(line)
    if (this%goodqn .ne. 15) then
      write(u, '(A,I0,A)') '  good quantum numbers mask ', this%goodqn,     &
      &                    ' (design 2b: bits set = quantum numbers good)'
    endif
    if (this%sty .eq. STY_EVEN) then
      write(u, '(A)') '  y-time-simplex even: stored numbers are the real part'
    else
      write(u, '(A)')                                                        &
      & '  y-time-simplex odd: stored numbers are the imaginary part'
    endif
    if (.not. btest(this%goodqn, 3)) then
      write(u, '(A)')                                                        &
      & '  STy not conserved in this build: one half of a complex operator'
    endif
    if (this%TR_composite) then
      write(u, '(A)')                                                        &
      & '  TR composite <a|O T|b>: full_trace refuses this object'
    endif
    if (this%lin .eq. ANTILINEAR) then
      write(u, '(A)')                                                        &
      & '  antilinear operator: herm is the antilinear adjoint class,'
      write(u, '(A)')                                                        &
      & '  kind = herm (no sty factor)'
    endif
    if (this%tau .eq. TAU_EVEN) then
      line = 'time-even'
    else
      line = 'time-odd'
    endif
    if (btest(this%goodqn, 4)) then
      write(u, '(A,A,A)') '  operator ', trim(line),                         &
      &   ': full trace over the T-doubled basis (goodqn bit 4 set)'
    else
      write(u, '(A,A,A)') '  operator ', trim(line),                          &
      &   ': full trace is the plain numerical trace (goodqn bit 4 clear)'
    endif

    select case (this%kind)
    case (KIND_SYMMETRIC)
      line = 'symmetric'
    case (KIND_ANTISYMMETRIC)
      line = 'antisymmetric'
    case default
      line = 'UNKNOWN'
    end select
    write(u, '(A,A,A,A,I0)') '  kind: ', trim(line), ' (derived, design 2a),',   &
    &                      ' stored blocks: ', this%nblocks

    do b = 1, this%nblocks
      m = size(this%blocks(b)%A, 1)
      ncol = size(this%blocks(b)%A, 2)
      write(u, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)')              &
      & '  block ', b, ': sector ', this%blocks(b)%srow, ' rows ',                    &
      & this%blocks(b)%is, ':', this%blocks(b)%is + m - 1, ' x sector ',              &
      & this%blocks(b)%scol, ' cols ', this%blocks(b)%js, ':',                         &
      & this%blocks(b)%js + ncol - 1
    enddo

    do s = 0, 7
      if (this%st(s + 1) <= this%st(s)) cycle
      if (btest(s, 0)) then
        sig = '-i'
      else
        sig = '+i'
      endif
      if (btest(s, 1)) then
        par = 'odd'
      else
        par = 'even'
      endif
      if (btest(s, 2)) then
        iso = 'proton'
      else
        iso = 'neutron'
      endif
      write(u, '(A,I0,A,I0,A,I0,A,A,A,A,A,A,A,A)')                                     &
      & '  sector ', s, ': indices ', this%st(s), ':', this%st(s + 1) - 1,             &
      & ' [Rz ', trim(sig), ', P ', trim(par), ', ', trim(iso), ']'
    enddo

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! The dense picture: the partner-reconstructing dense expansion of the
    !  dense helper - (anti-)symmetric matrices are printed complete since
    !  init does not store their partner blocks.
    !  Sector boundaries: column/row i starts a sector boundary if it is
    !  the first index of sectors 1..7 (empty sectors leave no gap, so two
    !  successive boundaries can coincide; boundary 1 is never marked).
    allocate(boundary(this%n))
    boundary = .false.
    do s = 1, 7
      if (this%st(s) >= 2 .and. this%st(s) <= this%n) boundary(this%st(s)) = .true.
    enddo

    dense = this%dense()

    ! Column ruler with a '(s<sector>)' tag at each sector's first column.
    write(u, '(A)') ''
    line = repeat(' ', 6)
    do j = 1, this%n
      if (boundary(j)) line = line//'|'
      cell = ' '
      if (this%st(this%sector_of(j)) == j) then
        write(cell, '("(s",I0,")")') this%sector_of(j)
        cell = adjustl(cell)
      endif
      line = line//cell
    enddo
    line = line//'|'
    write(u, '(A)') line

    ! One line per global row, '-' lines between row sectors.
    do i = 1, this%n
      if (boundary(i)) then
        line = repeat(' ', 6)
        do j = 1, this%n
          if (boundary(j)) line = line//'|'
          line = line//repeat('-', 10)
        enddo
        line = line//'|'
        write(u, '(A)') line
      endif
      write(rowlab, '(I6)') i
      line = rowlab
      do j = 1, this%n
        if (boundary(j)) line = line//'|'
        cell = ' '
        if (dense(i, j) == 0.0d0) then
          cell(6:6) = '.'
        else
          write(cell, '(F10.4)') dense(i, j)
        endif
        line = line//cell
      enddo
      line = line//'|'
      write(u, '(A)') line
    enddo

    ! Closing line under the matrix.
    line = repeat(' ', 6)
    do j = 1, this%n
      if (boundary(j)) line = line//'|'
      line = line//repeat('-', 10)
    enddo
    line = line//'|'
    write(u, '(A)') line
    write(u, '(A)') ''
  end subroutine print_dense_block_matrix
  !----------------------------------------------------------------------------
  function full_trace_block_matrix(this) result(t)
    !---------------------------------------------------------------------------
    ! The honest operator's physical trace as one complex number (D-7,
    !  2026-11-20; module header for the conventions).
    !  With goodqn bit 4 set - the stored basis is the q(Rz) = +i half of
    !  a T-symmetric set - the trace over the T-doubled basis (stored
    !  states plus their time-reversal images) is
    !      Tr_full = Tr_stored + tau * conj(Tr_stored)
    !  by mechanism 1b of design 15.8, <Tu|O|Tv> = tau * conj(<u|O|v>):
    !  2 Re, 2 i Im, or 0, by (tau, sty). With bit 4 clear the stored
    !  basis is the whole physical basis and the plain numerical trace
    !  is the physical one. Signature-flipping words contribute nothing
    !  either way: no diagonal blocks exist, the diagonal vanishes by
    !  the XOR selection rules.
    !  Refuses TR composites: their diagonal entries are fold
    !  diagonals <a|O T|a>, a different physical statement that the
    !  design keeps D-5-gated (DECISIONS.md).
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   this : the honest (TR_composite = .false.) matrix whose trace is asked
    ! Output:
    !   t    : the physical trace, complex
    !---------------------------------------------------------------------------
    class(block_matrix), intent(in) :: this
    complex(8) :: t, ts

    integer :: b, i, m
    real(8) :: sdiag

    if (this%TR_composite) then
      print *, 'full_trace: refusal - the object is the TR composite',  &
      &         ' <a|O T|b>: its diagonals are fold diagonals, not the trace'
      stop 1
    endif

    ! The complex trace of the stored half: the stored numbers are the
    !  real (STY_EVEN) or imaginary (STY_ODD) part of each element, so the
    !  diagonal sum acquires the factor 1 or i once, not per element.
    sdiag = 0.0d0
    do b = 1, this%nblocks
      if (this%blocks(b)%srow .ne. this%blocks(b)%scol) cycle
      if (.not. allocated(this%blocks(b)%A)) cycle
      m = size(this%blocks(b)%A, 1)
      do i = 1, m
        sdiag = sdiag + this%blocks(b)%A(i, i)
      enddo
    enddo
    ts = cmplx(sdiag, 0.0d0, 8)
    if (this%sty .eq. STY_ODD) ts = (0.0d0, 1.0d0)*ts

    if (btest(this%goodqn, 4)) then
      t = ts + this%tau*conjg(ts)
    else
      t = ts
    endif
  end function full_trace_block_matrix
  !----------------------------------------------------------------------------
  function contract_block_matrix(this, wrow, wcol, isplit) result(s)
    !---------------------------------------------------------------------------
    ! Weighted Frobenius sum over the represented matrix,
    !     s(q) = sum_{i in q} sum_j wrow(i) wcol(j) M(i,j)^2 ,
    ! with q = 1 the global rows 1..isplit and q = 2 the rest, the weights
    ! supplied at the global row / column indices of the stored basis:
    ! every stored block, and - like dense() reconstructs them - the kind
    ! partner of every off-diagonal block, whose weighted square
    ! contribution equals the stored block's (the transpose permutes the
    ! weights, the kind sign squares away).
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   wrow, wcol : weights, real(n)
    !   isplit     : last global row index of the first group
    ! Output:
    !   s(2)       : the weighted sums of squares per row group
    !---------------------------------------------------------------------------
    class(block_matrix), intent(in) :: this
    real(8), intent(in)             :: wrow(:), wcol(:)
    integer, intent(in)             :: isplit
    real(8) :: s(2)

    integer :: b, r, c, is, js, g
    real(8) :: wr, wc, contrib

    s = 0.0d0
    do b = 1, this%nblocks
      if (.not. allocated(this%blocks(b)%A)) cycle
      is = this%blocks(b)%is
      js = this%blocks(b)%js
      do c = 1, size(this%blocks(b)%A, 2)
        wc = wcol(js + c - 1)
        do r = 1, size(this%blocks(b)%A, 1)
          g  = is + r - 1
          wr = wrow(g)
          contrib = wr * wc * this%blocks(b)%A(r, c)**2
          if (this%blocks(b)%srow .ne. this%blocks(b)%scol) contrib = 2*contrib
          if (g .le. isplit) then
            s(1) = s(1) + contrib
          else
            s(2) = s(2) + contrib
          endif
        enddo
      enddo
    enddo
  end function contract_block_matrix

  !----------------------------------------------------------------------------
  function diag_block_matrix(this, i) result(v)
    !---------------------------------------------------------------------------
    ! One diagonal matrix element < i | O | i > by global index: the
    !  in-block diagonal of the block of i's own sector when the object
    !  stores one, zero otherwise - a signature-flipping word has no
    !  diagonal blocks in any build, an empty sector has no states.
    !  Valid for full and diagonal_only objects alike.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   this : the matrix holding the operator
    !   i    : global basis index, 1..n
    ! Output:
    !   v    : the stored number of the diagonal element (the real or
    !          imaginary part per the object's sty, as stored)
    ! Refusal: a pair object is refused - its in-block diagonal
    !  vanishes by exchange (design 16.2).
    !---------------------------------------------------------------------------
    class(block_matrix), intent(in) :: this
    integer, intent(in)             :: i
    real(8)                         :: v

    integer :: s, b, k

    if (this%channel .ne. PARTICLE_HOLE) then
      print *, 'diag: refusal - a pair object''s in-block diagonal',           &
      &        ' vanishes by exchange'
      stop 1
    endif
    if (i < 1 .or. i > this%n) then
      print *, 'diag: index must be in 1..', this%n, ', got', i
      stop 1
    endif

    s = this%sector_of(i)
    k = i - this%st(s) + 1
    v = 0.0d0
    do b = 1, this%nblocks
      if (this%blocks(b)%srow .eq. s .and. this%blocks(b)%scol .eq. s) then
        v = this%blocks(b)%A(k, k)
        return
      endif
    enddo
  end function diag_block_matrix

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! BASIS ROTATIONS
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  subroutine rotate_block_matrix(this, R)
    !---------------------------------------------------------------------------
    ! Rotate a block_matrix = transform the operator with a unitary matrix
    !  that respects the symmetry properties of the calculation. This changes
    !  the matrix elements, but nothing about the properties of the operator.
    !  ANTILINEAR composites rotate under the same block arithmetic: their
    !  entries form a bilinear (not sesquilinear) form, which the real
    !  sector-diagonal rotations transform exactly as A' = U^T A U.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input/output:
    !   this : the matrix whose stored blocks are rotated, in place
    !   R    : the rotation; must share this matrix's global HFBlocks
    !---------------------------------------------------------------------------
    class(block_matrix), intent(inout) :: this
    class(sym_rotation), intent(in) :: R

    integer :: b, srow, scol
    real(8), allocatable :: tmp(:, :)

    if (this%diagonal_only) then
      print *, 'rotate: refusal - a diagonal_only object has no',          &
      &         ' off-diagonal content to transform'
      stop 1
    endif
    if (R%n .ne. this%n .or. any(R%st .ne. this%st)) then
      print *, 'rotate: rotation and matrix must share the same global',       &
      &         ' HFBlocks (n or st differ)'
      stop 1
    endif

    do b = 1, this%nblocks
      if (.not. allocated(this%blocks(b)%A)) cycle
      srow = this%blocks(b)%srow
      scol = this%blocks(b)%scol
      if (.not. allocated(R%U(srow)%U) .or.                                     &
      &   .not. allocated(R%U(scol)%U)) then
        print *, 'rotate: rotation lacks a block of a populated sector'
        stop 1
      endif
      tmp = matmul(this%blocks(b)%A, R%U(scol)%U)
      this%blocks(b)%A = matmul(transpose(R%U(srow)%U), tmp)
    enddo
  end subroutine rotate_block_matrix
  !----------------------------------------------------------------------------
  subroutine init_sym_rotation(this, HFBlocks)
    !---------------------------------------------------------------------------
    ! Construct the IDENTITY rotation of the basis described by HFBlocks.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   HFBlocks(1:8) : number of spwfs per MOCCa symmetry block, the
    !                   GLOBAL count array (HFBlocks_global); see init
    !                   of block_matrix for the block-to-sector table
    !---------------------------------------------------------------------------
    class(sym_rotation), intent(inout) :: this
    integer, intent(in) :: HFBlocks(8)

    integer :: s, k, i
    integer :: counts(0:7)

    if (any(HFBlocks < 0)) then
      print *, 'init_sym_rotation: HFBlocks entries must be >= 0'
      stop 1
    endif

    counts(0:7) = HFBlocks(1:8)
    this%n = sum(counts)

    this%st(0) = 1
    do s = 0, 7
      this%st(s + 1) = this%st(s) + counts(s)
    enddo

    do s = 0, 7
      if (allocated(this%U(s)%U)) deallocate(this%U(s)%U)
      k = counts(s)
      if (k .eq. 0) cycle
      allocate(this%U(s)%U(k, k))
      this%U(s)%U = 0.0d0
      do i = 1, k
        this%U(s)%U(i, i) = 1.0d0
      enddo
    enddo
  end subroutine init_sym_rotation
  !----------------------------------------------------------------------------
  subroutine init_pair_sym_rotation(this, HFBlocks, s, C, tol)
    !---------------------------------------------------------------------------
    ! Two-blocks-at-a-time construction: the IDENTITY rotation of the basis
    !  described by HFBlocks, with the rotation blocks of the Kramers pair
    !  (s, IEOR(s,1)) taken from the FULL n x n array C (basis_transform
    !  convention, as init_from_dense). The pair's coupling sub-block must
    !  vanish within the tolerance: a pair is rotated sector-diagonally or
    !  refused. A generalized transform that MIXES the pair (the
    !  Bogoliubov machinery of the qp space) is a different, future entry
    !  point - this constructor is the sector-diagonal shape it will
    !  replace, kept per-pair on purpose. Checks are the pair-restricted
    !  subset of init_from_dense's; sectors outside the pair stay identity
    !  and are NOT checked against C.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   HFBlocks : the GLOBAL count array (see init_sym_rotation)
    !   s        : the pair's first sector, 0..7 with bit 0 clear
    !   C        : the full n x n rotation array
    !   tol      : optional tolerance, default 1e-12 (as init_from_dense)
    !---------------------------------------------------------------------------
    class(sym_rotation), intent(inout) :: this
    integer, intent(in) :: HFBlocks(8)
    integer, intent(in) :: s
    real(8), intent(in) :: C(:, :)
    real(8), intent(in), optional :: tol

    integer :: sp, k1, k2, i1, i2, j1, j2
    real(8) :: tol_, dev

    call this%init(HFBlocks)

    if (s < 0 .or. s > 7 .or. btest(s, 0)) then
      print *, 'init_pair: s must be a pair''s first sector (bit 0 clear),',  &
      &        ' got', s
      stop 1
    endif
    if (size(C, 1) .ne. this%n .or. size(C, 2) .ne. this%n) then
      print *, 'init_pair: C must be the full n x n rotation, got',          &
      &         size(C, 1), 'x', size(C, 2), ' for n =', this%n
      stop 1
    endif

    tol_ = 1.0d-12
    if (present(tol)) tol_ = tol
    if (tol_ .le. 0.0d0) then
      print *, 'init_pair: tolerance must be positive, got', tol_
      stop 1
    endif

    sp = ieor(s, 1)
    k1 = this%st(s + 1) - this%st(s)
    k2 = this%st(sp + 1) - this%st(sp)
    i1 = this%st(s)  ; i2 = i1 + k1 - 1
    j1 = this%st(sp) ; j2 = j1 + k2 - 1

    if (k1 .gt. 0) then
      this%U(s)%U = C(i1:i2, i1:i2)
      dev = deviation_orthonormal(this%U(s)%U)
      if (dev .gt. tol_) then
        print *, 'init_pair: the block of sector', s, 'is not orthonormal:', &
        &        ' max |U^T U - I| =', dev
        stop 1
      endif
    endif
    if (k2 .gt. 0) then
      this%U(sp)%U = C(j1:j2, j1:j2)
      dev = deviation_orthonormal(this%U(sp)%U)
      if (dev .gt. tol_) then
        print *, 'init_pair: the block of sector', sp, 'is not',             &
        &        ' orthonormal: max |U^T U - I| =', dev
        stop 1
      endif
    endif

    if (k1 .gt. 0 .and. k2 .gt. 0) then
      dev = maxval(abs(C(i1:i2, j1:j2)))
      dev = max(dev, maxval(abs(C(j1:j2, i1:i2))))
      if (dev .gt. tol_) then
        print *, 'init_pair: the Kramers pair', s, '/', sp, 'is MIXED by',   &
        &        ' C: coupling block has max abs', dev, '- a mixed pair is', &
        &        ' not a sector-diagonal rotation (design 6a)'
        stop 1
      endif
    endif
  end subroutine init_pair_sym_rotation
  !----------------------------------------------------------------------------
  subroutine init_from_dense_sym_rotation(this, HFBlocks, C, tol)
    !---------------------------------------------------------------------------
    ! Construct a rotation from a FULL n x n rotation array C, in the
    !  basis_transform convention: each COLUMN of C is a new basis vector
    !  expressed in the old basis (psi' = C^T psi).
    !
    ! Loud structure checks, both against the tolerance 'tol'
    !  (default 1e-12 absolute):
    !  - C must be sector-diagonal
    !  - every extracted block must be orthonormal
    !
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   HFBlocks(1:8) : global MOCCa count array, see init_sym_rotation
    !   C             : the full n x n rotation array
    !   tol           : optional structure tolerance, default 1e-12
    !---------------------------------------------------------------------------
    class(sym_rotation), intent(inout) :: this
    integer, intent(in) :: HFBlocks(8)
    real(8), intent(in) :: C(:, :)
    real(8), intent(in), optional :: tol

    integer :: s, sp
    real(8) :: tol_, dev

    call this%init(HFBlocks)

    if (size(C, 1) .ne. this%n .or. size(C, 2) .ne. this%n) then
      print *, 'init_from_dense: C must be the full n x n rotation, got',     &
      &         size(C, 1), 'x', size(C, 2), ' for n =', this%n
      stop 1
    endif

    tol_ = 1.0d-12
    if (present(tol)) tol_ = tol
    if (tol_ <= 0.0d0) then
      print *, 'init_from_dense: tolerance must be positive, got', tol_
      stop 1
    endif

    do s = 0, 7
      if (this%st(s + 1) <= this%st(s)) cycle

      do sp = 0, 7
        if (sp .eq. s) cycle
        if (this%st(sp + 1) <= this%st(sp)) cycle
        dev = maxval(abs(C(this%st(s):this%st(s + 1) - 1,                       &
        &                    this%st(sp):this%st(sp + 1) - 1)))
        if (dev .gt. tol_) then
          print *, 'init_from_dense: C is not sector-diagonal: the',           &
          &         ' off-sector block of sectors ', s, ' and ', sp,             &
          &         ' has max abs', dev
          stop 1
        endif
      enddo

      this%U(s)%U = C(this%st(s):this%st(s + 1) - 1,                             &
      &                this%st(s):this%st(s + 1) - 1)
      dev = deviation_orthonormal(this%U(s)%U)
      if (dev .gt. tol_) then
        print *, 'init_from_dense: the block of sector', s, 'is not',           &
        &         ' orthonormal: max |U^T U - I| =', dev
        stop 1
      endif
    enddo
  end subroutine init_from_dense_sym_rotation
  !----------------------------------------------------------------------------
  subroutine set_sector_sym_rotation(this, s, U, tol)
    !---------------------------------------------------------------------------
    ! Hand the orthonormal rotation block of a single sector directly -
    !  the natural entry for unit tests and for callers that own
    !  per-sector rotations (e.g. diagonalising one sector at a time).
    !
    ! Guards, all loud: the object must have been initialised (init or
    !  init_from_dense), s must be a populated sector of the basis, U
    !  must be square of the sector's size, and U must be orthonormal
    !  within the tolerance 'tol' (default 1e-12 absolute).
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   s   : the sector the block belongs to, 0..7
    !   U   : the square orthonormal block of that sector
    !   tol : optional orthonormality tolerance, default 1e-12
    !---------------------------------------------------------------------------
    class(sym_rotation), intent(inout) :: this
    integer, intent(in) :: s
    real(8), intent(in) :: U(:, :)
    real(8), intent(in), optional :: tol

    integer :: k
    real(8) :: tol_, dev

    if (this%st(0) .ne. 1 .or. this%n .lt. 0) then
      print *, 'set_sector: call init or init_from_dense first'
      stop 1
    endif
    if (s < 0 .or. s > 7) then
      print *, 'set_sector: sector word must be in 0..7, got', s
      stop 1
    endif
    k = this%st(s + 1) - this%st(s)
    if (k .eq. 0) then
      print *, 'set_sector: sector', s, 'is empty in this basis'
      stop 1
    endif
    if (size(U, 1) .ne. k .or. size(U, 2) .ne. k) then
      print *, 'set_sector: the block of sector', s, 'must be square of',    &
      &         'size', k, ', got', size(U, 1), 'x', size(U, 2)
      stop 1
    endif

    tol_ = 1.0d-12
    if (present(tol)) tol_ = tol
    dev = deviation_orthonormal(U)
    if (dev .gt. tol_) then
      print *, 'set_sector: the block of sector', s, 'is not orthonormal:',   &
      &         ' max |U^T U - I| =', dev
      stop 1
    endif

    if (allocated(this%U(s)%U)) deallocate(this%U(s)%U)
    allocate(this%U(s)%U(k, k))
    this%U(s)%U = U
  end subroutine set_sector_sym_rotation
  !----------------------------------------------------------------------------
  pure function deviation_orthonormal(U) result(dev)
    !---------------------------------------------------------------------------
    ! Maximal deviation of a square block from orthonormality,
    !      dev = max |U^T U - I| ,
    ! zero for an empty block. Callers guarantee squareness; this helper
    ! is the single place the orthonormality checks of the rotation
    ! constructors are computed.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   U   : the square block to measure
    ! Result:
    !   dev : the maximal deviation from the identity of U^T U
    !---------------------------------------------------------------------------
    real(8), intent(in) :: U(:, :)
    real(8) :: dev

    real(8), allocatable :: G(:, :)
    integer :: k, i

    dev = 0.0d0
    k = size(U, 1)
    if (k .eq. 0) return

    G = matmul(transpose(U), U)
    do i = 1, k
      G(i, i) = G(i, i) - 1.0d0
    enddo
    dev = maxval(abs(G))
  end function deviation_orthonormal
  !----------------------------------------------------------------------------

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! THE HFB SUPERMATRIX (design section 16.5)
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  subroutine init_static_hfb_matrix(this, m11, m12)
    !---------------------------------------------------------------------------
    ! Store the two independent constituents of the static HFB supermatrix
    !  (design 16.5, D-11 option A) and guard their consistency. The
    !  hole-side slots m21/m22 stay unstored: their content is the
    !  mechanism-1 mirror of the stored pair (design 15.8), applied by the
    !  sign bookkeeping of dense() and apply(). No lambda input exists -
    !  the m11 handed over is the caller's h, shifted or not (D-12); the
    !  mirror relation carries the shift to the second Nambu diagonal.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   m11 : the map constituent, a PARTICLE_HOLE object: the
    !         sector-diagonal honest h of the stored basis (word 0)
    !   m12 : the pair constituent, a pair-species object (design 16.2):
    !         the folded composite (word 0) while goodqn bit 4 is set,
    !         the honest two-form (word 1) otherwise
    !---------------------------------------------------------------------------
    class(hfb_matrix), intent(inout) :: this
    type(block_matrix), intent(in)   :: m11
    type(block_matrix), intent(in)   :: m12

    if (m11%channel .ne. PARTICLE_HOLE) then
      print *, 'init_static: the m11 constituent must be a PARTICLE_HOLE object'
      stop 1
    endif
    if (m12%channel .eq. PARTICLE_HOLE) then
      print *, 'init_static: the m12 constituent must be a pair object'
      stop 1
    endif
    if (m11%symmetry .ne. 0 .or. m11%TR_composite) then
      print *, 'init_static: the static h is the sector-diagonal honest map'
      stop 1
    endif
    if (m11%n .ne. m12%n .or. any(m11%st .ne. m12%st)) then
      print *, 'init_static: the constituents must share the stored basis'
      stop 1
    endif
    if (m11%goodqn .ne. m12%goodqn) then
      print *, 'init_static: the constituents must carry the same goodqn mask'
      stop 1
    endif
    if (btest(m11%goodqn, 4)) then
      if (.not. m12%TR_composite .or. m12%symmetry .ne. 0) then
        print *, 'init_static: with T conserved the pair object is the',     &
        &        ' folded composite (word 0)'
        stop 1
      endif
      if (m11%st(2) .gt. m11%st(1) .or. m11%st(4) .gt. m11%st(3) .or.      &
      &   m11%st(6) .gt. m11%st(5) .or. m11%st(8) .gt. m11%st(7)) then
        print *, 'init_static: the folded pair object presumes the',        &
        &        ' stored half: the q(Rz) = -i sectors must be empty'
        stop 1
      endif
    else
      if (m12%TR_composite .or. m12%symmetry .ne. 1) then
        print *, 'init_static: with T broken the pair object is the',        &
        &        ' honest two-form (word 1)'
        stop 1
      endif
    endif

    this%static_mode = .true.
    this%m11 = m11
    this%m12 = m12
    this%n      = m11%n
    this%goodqn = m11%goodqn
  end subroutine init_static_hfb_matrix
  !----------------------------------------------------------------------------
  function dense_hfb_matrix(this) result(H)
    !---------------------------------------------------------------------------
    ! The dense doubled-basis supermatrix in the ConstructHFBHamil
    !  arrangement: per superblock pair (MOCCa blocks B, B+1, sizes N and
    !  N2) the four diagonal groups
    !       h+   -h-    h-   -h+
    !  - the particle blocks of the m11 constituent and their negated
    !  hole mirrors - and the pairing slots at the ConstructHFBHamil
    !  positions, verbatim:
    !       H(1:N, N+1:2N) = H(N+1:2N, 1:N) = d12(:, N2+1:N2+N)
    !       H(2N+1:2N+N2, 2N+N2+1:2N+2N2) = H(the mirror slot) = d12(N+1:N+N2, 1:N2)
    !  with the (2,1) and (4,3) slots the same subarrays untransposed.
    !  The expansion is the block-native replacement of the legacy
    !  assembly (the D-11 gate, bit-identical on the cases the legacy
    !  layout serves: N2 = 0, the stored-half superblocks of the
    !  T-conserving builds, and N = N2): while goodqn bit 4 is set the
    !  first pairing slot is the fold block, whose columns are the hole
    !  indices of the stored half; with both sectors populated it is the
    !  reconstructed mirror of the stored honest block, which the legacy
    !  mirror fill reproduces exactly. Regions outside the superblock
    !  pairs are zero, as in the legacy zero-initialised assembly.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   this : the initialised static supermatrix
    ! Output:
    !   H    : the dense 2n x 2n supermatrix, freshly allocated
    !---------------------------------------------------------------------------
    class(hfb_matrix), intent(in) :: this
    real(8), allocatable :: H(:,:), d11(:,:), d12(:,:)

    integer :: B, N, N2, T, si, sb

    if (.not. this%static_mode) then
      print *, 'dense: refusal - the FAM supermatrix (four independent',    &
      &        ' members) is not implemented yet (design 16.7 row 4)'
      stop 1
    endif

    d11 = this%m11%dense()
    d12 = this%m12%dense()
    allocate(H(2*this%n, 2*this%n)) ; H = 0.0d0

    si = 0 ; sb = 0
    do B = 1, 8, 2
      N = this%m11%st(B) - this%m11%st(B-1)
      if (N .eq. 0) cycle
      N2 = this%m11%st(B+1) - this%m11%st(B)
      T = N + N2

      ! the particle blocks and their negated hole mirrors
      H(sb+1 : sb+N, sb+1 : sb+N) = &
      &    d11(si+1 : si+N, si+1 : si+N)
      H(sb+N+1 : sb+N+N2, sb+N+1 : sb+N+N2) = &
      &   -d11(si+N+1 : si+N+N2, si+N+1 : si+N+N2)
      H(sb+N+N2+1 : sb+N+2*N2, sb+N+N2+1 : sb+N+2*N2) = &
      &    d11(si+N+1 : si+N+N2, si+N+1 : si+N+N2)
      H(sb+N+2*N2+1 : sb+2*T, sb+N+2*N2+1 : sb+2*T) = &
      &   -d11(si+1 : si+N, si+1 : si+N)

      ! the pairing slots
      H(sb+1 : sb+N, sb+N+1 : sb+2*N) = &
      &    d12(si+1 : si+N, si+N2+1 : si+N2+N)
      H(sb+N+1 : sb+2*N, sb+1 : sb+N) = &
      &    d12(si+1 : si+N, si+N2+1 : si+N2+N)
      H(sb+2*N+1 : sb+2*N+N2, sb+2*N+N2+1 : sb+2*N+2*N2) = &
      &    d12(si+N+1 : si+N+N2, si+1 : si+N2)
      H(sb+2*N+N2+1 : sb+2*N+2*N2, sb+2*N+1 : sb+2*N+N2) = &
      &    d12(si+N+1 : si+N+N2, si+1 : si+N2)

      si = si + N + N2
      sb = sb + 2*N + 2*N2
    enddo
  end function dense_hfb_matrix
  !----------------------------------------------------------------------------
  subroutine apply_hfb_matrix(this, v_in, v_out)
    !---------------------------------------------------------------------------
    ! The supermatrix matvec in the dense() layout: v_out = H v_in with
    !  H the ConstructHFBHamil arrangement, accumulated per superblock
    !  pair from the constituents' dense expansions - no 2n x 2n
    !  assembly. The lambda/omega shifts stay in the caller (D-12): they
    !  ride in the m11 constituent and reach both Nambu diagonals through
    !  the mirror signs. Until the FAM rows land, the (X, Y) amplitude
    !  pair of the consumer is the 2n vector in the dense() layout; the
    !  quarter structure of the complex response members (design 16.6)
    !  lives above this type.
    !
    ! The four diagonal groups and the pairing slots are self-consistent
    !  only for N2 = 0 (the stored-half superblocks of the T-conserving
    !  builds) or N2 = N; other block pairs are refused.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   v_in  : the source vector, size 2n in the dense() layout
    ! Output:
    !   v_out : the image, size 2n
    !---------------------------------------------------------------------------
    class(hfb_matrix), intent(in)   :: this
    real(8), intent(in)             :: v_in(:)
    real(8), intent(out)            :: v_out(:)

    real(8), allocatable :: d11(:,:), d12(:,:)
    integer :: B, N, N2, T, si, sb

    if (.not. this%static_mode) then
      print *, 'apply: refusal - the FAM supermatrix (four independent',    &
      &        ' members) is not implemented yet (design 16.7 row 4)'
      stop 1
    endif
    if (size(v_in) .ne. 2*this%n .or. size(v_out) .ne. 2*this%n) then
      print *, 'apply: the vectors must have size 2n =', 2*this%n
      stop 1
    endif

    d11 = this%m11%dense()
    d12 = this%m12%dense()
    v_out = 0.0d0

    si = 0 ; sb = 0
    do B = 1, 8, 2
      N = this%m11%st(B) - this%m11%st(B-1)
      if (N .eq. 0) cycle
      N2 = this%m11%st(B+1) - this%m11%st(B)
      if (N2 .ne. 0 .and. N2 .ne. N) then
        print *, 'apply: the pairing slots need N2 = 0 or N2 = N, got', N, N2
        stop 1
      endif
      T = N + N2

      ! the (1,1) particle block and the first pairing slot
      v_out(sb+1 : sb+N) = matmul(d11(si+1 : si+N, si+1 : si+N),           &
      &                          v_in(sb+1 : sb+N))                        &
      &             + matmul(d12(si+1 : si+N, si+N2+1 : si+N2+N),          &
      &                      v_in(sb+N+1 : sb+2*N))
      ! the (2,1) slot, the same subarray untransposed as assembled
      v_out(sb+N+1 : sb+2*N) = v_out(sb+N+1 : sb+2*N)                      &
      &             + matmul(d12(si+1 : si+N, si+N2+1 : si+N2+N),          &
      &                      v_in(sb+1 : sb+N))
      if (N2 .gt. 0) then
        ! the second particle block and its pairing slot, same shape
        v_out(sb+N+N2+1 : sb+N+2*N2) =                                     &
        &     matmul(d11(si+N+1 : si+N+N2, si+N+1 : si+N+N2),             &
        &            v_in(sb+N+N2+1 : sb+N+2*N2))                          &
        &   + matmul(d12(si+N+1 : si+N+N2, si+1 : si+N2),                 &
        &            v_in(sb+2*N+N2+1 : sb+2*N+2*N2))
        v_out(sb+2*N+N2+1 : sb+2*N+2*N2) =                                 &
        &     matmul(d12(si+N+1 : si+N+N2, si+1 : si+N2),                 &
        &            v_in(sb+2*N+1 : sb+2*N+N2))                           &
        &   - matmul(d11(si+1 : si+N, si+1 : si+N),                       &
        &            v_in(sb+N+2*N2+1 : sb+2*T))
      endif
      ! the hole mirrors: -h- on the second, -h+ on the fourth group
      v_out(sb+N+1 : sb+N+N2) = v_out(sb+N+1 : sb+N+N2)                    &
      &             - matmul(d11(si+N+1 : si+N+N2, si+N+1 : si+N+N2),      &
      &                      v_in(sb+N+1 : sb+N+N2))
      v_out(sb+N+2*N2+1 : sb+2*T) = v_out(sb+N+2*N2+1 : sb+2*T)            &
      &             - matmul(d11(si+1 : si+N, si+1 : si+N),                &
      &                      v_in(sb+N+2*N2+1 : sb+2*T))

      si = si + N + N2
      sb = sb + 2*N + 2*N2
    enddo
  end subroutine apply_hfb_matrix
  !----------------------------------------------------------------------------
  subroutine rotate_hfb_matrix(this, R)
    !---------------------------------------------------------------------------
    ! One-call rotation of the supermatrix: delegated to the stored
    !  constituents; the hole-side mirrors follow, their content being
    !  derived from the rotated constituents on the next dense()/apply().
    !  The rotation law of the pair species is the map species' verbatim
    !  (both indices covariant, design 16.4).
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input/output:
    !   this : the supermatrix whose stored constituents are rotated, in place
    !   R    : the rotation; must share the stored basis of the constituents
    !---------------------------------------------------------------------------
    class(hfb_matrix), intent(inout) :: this
    class(sym_rotation), intent(in)  :: R

    if (.not. this%static_mode) then
      print *, 'rotate: refusal - the FAM supermatrix (four independent',  &
      &        ' members) is not implemented yet (design 16.7 row 4)'
      stop 1
    endif
    if (R%n .ne. this%n) then
      print *, 'rotate: the rotation and the supermatrix must share the',  &
      &        ' stored basis (n differs)'
      stop 1
    endif

    call this%m11%rotate(R)
    call this%m12%rotate(R)
  end subroutine rotate_hfb_matrix
  !----------------------------------------------------------------------------

end module block_matrix_module

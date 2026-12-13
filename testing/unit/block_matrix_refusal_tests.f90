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
program block_matrix_refusal_tests
!==============================================================================
  !
  ! Refusal tests for the structure guards of the symmetry-block matrix
  !  module's rotation machinery (design section 6a). Every scenario hands
  !  the module an input it must REFUSE loudly (print + stop 1) - the same
  !  loud convention as the guards of init_block_matrix, which cannot be
  !  caught inside a running process either.
  !
  ! The program executes exactly ONE scenario, selected by the
  !  command-line argument: it states what it expects the module to refuse,
  !  makes the offending call, and - if the module failed to stop -
  !  complains and exits with status 2. The run script drives the
  !  scenarios and requires exit status 1 from each.
  !
  ! The guards under test:
  !   1: init_from_dense refuses a C that mixes sectors
  !   2: init_from_dense refuses a non-orthonormal sector-diagonal C
  !   3: init_from_dense refuses a wrongly sized C
  !   4: set_sector refuses a non-orthonormal block
  !   5: set_sector refuses a wrongly sized block
  !   6: set_sector refuses a block for an empty sector
  !   7: set_sector refuses to act on an uninitialised rotation
  !   8: rotate refuses a rotation built from different HFBlocks
  !   9: full_trace refuses the TR-folded composite (D-7, 2026-11-20)
  !  10: init refuses an unrecognised lin value
  !  11: init refuses ANTILINEAR without TR_composite = .true.
  !  12: init_pair refuses a C that mixes the Kramers pair
  !  13: dense refuses a diagonal_only object (D-9, 2026-12-08)
  !  14: rotate refuses a diagonal_only object (D-9, 2026-12-08)
  !  15: init PARTICLE_HOLE requires herm (design 16.4)
  !  16: init refuses herm on a pair channel
  !  17: diag refuses a pair object
  !  18: init refuses diagonal_only on a pair channel
  !  19: init refuses lin on a pair channel
  !  20: init_static refuses mismatched bases (design 16.5)
  !  21: init_static refuses mismatched goodqn masks
  !  22: init_static refuses a fold object over a full basis
  !  23: init_static refuses a pair-species m11 constituent
  !  24: apply refuses a supermatrix with a non-square two-sided pair
  !==============================================================================
  use block_matrix_module

  implicit none

  integer :: scenario, ios
  character(len=32) :: arg
  integer :: hf(8), pp(8), i
  real(8) :: dv
  real(8), allocatable :: C(:, :), Ublk(:, :), D(:, :)
  complex(8) :: tr
  type(sym_rotation) :: R
  type(block_matrix) :: M
  type(hfb_matrix) :: SM
  type(block_matrix) :: mA, mB
  real(8), allocatable :: vec(:), img(:)

  scenario = 0
  if (command_argument_count() > 0) then
    call get_command_argument(1, arg)
    read (arg, *, iostat=ios) scenario
    if (ios .ne. 0) scenario = 0
  endif

  ! One basis for the scenarios: MOCCa blocks 1 and 3 populated
  !  (sectors 0 and 2, counts 4 and 3), the companion pattern pp counts
  !  the same total over sector 1 instead of 2.
  hf = [4, 0, 3, 0, 0, 0, 0, 0]
  pp = [4, 3, 0, 0, 0, 0, 0, 0]

  select case (scenario)
  case (1)
    print *, 'expect refusal: init_from_dense with sector-mixing C'
    allocate(C(7, 7))
    C = 0.0d0
    do i = 1, 7
      C(i, i) = 1.0d0
    enddo
    C(1, 7) = 0.5d0
    C(7, 1) = 0.5d0
    call R%init_from_dense(hf, C)
  case (2)
    print *, 'expect refusal: init_from_dense with non-orthonormal blocks'
    allocate(C(7, 7))
    C = 0.0d0
    do i = 1, 7
      C(i, i) = 2.0d0
    enddo
    call R%init_from_dense(hf, C)
  case (3)
    print *, 'expect refusal: init_from_dense with a wrongly sized C'
    allocate(C(5, 5))
    C = 0.0d0
    do i = 1, 5
      C(i, i) = 1.0d0
    enddo
    call R%init_from_dense(hf, C)
  case (4)
    print *, 'expect refusal: set_sector with a non-orthonormal block'
    call R%init(hf)
    allocate(Ublk(4, 4))
    Ublk = 0.0d0
    do i = 1, 4
      Ublk(i, i) = 2.0d0
    enddo
    call R%set_sector(0, Ublk)
  case (5)
    print *, 'expect refusal: set_sector with a wrongly sized block'
    call R%init(hf)
    allocate(Ublk(3, 3))
    Ublk = 0.0d0
    do i = 1, 3
      Ublk(i, i) = 1.0d0
    enddo
    call R%set_sector(0, Ublk)
  case (6)
    print *, 'expect refusal: set_sector for an empty sector'
    call R%init(hf)
    allocate(Ublk(2, 2))
    Ublk = 0.0d0
    do i = 1, 2
      Ublk(i, i) = 1.0d0
    enddo
    call R%set_sector(1, Ublk)
  case (7)
    print *, 'expect refusal: set_sector on an uninitialised rotation'
    allocate(Ublk(4, 4))
    Ublk = 0.0d0
    do i = 1, 4
      Ublk(i, i) = 1.0d0
    enddo
    call R%set_sector(0, Ublk)
  case (8)
    print *, 'expect refusal: rotate with mismatched HFBlocks'
    call R%init(hf)
    call M%init(pp, 0, HERMITIAN, STY_EVEN, TAU_EVEN)
    call M%rotate(R)
  case (9)
    print *, 'expect refusal: full_trace on the TR-folded composite'
    call M%init(hf, 0, HERMITIAN, STY_EVEN, TAU_EVEN, TR_composite=.true.)
    tr = M%full_trace()
  case (10)
    print *, 'expect refusal: init with an unrecognised lin value'
    call M%init(hf, 0, HERMITIAN, STY_EVEN, TAU_EVEN, lin=7)
  case (11)
    print *, 'expect refusal: init ANTILINEAR without TR_composite'
    call M%init(hf, 0, HERMITIAN, STY_EVEN, TAU_EVEN, lin=ANTILINEAR)
  case (12)
    print *, 'expect refusal: init_pair with a C mixing the Kramers pair'
    allocate(C(7, 7))
    C = 0.0d0
    do i = 1, 7
      C(i, i) = 1.0d0
    enddo
    C(1, 5) = 0.5d0   ! sector 0 rows couple into sector 1 columns
    call R%init_pair(pp, 0, C)
  case (13)
    print *, 'expect refusal: dense on a diagonal_only object'
    call M%init(hf, 0, HERMITIAN, STY_EVEN, TAU_EVEN, diagonal_only=.true.)
    D = M%dense()
  case (14)
    print *, 'expect refusal: rotate on a diagonal_only object'
    call M%init(hf, 0, HERMITIAN, STY_EVEN, TAU_EVEN, diagonal_only=.true.)
    call R%init(hf)
    call M%rotate(R)
  case (15)
    print *, 'expect refusal: init PARTICLE_HOLE without herm'
    call M%init(hf, 0, sty=STY_EVEN, tau=TAU_EVEN)
  case (16)
    print *, 'expect refusal: init a pair channel with herm present'
    call M%init(hf, 1, HERMITIAN, STY_EVEN, TAU_EVEN,                       &
    &           channel=PARTICLE_PARTICLE)
  case (17)
    print *, 'expect refusal: diag on a pair object'
    call M%init(hf, 1, sty=STY_EVEN, tau=TAU_EVEN, channel=PARTICLE_PARTICLE)
    dv = M%diag(1)
  case (18)
    print *, 'expect refusal: init a pair channel with diagonal_only'
    call M%init(hf, 0, sty=STY_EVEN, tau=TAU_EVEN, channel=HOLE_HOLE,       &
    &           diagonal_only=.true.)
  case (19)
    print *, 'expect refusal: init a pair channel with lin=ANTILINEAR'
    call M%init(hf, 1, sty=STY_EVEN, tau=TAU_EVEN, TR_composite=.true.,     &
    &           lin=ANTILINEAR, channel=PARTICLE_PARTICLE)
  case (20)
    print *, 'expect refusal: init_static with mismatched bases'
    call build_pair_of_constituents(mA, mB, hf, [5, 0, 3, 0, 0, 0, 0, 0], 15, 15)
    call SM%init_static(mA, mB)
  case (21)
    print *, 'expect refusal: init_static with mismatched goodqn masks'
    call build_pair_of_constituents(mA, mB, hf, hf, 15, 31)
    call SM%init_static(mA, mB)
  case (22)
    print *, 'expect refusal: init_static with a fold over a full basis'
    call build_pair_of_constituents(mA, mB, pp, pp, 31, 31, .true.)
    call SM%init_static(mA, mB)
  case (23)
    print *, 'expect refusal: init_static with a pair-species m11'
    call build_pair_of_constituents(mA, mB, hf, hf, 15, 15, .false., .true.)
    call SM%init_static(mA, mB)
  case (24)
    print *, 'expect refusal: apply with a non-square two-sided pair'
    call build_pair_of_constituents(mA, mB, pp, pp, 15, 15)
    call SM%init_static(mA, mB)
    allocate(vec(2*sum(pp)), img(2*sum(pp)))
    call SM%apply(vec, img)
  case default
    print *, 'usage: block_matrix_refusal_tests <scenario 1..24>'
    stop 2
  end select

  print *, 'FAILURE: scenario', scenario, 'was not refused'
  stop 2

contains

  subroutine build_pair_of_constituents(mA, mB, blks_a, blks_b, gqn_a, gqn_b, &
  &                                    folded, pair_a)
    !---------------------------------------------------------------------------
    ! Two constituents for the init_static/apply scenarios: the map (or,
    !  with pair_a, pair-species) object over blks_a and the pairing
    !  object over blks_b - honest by default, the fold with `folded`.
    !  Zero-filled storage suffices: the guards fire on the metadata.
    !---------------------------------------------------------------------------
    type(block_matrix), intent(out) :: mA, mB
    integer, intent(in)  :: blks_a(8), blks_b(8), gqn_a, gqn_b
    logical, intent(in), optional :: folded, pair_a

    logical :: fold_, ispair_

    fold_ = .false. ; if (present(folded)) fold_ = folded
    ispair_ = .false. ; if (present(pair_a)) ispair_ = pair_a

    if (ispair_) then
      call mA%init(blks_a, 1, sty=STY_EVEN, tau=TAU_ODD, goodqn=gqn_a, &
      &            channel=PARTICLE_PARTICLE)
    else
      call mA%init(blks_a, 0, HERMITIAN, STY_EVEN, TAU_EVEN, goodqn=gqn_a)
    endif
    if (fold_) then
      call mB%init(blks_b, 0, sty=STY_EVEN, tau=TAU_ODD, TR_composite=.true., &
      &            goodqn=gqn_b, channel=PARTICLE_PARTICLE)
    else
      call mB%init(blks_b, 1, sty=STY_EVEN, tau=TAU_ODD, goodqn=gqn_b, &
      &            channel=PARTICLE_PARTICLE)
    endif
  end subroutine build_pair_of_constituents

end program block_matrix_refusal_tests

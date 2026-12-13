!===============================================================================
!     __  __  ___   ____ ____
!    |  \/  |/ _ \ / ___/ ___|__ _
!    | |\/| | | | | |  \___ \ / _` |
!    | |  | | |_| | |___ ___) | (_| |
!    |_|  |_|\__,_|____|____/ \__,_|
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
module pairing_testing
!==============================================================================
  !
  ! Unit arm of the pairing family (design summary section 16.7 row 2):
  !  the kappa and Delta producers judged on the pairing content of the
  !  run - the driver invokes the arm after run_mean_field, where
  !  pairing's kappa_pairing and HFB's HFBGaps hold the last pairing
  !  solve (both storage-basis, the PairingMatrices / calcHFBgaps
  !  layouts). Without pairing content in storage the arm returns
  !  quietly: the HF scenarios have nothing for it to judge.
  !
  !  Checks per object (the kappa and Delta runs are identical in shape;
  !  their numbers are independent legacy arrays):
  !
  !  1. the class table: the scenario word (0 folded / 1 honest, read
  !     off goodqn bit 4 exactly as the producer reads it), the derived
  !     kind (+1 folded / -1 honest), sty STY_EVEN (the 16.2 kernel
  !     theorem), tau TAU_PAIRFAM, the pair channel, the TR-composite
  !     flag and the basis size.
  !  2. the packaging oracle: dense() against the input array. For the
  !     honest object the reconstructed partner blocks
  !     A(s,s') = -A(s',s)^T assert the legacy mirror fills against the
  !     machinery's kind relation on real data; for the fold it is the
  !     verbatim-gather identity. The gather copies and negates whole
  !     doubles, but the legacy mirror fills are independent
  !     accumulations - the agreement is measured against the arm's
  !     machine-precision bar, not exact equality.
  !  3. the fold's Kramers symmetry: Delta_iTj = Delta_jTi - the stored
  !     blocks symmetric, the derived kind +1 measured on the real fold
  !     (the 16.2 ground-state evidence; machine-precision bar: the
  !     gaps fold is filled symmetric verbatim, the kappa fold's two
  !     contraction terms accumulate independently).
  !  4. the honest object's full_trace = 0: no diagonal blocks exist,
  !     the doubled-basis trace of the pair tensor vanishes identically.
  !     The fold's full_trace is refused (the D-5 gate) and not called.
  !
  !  The arm runs in the serial storage layout, as the producers do.
  !==============================================================================
  use compilation,         only: dp
  use geninfo
  use wavefunctions,       only: HFBlocks_global
  use block_matrix_module, only: block_matrix, STY_EVEN
  use block_matrix_module, only: KIND_SYMMETRIC, KIND_ANTISYMMETRIC
  use block_matrix_module, only: PARTICLE_PARTICLE
  use HFB,                 only: HFBGaps, Pairing_half_bm, TAU_PAIRFAM
  use pairing,             only: kappa_pairing

  implicit none

  private
  public :: run_pairing_tests

  ! Tolerance of the structural checks: the legacy arrays fill both
  !  mirror elements by independent accumulations (PairingMatrices' two
  !  contraction terms), so the (anti)symmetries hold only to machine
  !  precision - the angular arm's bar. A wrong class sign errs at O(1).
  real(KIND=dp), parameter :: ptol = 1.0d-12

contains

  subroutine run_pairing_tests()
    !------------------------------------------------------------------------------
    ! Run the pairing-family arm: both producers on the stored pairing
    !  content, then the structural report.
    !
    ! Returns when everything passes; prints the report and exits with
    ! status 1 on any failure.
    !------------------------------------------------------------------------------
    101 format ('Test = ', a40, ' Success = ', i4)
    109 format (' --------------- Start of the pairing tests ---------------')
    110 format (' ---------------', ' End of the pairing tests ---------------')
    111 format (' Summary of results ')

    integer :: fd, fk, isum

    print 109
    print *

    if (.not. allocated(HFBGaps) .or. .not. allocated(kappa_pairing)) then
      print *, ' pairing arm: no pairing content in storage - skipped'
      print *
      print 110
      return
    endif

    call test_pair_object(HFBGaps, 'Delta', fd)
    print 101, 'pairing producer: Delta            ', fd
    isum = fd

    call test_pair_object(kappa_pairing, 'kappa', fk)
    print 101, 'pairing producer: kappa            ', fk
    isum = max(isum, fk)

    print *
    print 110
    print 111
    if (isum .eq. 0) return
    print *, 'Some pairing tests failed!'
    call exit(1)
  end subroutine run_pairing_tests
!===============================================================================
  subroutine test_pair_object(pair_dense, label, ifail)
    !------------------------------------------------------------------------------
    ! One pair object: build it through the scenario-blind producer,
    !  then judge the class table, the packaging oracle and the fold's
    !  Kramers symmetry (or the honest trace contract).
    !------------------------------------------------------------------------------
    real(KIND=dp), intent(in)    :: pair_dense(:,:)
    character(len=*), intent(in) :: label
    integer, intent(out)         :: ifail

    type(block_matrix) :: M
    real(KIND=dp), allocatable :: D(:,:)
    integer :: ftab, fpack, fsym, ftrace, b
    logical :: tcons

    tcons = btest(goodqn, 4)
    M = Pairing_half_bm(pair_dense)

    print *, ' object: ', trim(label)//' pair species', '  word', M%symmetry,     &
    &         ', kind', M%kind, ',', M%nblocks, 'stored blocks'

    ftab = 0
    if (tcons) then
      if (M%symmetry .ne. 0 .or. .not. M%TR_composite                           &
      &   .or. M%kind .ne. KIND_SYMMETRIC .or. M%sty .ne. STY_EVEN              &
      &   .or. M%tau .ne. TAU_PAIRFAM) then
        ftab = 1
        print *, '  class table FAIL: folded object'
      endif
    else
      if (M%symmetry .ne. 1 .or. M%TR_composite                                 &
      &   .or. M%kind .ne. KIND_ANTISYMMETRIC .or. M%sty .ne. STY_EVEN          &
      &   .or. M%tau .ne. TAU_PAIRFAM) then
        ftab = 1
        print *, '  class table FAIL: honest object'
      endif
    endif
    if (M%n .ne. sum(HFBlocks_global)) then
      ftab = 1
      print *, '  class FAIL: basis size', M%n, 'vs', sum(HFBlocks_global)
    endif

    fpack = 0
    D = M%dense()
    if (maxval(abs(D - pair_dense)) .gt. ptol) then
      fpack = 1
      print *, '  packaging FAIL: max |dense - legacy| =',                      &
      &         maxval(abs(D - pair_dense))
    endif
    deallocate(D)

    fsym = 0
    if (tcons) then
      do b = 1, M%nblocks
        if (maxval(abs(M%blocks(b)%A - transpose(M%blocks(b)%A)))               &
        &   .gt. ptol) then
          fsym = 1
          print *, '  fold symmetry FAIL: block', b,                            &
          &         ' Delta_iTj != Delta_jTi'
        endif
      enddo
    endif

    ftrace = 0
    if (.not. tcons) then
      if (abs(M%full_trace()) .ne. 0.0_dp) then
        ftrace = 1
        print *, '  trace FAIL: honest pair full_trace = ', M%full_trace()
      endif
    endif

    ifail = max(ftab, fpack, fsym, ftrace)
  end subroutine test_pair_object

end module pairing_testing

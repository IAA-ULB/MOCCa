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
program block_matrix_unit_tests
!==============================================================================
  !
  ! Unit tests for the symmetry-block matrix module: construction of the
  !  block list from MOCCa's HFBlocks bookkeeping, sector_of mapping,
  !  population through the fill callback, the good-quantum-number mask,
  !  the physical classes, the partner-reconstructing dense expansion and
  !  the basis rotations. Every operator handled by the type is
  !  classifiable (design 2a) - init takes herm and sty as mandatory
  !  inputs and derives the storage kind as kind = herm * sty - so every
  !  test loops over the four (herm, sty) combinations, over all HFBlocks
  !  patterns below (EV8-like, time-reversal-broken, sparse, degenerate,
  !  parity-broken, empty) and, where it matters, over all symmetry
  !  words and masks.
  !
  ! The structure guards of the rotation constructors stop the process
  !  and are exercised by the companion program
  !  block_matrix_refusal_tests.f90, driven by the run script.
  !
  ! The tests are self-contained: no other MOCCa module is used. Compile
  !  together with src_orig/block_matrix_module.f90 and run.
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! The suite consists of fourteen routines, one per paragraph above (test_
  ! construction, test_reinit, test_sector_of, test_fill_blocks,
  ! test_goodqn, test_sty, test_dense_expansion, test_rotation,
  ! test_full_trace, test_antilinear, test_init_pair,
  ! test_pair_channel, test_diagonal_only, test_hfb_matrix), plus the
  ! check helper that registers every individual condition and the probed
  ! callbacks the fill and rotation tests use. The judgments of each test
  ! are documented in its own banner.
  !==============================================================================
  use block_matrix_module

  implicit none

  integer, parameter :: NPAT = 7

  integer :: patterns(NPAT, 8)
  integer :: nfail, ntest

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
  ! State shared with the probed callbacks of the fill tests: call counters,
  !  the map of sector pairs the block callback was invoked for, the counts
  !  of the pattern currently under test (the callbacks check the shapes
  !  they receive against it) and the label of the current case.
  integer :: nblockcalls           ! invocations of fill_block_probed
  integer :: seen(0:7, 0:7)        ! sector pairs the block callback served
  integer :: cur_counts(0:7)      ! current pattern, for shape checks
  character(len=160) :: cur_label  ! current case label
  integer :: cur_st(0:8)           ! sector bounds of the current case,
                                  !  for the global-index-value callback
  integer :: cur_knd              ! derived kind of the current case,
                                  !  selects the (anti)symmetric partner
                                  !  callback of the rotation tests

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! HFBlocks patterns: MOCCa ordering, per the table in the module header.
  !   1: EV8-like bookkeeping (only blocks 1, 3, 5, 7 populated)
  !   2: time-reversal broken (all blocks populated)
  !   3: sparse pattern with interior empty sectors
  !   4: empty leading sectors
  !   5: single populated sector
  !   6: completely empty basis
  !   7: parity-broken bookkeeping (blocks 1, 2, 5, 6 populated only)
  patterns(1, :) = [12, 0, 9, 0, 7, 0, 5, 0]
  patterns(2, :) = [12, 11, 9, 8, 7, 6, 5, 4]
  patterns(3, :) = [3, 0, 0, 2, 5, 0, 1, 0]
  patterns(4, :) = [0, 4, 2, 0, 0, 6, 0, 3]
  patterns(5, :) = [0, 0, 0, 0, 0, 0, 9, 0]
  patterns(6, :) = [0, 0, 0, 0, 0, 0, 0, 0]
  patterns(7, :) = [8, 6, 0, 0, 5, 4, 0, 0]

  nfail = 0
  ntest = 0

  call test_construction()
  call test_reinit()
  call test_sector_of()
  call test_fill_blocks()
  call test_goodqn()
  call test_sty()
  call test_dense_expansion()
  call test_rotation()
  call test_full_trace()
  call test_antilinear()
  call test_init_pair()
  call test_pair_channel()
  call test_diagonal_only()
  call test_hfb_matrix()

  print '(''block_matrix unit tests: '', i0, '' checks, '', i0, '' failures'')', &
  &     ntest, nfail
  if (nfail .gt. 0) then
    print *, 'FAILED'
    stop 1
  endif
  print *, 'All block_matrix unit tests passed.'

contains

  !----------------------------------------------------------------------------
  subroutine check(cond, label)
    !---------------------------------------------------------------------------
    ! Register the outcome of a single boolean test condition in the global
    !  counters, printing the label only when the condition fails.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   cond  : the condition under test
    !   label : identifying text for this check, printed upon failure
    !---------------------------------------------------------------------------
    logical, intent(in) :: cond
    character(len=*), intent(in) :: label

    ntest = ntest + 1
    if (.not. cond) then
      nfail = nfail + 1
      print '(''FAIL: '', a)', label
    endif
  end subroutine check
  !----------------------------------------------------------------------------
  subroutine test_construction()
    !---------------------------------------------------------------------------
    ! Verify every construction invariant of init over the full cross
    !  product of the NPAT HFBlocks patterns, all operator symmetry words
    !  0..7 and all four (herm, sty) class combinations.
    !
    ! For each combination a fresh matrix is built and checked for:
    !   *) stored metadata: symmetry word, derived kind, characteristic,
    !      total size, nblocks <= 8
    !   *) the bounds array st: st(0) = 1, st(8) = n+1, and the sector
    !      sizes reproduce the differences st(s+1) - st(s)
    !   *) the number of stored blocks: one per populated ordered sector
    !      pair, with the s > srow partner always skipped (the derived
    !      kind is never zero)
    !   *) per stored block: srow = IEOR(scol, word), uniqueness of the
    !      (srow, scol) pair, both sectors populated, A allocated with the
    !      sector-pair shape, zero-filled, correct offsets is/js
    !   *) completeness: every ordered sector pair that should be stored
    !      is present in the list
    !   *) hygiene: block slots beyond nblocks carry no allocation
    !---------------------------------------------------------------------------
    type(block_matrix) :: M
    integer :: p, word, h, s, sc, knd, b, sp, counts(0:7)
    integer :: expected, sumexp
    integer :: herms(2), stys(2)
    logical :: found, occupied(0:7, 0:7)
    character(len=120) :: label

    herms = [HERMITIAN, ANTIHERMITIAN]
    stys = [STY_EVEN, STY_ODD]

    do p = 1, NPAT
      counts(0:7) = patterns(p, 1:8)
      do word = 0, 7
        do h = 1, 2
          do sc = 1, 2
            knd = herms(h)*stys(sc)
            write (label, '(a,i0,a,i0,a,i0,a,i0)') 'pattern ', p,                &
            &  ' word ', word, ' herm ', herms(h), ' sty ', stys(sc)
            call M%init(patterns(p, :), word, herms(h), stys(sc), TAU_EVEN)

            call check(M%symmetry .eq. word, trim(label)//': symmetry word')
            call check(M%kind .eq. knd, trim(label)//': derived kind')
            call check(M%sty .eq. stys(sc), trim(label)//': characteristic')
            call check(M%n .eq. sum(counts), trim(label)//': total size n')
            call check(M%nblocks .ge. 0 .and. M%nblocks .le. 8,                    &
            &          trim(label)//': nblocks in 0..8')

          ! Bounds array: st(s) is the first global index of sector s,
          !  st(0) = 1, st(8) = n + 1 and sector sizes reproduce st.
          call check(M%st(0) .eq. 1, trim(label)//': st(0) = 1')
          call check(M%st(8) .eq. M%n + 1, trim(label)//': st(8) = n+1')
          do s = 0, 7
            call check(M%st(s + 1) - M%st(s) .eq. counts(s),                    &
            &          trim(label)//': sector bounds / sizes')
          enddo

          ! Expected number of stored blocks: one per populated ordered
          !  pair, with partner skipping (the derived kind is always
          !  nonzero, so exactly one block per pair survives).
          sumexp = 0
          do s = 0, 7
            sp = ieor(s, word)
            if (counts(s) .eq. 0) cycle
            if (counts(sp) .eq. 0) cycle
            if (s .gt. sp) cycle
            sumexp = sumexp + 1
          enddo
          call check(M%nblocks .eq. sumexp, trim(label)//': expected nblocks')

          ! Every stored block obeys the XOR selection rule, is unique,
          !  points at the right offset, is zero-filled and carries the
          !  right shape. Partner blocks stay away.
          occupied = .false.
          do b = 1, M%nblocks
            associate (Blk => M%blocks(b))
              write (label, '(a,i0,a,i0,a,i0,a,i0,a,i0)')                       &
              &  'pattern ', p, ' word ', word, ' herm ', herms(h),              &
              &  ' sty ', stys(sc), ' block ', b

              call check(Blk%srow .eq. ieor(Blk%scol, word),                    &
              &          trim(label)//': srow = IEOR(scol, word)')
              call check(Blk%scol .ge. 0 .and. Blk%scol .le. 7,                 &
              &          trim(label)//': scol in 0..7')
              call check(.not. occupied(Blk%srow, Blk%scol),                    &
              &          trim(label)//': unique sector pair')
              occupied(Blk%srow, Blk%scol) = .true.

              ! Partner-skip: a stored block never sits on the skipped
              !  side of its pair.
              call check(Blk%scol .le. Blk%srow,                               &
              &          trim(label)//': partner skipped, scol <= srow')

              call check(counts(Blk%srow) .gt. 0 .and. counts(Blk%scol) .gt. 0,&
              &          trim(label)//': populated sectors')
              call check(allocated(Blk%A), trim(label)//': A allocated')
              if (allocated(Blk%A)) then
                call check(size(Blk%A, 1) .eq. counts(Blk%srow),                &
                &          trim(label)//': rows = size of row sector')
                call check(size(Blk%A, 2) .eq. counts(Blk%scol),                &
                &          trim(label)//': cols = size of col sector')
                call check(all(abs(Blk%A) .eq. 0.0d0),                          &
                &          trim(label)//': zero-filled')
              endif
              call check(Blk%is .eq. M%st(Blk%srow),                             &
              &          trim(label)//': row offset is')
              call check(Blk%js .eq. M%st(Blk%scol),                             &
              &          trim(label)//': col offset js')
            end associate
          enddo

          ! Every populated ordered pair that should be stored is stored.
          do s = 0, 7
            sp = ieor(s, word)
            expected = 0
            if (counts(s) > 0 .and. counts(sp) > 0) then
              if (s .le. sp) expected = 1
            endif
            found = .false.
            do b = 1, M%nblocks
              if (M%blocks(b)%srow .eq. sp .and. M%blocks(b)%scol .eq. s)       &
              &  found = .true.
            enddo
            write (label, '(a,i0,a,i0,a,i0,a,i0,a,i0)') 'pattern ', p,         &
            &  ' word ', word, ' herm ', herms(h), ' sty ', stys(sc),           &
            &  ' pair (row,col) ', sp
            call check(merge(1, 0, found) .eq. expected,                         &
            &          trim(label)//': expected pair present')
          enddo

          ! Unused block slots must be cleaned out.
          do b = M%nblocks + 1, 8
            write (label, '(a,i0,a,i0,a,i0,a,i0,a,i0)') 'pattern ', p,          &
            &  ' word ', word, ' herm ', herms(h), ' sty ', stys(sc),           &
            &  ' unused slot ', b
            call check(.not. allocated(M%blocks(b)%A),                          &
            &          trim(label)//': A not allocated')
          enddo
          enddo
        enddo
      enddo
    enddo
  end subroutine test_construction
  !----------------------------------------------------------------------------
  subroutine test_reinit()
    !---------------------------------------------------------------------------
    ! Repeated init on the same object must discard the previous state
    !  cleanly.
    !
    ! Scenario: start from the TR-broken pattern with a symmetric matrix
    !  of word 0, where the block count equals the number of populated
    !  sectors. Re-init with the EV8 pattern and word 7: that word pairs
    !  every populated sector {0,2,4,6} with an empty partner ({7,5,3,1}),
    !  so the block list must come out empty and no block storage may
    !  survive. Finally rebuild with a word-5 matrix of an anti-Hermitian
    !  operator to verify the list and the symmetry word are restored.
    !---------------------------------------------------------------------------
    type(block_matrix) :: M
    integer   :: b, nexp
    character(len=120) :: label

    call M%init(patterns(2, :), 0, HERMITIAN, STY_EVEN, TAU_EVEN)
    nexp = count(patterns(2, :) > 0)
    call check(M%nblocks .eq. nexp, 'reinit: symmetric word-0 block count')

    call M%init(patterns(1, :), 7, HERMITIAN, STY_ODD, TAU_EVEN)
    call check(M%n .eq. sum(patterns(1, :)), 'reinit: n updated')
    call check(M%nblocks .ge. 0, 'reinit: nblocks after shrink')
    ! Word 7 couples every populated sector to a different partner; with the
    !  EV8 pattern only sectors {0,2,4,6} are populated, hence pairs
    !  {0,7},{2,5},{4,3},{6,1}: none has both partners populated, so zero
    !  blocks survive.
    do b = 1, 8
      write (label, '(a,i0)') 'reinit block ', b
      call check(.not. allocated(M%blocks(b)%A), trim(label)//': A deallocated')
    enddo
    write (label, '(a,i0,a,i0)') 'reinit: word ', 7, ' EV8 pattern'
    call check(M%nblocks .eq. 0, trim(label)//': no surviving pairs')

    ! And back to the full pattern, checking the list is rebuilt.
    call M%init(patterns(2, :), 5, ANTIHERMITIAN, STY_EVEN, TAU_EVEN)
    call check(M%nblocks .gt. 0, 'reinit: blocks rebuilt')
    call check(M%symmetry .eq. 5, 'reinit: word updated')
    call check(M%kind .eq. KIND_ANTISYMMETRIC, 'reinit: derived kind updated')
  end subroutine test_reinit
  !----------------------------------------------------------------------------
  subroutine test_sector_of()
    !---------------------------------------------------------------------------
    ! Verify sector_of, the global-index-to-sector map, on the sparse
    !  pattern with interior empty sectors.
    !
    ! Coverage: the start, middle and end of every populated sector (the
    !  empty-sector boundary cases included), out-of-range indices (which
    !  must return the sentinel -1) and an exhaustive sweep over all valid
    !  indices, each of which must fall inside the bounds of the sector it
    !  is mapped to.
    !---------------------------------------------------------------------------
    type(block_matrix) :: M
    integer :: b, s, i
    logical :: inrange

    ! TR-broken pattern with interior empty sectors.
    call M%init(patterns(3, :), 0, HERMITIAN, STY_EVEN, TAU_EVEN)

    do b = 1, M%nblocks
      s = M%blocks(b)%scol
      ! Start, middle and end of the sector must map back to the sector,
      !  also when neighbouring sectors are empty.
      do i = M%st(s), M%st(s) + max(0, M%st(s + 1) - M%st(s)) - 1,              &
      &    max(1, M%st(s + 1) - M%st(s) - 1)
        call check(M%sector_of(i) .eq. s, 'sector_of: interior points')
      enddo
    enddo

    ! Out-of-range indices return the sentinel.
    call check(M%sector_of(-1) .eq. -1, 'sector_of: negative index sentinel')
    if (M%n .gt. 0) then
      call check(M%sector_of(M%n) .ne. -1, 'sector_of: i = n valid')
      call check(M%sector_of(M%n + 1) .eq. -1, 'sector_of: i = n + 1 sentinel')
    endif

    ! Every valid index maps to the sector containing it.
    inrange = .true.
    do i = 1, M%n
      s = M%sector_of(i)
      inrange = inrange .and. s .ge. 0 .and. s .le. 7
      inrange = inrange .and. i .ge. M%st(s) .and. i .lt. M%st(s + 1)
    enddo
    call check(inrange, 'sector_of: all indices in range')
  end subroutine test_sector_of
  !----------------------------------------------------------------------------
  subroutine test_fill_blocks()
    !---------------------------------------------------------------------------
    ! Verify block population through the block-wise callback over the
    !  full cross product of patterns, symmetry words and kinds.
    !
    ! The probed callback overwrites each block with values identifying
    !  the sector pair and the local element, offset by the integer
    !  carried in params. Verified per case:
    !   *) the callback runs exactly once per stored block, and only for
    !      the stored sector pairs, which must match the blocks' srow/scol
    !   *) the storage handed to the callback has the sector-pair shape
    !   *) the stored content equals the callback's values everywhere:
    !      the fill overwrites the pollution written before the call
    !   *) a degenerate empty block list leaves the callback uncalled
    !---------------------------------------------------------------------------
    type(block_matrix) :: M
    integer :: p, word, h, s, sc, b, r, c, mrow, ncol, sumseen
    integer :: herms(2), stys(2)
    real(8) :: offset
    logical :: match
    character(len=160) :: label, blabel

    herms = [HERMITIAN, ANTIHERMITIAN]
    stys = [STY_EVEN, STY_ODD]
    offset = 7.0d0

    do p = 1, NPAT
      do word = 0, 7
        do h = 1, 2
          do sc = 1, 2
          write (label, '(a,i0,a,i0,a,i0,a,i0)') 'pattern ', p, ' word ', word,  &
          &  ' herm ', herms(h), ' sty ', stys(sc)
          cur_counts(0:7) = patterns(p, 1:8)
          cur_label = trim(label)

          call M%init(patterns(p, :), word, herms(h), stys(sc), TAU_EVEN)

          ! Pollution: every fill must overwrite regardless of prior content.
          do b = 1, M%nblocks
            M%blocks(b)%A = -12345.0d0
          enddo

          nblockcalls = 0
          seen = 0
          call M%fill_blocks(fill_block_probed, int(offset))

          ! Exactly the stored blocks, each once: the counter bounds the
          !  total, the per-block seen entries pin the sector pairs.
          call check(nblockcalls .eq. M%nblocks,                               &
          &          trim(label)//': one call per stored block')
          sumseen = sum(seen)
          call check(sumseen .eq. M%nblocks,                                    &
          &          trim(label)//': no calls outside the list')
          do b = 1, M%nblocks
            write (blabel, '(a,i0)') trim(label)//' block ', b
            call check(seen(M%blocks(b)%srow, M%blocks(b)%scol) .eq. 1,       &
            &          trim(blabel)//': called for its sector pair')
          enddo

          ! Content: every element must carry the callback's value.
          do b = 1, M%nblocks
            mrow = size(M%blocks(b)%A, 1)
            ncol = size(M%blocks(b)%A, 2)
            match = .true.
            do r = 1, mrow
              do c = 1, ncol
                match = match                                                &
                &  .and. (M%blocks(b)%A(r, c) .eq.                            &
                &          block_val(M%blocks(b)%srow, M%blocks(b)%scol,      &
                &                      r, c, offset))
              enddo
            enddo
            write (blabel, '(a,i0)') trim(label)//' block ', b
            call check(match, trim(blabel)//': content overwritten everywhere')
          enddo
          enddo
        enddo
      enddo
    enddo
  end subroutine test_fill_blocks
  !----------------------------------------------------------------------------
  subroutine test_goodqn()
    !---------------------------------------------------------------------------
    ! Verify the good-quantum-number mask of design section 2b.
    !
    ! Over the full cross product of patterns, physical words, kinds and
    !  masks (4 = only Tz good, 5 = Tz and q(Rz) good, 7 = the sector
    !  gradings all good, without any time-simplex bit):
    !   *) the mask is stored on the object and the physical word survives
    !   *) blocks pair as srow = IEOR(scol, AND(word, goodqn)) and the
    !      block count follows the masked pairing as in test_construction
    !   *) a masked construction stores exactly the block list of the
    !      unmasked construction with the effective word
    !
    ! Dedicated scenario - the core of design section 2b: the parity-broken
    !  pattern with an odd-parity operator (word 2). Mask 5 (parity not
    !  good) gives the four diagonal blocks of the merged sectors
    !  0, 1, 4, 5; the all-good mask pairs every populated sector into the
    !  empty odd-parity sectors and stores nothing at all.
    !---------------------------------------------------------------------------
    type(block_matrix) :: M, Meff
    integer :: p, word, h, s, sc, q, masks(4), b, sp, sumexp
    integer :: herms(2), stys(2)
    character(len=160) :: label

    herms = [HERMITIAN, ANTIHERMITIAN]
    stys = [STY_EVEN, STY_ODD]
    masks = [4, 5, 7, 13]

    do p = 1, NPAT
      do word = 0, 7
        do q = 1, 4
          do h = 1, 2
            do sc = 1, 2
            write (label, '(a,i0,a,i0,a,i0,a,i0,a,i0)') 'pattern ', p,         &
            &  ' word ', word, ' mask ', masks(q), ' herm ', herms(h),          &
            &  ' sty ', stys(sc)
            call M%init(patterns(p, :), word, herms(h), stys(sc), TAU_EVEN,          &
            &          goodqn=masks(q))

            call check(M%goodqn .eq. masks(q), trim(label)//': mask stored')
            call check(M%symmetry .eq. word,                                    &
            &          trim(label)//': physical word stored')

            ! The masked pairing word governs the block list.
            sumexp = 0
            do s = 0, 7
              sp = ieor(s, iand(word, masks(q)))
              if (patterns(p, s + 1) .eq. 0) cycle
              if (patterns(p, sp + 1) .eq. 0) cycle
              if (s .gt. sp) cycle
              sumexp = sumexp + 1
            enddo
            call check(M%nblocks .eq. sumexp,                                   &
            &          trim(label)//': expected nblocks')
            do b = 1, M%nblocks
              call check(M%blocks(b)%srow .eq.                                  &
              &          ieor(M%blocks(b)%scol, iand(word, masks(q))),           &
              &          trim(label)//': srow = IEOR(scol, masked word)')
            enddo

            ! Equivalence: the block list equals that of the unmasked
            !  matrix built with the effective word.
            call Meff%init(patterns(p, :), iand(word, masks(q)), herms(h),      &
            &               stys(sc), TAU_EVEN)
            call check(Meff%nblocks .eq. M%nblocks,                             &
            &          trim(label)//': effective-word nblocks')
            do b = 1, min(M%nblocks, Meff%nblocks)
              call check(Meff%blocks(b)%srow .eq. M%blocks(b)%srow,             &
              &          trim(label)//': effective-word srow')
              call check(Meff%blocks(b)%scol .eq. M%blocks(b)%scol,             &
              &          trim(label)//': effective-word scol')
              call check(size(Meff%blocks(b)%A, 1) .eq. size(M%blocks(b)%A, 1)  &
              &     .and. size(Meff%blocks(b)%A, 2) .eq. size(M%blocks(b)%A, 2), &
              &          trim(label)//': effective-word shapes')
            enddo
            enddo
          enddo
        enddo
      enddo
    enddo

    ! Default: the omitted mask is 15 (all good, incl. the time-simplex
    !  bit of design 2a), and it equals an explicit 15.
    call M%init(patterns(2, :), 5, HERMITIAN, STY_EVEN, TAU_EVEN)
    call check(M%goodqn .eq. 15, 'goodqn: default mask is 15')
    call Meff%init(patterns(2, :), 5, HERMITIAN, STY_EVEN, TAU_EVEN, goodqn=15)
    call check(Meff%nblocks .eq. M%nblocks, 'goodqn: default nblocks equal')

    ! Core scenario of design section 2b: the parity-broken pattern with
    !  an odd-parity operator (word 2). Parity not good (mask 5): diagonal
    !  blocks inside the merged sectors 0, 1, 4, 5.
    call M%init(patterns(7, :), 2, HERMITIAN, STY_EVEN, TAU_EVEN, goodqn=5)
    call check(M%nblocks .eq. 4, 'goodqn: merged diagonal blocks')
    do b = 1, M%nblocks
      call check(M%blocks(b)%srow .eq. M%blocks(b)%scol,                        &
      &          'goodqn: diagonal within merged blocks')
      call check(patterns(7, M%blocks(b)%srow + 1) .gt. 0,                      &
      &          'goodqn: diagonal block is populated')
    enddo

    ! All quantum numbers good (mask 7): the physical word pairs every
    !  populated sector into the empty odd-parity sectors and nothing is
    !  stored - empty, which is where a missing mask would silently go
    !  wrong.
    call M%init(patterns(7, :), 2, HERMITIAN, STY_EVEN, TAU_EVEN, goodqn=7)
    call check(M%nblocks .eq. 0, 'goodqn: unmasked word gives empty list')
  end subroutine test_goodqn
  !----------------------------------------------------------------------------
  subroutine test_sty()
    !---------------------------------------------------------------------------
    ! Verify the physical classes of design section 2a: the mandatory
    !  Hermiticity and y-time-simplex characteristic, from which init
    !  derives the storage kind.
    !
    ! Over the full cross product of patterns, symmetry words and the
    !  four (herm, sty) class combinations (mask 15):
    !   *) the characteristic is stored verbatim
    !   *) the storage kind is derived as kind = herm * sty
    !   *) no block structure: bounds, block count, sector pairs and
    !      shapes of the block list are identical for all four class
    !      combinations - the classes select the stored HALF (the real
    !      part or the imaginary part of the matrix elements), never a
    !      block
    !
    ! Completeness bookkeeping:
    !   *) goodqn bit 3 is stored verbatim - it is the consumer's
    !      completeness criterion (the matrix is the entire operator
    !      iff the bit is set), not a constructor gate
    !---------------------------------------------------------------------------
    type(block_matrix) :: M, Mref
    integer :: p, word, h, sc, b
    integer :: herms(2), stys(2)
    character(len=160) :: label

    herms = [HERMITIAN, ANTIHERMITIAN]
    stys = [STY_EVEN, STY_ODD]

    do p = 1, NPAT
      do word = 0, 7
        do h = 1, 2
          do sc = 1, 2
            write (label, '(a,i0,a,i0,a,i0,a,i0)') 'pattern ', p,              &
            &  ' word ', word, ' herm ', herms(h), ' sty ', stys(sc)
            call Mref%init(patterns(p, :), word, HERMITIAN, STY_EVEN,           &
            &              TAU_EVEN, goodqn=15)
            call M%init(patterns(p, :), word, herms(h), stys(sc), TAU_EVEN,          &
            &          goodqn=15)

            ! The characteristic is stored verbatim, the kind derived.
            call check(M%sty .eq. stys(sc),          &
            &          trim(label)//': characteristic stored')
            call check(M%kind .eq. herms(h)*stys(sc),          &
            &          trim(label)//': kind = herm * sty')

            ! No block structure: the classes never touch the block
            !  list - they select the stored half, not a block.
            call check(M%n .eq. Mref%n, trim(label)//': n unchanged')
            call check(all(M%st .eq. Mref%st),                                  &
            &          trim(label)//': bounds unchanged')
            call check(M%nblocks .eq. Mref%nblocks,                             &
            &          trim(label)//': nblocks unchanged')
            do b = 1, min(M%nblocks, Mref%nblocks)
              call check(M%blocks(b)%srow .eq. Mref%blocks(b)%srow,             &
              &          trim(label)//': srow unchanged')
              call check(M%blocks(b)%scol .eq. Mref%blocks(b)%scol,             &
              &          trim(label)//': scol unchanged')
              call check(size(M%blocks(b)%A, 1) .eq. size(Mref%blocks(b)%A, 1)  &
              &     .and. size(M%blocks(b)%A, 2) .eq. size(Mref%blocks(b)%A, 2),&
              &          trim(label)//': shapes unchanged')
            enddo
          enddo
        enddo
      enddo
    enddo

    ! The mask is stored verbatim, bit 3 included: the characteristic is
    !  not gated by it (a classifiable operator keeps its classes in
    !  every build; bit 3 only tells consumers whether the stored half
    !  is the complete operator).
    call M%init(patterns(2, :), 5, ANTIHERMITIAN, STY_ODD, TAU_EVEN, goodqn=7)
    call check(M%sty .eq. STY_ODD, 'sty: bit 3 clear keeps characteristic')
    call check(M%kind .eq. KIND_SYMMETRIC,                                      &
    &          'sty: bit 3 clear keeps derived kind')
    call check(M%goodqn .eq. 7, 'sty: bit 3 stored clear (mask 7)')
    call M%init(patterns(2, :), 5, ANTIHERMITIAN, STY_ODD, TAU_EVEN, goodqn=13)
    call check(M%goodqn .eq. 13, 'sty: bit 3 stored set (mask 13)')
  end subroutine test_sty
  !----------------------------------------------------------------------------
  subroutine test_dense_expansion()
    !---------------------------------------------------------------------------
    ! Verify the partner-reconstructing dense expansion over the full
    !  cross product of patterns, symmetry words, class combinations and
    !  masks 4, 5, 7, 13.
    !
    ! Every matrix is populated through the probed block callback with
    !  deterministic values and its dense expansion compared element by
    !  element against a hand-scattered reference:
    !   *) shape (n, n), including the empty basis
    !   *) every stored block sits at its global position carrying the
    !      callback's exact value
    !   *) partners are reconstructed at the transposed position with
    !      the derived kind sign herm * sty (bitwise, since the transpose
    !      reassigns the same values); diagonal blocks are not mirrored
    !   *) every element outside stored blocks and their partners is
    !      exactly zero, so selection-rule holes survive the expansion
    !---------------------------------------------------------------------------
    type(block_matrix) :: M
    real(8), allocatable :: D(:, :), Rref(:, :)
    integer :: p, word, h, sc, q, masks(4), b, r, c, mrow, ncol
    integer :: i, j, knd
    integer :: herms(2), stys(2)
    real(8) :: offset
    logical :: match
    character(len=160) :: label

    herms = [HERMITIAN, ANTIHERMITIAN]
    stys = [STY_EVEN, STY_ODD]
    masks = [4, 5, 7, 13]
    offset = 11.0d0

    do p = 1, NPAT
      do word = 0, 7
        do h = 1, 2
          do sc = 1, 2
          do q = 1, 4
            knd = herms(h)*stys(sc)
            write (label, '(a,i0,a,i0,a,i0,a,i0,a,i0)') 'pattern ', p,         &
            &  ' word ', word, ' herm ', herms(h), ' sty ', stys(sc),           &
            &  ' mask ', masks(q)
            cur_counts(0:7) = patterns(p, 1:8)
            cur_label = trim(label)

            call M%init(patterns(p, :), word, herms(h), stys(sc), TAU_EVEN,          &
            &          goodqn=masks(q))
            call M%fill_blocks(fill_block_probed, int(offset))

            D = M%dense()

            ! Shape: always (n, n), also for the empty basis.
            call check(size(D, 1) .eq. M%n, trim(label)//': shape (n, n)')
            call check(size(D, 2) .eq. M%n, trim(label)//': shape (n, n)')

            ! Hand-scattered reference: stored blocks at their global
            !  positions, partners with the derived kind sign, zero
            !  everywhere else.
            allocate(Rref(M%n, M%n))
            Rref = 0.0d0
            do b = 1, M%nblocks
              mrow = size(M%blocks(b)%A, 1)
              ncol = size(M%blocks(b)%A, 2)
              do r = 1, mrow
                do c = 1, ncol
                  Rref(M%blocks(b)%is + r - 1, M%blocks(b)%js + c - 1)        &
                  & = block_val(M%blocks(b)%srow, M%blocks(b)%scol, r, c,    &
                  &             offset)
                  if (M%blocks(b)%srow .ne. M%blocks(b)%scol) then
                    Rref(M%blocks(b)%js + c - 1, M%blocks(b)%is + r - 1)      &
                    & = knd*block_val(M%blocks(b)%srow,                        &
                    &                M%blocks(b)%scol, r, c, offset)
                  endif
                enddo
              enddo
            enddo

            ! The expansion equals the reference exactly.
            match = .true.
            do i = 1, M%n
              do j = 1, M%n
                match = match .and. (D(i, j) .eq. Rref(i, j))
              enddo
            enddo
            call check(match, trim(label)//': dense equals reference')
            deallocate(Rref)
          enddo
          enddo
        enddo
      enddo
    enddo
  end subroutine test_dense_expansion
  !----------------------------------------------------------------------------
  subroutine test_rotation()
    !---------------------------------------------------------------------------
    ! Verify the basis rotations of design section 6a over the full cross
    !  product of patterns, symmetry words, class combinations and a
    !  representative set of good-quantum-number masks (15 unmasked, the
    !  parity-masked 5, 7 and 13 of the dense tests - so the unmasked
    !  pairing and the diagonal parity-broken case are both exercised).
    !
    ! Every case fills the matrix through the probed block callback with
    !  deterministic values and builds a random orthogonal rotation (one
    !  hashed Gram-Schmidt block per populated sector, handed through
    !  set_sector). Judgments, per design section 8:
    !   *) the identity rotation is an exact no-op, built both by init
    !      and extracted from a full identity array by init_from_dense
    !   *) a rotated matrix keeps every metadata field and its block
    !      list still satisfies the construction invariants
    !   *) the rotated storage agrees with the dense reference
    !      C^T dense(M) C within reassociation tolerance
    !   *) the round trip through the sector-wise transposed rotation
    !      recovers the original numbers
    !   *) the traces of the diagonal blocks are invariant (word 0)
    !
    ! A closing judgment per case, on a partner-consistent operand
    !  filled through a block callback as a symmetric (kind +1) or antisymmetric
    !  (kind -1) function of the global indices: after rotation the
    !  dense expansion obeys D(gj, gi) = kind * D(gi, gj) - the kind
    !  partner relation survives the rotation, for both kinds.
    !---------------------------------------------------------------------------
    type(block_matrix) :: M
    type(sym_rotation) :: Rident, Rrand, Rin
    real(8), allocatable :: D0(:, :), Drot(:, :), Dref(:, :), C(:, :)
    real(8), allocatable :: Ublk(:, :), tr_before(:)
    integer :: p, word, h, sc, q, s, b, k, i, knd, sumexp, sp
    integer :: herms(2), stys(2), masks(4)
    real(8), parameter :: tol = 1.0d-8
    real(8) :: offset, dev, tr_after
    character(len=160) :: label

    herms = [HERMITIAN, ANTIHERMITIAN]
    stys = [STY_EVEN, STY_ODD]
    masks = [15, 5, 7, 13]
    offset = 11.0d0

    do p = 1, NPAT
      do word = 0, 7
        do h = 1, 2
          do sc = 1, 2
          do q = 1, 4
            knd = herms(h)*stys(sc)
            write (label, '(a,i0,a,i0,a,i0,a,i0,a,i0)') 'pattern ', p,        &
            &  ' word ', word, ' herm ', herms(h), ' sty ', stys(sc),           &
            &  ' mask ', masks(q)
            cur_counts(0:7) = patterns(p, 1:8)
            cur_label = trim(label)

            call M%init(patterns(p, :), word, herms(h), stys(sc), TAU_EVEN,          &
            &          goodqn=masks(q))
            cur_st = M%st
            cur_knd = knd
            call M%fill_blocks(fill_block_probed, int(offset))
            D0 = M%dense()

            ! Identity rotation through init: an exact no-op.
            call Rident%init(patterns(p, :))
            call M%rotate(Rident)
            Drot = M%dense()
            call check(all(Drot .eq. D0),                                      &
            &          trim(label)//': identity init exact no-op')

            ! Identity rotation extracted from a full identity array.
            if (allocated(C)) deallocate(C)
            allocate(C(M%n, M%n))
            C = 0.0d0
            do i = 1, M%n
              C(i, i) = 1.0d0
            enddo
            call Rident%init_from_dense(patterns(p, :), C)
            deallocate(C)
            call M%rotate(Rident)
            Drot = M%dense()
            call check(all(Drot .eq. D0),                                      &
            &          trim(label)//': identity init_from_dense exact no-op')

            ! A random orthogonal rotation, one block per populated sector.
            call Rrand%init(patterns(p, :))
            do s = 0, 7
              k = Rrand%st(s + 1) - Rrand%st(s)
              if (k .eq. 0) cycle
              Ublk = random_orthogonal(k, 100*s + 7*p)
              call Rrand%set_sector(s, Ublk)
            enddo
            C = dense_of_rotation(Rrand)
            Dref = matmul(transpose(C), matmul(D0, C))

            ! Diagonal-block traces before the rotation (word 0: every
            !  stored block is square and diagonal in sector space).
            if (word .eq. 0) then
              allocate(tr_before(M%nblocks))
              do b = 1, M%nblocks
                tr_before(b) = 0.0d0
                do i = 1, min(size(M%blocks(b)%A, 1),                           &
                &             size(M%blocks(b)%A, 2))
                  tr_before(b) = tr_before(b) + M%blocks(b)%A(i, i)
                enddo
              enddo
            endif

            call M%rotate(Rrand)

            ! Every metadata field is untouched, and the block list still
            !  satisfies the construction invariants of that metadata.
            call check(M%symmetry .eq. word,                                    &
            &          trim(label)//': symmetry word kept')
            call check(M%kind .eq. knd,                                         &
            &          trim(label)//': derived kind kept')
            call check(M%sty .eq. stys(sc),          &
            &          trim(label)//': characteristic kept')
            call check(M%goodqn .eq. masks(q),                                  &
            &          trim(label)//': goodqn mask kept')
            call check(M%n .eq. sum(cur_counts),                                &
            &          trim(label)//': total size kept')
            sumexp = 0
            do s = 0, 7
              sp = ieor(s, iand(word, masks(q)))
              if (cur_counts(s) .eq. 0) cycle
              if (cur_counts(sp) .eq. 0) cycle
              if (s .gt. sp) cycle
              sumexp = sumexp + 1
            enddo
            call check(M%nblocks .eq. sumexp,                                   &
            &          trim(label)//': block count kept')
            do b = 1, M%nblocks
              call check(M%blocks(b)%srow                                       &
              &          .eq. ieor(M%blocks(b)%scol, iand(word, masks(q))),     &
              &          trim(label)//': block pairing kept')
              call check(M%blocks(b)%is .eq. M%st(M%blocks(b)%srow),            &
              &          trim(label)//': row offset kept')
              call check(M%blocks(b)%js .eq. M%st(M%blocks(b)%scol),            &
              &          trim(label)//': col offset kept')
              call check(size(M%blocks(b)%A, 1)                                 &
              &          .eq. cur_counts(M%blocks(b)%srow),                     &
              &          trim(label)//': row shape kept')
              call check(size(M%blocks(b)%A, 2)                                 &
              &          .eq. cur_counts(M%blocks(b)%scol),                     &
              &          trim(label)//': col shape kept')
            enddo

            ! The rotated storage equals the dense reference.
            Drot = M%dense()
            dev = 0.0d0
            if (M%n .gt. 0) dev = maxval(abs(Drot - Dref))
            call check(dev .le. tol,                                            &
            &          trim(label)//': rotated equals dense reference')

            ! Diagonal-block traces are invariant.
            if (word .eq. 0) then
              do b = 1, M%nblocks
                tr_after = 0.0d0
                do i = 1, min(size(M%blocks(b)%A, 1),                           &
                &             size(M%blocks(b)%A, 2))
                  tr_after = tr_after + M%blocks(b)%A(i, i)
                enddo
                call check(abs(tr_after - tr_before(b))                        &
                &          .le. tol*max(1.0d0, abs(tr_before(b))),                &
                &          trim(label)//': diagonal-block trace invariant')
              enddo
              deallocate(tr_before)
            endif

            ! Round trip: the sector-wise transposed rotation undoes Rrand.
            call Rin%init(patterns(p, :))
            do s = 0, 7
              if (.not. allocated(Rrand%U(s)%U)) cycle
              call Rin%set_sector(s, transpose(Rrand%U(s)%U))
            enddo
            call M%rotate(Rin)
            Drot = M%dense()
            dev = 0.0d0
            if (M%n .gt. 0) dev = maxval(abs(Drot - D0))
            call check(dev .le. tol,                                            &
            &          trim(label)//': round trip recovers original')

            ! Partner-consistent operand, both kinds: rotating again, the
            !  dense expansion obeys D(gj, gi) = kind * D(gi, gj).
            call M%fill_blocks(fill_block_partner, int(0))
            call M%rotate(Rrand)
            Drot = M%dense()
            dev = 0.0d0
            if (M%n .gt. 0) dev = maxval(abs(Drot - knd*transpose(Drot)))
            call check(dev .le. tol,                                            &
            &          trim(label)//': partner relation survives rotation')
          enddo
          enddo
        enddo
      enddo
    enddo
  end subroutine test_rotation
  !----------------------------------------------------------------------------
  subroutine fill_block_probed(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! block_filler-shaped test callback: counts its invocations, records
    !  the sector pair it was called for, checks the shape of the block
    !  storage it receives against the current pattern (cur_counts) and
    !  overwrites the block with values from block_val, offset by the
    !  integer carried in params.
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(8), intent(out)  :: A(:, :)
    class(*), intent(in)  :: params

    real(8) :: offset
    integer :: r, c, mrow, ncol
    character(len=160) :: label

    offset = 0.0d0
    select type (params)
    type is (integer)
      offset = real(params, 8)
    end select

    nblockcalls = nblockcalls + 1
    seen(srow, scol) = seen(srow, scol) + 1

    label = trim(cur_label)//' callback'
    mrow = size(A, 1)
    ncol = size(A, 2)
    call check(mrow .eq. cur_counts(srow), trim(label)//': row size')
    call check(ncol .eq. cur_counts(scol), trim(label)//': col size')

    do r = 1, mrow
      do c = 1, ncol
        A(r, c) = block_val(srow, scol, r, c, offset)
      enddo
    enddo
  end subroutine fill_block_probed
  !----------------------------------------------------------------------------
  subroutine fill_block_partner(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! block_filler-shaped callback for the partner-consistency judgment of
    !  the rotation test: the block is filled with a symmetric (kind +1)
    !  or antisymmetric (kind -1, per cur_knd) function of the GLOBAL
    !  index pair, through the cur_st bounds of the current case. Such a
    !  matrix satisfies  A(s', s) = kind * A(s, s')^T  globally, over
    !  stored blocks and unstored partners alike.
    !---------------------------------------------------------------------------
    integer, intent(in)   :: srow, scol
    real(8), intent(out)  :: A(:, :)
    class(*), intent(in)  :: params

    integer :: r, c, gi, gj
    real(8) :: val

    do c = 1, size(A, 2)
      gj = cur_st(scol) + c - 1
      do r = 1, size(A, 1)
        gi = cur_st(srow) + r - 1
        if (cur_knd .gt. 0) then
          val = 1.5d0*gi*gj + 0.5d0*(gi + gj)
        else
          val = 1.5d0*(gi - gj)
        endif
        A(r, c) = val
      enddo
    enddo
  end subroutine fill_block_partner
  !----------------------------------------------------------------------------
  function st_of(p, s) result(first)
    !---------------------------------------------------------------------------
    ! The first global index of sector s for the pattern p: the 0-based
    !  twin of the block_matrix st bounds, for the reference arrays.
    !---------------------------------------------------------------------------
    integer, intent(in) :: p, s
    integer :: first, t

    first = 1
    do t = 0, s - 1
      first = first + patterns(p, t + 1)
    enddo
  end function st_of
  !----------------------------------------------------------------------------
  function legacy_hfb_reference(hd, dd, st) result(H)
    !---------------------------------------------------------------------------
    ! The ConstructHFBHamil arithmetic on given dense arrays, replicated
    !  verbatim as the oracle of the supermatrix's dense(): per
    !  superblock pair (sectors B-1 and B, sizes N and N2) the four
    !  diagonal groups h+ / -h- / h- / -h+ and the pairing slots at the
    !  legacy positions, the legacy assignment order kept. Bit-identity
    !  with the composition's dense() is the row-3 gate.
    !---------------------------------------------------------------------------
    real(8), intent(in)  :: hd(:,:), dd(:,:)
    integer, intent(in)  :: st(0:8)
    real(8), allocatable :: H(:,:)

    integer :: B, N, N2, T, si, sb

    allocate(H(2*(st(8) - 1), 2*(st(8) - 1))) ; H = 0.0d0

    si = 0 ; sb = 0
    do B = 1, 8, 2
      N = st(B) - st(B-1)
      if (N .eq. 0) cycle
      N2 = st(B+1) - st(B)
      T = N + N2

      ! SP hamil, blocks 1 and 2
      H(sb+1 : sb+N, sb+1 : sb+N) = hd(si+1 : si+N, si+1 : si+N)
      H(sb+N+1 : sb+N+N2, sb+N+1 : sb+N+N2) = &
      &   -hd(si+N+1 : si+N+N2, si+N+1 : si+N+N2)
      H(sb+N+N2+1 : sb+N+2*N2, sb+N+N2+1 : sb+N+2*N2) = &
      &    hd(si+N+1 : si+N+N2, si+N+1 : si+N+N2)
      H(sb+N+2*N2+1 : sb+2*T, sb+N+2*N2+1 : sb+2*T) = &
      &   -hd(si+1 : si+N, si+1 : si+N)

      ! the gaps, blocks 1 and 2
      H(sb+1 : sb+N, sb+N+1 : sb+2*N) = dd(si+1 : si+N, si+N2+1 : si+N2+N)
      H(sb+N+1 : sb+2*N, sb+1 : sb+N) = dd(si+1 : si+N, si+N2+1 : si+N2+N)
      H(sb+2*N+1 : sb+2*N+N2, sb+2*N+N2+1 : sb+2*N+2*N2) = &
      &    dd(si+N+1 : si+N+N2, si+1 : si+N2)
      H(sb+2*N+N2+1 : sb+2*N+2*N2, sb+2*N+1 : sb+2*N+N2) = &
      &    dd(si+N+1 : si+N+N2, si+1 : si+N2)

      si = si + N + N2
      sb = sb + 2*N + 2*N2
    enddo
  end function legacy_hfb_reference

  function random_orthogonal(k, seed) result(U)
    !---------------------------------------------------------------------------
    ! Deterministic pseudo-random orthogonal block: hashed columns through
    !  modified Gram-Schmidt, re-orthogonalised once for numerical
    !  quality, with a unit-vector fallback against degenerate hashes.
    !  No library dependency - this suite links nothing but the module.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Input:
    !   k    : the block size
    !   seed : deterministic variation between callers
    ! Result:
    !   U    : a (k, k) orthogonal block
    !---------------------------------------------------------------------------
    integer, intent(in) :: k
    integer, intent(in) :: seed
    real(8) :: U(k, k)

    real(8) :: v(k), nrm, prj
    integer :: c, r, rr, pass, j

    if (k .eq. 0) return

    do c = 1, k
      do r = 1, k
        U(r, c) = cos(0.37d0*(seed + 7*c + 61*r))
      enddo
    enddo

    do pass = 1, 2
      do c = 1, k
        v = U(:, c)
        do rr = 1, c - 1
          prj = dot_product(U(:, rr), v)
          v = v - prj*U(:, rr)
        enddo
        nrm = sqrt(dot_product(v, v))
        if (nrm .lt. 1.0d-8) then
          ! Degenerate hash column: fall back to a unit vector outside the
          !  span built so far - one always exists while c <= k.
          do j = 1, k
            v = 0.0d0
            v(j) = 1.0d0
            do rr = 1, c - 1
              prj = dot_product(U(:, rr), v)
              v = v - prj*U(:, rr)
            enddo
            nrm = sqrt(dot_product(v, v))
            if (nrm .gt. 0.1d0) exit
          enddo
        endif
        U(:, c) = v/nrm
      enddo
    enddo
  end function random_orthogonal
  !----------------------------------------------------------------------------
  function dense_of_rotation(R) result(C)
    !---------------------------------------------------------------------------
    ! The full n x n array of a sym_rotation: the sector-diagonal blocks
    !  at their global positions, zero elsewhere - the array a consumer
    !  would own in the basis_transform convention (columns are the new
    !  basis vectors expressed in the old basis).
    !---------------------------------------------------------------------------
    type(sym_rotation), intent(in) :: R
    real(8), allocatable :: C(:, :)

    integer :: s

    allocate(C(R%n, R%n))
    C = 0.0d0
    do s = 0, 7
      if (.not. allocated(R%U(s)%U)) cycle
      C(R%st(s):R%st(s + 1) - 1, R%st(s):R%st(s + 1) - 1) = R%U(s)%U
    enddo
  end function dense_of_rotation
  !----------------------------------------------------------------------------
  pure function block_val(srow, scol, i, j, offset) result(val)
    !---------------------------------------------------------------------------
    ! Deterministic value identifying a block element: distinct for each
    !  combination of sector pair, local element and offset, so any
    !  misrouting of a fill shows up as a content mismatch. Kept an exact
    !  multiple of 1/2 so equality comparisons are exact.
    !---------------------------------------------------------------------------
    integer, intent(in) :: srow, scol, i, j
    real(8), intent(in) :: offset
    real(8)             :: val

    val = offset + 8.0d0*srow + 64.0d0*scol + i + 512.0d0*j
  end function block_val
  !----------------------------------------------------------------------------
  subroutine test_full_trace()
    !---------------------------------------------------------------------------
    ! The honest-trace contract of D-7 (design 15.8 amendment of
    !  2026-11-20): full_trace returns the physical trace of the honest
    !  operator - over the T-doubled basis when goodqn bit 4 is set,
    !      Tr_full = Tr_stored + tau * conj(Tr_stored),
    !  the plain complex diagonal sum otherwise - and refuses folded
    !  composites (refusal scenario 9 drives the guard).
    !
    ! Judgments, on word-0 matrices with the diagonal blocks filled to
    !  known values (the trace rests entirely in srow = scol blocks):
    !  *) bit 4 set, TAU_EVEN + STY_EVEN: twice the stored diagonal sum;
    !  *) bit 4 set, TAU_ODD + STY_EVEN: 0 - vanishes by time-oddness;
    !  *) bit 4 set, TAU_ODD + STY_ODD: 2 i times the stored sum (ts = i s
    !     conjugates to -i s, tau = -1 mirrors it back);
    !  *) bit 4 clear: the plain complex sum, tau immaterial;
    !  *) a signature-flipping word on the fully populated pattern stores
    !     no diagonal blocks at all: the trace is 0 by selection rules,
    !     whichever way the scenario bit reads.
    !---------------------------------------------------------------------------
    type(block_matrix) :: M
    integer :: b, i, mrows
    real(8) :: sdiag
    complex(8) :: tr, texp

    ! A diagonal-filled word-0 matrix over the EV8-like pattern, with the
    !  scenario bit set (mask 31).
    call M%init(patterns(1, :), 0, HERMITIAN, STY_EVEN, TAU_EVEN,             &
    &           goodqn=31)
    sdiag = 0.0d0
    do b = 1, M%nblocks
      mrows = size(M%blocks(b)%A, 1)
      do i = 1, mrows
        M%blocks(b)%A(i, i) = 2.0d0*i
        sdiag = sdiag + M%blocks(b)%A(i, i)
      enddo
    enddo

    tr = M%full_trace()
    texp = 2.0d0*cmplx(sdiag, 0.0d0, 8)
    call check(abs(tr - texp) .le. 1.0d-13,                                     &
    &          'full_trace: bit 4 set, TAU_EVEN doubles the real sum')
    call check(M%tau .eq. TAU_EVEN .and. .not. M%TR_composite,                        &
    &          'full_trace: tau and TR_composite metadata stored verbatim')

    ! Same matrix, TAU_ODD: the doubled trace mirrors itself away.
    call M%init(patterns(1, :), 0, HERMITIAN, STY_EVEN, TAU_ODD,              &
    &           goodqn=31)
    do b = 1, M%nblocks
      mrows = size(M%blocks(b)%A, 1)
      do i = 1, mrows
        M%blocks(b)%A(i, i) = 2.0d0*i
      enddo
    enddo
    tr = M%full_trace()
    call check(abs(tr) .le. 1.0d-13,                                            &
    &          'full_trace: bit 4 set, TAU_ODD vanishes on the real half')

    ! STY_ODD storage with TAU_ODD: the complex diagonal is i x the stored
    !  numbers and the mirror doubles it.
    call M%init(patterns(1, :), 0, HERMITIAN, STY_ODD, TAU_ODD,                &
    &           goodqn=31)
    sdiag = 0.0d0
    do b = 1, M%nblocks
      mrows = size(M%blocks(b)%A, 1)
      do i = 1, mrows
        M%blocks(b)%A(i, i) = 2.0d0*i
        sdiag = sdiag + M%blocks(b)%A(i, i)
      enddo
    enddo
    tr = M%full_trace()
    texp = (0.0d0, 2.0d0)*cmplx(sdiag, 0.0d0, 8)
    call check(abs(tr - texp) .le. 1.0d-13,                                     &
    &          'full_trace: bit 4 set, TAU_ODD + STY_ODD doubles 2 i')

    ! Bit 4 clear (default mask 15): no doubling, tau immaterial.
    call M%init(patterns(1, :), 0, HERMITIAN, STY_ODD, TAU_ODD)
    do b = 1, M%nblocks
      mrows = size(M%blocks(b)%A, 1)
      do i = 1, mrows
        M%blocks(b)%A(i, i) = 2.0d0*i
      enddo
    enddo
    tr = M%full_trace()
    texp = (0.0d0, 1.0d0)*cmplx(sdiag, 0.0d0, 8)
    call check(abs(tr - texp) .le. 1.0d-13,                                      &
    &          'full_trace: bit 4 clear returns the plain trace')

    ! A signature-flipping word on the fully populated pattern: cross blocks
    !  only, no srow = scol block exists, the contract finds zero.
    call M%init(patterns(2, :), 1, HERMITIAN, STY_EVEN, TAU_ODD,               &
    &           goodqn=31)
    tr = M%full_trace()
    call check(abs(tr) .le. 1.0d-13,                                            &
    &          'full_trace: word-1 signature flip gives no diagonal blocks')
  end subroutine test_full_trace

  !----------------------------------------------------------------------------
  subroutine test_antilinear()
    !---------------------------------------------------------------------------
    ! The ANTILINEAR species (D-1 resolution by implementation): init
    !  accepts lin = ANTILINEAR with TR_composite = .true. only, and the
    !  kind rule branches - kind = herm (the antilinear adjoint class),
    !  no sty factor. Judgments, over all four (herm, sty) combinations
    !  and both a sector-diagonal and a signature-flipping word:
    !  *) kind = herm for every combination - in particular a
    !     HERMITIAN x STY_ODD antilinear object stores SYMMETRIC, the
    !     kernel-transpose / mirror oracle's measured kind for the
    !     J_y.T and nabla_y.T composites;
    !  *) sty, lin and TR_composite stored verbatim;
    !  *) the block list is independent of the species: the same word
    !     over the same pattern stores the same sector pairs as the
    !     LINEAR init (the XOR pairing does not read kind).
    !---------------------------------------------------------------------------
    type(block_matrix) :: M, Mref
    type(sym_rotation) :: R
    real(8), allocatable :: D0(:, :), D1(:, :), C(:, :)
    integer :: h, sc, word, p, b, i, j, mrows, ncols
    real(8) :: c_, s_, dev
    integer :: herms(2), stys(2)

    herms = [HERMITIAN, ANTIHERMITIAN]
    stys = [STY_EVEN, STY_ODD]

    do p = 1, 2
      do word = 0, 7, 2
        do h = 1, 2
          do sc = 1, 2
            call M%init(patterns(p, :), word, herms(h), stys(sc), TAU_EVEN,     &
            &           TR_composite=.true., lin=ANTILINEAR)
            call Mref%init(patterns(p, :), word, herms(h), stys(sc), TAU_EVEN)

            call check(M%lin .eq. ANTILINEAR,                                   &
            &   'antilinear: lin stored verbatim')
            call check(M%TR_composite,                                          &
            &   'antilinear: TR_composite stored verbatim')
            call check(M%kind .eq. herms(h),                                    &
            &   'antilinear: kind = herm, no sty factor')
            call check(M%sty .eq. stys(sc),                                     &
            &   'antilinear: sty stored verbatim')
            call check(M%nblocks .eq. Mref%nblocks,                             &
            &   'antilinear: block list independent of the species')
          enddo
        enddo
      enddo
    enddo

    ! Rotation of an ANTILINEAR composite: the bilinear law C^T A C -
    !  the same block arithmetic rotate applies to a linear map, judged
    !  against the independent dense products.
    call M%init(patterns(1, :), 0, HERMITIAN, STY_EVEN, TAU_EVEN,               &
    &           TR_composite=.true., lin=ANTILINEAR)
    do b = 1, M%nblocks
      mrows = size(M%blocks(b)%A, 1)
      ncols = size(M%blocks(b)%A, 2)
      do j = 1, ncols
        do i = 1, mrows
          M%blocks(b)%A(i, j) = 0.1d0*i - 0.05d0*j
        enddo
      enddo
    enddo
    allocate (D0(M%n, M%n))
    D0 = M%dense()
    allocate (C(M%n, M%n))
    C = 0.0d0
    c_ = 0.6d0 ; s_ = 0.8d0
    do i = 1, M%n
      C(i, i) = 1.0d0
    enddo
    C(1, 1) = c_ ; C(1, 2) = -s_
    C(2, 1) = s_ ; C(2, 2) = c_
    call R%init_from_dense(patterns(1, :), C)
    call M%rotate(R)
    allocate (D1(M%n, M%n))
    D1 = M%dense()
    D0 = matmul(transpose(C), matmul(D0, C))
    dev = maxval(abs(D1 - D0))
    deallocate (D0, D1, C)
    call check(dev .le. 1.0d-13,                                               &
    &          'antilinear: rotate applies the bilinear law C^T A C')
  end subroutine test_antilinear

  !----------------------------------------------------------------------------
  subroutine test_init_pair()
    !---------------------------------------------------------------------------
    ! The two-blocks-at-a-time rotation constructor (design 6a, the
    !  calcJ2andBelyaev_HFB consumer migration): init_pair(hf, s, C)
    !  builds the identity rotation with the pair (s, IEOR(s,1)) taken
    !  from the dense C. Judgments:
    !  *) the pair's blocks are C's diagonal sub-blocks (a plane rotation
    !     embedded in the sector-0 block is reproduced exactly);
    !  *) the pair's coupling sub-blocks of a sector-diagonal C pass;
    !  *) sectors outside the pair stay the identity;
    !  *) a one-sided pair (partner sector empty) takes the single block.
    !  The refusal of a C that MIXES the pair is driven by the companion
    !  refusal program (scenario 12).
    !---------------------------------------------------------------------------
    type(sym_rotation) :: R, Rref
    real(8), allocatable :: C(:, :), U8(:, :)
    integer :: hf(8), i, j
    real(8) :: c_, s_

    ! Pattern 7: sectors 0 and 1 populated (the Kramers pair), plus 4, 5.
    hf = patterns(7, :)

    ! A plane rotation embedded in sector 0's 8x8 block.
    c_ = 0.6d0 ; s_ = 0.8d0   ! exact on the grid of 1/2 multiples? no -
                              ! orthonormal to 1e-16, tolerance 1e-12
    allocate(U8(8, 8)) ; U8 = 0.0d0
    do i = 1, 8
      U8(i, i) = 1.0d0
    enddo
    U8(1, 1) = c_ ; U8(1, 2) = s_
    U8(2, 1) = -s_ ; U8(2, 2) = c_

    ! C: identity outside sector 0, U8 in it - sector-diagonal.
    allocate(C(sum(hf), sum(hf)))
    C = 0.0d0
    do i = 1, sum(hf)
      C(i, i) = 1.0d0
    enddo
    C(1:8, 1:8) = U8

    call R%init_pair(hf, 0, C)
    do i = 1, 8
      do j = 1, 8
        call check(abs(R%U(0)%U(i, j) - U8(i, j)) .le. 1.0d-13,               &
        &          'init_pair: the pair block is C''s diagonal sub-block')
      enddo
    enddo
    call check(maxval(abs(R%U(1)%U - identity_of(6))) .le. 1.0d-14,           &
    &          'init_pair: the empty partner sector stays the identity')
    call check(maxval(abs(R%U(4)%U - identity_of(5))) .le. 1.0d-14,           &
    &          'init_pair: sectors outside the pair stay the identity')

    ! One-sided pair: pattern 1 has sector 0 (12 states) populated,
    !  sector 1 empty; the plane rotation is embedded in a 12x12 block.
    deallocate(C)
    allocate(C(sum(patterns(1, :)), sum(patterns(1, :))))
    C = 0.0d0
    do i = 1, sum(patterns(1, :))
      C(i, i) = 1.0d0
    enddo
    C(1, 1) = c_ ; C(1, 2) = s_
    C(2, 1) = -s_ ; C(2, 2) = c_
    call R%init_pair(patterns(1, :), 0, C)
    call check(maxval(abs(R%U(0)%U - C(1:12, 1:12))) .le. 1.0d-13,            &
    &          'init_pair: one-sided pair takes the populated block')
    call check(.not. allocated(R%U(1)%U),                                     &
    &          'init_pair: the empty partner stays unallocated')

    ! Consistency: the pair constructor reproduces init_from_dense's
    !  object for a fully sector-diagonal C.
    deallocate(C)
    allocate(C(sum(patterns(7, :)), sum(patterns(7, :))))
    C = 0.0d0
    do i = 1, sum(patterns(7, :))
      C(i, i) = 1.0d0
    enddo
    C(1:8, 1:8) = U8
    call Rref%init_from_dense(patterns(7, :), C)
    call R%init_pair(patterns(7, :), 0, C)
    call check(maxval(abs(R%U(0)%U - Rref%U(0)%U)) .le. 1.0d-14,              &
    &          'init_pair: agrees with init_from_dense on the pair')
  end subroutine test_init_pair

  !----------------------------------------------------------------------------
  subroutine test_pair_channel()
    !---------------------------------------------------------------------------
    ! The pair channels (design 16): the derived kind - honest -1, the
    !  exchange antisymmetry; TR-folded +1, the Kramers fold -, the two
    !  names constructing one species, the partner reconstruction of
    !  dense() across the XOR pairs, the word-0 fill contract (the
    !  in-block diagonal vanishes by exchange), the structural zero of
    !  the honest full_trace and the rotation arithmetic - the channel
    !  changes the classification, none of the runtime operations.
    !
    ! The pair init takes no herm dummy, so sty/tau are keyword
    !  arguments. The fills reuse fill_block_partner: a globally
    !  (anti)symmetric matrix per cur_knd satisfies the pair object's
    !  semantic exactly - A(s', s) = kind A(s, s')^T over stored blocks
    !  and unstored partners alike - so the partner checks judge the
    !  whole represented matrix.
    !---------------------------------------------------------------------------
    type(block_matrix) :: M, Mr
    type(sym_rotation) :: R
    real(8), allocatable :: D(:, :), Dr(:, :), C(:, :)
    real(8) :: t, maxdiff
    integer :: p, word, k, b, s, sp, nexp
    character(len=160) :: label

    do p = 1, NPAT
      do word = 0, 7
        do k = 0, 1
          cur_counts(0:7) = patterns(p, 1:8)
          write (label, '(a,i0,a,i0,a,i0)') 'pair pattern ', p,                &
          &     ' word ', word, ' folded ', k
          cur_label = trim(label)

          if (k .eq. 0) then
            call M%init(patterns(p, :), word, sty=STY_EVEN, tau=TAU_EVEN,      &
            &           channel=PARTICLE_PARTICLE)
          else
            call M%init(patterns(p, :), word, sty=STY_EVEN, tau=TAU_EVEN,      &
            &           TR_composite=.true., channel=HOLE_HOLE)
          endif
          cur_knd = M%kind
          cur_st(0:8) = M%st(0:8)

          call check(M%kind .eq. merge(KIND_SYMMETRIC, KIND_ANTISYMMETRIC,     &
          &            k .eq. 1), trim(label)//': derived kind')
          if (k .eq. 0) then
            call check(M%channel .eq. PARTICLE_PARTICLE,                       &
            &          trim(label)//': channel stored')
          else
            call check(M%channel .eq. HOLE_HOLE,                               &
            &          trim(label)//': second name, same species')
          endif

          ! the block list: one block per surviving XOR pair, the map
          !  species' rule verbatim; word 0 keeps the diagonal blocks
          nexp = 0
          do s = 0, 7
            sp = ieor(s, word)
            if (cur_counts(s) .eq. 0) cycle
            if (cur_counts(sp) .eq. 0) cycle
            if (s .gt. sp) cycle
            nexp = nexp + 1
          enddo
          call check(M%nblocks .eq. nexp, trim(label)//': block list')

          if (M%n .gt. 0) then
            call M%fill_blocks(fill_block_partner, 0)
            D = M%dense()

            ! the whole represented matrix obeys the kind relation,
            !  in-block (word 0) and across the XOR partners alike
            maxdiff = maxval(abs(D - real(cur_knd, 8)*transpose(D)))
            call check(maxdiff .eq. 0.0d0, trim(label)//': kind relation')

            ! the honest object's trace is structurally zero; the folded
            !  one carries the Kramers-pair sum and is not asserted here
            if (k .eq. 0) then
              t = M%full_trace()
              call check(t .eq. 0.0d0, trim(label)//': zero trace')
            endif

            ! rotate: the map species' arithmetic verbatim
            call R%init(patterns(p, :))
            do b = 0, 7
              if (cur_counts(b) .gt. 0) then
                call R%set_sector(b, random_orthogonal(cur_counts(b), 41 + b))
              endif
            enddo
            Mr = M
            call Mr%rotate(R)
            C = dense_of_rotation(R)
            Dr = matmul(transpose(C), matmul(D, C))
            maxdiff = maxval(abs(Mr%dense() - Dr))
            call check(maxdiff .le. 1.0d-8, trim(label)//': rotate arithmetic')
          endif
        enddo
      enddo
    enddo
  end subroutine test_pair_channel
  !----------------------------------------------------------------------------
  subroutine test_hfb_matrix()
    !---------------------------------------------------------------------------
    ! The static supermatrix (design 16.5): the composition, the legacy
    !  assembly arrangement it replaces, and the D-12 lambda retirement.
    !
    ! Per HFBlocks pattern and both pairing scenarios - the honest
    !  two-form with goodqn bit 4 clear, the TR-folded composite with it
    !  set (the fold requires the stored half: populated odd sectors are
    !  the refusal suite'sec scenario) - with deterministic reference
    !  arrays filled in the legacy conventions (the honest mirror the
    !  exact negation at the transposed position, the fold symmetric):
    !   *) dense() of the composition is BIT-IDENTICAL to the
    !      ConstructHFBHamil arithmetic, replicated in
    !      legacy_hfb_reference as the oracle: this judges the verbatim
    !      gathers, the kind-based mirror reconstruction of the honest
    !      object and the four-group arrangement in one comparison;
    !   *) the D-12 retirement: re-assembling with the caller-side
    !      shifted h (h - lambda per isospin) moves the matrix by the
    !      -lambda/+lambda pattern on the particle/hole diagonals
    !      exactly - the post-assembly correction the legacy obtain_eqp
    !      applied, now carried by the mirror relation;
    !   *) apply() agrees with the assembled H'sec matvec at the
    !      reassociation level, on the patterns whose pairing slots are
    !      self-consistent (N2 = 0 or N2 = N);
    !   *) rotate() is the delegation to the stored constituents.
    !---------------------------------------------------------------------------
    type(block_matrix) :: M11, M12
    type(hfb_matrix)   :: S, S2, S3
    type(sym_rotation) :: R
    real(8), allocatable :: hd(:,:), dd(:,:), H(:,:), Href(:,:), hds(:,:), &
    &                       Hs(:,:), Pat(:,:), v(:), w(:), wref(:)
    real(8) :: lam(2), val, scale
    integer :: p, k, sec, n, n0, n1, i, j, rr, c, gi, gj, it, gstart(4), gend(4)
    integer :: b, pairN, pairN2, aligned
    character(len=160) :: label

    lam = [0.37d0, -1.13d0]

    do p = 1, NPAT
      do k = 0, 1
        if (k .eq. 1 .and. any(patterns(p, 2:8:2) .gt. 0)) cycle
        write (label, '(''supermatrix pattern '',i0,'' folded '',i0)') p, k
        n = sum(patterns(p, :))

        ! the reference arrays: the h symmetric and sector-diagonal (the
        !  real sphamil's structure: word 0, no cross-sector content),
        !  the pairing content in the legacy fills
        allocate(hd(n, n), dd(n, n))
        hd = 0.0d0 ; dd = 0.0d0
        do sec = 0, 7
          n0 = patterns(p, sec+1)
          if (n0 .eq. 0) cycle
          do j = 1, n0
            do i = 1, j
              gi = st_of(p, sec) + i - 1
              gj = st_of(p, sec) + j - 1
              hd(gi, gj) = dcos(dble(gi*gj)*0.31d0 + 0.7d0)
              hd(gj, gi) = hd(gi, gj)
            enddo
          enddo
        enddo
        if (k .eq. 1) then
          do sec = 0, 7
            n0 = patterns(p, sec+1)
            if (n0 .eq. 0) cycle
            do c = 1, n0
              do rr = c, n0
                gi = st_of(p, sec) + rr - 1
                gj = st_of(p, sec) + c - 1
                val = dsin(dble(gi + 2*gj)*0.53d0)
                dd(gi, gj) = val
                dd(gj, gi) = val
              enddo
            enddo
          enddo
        else
          do sec = 0, 6, 2
            n0 = patterns(p, sec+1)
            n1 = patterns(p, sec+2)
            if (n0 .eq. 0 .or. n1 .eq. 0) cycle
            do c = 1, n0
              do rr = 1, n1
                gi = st_of(p, sec) + c - 1
                gj = st_of(p, sec+1) + rr - 1
                val = dsin(dble(gj + 2*gi)*0.41d0)
                dd(gj, gi) = val
                dd(gi, gj) = -val
              enddo
            enddo
          enddo
        endif

        ! the constituents: the honest h, and the pairing object
        call M11%init(patterns(p, :), 0, HERMITIAN, STY_EVEN, TAU_EVEN,   &
        &             goodqn=merge(31, 15, k .eq. 1))
        if (k .eq. 1) then
          call M12%init(patterns(p, :), 0, sty=STY_EVEN, tau=TAU_ODD,     &
          &             TR_composite=.true., goodqn=merge(31, 15, k .eq. 1), &
          &             channel=PARTICLE_PARTICLE)
        else
          call M12%init(patterns(p, :), 1, sty=STY_EVEN, tau=TAU_ODD,     &
          &             goodqn=merge(31, 15, k .eq. 1),                  &
          &             channel=PARTICLE_PARTICLE)
        endif
        do b = 1, M11%nblocks
          M11%blocks(b)%A = hd(M11%blocks(b)%is : M11%blocks(b)%is       &
          &  + size(M11%blocks(b)%A, 1) - 1,                                &
          &                    M11%blocks(b)%js : M11%blocks(b)%js       &
          &  + size(M11%blocks(b)%A, 2) - 1)
        enddo
        do b = 1, M12%nblocks
          M12%blocks(b)%A = dd(M12%blocks(b)%is : M12%blocks(b)%is       &
          &  + size(M12%blocks(b)%A, 1) - 1,                                &
          &                    M12%blocks(b)%js : M12%blocks(b)%js       &
          &  + size(M12%blocks(b)%A, 2) - 1)
        enddo

        call S%init_static(M11, M12)
        call check(S%static_mode, trim(label)//': static mode stored')
        call check(S%n .eq. n, trim(label)//': basis size')
        call check(S%goodqn .eq. merge(31, 15, k .eq. 1),                 &
        &          trim(label)//': goodqn verbatim')

        if (n .eq. 0) then
          deallocate(hd, dd)
          cycle
        endif

        ! the assembly vs the legacy arithmetic
        H = S%dense()
        Href = legacy_hfb_reference(hd, dd, M11%st(0:8))
        call check(maxval(abs(H - Href)) .eq. 0.0d0,                     &
        &          trim(label)//': dense bit-identical to the legacy H')

        ! the pairing-slot bookkeeping is aligned only when no pair
        !  skips a populated sector and every two-sided pair is square;
        !  the D-12 and apply judgments below are meaningful there (the
        !  other shapes are legacy pathologies no real basis produces)
        aligned = 1
        do sec = 0, 6, 2
          pairN  = patterns(p, sec+1)
          pairN2 = patterns(p, sec+2)
          if (pairN .eq. 0 .and. pairN2 .gt. 0) aligned = 0
          if (pairN2 .ne. 0 .and. pairN2 .ne. pairN) aligned = 0
        enddo

        ! the D-12 retirement: the shifted m11 input moves the matrix by
        !  the legacy post-assembly correction, exactly
        allocate(hds(n, n))
        hds = hd
        do i = 1, sum(patterns(p, 1:4))
          hds(i, i) = hds(i, i) - lam(1)
        enddo
        do i = sum(patterns(p, 1:4)) + 1, n
          hds(i, i) = hds(i, i) - lam(2)
        enddo
        call M11%init(patterns(p, :), 0, HERMITIAN, STY_EVEN, TAU_EVEN,  &
        &             goodqn=merge(31, 15, k .eq. 1))
        do b = 1, M11%nblocks
          M11%blocks(b)%A = hds(M11%blocks(b)%is : M11%blocks(b)%is      &
          &  + size(M11%blocks(b)%A, 1) - 1,                               &
          &                    M11%blocks(b)%js : M11%blocks(b)%js      &
          &  + size(M11%blocks(b)%A, 2) - 1)
        enddo
        call S%init_static(M11, M12)
        Hs = S%dense()
        allocate(Pat(2*n, 2*n)) ; Pat = 0.0d0
        if (aligned .eq. 1) then
        gi = 0 ; gj = 0
        do sec = 0, 6, 2
          pairN  = patterns(p, sec+1)
          pairN2 = patterns(p, sec+2)
          if (pairN .eq. 0) cycle
          it = merge(2, 1, sec .ge. 4)
          ! the four groups: p+, h-, p-, h+
          gstart(1) = gj + 1                ; gend(1) = gj + pairN
          gstart(2) = gj + pairN + 1        ; gend(2) = gj + pairN + pairN2
          gstart(3) = gj + pairN + pairN2 + 1
          gend(3)   = gj + pairN + 2*pairN2
          gstart(4) = gj + pairN + 2*pairN2 + 1
          gend(4)   = gj + 2*(pairN + pairN2)
          do i = 1, 4
            if (gend(i) .lt. gstart(i)) cycle
            do rr = gstart(i), gend(i)
              if (mod(i, 2) .eq. 1) then
                Pat(rr, rr) = -lam(it)
              else
                Pat(rr, rr) =  lam(it)
              endif
            enddo
          enddo
          gj = gj + 2*(pairN + pairN2)
        enddo
        Href = H + Pat
        call check(maxval(abs(Hs - Href)) .eq. 0.0d0,                    &
        &          trim(label)//': D-12 shift through the mirror')
        endif
        deallocate(hds, Pat)

        ! the matvec, where the pairing slots are self-consistent
        if (aligned .eq. 1) then
          allocate(v(2*n), w(2*n), wref(2*n))
          do i = 1, 2*n
            v(i) = dsin(dble(i)*0.83d0)
          enddo
          call S%apply(v, w)
          wref = matmul(Hs, v)
          scale = max(1.0d0, maxval(abs(wref)))
          call check(maxval(abs(w - wref)) .le. 1.0d-12*scale,            &
          &          trim(label)//': apply vs the assembled matvec')
          deallocate(v, w, wref)
        endif

        ! the rotation is the delegation to the stored constituents
        call R%init(patterns(p, :))
        do b = 0, 7
          if (patterns(p, b+1) .gt. 0) then
            call R%set_sector(b, random_orthogonal(patterns(p, b+1), 61 + b))
          endif
        enddo
        S2 = S
        call S2%rotate(R)
        S3 = S
        call S3%m11%rotate(R)
        call S3%m12%rotate(R)
        call check(maxval(abs(S2%dense() - S3%dense())) .eq. 0.0d0,      &
        &          trim(label)//': rotate delegates to the constituents')

        deallocate(hd, dd, H, Href, Hs)
      enddo
    enddo
  end subroutine test_hfb_matrix
  !----------------------------------------------------------------------------
  subroutine test_diagonal_only()
    !---------------------------------------------------------------------------
    ! Verify the diagonal_only init option and the diag accessor (D-9,
    !  2026-12-08): the block list keeps only the sector-diagonal blocks
    !  (none at all for a signature-flipping word - that diagonal is
    !  structurally zero in every build), the fill visits exactly the
    !  surviving blocks, and diag returns the in-block diagonal for a
    !  populated own-sector block and zero otherwise - for diagonal_only
    !  and full objects alike.
    !
    ! The probed callback writes the global index on the in-block
    !  diagonal and zero elsewhere, exactly the production convention of
    !  the angular-momentum diagonal producers: the whole block is
    !  defined (the intent(out) contract), the off-diagonal zeros are
    !  filler padding, not a statement about any operator.
    !---------------------------------------------------------------------------
    type(block_matrix) :: M
    integer :: p, word, b, i, nexp
    character(len=160) :: label

    do p = 1, NPAT
      do word = 0, 7
        write (label, '(a,i0,a,i0)') 'diagonly pattern ', p, ' word ', word
        cur_counts(0:7) = patterns(p, 1:8)
        cur_label = trim(label)

        call M%init(patterns(p, :), word, HERMITIAN, STY_EVEN, TAU_EVEN,       &
        &           diagonal_only=.true.)

        nexp = 0
        if (word .eq. 0) nexp = count(cur_counts > 0)
        call check(M%nblocks .eq. nexp, trim(label)//': only diagonal blocks')
        call check(M%diagonal_only, trim(label)//': flag stored')

        do b = 1, M%nblocks
          call check(M%blocks(b)%srow .eq. M%blocks(b)%scol,                  &
          &          trim(label)//': block is sector-diagonal')
        enddo

        nblockcalls = 0
        seen = 0
        cur_st(0:8) = M%st(0:8)
        call M%fill_blocks(fill_block_diagonal, int(word))
        call check(nblockcalls .eq. M%nblocks,                                 &
        &          trim(label)//': one fill call per surviving block')

        ! diag: the global index for states of a populated own-sector
        !  block (word 0), zero otherwise - exhaustively, every index.
        do i = 1, M%n
          if (word .eq. 0 .and. cur_counts(M%sector_of(i)) > 0) then
            call check(M%diag(i) .eq. real(i, 8),                              &
            &          trim(label)//': diag returns the filled value')
          else
            call check(M%diag(i) .eq. 0.0d0,                                   &
            &          trim(label)//': diag structurally zero')
          endif
        enddo

        ! The same filler on a FULL word-0 object must serve the same
        !  diagonal: diag is not a diagonal_only-only accessor.
        if (word .eq. 0) then
          write (label, '(a,i0,a)') 'diagfull pattern ', p, ' word 0'
          call M%init(patterns(p, :), 0, HERMITIAN, STY_EVEN, TAU_EVEN)
          cur_st(0:8) = M%st(0:8)
          call M%fill_blocks(fill_block_diagonal, int(0))
          do i = 1, M%n
            if (cur_counts(M%sector_of(i)) > 0) then
              call check(M%diag(i) .eq. real(i, 8),                            &
              &          trim(label)//': diag of a full object')
            endif
          enddo
        endif
      enddo
    enddo
  end subroutine test_diagonal_only

  !----------------------------------------------------------------------------
  subroutine fill_block_diagonal(srow, scol, A, params)
    !---------------------------------------------------------------------------
    ! Probed callback of the diagonal_only tests: zero the whole block
    !  (the intent(out) contract) and write the global index on the
    !  in-block diagonal - the padding convention of the production
    !  diagonal producers.
    !---------------------------------------------------------------------------
    integer, intent(in)  :: srow, scol
    real(8), intent(out) :: A(:, :)
    class(*), intent(in) :: params

    integer :: k, gi

    nblockcalls = nblockcalls + 1
    seen(srow, scol) = seen(srow, scol) + 1
    A = 0.0d0
    do k = 1, min(size(A, 1), size(A, 2))
      gi = cur_st(srow) + k - 1
      A(k, k) = real(gi, 8)
    enddo
  end subroutine fill_block_diagonal

  !----------------------------------------------------------------------------
  pure function identity_of(k) result(eye)
    integer, intent(in) :: k
    real(8) :: eye(k, k)
    integer :: i
    eye = 0.0d0
    do i = 1, k
      eye(i, i) = 1.0d0
    enddo
  end function identity_of

end program block_matrix_unit_tests

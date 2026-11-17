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
module fission_MOI
 !==============================================================================
 ! Module governing the calculation of the collective inertia tensor for 
 ! fission calculations. 
 !
 ! Currently implemented: 
 !  (i) perturbative cranking approximation
 !
 ! References used for the construction of this module:
 !  (a) S. A. Giuliani and L. M. Robledo,
 !      Non-perturbative collective inertias for fission: a comparative study
 !      Physics Letters B 787, 134-140 (2018).
 !
 !  (b) A. Baran, J. A. Sheikh, J. Dobaczewski, W. Nazarewicz and A. Staszczak
 !      Quadrupole collective inertia in nuclear fission: cranking approximation
 !      Phys. Rev. C 84, 054321 (2011)
 !
 ! Attention: to the best of my understanding, there are errors in Baran et al. 
 !            that lead to almost, but not quite, the same results! The final
 !            implementation here is based on S.A. Giuliani et al.
 ! 
 !------------------------------------------------------------------------------
 ! Hephaestos keywords
 ! 
 ! PBROKEN : $PBROKEN
 !
 !------------------------------------------------------------------------------

  use geninfo
  use densities
  use pairing
  use BCS
  use parameterization
  use moments
  use timing
  use sphericalharmonics
  use wavefunctions
  use block_matrix_module

  implicit none

  !-----------------------------------------------------------------------------
  ! Multipole moments for which to construct the inertia tensor.
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Hardcoded to include Q20,Q22,Q30,Q32 at the moment because
  ! (a) these are the relevant ones for our description of fission
  ! (b) the Q20/Q22 are needed for the calculation for one option to
  !     correct for the vibrational correction.
  !
  ! If the flexibility to calculate even more/different MOIs is needed in the
  !  future, it is probably a good idea to further refactor this module to
  !  be more 'functional': i.e. with routines that depend less on global
  !  variables.
  !-----------------------------------------------------------------------------
#if(USE_MPI == 0)
  integer              :: N_inertia = 4
#else
  integer              :: N_inertia = 0 ! No support for parallel calculations of the MOI yet
#endif
  integer, ALLOCATABLE :: inertia_l(:) 
  integer, ALLOCATABLE :: inertia_m(:) 
  !
  ! These are hardcoded values that are used to ensure the first four 
  ! moments of inertia always correspond to Q20, Q22, Q30 and Q32
  integer, PARAMETER   :: inertia_l_hardcoded(4) = (/ 2, 2, 3, 3 /)
  integer, PARAMETER   :: inertia_m_hardcoded(4) = (/ 0, 2, 0, 2 /)
  !-----------------------------------------------------------------------------
  ! Development oracle switch for the symmetry-block migration of the
  !  single-particle multipole matrix elements (design summary section
  !  13.3): when true, calc_collective_inertia computes every requested
  !  moment both the legacy way (Qlm_spme) and the new way
  !  (Qlm_spme_matrix) and prints the maximal deviations of the two paths,
  !  symmetry self-checks and a brute-force reference for the imaginary
  !  antisymmetric half. OFF BY DEFAULT, armed through the &inertia/
  !  namelist; committed test inputs never set it.
  logical :: spme_oracle = .false.
  !-----------------------------------------------------------------------------
  ! The full collective inertia tensor, obtained by including information 
  ! on ALL the multipole moments that were asked for  
  real(KIND = dp), allocatable :: collective_inertia(:,:)
  ! Intermediate matrices M^1 and M^3 that are needed for the calculation
  ! of the collective_inertia. Stored separately so it can be output for 
  ! people wanting to recalculate the collective inertia.
  real(KIND = dp), allocatable :: M1(:,:,:), M2(:,:,:), M3(:,:,:)
  !-----------------------------------------------------------------------------
  
contains 


  subroutine print_collective_inertia()
    !---------------------------------------------------------------------------
    ! Print all entries in the collective inertia tensor.
    !---------------------------------------------------------------------------

    1 format (26('-'),' Collective inertia tensor', 27('-'))
    2 format (80('-'))
    3 format ('          I_Q',2i1, 2x)
    4 format ('     I_Q',2i1, 1x,'|', 1x, 99es15.5)
    6 format (15('-'))
   31 format ('         M1_Q',2i1, 2x)
   41 format ('    M1_Q',2i1, 1x,'|', 1x, 99es15.5)
   32 format ('         M3_Q',2i1, 2x)
   42 format ('    M3_Q',2i1, 1x,'|', 1x, 99es15.5)
   33 format ('         M2_Q',2i1, 2x)
   43 format ('    M2_Q',2i1, 1x,'|', 1x, 99es15.5)

    
   99 format ('  Conventions:' /, & 
   &          '    Collective variables: multipole moments Qlm = r^l Y_lm ,',/,&
   &          '                          calculated wrt COM = (', 3f8.3, ')',/,&
   &          '    Collective modes normalized with hbar = 1.'              /,&
   &          '    Units of collective inertias in MeV^{-1} b^{-l} [hbar^2].')

    character(len=120) :: header, sep
    character(len=16) :: tmp
    real(KIND=dp)     :: shiftx, shifty, shiftz
    integer :: i

    
    print 1
    print *
    shiftx = -meshx_shifted(1) + meshx(1)      
    shifty = -meshy_shifted(1) + meshy(1)      
    shiftz = -meshz_shifted(1) + meshz(1)      
    print 99, shiftx, shifty, shiftz
    print *

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Constructing the right size separator line
    sep = ''
    tmp = ''
    write(sep,6)    
    do i=1,N_inertia
      write(tmp,6)    
      sep = adjustl(trim(sep)//tmp)  
    enddo

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Collective inertia tensor
    header = ''
    do i=1,N_inertia
      write(tmp, 3) inertia_l(i),inertia_m(i) 
      header = adjustl(trim(header)//tmp)
    enddo

    print *
    print *, '                ', header
    print *,sep
    do i=1, N_inertia
      print 4, inertia_l(i),inertia_m(i), collective_inertia(i,1:N_inertia)
    enddo
    print *,sep
    print *

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Collective inertia tensor, just the M1 matrix
    header = ''
    do i=1,N_inertia
      write(tmp, 31) inertia_l(i),inertia_m(i) 
      header = adjustl(trim(header)//tmp)
    enddo

    print *, ' neutrons        ', header   
    print *, sep 
    do i=1, N_inertia
      print 41, inertia_l(i),inertia_m(i), M1(i,1:N_inertia,1)
    enddo
    print *,sep
    print *
    print *, ' protons         ', header   
    print *,sep
    do i=1, N_inertia
      print 41, inertia_l(i),inertia_m(i), M1(i,1:N_inertia,2)
    enddo
    print *,sep
    print *
    
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Collective inertia tensor, just the M2 matrix
    header = ''
    do i=1,N_inertia
      write(tmp, 33) inertia_l(i),inertia_m(i) 
      header = adjustl(trim(header)//tmp)
    enddo

    print *, ' neutrons        ', header   
    print *, sep 
    do i=1, N_inertia
      print 43, inertia_l(i),inertia_m(i), M2(i,1:N_inertia,1)
    enddo
    print *,sep
    print *
    print *, ' protons         ', header   
    print *,sep
    do i=1, N_inertia
      print 43, inertia_l(i),inertia_m(i), M2(i,1:N_inertia,2)
    enddo
    print *,sep
    print *

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Collective inertia tensor, just the M3 matrix
    header = ''
    do i=1,N_inertia
      write(tmp, 32) inertia_l(i),inertia_m(i) 
      header = adjustl(trim(header)//tmp)
    enddo

    print *, ' neutrons        ', header   
    print *, sep 
    do i=1, N_inertia
      print 42, inertia_l(i),inertia_m(i), M3(i,1:N_inertia,1)
    enddo
    print *,sep
    print *
    print *, ' protons         ', header   
    print *,sep
    do i=1, N_inertia
      print 42, inertia_l(i),inertia_m(i), M3(i,1:N_inertia,2)
    enddo
    print *,sep
    print *
        
    print 2
  end subroutine print_collective_inertia

  subroutine calc_collective_inertia()
    !---------------------------------------------------------------------------
    ! Calculate the collective inertia tensor for the set of multipole moments
    ! Qlm determined in inertia_l and inertia_m. This tensor in the perturbative
    ! cranking approximation is given by
    !
    !     M_c =  M_1^{-1} M_3 M_1^{-1}    (from Giuliani and Robledo)
    !
    ! where the matrices M_n are determined by
    !
    !                          Q^{20}_{i,ab} Q^{20}_{j,ab} 
    ! M_{n,ij} = Re sum_{ab}  ---------------------------
    !                               (E_a + E_b)^n
    !
    ! where the sum is over all quasiparticle states and E_a and E_b are 
    ! quasiparticle energies. The collective coordinates Q_{i} are given by
    ! the multipole moments Q_lm as defined in the arrays inertia_l 
    ! and inertia_m.
    !
    ! Steps:
    !  (1) Calculate all the single-particle matrix elements of the Qlm
    !      in the HF-basis with routine Qlm_spme
    !  (2) Transform these matrix elements to the qp basis
    !      with routine calc_Q20
    !  (3) Sum the matrix elements, weighted with the appropriate power of 
    !      the quasiparticle energies, using Ksum_Mij
    !  (4) Invert M_1 with Lapack routines
    !  (5) Calculate M_c
    !          
    !---------------------------------------------------------------------------
    ! Explicit declaration of the external linear algebra routines
    external :: dsytrf, dsytri

    real(KIND=dp), allocatable :: Mat(:,:,:,:), Qsp(:,:,:), Q20(:,:,:)
    real(KIND=dp), allocatable :: work(:), M1_inv(:,:)
    integer :: i, j, la, lb, l, m, info, lwork
    integer, allocatable :: ipiv(:)
        
    if(N_inertia .eq. 0) return

    call start_timer(T_collective_MOI)
        
    if(.not.allocated(collective_inertia)) then
      allocate(collective_inertia(N_inertia, N_inertia))
    endif
    collective_inertia = 0
    
    allocate(Mat(N_inertia, N_inertia, 3,2)) ;  Mat   = 0.0d0
    allocate(Qsp(nwt,nwt,N_inertia))         ;  Qsp = 0.0d0
    
    if(pairingtype.eq.2) then
      allocate(Q20(nwt,nwt,N_inertia))         ;  Q20 = 0.0d0
    endif  
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Step 1 & 2: construct relevant sp matrices
    do i=1, N_inertia
      l = inertia_l(i)
      m = inertia_m(i)

      ! Calculate all relevant single-particle matrix elements              
      Qsp(:,:,i) = Qlm_spme(l,m,.false.) ! Hardcoded to consider only real parts
                                         ! at the moment
      ! Development oracle for the symmetry-block migration of these matrix
      !  elements (design summary section 13.3): off unless spme_oracle is
      !  set in the &inertia/ namelist.
      if(spme_oracle) call Qlm_spme_oracle(l,m)
      if(pairingtype.eq.2) then
        ! Transform to the quasiparticle basis if needed
        Q20(:,:,i) = calc_Q20(Qsp(:,:,i), bogoliubov, l)
      endif
    enddo

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Step 3: we calculate the sums for every combination of collective DOF
    do i=1,N_inertia
      la = inertia_l(i)
      do j=1, N_inertia
        lb = inertia_l(j)
        ! Perform the sums to obtain M_k for k=1,3
        select case(pairingtype)
        case(0)
          ! HF summation
          Mat(i,j,:,:) = Ksum_Mij_HF(Qsp(:,:,i), Qsp(:,:,j), &
          &                                                      la, lb,(/1,2,3/))
        case(1)
          ! BCS summation
          Mat(i,j,:,:) = Ksum_Mij_BCS(Qsp(:,:,i), Qsp(:,:,j), &
          &                                                      la, lb,(/1,2,3/))
        case(2)
          ! HFB summation
          Mat(i,j,:,:) = Ksum_Mij(Q20(:,:,i), Q20(:,:,j), la, lb,  (/1,2,3/))
        end select
      enddo
    enddo

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Constructing explicitly the matrices M_1, M_2, M_3 for ease of reading
    if(.not. allocated(M1)) allocate(M1(N_inertia, N_inertia,3))
    if(.not. allocated(M2)) allocate(M2(N_inertia, N_inertia,3))
    if(.not. allocated(M3)) allocate(M3(N_inertia, N_inertia,3))
    M1(:,:,1:2) = Mat(:,:,1,1:2) ; M1(:,:,3) = sum(M1(:,:,1:2),3)
    M2(:,:,1:2) = Mat(:,:,2,1:2) ; M2(:,:,3) = sum(M2(:,:,1:2),3)
    M3(:,:,1:2) = Mat(:,:,3,1:2) ; M3(:,:,3) = sum(M3(:,:,1:2),3)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Step 4: use LAPACK routines to invert M1
    allocate(M1_inv(N_inertia, N_inertia))
    M1_inv = M1(:,:,3)

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Ask for a workspace size
    allocate(work(1), ipiv(N_inertia))
    call dsytrf('U', N_inertia, M1_inv,N_inertia, ipiv, work,-1, info)
    lwork = int(work(1))
    deallocate(work)
    allocate(work(lwork))
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Factorize M1
    call dsytrf('U', N_inertia, M1_inv,N_inertia,ipiv,work,lwork,info)
    ! Invert M1
    if(MAXVAL(abs(M1_inv)).gt.1d-15) then
      call dsytri('U', N_inertia, M1_inv, N_inertia,ipiv,work, info)
      if(info.ne.0) then
        call stp('Problem for DSYTRI during the calculation of collective inertia.')
      endif
    endif
    deallocate(work, ipiv)

    ! Note that after DSYTRI, only the top half of M1 is guaranteed to be right
    ! Thus, we populate the other half here to avoid any surprises
    do i=1,N_inertia
      do j=i+1,N_inertia
        M1_inv(j,i) = M1_inv(i,j)
      enddo
    enddo
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Step 5: calculate M_c
    collective_inertia = matmul(matmul(M1_inv, M3(:,:,3)), M1_inv)

    deallocate(Mat, M1_inv, Qsp)
    if(pairingtype.eq.2) deallocate(Q20)
    call stop_timer(T_collective_MOI)

  end subroutine calc_collective_inertia

  subroutine Qlm_spme_oracle(l, m)
    !---------------------------------------------------------------------------
    ! Development oracle for the symmetry-block migration of the multipole
    !  matrix elements (design summary section 13.3). OFF BY DEFAULT: armed
    !  from the &inertia/ namelist (spme_oracle = .true.), it computes every
    !  requested moment BOTH ways and prints numbers for eyeballing:
    !   (a) the legacy Qlm_spme (real part, b^(l/2) units) against the real
    !       symmetric half of Qlm_spme_matrix (fm^l), rescaled with the
    !       conversion identity of design section 13.2,
    !            old [b^(l/2)] = new [fm^l] * 100^(-l/2)
    !   (b) symmetry self-checks on both dense expansions: the real half
    !       must be symmetric, the imaginary half antisymmetric
    !   (c) the imaginary antisymmetric half - never computed by the legacy
    !       routine - against a brute-force conjugated double-loop mesh
    !       reference: scalar integrals, no dense products, no symmetry
    !       shortcuts, restricted to the sector-allowed pairs (naive mesh
    !       integrals at sector-forbidden pairs are chamber-partial
    !       garbage; MOCCa's operator matrices are the symmetry-decomposed
    !       objects, identically zero outside their blocks)
    !   (d) the magnitude of the imaginary half, nonzero in every build:
    !       the stored spinor amplitudes are complex (see the banner in
    !       front of Qlm_spme_matrix in moments.f90)
    !
    !   Reassociation drift between the two paths (dense products in the
    !   new route, scalar loops in the old) is the expected deviation; the
    !   golden tolerances of the test harness exist for exactly this.
    !   The hook prints; the numbers are judged by the developer.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !     l, m : the multipole moment to check
    !---------------------------------------------------------------------------
    integer, intent(in) :: l, m

    type(sym_matrix) :: me_re, me_im
    real(KIND=dp), allocatable :: D_re(:,:), D_im(:,:)
    real(KIND=dp), allocatable :: me_legacy(:,:)
    real(KIND=dp), allocatable :: SpherHarmMesh(:,:,:,:,:,:)
    real(KIND=dp), allocatable :: Qdv(:)
    real(KIND=dp) :: dev, maxdev, lmax, dimmax, symre, symim, sc
    real(KIND=dp) :: zref, refmax, zij, offblk
    integer :: stb(0:8)
    integer, allocatable :: sect(:)
    integer :: i, j, s, wordeff

    allocate(sect(nwt))

    ! (a) The two paths for the real symmetric half: the legacy matrix in
    !      b^(l/2) units against the new real half rescaled to the same.
    me_legacy = Qlm_spme(l, m, .false.)
    call Qlm_spme_matrix(l, m, .false., me_re, me_im)
    D_re = me_re%dense()
    D_im = me_im%dense()
    sc = 100.0d0**(-real(l,dp)/2.0d0)

    maxdev = 0.0d0
    lmax = 0.0d0
    do j=1,nwt
      do i=1,nwt
        dev = abs(me_legacy(i,j) - sc*D_re(i,j))
        if (dev .gt. maxdev) maxdev = dev
        if (abs(me_legacy(i,j)) .gt. lmax) lmax = abs(me_legacy(i,j))
      enddo
    enddo

    ! (b) Symmetry self-checks on the dense expansions.
    symre = 0.0d0
    symim = 0.0d0
    dimmax = 0.0d0
    do j=1,nwt
      do i=1,nwt
        symre = max(symre, abs(D_re(i,j) - D_re(j,i)))
        symim = max(symim, abs(D_im(i,j) + D_im(j,i)))
        dimmax = max(dimmax, abs(D_im(i,j)))
      enddo
    enddo

    ! (c) Brute-force conjugated double-loop reference for the imaginary
    !      half. All four mesh integrals spelled out per spin component,
    !      with the components of HFPsi laid out as
    !       (1,2) = (Re, Im) of spin up, (3,4) = (Re, Im) of spin down.
    !      The comparison is restricted to the positions the block
    !      structure covers: MOCCa's operator matrices are the
    !      symmetry-decomposed objects, identically zero outside their
    !      sector blocks (design 2), whereas naive mesh integrals at
    !      sector-forbidden pairs cancel between the symmetry-related
    !      mesh chambers and are not meaningful. Outside the blocks, the
    !      expansion is verified to be exactly zero.
    allocate(SpherHarmMesh(nx,ny,nz,0:l,0:l,2), Qdv(mv))
    call generate_spherical_harmonics(l,nx,ny,nz,                         &
    &                          meshx_shifted,meshy_shifted,meshz_shifted,   &
    &                          SpherHarmMesh,quantisationaxis,secondaryaxis)
    Qdv = reshape(SpherHarmMesh(:,:,:,l,m,1), (/ mv /)) * dv
    deallocate(SpherHarmMesh)

    ! 1-based global sector bounds from the global block counts, and an
    !  index-to-sector map for the double loop.
    stb(0) = 1
    do i=0,7
      stb(i+1) = stb(i) + HFBlocks_global(i+1)
    enddo
    do i=1,nwt
      sect(i) = -1
      do s=7,0,-1
        if (i .ge. stb(s) .and. sect(i) .lt. 0) sect(i) = s
      enddo
    enddo

    ! Effective pairing word: the physical operator word intersected with
    !  the good-quantum-number mask, exactly the construction rule of
    !  sym_matrix%init.
    wordeff = iand( mod(m,2) + 2*mod(l,2), goodqn)

    refmax = 0.0d0
    zref = 0.0d0
    offblk = 0.0d0
    do i=1,nwt
      do j=1,nwt
        if (ieor(sect(i), sect(j)) .ne. wordeff) then
          ! Outside the sector blocks the dense expansion must be exactly
          !  the structural zero; the naive mesh integral is skipped.
          offblk = max(offblk, abs(D_im(i,j)))
          cycle
        endif
        zij = 0.0d0
        do s=1,2
          zij = zij                                                      &
          &     + sum( HFPsi(:, 2*s-1, i) * Qdv * HFPsi(:, 2*s,   j) )    &
          &     - sum( HFPsi(:, 2*s,   i) * Qdv * HFPsi(:, 2*s-1, j) )
        enddo
        zref = max(zref, abs(zij))
        refmax = max(refmax, abs(zij - D_im(i,j)))
      enddo
    enddo

    print *, ' - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - '
    print *, ' Qlm_spme oracle (development hook, design 13.3): l =', l,     &
    &        ' m =', m
    print *, '   max |Qlm_spme - 100^(-l/2) Qlm_spme_matrix| = ', maxdev
    if (lmax .gt. 0.0d0) then
      print *, '   max |Qlm_spme| =', lmax, ' relative deviation = ',       &
      &        maxdev/lmax
    else
      print *, '   max |Qlm_spme| = 0: moment forbidden in this build'
    endif
    print *, '   symmetry self-check  max |D_re - D_re^T|  = ', symre
    print *, '   symmetry self-check  max |D_im + D_im^T|  = ', symim
    print *, '   imaginary half against brute-force reference: '
    print *, '     max |me_im - ref| =', refmax, '  max |ref| =', zref
    print *, '   max |me_im| =', dimmax,                                    &
    &        ' (genuinely nonzero in all builds: complex amplitudes)'
    print *, '   max |me_im| outside sector blocks =', offblk,              &
    &        ' (exactly zero by construction)'
    print *, ' - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - '
  end subroutine Qlm_spme_oracle
  
  function Ksum_Mij_HF(Qa, Qb, la, lb, Ks) result (Ksum)
    !---------------------------------------------------------------------------
    ! Perform the sum over holes and particles for the matrices of the form
    !
    !                              Q_{i,ml} Q_{j,lm} 
    ! M_{n,ij} = 2 sum_m sum_l  ---------------------------
    !                               (e_m - e_l)^n
    ! 
    ! where Q_{i/j, ml} are single-particle matrix elements and the e_m/l
    ! are single-particle energies. The m are empty sp states, the l are 
    ! occupied states.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !     Qa, Qb    : two-quasiparticle representations of both multipole 
    !                 operators
    !     Ks        : set of powers to use in the inverted calculation
    ! Output:
    !     Ksum      : result of the summations, array with the size of Ks
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in) :: Qa(:,:), Qb(:,:)
    real(KIND=dp), allocatable:: Ksum(:,:)
    integer, intent(in)       :: Ks(:), la, lb
 
    integer :: i, j, k, it, itb , Nk, trash
    real(KIND=dp) :: num, denom 
 
    Nk = size(Ks)
    allocate(Ksum(Nk,2)) ; Ksum = 0.0d0

    ! If parity is conserved, there is a parity selection rule    
$PCONSERVED if(mod(la,2) .ne. mod(lb,2)) return    
    if(la .eq. lb) trash = 0           
    !         ^---- trash statement to stop compilator complaints
    
    do i=1,nwt
      ! Loop over full HF states
      if(abs(rho_can(i)) .lt. 0.5d0) cycle
     
      it = 1 ;  if(i.gt. nwn) it = 2
      do j=1,nwt
        ! Loop over empty HF states
        if(abs(rho_can(j)) .gt. 0.1d0) cycle
        
        itb = 1 ;  if(j.gt. nwn) itb = 2
        if(it .ne. itb) cycle

        num   = Qa(i,j) * Qb(i,j) 
        do k=1,Nk
         denom      = (spenergies(j) - spenergies(i))**Ks(k)
         Ksum(k,it) = Ksum(k,it) + num/denom
        enddo
      enddo
    enddo    
    
    ! Factor two for the time-reversal partners
$TR    Ksum = 2*Ksum

    ! Explicit factor 2 Eq. 3.89
    Ksum = 2*Ksum
  end function Ksum_Mij_HF
  
  function Ksum_Mij(Qa, Qb, la, lb,  Ks) result(Ksum)
    !---------------------------------------------------------------------------
    ! Perform the relevant sums over the quasiparticle space for the calculation
    ! of the collective inertia, i.e.
    ! 
    !  M_k = sum_ij (<0| Qa | ij >< ij | Qb | 0 >)/[(Ei + Ej)^k]
    !
    ! This routine bunches the summations for the same multipole moments with
    ! all different powers k.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !     Qa, Qb    : two-quasiparticle representations of both multipole 
    !                 operators
    !     Ks        : set of powers to use in the inverted calculation
    ! Output:
    !     Ksum      : result of the summations, array with the size of Ks
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in) :: Qa(:,:), Qb(:,:)
    real(KIND=dp), allocatable:: Ksum(:,:)
    integer, intent(in)       :: Ks(:), la, lb
    
    integer :: Na, N2a, Ta, Ba, Bb, Tb, Nb, N2b, ita, itb, k, i,j, Nk
    integer :: sai, sbi, sab, sbb, trash
    real(KIND=dp) :: num, denom
    
    logical :: blocked

    Nk = size(Ks)
    allocate(Ksum(Nk,2)) ; Ksum = 0.0d0

    ! If parity is conserved, there is a parity selection rule    
$PCONSERVED if(mod(la,2) .ne. mod(lb,2)) return     
    if(la .eq. lb) trash = 0           
    !         ^---- trash statement to stop compilator complaints

    sai = 0 ; sab = 0
    do Ba=1,8,2
      Na = HFBlocks(Ba) ; if(Na.eq.0) cycle
      N2a= HFBlocks(Ba+1)
      Ta = Na + N2a
      ita = 1 ; if(Ba.gt.4) ita=2
      
      sbi = 0 ; sbb = 0
      do Bb=1,8,2
        Nb = HFBlocks(Bb) ; if(Nb.eq.0) cycle
        N2b= HFBlocks(Bb+1)
        Tb = Nb + N2b
        itb= 1 ; if(Bb.gt.4) itb=2
        
        !Gain some CPU time
        if(ita.ne.itb) then
          sbi = sbi +   Tb
          sbb = sbb + 2*Tb
          cycle
        endif
        
        do i=1,Ta
          do j=1,Tb
            
            ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            ! Don't include the contribution from the blocked qps and their
            ! partner qps.
            ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            blocked= .false.
            if(allocated(blocked_qps)) then
              do k=1,size(blocked_qps)
                if(sai+i.eq.blocked_qps(k) .or.  sbi+j.eq.blocked_qps(k)) then
                  blocked = .true.
                endif
                if(sai+i.eq.partner_qps(k) .or.  sbi+j.eq.partner_qps(k)) then
                  blocked = .true.
                endif
              enddo              
            endif
            if(blocked) cycle
          
            num = Qa(sai+i,sbi+j) * Qb(sai+i,sbi+j)
            do k=1,Nk
              denom = (qpenergies(sab+Ta+i) + qpenergies(sbb+Tb+j))**Ks(k)
              Ksum(k,ita) = Ksum(k,ita) + num/denom
            enddo
          enddo
        enddo
        sbi = sbi +   Tb
        sbb = sbb + 2*Tb
      enddo
      sai = sai +   Ta
      sab = sab + 2*Ta
    enddo
    
    ! Factor two for the time-reversal partners
$TR    Ksum = 2*Ksum
    
  end function Ksum_Mij
    
  function Ksum_Mij_BCS(Qa, Qb, la, lb,  Ks) result(Ksum)
    !---------------------------------------------------------------------------
    ! Perform the relevant sums over the quasiparticle space for the calculation
    ! of the collective inertia in the case of a BCS calculation, i.e.
    ! 
    !  M_k = sum_ij (<i|Qa|j><j|Q^\dagger_b|i >)/[(Ei + Ej)^k] {eta^+_ij}^2
    !
    ! where 
    !  (*) the <|Q|> are single-particle matrix elements
    !  (*) the Ei and Ej are a BCS quasiparticle energies
    !  (*) eta^+_ij = u_i v_j + u_j v_i 
    !  (*) the sum runs over all single-particle states
    !
    ! This expression is Eq. 58 in 
    ! 
    !  A. Baran et al,  Phys. Rev. C 84, 054321 (2011).
    !   
    ! This routine bunches the summations for the same multipole moments with
    ! all different powers k.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !     Qa, Qb    : two-quasiparticle representations of both multipole 
    !                 operators
    !     Ks        : set of powers to use in the inverted calculation
    ! Output:
    !     Ksum      : result of the summations, array with the size of Ks
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in) :: Qa(:,:), Qb(:,:)
    real(KIND=dp), allocatable:: Ksum(:,:)
    integer, intent(in)       :: Ks(:), la, lb
    real(KIND=dp)             :: num, denom, eta, ui, vi, uj, vj
    integer                   :: i,j, it, itb, k, Nk, trash

    Nk = size(Ks)
    allocate(Ksum(Nk,2)) ; Ksum = 0.0d0

    ! If parity is conserved, there is a parity selection rule    
$PCONSERVED if(mod(la,2) .ne. mod(lb,2)) return     
    if(la .eq. lb) trash = 0           
    !         ^---- trash statement to stop compilator complaints

    do i=1,nwt
      call uv_from_occupation(BCSoccupations(i), ui, vi)
     
      it = 1 ;  if(i.gt. nwn) it = 2
      do j=1,nwt
        call uv_from_occupation(BCSoccupations(j), uj, vj)
        
        itb = 1 ;  if(j.gt. nwn) itb = 2
        if(it .ne. itb) cycle

        eta   = ui * vj + vi * uj  
        num   = Qa(i,j) * Qb(i,j) * eta**2
        do k=1,Nk
         denom      = (BCSqps(i) + BCSqps(j))**Ks(k)
         Ksum(k,it) = Ksum(k,it) + num/denom
        enddo
      enddo
    enddo    
    ! Factor two for the time-reversal partners
    Ksum = 2*Ksum
    
  end function Ksum_Mij_BCS
  
  function calc_Q20(Qsp, bogo, l) result(Q20)
    !---------------------------------------------------------------------------
    ! Function that calculates the two-quasiparticle matrix for a multipole 
    ! moment operator in the case of a HFB calculation.
    ! 
    !  Q20 = U^\dagger Q V^* - V^\dagger Q^t U^*
    !
    ! where Q is the matrix of single-particle matrix elements of the 
    ! multipole operator.
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !     Qsp       : single-particle matrix elements 
    !     Bogo      : Bogoliubov transformation from the sp basis to the 
    !                 quasiparticle basis
    !     l         : ell of the multipole moment
    ! Output:
    !     Q20       : two-quasiparticle component of Qlm
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Note: 
    !
    !  * This routine assumes that the single-particle matrix elements 
    !    Qsp are (i) real and (ii) correspond to an operator that conserves
    !    signature symmetry. 
    ! 
    !  * If time-reversal is conserved, the routine assumes IN ADDITION that 
    !    the operator conserves time-reversal symmetry as well, i.e.
    !                 Q_ab = Q_{\bar{a} \bar{b}}
    !    where \bar{x} indicates a time-reversal partner. 
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in)  :: Qsp(nwt,nwt), bogo(2*nwt,2*nwt)
    integer, intent(in)        :: l
    real(KIND=dp)              :: Q20(nwt,nwt), tmp(nwt,nwt)
    real(KIND=dp), allocatable :: U(:,:), V(:,:)    
    integer                    :: N, N2, T, si, sb, B, Tp, Tm

    Q20 = 0.0d0

    !---------------------------------------------------------------------------
    ! This situation is:
    !  (a) it concerns a multipole moment with even parity; or
    !  (b) parity is broken 
    ! In both cases we can simply multiply matrices straightforwardly.
$PCONSERVED    if(mod(l,2).eq.0) then
      si = 0 ; sb = 0
      do B=1,8,2
        N = HFBlocks(B) ; if(N.eq.0) cycle
        N2= HFBlocks(B+1)
        T = N + N2

        allocate(U(T,T), V(T,T))
        U = bogo(sb+  1:sb+  T,sb+ T+1:sb+2*T)
        V = bogo(sb+T+1:sb+2*T,sb+ T+1:sb+2*T)
        
        Q20(si+1:si+T,si+1:si+T) = matmul(transpose(U),Qsp(si+1:si+T,si+1:si+T))
        ! U^dagger Q V^*
        Q20(si+1:si+T,si+1:si+T) = matmul(Q20(si+1:si+T,si+1:si+T), V)
        
        ! Q V^* 
        tmp(si+1:si+T,si+1:si+T) = matmul(Qsp(si+1:si+T,si+1:si+T), V)
        ! V^\dagger Q^t
        tmp(si+1:si+T,si+1:si+T) = transpose(tmp(si+1:si+T,si+1:si+T))
        ! V^dagger Q^t U^*
        tmp(si+1:si+T,si+1:si+T) = matmul(tmp(si+1:si+T,si+1:si+T), U)

        ! Put both parts together      
        ! Default formula
$NTR        Q20(si+1:si+T,si+1:si+T) = + Q20(si+1:si+T,si+1:si+T) &
$NTR        &                          - tmp(si+1:si+T,si+1:si+T)

        ! Attention to the extra sign incurred when time-reversal is 
        ! conserved
$TR        Q20(si+1:si+T,si+1:si+T) = - Q20(si+1:si+T,si+1:si+T) &
$TR        &                          - tmp(si+1:si+T,si+1:si+T)

        deallocate(U,V)
        si = si +   N +   N2
        sb = sb + 2*N + 2*N2
      enddo
$PCONSERVED    endif
    
$PBROKEN return
    
    !---------------------------------------------------------------------------
    ! The following situation concerns only the case for a multipole moment 
    ! with odd l and parity is conserved.
    !
    ! Using straightforward notation, this case corresponds to
    !
    !  U = ( U+ 0 )  V = ( V+ 0 )  Q = (0   Q+-)
    !      ( 0  U-)      ( 0  V-)      (Q-+ 0  )
    !
    ! And so
    !
    ! U^dagger Q V^*    = (  0              U+^dagger Q+- V-  )
    !                     ( U-^dagger Q-+ V+          0       )
    !
    !
    ! V^\dagger Q^t U^* = (  0              V+^dagger Q-+ U-  )
    !                     ( V-^dagger Q+- U+          0       )
    !
    if(mod(l,2).eq.1) then
      si = 0 ; sb = 0
      do B=1,8,4 ! Just an isospin loop ...
        ! Size of the positive parity block
        Tp = HFBlocks(B) + HFBLocks(B+1)
        ! Size of the negative parity block
        Tm= HFBlocks(B+2) + HFBLocks(B+3)
  
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Uplus : U in the positive parity block
        U = bogo(sb+        1:sb+  Tp     , sb+  Tp   +1:sb+2*Tp     )
        ! Vmin  : V in the negative parity block
        V = bogo(sb+2*Tp+Tm+1:sb+2*Tp+2*Tm, sb+2*Tp+Tm+1:sb+2*Tp+2*Tm)    
        
        ! U^+\dagger Q V^-
        Q20(si+1:si+Tp,si+Tp+1:si+Tp+Tm) = &
          &  matmul(matmul(transpose(U),Qsp(si+1:si+Tp,si+Tp+1:si+Tp+Tm)), V)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Umin : U in the negative parity block
        U = bogo(sb+2*Tp+1:sb+2*Tp+Tm      ,sb+2*Tp+Tm+1:sb+2*Tp+2*Tm)
        ! Vplus  : V in the positive parity block
        V = bogo(sb+ Tp+1:sb+2*Tp          ,sb+  Tp   +1:sb+2*Tp     )    

        tmp(si+1:si+Tp,si+Tp+1:si+Tp+Tm) = &
          &  matmul(matmul(transpose(V),Qsp(si+1:si+Tp,si+Tp+1:si+Tp+Tm)), U)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! Putting both together
        ! Default formula
$NTR     Q20(si+1:si+Tp,si+Tp+1:si+Tp+Tm) = + Q20(si+1:si+Tp,si+Tp+1:si+Tp+Tm) &
$NTR     &                                  - tmp(si+1:si+Tp,si+Tp+1:si+Tp+Tm) 
!       ! Extra time-reversal sign when T is conserved
$TR     Q20(si+1:si+Tp,si+Tp+1:si+Tp+Tm) = - Q20(si+1:si+Tp,si+Tp+1:si+Tp+Tm) &
$TR     &                                  - tmp(si+1:si+Tp,si+Tp+1:si+Tp+Tm)
        
        ! And then we abuse hermeticity of these operators
        Q20(si+Tp+1:si+Tp+Tm, si+1:si+Tp) = &
        &                            transpose(Q20(si+1:si+Tp,si+Tp+1:si+Tp+Tm))
        
        si = si +   Tm  +   Tp
        sb = sb + 2*Tm  + 2*Tp
      enddo
    endif

  end function calc_Q20

  subroutine read_inertia(file_number)
    !---------------------------------------------------------------------------
    ! Subroutine to read the &inertia/ namelist from the specified file (via the
    ! specified channel) or from STDIN if the variables are not present.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   file_number : optional integer. If present, read from (open) channel
    !                 with this number. If absent, read from STDIN.
    !---------------------------------------------------------------------------
    integer(dp), intent(in), optional   :: file_number
    integer :: k
#if(USE_MPI>0)
    integer :: mpi_err
#endif

    NameList /inertia/ inertia_l, inertia_m, spme_oracle

    ! Sanity check
    if(N_inertia .lt. 4) then
      call stp('N_inertia has to be larger than 4, in order to include at least Q20, Q22, Q30 and Q32.')
    endif

    allocate(inertia_l(N_inertia)) ; inertia_l = -1
    allocate(inertia_m(N_inertia)) ; inertia_m = -1

    ! only the very first MPI rank reads input
    if(MPI_RANK.eq.0) then
      if(present(file_number)) then
        read (unit=file_number, nml=inertia)
      else
        read (unit=*, nml=inertia)
      endif

      ! Some sanity checks
      do k=1, N_inertia
        if(inertia_l(k) .eq. -1) then
          call stp('Number of elements in inertia_l does not match N_inertia.')
        endif

        if(inertia_l(k) .gt. maxmoment) then
          call stp('Cannot compute inertia for Qlm with l > Maxmoment.')
        endif

        if(inertia_m(k) .eq. -1) then
          call stp('Number of elements in inertia_m does not match N_inertia.')
        endif

        if(inertia_m(k) .gt. inertia_l(k)) then
          call stp('Cannot compute inertia for Qlm with m > l.')
        endif

        if( k .le. 4 ) then
          if(inertia_l(k) .ne. inertia_l_hardcoded(k)) then
            print *, k, inertia_l_hardcoded(k), inertia_l(k)
            call stp('The first four entries in inertia_l have to be l = 2,2,3,3 .')
          endif
          if(inertia_m_hardcoded(k) .ne. inertia_m_hardcoded(k)) then
            print *, k, inertia_m_hardcoded(k), inertia_m(k)
            call stp('The first four entries in inertia_l have to be l = 0,2,0,2 .')
          endif
        endif
      enddo
    endif

    ! ... and then broadcast to all ranks
#if(USE_MPI > 0)
    call MPI_Bcast(inertia_l, N_inertia, MPI_INTEGER,0, MPI_COMM_WORLD, mpi_err)
    call MPI_Bcast(inertia_m, N_inertia, MPI_INTEGER,0, MPI_COMM_WORLD, mpi_err)
    call MPI_Bcast(spme_oracle, 1, MPI_LOGICAL,0, MPI_COMM_WORLD, mpi_err)
#endif
  end subroutine read_inertia
   
end module fission_MOI



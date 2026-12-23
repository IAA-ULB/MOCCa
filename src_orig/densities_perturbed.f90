submodule (densities) densities_perturbed
!==============================================================================
!
! Implementation submodule of module densities: densities_perturbed
! The interfaces live in module densities (src_orig/densities.f90).
!
!==============================================================================


 implicit none

contains

module function densit_offdiag_ph_symmetric(rho) result(R_total)
    !------------------------------ ---------------------------------------------
    ! Calculate the symmetric part(*) of the particle-hole mean-field densities, 
    ! based on arbitrary matrix rho.
    !
    ! TODO: explain "symmetric part"
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input :
    !   rho      real/complex matrix
    !
    ! Output:
    !   R_total     densityvector   values of the mean-field densities.
    !----------------------------------------------------------------------------

    complex(KIND=dp), intent(in) :: rho(:,:)
    type(DensityVector)          :: R, R_total

    complex(KIND=dp)          :: weight_sym
    integer                   :: wave_i       , wave_j
    integer                   :: wave_global_i, wave_global_j, B, si, N
    integer                   :: it_i, it_j, it, der_index_i,der_index_j
    integer                   :: k

    integer :: i, c, jc, nw

    ! On-the-fly scratch (store_derivatives = .false.): the I side (outer
    ! wave) uses one thread-private slot, the J side the shared chunk
    ! cache holding kcach wave sets. Both are referenced by the on-the-fly
    ! variant of the off-diagonal expression.
    real(KIND=dp), allocatable :: DendPsiI(:,:,:,:), DenddPsiI(:,:,:,:)
    real(KIND=dp), allocatable :: DendPsiJ(:,:,:,:), DenddPsiJ(:,:,:,:)

$SPWF_DECLARATION
    call start_timer(T_den_perturbed_sym)

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Allocation and initialization
$INITIALIZATION
    ! Explicit allocation of this array; below we will be incrementing densities!
    if(.not. allocated(R%chargedensity)) allocate(R%chargedensity(nx,ny,nz))

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Zero the current density
$ZEROING
    R%chargedensity = 0.0d0
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Make a copy to ensure everything is allocated and zero'd
    R_total = R
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Correctly set the pointers to the spwfs
    ! This should always be the HF basis!
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    DenPsi   => HFPsi    ; DenDPsi   => HFDPsi
    DenddPsi => HFddPsi  ; DendddPsi => HFdddpsi
    call start_timer(T_den_ph)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! PARTICLE-HOLE DENSITIES
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    if(.not. store_derivatives) then
      allocate(DendPsiJ(mv,3,4,kcach), DenddPsiJ(mv,6,4,kcach))
    endif
!$OMP PARALLEL PRIVATE(si, B, N, it,                &
!$OMP                  wave_i       ,wave_j       , &
!$OMP                  wave_global_i,wave_global_j, &
!$OMP                  der_index_i  ,der_index_j,i, &
!$OMP                  k, weight_sym, c, jc, nw, &
$OMP_DENSITY_VARS
!$OMP                 )                             &
!$OMP          FIRSTPRIVATE (R)                     &
!$OMP          SHARED ( rho, HFBlocks, R_total,     &
!$OMP                   spwf_map, denpsi, dendpsi,  &
!$OMP                   sx, sy, sz,                 &
!$OMP                   mv, denddpsi, store_derivatives, &
!$OMP                   DendPsiJ, DenddPsiJ) DEFAULT(PRIVATE)
    ! Note: R is FIRSTPRIVATE, to ensure it is correctly ZERO'd in EVERY
    !       thread.

    if(.not. store_derivatives) then
      allocate(DendPsiI(mv,3,4,1), DenddPsiI(mv,6,4,1))
    endif

    do B=1,8
      N = HFBlocks(B) ; if(N.eq.0) cycle
      si = sum(HFBlocks(1:B-1)) ! offset has to be explicitly calculated for OpenMP
      ! Isospin is neutron in the first half of blocks, proton in the rest
      it = 1
      if(B .ge. 5) it = 2
      if(store_derivatives) then
!$OMP DO COLLAPSE(2) SCHEDULE(STATIC)
      do wave_i=si+1,si+N                ! Loop over the local spwf index
        do wave_j=si+1,si+N
          ! Note: the i-based indexing could be moved to the i-loop, but not all
          !       compiler versions then accept the COLLAPSE statement in the
          !       OpenMP clause.
          wave_global_i = spwf_map(wave_i)  ! Global spwf index
          der_index_i = wave_i
          wave_global_j = spwf_map(wave_j)  ! Global spwf index
          der_index_j = wave_j
          !----------------------------------------------------------------------------
          ! The summation weights for particle-hole densities
          weight_sym = 0.5d0*( &
          &      rho(wave_global_i, wave_global_j) + rho(wave_global_j, wave_global_i))
$TR       weight_sym = 2 * weight_sym ! <------ factor two for time-reversal symmetry

          if (abs(weight_sym) >= 1e-10_dp) then
            do i=1,mv
$EXPRESSION_OFFDIAG_SYMMETRIC
            enddo
          endif
        enddo
      enddo
!$OMP END DO
      else
        ! Chunked on-the-fly evaluation: cache the derivatives of kcach
        ! inner (J-side) waves per chunk, then pair the cache against
        ! every outer wave. O(n + n^2/kcach) Derive calls per block and
        ! mat-vec instead of O(n^2). The accumulation order per mesh
        ! point and thread is unchanged (STATIC schedule, ascending c).
        do jc = si, si+N-1, kcach
          nw = min(kcach, si+N-jc)
!$OMP DO SCHEDULE(STATIC)
          do c = 1, nw
            wave_j = jc + c
            wave_global_j = spwf_map(wave_j)
#if(USE_Periodic==0)
            do k=1,4
              call Derive_tot(denPsi(:,k,wave_j), sx(k,wave_j), sy(k,wave_j), sz(k,wave_j), &
             &                DendPsiJ(:,:,k,c), DenddPsiJ(:,:,k,c))
            enddo
#else
            do k=1,2
              call Derive_tot_periodic(denPsi(:,(2*k-1):2*k,wave_j), &
             &                sx((2*k-1):2*k,wave_j), sy((2*k-1):2*k,wave_j), &
             &                sz((2*k-1):2*k,wave_j), &
             &                DendPsiJ(:,:,(2*k-1):2*k,c), DenddPsiJ(:,:,(2*k-1):2*k,c))
            enddo
#endif
          enddo
!$OMP END DO
          ! implicit barrier: the chunk cache is complete
!$OMP DO SCHEDULE(STATIC)
          do wave_i=si+1, si+N
            wave_global_i = spwf_map(wave_i)
#if(USE_Periodic==0)
            do k=1,4
              call Derive_tot(denPsi(:,k,wave_i), sx(k,wave_i), sy(k,wave_i), sz(k,wave_i), &
             &                DendPsiI(:,:,k,1), DenddPsiI(:,:,k,1))
            enddo
#else
            do k=1,2
              call Derive_tot_periodic(denPsi(:,(2*k-1):2*k,wave_i), &
             &                sx((2*k-1):2*k,wave_i), sy((2*k-1):2*k,wave_i), &
             &                sz((2*k-1):2*k,wave_i), &
             &                DendPsiI(:,:,(2*k-1):2*k,1), DenddPsiI(:,:,(2*k-1):2*k,1))
            enddo
#endif
            do c = 1, nw
              wave_j = jc + c
              wave_global_j = spwf_map(wave_j)
              !------------------------------------------------------------------
              ! The summation weight for the particle-hole density
              !------------------------------------------------------------------
              weight_sym = 0.5d0*(rho(wave_global_i,wave_global_j) &
                                + rho(wave_global_j,wave_global_i))
$TR       weight_sym = 2 * weight_sym ! <------ factor two for TR symmetry
              if (abs(weight_sym) >= 1e-10_dp) then
                do i=1,mv
$EXPRESSION_OFFDIAG_SYMMETRIC_OTF
                enddo
              endif
            enddo
          enddo
!$OMP END DO
          enddo ! chunk loop
        endif
    enddo

    if(.not. store_derivatives) then
      deallocate(DendPsiI, DenddPsiI)
    endif
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Calculation of the 'derived' densities, densities obtainable by
    ! deriving other ones.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    do it=1,2
$DERIVATION_OFFDIAG_SYMMETRIC
    enddo
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Calculate the densities in isospin representation
$ISOSPINCOUPL_SYMMETRIC

!$OMP CRITICAL
    R_total = R_total + R
!$OMP END CRITICAL
!$OMP END PARALLEL
    call stop_timer(T_den_ph)

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Construct the charge density
    call construct_charge_density(R_total, sx_rho, sy_rho, sz_rho)

    call stop_timer(T_den_perturbed_sym)

end function densit_offdiag_ph_symmetric

end submodule densities_perturbed

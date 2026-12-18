submodule (densities) densities_diag
!==============================================================================
!
! Implementation submodule of module densities: densities_diag
! The interfaces live in module densities (src_orig/densities.f90).
!
!==============================================================================


 implicit none

contains

module function densit(rho, kappa) result(R)
    !---------------------------------------------------------------------------
    ! Calculate all of the mean-field densities, both normal and pairing. 
    ! This includes the calculation of the charge density.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Input :
    !   rho      real vector     diagonal matrix elements of the density in
    !                            either the HF or canonical basis
    !   kappa    real matrix     matrix elements of the anomalous density
    !                            in the HF-basis.
    ! Output:
    !   R        densityvector   values of the mean-field densities.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Remarks: 
    ! * the full-matrix storage of kappa in the BCS case is wasteful, but is 
    !   necessary to not have to change the interface of this function.
    ! * this routine assumes the right set of SPWFs are in the right location,
    !   meaning that (if necessary) the canonical basis has already been 
    !   constructed.  
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in) :: rho(:), kappa(:,:)
    type(DensityVector)       :: R

    integer                    :: i, k, it, wave, wave2, B, N, si, N2, T
    integer                    :: wave_global, wave2_global, der_index
    real(KIND=dp)              :: weight
    real(KIND=dp), allocatable :: kappa_cut(:,:)

$SPWF_DECLARATION

#if(USE_MPI>0)
    integer      :: mpi_err
#endif
    call start_timer(T_densities)

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Allocation and initialization
$INITIALIZATION


    if(.not.allocated(R%divJ)) then
      allocate(R%divJ(nx*ny*nz,4))
    endif
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Zero the current density
    ! Band-limited density assembly: runtime flag and build support check
    !---------------------------------------------------------------------------
    if(spectral_extension) then
      if(.not. spectral_ext_build_ok) then
        call stp('spectral_extension=.true. is not supported for this build: '// &
        &        'the particle-hole densities of this functional are not the '//  &
        &        'standard set (D_I_I, D_Nm_Nm, C_I_NS), or the build uses FAM '//&
        &        'or density summation (DENSUM=1).')
      endif
#if(USE_Periodic>0)
      call stp('spectral_extension is not implemented for periodic boundary conditions.')
#endif
      if(.not. allocated(fine_D_I_I)) then
        allocate(fine_D_I_I(2*nx,2*ny,2*nz,2), fine_D_Nm_Nm(2*nx,2*ny,2*nz,2),&
        &        fine_C_I_NS(2*nx,2*ny,2*nz,3,3,2),                          &
        &        fine_psi(2*nx,2*ny,2*nz,4), fine_dpsi(2*nx,2*ny,2*nz,3,4))
      endif
      fine_D_I_I = 0.0_dp ; fine_D_Nm_Nm = 0.0_dp ; fine_C_I_NS = 0.0_dp
      call initialize_extension()
    endif
$ZEROING
    R%divJ = 0.0d0
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Correctly set the pointers to the spwfs
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    select case(PairingType)
    case(0,1)
      ! HF or BCS Calculation
      DenPsi   => HFPsi    ; DenDPsi   => HFDPsi 
      DenddPsi => HFddPsi  ; DendddPsi => HFdddpsi
    case(2)
      ! HFB calculation
      if(.not. efficientHFB) then
        DenPsi    => CanPsi   ; DenDPsi   => CanDPsi 
        DenddPsi  => CanddPsi ; DendddPsi => Candddpsi
      else
        DenPsi    => HFPsi    ; DenDPsi   => HFDPsi 
        DenddPsi  => HFddPsi  ; DendddPsi => HFdddpsi      
      endif
    end select
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

    call start_timer(T_den_ph)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! PARTICLE-HOLE DENSITIES
    do wave=1,nwt_local              ! Loop over the local spwf index
        wave_global = spwf_map(wave) ! Global spwf index
    
        ! Isospin is neutron in the first half of blocks, proton in the rest
        it = 2
        if(wave_global.le.nwn) it = 1
        
        ! For ordinary densities
        weight  = rho(wave_global) 

        !---------------------------------------------------------------------------
        ! Perform some gymnastics to see where we are getting the information
        ! on derivatives: in memory (target_index = wave) or by calculation
        ! on the fly.
        if(store_derivatives) then
          ! We have centrally stored derivative information
          der_index = wave
        else
          der_index = 1
          call start_timer(T_den_deriv)
#if(USE_Periodic==0)
          do k=1,4
           call Derive_tot(denPsi(:,k,wave), sx(k,wave), sy(k,wave), sz(k,wave), &
           &                                           dendPsi(:,:,k,der_index), &
           &                                           denddPsi(:,:,k,der_index))
          enddo
#else
          do k=1,2
           call Derive_tot_periodic(denPsi   (:,   (2*k-1):2*k,wave),     &
           &                        sx       ((2*k-1):2*k,wave),          &
           &                        sy       ((2*k-1):2*k,wave),          &
           &                        sz       ((2*k-1):2*k,wave),          &
           &                        dendpsi  (:,:,(2*k-1):2*k,der_index), &
           &                        denddpsi (:,:,(2*k-1):2*k,der_index))
          enddo
#endif
          call stop_timer(T_den_deriv)
        endif


        !---------------------------------------------------------------------------

        call start_timer(T_den_expr)
        if(spectral_extension) then
          ! Band-limited (Galerkin) density assembly: this state's spwf and
          ! its gradient are extended onto the half-spaced mesh, where the
          ! quadratic products of the densities are exactly representable,
          ! and accumulated in the fine working arrays.
          call add_ph_densities_fine(wave, der_index, weight, it)
        else
          do i=1,mv
$EXPRESSION
$DERIVATION_SUM_SPWF_PH
          enddo
        endif
        call stop_timer(T_den_expr)

        ! Separate expression for the sum of divJ - see comments in that function
        call start_timer(T_den_divJ)
        R%divJ(:,it) = R%divJ(:,it) + weight * divJ_spwf(der_index)
        call stop_timer(T_den_divJ)
    enddo
    call stop_timer(T_den_ph)

    !---------------------------------------------------------------------------
    ! Band-limited density assembly: restrict the fine-mesh particle-hole
    ! densities onto the physical mesh. Restriction is linear, so per-rank
    ! restricted partials can still be summed by the standard MPI reduction
    ! of the density vectors further down.
    !---------------------------------------------------------------------------
    if(spectral_extension) call project_ph_densities(R)

    call start_timer(T_den_pp)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! PAIRING DENSITIES
    select case (PairingType) 
    case(0)
      !----------------------------------------
      ! HF calculation, no need to get the gaps
      !----------------------------------------
    case(1)
      !----------------------------------------------
      ! BCS calculation, the sums are over i == ibar.
      !----------------------------------------------
      do wave=1,nwt_local              ! local index of the spwf
          wave_global = spwf_map(wave) ! global index of the spwf
          ! Isospin is neutron in the first half of blocks, proton in the rest
          it = 2
          if(wave_global.le.nwn) it = 1
          weight  = 2 * kappa_can(wave_global) * Pcutoffs(wave_global)**2
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
          ! Note about the factor two in the weight:
          ! 
          ! \tilde{\rho}(r) = \sum_{ij} \kappa_{ij} \phi_j(r) \phi_i(r)
          ! 
          ! Now kappa_ij is only non-zero if both spwfs have opposite signature, 
          ! meaning that the summation can be split into two parts.
          !
          ! \tilde{\rho}(r) = \sum_{i>0,j<0} \kappa_{ij} \chi_{ji}(r)
          !                 + \sum_{i<0,j>0} \kappa_{ij} \chi_{ji}(r)
          !
          ! with chi_ji(r) the spatial contribution of spwfs i and j to whatever
          ! the pairing density is. These two parts are identical because of
          ! the skew symmetry of chi and kappa.
          !
          ! Historically in MOCCa and this code, this factor two was absorbed 
          ! in the definition of the pairing strengths, but no longer.
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 

          do i=1,mv
$BCSEXPRESSION
$DERIVATION_SUM_SPWF_BCS
          enddo
      enddo
    case(2)
      !-------------------------------------------------------------------------
      ! HFB calculations: full summations.
      !-------------------------------------------------------------------------
      ! Sum the pairing densities in the HFbasis. This could be done in the 
      ! canonical basis, but this would surely be less straightforward because
      ! of the presence of pairing cutoffs.
      DenPsi    => HFPsi   ; DenDPsi   => HFdPsi 
      DenddPsi  => HFddPsi ; DendddPsi => HFdddpsi

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Tricky loop-structure due to MPI implementation. 
      ! The previous implementation for kappa_cut did not generalize easily, 
      ! since it was constructed for each symmetry-block separately.
      ! The new implementation just constructs kappa_cut completely before 
      ! summing any of the pairing densities.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

      ! a) start out by "just" copying kappa
      allocate(kappa_cut(nwt,nwt))
      kappa_cut = kappa
      if((.not. diagsphamil)) then
        kappa_cut = transform_mat(kappa_cut, HFTransfo)
      endif

      si = 0
      do B=1,8,2  ! <------- this loop ranges over the global set of spwfs
        N = HFBlocks_global(B) ;  if (N.eq.0) cycle
        N2= HFBlocks_global(B+1)
        T = N+N2
        it = 2          
        if( B.le. 4) it = 1

        !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! Calculation of the pairing cutoffs * kappa
        !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! W.R. Nasty bug 07/04/'22
        ! The multiplication by the cutoffs needs to happen for ALL matrix
        ! elements of kappa, not just the ones that are used to sum the 
        ! pairing densities. The reason is that the HFTransfo transformation 
        ! does see all of them, at least as it is coded at the moment.
        ! We could use the symmetries of kappa to reduce the workload, but 
        ! this is only O(nwt**2) effort and the implementation would depend on 
        ! whether or not Timereversal is broken.
        do wave=1,T
          do wave2=1,T
            kappa_cut(si+wave,si+wave2) = kappa_cut(si+wave,si+wave2) &
            &                     *Pcutoffs(si+wave)*Pcutoffs(si+wave2)
          enddo
        enddo
        si = si + N + N2
      enddo

      ! transform back to the HFbasis
      if((.not. diagsphamil)) then
        kappa_cut = transform_mat(kappa_cut, transpose(HFTransfo))
      endif

      ! with kappa_cut in hand, we can turn to the summation of the densities.
      si = 0
      do B=1,8,2  ! <------- this loop ranges over the LOCAL set of spwfs
        N = HFBlocks(B) ;  if (N.eq.0) cycle
        N2= HFBlocks(B+1)
        T = N+N2
        it = 2          
        if( B.le. 4) it = 1

        do wave=1,N                         ! local index of the spwf
          wave_global = spwf_map(si+wave)   ! global index of the spwf
$TR          do wave2=wave,N               
$NTR          do wave2=N+1,N+N2      
                wave2_global = spwf_map(si+wave2)

            weight=2*kappa_cut(wave_global,wave2_global)
            ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
            ! Note about the factor two in the weight:
            ! 
            ! \tilde{\rho}(r) = \sum_{ij} \kappa_{ij} \phi_j(r) \phi_i(r)
            !  
            ! Now kappa_ij is only non-zero if both spwfs have opposite signature, 
            ! meaning that the summation can be split into two parts.
            !
            ! \tilde{\rho}(r) = \sum_{i>0,j<0} \kappa_{ij} \chi_{ji}(r)
            !                 + \sum_{i<0,j>0} \kappa_{ij} \chi_{ji}(r)
            !
            ! with chi_ji(r) the spatial contribution of spwfs i and j to whatever
            ! the pairing density is. These two parts are identical because of
            ! the skew symmetry of chi and kappa.
            !
            ! Historically in MOCCa and this code, this factor two was absorbed 
            ! in the definition of the pairing strengths, but no longer.
            ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
            ! In the HFB case, there is an EXTRA degeneracy that we exploit.
            ! When signature is conserved we know that 
            !
            !         ( 0          kappa^{+-})
            ! kappa = (                      )
            !         ( kappa^{-+}  0        )
            !
            ! and using this structure is exactly the factor two used above.
            !
            ! If there is time-reversal symmetry, we know in addition that 
            ! kappa^{+-} itself is symmetric, hence the factor two below this 
            ! comment. Note that it doesn't get applied for the diagonal
            ! component.
            ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -         
$TR            if(wave.ne.wave2) weight = 2 * weight

            do i=1,mv
$HFBEXPRESSION
$DERIVATION_SUM_SPWF_HFB
            enddo
          enddo
        enddo
        si = si + N + N2
      enddo
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      ! We (possibly) changed these pointers, and now make sure they are still
      ! pointing the right way
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      select case(PairingType)
      case(0,1)
        ! HF or BCS Calculation
        DenPsi   => HFPsi    ; DenDPsi   => HFDPsi 
        DenddPsi => HFddPsi  ; DendddPsi => HFdddpsi
      case(2)
        ! HFB calculation
        if(.not. efficientHFB) then
          DenPsi    => CanPsi   ; DenDPsi   => CanDPsi 
          DenddPsi  => CanddPsi ; DendddPsi => Candddpsi
        else
          DenPsi    => HFPsi    ; DenDPsi   => HFDPsi 
          DenddPsi  => HFddPsi  ; DendddPsi => HFdddpsi      
        endif
      end select
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      ! clean up explicitly
      deallocate(kappa_cut)
    end select
    call stop_timer(T_den_pp)
    
#if(USE_MPI > 0)
   call start_timer(T_allreduce)
   ! Sum the density over all processes
$MPIDEN
   call stop_timer(T_allreduce)
#endif
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Calculation of the 'derived' densities, densities obtainable by 
    ! deriving other ones. 
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    call start_timer(T_den_der)
    do it=1,2
$DERIVATION
    enddo  
    call stop_timer(T_den_der)

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Calculate the densities in isospin representation 
$ISOSPINCOUPL

    R%divJ(:,3) = R%divJ(:,1) + R%divJ(:,2)
    R%divJ(:,4) = R%divJ(:,1) - R%divJ(:,2)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Construct the charge density
    call construct_charge_density(R, sx_rho, sy_rho, sz_rho)

    call stop_timer(T_densities)
end function densit


subroutine add_ph_densities_fine(wave, der_index, weight, it)
    !---------------------------------------------------------------------------
    ! Band-limited (Galerkin) assembly of the particle-hole densities
    ! D_I_I, D_Nm_Nm and C_I_NS for one state: the spwf and its gradient are
    ! extended onto the half-spaced mesh (where their quadratic products are
    ! exactly representable, i.e. alias-free), the densities are evaluated
    ! there with the same pointwise expressions as the standard path, and
    ! accumulated in the fine working arrays. project_ph_densities
    ! restricts them onto the physical mesh after the state summation.
    !
    ! The per-state reflection sectors sx/sy/sz select the sector slots of
    ! the extension, exactly as for Derive_tot; the products of sector
    ! functions are even, so the fine densities are restricted with the
    ! even-sector (+1) operators.
    !---------------------------------------------------------------------------
    integer, intent(in)       :: wave, der_index, it
    real(KIND=dp), intent(in) :: weight

    integer       :: k, d, s, i2, j2, k3
    real(KIND=dp) :: c1, c2, c3, c4

    do k=1,4
      fine_psi(:,:,:,k) = extend_3D(DenPsi(:,k,wave), sx(k,wave), sy(k,wave), &
      &                             sz(k,wave))
    enddo
    do d=1,3
      do k=1,4
        ! The derivative DendPsi(:,d,k) has the opposite reflection parity
        ! of the spwf on its own derivative axis (and unchanged parity on
        ! the two other axes), so its extension must use the flipped sector
        ! there: d/dx of a sector-s function is a sector-(minus s) function.
        fine_dpsi(:,:,:,d,k) = extend_3D(DendPsi(:,d,k,der_index),           &
        &                                merge(-sx(k,wave), sx(k,wave), d==1),&
        &                                merge(-sy(k,wave), sy(k,wave), d==2),&
        &                                merge(-sz(k,wave), sz(k,wave), d==3))
      enddo
    enddo

    do k3=1,2*nz
      do j2=1,2*ny
        do i2=1,2*nx
          c1 = fine_psi(i2,j2,k3,1)
          c2 = fine_psi(i2,j2,k3,2)
          c3 = fine_psi(i2,j2,k3,3)
          c4 = fine_psi(i2,j2,k3,4)

          fine_D_I_I(i2,j2,k3,it) = fine_D_I_I(i2,j2,k3,it)                   &
          &         + weight * ( c1*c1 + c2*c2 + c3*c3 + c4*c4 )

          fine_D_Nm_Nm(i2,j2,k3,it) = fine_D_Nm_Nm(i2,j2,k3,it)               &
          &         + weight * ( fine_dpsi(i2,j2,k3,1,1)**2 + fine_dpsi(i2,j2,k3,1,2)**2 &
          &         + fine_dpsi(i2,j2,k3,1,3)**2 + fine_dpsi(i2,j2,k3,1,4)**2    &
          &         + fine_dpsi(i2,j2,k3,2,1)**2 + fine_dpsi(i2,j2,k3,2,2)**2    &
          &         + fine_dpsi(i2,j2,k3,2,3)**2 + fine_dpsi(i2,j2,k3,2,4)**2    &
          &         + fine_dpsi(i2,j2,k3,3,1)**2 + fine_dpsi(i2,j2,k3,3,2)**2    &
          &         + fine_dpsi(i2,j2,k3,3,3)**2 + fine_dpsi(i2,j2,k3,3,4)**2 )

          do d=1,3
            fine_C_I_NS(i2,j2,k3,d,1,it) = fine_C_I_NS(i2,j2,k3,d,1,it)       &
            &     + weight * ( c1*fine_dpsi(i2,j2,k3,d,4)                     &
            &                - c2*fine_dpsi(i2,j2,k3,d,3)                     &
            &                + c3*fine_dpsi(i2,j2,k3,d,2)                     &
            &                - c4*fine_dpsi(i2,j2,k3,d,1) )
            fine_C_I_NS(i2,j2,k3,d,2,it) = fine_C_I_NS(i2,j2,k3,d,2,it)       &
            &     + weight * ( - c1*fine_dpsi(i2,j2,k3,d,3)                   &
            &                - c2*fine_dpsi(i2,j2,k3,d,4)                     &
            &                + c3*fine_dpsi(i2,j2,k3,d,1)                     &
            &                + c4*fine_dpsi(i2,j2,k3,d,2) )
            fine_C_I_NS(i2,j2,k3,d,3,it) = fine_C_I_NS(i2,j2,k3,d,3,it)       &
            &     + weight * ( c1*fine_dpsi(i2,j2,k3,d,2)                     &
            &                - c2*fine_dpsi(i2,j2,k3,d,1)                     &
            &                - c3*fine_dpsi(i2,j2,k3,d,4)                     &
            &                + c4*fine_dpsi(i2,j2,k3,d,3) )
          enddo
        enddo
      enddo
    enddo

  end subroutine add_ph_densities_fine


subroutine project_ph_densities(R)
    !---------------------------------------------------------------------------
    ! Restrict the fine-mesh particle-hole densities onto the physical mesh:
    ! the Galerkin projection onto the band-limited subspace, i.e. the
    ! densities the collocation scheme carries are the band-limited
    ! representatives of the assembled fine-mesh densities. Restriction is
    ! linear, so per-rank restricted partials are summed by the standard MPI
    ! reduction of the density vectors.
    !
    ! D_I_I and D_Nm_Nm are quadratic forms in the spwf components and
    ! their gradients: products of two sector functions carry the product
    ! of the parities, hence even under every reflection (+1,+1,+1). The
    ! spin-orbit density C_I_NS(d,s) mixes the spwf components paired by
    ! the spin matrix s; its reflection parities (read off the sector
    ! arguments the standard path passes to Derive_X/Y/Z when
    ! differentiating the accumulated C_I_NS) are (minus one) under every
    ! reflection for d == s, and (minus one) only under the reflection of
    ! the axis that is neither the derivative axis d nor the spin axis s
    ! for d != s. Each component is restricted with its own sector
    ! operator.
    !---------------------------------------------------------------------------
    type(DensityVector), intent(inout) :: R

    integer                    :: it, d, s
    integer                    :: scx, scy, scz

    do it=1,2
      R%D_I_I(:,it) = &
      &   reshape(restrict_3D(fine_D_I_I(:,:,:,it), +1, +1, +1), (/mv/))
      ! The Galerkin projection of the positive fine-mesh density is not
      ! pointwise positive: the cardinal sidelobes let it undershoot below
      ! zero at the (empty) box edges and in the low-density surface region,
      ! at the Gibbs level of the projection. The density-dependent functional
      ! terms carry fractional powers of D_I_I (sigma, beta, gamma exponents),
      ! which are not defined for negative arguments, so the projected density
      ! is clamped at zero. The clamping bias is second order in the
      ! undershoot: the projection error is orthogonal to the band-limited
      ! subspace the functional densities live in.
      where(R%D_I_I(:,it) < 0.0_dp) R%D_I_I(:,it) = 0.0_dp

      R%D_Nm_Nm(:,it) = &
      &   reshape(restrict_3D(fine_D_Nm_Nm(:,:,:,it), +1, +1, +1), (/mv/))

      if(allocated(R%C_I_NS)) then
        do s=1,3
          do d=1,3
            scx = +1 ; scy = +1 ; scz = +1
            if(d == s) then
              scx = -1 ; scy = -1 ; scz = -1
            else
              if(d /= 1 .and. s /= 1) scx = -1
              if(d /= 2 .and. s /= 2) scy = -1
              if(d /= 3 .and. s /= 3) scz = -1
            endif
            R%C_I_NS(:,d,s,it) = &
            &  reshape(restrict_3D(fine_C_I_NS(:,:,:,d,s,it), scx, scy, scz), (/mv/))
          enddo
        enddo
      endif
    enddo

  end subroutine project_ph_densities


end submodule densities_diag

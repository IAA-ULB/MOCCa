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
module Coulombmod
 !==============================================================================
 ! Module that solves the Coulomb problem for the charge density (and is able
 ! to construct said charge density.)
 !==============================================================================
 ! Hephaestos keywords
 !
 !   REDUX  : $REDUX
 !   REDUY  : $REDUY
 !   REDUZ  : $REDUZ
 !
 !   FULLX  : $FULLX
 !   FULLY  : $FULLY
 !   FULLZ  : $FULLZ
 !
 !==============================================================================
 !
 ! Reminder about Coultreatment
 !
 !   (0) => No Coulomb
 !   (1) => Ordinary: direct and exchange
 !   (2) => Only direct
 !==============================================================================

 use geninfo,          only: nx, ny, nz, dx, dy, dz, dp, stp, fold_mesh_axes, meshindex
 use derivatives,      only: BC, coul_offset_x, coul_offset_y, coul_offset_z, &
 &                           initialize_fd_laplacian, coulomb_laplacian, &
 &                           coulomb_inv_laplacian, coulomb_boundary_fold, &
 &                           clean_fd_laplacian
 use densities,        only: densityvector, potentialvector
 use parameterization, only: dp, e2, dv, coulorder, coultreatment
 use compilation,      only: pi
 use timing,           only: start_timer, stop_timer, T_coulomb
 
 implicit none (type, external)

 public
 !------------------------------------------------------------------------------
 !Precision required of the Coulomb Solvers; gets dynamically set as a function
 ! of dx down below
 real(KIND=dp)              :: Prec
 ! The geometry of the enlarged Coulomb box: BC and the coul_offset_* offsets
 ! of the physical mesh, together with the finite-difference stencil that
 ! applies to it, are provided by the derivatives module.
 !------------------------------------------------------------------------------
 ! Arrays containing,
 ! 1) the values of the spherical harmonics on the extended mesh and
 ! 2) the value of the radial coordinate r on the extended mesh.
 !------------------------------------------------------------------------------
 real(KIND=dp), allocatable, target :: spherical_harmonics_coulomb(:,:,:,:,:,:)
 real(KIND=dp), allocatable, target :: r(:,:,:)
 !------------------------------------------------------------------------------
 ! Coordinates of the mesh in the enlarged coulomb box.
 real(KIND=dp), allocatable :: coulmeshx(:), coulmeshy(:), coulmeshz(:)
 real(KIND=dp), allocatable :: coulgrid(:,:)
 !------------------------------------------------------------------------------
 ! Maximum l of the multipole moments to use in the boundary conditions
 ! Currently hardcoded at 8: does not cost anything CPU-time wise and
 ! has been shown to be sufficient in MOCCa.
 integer, parameter :: max_moment_coulomb=8 ! 2 for Kouhei, 8 default
 !------------------------------------------------------------------------------
 ! Offsets for the Coulomb box: provided by the derivatives module.
 !------------------------------------------------------------------------------
 ! Flag indicating whether or not the direct and exchange Coulomb potentials
 ! were read from file. This is by default .false.; it should only happen when
 ! reading .pot files.
 logical :: Coulomb_read_from_file = .false.
 !------------------------------------------------------------------------------
 ! The coefficients of the Coulomb laplacian and the routines that apply
 ! them live in the submodule derivatives_fd of the derivatives module.
 !------------------------------------------------------------------------------
 interface solve_coulomb_worker
  module procedure solve_coulomb_worker_real
  module procedure solve_coulomb_worker_complex
 end interface

contains

 subroutine solve_coulomb(R,F,sx,sy,sz)
    !---------------------------------------------------------------------------
    ! Master routine to solve the Coulomb problem for a given source-density.
    !
    ! Input :
    !     R       : density vector with a precalculated charge density
    !     sx/sy/sz: reflection symmetries of the charge density
    !               these are explicit inputs to accomodate perturbed mean-field
    !               densities whose charge density need not have the same
    !               symmetry properties
    ! Output:
    !     F : potential vector; only the Coulomb fields are modified
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Note: this routine does not calculate the charge density based on the
    !       the proton and neutron densities. This is assumed to have been
    !       done before.
    !---------------------------------------------------------------------------
    type(DensityVector), intent(in)      :: R
    type(PotentialVector), intent(inout) :: F
    integer, intent(in)                  :: sx, sy, sz

    ! Initialize all of the arrays.
    call setup_coulomb(F)
    ! Solve Poissons equation for the charge density
    call solve_coulomb_worker(R%chargedensity,                         &
    &                        F%CoulombPotential, sx, sy, sz)
    ! The exchange potential, dressed with the nucleon form factors
    call calculate_coulomb_exchange(R, F)
    ! Perform a folding of the potentials if needed
    call Obtain_folded_potentials(F, sx, sy, sz)

 end subroutine solve_coulomb

#if($FAM == 1)
 subroutine solve_coulomb_linear_response(R, dR, F, sx, sy, sz)
    !----------------------------------------------------------------------------
    ! Master routine to obtain the linear response of the direct and exchange
    !  Coulomb potentials.
    !
    ! While close to solve_coulomb, this routine exists separately because
    ! the explicit linearisation of the exchange potential requires both
    ! the unperturbed charge density and the perturbation to the charge
    ! density - at least when using the Slater approximation.
    !
    ! Input:
    !    R : density vector with a precalculated charge density
    !    dR: perturbation to the charge density
    !    sx/sy/sz: reflection symmetries of the charge density in R
    ! Output:
    !    F : potential vector containing the response of all potentials
    !        only the Coulomb potentials are modified on output.
    !----------------------------------------------------------------------------
    type(DensityVector), intent(in)      :: R, dR
    type(PotentialVector), intent(inout) :: F
    integer, intent(in)                  :: sx, sy, sz

    ! Initialize all of the arrays.
    call setup_coulomb(F)
    ! Solve Poissons equation for the charge density
    call solve_coulomb_worker(dR%chargedensity,                        &
    &                        F%CoulombPotential, sx, sy, sz)
    ! Linear response of the exchange potential, in the Slater approximation
    ! applied to the point densities possibly dressed with form factors
    call calculate_linear_response_coulomb_exchange(R, dR, F)

    ! Perform a folding of the potentials if needed
    call Obtain_folded_potentials(F, sx, sy, sz)

 end subroutine solve_coulomb_linear_response
#endif

 subroutine solve_coulomb_worker_real(charge_density, coulomb_potential, &
 &                                    sx, sy, sz)
    !-------------------------------------------------------------------------------------
    ! Call the coulomb_solver for real charge densities. Only the direct
    ! potential is solved here; the exchange potential is calculated in the
    ! master routines (Slater approximation on the point densities).
    !
    ! Input:
    !   chargedensity   : the source charge density
    !   sx/sy/sz        : symmetry properties of the charge density
    !
    ! Output:
    !   coulomb_potential : the direct Coulomb potential
    !
    !-------------------------------------------------------------------------------------
    real(KIND=dp), allocatable, intent(in)    :: charge_density(:,:,:)
    real(KIND=dp), allocatable, intent(inout) :: coulomb_potential(:,:,:)
    integer, intent(in)                       :: sx, sy, sz

    call coulomb_solver(charge_density, coulomb_potential, sx,sy,sz)

 end subroutine solve_coulomb_worker_real

  subroutine solve_coulomb_worker_complex(charge_density, coulomb_potential, &
 &                               sx, sy, sz)
    !-------------------------------------------------------------------------------------
    ! Separate the solution of the Coulomb problem for complex charge densities into two
    ! problems for real charge densities; solve both.
    !
    ! Input:
    !   chargedensity   : the source charge density
    !   sx/sy/sz        : symmetry properties of the charge density
    !
    ! Output:
    !   coulomb_potential : the direct Coulomb potential
    !
    !-------------------------------------------------------------------------------------
    complex(KIND=dp), allocatable, intent(in)    :: charge_density(:,:,:)
    complex(KIND=dp), allocatable, intent(inout) :: coulomb_potential(:,:,:)
    integer, intent(in)                          :: sx, sy, sz

    real(KIND=dp), allocatable :: Re_CD(:,:,:), Im_CD(:,:,:)
    real(KIND=dp), allocatable :: Re_CP(:,:,:), Im_CP(:,:,:)

    Re_CD = DBLE(charge_density)    ; Im_CD = AIMAG(charge_density)
    ! These potentials should not have values yet, but this is the same as an allocation with correct sizes...
    Re_CP = DBLE(coulomb_potential) ; Im_CP = AIMAG(coulomb_potential)

    ! Solve the real part ...
    call coulomb_solver(Re_CD, Re_CP, sx, sy, sz)
    ! ... and the imaginary part of the Coulomb equation
    call coulomb_solver(Im_CD, Im_CP, sx, sy, sz)

    ! ... and sum the results
    coulomb_potential  = DCMPLX(Re_CP, Im_CP)

 end subroutine solve_coulomb_worker_complex

 subroutine coulomb_solver(charge_density, coulomb_potential, &
 &                               sx, sy, sz)
    !----------------------------------------------------------------------------------------
    ! Solve the (direct) Coulomb problem for a given (real) charge density.
    !
    ! Input:
    !   chargedensity   : the source charge density
    !   sx/sy/sz        : symmetry properties of the charge density
    !
    ! Output:
    !   coulomb_potential : the direct Coulomb potential
    !
    !----------------------------------------------------------------------------------------
    real(KIND=dp), allocatable, intent(in)    :: charge_density(:,:,:)
    real(KIND=dp), allocatable, intent(inout) :: coulomb_potential(:,:,:)
    integer, intent(in)                       :: sx, sy, sz

    real(KIND=dp), allocatable      :: source(:,:,:)
    integer                         :: i,j,k

    call start_timer(T_coulomb)

    ! Build the finite-difference stencil for the requested discretisation
    ! order; this also sets the number of boundary points BC of the
    ! enlarged Coulomb box.
    call initialize_fd_laplacian(coulorder)


    ! Determine the offsets of the original mesh inside the larger Coulomb mesh
    coul_offset_x = BC ; coul_offset_Y = BC ; coul_offset_z = BC

    ! If any given axis is not actually represented in computer memory, the
    ! offset of the mesh in that direction is zero.
$REDUX  coul_offset_x = 0
$REDUY  coul_offset_y = 0
$REDUZ  coul_offset_z = 0

    if(.not.allocated(Source)) then
        allocate(Source(nx+BC+coul_offset_x, &
        &               ny+BC+coul_offset_y, &
        &               nz+BC+coul_offset_z))
        Source = 0.0_dp
    endif

    !---------------------------------------------------------------------------
    ! Early return if possible
    if(coultreatment.eq.0) then
       call stop_timer(T_coulomb)
       return
    endif
    !---------------------------------------------------------------------------
    ! Set up the source term: - 4 * pi * charge_density
    ! Note that this is set up in the middle of the box, i.e. no source density
    ! at the edges of the Coulomb box
    Source = 0.0_dp
    do k=1,nz
      do j=1,ny
        do i=1,nx
          Source(i+coul_offset_x,j+coul_offset_y,k+coul_offset_z) = &
          &                                  -4*pi*e2*charge_density(i,j,k)
        enddo
      enddo
    enddo
    !---------------------------------------------------------------------------
    ! Set the boundary condition if dealing with non-periodic boundary conditions
    ! In the peridic case, these are automatically taken care of
#if(USE_Periodic == 0)
    call coulomb_bound(Source, sx, sy, sz, coulomb_potential)
#endif
    !---------------------------------------------------------------------------
    ! Solve for the direct coulomb potential: the Kronecker pseudo-inverse
    ! of the interior finite-difference operator, with the Dirichlet
    ! boundary values of coulomb_bound folded into the source.
    ! Note that the symmetry properties (+1,+1,+1) are never changed:
    ! Hephaestos modifies directly the Coulomb_Laplacian routine when necessary
    call solve_coulomb_direct(coulomb_potential, Source, sx, sy, sz)

    call stop_timer(T_coulomb)
    deallocate(source)
 end subroutine coulomb_solver

 subroutine calculate_coulomb_exchange(R, F)
  !-----------------------------------------------------------------------------
  ! This routine calculates the Coulomb exchange potential, in the Slater
  ! approximation, from the POINT proton and neutron densities. When the
  ! charge densities are folded with form factors, the exchange is not folded 
  ! but dressed with the density-dependent renormalisation built from the form factors: 
  ! the proton and neutron blocks receive
  !     U_s = -(3/pi)^(1/3) e2 rho_s^(1/3) mu_s(rho_s) .
  !
  ! A point species carries no charge form factor beyond the mu = 1 limit
  ! for protons, and NO exchange at all for neutrons (G_En = 0).
  !
  ! Input:
  !    R : the density vector with the point proton/neutron densities
  ! Output:
  !    F : F%ExchangePotential(:,:,:,species) carries the exchange of both
  !        blocks; it is never folded.
  !-----------------------------------------------------------------------------
  use geninfo, only: meshindex
  use coulomb_exchange_dressing, only: slater_potential_factor, exchange_dressing_active, &
  &                                    species_has_expansion, proton_species, neutron_species

  type(DensityVector), intent(in)      :: R
  type(PotentialVector), intent(inout) :: F
  real(KIND=dp) :: rho_p, rho_n
  integer       :: i,j,k, mi

  if(Coultreatment.ne.1) then
    F%ExchangePotential = 0.0d0
    return
  endif

  do k=1,nz
    do j=1,ny
      do i=1,nx
        mi = meshindex(i,j,k)
        rho_p = DBLE(R%D_I_I(mi, proton_species))
        rho_n = DBLE(R%D_I_I(mi, neutron_species))
        F%ExchangePotential(i,j,k,proton_species) = -(3.0d0/pi)**(1.0d0/3.0_dp)*e2    &
        &   * slater_potential_factor(rho_p, proton_species)                          &
        &   * rho_p**(1.0_dp/3.0_dp)
        if(exchange_dressing_active() .and. species_has_expansion(neutron_species)) then
          F%ExchangePotential(i,j,k,neutron_species) = -(3.0d0/pi)**(1.0d0/3.0_dp)*e2 &
          &   * slater_potential_factor(rho_n, neutron_species)                       &
          &   * rho_n**(1.0_dp/3.0_dp)
        else
          F%ExchangePotential(i,j,k,neutron_species) = 0.0_dp
        endif
      enddo
    enddo
  enddo
 end subroutine calculate_coulomb_exchange

#if($FAM == 1)
 subroutine calculate_linear_response_coulomb_exchange(R, dR, F)
  !-----------------------------------------------------------------------------
  ! Linear response of the Coulomb exchange potential, in the Slater
  ! approximation applied to the point densities. With folded charge
  ! densities the exchange is dressed (org item 038): the response of
  ! zeta(rho) e_Slater(rho) contains the extra (zeta + rho dzeta/drho) term
  ! through slater_response_factor. Point neutrons have no exchange, hence
  ! no response.
  !
  ! Input:
  !    R, dR : density vectors; the point proton/neutron densities of R and
  !            their perturbations in dR
  ! Output:
  !    F : F%ExchangePotential(:,:,:,species) carries the response of both
  !        blocks; it is never folded.
  !-----------------------------------------------------------------------------
  use geninfo, only: meshindex
  use coulomb_exchange_dressing, only: slater_response_factor, exchange_dressing_active, &
  &                                    species_has_expansion, proton_species, neutron_species

  type(DensityVector), intent(in)      :: R, dR
  type(PotentialVector), intent(inout) :: F
  real(KIND=dp)    :: rho_p, rho_n
  complex(KIND=dp) :: drho_p, drho_n
  integer          :: i,j,k, mi

  if(Coultreatment.ne.1) then
    F%ExchangePotential = 0.0d0
    return
  endif

  ! The linear response of the DRESSED exchange - the order-2 lens factors
  ! behind slater_response_factor - has never been validated: disable the
  ! FAM on dressed exchange until it is.
  if (exchange_dressing_active()) then
    print *, '============================================================='
    print *, ' The linear response of the dressed Coulomb exchange is not  '
    print *, ' validated: the FAM requires point nucleons (no Gaussian     '
    print *, ' expansions of the charge form factors) with coultreatment=1.'
    print *, '============================================================='
    call stp('')
  end if

  do k=1,nz
    do j=1,ny
      do i=1,nx
        mi = meshindex(i,j,k)
        rho_p  = DBLE(R%D_I_I(mi, proton_species))
        rho_n  = DBLE(R%D_I_I(mi, neutron_species))
        drho_p = dR%D_I_I(mi, proton_species)
        drho_n = dR%D_I_I(mi, neutron_species)
        F%ExchangePotential(i,j,k,proton_species) = -(3.0d0/pi)**(1.0d0/3.0_dp)*e2   &
        &     * (1.0_dp/3.0_dp)                                                      &
        &     * slater_response_factor(rho_p, proton_species)                        &
        &     * rho_p**(-2.0_dp/3.0_dp) * drho_p
        if(exchange_dressing_active() .and. species_has_expansion(neutron_species)) then
          F%ExchangePotential(i,j,k,neutron_species) = -(3.0d0/pi)**(1.0d0/3.0_dp)*e2 &
          &     * (1.0_dp/3.0_dp)                                                     &
          &     * slater_response_factor(rho_n, neutron_species)                      &
          &     * rho_n**(-2.0_dp/3.0_dp) * drho_n
        else
          F%ExchangePotential(i,j,k,neutron_species) = 0.0_dp
        endif
      enddo
    enddo
  enddo
 end subroutine calculate_linear_response_coulomb_exchange
#endif

 subroutine obtain_folded_potentials(F, sx, sy, sz)
    !---------------------------------------------------------------------------
    ! Obtain the folded Coulomb potentials (direct and exchange) if needed.
    !
    ! Input:
    !    F : potentialvector with the Coulomb potentials (direct and exchange)
    !        already calculated
    !    sy, sx, sz : symmetry properties of the Coulomb potential in F
    ! Output:
    !    F : potentialvector with the folded Coulomb potentials (direct and
    !        exchange) in line with the Coulomb potentials
    !---------------------------------------------------------------------------
    use folding, only: fold_form_factor_reverse
    use gaussian_expansions, only: mesh_axis
    use nucleon_charge_form_factors, only: ff_proton, ff_neutron, folding_exact_interpolation

    type(PotentialVector), intent(inout) :: F
    integer, intent(in)       :: sx, sy, sz
    integer :: ix,ex,iy,ey,iz,ez
    type(mesh_axis) :: ax, ay, az

    ! Determine the mesh ranges for a shorter call to fold_form_factor_reverse
    ix = coul_offset_x + 1
    ex = coul_offset_x + nx
    iy = coul_offset_y + 1
    ey = coul_offset_y + ny
    iz = coul_offset_z + 1
    ez = coul_offset_z + nz

    ! Obtain the folding of the direct Coulomb potential
    call fold_mesh_axes(sx, sy, sz, ax, ay, az)
    call fold_form_factor_reverse(F%CoulombPotential(ix:ex,iy:ey,iz:ez), &
    &                             F%FoldedCoul, ff_neutron, ff_proton, &
    &                             ax, ay, az, folding_exact_interpolation)

    ! The exchange potential is NOT folded: with folded charge densities it 
    ! is dressed with the form factors instead, on the point densities; 
    ! see calculate_coulomb_exchange.

 end subroutine obtain_folded_potentials

 subroutine setup_coulomb(F)
    !---------------------------------------------------------------------------
    ! Initialize the entire module and the fields in the potentialvector
    !
    ! Input:
    !    F : potentialvector to be initialized
    !---------------------------------------------------------------------------
    use geninfo,            only: inimesh
    use sphericalharmonics, only: generate_spherical_harmonics
    use moments,            only: QuantisationAxis, SecondaryAxis
    use densities,          only: sx_rho, sy_rho, sz_rho

    type(PotentialVector), intent(inout) :: F
    integer       :: i,j,k, ox, oy, oz

    ! The geometry of the enlarged box (BC and the coul_offset_*) is only
    ! known once the finite-difference stencil exists: build it before the
    ! allocations below, which are sized with BC. Repeated calls are no-ops.
    call initialize_fd_laplacian(coulorder)

    ! Determine the offsets of the original mesh inside the larger Coulomb mesh
    coul_offset_x = BC ; coul_offset_Y = BC ; coul_offset_z = BC

    ! If any given axis is not represented, the offset of the mesh in that
    ! direction is zero.
$REDUX  coul_offset_x = 0
$REDUY  coul_offset_y = 0
$REDUZ  coul_offset_z = 0

    ox = nx+BC+coul_offset_x
    oy = ny+BC+coul_offset_y
    oz = nz+BC+coul_offset_z

    !---------------------------------------------------------------------------
    ! Allocate the CoulombPotential array on the full Coulomb mesh
    if(.not.allocated(F%CoulombPotential)) then
      allocate(F%CoulombPotential(ox,oy,oz))
      ! The exchange potential is only defined on the original mesh, per species
      allocate(F%ExchangePotential(nx,ny,nz,2))
    endif
    F%CoulombPotential = 0.0_dp
    F%ExchangePotential = 0.0_dp
    !---------------------------------------------------------------------------
    ! Precision desired of the Coulomb solver
#if( $FAM == 1 )
    prec = 1.d-30/(dx*dy*dz)  ! The precision of the coulomb solver is the determining
                              ! factor in the 'linearity' of the FAM iteration
#else
    prec = 1.d-12/(dx*dy*dz)  ! precision for the solver is not important when doing mean-field calculations
#endif
    !---------------------------------------------------------------------------
    ! Set-up the value of r on the Coulomb mesh.
#if(USE_Periodic == 0)
    if(.not. allocated(r)) then
      call inimesh(coulmeshx,coulmeshy,coulmeshz,nx+BC+coul_offset_x, &
      &                                          ny+BC+coul_offset_y, &
      &                                          nz+BC+coul_offset_z, &
      &                                          coulgrid,0.0d0,0.0d0,0.0d0)

      allocate(r(ox,oy,oz))  ;  r = 0.0_dp
      allocate(spherical_harmonics_coulomb(ox,oy,oz,0:max_moment_coulomb,0:max_moment_coulomb,2))
      spherical_harmonics_coulomb = 0.0_dp

      do k=1,oz
        do j=1,oy
          do i=1,ox
            r(i,j,k) = sqrt(coulmeshx(i)**2 + coulmeshy(j)**2 + coulmeshz(k)**2)
          enddo
        enddo
      enddo

      call generate_spherical_harmonics(max_moment_coulomb,ox,oy,oz,                         &
      &                          coulmeshx,coulmeshy, coulmeshz,spherical_harmonics_coulomb, &
      &                          QuantisationAxis,SecondaryAxis)
    endif
#endif

 end subroutine setup_coulomb

 subroutine coulomb_bound(source, sx, sy, sz, coulomb_potential)
    !-----------------------------------------------------------------------------
    ! Sets correct boundary conditions of the Coulomb potential at the most extreme
    ! points of the Coulomb mesh.
    !
    ! Far from the source, the potential due to a charge at r' experienced at r
    ! (|r'| > |r|) can be written as an expansion in terms of solid harmonics:
    !
    !   (|r -r'|)^-1 = \sum_{l} \sum_{m=-l}^{l} (-1)^m I^{-m}_l(r) R^{m}_l(r')
    !
    ! where the notation is that of Wikipedia; i.e.
    !
    ! - the irregular solid harmonics I^{m}_l(r) are defined as
    !         I^{m}_l(r)  = N Y^m_l(\theta,\phi) / r^{l+1}
    ! - the regular solid harmonics R^{m}_l(r') are defined as
    !         R^{m}_l(r') = N Y^m_l(\theta',\phi') r^{l}
    ! - the spherical harmonics Y^m_l(\theta,\phi)
    ! - N is a normalisation constant
    !      N = \sqrt{4 \pi /(2l+1)}
    !
    ! For the Coulomb potential of a charge distribution \rho_c, this means
    !
    !  V(r) = \int d^3r' (|r -r'|)^-1 \rho_c(r')
    !       = \sum_l \sum_{m=-l}^{l} (-1)^m I^{-m}_l(r) Q_lm
    !
    ! with Q_lm = \int d^3r' R^{m}_l(r') \rho_c(r').
    !
    ! Because Y^{-m}_l = (-1)^m [Y^m_l(\theta,\phi)]^* and - as a consequence -
    ! Q_l(-m) = (-1)^m Q_lm^*, we can rewrite the potential as
    !
    !  V(r)= \sum_l I^{0}_0(r) Q_00 +
    !        \sum_{m=1}^{l} (-1)^m I^{-m}_l(r) Q_lm + (-1)^(-m) I^{m}_l(r) Q_l(-m)
    !      = \sum_l I^{0}_0(r) Q_00 +
    !        \sum_{m=1}^{l} (-1)^m I^{-m}_l(r) Q_lm + (-1)^(-m) I^{-m,*}_l(r) Q^*_lm
    !      = \sum_l I^{0}_0(r) Q_00 +
    !        \sum_{m=1}^{l}  I^{+m,*}_l(r) Q_lm +  I^{+m}_l(r) Q^*_lm
    !      = \sum_l I^{0}_0(r) Q_00 + 2 \sum_{m=1}^{l} \Re [ I^{+m,*}_l(r) Q_lm ]
    !      = \sum_l I^{0}_0(r) Q_00
    !              + 2 \sum_{m=1}^{l} \Re [ I^{+m,*}_l(r) ] \Re [ Q_lm ]
    !              - 2 \sum_{m=1}^{l} \Im [ I^{+m,*}_l(r) ] \Im [ Q_lm ]
    !      = \sum_l I^{0}_0(r) Q_00
    !              + 2 \sum_{m=1}^{l} \Re [ I^{+m}_l(r) ] \Re [ Q_lm ]
    !              + 2 \sum_{m=1}^{l} \Im [ I^{+m}_l(r) ] \Im [ Q_lm ]
    !
    ! which is a useable expression for a code that deals with the real and
    ! imaginary parts of solid harmonics.
    !
    ! Slightly easier to code is the expression
    !
    !      =  \sum_{m=0}^{l} (2 - \delta_{m 0}) \Re [ I^{+m}_l(r) ] \Re [ Q_lm ]
    !       + \sum_{m=1}^{l} (2 - \delta_{m 0}) \Im [ I^{+m}_l(r) ] \Im [ Q_lm ]
    !
    ! where I used that Im (Y_00) = 0.
    !
    ! TODO: document normalisation!
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   source    : source charge density to compute boundary conditions for
    !               (the factor 4*pi*e2 should be included!)
    !   sx/sy/sz  : symmetry properties of the source charge density
    ! Output:
    !   coulomb_potential : the potential with boundary conditions applied.
    !---------------------------------------------------------------------------
    use folding
    use vectors, only: DensityVector, PotentialVector
    use sphericalharmonics, only : generate_spherical_harmonics
    use moments,            only : QuantisationAxis, SecondaryAxis
    use moments,            only : figure_out_multipole_moments

    real(KIND=dp), intent(in)    :: source(:,:,:)
    integer, INTENT(IN)          :: sx, sy, sz
    real(KIND=dp), intent(inout) :: coulomb_potential(:,:,:)

    integer                   :: moment_list(0:max_moment_coulomb,0:max_moment_coulomb,0:1)
    real(KIND=dp)             :: fac, Qlm
    integer                   :: i,j,k,l,m, im, ox, oy, oz
    logical                   ::  condition

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    !  First, set the potential to zero on the edges of the Coulomb mesh
    ox = nx+BC+coul_offset_x
    oy = ny+BC+coul_offset_y
    oz = nz+BC+coul_offset_z

    do k=1,oz
      do j=1,oy
        do i=1,ox

          condition = .false.
          if(i.gt.nx) condition =.true.
          if(j.gt.ny) condition =.true.

$REDUZ     if(k.gt.nz) condition =.true.

$FULLZ     if(k.le.BC)    condition =.true.
$FULLZ     if(k.gt.nz+BC) condition =.true.

          if(condition) then
              coulomb_potential(i,j,k) = 0.0d0
          endif
        enddo
      enddo
    enddo

    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Figure out what multipole moments of the source density will not vanish.
    !  moment_list(l,m,k) = 0 => restricted by symmetry,
    !              | | |           should not be calculated
    !              | | |
    !  moment_list(l,m,k) = 1 => should be calculated
    !              | | |
    !              | | -> k : real (0) or imaginary(1) part
    !              | ---> m : second characteristic number
    !              -----> l : first characteristic number
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    moment_list = figure_out_multipole_moments(sx,sy,sz,max_moment_coulomb,&
    &                                        quantisationaxis,secondaryaxis)

    do im = 0,1
      do l=0, max_moment_coulomb
        do m=0, l
          Qlm = 0

          ! If the multipole moment is restricted by symmetry, we move on
          if(moment_list(l,m,im).eq.0) cycle

          ! calculate the multipole moment Q_lm of the source density
          do k=1,oz
            do j=1,oy
              do i=1,ox
                Qlm = Qlm - Source(i,j,k) * spherical_harmonics_coulomb(i,j,k,l,m,Im+1)
              enddo
            enddo
          enddo

          Qlm = Qlm * dv/(2*l+1) ! volume element and normalisation
          !print *, 'Multipole moment in Coulomb', l, m, im, ' = ', Qlm, sx, sy, sz

          ! The prefactor +/-(2 - \delta_{m 0})
          fac = 1
          if(m  .ne. 0) fac =    2 ! Real parts of Q_lm and Q_l(-m) are identical
          !if(im .eq. 1) fac = -fac ! Imaginary parts obtain a minus sign

          do k=1,oz
            do j=1,oy
              do i=1,ox

                condition = .false.
$REDUX          if(i.gt.nx) condition =.true.
$REDUY          if(j.gt.ny) condition =.true.
$REDUZ          if(k.gt.nz) condition =.true.

$FULLX          if(i.le.BC)    condition =.true.
$FULLX          if(i.gt.nx+BC) condition =.true.

$FULLY          if(j.le.BC)    condition =.true.
$FULLY          if(j.gt.ny+BC) condition =.true.

$FULLZ          if(k.le.BC)    condition =.true.
$FULLZ          if(k.gt.nz+BC) condition =.true.
                if(condition) then
                  coulomb_potential(i,j,k) = coulomb_potential(i,j,k) +          &
                  &       fac*Qlm*spherical_harmonics_coulomb(i,j,k,l,m,Im+1)/(r(i,j,k)**(2*l+1))
                endif
              enddo
            enddo
          enddo
        enddo
      enddo
    enddo
 end subroutine coulomb_bound

 function coulomb_energy_direct(R, F) result(CEnergy)
    !---------------------------------------------------------------------------
    ! Calculate the (direct) electrostatic energy of the system.
    !
    ! Input:
    !     R: Densityvector (which contains the charge density)
    !     F: Potentialvector (which contains the Coulomb potential)
    !
    ! Output:
    !     CEnergy: the direct Coulomb energy of the nucleus
    !---------------------------------------------------------------------------
    use vectors, only: DensityVector, PotentialVector

    type(DensityVector), intent(in)   :: R
    type(PotentialVector), intent(in) :: F
    real(KIND=dp) :: CEnergy
    integer       :: i,j,k, ox, oy, oz

    ox = coul_offset_x ; oy = coul_offset_y ; oz = coul_offset_z

    CEnergy = 0.0_dp
    ! The call to DBLE is superfluous for mean-field calculations but
    ! makes the conversion to real numbers explicit for FAM calculations.
    do k=1,nz
        do j=1,ny
            do i=1,nx
                CEnergy = CEnergy + DBLE(R%chargedensity(i,j,k)) *   &
                &                   DBLE(F%CoulombPotential(i+ox,j+oy,k+oz))
            enddo
        enddo
    enddo
    CEnergy = CEnergy * dv * 0.5_dp
 end function coulomb_energy_direct

 function coulomb_energy_exchange(R) result(CEnergy)
    !---------------------------------------------------------------------------
    ! Calculate the (exchange) electrostatic energy of the system in the Slater
    ! approximation. With folded charge densities (Gaussian form factors) the
    ! exchange energy density is dressed:
    !     E_x = Sum_s Int zeta_s(rho_s) e_Slater(rho_s) d^3r ,
    ! evaluated on the POINT densities; zeta = 1 recovers the Slater value.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !    R :  a set of mean-field densities
    !---------------------------------------------------------------------------
    use vectors, only: DensityVector
    use coulomb_exchange_dressing, only: zeta_exchange, exchange_dressing_active, &
    &                                    species_has_expansion, &
    &                                    proton_species, neutron_species

    type(DensityVector), intent(in) ::R
    real(KIND=dp) :: factor, Cenergy
    real(KIND=dp) :: rho_p, rho_n
    integer       :: i,j,k, mi

    Cenergy = 0.0_dp
    if(coultreatment.ne.1) return

    if(.not. exchange_dressing_active()) then
      factor  = -0.75d0*(3.0d0/pi)**(1.0d0/3.0d0)*e2*dv
      ! The call to DBLE is superfluous for mean-field calculations but
      ! takes care of FAM calculations.
      Cenergy = factor*sum(DBLE(R%chargedensity**(4.0d0/3.0d0)))
      return
    endif

    ! Dressed: Sum_s Int zeta_s(rho_s) e_Slater(rho_s) d^3r on the POINT densities.
    ! As in calculate_coulomb_exchange, only species with a charge form factor
    ! contribute: the proton term is always present, the neutron term only
    ! when the neutron carries an expansion (a point neutron has no charge).
    do k=1,nz
      do j=1,ny
        do i=1,nx
          rho_p = DBLE(R%D_I_I(meshindex(i,j,k), proton_species))
          rho_n = DBLE(R%D_I_I(meshindex(i,j,k), neutron_species))
          Cenergy = Cenergy + dv*                                             &
          &   zeta_exchange(rho_p, proton_species)*DBLE(rho_p**(4.0d0/3.0d0))
          if (species_has_expansion(neutron_species)) then
            Cenergy = Cenergy + dv*                                           &
            &   zeta_exchange(rho_n, neutron_species)*DBLE(rho_n**(4.0d0/3.0d0))
          end if
        enddo
      enddo
    enddo
    Cenergy = -0.75d0*(3.0d0/pi)**(1.0d0/3.0d0)*e2*Cenergy
 end function coulomb_energy_exchange

 function coulomb_exchange_spwf_residual(R) result(residual)
    !---------------------------------------------------------------------------
    ! The Coulomb exchange contribution to the spwf energy. 
    ! 
    ! For the point-Slater exchange the rearrangement is E_x/3.
    ! 
    ! With the dressed exchange, this becomes:
    !
    !     -(3/pi)^{1/3} e2 Int rho_s^{4/3} [0.75 zeta_s - 0.5 mu_s]
    ! 
    ! which reduces to E_x/3 when zeta = mu = 1. 
    ! 
    ! Same species rules as calculate_coulomb_exchange: a proton field 
    ! always exists (ct=1), a neutron field only when the neutron carries an expansion.
    !
    ! Input:
    !    R : a set of mean-field densities (the point densities)
    ! Output:
    !    residual : the exchange residual; 0 unless coultreatment = 1
    !---------------------------------------------------------------------------
    use geninfo, only: meshindex
    use coulomb_exchange_dressing, only: zeta_exchange, slater_potential_factor, &
    &                                    exchange_dressing_active, species_has_expansion, &
    &                                    proton_species, neutron_species

    type(DensityVector), intent(in) :: R
    real(KIND=dp) :: residual, rho_p, rho_n, weight
    integer       :: i,j,k, mi

    residual = 0.0_dp
    if(coultreatment.ne.1) return

    do k=1,nz
      do j=1,ny
        do i=1,nx
          mi = meshindex(i,j,k)
          rho_p = DBLE(R%D_I_I(mi, proton_species))
          weight = 0.75_dp*zeta_exchange(rho_p, proton_species)          &
          &       - 0.5_dp*slater_potential_factor(rho_p, proton_species)
          residual = residual + dv*DBLE(rho_p**(4.0d0/3.0d0))*weight
          if(exchange_dressing_active() .and. species_has_expansion(neutron_species)) then
            rho_n = DBLE(R%D_I_I(mi, neutron_species))
            weight = 0.75_dp*zeta_exchange(rho_n, neutron_species)       &
            &       - 0.5_dp*slater_potential_factor(rho_n, neutron_species)
            residual = residual + dv*DBLE(rho_n**(4.0d0/3.0d0))*weight
          end if
        enddo
      enddo
    enddo
    residual = -(3.0d0/pi)**(1.0d0/3.0d0)*e2*residual
 end function coulomb_exchange_spwf_residual

 subroutine solve_coulomb_direct(Solution, SourceTerm, sx, sy, sz)
    !---------------------------------------------------------------------------
    ! Direct solve of the interior finite-difference Poisson problem through
    ! the Kronecker pseudo-inverse of derivatives_fd: one application of the
    ! inverse instead of the conjugate-gradient iterations.
    !
    ! The boundary treatment: the Dirichlet values coulomb_bound wrote on the
    ! boundary planes of Solution enter the interior equations only through
    ! the stencil terms that reach those planes. coulomb_boundary_fold is
    ! exactly those terms, precomputed per axis at initialization, so the
    ! inhomogeneous problem turns into the homogeneous one the pseudo-
    ! inverse solves at the cost of a few slab operations.
    !
    ! Periodic builds carry no boundary planes, and the operator has the
    ! constant zero mode: coulomb_inv_laplacian drops it and returns the
    ! mean-zero potential.
    !---------------------------------------------------------------------------

    real(KIND=dp), intent(inout)         :: Solution(:,:,:), SourceTerm(:,:,:)
    integer, intent(in)                  :: sx, sy, sz

    integer                              :: ox, oy, oz
    real(KIND=dp), allocatable           :: source(:,:,:)

    ox = coul_offset_x ; oy = coul_offset_y ; oz = coul_offset_z

    allocate(source(nx,ny,nz))
    source = SourceTerm(ox+1:ox+nx, oy+1:oy+ny, oz+1:oz+nz)                  &
&            - coulomb_boundary_fold(Solution)

    Solution(ox+1:ox+nx, oy+1:oy+ny, oz+1:oz+nz)                             &
&      = coulomb_inv_laplacian(source, sx, sy, sz)

    deallocate(source)

 end subroutine solve_coulomb_direct



  subroutine clean_coulomb()

    if(allocated(r))                 deallocate(r)
    call clean_fd_laplacian()
    if(allocated(coulmeshx))         deallocate(coulmeshx, coulmeshy, coulmeshz)

  end subroutine clean_coulomb

end module Coulombmod

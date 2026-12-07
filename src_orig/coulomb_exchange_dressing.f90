!===============================================================================
!     __  __  ___   ____ ____
!    |  \/  |/ _ \ / ___| ___|__ _ __ ___  ___
!    | |\/| | | | | |  _| / _ \__ '_ ` _ \/ __|
!    | |  | | |_| | |_| | (_) | | | | | | \__ \
!    |_|  |_|\___/ \____|\___/|_| |_| |_| |___/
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
module coulomb_exchange_dressing
  !==============================================================================
  ! Density-dependent renormalisation of the Slater Coulomb exchange by the
  ! nucleon charge form factors (LDA of the dressed interaction, org item 038).
  !
  ! For a uniform proton gas with POINT density rho interacting through the
  ! form-factor-dressed Coulomb potential
  !
  !     v~(q) = 4 pi e^2 [G_E(q)]^2 / q^2 ,
  !
  ! the Fock exchange energy density is
  !
  !     E_x(rho) = -(e^2 / 3 pi^3) k_F^4 F(k_F) ,
  !     F(k_F)   = Int_0^2 ds [1 - (3/4)s + (1/16)s^3] [G_E(k_F s)]^2 ,
  !     k_F      = (3 pi^2 rho)^(1/3) ,
  !
  ! and the Slater field is U_x = dE_x/drho.  The dressing enters the plain
  ! Slater expressions through three species-dependent, density-dependent
  ! factors evaluated here:
  !
  !     zeta(rho)      = (4/3) F          : multiplies the exchange ENERGY density
  !     mu(rho)        = (4F + k_F F')/3  : multiplies the Slater POTENTIAL
  !     nu(rho)        = (4F + 6 k_F F' + k_F^2 F'')/3
  !                                       : linear-response factor, dU_x/drho drho
  !
  ! all equal to 1 in the point limit (G_E = 1, F = 3/4).
  !
  ! The form factors enter as Gaussian expansions (module
  ! nucleon_charge_form_factors), G_E(q) = sum_t w_t exp[-(q r_t / 2)^2], so the
  ! square is a double sum of Gaussians and each integral has the closed form
  ! f(alpha), alpha = k_F^2 (r_t^2 + r_u^2)/4, implemented below.  zeta(rho)
  ! and mu(rho) are pure functions of k_F: they are tabulated once on a
  ! uniform k_F grid and recovered by cubic interpolation, since the direct
  ! O(N^2) closed-form evaluation per mesh point dominates the
  ! dressed-exchange cost.  nu(rho) is only needed for linear response and is
  ! evaluated directly.  Deterministic, no quadrature, no fitted constants.
  !
  ! Units: rho in fm^-3, k_F in fm^-1, e^2 = 1.439964 MeV fm.
  !==============================================================================
  use compilation, only: dp, pi
  use gaussian_expansions, only: gaussian_expansion

  implicit none

  private
  public :: build_exchange_dressing, reset_exchange_dressing
  public :: exchange_dressing_active, species_has_expansion
  public :: zeta_exchange, slater_potential_factor, slater_response_factor
  public :: lens_alpha, lens_factor
  public :: neutron_species, proton_species

  integer, parameter :: neutron_species = 1 ! index of the neutron block (D_I_I(:,1))
  integer, parameter :: proton_species  = 2 ! index of the proton block  (D_I_I(:,2))

  !------------------------------------------------------------------------------
  ! The dressing is active when at least one species carries a Gaussian
  ! expansion of its charge form factor; set by build_exchange_dressing.
  !------------------------------------------------------------------------------
  logical :: dressing_active = .false.

  !------------------------------------------------------------------------------
  ! Per-term tables of one species' [G_E(q)]^2:
  !   [G_E(k_F s)]^2 = sum_tu w_t w_u exp[-alpha s^2] ,
  !   alpha = k_F^2 (r_t^2 + r_u^2)/4 ,
  ! stored per term as weight w_t and range2_quarter r_t^2/4; the pair
  ! quantities c_tu = w_t w_u and g_tu = range2_quarter(t) + range2_quarter(u)
  ! are formed on the fly in the double loop of lens_factor.
  ! Empty (point) species have no allocated table: zeta = mu = nu = 1.
  !------------------------------------------------------------------------------
  real(kind=dp), allocatable :: p_weight(:), p_r2_quarter(:)
  real(kind=dp), allocatable :: n_weight(:), n_r2_quarter(:)

  !------------------------------------------------------------------------------
  ! Uniform k_F grids of zeta = (4/3)F and mu = (4F + k_F F')/3 per species,
  ! built in build_exchange_dressing; grid spacing 2e-3 fm^-1 so the cubic
  ! interpolation error (~kf_step^4) is far below the 1e-8 test tolerances.
  ! Unallocated for point species (their factors are the constants 1).
  !------------------------------------------------------------------------------
  real(kind=dp), parameter :: kf_table_max = 4.0_dp   ! fm^-1: rho ~ 1.35 fm^-3
  integer, parameter :: kf_table_intervals = 2000
  real(kind=dp), allocatable :: p_zeta(:), p_mu(:)
  real(kind=dp), allocatable :: n_zeta(:), n_mu(:)

  ! Closed form of the lens integral f(alpha) loses precision by cancellation
  ! below this alpha; the Taylor series (f(0) = 3/4) takes over there.
  real(kind=dp), parameter :: alpha_series_max = 1.0e-3_dp

contains

  subroutine build_exchange_dressing(proton, neutron)
    !---------------------------------------------------------------------------
    ! Builds the pair tables of the exchange dressing from the Gaussian
    ! expansions of the charge form factors. Called once, after
    ! nucleon_ff_expansions has filled the expansions.
    !
    ! Input:  proton, neutron - the Gaussian expansions of G_Ep, G_En
    ! Output: module state; exchange_dressing_active() reports whether any
    !         expansion was present.
    !---------------------------------------------------------------------------
    type(gaussian_expansion), intent(in) :: proton, neutron

    call build_species_table(proton, p_weight, p_r2_quarter)
    call build_species_table(neutron, n_weight, n_r2_quarter)

    dressing_active = (allocated(p_weight) .or. allocated(n_weight))

    if (allocated(p_weight)) then
      call build_factor_tables(proton_species, p_zeta, p_mu)
    else
      if (allocated(p_zeta)) deallocate (p_zeta)
      if (allocated(p_mu)) deallocate (p_mu)
    end if
    if (allocated(n_weight)) then
      call build_factor_tables(neutron_species, n_zeta, n_mu)
    else
      if (allocated(n_zeta)) deallocate (n_zeta)
      if (allocated(n_mu)) deallocate (n_mu)
    end if

  end subroutine build_exchange_dressing

  subroutine build_factor_tables(species, zeta_table, mu_table)
    !---------------------------------------------------------------------------
    ! Fills the uniform-k_F tables of zeta and mu of one species by direct
    ! lens-factor evaluation; a one-time O(N_grid N_pair^2) cost.
    !---------------------------------------------------------------------------
    ! Input:  species - proton_species or neutron_species
    ! Output: zeta_table, mu_table - the tabulated factors on the
    !         [0, kf_table_max] grid
    !---------------------------------------------------------------------------
    integer, intent(in)                     :: species
    real(kind=dp), allocatable, intent(out) :: zeta_table(:), mu_table(:)

    integer  :: i
    real(kind=dp) :: kf

    allocate (zeta_table(0:kf_table_intervals), mu_table(0:kf_table_intervals))
    do i = 0, kf_table_intervals
      kf = kf_table_max*i/kf_table_intervals
      zeta_table(i) = (4.0_dp/3.0_dp)*lens_factor(kf, 0, species)
      mu_table(i) = lens_factor(kf, 1, species)/3.0_dp
    enddo
  end subroutine build_factor_tables

  pure function table_lookup(table, kf) result(value)
    !---------------------------------------------------------------------------
    ! Cubic Lagrange interpolation on the uniform k_F grid; k_F is clamped
    ! to the tabulated range (densities beyond kf_table_max are unphysical).
    !---------------------------------------------------------------------------
    ! Input:  table - values on [0, kf_table_max], spacing
    !                 kf_table_max/kf_table_intervals
    !         kf    - the Fermi momentum (fm^-1)
    ! Output: value - the interpolated table value
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: table(:)
    real(kind=dp), intent(in) :: kf
    real(kind=dp)             :: value

    real(kind=dp) :: step, x, s
    integer       :: i, n

    n = size(table)
    step = kf_table_max/kf_table_intervals
    x = max(0.0_dp, min(kf, kf_table_max))/step
    i = min(max(int(x) + 1, 2), n - 2)
    s = x - (i - 1)
    value = -s*(s - 1.0_dp)*(s - 2.0_dp)/6.0_dp*table(i - 1)                &
    &     + (s + 1.0_dp)*(s - 1.0_dp)*(s - 2.0_dp)/2.0_dp*table(i)          &
    &     - (s + 1.0_dp)*s*(s - 2.0_dp)/2.0_dp*table(i + 1)                 &
    &     + (s + 1.0_dp)*s*(s - 1.0_dp)/6.0_dp*table(i + 2)
  end function table_lookup

  subroutine reset_exchange_dressing()
    !---------------------------------------------------------------------------
    ! Clears the dressing state: no tables, dressing inactive. Part of the
    ! parameterization reset, so a re-read starts from a point nucleus.
    !---------------------------------------------------------------------------

    dressing_active = .false.
    if (allocated(p_weight))     deallocate (p_weight)
    if (allocated(p_r2_quarter)) deallocate (p_r2_quarter)
    if (allocated(n_weight))     deallocate (n_weight)
    if (allocated(n_r2_quarter)) deallocate (n_r2_quarter)
    if (allocated(p_zeta))   deallocate (p_zeta)
    if (allocated(p_mu))     deallocate (p_mu)
    if (allocated(n_zeta))   deallocate (n_zeta)
    if (allocated(n_mu))     deallocate (n_mu)

  end subroutine reset_exchange_dressing

  pure function species_has_expansion(species) result(has)
    !---------------------------------------------------------------------------
    ! Whether one species carries a non-empty Gaussian expansion: point
    ! species (no expansion) have no Coulomb exchange at all — a point
    ! neutron carries no charge, its exchange vanishes identically.
    !---------------------------------------------------------------------------
    ! Input:  species - proton_species or neutron_species
    ! Output: has     - .true. when the species' pair table is allocated
    !---------------------------------------------------------------------------
    integer, intent(in) :: species
    logical             :: has

    if (species == proton_species) then
      has = allocated(p_weight)
    else
      has = allocated(n_weight)
    end if
  end function species_has_expansion

  function exchange_dressing_active() result(active)
    !---------------------------------------------------------------------------
    ! Whether the Slater exchange is dressed with form-factor renormalisation:
    ! at least one species has a non-empty Gaussian expansion.
    !---------------------------------------------------------------------------
    ! Output: active - .true. when build_exchange_dressing found an expansion
    !---------------------------------------------------------------------------
    logical :: active

    active = dressing_active
  end function exchange_dressing_active

  elemental function zeta_exchange(rho, species) result(zeta)
    !---------------------------------------------------------------------------
    ! The dressing factor of the exchange ENERGY density:
    !   zeta(rho) = (4/3) F(k_F(rho)), 1 in the point limit.
    !---------------------------------------------------------------------------
    ! Input:  rho    - point density of the species (fm^-3)
    !         species - proton_species or neutron_species
    ! Output: zeta   - the energy dressing factor; 1 when inactive or rho <= 0
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: rho
    integer, intent(in)       :: species
    real(kind=dp)             :: zeta

    real(kind=dp) :: kf

    if (.not. dressing_active .or. rho <= 0.0_dp) then
      zeta = 1.0_dp
      return
    end if

    kf = (3.0_dp*pi*pi*rho)**(1.0_dp/3.0_dp)
    if (species == proton_species) then
      if (.not. allocated(p_zeta)) then
        zeta = 1.0_dp
        return
      end if
      zeta = table_lookup(p_zeta, kf)
    else
      if (.not. allocated(n_zeta)) then
        zeta = 1.0_dp
        return
      end if
      zeta = table_lookup(n_zeta, kf)
    end if
  end function zeta_exchange

  elemental function slater_potential_factor(rho, species) result(mu)
    !---------------------------------------------------------------------------
    ! The dressing factor of the Slater POTENTIAL:
    !   mu(rho) = (4F + k_F F')/3, 1 in the point limit.
    !---------------------------------------------------------------------------
    ! Input:  rho    - point density of the species (fm^-3)
    !         species - proton_species or neutron_species
    ! Output: mu     - the potential dressing factor; 1 when inactive or rho <= 0
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: rho
    integer, intent(in)       :: species
    real(kind=dp)             :: mu

    real(kind=dp) :: kf

    if (.not. dressing_active .or. rho <= 0.0_dp) then
      mu = 1.0_dp
      return
    end if

    kf = (3.0_dp*pi*pi*rho)**(1.0_dp/3.0_dp)
    if (species == proton_species) then
      if (.not. allocated(p_mu)) then
        mu = 1.0_dp
        return
      end if
      mu = table_lookup(p_mu, kf)
    else
      if (.not. allocated(n_mu)) then
        mu = 1.0_dp
        return
      end if
      mu = table_lookup(n_mu, kf)
    end if
  end function slater_potential_factor

  elemental function slater_response_factor(rho, species) result(nu)
    !---------------------------------------------------------------------------
    ! The dressing factor of the linear response dU_x/drho drho:
    !   nu(rho) = (4F + 6 k_F F' + k_F^2 F'')/3,
    !
    ! 1 in the point limit.
    !
    ! CAVEAT: never validated against a reference; the FAM on the dressed
    !         exchange is guarded off (coulomb.f90).
    !---------------------------------------------------------------------------
    ! Input:  rho    - point density of the species (fm^-3)
    !         species - proton_species or neutron_species
    ! Output: nu     - the linear-response dressing factor;
    !                  1 when inactive or rho <= 0
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: rho
    integer, intent(in)       :: species
    real(kind=dp)             :: nu

    real(kind=dp) :: kf

    if (.not. dressing_active .or. rho <= 0.0_dp) then
      nu = 1.0_dp
      return
    end if

    kf = (3.0_dp*pi*pi*rho)**(1.0_dp/3.0_dp)
    nu = lens_factor(kf, 2, species)/3.0_dp
  end function slater_response_factor

  elemental function lens_factor(kf, order, species) result(value)
    !---------------------------------------------------------------------------
    ! Lens-integral combination of F and its k_F derivatives:
    !
    !   order = 0 : F(k_F)
    !   order = 1 : 4F + k_F F'
    !   order = 2 : 4F + 6 k_F F' + k_F^2 F''
    !
    ! with F' = dF/dk_F through the chain rule
    !
    !   d alpha_tu/d k_F = 2 k_F (g_t + g_u) :
    !
    !   k_F F'    = 2 k_F^2     sum_tu c_t c_u (g_t+g_u)     f'(alpha_tu)
    !
    !   k_F^2 F'' =   2 k_F^2 sum_tu c_t c_u (g_t+g_u)   f'(alpha_tu)
    !               + 4 k_F^4 sum_tu c_t c_u (g_t+g_u)^2 f''(alpha_tu)
    !
    ! The zero-range (point) tables give F = 3/4 independent of k_F, so all
    ! three orders reduce to their point-limit values 3/4, 3 and 3.
    !---------------------------------------------------------------------------
    ! Input:  kf      - the Fermi momentum k_F(rho) (fm^-1)
    !         order   - 0, 1 or 2: F, 4F + k_F F', or the order-2 combination
    !         species - proton_species or neutron_species
    ! Output: value   - the requested lens-integral combination
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: kf
    integer, intent(in)       :: order, species
    real(kind=dp)             :: value

    real(kind=dp), allocatable :: weight(:), range2_quarter(:)
    real(kind=dp) :: alpha, fi, fpi, fppi, gsum
    integer       :: t, u, npair

    call species_table(species, weight, range2_quarter)
    if (.not. allocated(weight)) then
      value = 0.75_dp
      if (order >= 1) value = 3.0_dp
      return
    end if

    npair = size(weight)
    fi = 0.0_dp ; fpi = 0.0_dp ; fppi = 0.0_dp
    do t = 1, npair
      do u = 1, npair
        gsum = range2_quarter(t) + range2_quarter(u)
        alpha = kf*kf*gsum
        fi   = fi   + weight(t)*weight(u)*lens_alpha(alpha, 0)
        fpi  = fpi  + weight(t)*weight(u)*gsum*lens_alpha(alpha, 1)
        fppi = fppi + weight(t)*weight(u)*gsum*gsum*lens_alpha(alpha, 2)
      enddo
    enddo

    if (order == 0) then
      value = fi
    else if (order == 1) then
      value = 4.0_dp*fi + 2.0_dp*kf*kf*fpi
    else
      value = 4.0_dp*fi + 14.0_dp*kf*kf*fpi + 4.0_dp*kf*kf*kf*kf*fppi
    end if
  end function lens_factor

  elemental function lens_alpha(alpha, order) result(value)
    !---------------------------------------------------------------------------
    ! The "lens" formula:
    !
    !   Int_0^2 ds [1 - (3/4)s + (1/16)s^3] exp(-alpha s^2)
    !
    ! and its derivatives:
    !
    !   order = 0 : f(alpha)
    !   order = 1 : f'(alpha)
    !   order = 2 : f''(alpha).
    !
    ! Closed form above alpha_series_max; Taylor series below it.
    !---------------------------------------------------------------------------
    ! Input:  alpha - k_F^2 (g_t + g_u) of the Gaussian pair
    !         order - 0, 1 or 2: f, f' or f''
    ! Output: value - the requested derivative of the lens integrand
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: alpha
    integer, intent(in)       :: order
    real(kind=dp)             :: value

    if (alpha < alpha_series_max) then
      select case (order)
      case (0)
        value = 0.75_dp - alpha/3.0_dp + alpha**2/5.0_dp - 4.0_dp*alpha**3/35.0_dp
      case (1)
        value = -1.0_dp/3.0_dp + 0.4_dp*alpha - 12.0_dp*alpha**2/35.0_dp
      case default
        value = 0.4_dp - 24.0_dp*alpha/35.0_dp + 32.0_dp*alpha**2/45.0_dp
      end select
      return
    end if

    select case (order)
    case (0)
      value = lens_f(alpha)
    case (1)
      value = lens_fp(alpha)
    case default
      value = lens_fpp(alpha)
    end select
  end function lens_alpha

  pure function lens_f(alpha) result(value)
    !---------------------------------------------------------------------------
    ! Closed form of f(alpha); f(0) = 3/4.
    !---------------------------------------------------------------------------
    ! Input:  alpha - positive argument; the closed form loses precision by
    !         cancellation below alpha_series_max (use lens_alpha there)
    ! Output: value - f(alpha)
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: alpha
    real(kind=dp)             :: value

    value = sqrt(pi)/(2.0_dp*sqrt(alpha))*erf(2.0_dp*sqrt(alpha)) &
    &     - 3.0_dp*(1.0_dp - exp(-4.0_dp*alpha))/(8.0_dp*alpha)             &
    &     + (1.0_dp - (1.0_dp + 4.0_dp*alpha)*exp(-4.0_dp*alpha))           &
    &       /(32.0_dp*alpha*alpha)
  end function lens_f

  pure function lens_fp(alpha) result(value)
    !---------------------------------------------------------------------------
    ! Closed form of f'(alpha).
    !---------------------------------------------------------------------------
    ! Input:  alpha - positive argument, away from 0 (divergent there)
    ! Output: value - f'(alpha)
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: alpha
    real(kind=dp)             :: value

    value = 3.0_dp/(8.0_dp*alpha*alpha) - exp(-4.0_dp*alpha)/(8.0_dp*alpha*alpha) &
    &     - 1.0_dp/(16.0_dp*alpha**3) + exp(-4.0_dp*alpha)/(16.0_dp*alpha**3)     &
    &     - sqrt(pi)*erf(2.0_dp*sqrt(alpha))/(4.0_dp*alpha**(1.5_dp))
  end function lens_fp

  pure function lens_fpp(alpha) result(value)
    !---------------------------------------------------------------------------
    ! Closed form of f''(alpha).
    !---------------------------------------------------------------------------
    ! Input:  alpha - positive argument, away from 0 (divergent there)
    ! Output: value - f''(alpha)
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: alpha
    real(kind=dp)             :: value

    value = -3.0_dp/(4.0_dp*alpha**3) + 3.0_dp/(16.0_dp*alpha**4)             &
    &     - 3.0_dp*exp(-4.0_dp*alpha)/(16.0_dp*alpha**4)                      &
    &     + 3.0_dp*sqrt(pi)*erf(2.0_dp*sqrt(alpha))/(8.0_dp*alpha**(2.5_dp))
  end function lens_fpp

  subroutine build_species_table(expansion, weight, range2_quarter)
    !---------------------------------------------------------------------------
    ! Per-term tables of one species: weight w_i and range2_quarter
    ! r_i^2/4; the
    ! c_tu = w_t w_u and g_tu = (r_t^2 + r_u^2)/4.
    !
    ! An expansion without terms leaves the table unallocated (point species).
    !---------------------------------------------------------------------------
    ! Input:  expansion - the Gaussian expansion of the species' G_E
    ! Output: weight, range2_quarter - the per-term weights w_i and
    !         quarter squared ranges r_i^2/4;
    !         unallocated for a point (empty) expansion
    !---------------------------------------------------------------------------

    type(gaussian_expansion), intent(in)     :: expansion
    real(kind=dp), allocatable, intent(out)  :: weight(:), range2_quarter(:)

    integer       :: i, nterm

    if (.not. allocated(expansion%term)) return
    nterm = size(expansion%term)
    if (nterm == 0) return

    allocate (weight(nterm), range2_quarter(nterm))
    do i = 1, nterm
      weight(i) = expansion%term(i)%weight
      range2_quarter(i) = 0.25_dp*expansion%term(i)%range**2
    enddo
  end subroutine build_species_table

  pure subroutine species_table(species, weight, range2_quarter)
    !---------------------------------------------------------------------------
    ! Returns the pair table of one species; unallocated for a point species.
    !---------------------------------------------------------------------------
    integer, intent(in)                     :: species
    real(kind=dp), allocatable, intent(out) :: weight(:), range2_quarter(:)

    if (species == proton_species) then
      if (allocated(p_weight)) then
        allocate (weight, source=p_weight)
        allocate (range2_quarter, source=p_r2_quarter)
      end if
    else
      if (allocated(n_weight)) then
        allocate (weight, source=n_weight)
        allocate (range2_quarter, source=n_r2_quarter)
      end if
    end if
  end subroutine species_table

end module coulomb_exchange_dressing

!===============================================================================
!     __  __  ___   ____ ____
!    |  \/  |/ _ \ / ___/ ___|__ _
!    | |\/| | | | | |   \___ \ / _` |
!    | |  | | |_| | |___ ___) | (_| |
!    |_|  \_|\___/ \____|____/ \__,_|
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
module nucleon_charge_form_factors
  !==============================================================================
  ! This module governs the use of different nucleonic CHARGE form factors,
  !
  !      neutrons : G_EN
  !      protons  : G_EP
  !
  ! which can be looked at in momentum space or position space, in which case
  ! they are either functions of 'q' or of the radial coordinate 'r'.
  !
  ! The relevant possibilities are
  !
  ! A) "Galster"
  !   -----------
  !   This combine a dipole form factor of the proton with the Galster
  !   form factor for the neutron.
  !
  !   The dipole form factor of the proton is
  !
  !      G_Ep(q^2) = ( 1 + q^2/\Lambda )^{-2}
  !
  !   with \Lambda = m_D^2 = 0.71 GeV^2, a form that is documented in
  !
  !     C.F. Perdrisat, V. Punjabi and M. Vanderhaeghen
  !       Progress in Particle and Nuclear Physics 59, 694-764 (2007).
  !
  !   The "Galster" charge form factor of the neutron was originally proposed
  !   in Nuclear Physics B32, 221-237 (1971) and reads:
  !
  !                          mu_n \tau
  !       G_En(q^2) = - -------------- G_Ep(q^2)
  !                       1 + B \tau
  !
  !       with \tau  = q^2/4m^2  where m should be the neutron mass, and
  !       mu_n = -1.91315 the neutron magnetic moment.
  !
  !   This form has been refitted a few times, we use here the version of
  !    Friedrich & Walcher, The European Physical Journal A 17, 607-623 (2003).
  !   who replace mu_n by the fitted value a_G = A_g below (chosen to
  !   reproduce the charge radius) and refit B; the implemented form is
  !   the minus-free reformulation given further down.
  !       - <r_n^2>  | calculated by MOCCa   = -0.1144 fm^2
  !                  | reported in the paper = -0.115 fm^2
  !                  | experimental value at the time = -0.115 fm^2
  !                      S. Kopecky et al., Phys. Rev. C 56, 2229-2237 (1997).
  !                  | current experimental value = -0.116 fm^2
  !                      Particle Data Group
  !
  ! B) "Gaussian"
  !    -------------
  !   The Gaussian charge form factors of Chandra et al.,
  !
  !      Chandra et al., Phys. Rev. C 13, 245 (1976).
  !
  !   are the user-selectable 'gaussian' default (FF_GAUSSIAN): the proton
  !   charge is a single normalized Gaussian whose width is read from the
  !   'protonsize' entries of the .param file, and the neutron charge is the
  !   difference of two normalized Gaussians of widths r_+ and r_- (both
  !   stored, in that order, in 'neutronsize'):
  !
  !      G(r) = (r_+ sqrt(pi))^-1 exp[-(r/r_+)^2]
  !           - (r_- sqrt(pi))^-1 exp[-(r/r_-)^2]
  !
  !   with r = |r1 - r2| in the 1D folding kernels; see
  !   gaussian_terms_from_sizes for the width conventions of the .param file.
  !
  ! C) "FW"
  !   A Friedrich-Walcher neutron form factor is under construction but not
  !    currently accepted as user input.
  !
  !
  ! Notes:
  !    - Magnetic form factors are not (yet?) included.
  !    - All physical parameters are hard-coded below.
  !    - All distances are in fm; all kernels are in fm^-1.
  !==============================================================================
  use compilation, only: dp, pi
  use gaussian_expansions, only: gaussian_term, gaussian_expansion, &
                                 laguerre_terms, expansion_q_error, append_terms, &
                                 n_laguerre_max, single_gaussian_terms, &
                                 gaussian_difference_terms

  implicit none

  public :: gaussian, galster
  !public :: fw_proton, fw_neutron
  !public :: fw
  public :: gauss_1D, galster_1D, gamma_1D, gamma_1D_cached
  public :: dipole_gauss_terms, galster_gauss_terms
  public :: FF_GAUSSIAN, FF_GALSTER, FF_DELTA
  public :: nucleon_ff_selection, nucleon_ff_expansions
  public :: nucleon_ff_id, folding_exact_interpolation, ff_proton, ff_neutron
  public :: nucleon_ff_active

  !------------------------------------------------------------------------------
  ! Internal identifiers for the nucleon form factor selection, resolved from
  ! the user-facing string keyword "nucleon_form_factor" (.param file).
  !------------------------------------------------------------------------------
  integer, parameter :: FF_GAUSSIAN = 0 ! user Gaussians (protonsize/neutronsize)
  integer, parameter :: FF_GALSTER = 1  ! dipole protons, Galster neutrons
  integer, parameter :: FF_DELTA = 2    ! delta peak: G_Ep(q) = 1, G_En(q) = 0
  !integer, parameter :: FF_FW = 3     ! Friedrich-Walcher (work in progress)

  !------------------------------------------------------------------------------
  ! The currently selected nucleon charge form factors: set by the
  ! parameterization reader from the nucleon_form_factor keyword of the .param
  ! file, and handed to the folding routines by the callers (vectors, coulomb).
  !------------------------------------------------------------------------------
  integer :: nucleon_ff_id = FF_GAUSSIAN
  logical :: folding_exact_interpolation = .true.
  type(gaussian_expansion) :: ff_proton, ff_neutron

  !------------------------------------------------------------------------------
  ! Cache of gamma_1D folding matrices: a matrix depends only on the axis
  ! (mesh, dx, reflection sign p) and the Gaussian range r0 of the expansion
  ! term, all fixed once the expansions and symmetry blocks are known, so
  ! each distinct combination is built once and reused across fold calls.
  ! Not thread-safe: fold_gaussian_terms must not run inside an OpenMP region.
  !------------------------------------------------------------------------------
  type :: gamma_cache_entry
    real(kind=dp) :: r0
    real(kind=dp) :: dx
    integer :: p
    integer :: m
    real(kind=dp), allocatable :: mesh(:)
    real(kind=dp), allocatable :: G(:, :)
  end type gamma_cache_entry

  type(gamma_cache_entry), allocatable :: gamma_cache(:)

  !------------------------------------------------------------------------------
  ! General constants
  !------------------------------------------------------------------------------
  ! hbar*c in GeV*fm (hardcoded hbarclum in parameterization.f90 is a variable!)
  real(kind=dp), parameter :: hbarc = 0.19732697_dp

  !------------------------------------------------------------------------------
  ! Generalized Galster (neutron): the parameters and their derived constants
  ! stay module-global because three routines share them (the kernel galster,
  ! the form factor galster_q and the expansion galster_gauss_terms); keeping
  ! one copy guarantees the three stay consistent.
  !
  !     G_En(q^2)  = A tau/(1 + B tau) * 1/(1 + q^2/lambda2)^2
  !       with tau = q^2/(4 mn^2)
  !------------------------------------------------------------------------------
  real(kind=dp), parameter :: mn = 0.939565379_dp  ! neutron mass, GeV
                                                   ! hardcoded to guarantee the
                                                   !  fixed nature of the form
                                                   !  factor
  real(kind=dp), parameter :: lambda2 = 0.71_dp    ! units of GeV^2
  real(kind=dp), parameter :: A_g = 1.73_dp
  real(kind=dp), parameter :: B_g = 4.59_dp

  !-----------------------------------------------------------------------------
  ! Parameters of a reformulation of Galster:
  !
  !  G_En(q^2) = (A/B) q^2 / [ (q^2 + gal_alpha) (1 + q^2/gal_beta)^2 ]
  !
  ! with
  !  - gal_alpha = 4 m_n^2/(B_g hbarc^2)
  !  - gal_beta  = \Lambda^2
  real(kind=dp), parameter :: gal_alpha = 4.0_dp*mn**2/(B_g*hbarc**2)
  real(kind=dp), parameter :: gal_beta = lambda2/hbarc**2
  real(kind=dp), parameter :: gal_ma = sqrt(gal_alpha)
  real(kind=dp), parameter :: gal_mb = sqrt(gal_beta)
  !
  ! Partial fractions (x = q^2, residues evaluated at a = gal_alpha,
  ! b = gal_beta):
  !
  !          x           c_1      c_2      c_3
  !     ------------ =  -----  + ----- +  ------
  !     (x+a)(x+b)^2     x+a      x+b     (x+b)^2
  !
  !     c_1 = -a/(b-a)^2,   c_2 = a/(b-a)^2,   c_3 = b/(b-a)
  !
  ! such that the Galster form factor can be rewritten as a sum of three terms
  !  with poles at a = gal_alpha and b = gal_beta.
  !
  ! The kernel prefactors gal_t1, gal_t2, gal_t3 below are NOT these residues:
  !  they carry in  addition the beta^2 factor of the G_En numerator,
  !  the A_g/B_g prefactor, and the 1/(2m) or 1/(4m^3) Fourier-transform
  !  factors (gal_t2 follows  gal_c = beta^2 c_1, like the second exponential of the kernel).
  !
  real(kind=dp), parameter :: gal_c = -gal_alpha*gal_beta**2/(gal_beta - gal_alpha)**2
  real(kind=dp), parameter :: gal_e = gal_beta**3/(gal_beta - gal_alpha)
  real(kind=dp), parameter :: gal_t1 = (A_g/B_g)*gal_c/(2.0_dp*gal_ma)
  real(kind=dp), parameter :: gal_t2 = (A_g/B_g)*gal_c/(2.0_dp*gal_mb)
  real(kind=dp), parameter :: gal_t3 = (A_g/B_g)*gal_e/(4.0_dp*gal_mb**3)

  !------------------------------------------------------------------------------
  ! Friedrich-Walcher nucleon index
  !------------------------------------------------------------------------------
  !integer, parameter :: fw_proton = 1 ! Index 1 = proton, 2 = neutron
  !integer, parameter :: fw_neutron = 2

contains

  !==============================================================================
  ! User-facing form factor selection
  !==============================================================================

  function nucleon_ff_active() result(active)
    !---------------------------------------------------------------------------
    ! Whether the charge folding is active: at least one species carries a
    ! non-empty Gaussian expansion of its form factor. The point-particle
    ! branches of the Coulomb transfer and .pot output test this, not the
    ! raw protonsize/neutronsize entries, which stay zero for the analytic
    ! selections.
    !---------------------------------------------------------------------------
    ! Output: active - .true. when any charge folding is to be applied
    !---------------------------------------------------------------------------
    logical :: active

    active = allocated(ff_proton%term) .or. allocated(ff_neutron%term)
  end function nucleon_ff_active

  function nucleon_ff_selection(string) result(id)
    !-----------------------------------------------------------------------------
    ! Map the nucleon_form_factor string of the .param file onto an internal
    ! identifier. Case-insensitive; leading/trailing blanks ignored. Returns
    ! -1 for unknown selections, so the caller can abort quoting the offending
    ! value.
    !
    ! Note: FF_DELTA is the trivial form factor - a delta peak for the proton
    !       and no neutron charge. Included to allow for testing: this way
    !       we can use the folding machinery while keeping physics invariant.
    !
    ! Input:  string - the nucleon_form_factor keyword of the .param file
    ! Output: id     - internal identifier (FF_*), -1 for unknown selections
    !-----------------------------------------------------------------------------
    character(len=*), intent(in) :: string
    integer :: id
    character(len=len(string)) :: key

    key = adjustl(upper_case(string))
    select case (trim(key))
    case ('GAUSSIAN')
      id = FF_GAUSSIAN
    case ('GALSTER')
      id = FF_GALSTER
    !case ('FW') ! Not yet implemented
    !  id = FF_FW
    case ('DELTA')
      id = FF_DELTA
    case default
      id = -1
    end select
  end function nucleon_ff_selection

  subroutine nucleon_ff_expansions(id, proton_size, neutron_size, proton, &
  &                                neutron, hocom_width)
    !-----------------------------------------------------------------------------
    ! Build the Gaussian expansions of the selected form factors.
    !
    ! For FF_GAUSSIAN, the user-supplied sizes of the .param file are used;
    ! note the historical conventions, kept for backwards compatibility of
    ! older results:
    !
    !   neutronsize stores squared widths:  r+ = sqrt(neutron_size(1)),
    !                                       r- = sqrt(neutron_size(2))
    !   protonsize  stores widths:  r+ = proton_size(1)*sqrt(2/3),
    !                               r- = proton_size(2)*sqrt(2/3)
    !
    ! When hocom_width is present, its variance w^2 is removed from every
    ! nonzero width (the harmonic-oscillator COM correction of the BSkG1/2
    ! mass-table runs, hocomform in the .param file).
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:  id            - internal identifier (FF_*)
    !         proton_size   - the protonsize entries of the .param file
    !         neutron_size  - the neutronsize entries of the .param file
    !         hocom_width   - optional, the HO-COM width w [fm]
    ! Output: proton/neutron - Gaussian expansions of the charge form factors
    !-----------------------------------------------------------------------------
    integer, intent(in)       :: id
    real(kind=dp), intent(in) :: proton_size(2), neutron_size(2)
    type(gaussian_expansion), intent(out) :: proton, neutron
    real(kind=dp), intent(in), optional :: hocom_width
    real(kind=dp) :: rplus_n, rminus_n, rplus_p, rminus_p

    select case (id)
    case (FF_GAUSSIAN)
      rplus_n  = sqrt(neutron_size(1))
      rminus_n = sqrt(neutron_size(2))
      rplus_p  = proton_size(1)*sqrt(2.0_dp/3.0_dp)
      rminus_p = proton_size(2)*sqrt(2.0_dp/3.0_dp)
      if (present(hocom_width)) then
        rplus_n  = hocom_shrink_width(rplus_n,  hocom_width)
        rminus_n = hocom_shrink_width(rminus_n, hocom_width)
        rplus_p  = hocom_shrink_width(rplus_p,  hocom_width)
        rminus_p = hocom_shrink_width(rminus_p, hocom_width)
      end if
      call gaussian_terms_from_sizes(rplus_n, rminus_n, neutron)
      call gaussian_terms_from_sizes(rplus_p, rminus_p, proton)
    case (FF_GALSTER)
      proton = dipole_gauss_terms()
      neutron = galster_gauss_terms()
    !case (FF_FW)
    !  error stop "nucleon_ff_expansions: no Gaussian expansion for the &
    !  &Friedrich-Walcher form factor"
    case (FF_DELTA)
      ! Delta peak: G_Ep(q) = 1 as a single zero-range Gaussian, no neutron
      ! charge (empty expansion). The exact gamma_1D route folds a zero-range
      ! term into the identity on the mesh, so the folding runs but returns
      ! its input; the legacy gauss_1D route is rejected by the reader.
      proton = single_gaussian_terms(0.0_dp)
    case default
      error stop "nucleon_ff_expansions: unknown form factor selection"
    end select
  end subroutine nucleon_ff_expansions

  subroutine gaussian_terms_from_sizes(rplus, rminus, expansion)
    !-----------------------------------------------------------------------------
    ! Gaussian expansion for the user-supplied Gaussian widths: +G(r+)
    ! with a subtracted G(r-) when both are present (two-Gaussian neutron
    ! form factor of Chandra et al.); a single Gaussian when only one width
    ! is given; no expansion (no folding) when both vanish.
    !
    ! Input:  rplus, rminus - the two Gaussian widths (fm)
    ! Output: expansion     - the Gaussian expansion; empty when both
    !                         widths vanish
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in) :: rplus, rminus
    type(gaussian_expansion), intent(out) :: expansion

    if (rplus > 0.0_dp .and. rminus > 0.0_dp) then
      expansion = gaussian_difference_terms(rplus, rminus)
    else if (rplus > 0.0_dp) then
      expansion = single_gaussian_terms(rplus)
    else if (rminus > 0.0_dp) then
      expansion = single_gaussian_terms(rminus)
      expansion%term(1)%weight = -1.0_dp
    end if
  end subroutine gaussian_terms_from_sizes

  pure function hocom_shrink_width(r, w) result(rs)
    !---------------------------------------------------------------------------
    ! Remove the HO-COM variance w^2 from the Gaussian width r
    !
    !       r -> sqrt(r^2 - w^2).
    !
    ! Zero widths (unused sizes) are left alone; a width smaller than the
    ! HO-COM width is rejected: the old code silently produced NaN there.
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: r, w
    real(kind=dp) :: rs

    if (r <= 0.0_dp) then
      rs = r
    else if (r <= w) then
      error stop "nucleon_ff_expansions: hocomform removes the full width &
      &of a folding Gaussian (r <= w); check the nucleon sizes."
    else
      rs = sqrt(r**2 - w**2)
    end if
  end function hocom_shrink_width

  pure function upper_case(string) result(upper)
    ! Local, self-contained uppercasing (this module avoids a geninfo
    ! dependency); only ASCII letters are converted.
    character(len=*), intent(in) :: string
    character(len=len(string))   :: upper
    integer :: i, ic

    do i = 1, len(string)
      ic = iachar(string(i:i))
      if (ic >= iachar('a') .and. ic <= iachar('z')) then
        upper(i:i) = achar(ic - 32)
      else
        upper(i:i) = string(i:i)
      end if
    end do
  end function upper_case

  !==============================================================================
  ! Gaussian expansions of the nucleon form factors
  !==============================================================================

  function dipole_gauss_terms(tol) result(expansion)
    !-----------------------------------------------------------------------------
    ! Expand the dipole form factor into Gaussian terms
    !
    !      G_D(q) = 1/(1 + q^2/beta_q)^2
    !
    !  with  beta_q = beta_dipole/hbarc^2 [fm^-2],
    !
    ! expanded by Gauss-Laguerre quadrature with weight t e^{-t} (alpha = 1).
    ! The expansion size grows until the deviation from G_D on [0, qexp_max]
    ! is below tol (default: machine accuracy).
    !
    ! Input:  tol       - optional, largest tolerated deviation of the
    !                       expansion from G_D on [0, qexp_max]
    ! Output: expansion - the Gaussian expansion of the dipole form factor
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in), optional :: tol
    type(gaussian_expansion) :: expansion
    real(kind=dp) :: tol_, beta_q, err, err_prev
    integer :: n

    ! Dipole (proton): G_E(Q^2) = 1/(1+Q^2/beta)^2, beta in GeV^2
    real(kind=dp), parameter :: beta_dipole = 0.71_dp ! GeV^2

    tol_ = epsilon(1.0_dp)
    if (present(tol)) tol_ = tol
    beta_q = beta_dipole/hbarc**2

    err_prev = huge(1.0_dp)
    do n = 4, n_laguerre_max, 4
      expansion%term = laguerre_terms(n, 1.0_dp, beta_q, 1.0_dp)
      err = expansion_q_error(expansion%term, dipole_q)
      if (err <= tol_) exit
      ! Rounding floor of the quadrature: keep the best expansion and stop
      ! when growing the expansion no longer improves it.
      if (err >= err_prev) then
        expansion%term = laguerre_terms(n - 4, 1.0_dp, beta_q, 1.0_dp)
        exit
      end if
      err_prev = err
    end do
    ! Normal loop termination: no converged expansion up to n_laguerre_max.
    if (n > n_laguerre_max) error stop "dipole_gauss_terms: expansion did not converge"
    expansion%normalized = .true.
  end function dipole_gauss_terms

  pure function dipole_q(q)
    !--------------------------------------------------------------------------
    ! Dipole form factor in fm^-1:
    !
    !          G_D(q) = 1/(1 + q^2/beta_q)^2.
    !--------------------------------------------------------------------------
    real(kind=dp), intent(in) :: q
    real(kind=dp) :: dipole_q
    real(kind=dp), parameter :: beta_q = 0.71_dp/hbarc**2 ! (0.71 GeV^2) in fm^-2

    dipole_q = 1.0_dp/(1.0_dp + q**2/beta_q)**2
  end function dipole_q

  function galster_gauss_terms(tol) result(expansion)
    !-----------------------------------------------------------------------------
    ! Gaussian expansion of the generalized Galster neutron form factor (fm^-1):
    !
    !   G_n(q) = (A_g/B_g) q^2 / [ (q^2 + gal_alpha) (1 + q^2/gal_beta)^2 ]
    !
    ! (with gal_alpha = 4 m_n^2/(B_g hbarc^2) from 1 + B_g tau = (q^2+gal_alpha)
    ! /gal_alpha).
    !
    ! The trick is that the Galster form can be rewritten as partial fractions
    ! in q^2 and each term can be expanded by Gauss-Laguerre quadrature.
    ! The expansion grows until the deviation from G_n on
    !   [0, qexp_max] is below tol (default: machine accuracy).
    !
    ! Input:  tol       - optional, largest tolerated deviation of the
    !                       expansion from G_n on [0, qexp_max]
    ! Output: expansion - the Gaussian expansion of the Galster form factor
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in), optional :: tol
    type(gaussian_expansion) :: expansion
    real(kind=dp) :: tol_, ratio, c_pole, c_1, c_2, prefac, err, err_prev
    type(gaussian_term), allocatable :: piece(:), best(:)
    integer :: n, nterm

    tol_ = epsilon(1.0_dp)
    if (present(tol)) tol_ = tol

    ! Partial fractions:  q^2/[(q^2+ga)(1+q^2/gb)^2]
    !   = c_pole/(q^2+ga) + c_1/(1+q^2/gb) + c_2/(1+q^2/gb)^2
    ratio = gal_alpha/gal_beta
    c_pole = -gal_alpha/(1.0_dp - ratio)**2
    c_1 = -c_pole/gal_beta
    c_2 = 1.0_dp + gal_alpha/(gal_beta*(1.0_dp - ratio))
    prefac = A_g/B_g

    err_prev = huge(1.0_dp)
    do n = 4, n_laguerre_max, 4
      nterm = 0
      if (allocated(expansion%term)) deallocate (expansion%term)
      ! 1/(q^2+ga) = (1/ga)/(1 + q^2/ga)
      piece = laguerre_terms(n, 0.0_dp, gal_alpha, prefac*c_pole/gal_alpha)
      call append_terms(expansion%term, piece, nterm)
      piece = laguerre_terms(n, 0.0_dp, gal_beta, prefac*c_1)
      call append_terms(expansion%term, piece, nterm)
      piece = laguerre_terms(n, 1.0_dp, gal_beta, prefac*c_2)
      call append_terms(expansion%term, piece, nterm)
      err = expansion_q_error(expansion%term, galster_q)
      if (err <= tol_) exit
      ! Rounding floor of the quadrature (the partial-fraction coefficients are
      ! large and cancelling): keep the best expansion and stop when growing it
      ! no longer improves the deviation.
      if (err >= err_prev) then
        expansion%term = best
        exit
      end if
      err_prev = err
      best = expansion%term
    end do
    ! Normal loop termination: no converged expansion up to n_laguerre_max.
    if (n > n_laguerre_max) error stop "galster_gauss_terms: expansion did not converge"
    expansion%normalized = .false.
  end function galster_gauss_terms

  pure function galster_q(q)
    ! Generalized Galster neutron form factor in fm^-1 (G_n(0) = 0).
    real(kind=dp), intent(in) :: q
    real(kind=dp) :: galster_q

    galster_q = (A_g/B_g)*q**2/((q**2 + gal_alpha)*(1.0_dp + q**2/gal_beta)**2)
  end function galster_q

  !==============================================================================
  pure function gaussian(r1, r2, r0) result(G)
    !-----------------------------------------------------------------------------
    ! 1D normalized Gaussian kernel, G = exp[-((r1-r2)/r0)^2] / (r0 sqrt(pi)).
    ! The width r0 depends on the Skyrme/input nucleon size and is therefore a
    ! run-time argument, not a hard-coded parameter.
    !
    ! Input:  r1, r2 - the two mesh points (fm)
    !         r0     - the Gaussian width (fm)
    ! Output: G      - the kernel value
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in) :: r1, r2, r0
    real(kind=dp) :: G

    G = exp(-((r1 - r2)/r0)**2)/(r0*sqrt(pi))
  end function gaussian

  !==============================================================================
  pure function galster(r1, r2) result(G)
    !-----------------------------------------------------------------------------
    ! 1D folding kernel of the generalized Galster neutron density:
    !
    !   K_n(x) = (A/B) [ C/(2 m_a) e^{-m_a|x|} - C/(2 m_b) e^{-m_b|x|}
    !                  + E/(4 m_b^3) (1 + m_b|x|) e^{-m_b|x|} ]
    !
    ! Input:  r1, r2 - the two mesh points (fm)
    ! Output: G      - the kernel value
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in) :: r1, r2
    real(kind=dp) :: G, x

    x = abs(r1 - r2)
    G = gal_t1*exp(-gal_ma*x)                                  &
      &- gal_t2*exp(-gal_mb*x)                                  &
      &+ gal_t3*(1.0_dp + gal_mb*x)*exp(-gal_mb*x)
  end function galster

  !==============================================================================
!  pure function fw(r1, r2, nucleon) result(K)
!    !-----------------------------------------------------------------------------
!    ! 1D folding kernel of the Friedrich-Walcher density for nucleon =
!    ! fw_proton or fw_neutron. Returns 0 for any other value.
!    !
!    !   K(x) = sum_{i=1,2} a_i0 k_i/4 (1 + k_i|x|) e^{-k_i|x|}
!    !        + 2 a s/sqrt(2 pi) e^{-s^2 x^2/2}
!    !          * [ (s^2 + b^2 - s^4 x^2) cos(b x) - 2 s^2 b x sin(b x) ]
!    !
!    ! The bump term is the 1D Fourier transform of a_b Q^2 [G(Q-Qb)+G(Q+Qb)].
!    !
!    ! Input:  r1, r2   - the two mesh points (fm)
!    !         nucleon  - fw_proton or fw_neutron
!    ! Output: K        - the kernel value; 0 for any other nucleon value
!    !-----------------------------------------------------------------------------
!    real(kind=dp), intent(in) :: r1, r2
!    integer, intent(in)       :: nucleon
!    real(kind=dp) :: K, x, dip, bump
!
!    ! Friedrich-Walcher 2003: a11, a21 [GeV^2], ab [GeV^-2], Qb, sb [GeV]
!    real(kind=dp), parameter :: fw_a10(2) = [1.041_dp, 1.04_dp]
!    real(kind=dp), parameter :: fw_a11(2) = [0.765_dp, 1.73_dp]
!    real(kind=dp), parameter :: fw_a20(2) = [-0.041_dp, -1.04_dp]
!    real(kind=dp), parameter :: fw_a21(2) = [6.2_dp, 1.54_dp]
!    real(kind=dp), parameter :: fw_ab(2) = [-0.23_dp, 0.23_dp]
!    real(kind=dp), parameter :: fw_Qb(2) = [0.07_dp, 0.29_dp]
!    real(kind=dp), parameter :: fw_sb(2) = [0.27_dp, 0.20_dp]
!    ! Conversions to fm-based units (done once, at compile time)
!    real(kind=dp), parameter :: fw_k1(2) = sqrt(fw_a11)/hbarc ! fm^-1
!    real(kind=dp), parameter :: fw_k2(2) = sqrt(fw_a21)/hbarc ! fm^-1
!    real(kind=dp), parameter :: fw_amp(2) = fw_ab*hbarc**2    ! fm^2
!    real(kind=dp), parameter :: fw_b(2) = fw_Qb/hbarc         ! fm^-1
!    real(kind=dp), parameter :: fw_s(2) = fw_sb/hbarc         ! fm^-1
!
!    if (nucleon < 1 .or. nucleon > 2) then
!      K = 0.0_dp
!      return
!    end if
!
!    x = abs(r1 - r2)
!
!    dip = fw_a10(nucleon)*fw_k1(nucleon)/4.0_dp                          &
!        &   *(1.0_dp + fw_k1(nucleon)*x)*exp(-fw_k1(nucleon)*x)       &
!        &   + fw_a20(nucleon)*fw_k2(nucleon)/4.0_dp                      &
!        &   *(1.0_dp + fw_k2(nucleon)*x)*exp(-fw_k2(nucleon)*x)
!
!    bump = 2.0_dp*fw_amp(nucleon)*fw_s(nucleon)/sqrt(2.0_dp*pi)       &
!        &   *exp(-0.5_dp*(fw_s(nucleon)*x)**2)                          &
!        &   *((fw_s(nucleon)**2 + fw_b(nucleon)**2                    &
!        &         - fw_s(nucleon)**4*x**2)*cos(fw_b(nucleon)*x)        &
!        &      - 2.0_dp*fw_s(nucleon)**2*fw_b(nucleon)*x                 &
!        &        *sin(fw_b(nucleon)*x))
!
!    K = dip + bump
!  end function fw

  !==============================================================================
  ! 1D folding-matrix builders. Each constructs an m x m matrix from the
  ! corresponding kernel, adding reflection-symmetry and periodic-image
  ! contributions, and (except gamma_1D and the neutron kernels) normalizing
  ! the central column to compensate for mesh discretization.
  !
  ! These builders address the kernels one matrix at a time; the folding of
  ! the Gaussian expansions goes through gamma_1D via folding.f90. The
  ! gauss_1D route is legacy: it is kept only to reproduce older results.
  !==============================================================================

  subroutine gauss_1D(G, mesh, m, dx, r0, p, normalize)
    !----------------------------------------------------------------------
    ! Constructs a 1D folding matrix with a Gaussian of width r0 and
    ! reflection symmetry sign p.
    !
    ! Input:  mesh, m   - the 1D mesh points and their number
    !         dx        - mesh spacing (fm)
    !         r0        - Gaussian width (fm)
    !         p         - reflection sign of the density block (+1/-1)
    !         normalize - optional, default .true.; normalize so that
    !                     sum_j G(i,j)*dx = 1
    ! Output: G         - the m x m folding matrix
    !-------------------------------------------------------------------------
    real(kind=dp)             :: G(m, m)
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: dx, r0, mesh(m)
    logical, intent(in), optional :: normalize
    logical :: do_norm
    integer :: i, j, ind

    do_norm = .true.
    if (present(normalize)) do_norm = normalize

    do i = 1, m
      do j = 1, m
        G(i, j) = gaussian(mesh(i), mesh(j), r0)
      end do
    end do
    do i = 1, m
      do j = 1, m
        G(i, j) = G(i, j) + p*gaussian(-mesh(i), mesh(j), r0)
      end do
    end do
#if(USE_Periodic==1)
    ! Periodic images of the target across the box edges: full axes span
    ! L = m*dx (images at +/-L); reduced axes span half of it, L = 2*m*dx,
    ! and need the block image at x - L plus the mirror image at L - x,
    ! the latter carrying the reflection sign.
    do i = 1, m
      do j = 1, m
        if (p == 0) then
          G(i, j) = G(i, j) + gaussian(mesh(i) - m*dx, mesh(j), r0) &
          &       + gaussian(mesh(i) + m*dx, mesh(j), r0)
        else
          G(i, j) = G(i, j) + gaussian(mesh(i) - 2*m*dx, mesh(j), r0) &
          &       + p*gaussian(2*m*dx - mesh(i), mesh(j), r0)
        end if
      end do
    end do
#endif
    ind = m/2 + 1
    if (do_norm) G(:, :) = G(:, :)/(sum(G(:, ind)*dx))
  end subroutine gauss_1D

  subroutine galster_1D(G, mesh, m, dx, p)
    !------------------------------------------------------------------
    ! Constructs a 1D folding matrix with the Galster (neutron) kernel.
    !
    ! Input:  mesh, m - the 1D mesh points and their number
    !         dx      - mesh spacing (fm)
    !         p       - reflection sign of the density block (+1/-1)
    ! Output: G       - the m x m folding matrix
    !-----------------------------------------------------------------
    real(kind=dp)             :: G(m, m)
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: dx, mesh(m)
    integer :: i, j

    do i = 1, m
      do j = 1, m
        G(i, j) = galster(mesh(i), mesh(j))
      end do
    end do
    do i = 1, m
      do j = 1, m
        G(i, j) = G(i, j) + p*galster(-mesh(i), mesh(j))
      end do
    end do
#if(USE_Periodic==1)
    do i = 1, m
      do j = 1, m
        if (p == 0) then
          G(i, j) = G(i, j) + galster(mesh(i) - m*dx, mesh(j)) &
          &       + galster(mesh(i) + m*dx, mesh(j))
        else
          G(i, j) = G(i, j) + galster(mesh(i) - 2*m*dx, mesh(j)) &
          &       + p*galster(2*m*dx - mesh(i), mesh(j))
        end if
      end do
    end do
#endif
  end subroutine galster_1D

!  subroutine fw_1D(Fmat, mesh, m, dx, p, nucleon)
!    !------------------------------------------------------------------
!    ! Constructs a 1D folding matrix with the Friedrich-Walcher kernel.
!    !
!    ! Input:  mesh, m - the 1D mesh points and their number
!    !         dx      - mesh spacing (fm)
!    !         p       - reflection sign of the density block (+1/-1)
!    !         nucleon - fw_proton or fw_neutron
!    ! Output: Fmat    - the m x m folding matrix
!    !------------------------------------------------------------------
!    integer, intent(in)       :: m, p, nucleon
!    real(kind=dp), intent(in) :: dx, mesh(m)
!    real(kind=dp), intent(out):: Fmat(m, m)
!    integer :: i, j, ind
!    real(kind=dp) :: fw_integral
!
!    do i = 1, m
!      do j = 1, m
!        Fmat(i, j) = fw(mesh(i), mesh(j), nucleon)
!      end do
!    end do
!    do i = 1, m
!      do j = 1, m
!        Fmat(i, j) = Fmat(i, j) + p*fw(-mesh(i), mesh(j), nucleon)
!      end do
!    end do
!#if(USE_Periodic==1)
!    do i = 1, m
!      do j = 1, m
!        if (p == 0) then
!          Fmat(i, j) = Fmat(i, j) + fw(mesh(i) - m*dx, mesh(j), nucleon) &
!          &          + fw(mesh(i) + m*dx, mesh(j), nucleon)
!        else
!          Fmat(i, j) = Fmat(i, j) + fw(mesh(i) - 2*m*dx, mesh(j), nucleon) &
!          &          + p*fw(2*m*dx - mesh(i), mesh(j), nucleon)
!        end if
!      end do
!    end do
!#endif
!    ind = m/2 + 1
!    fw_integral = sum(Fmat(:, ind))*dx
!    if (nucleon == fw_proton) then
!      if (abs(fw_integral) < 1.0e-12_dp) then
!        error stop "FW proton: central-column integral is zero"
!      end if
!      Fmat(:, :) = Fmat(:, :)/fw_integral
!    end if
!    ! Neutron: do NOT normalize (physical integral is zero).
!  end subroutine fw_1D

  pure function gamma_function(r1, r2, r0, n, L) result(G)
    !---------------------------------------------------------------------------
    ! The 1D Gamma function required to fold with a Gaussian form factor on
    !   a Lagrange mesh
    !
    !      G(r1-r2; L) = exp[-(pi*r0/L*(n+1/2))^2] * cos(2*pi/L*(n+1/2)*(r1-r2))
    !
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: r1, r2, r0, L
    integer, intent(in)       :: n
    real(kind=dp)             :: exponent, cos_arg, G

    exponent = pi*r0/L*(n + 1.0_dp/2.0_dp)
    cos_arg = 2.0_dp*pi/L*(n + 1.0_dp/2.0_dp)*(r1 - r2)
    G = exp(-exponent**2)*cos(cos_arg)
  end function gamma_function

  subroutine gamma_1D(G, mesh, m, dx, r0, p)
    !------------------------------------------------------------------------------
    ! Constructs a 1D folding matrix with the Gamma (exact interpolation) kernel.
    ! Finite nuclei only: not implemented for periodic boundary conditions.
    !
    ! Input:  mesh, m - the 1D mesh points and their number
    !         dx      - mesh spacing (fm)
    !         r0      - Gaussian width of the expansion term (fm)
    !         p       - reflection sign of the density block (+1/-1);
    !                   |p| = 1 sums over the full mesh, otherwise only
    !                   the parity-allowed half (N_total = m/2)
    ! Output: G       - the m x m folding matrix
    !------------------------------------------------------------------------------
    real(kind=dp)             :: G(m, m), L
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: dx, r0, mesh(m)
    integer :: i, j, N_total, n

    G = 0.0_dp
    if (abs(p) == 1) then
      N_total = m
    else
      N_total = m/2
    end if
    L = 2*N_total*dx

    do i = 1, m
      do j = 1, m
        do n = 0, N_total - 1
          G(i, j) = G(i, j) + gamma_function(mesh(i), mesh(j), r0, n, L)*2_dp/L
        end do
      end do
    end do
    do i = 1, m
      do j = 1, m
        do n = 0, N_total - 1
          G(i, j) = G(i, j) + p*gamma_function(-mesh(i), mesh(j), r0, n, L)*2_dp/L
        end do
      end do
    end do
#if(USE_Periodic==1)
    ! The (n+1/2) mode sum is the *antiperiodic* periodization of the Gaussian,
    ! not the periodic-box kernel: adding image terms cannot repair it (they
    ! cancel or negate the base sum). A periodic gamma route needs the
    ! integer-mode periodized kernel instead - see org item 040. Not implemented.
    error stop "gamma_1D: exact-interpolation folding is not implemented for periodic boundary conditions"
#endif
  end subroutine gamma_1D

  subroutine gamma_1D_cached(G, mesh, m, dx, r0, p)
    !---------------------------------------------------------------------------
    ! Returns the gamma_1D folding matrix, building it only on the first
    ! request for this (mesh, dx, p, r0) combination: fold_gaussian_terms
    ! repeats the same matrices for every term of every fold call.
    !---------------------------------------------------------------------------
    ! Input:  mesh, m - the 1D mesh points and their number
    !         dx      - mesh spacing (fm)
    !         r0      - Gaussian width of the expansion term (fm)
    !         p       - reflection sign of the density block (+1/-1);
    !                   |p| = 1 sums over the full mesh, otherwise only
    !                   the parity-allowed half (N_total = m/2)
    ! Output: G       - the m x m folding matrix
    !---------------------------------------------------------------------------
    real(kind=dp), intent(out) :: G(m, m)
    real(kind=dp), intent(in)  :: mesh(m), dx, r0
    integer, intent(in)        :: m, p
    integer :: ic

    if (allocated(gamma_cache)) then
      do ic = 1, size(gamma_cache)
        if (gamma_cache(ic)%m == m .and. gamma_cache(ic)%p == p .and. &
        &   gamma_cache(ic)%r0 == r0 .and. gamma_cache(ic)%dx == dx .and. &
        &   all(gamma_cache(ic)%mesh(:) == mesh(:))) then
          G = gamma_cache(ic)%G
          return
        end if
      end do
    end if

    block
      type(gamma_cache_entry) :: new
      new%r0 = r0
      new%dx = dx
      new%p = p
      new%m = m
      allocate (new%mesh(m))
      new%mesh = mesh
      allocate (new%G(m, m))
      call gamma_1D(new%G, mesh, m, dx, r0, p)
      if (.not. allocated(gamma_cache)) allocate (gamma_cache(0))
      gamma_cache = [gamma_cache, new]
      G = new%G
    end block

  end subroutine gamma_1D_cached

end module nucleon_charge_form_factors

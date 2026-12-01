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
module form_factors
  !==============================================================================
  ! Nucleon form factors used for folding in folding.f90.
  !
  ! Every kernel returned here is the 1D transverse marginal of the 3D
  ! position-space density rho(r):
  !
  !     K(x) = int dy dz rho( sqrt(x^2 + y^2 + z^2) )
  !
  ! so that the 3D folding factorizes into three 1D foldings (x, y, z).
  ! Form factors that are not a single Gaussian are additionally exposed as a
  ! Gaussian expansion: a linear combination of Gaussians reproducing the
  ! form factor in momentum space (q in fm^-1) through deterministic
  ! Gauss-Laguerre quadrature. Folding a sum of Gaussians is done term by
  ! term (see folding.f90); only the truncation of the expansion is new error.
  !
  ! All distances are in fm; all kernels are in fm^-1.
  ! All physical parameters are hard-coded below.
  !==============================================================================
  use compilation, only: dp

  implicit none

  public :: gaussian, dipole, galster, fw
  public :: fw_proton, fw_neutron
  public :: gauss_1D, dipole_1D, galster_1D, fw_1D, gamma_1D
  public :: gaussian_term, gaussian_expansion
  public :: single_gaussian_terms, gaussian_difference_terms
  public :: dipole_gauss_terms, galster_gauss_terms

  !------------------------------------------------------------------------------
  ! Gaussian expansion of a nucleon form factor: the kernel data handed to the
  ! folding routines. A list of (weight, range) Gaussians in momentum space,
  !   G(q) = sum_i weight_i exp[-(q range_i / 2)^2]
  ! whose 1D transverse marginals are Gaussians of width range_i.
  ! Non-Gaussian kernels (e.g. Gogny) will extend this with a tagged term
  ! representation; nothing operator-shaped is implemented here.
  !------------------------------------------------------------------------------
  type :: gaussian_term
    real(kind=dp) :: weight ! coefficient of this Gaussian in the expansion
    real(kind=dp) :: range  ! width r0 [fm] of the 1D marginal exp[-(r/r0)^2]/(r0 sqrt(pi))
  end type gaussian_term

  type :: gaussian_expansion
    logical :: normalized = .true. ! normalize each term's 1D folding matrix (central column)
    type(gaussian_term), allocatable :: term(:)
  end type gaussian_expansion

  !------------------------------------------------------------------------------
  ! General constants
  !------------------------------------------------------------------------------
  real(kind=dp), parameter :: pi_ff = 3.14159265358979323846_dp
  ! hbar*c in GeV*fm (hardcoded: hbarclum in parameterization.f90 is a variable,
  ! not a parameter, so it cannot be used in compile-time constant expressions)
  real(kind=dp), parameter :: hbarc = 0.19732697_dp

  !------------------------------------------------------------------------------
  ! Dipole (proton): G_E(Q^2) = 1/(1+Q^2/beta)^2, beta = 0.71 GeV^2
  ! Density rho(r) = m^3/(8 pi) exp(-m r), with m = sqrt(beta)/hbarc  [fm^-1]
  !------------------------------------------------------------------------------
  real(kind=dp), parameter :: beta_dipole = 0.71_dp               ! GeV^2
  real(kind=dp), parameter :: mass_dipole = sqrt(beta_dipole)/hbarc ! fm^-1 (~4.2701)

  !------------------------------------------------------------------------------
  ! Generalized Galster (neutron):
  !     G_E(Q^2) = A tau/(1 + B tau) * 1/(1+Q^2/lambda2)^2 ,  tau = Q^2/(4 mn^2)
  !------------------------------------------------------------------------------
  real(kind=dp), parameter :: mn = 0.939565379_dp  ! neutron mass, GeV (hardcoded)
  real(kind=dp), parameter :: lambda2 = 0.71_dp                   ! GeV^2
  real(kind=dp), parameter :: A_g = 1.73_dp
  real(kind=dp), parameter :: B_g = 5.6_dp

  ! Pole positions in fm^-2 and fm^-1
  real(kind=dp), parameter :: gal_alpha = 4.0_dp*mn**2/(B_g*hbarc**2)
  real(kind=dp), parameter :: gal_beta = lambda2/hbarc**2
  real(kind=dp), parameter :: gal_ma = sqrt(gal_alpha)
  real(kind=dp), parameter :: gal_mb = sqrt(gal_beta)

  ! Partial-fraction coefficients
  real(kind=dp), parameter :: gal_c = -gal_alpha*gal_beta**2/(gal_beta - gal_alpha)**2
  real(kind=dp), parameter :: gal_e = gal_beta**3/(gal_beta - gal_alpha)

  ! Prefactors of the three terms of the marginal kernel
  real(kind=dp), parameter :: gal_t1 = (A_g/B_g)*gal_c/(2.0_dp*gal_ma)
  real(kind=dp), parameter :: gal_t2 = (A_g/B_g)*gal_c/(2.0_dp*gal_mb)
  real(kind=dp), parameter :: gal_t3 = (A_g/B_g)*gal_e/(4.0_dp*gal_mb**3)

  !------------------------------------------------------------------------------
  ! Friedrich-Walcher 2003: sum of two dipoles + a Gaussian "bump" in Q.
  ! Index 1 = proton, 2 = neutron.
  ! a11, a21 [GeV^2], ab [GeV^-2], Qb, sb [GeV]
  !------------------------------------------------------------------------------
  integer, parameter :: fw_proton = 1
  integer, parameter :: fw_neutron = 2

  real(kind=dp), parameter :: fw_a10(2) = [1.041_dp, 1.04_dp]
  real(kind=dp), parameter :: fw_a11(2) = [0.765_dp, 1.73_dp]
  real(kind=dp), parameter :: fw_a20(2) = [-0.041_dp, -1.04_dp]
  real(kind=dp), parameter :: fw_a21(2) = [6.2_dp, 1.54_dp]
  real(kind=dp), parameter :: fw_ab(2) = [-0.23_dp, 0.23_dp]
  real(kind=dp), parameter :: fw_Qb(2) = [0.07_dp, 0.29_dp]
  real(kind=dp), parameter :: fw_sb(2) = [0.27_dp, 0.20_dp]

  ! Conversions to fm-based units (done once, at compile time)
  real(kind=dp), parameter :: fw_k1(2) = sqrt(fw_a11)/hbarc   ! fm^-1
  real(kind=dp), parameter :: fw_k2(2) = sqrt(fw_a21)/hbarc   ! fm^-1
  real(kind=dp), parameter :: fw_amp(2) = fw_ab*hbarc**2       ! fm^2
  real(kind=dp), parameter :: fw_b(2) = fw_Qb/hbarc          ! fm^-1
  real(kind=dp), parameter :: fw_s(2) = fw_sb/hbarc          ! fm^-1

  ! Highest momentum at which the Gaussian expansions are required to
  ! reproduce the form factor. The folding mesh only probes q up to pi/dx
  ! (~4 fm^-1 for the default dx = 0.8 fm), so 10 fm^-1 is comfortably above
  ! everything the folding can resolve.
  real(kind=dp), parameter :: qexp_max = 10.0_dp              ! fm^-1
  integer, parameter :: qexp_points = 2001                      ! quadrature check grid
  integer, parameter :: n_laguerre_max = 256                    ! expansion-size safeguard

  abstract interface
    real(kind=dp) pure function formfactor_q(q)
      import :: dp
      real(kind=dp), intent(in) :: q
    end function formfactor_q
  end interface

contains

  !==============================================================================
  ! Deterministic Gauss-Laguerre Gaussian expansions
  !==============================================================================

  subroutine gauss_laguerre(n, alpha, x, w)
    !-----------------------------------------------------------------------------
    ! Nodes x and weights w of the generalized Gauss-Laguerre quadrature
    !
    !   int_0^infty t^alpha exp(-t) g(t) dt  ~=  sum_i w_i g(x_i) ,   alpha > -1.
    !
    ! L_n^(alpha) has exactly n simple positive roots: locate the sign changes
    ! on a fine scan of (0, 4n+8alpha+8) and refine each by bisection. Weights
    ! from Abramowitz & Stegun 25.4.45. Quadrature runs only at initialization.
    !-----------------------------------------------------------------------------
    integer, intent(in)       :: n
    real(kind=dp), intent(in) :: alpha
    real(kind=dp), intent(out):: x(n), w(n)
    real(kind=dp), parameter  :: hi_scan_factor = 4.0_dp
    real(kind=dp) :: hi, lo, mid, flo, p1, p2, p3, pp, gamma_fact
    integer :: i, k, nscan

    if (alpha <= -1.0_dp) error stop "gauss_laguerre: alpha must exceed -1"

    gamma_fact = exp(lgamma(real(n, dp) + alpha + 1.0_dp) - lgamma(real(n + 1, dp)))

    hi = hi_scan_factor*n + 8.0_dp*alpha + 8.0_dp
    lo = 0.0_dp
    call laguerre_eval(n, alpha, lo, p1, p2, p3, pp)
    flo = p1
    k = 0
    ! Scan finely enough to separate the small roots (smallest root ~ O(1/n))
    nscan = 4000*n
    do i = 1, nscan
      mid = lo + (hi - lo)*i/nscan
      call laguerre_eval(n, alpha, mid, p1, p2, p3, pp)
      if (p1*flo < 0.0_dp) then
        k = k + 1
        call laguerre_bisect(n, alpha, lo, mid, x(k))
        w(k) = gamma_fact*x(k)/((n + 1)**2*laguerre_poly(n + 1, alpha, x(k))**2)
        if (k == n) exit
        lo = mid
        flo = p1
      else
        lo = mid
        flo = p1
      end if
    end do
    if (k /= n) error stop "gauss_laguerre: root scan failed"
  end subroutine gauss_laguerre

  real(kind=dp) function laguerre_poly(m, alpha, z)
    ! L_m^(alpha)(z) via its three-term recurrence
    integer, intent(in)       :: m
    real(kind=dp), intent(in) :: alpha, z
    real(kind=dp)             :: q1, q2, q3
    integer :: j

    q1 = 1.0_dp
    q2 = 0.0_dp
    do j = 1, m
      q3 = q2
      q2 = q1
      q1 = ((2.0_dp*j - 1.0_dp + alpha - z)*q2 - (j - 1.0_dp + alpha)*q3)/j
    end do
    laguerre_poly = q1
  end function laguerre_poly

  subroutine laguerre_eval(n, alpha, z, p1, p2, p3, pp)
    ! L_n^(alpha)(z) (p1), L_{n-1}^(alpha)(z) (p2), L_{n-2}^(alpha)(z) (p3)
    ! and its derivative pp = dL_n^(alpha)/dz.
    integer, intent(in)       :: n
    real(kind=dp), intent(in) :: alpha, z
    real(kind=dp), intent(out):: p1, p2, p3, pp
    integer :: j

    p1 = 1.0_dp
    p2 = 0.0_dp
    do j = 1, n
      p3 = p2
      p2 = p1
      p1 = ((2.0_dp*j - 1.0_dp + alpha - z)*p2 - (j - 1.0_dp + alpha)*p3)/j
    end do
    pp = (n*p1 - (n + alpha)*p2)/z
  end subroutine laguerre_eval

  subroutine laguerre_bisect(n, alpha, a0, b0, root)
    ! Refine the root of L_n^(alpha) bracketed in (a0,b0) by bisection.
    integer, intent(in)       :: n
    real(kind=dp), intent(in) :: alpha, a0, b0
    real(kind=dp), intent(out):: root
    real(kind=dp) :: a, b, m, fm, fa, p1, p2, p3, pp
    integer :: it

    a = a0
    b = b0
    call laguerre_eval(n, alpha, a, p1, p2, p3, pp)
    fa = p1
    do it = 1, 200
      m = 0.5_dp*(a + b)
      call laguerre_eval(n, alpha, m, p1, p2, p3, pp)
      fm = p1
      if (fa*fm <= 0.0_dp) then
        b = m
      else
        a = m
        fa = fm
      end if
    end do
    root = 0.5_dp*(a + b)
  end subroutine laguerre_bisect

  !==============================================================================
  ! Gaussian-expansion builders of the nucleon form factors
  !==============================================================================

  function laguerre_terms(n, alpha, scale, prefac) result(terms)
    !-----------------------------------------------------------------------------
    ! The n-term Gauss-Laguerre expansion of
    !
    !   prefac / (1 + scale*q^2)^(alpha+1)  =  prefac/Gamma(alpha+1)
    !       * int_0^infty t^alpha exp(-t) exp(-q^2 t/scale) dt
    !       ~= sum_i weight_i exp(-alpha_i q^2)
    !
    ! as a list of Gaussian terms with alpha_i = t_i/scale, i.e. 1D marginal
    ! width r0_i = 2 sqrt(alpha_i).
    !-----------------------------------------------------------------------------
    integer, intent(in)       :: n
    real(kind=dp), intent(in) :: alpha, scale, prefac
    type(gaussian_term), allocatable :: terms(:)
    real(kind=dp), allocatable :: tnode(:), tweight(:)
    real(kind=dp) :: norm
    integer :: i

    allocate (tnode(n), tweight(n))
    call gauss_laguerre(n, alpha, tnode, tweight)
    norm = prefac/exp(lgamma(alpha + 1.0_dp))
    allocate (terms(n))
    do i = 1, n
      terms(i)%weight = norm*tweight(i)
      terms(i)%range = 2.0_dp*sqrt(tnode(i)/scale)
    end do
    deallocate (tnode, tweight)
  end function laguerre_terms

  function expansion_q_error(terms, fq) result(err)
    ! Largest deviation of the Gaussian expansion from fq(q) on [0, qexp_max].
    type(gaussian_term), intent(in) :: terms(:)
    procedure(formfactor_q)         :: fq
    real(kind=dp) :: err, q, gsum
    integer :: i, iq

    err = 0.0_dp
    do iq = 1, qexp_points
      q = qexp_max*(iq - 1)/real(qexp_points - 1, dp)
      gsum = 0.0_dp
      do i = 1, size(terms)
        gsum = gsum + terms(i)%weight*exp(-(0.5_dp*terms(i)%range*q)**2)
      end do
      err = max(err, abs(gsum - fq(q)))
    end do
  end function expansion_q_error

  function dipole_gauss_terms(tol) result(expansion)
    !-----------------------------------------------------------------------------
    ! Gaussian expansion of the dipole form factor
    !   G_D(q) = 1/(1 + q^2/beta_q)^2 ,  beta_q = beta_dipole/hbarc^2 [fm^-2],
    ! expanded by Gauss-Laguerre quadrature with weight t e^{-t} (alpha = 1).
    ! The expansion size grows until the deviation from G_D on [0, qexp_max]
    ! is below tol (default: machine accuracy).
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in), optional :: tol
    type(gaussian_expansion) :: expansion
    real(kind=dp) :: tol_, beta_q, err, err_prev
    integer :: n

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
      if (n == n_laguerre_max) error stop "dipole_gauss_terms: expansion did not converge"
    end do
    expansion%normalized = .true.
  end function dipole_gauss_terms

  pure function dipole_q(q)
    ! Dipole form factor in fm^-1: G_D(q) = 1/(1 + q^2/beta_q)^2.
    real(kind=dp), intent(in) :: q
    real(kind=dp) :: dipole_q
    real(kind=dp), parameter :: beta_q = beta_dipole/hbarc**2  ! fm^-2

    dipole_q = 1.0_dp/(1.0_dp + q**2/beta_q)**2
  end function dipole_q

  function galster_gauss_terms(tol) result(expansion)
    !-----------------------------------------------------------------------------
    ! Gaussian expansion of the generalized Galster neutron form factor (fm^-1):
    !
    !   G_n(q) = (A_g/B_g) q^2 / [ (q^2 + gal_alpha) (1 + q^2/gal_beta)^2 ]
    !
    ! (with gal_alpha = 4 m_n^2/(B_g hbarc^2) from 1 + B_g tau = (q^2+gal_alpha)
    ! /gal_alpha). Partial fractions in q^2, each term expanded by Gauss-Laguerre
    ! quadrature; the expansion grows until the deviation from G_n on
    ! [0, qexp_max] is below tol (default: machine accuracy).
    ! The neutron kernel integrates to zero: no per-term normalization.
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
      if (n == n_laguerre_max) error stop "galster_gauss_terms: expansion did not converge"
    end do
    expansion%normalized = .false.
  end function galster_gauss_terms

  pure function galster_q(q)
    ! Generalized Galster neutron form factor in fm^-1 (G_n(0) = 0).
    real(kind=dp), intent(in) :: q
    real(kind=dp) :: galster_q

    galster_q = (A_g/B_g)*q**2/((q**2 + gal_alpha)*(1.0_dp + q**2/gal_beta)**2)
  end function galster_q

  function single_gaussian_terms(r0) result(expansion)
    ! A single normalized Gaussian of width r0 [fm].
    real(kind=dp), intent(in) :: r0
    type(gaussian_expansion) :: expansion

    allocate (expansion%term(1))
    expansion%term(1)%weight = 1.0_dp
    expansion%term(1)%range = r0
    expansion%normalized = .true.
  end function single_gaussian_terms

  function gaussian_difference_terms(rplus, rminus) result(expansion)
    ! Difference of two normalized Gaussians, +G(r+) - G(r-): the two-Gaussian
    ! neutron form factor (Chandra et al., PRC 13, 1976, 245). The minus sign
    ! is carried by the weight; no subtraction machinery in the folding.
    real(kind=dp), intent(in) :: rplus, rminus
    type(gaussian_expansion) :: expansion

    allocate (expansion%term(2))
    expansion%term(1)%weight = 1.0_dp
    expansion%term(1)%range = rplus
    expansion%term(2)%weight = -1.0_dp
    expansion%term(2)%range = rminus
    expansion%normalized = .true.
  end function gaussian_difference_terms

  subroutine append_terms(terms, piece, nterm)
    ! Append piece to the growing term list terms (nterm tracks its size).
    type(gaussian_term), allocatable, intent(inout) :: terms(:)
    type(gaussian_term), intent(in) :: piece(:)
    integer, intent(inout) :: nterm
    type(gaussian_term), allocatable :: tmp(:)

    if (.not. allocated(terms)) allocate (terms(0))
    allocate (tmp(nterm + size(piece)))
    tmp(1:nterm) = terms
    tmp(nterm + 1:) = piece
    call move_alloc(tmp, terms)
    nterm = nterm + size(piece)
  end subroutine append_terms

  !==============================================================================
  pure function gaussian(r1, r2, r0) result(G)
    !-----------------------------------------------------------------------------
    ! 1D normalized Gaussian kernel, G = exp[-((r1-r2)/r0)^2] / (r0 sqrt(pi)).
    ! The width r0 depends on the Skyrme/input nucleon size and is therefore a
    ! run-time argument, not a hard-coded parameter.
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in) :: r1, r2, r0
    real(kind=dp) :: G

    G = exp(-((r1 - r2)/r0)**2)/(r0*sqrt(pi_ff))
  end function gaussian

  !==============================================================================
  pure function dipole(r1, r2) result(D)
    !-----------------------------------------------------------------------------
    ! Transverse marginal of rho_D(r) = m^3/(8 pi) exp(-m r):
    !
    !     K_D(x) = m/4 * (1 + m|x|) * exp(-m|x|),     int dx K_D = 1
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in) :: r1, r2
    real(kind=dp) :: D, x

    x = abs(r1 - r2)
    D = mass_dipole/4.0_dp*(1.0_dp + mass_dipole*x)*exp(-mass_dipole*x)
  end function dipole

  !==============================================================================
  pure function galster(r1, r2) result(G)
    !-----------------------------------------------------------------------------
    ! Transverse marginal of the generalized Galster neutron density:
    !
    !   K_n(x) = (A/B) [ C/(2 m_a) e^{-m_a|x|} - C/(2 m_b) e^{-m_b|x|}
    !                  + E/(4 m_b^3) (1 + m_b|x|) e^{-m_b|x|} ]
    !
    ! Its integral over x vanishes (G_E^n(0) = 0): do NOT normalize.
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in) :: r1, r2
    real(kind=dp) :: G, x

    x = abs(r1 - r2)
    G = gal_t1*exp(-gal_ma*x)                                  &
      &- gal_t2*exp(-gal_mb*x)                                  &
      &+ gal_t3*(1.0_dp + gal_mb*x)*exp(-gal_mb*x)
  end function galster

  !==============================================================================
  pure function fw(r1, r2, nucleon) result(K)
    !-----------------------------------------------------------------------------
    ! Transverse marginal of the Friedrich-Walcher density for nucleon =
    ! fw_proton or fw_neutron. Returns 0 for any other value.
    !
    !   K(x) = sum_{i=1,2} a_i0 k_i/4 (1 + k_i|x|) e^{-k_i|x|}
    !        + 2 a s/sqrt(2 pi) e^{-s^2 x^2/2}
    !          * [ (s^2 + b^2 - s^4 x^2) cos(b x) - 2 s^2 b x sin(b x) ]
    !
    ! The bump term is the 1D Fourier transform of a_b Q^2 [G(Q-Qb)+G(Q+Qb)].
    !-----------------------------------------------------------------------------
    real(kind=dp), intent(in) :: r1, r2
    integer, intent(in)       :: nucleon
    real(kind=dp) :: K, x, dip, bump

    if (nucleon < 1 .or. nucleon > 2) then
      K = 0.0_dp
      return
    end if

    x = abs(r1 - r2)

    dip = fw_a10(nucleon)*fw_k1(nucleon)/4.0_dp                          &
        &   *(1.0_dp + fw_k1(nucleon)*x)*exp(-fw_k1(nucleon)*x)       &
        &   + fw_a20(nucleon)*fw_k2(nucleon)/4.0_dp                      &
        &   *(1.0_dp + fw_k2(nucleon)*x)*exp(-fw_k2(nucleon)*x)

    bump = 2.0_dp*fw_amp(nucleon)*fw_s(nucleon)/sqrt(2.0_dp*pi_ff)       &
        &   *exp(-0.5_dp*(fw_s(nucleon)*x)**2)                          &
        &   *((fw_s(nucleon)**2 + fw_b(nucleon)**2                    &
        &         - fw_s(nucleon)**4*x**2)*cos(fw_b(nucleon)*x)        &
        &      - 2.0_dp*fw_s(nucleon)**2*fw_b(nucleon)*x                 &
        &        *sin(fw_b(nucleon)*x))

    K = dip + bump
  end function fw

  !==============================================================================
  ! 1D folding-matrix builders. Each constructs an m x m matrix from the
  ! corresponding kernel, adding reflection-symmetry and periodic-image
  ! contributions, and (except gamma_1D and the neutron kernels) normalizing
  ! the central column to compensate for mesh discretization.
  !==============================================================================

  subroutine gauss_1D(G, mesh, m, dx, r0, p, normalize)
    ! Constructs a 1D folding matrix with a Gaussian of width r0 and
    ! reflection symmetry sign p. Normalized so that sum_j G(i,j)*dx = 1,
    ! unless normalize is present and false.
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
    do i = 1, m
      do j = 1, m
        G(i, j) = G(i, j) + gaussian(mesh(i) - (1 + p)*m*dx, mesh(j), r0)        &
        &      + gaussian((1 - 2*p)*mesh(i) + (1 + p)*m*dx, mesh(j), r0)
      end do
    end do
#endif
    ind = m/2 + 1
    if (do_norm) G(:, :) = G(:, :)/(sum(G(:, ind)*dx))
  end subroutine gauss_1D

  subroutine dipole_1D(D, mesh, m, dx, p)
    ! Constructs a 1D folding matrix with the dipole kernel.
    ! Normalized so that sum_j D(i,j)*dx = 1.
    real(kind=dp)             :: D(m, m)
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: dx, mesh(m)
    integer :: i, j, ind

    do i = 1, m
      do j = 1, m
        D(i, j) = dipole(mesh(i), mesh(j))
      end do
    end do
    do i = 1, m
      do j = 1, m
        D(i, j) = D(i, j) + p*dipole(-mesh(i), mesh(j))
      end do
    end do
#if(USE_Periodic==1)
    do i = 1, m
      do j = 1, m
        D(i, j) = D(i, j) &
        & + dipole(mesh(i) - (1 + p)*m*dx, mesh(j)) &
        & + dipole((1 - 2*p)*mesh(i) + (1 + p)*m*dx, mesh(j))
      end do
    end do
#endif
    ind = m/2 + 1
    D(:, :) = D(:, :)/sum(D(:, ind)*dx)
  end subroutine dipole_1D

  subroutine galster_1D(G, mesh, m, dx, p)
    ! Constructs a 1D folding matrix with the Galster (neutron) kernel.
    ! NOT normalized: the neutron kernel integrates to zero.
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
        G(i, j) = G(i, j) &
            & + galster(mesh(i) - (1 + p)*m*dx, mesh(j)) &
            & + galster((1 - 2*p)*mesh(i) + (1 + p)*m*dx, mesh(j))
      end do
    end do
#endif
  end subroutine galster_1D

  subroutine fw_1D(Fmat, mesh, m, dx, p, nucleon)
    ! Constructs a 1D folding matrix with the Friedrich-Walcher kernel.
    ! Proton: normalized. Neutron: NOT normalized (integral is zero).
    integer, intent(in)       :: m, p, nucleon
    real(kind=dp), intent(in) :: dx, mesh(m)
    real(kind=dp), intent(out):: Fmat(m, m)
    integer :: i, j, ind
    real(kind=dp) :: fw_integral

    do i = 1, m
      do j = 1, m
        Fmat(i, j) = fw(mesh(i), mesh(j), nucleon)
      end do
    end do
    do i = 1, m
      do j = 1, m
        Fmat(i, j) = Fmat(i, j) + p*fw(-mesh(i), mesh(j), nucleon)
      end do
    end do
#if(USE_Periodic==1)
    do i = 1, m
      do j = 1, m
        Fmat(i, j) = Fmat(i, j) &
                     + fw(mesh(i) - (1 + p)*m*dx, mesh(j), nucleon) &
                     + fw((1 - 2*p)*mesh(i) + (1 + p)*m*dx, mesh(j), nucleon)
      end do
    end do
#endif
    ind = m/2 + 1
    fw_integral = sum(Fmat(:, ind))*dx
    if (nucleon == fw_proton) then
      if (abs(fw_integral) < 1.0e-12_dp) then
        error stop "FW proton: central-column integral is zero"
      end if
      Fmat(:, :) = Fmat(:, :)/fw_integral
    end if
    ! Neutron: do NOT normalize (physical integral is zero).
  end subroutine fw_1D

  pure function gamma_function(r1, r2, r0, n, L) result(G)
    ! 1D Gamma function: exp[-(pi*r0/L*(n+1/2))^2] * cos(2*pi/L*(n+1/2)*(r1-r2))
    real(kind=dp), intent(in) :: r1, r2, r0, L
    integer, intent(in)       :: n
    real(kind=dp)             :: exponent, cos_arg, G

    exponent = pi_ff*r0/L*(n + 1.0_dp/2.0_dp)
    cos_arg = 2.0_dp*pi_ff/L*(n + 1.0_dp/2.0_dp)*(r1 - r2)
    G = exp(-exponent**2)*cos(cos_arg)
  end function gamma_function

  subroutine gamma_1D(G, mesh, m, dx, r0, p)
    ! Constructs a 1D folding matrix with the Gamma (exact interpolation) kernel.
    ! NOT normalized (unlike gauss_1D).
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
    do i = 1, m
      do j = 1, m
        do n = 0, N_total - 1
          G(i, j) = G(i, j) + gamma_function(mesh(i) - (1 + p)*m*dx, mesh(j), r0, n, L)*2_dp/L &
          &      + gamma_function((1 - 2*p)*mesh(i) + (1 + p)*m*dx, mesh(j), r0, n, L)*2_dp/L
        end do
      end do
    end do
#endif
  end subroutine gamma_1D

end module form_factors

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
module gaussian_expansions
  !==============================================================================
  ! Infrastructure for representing radial kernels as expansions of Gaussians
  !  such that they become separable in x/y/z.
  !
  ! We store a form factor G(q) - function of transverse momentum q -
  ! stored as a list of (weight, range) Gaussian terms,
  !
  !     G(q) = sum_i weight_i exp[-(q range_i / 2)^2]   (q in fm^-1),
  !
  ! whose 1D folding kernels are normalized Gaussians of width range_i.
  ! These expansions are not fitted - they are built by deterministic
  ! Gauss-Laguerre quadrature in q-space.
  !
  ! Note that
  !    exp[-(q r0/2)]^2                       in q-space
  ! corresponds to
  !    exp[-(r/r0)^2] (r0 \sqrt{\pi})^{-1}    in position space
  !
  ! Together with the fact that folding with Gaussian form factors can be
  !  done analytically on a Lagrange mesh, this means that only the error
  !  we make is the truncation of the expansion above.
  !
  ! All distances are in fm; all momenta in fm^-1.
  !==============================================================================
  use compilation, only: dp

  implicit none
  private

  public :: gaussian_term, gaussian_expansion, mesh_axis
  public :: single_gaussian_terms, gaussian_difference_terms
  public :: gauss_laguerre, laguerre_terms, expansion_q_error
  public :: append_terms, n_laguerre_max, qexp_max

  !------------------------------------------------------------------------------
  ! Gaussian expansion of a kernel: weights and ranges
  !------------------------------------------------------------------------------
  type :: gaussian_term
    real(kind=dp) :: weight ! coefficient of this Gaussian (dimensionless)
    real(kind=dp) :: range  ! width r0 [fm]
                            ! of the 1D kernel exp[-(r/r0)^2]/(r0 sqrt(pi))
  end type gaussian_term

  ! A collection of gaussian terms
  type :: gaussian_expansion
    logical :: normalized = .true. ! normalize each term's 1D folding matrix
                                   ! This is a legacy option for reproducing
                                   !  the non-exact folding used for BSkG1-5
    type(gaussian_term), allocatable :: term(:)
  end type gaussian_expansion

  !------------------------------------------------------------------------------
  ! Highest momentum at which the Gaussian expansions are required to
  ! reproduce the form factor. The folding mesh only probes q up to pi/dx
  ! (~4 fm^-1 for the default dx = 0.8 fm), so 10 fm^-1 is comfortably above
  ! everything the folding can resolve.
  !------------------------------------------------------------------------------
  real(kind=dp), parameter :: qexp_max = 10.0_dp                ! fm^-1
  integer, parameter :: qexp_points = 2001                      ! quadrature check grid
  integer, parameter :: n_laguerre_max = 256                    ! expansion-size safeguard

  abstract interface
    real(kind=dp) pure function formfactor_q(q)
      import :: dp
      real(kind=dp), intent(in) :: q
    end function formfactor_q
  end interface

  !------------------------------------------------------------------------------
  ! Description of one mesh axis, handed to the folding routines: coordinates
  ! and spacing, plus the reduction factor and reflection sign of the density
  ! block. The reflection sign handed to the 1D matrix builders is s*redu
  ! (see folding.f90); full axes have redu = 0.
  !
  ! Note: this abstraction serves here only to make the signatures of the
  !       functions more transparent. Perhaps this is an idea that can be
  !       propagated to the rest of the code.
  !------------------------------------------------------------------------------
  type :: mesh_axis
    real(kind=dp), allocatable :: mesh(:) ! coordinates of the mesh points [fm]
    real(kind=dp) :: dx                   ! mesh spacing [fm]
    integer       :: redu                 ! mesh reduction factor (0 on full axes)
    integer       :: s                    ! reflection sign of the density block
  end type mesh_axis

contains

  !==============================================================================
  ! Gauss-Laguerre quadrature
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

    gamma_fact = exp(log_gamma(real(n, dp) + alpha + 1.0_dp) - log_gamma(real(n + 1, dp)))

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
    ! and its derivative pp = dL_n^(alpha)/dz, all from one pass of the
    ! three-term recurrence; pp from its differentiated form, so no division
    ! by z (which is 0 at the first call from gauss_laguerre).
    integer, intent(in)       :: n
    real(kind=dp), intent(in) :: alpha, z
    real(kind=dp), intent(out):: p1, p2, p3, pp
    real(kind=dp) :: d1, d2, d3
    integer :: j

    p1 = 1.0_dp
    p2 = 0.0_dp
    p3 = 0.0_dp
    d1 = 0.0_dp
    d2 = 0.0_dp
    d3 = 0.0_dp
    do j = 1, n
      p3 = p2
      d3 = d2
      p2 = p1
      d2 = d1
      p1 = ((2.0_dp*j - 1.0_dp + alpha - z)*p2 - (j - 1.0_dp + alpha)*p3)/j
      d1 = (-p2 + (2.0_dp*j - 1.0_dp + alpha - z)*d2 - (j - 1.0_dp + alpha)*d3)/j
    end do
    pp = d1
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
  ! Generic expansion builders
  !==============================================================================

  function laguerre_terms(n, alpha, scale, prefac) result(terms)
    !-----------------------------------------------------------------------------
    ! The n-term Gauss-Laguerre expansion of
    !
    !   prefac / (1 + scale*q^2)^(alpha+1)  =  prefac/Gamma(alpha+1)
    !       * int_0^infty t^alpha exp(-t) exp(-q^2 t/scale) dt
    !       ~= sum_i weight_i exp(-alpha_i q^2)
    !
    ! as a list of Gaussian terms with alpha_i = t_i/scale, i.e. 1D kernel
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
    norm = prefac/exp(log_gamma(alpha + 1.0_dp))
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

end module gaussian_expansions

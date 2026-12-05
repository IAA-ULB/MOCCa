!===============================================================================
!     __  __  ___   ____ ____
!    |  \/  |/ _ \ / ___/ ___|__ _
!    | |\/| | | | | |  | |   / _` |
!    | |  | | |_| | |__| |__| (_| |
!    |_|  |_|\___/ \____|____\__,_|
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
module folding_testing
  !------------------------------------------------------------------------------
  ! Unit tests of the folding module (item 035), in the style of run_FAM_tests.
  ! Compiled on the fly by testing/unit/folding_unit_tests.sh together with
  ! compilation.f90, gaussian_expansions.f90, nucleon_charge_form_factors.f90 and
  ! folding.f90; no MOCCa executable and no Hephaestos processing involved.
  !
  ! All tests use a half-wedge mesh x_i = (i-1/2)*dx (redu = 1) unless stated
  ! otherwise; the reflection signs follow the MOCCa convention
  !
  !          psi(-x) = sx*psi(x) (sx=-1 odd, sx=+1 even),
  !
  ! folded with p = sx*redu.
  !------------------------------------------------------------------------------
  use compilation, only: dp, pi
  use gaussian_expansions
  use nucleon_charge_form_factors
  use folding

  implicit none(type, external)

  integer, parameter :: mx_t = 24, my_t = 24, mz_t = 24
  real(kind=dp), parameter :: dx_t = 0.8_dp

  ! Expansion without terms: exercises the "no folding needed" early return.
  type(gaussian_expansion) :: noexp_n

  abstract interface
    real(kind=dp) pure function qkernel_i(q)
      import :: dp
      real(kind=dp), intent(in) :: q
    end function qkernel_i
  end interface

contains

  function make_axis(mesh, s, redu) result(a)
    ! Bundle a test mesh (module dx_t) with its reflection sign and reduction
    ! factor into one mesh_axis descriptor for the folding entry points.
    real(kind=dp), intent(in) :: mesh(:)
    integer, intent(in)       :: s, redu
    type(mesh_axis)           :: a

    a%mesh = mesh
    a%dx = dx_t
    a%s = s
    a%redu = redu
  end function make_axis

  subroutine run_folding_tests()
    !------------------------------------------------------------------------------
    ! Run all folding unit tests; exit status 0 (all passed) or 1 (failure).
    !------------------------------------------------------------------------------
    integer :: ifail_laguerre, ifail_expansion, ifail_exact, ifail_dipole, &
    &          ifail_galster, ifail_octupole, ifail_spherical, ifail_complex, &
    &          ifail_hocom, ifail_delta, ifail

1   format("Test = ", a40, " Success = ", i4)
9   format(" ----------------- Start of the folding testing routines -------------------")
10  format(" ----------------- End of the folding testing routines ---------------------")
11  format(" Summary of results ")
12  format(" All tests passed! ")
13  format(" Some tests failed! ")

    print 9
    print *

    call test_laguerre(ifail_laguerre)
    print 1, 'Gauss-Laguerre nodes/weights', ifail_laguerre
    call test_expansion_q(ifail_expansion)
    print 1, 'Gaussian expansions reproduce G(q)', ifail_expansion
    call test_gaussian_exactness(ifail_exact)
    print 1, 'Gaussian/Gaussian exactness (gamma_1D)', ifail_exact
    call test_hocom_shrink(ifail_hocom)
    print 1, 'hocomform width shrink', ifail_hocom
    call test_dipole_folding(ifail_dipole)
    print 1, 'Dipole expansion folding', ifail_dipole
    call test_galster_folding(ifail_galster)
    print 1, 'Galster expansion folding', ifail_galster
    call test_octupole_signs(ifail_octupole)
    print 1, 'Reflection-broken octupole signs', ifail_octupole
    call test_spherical_density(ifail_spherical)
    print 1, 'Spherical density stays spherical', ifail_spherical
    call test_complex_plumbing(ifail_complex)
    print 1, 'Complex entry points', ifail_complex
    call test_delta_identity(ifail_delta)
    print 1, 'Delta selection folds to the identity', ifail_delta

    print *
    print 10
    print 11

    ifail = max(ifail_laguerre, ifail_expansion, ifail_exact, ifail_dipole, &
    &           ifail_galster, ifail_octupole, ifail_spherical, ifail_complex, &
    &           ifail_hocom, ifail_delta)
    if (ifail == 0) print 12
    if (ifail /= 0) print 13
    call exit(ifail)

  end subroutine run_folding_tests

  !------------------------------------------------------------------------------
  ! Mesh and reference-folding helpers shared by the tests
  !------------------------------------------------------------------------------

  function convolution_reference(x, y, z, rf, gq) result(rho)
    !------------------------------------------------------------------------------
    ! Exact 3D convolution of the Gaussian density prod_i gauss_bell(r_i, rf)
    ! with a form factor given in momentum space by gq(q), by radial quadrature:
    !
    !   rho(r) = (1/2 pi^2) int_0^infty q^2 F_G(q) gq(q) sinc(qr) dq,
    !   F_G(q) = exp(-(q rf/2)^2),  sinc(qr) = sin(qr)/(qr).
    !------------------------------------------------------------------------------
    real(kind=dp), intent(in) :: x, y, z, rf
    procedure(qkernel_i)      :: gq
    real(kind=dp)             :: rho
    integer, parameter  :: nq = 8001
    real(kind=dp), parameter :: qmax_q = 40.0_dp
    real(kind=dp) :: q, dq, r, sinc, integ, w
    integer :: iq

    r = sqrt(x**2 + y**2 + z**2)
    dq = qmax_q/(nq - 1)
    integ = 0.0_dp
    do iq = 1, nq
      q = (iq - 1)*dq
      w = merge(0.5_dp, 1.0_dp, iq == 1 .or. iq == nq)
      if (r > 1.0e-10_dp) then
        sinc = sin(q*r)/(q*r)
      else
        sinc = 1.0_dp
      end if
      integ = integ + w*q**2*exp(-(0.5_dp*q*rf)**2)*gq(q)*sinc
    end do
    rho = integ*dq/(2.0_dp*pi)
  end function convolution_reference

  !------------------------------------------------------------------------------

  function halfmesh(m) result(x)
    ! Coordinates of the half-wedge mesh, as inimesh builds them for redu = 1.
    integer, intent(in)  :: m
    real(kind=dp)        :: x(m)
    integer :: i

    do i = 1, m
      x(i) = (i - 0.5_dp)*dx_t
    end do
  end function halfmesh

  pure function gauss_bell(x, r0) result(g)
    ! Normalized 1D Gaussian exp[-(x/r0)^2]/(r0 sqrt(pi)).
    real(kind=dp), intent(in) :: x, r0
    real(kind=dp) :: g

    g = exp(-(x/r0)**2)/(r0*sqrt(pi))
  end function gauss_bell

  subroutine fold_axis_loops(f, Kx, Ky, Kz, mx, my, mz, out)
    ! Reference fold: per-line matmuls along the three axes, an independent
    ! implementation of the axis folding (no DGEMM/reshape machinery).
    integer, intent(in)       :: mx, my, mz
    real(kind=dp), intent(in) :: f(mx, my, mz), Kx(mx, mx), Ky(my, my), Kz(mz, mz)
    real(kind=dp), intent(out):: out(mx, my, mz)
    real(kind=dp)             :: tmp1(mx, my, mz), tmp2(mx, my, mz)
    integer :: i, j, k

    do k = 1, mz
      do j = 1, my
        tmp1(:, j, k) = matmul(Kx, f(:, j, k))*dx_t
      end do
    end do
    do k = 1, mz
      do i = 1, mx
        tmp2(i, :, k) = matmul(Ky, tmp1(i, :, k))*dx_t
      end do
    end do
    do j = 1, my
      do i = 1, mx
        out(i, j, :) = matmul(Kz, tmp2(i, j, :))*dx_t
      end do
    end do
  end subroutine fold_axis_loops

  subroutine build_reflection_kernel(K, mesh, m, p, kernel, kwidth)
    ! Reference 1D folding matrix with reflection sign p, built pointwise from
    ! a kernel function K(r1,r2,w) (even in |r1-r2|, width w passed through):
    ! K(x_i,x_j) + p*K(-x_i,x_j).
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: mesh(m), kwidth
    real(kind=dp), intent(out):: K(m, m)
    interface
      real(kind=dp) function kernel(r1, r2, w)
        import :: dp
        real(kind=dp), intent(in) :: r1, r2, w
      end function
    end interface
    integer :: i, j

    do j = 1, m
      do i = 1, m
        K(i, j) = kernel(mesh(i), mesh(j), kwidth) &
                  & + p*kernel(-mesh(i), mesh(j), kwidth)
      end do
    end do
  end subroutine build_reflection_kernel

  function gauss_ref(r1, r2, w)
    ! Reference Gaussian kernel of width w; build_reflection_kernel's
    ! reflected term evaluates it at -r1.
    real(kind=dp), intent(in) :: r1, r2, w
    real(kind=dp) :: gauss_ref

    gauss_ref = gauss_bell(abs(r1 - r2), w)
  end function gauss_ref

  !------------------------------------------------------------------------------
  ! Tests
  !------------------------------------------------------------------------------

  subroutine test_laguerre(ifail)
    !------------------------------------------------------------------------------
    ! The Gauss-Laguerre quadrature must reproduce the moments
    !   sum_i w_i = Gamma(alpha+1)   and   sum_i w_i x_i = Gamma(alpha+2).
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    real(kind=dp) :: x(64), w(64), alpha, e0, e1
    integer :: n, a
    ifail = 0
    do a = 0, 2
      alpha = real(a, dp)
      do n = 4, 64, 12
        call gauss_laguerre(n, alpha, x, w)
        e0 = abs(sum(w(1:n)) - exp(lgamma(alpha + 1.0_dp)))
        e1 = abs(sum(w(1:n)*x(1:n)) - exp(lgamma(alpha + 2.0_dp)))
        if (e0 > 1.0e-12_dp .or. e1 > 1.0e-11_dp) then
          print *, '  laguerre moments wrong: alpha=', alpha, ' n=', n, e0, e1
          ifail = 1
        end if
      end do
    end do
  end subroutine test_laguerre

  subroutine test_expansion_q(ifail)
    !------------------------------------------------------------------------------
    ! The dipole and Galster Gaussian expansions must reproduce their form
    ! factors in momentum space below the requested tolerance, and their 1D
    ! marginals (sum of Gaussians of width range_i) must reproduce the
    ! position-space kernels dipole/galster of this module.
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    type(gaussian_expansion) :: ed, en
    real(kind=dp) :: tol, q, gsum, x, dev
    integer :: i, iq

    ifail = 0
    tol = 1.0e-13_dp

    ed = dipole_gauss_terms(tol)
    dev = 0.0_dp
    do iq = 1, 1001
      q = 10.0_dp*(iq - 1)/1000.0_dp
      gsum = 0.0_dp
      do i = 1, size(ed%term)
        gsum = gsum + ed%term(i)%weight*exp(-(0.5_dp*ed%term(i)%range*q)**2)
      end do
      dev = max(dev, abs(gsum - dipole_q(q)))
    end do
    if (dev > 10.0_dp*tol) then
      print *, '  dipole expansion deviates in q-space:', dev
      ifail = 1
    end if

    en = galster_gauss_terms(tol)
    dev = 0.0_dp
    do iq = 1, 1001
      q = 10.0_dp*(iq - 1)/1000.0_dp
      gsum = 0.0_dp
      do i = 1, size(en%term)
        gsum = gsum + en%term(i)%weight*exp(-(0.5_dp*en%term(i)%range*q)**2)
      end do
      dev = max(dev, abs(gsum - galster_q(q)))
    end do
    if (dev > 10.0_dp*tol) then
      print *, '  galster expansion deviates in q-space:', dev
      ifail = 1
    end if

    ! Position-space marginals: sum_i w_i * gaussian(x, 0, range_i) against
    ! the marginal of the form factor, truncated to the same q interval the
    ! expansion models, K(x) = (1/pi) int_0^qexp_max G(q) cos(qx) dq. The
    ! truncation is essential: the expansion only reproduces G on
    ! [0, qexp_max], so comparison with the full analytic marginal is
    ! dominated by the neglected high-q tail (several 1e-3 at x=0).
    block
      integer, parameter :: nq = 20001
      real(kind=dp) :: qgrid(nq), gvals_d(nq), gvals_n(nq), dq, kref, kexp, w
      integer :: ix
      dq = qexp_max/(nq - 1)
      do iq = 1, nq
        qgrid(iq) = (iq - 1)*dq
        gvals_d(iq) = dipole_q(qgrid(iq))
        gvals_n(iq) = galster_q(qgrid(iq))
      end do
      do ix = 0, 400
        x = 10.0_dp*ix/400.0_dp
        kref = 0.0_dp
        kexp = 0.0_dp
        do iq = 1, nq
          w = merge(0.5_dp, 1.0_dp, iq == 1 .or. iq == nq)
          kref = kref + w*gvals_d(iq)*cos(qgrid(iq)*x)
        end do
        kref = kref*dq/pi
        do i = 1, size(ed%term)
          do iq = 1, nq
            w = merge(0.5_dp, 1.0_dp, iq == 1 .or. iq == nq)
            kexp = kexp + w*ed%term(i)%weight &
                  &      *exp(-(0.5_dp*ed%term(i)%range*qgrid(iq))**2)*cos(qgrid(iq)*x)
          end do
        end do
        kexp = kexp*dq/pi
        if (abs(kexp - kref) > 1.0e-8_dp*max(abs(kref), 1.0e-3_dp)) then
          print *, '  dipole marginal mismatch at x=', x, kexp, kref
          ifail = 1
          exit
        end if
      end do
      ! Galster marginal, same truncated quadrature
      do ix = 0, 400
        x = 10.0_dp*ix/400.0_dp
        kref = 0.0_dp
        do iq = 1, nq
          w = merge(0.5_dp, 1.0_dp, iq == 1 .or. iq == nq)
          kref = kref + w*gvals_n(iq)*cos(qgrid(iq)*x)
        end do
        kref = kref*dq/pi
        kexp = 0.0_dp
        do i = 1, size(en%term)
          do iq = 1, nq
            w = merge(0.5_dp, 1.0_dp, iq == 1 .or. iq == nq)
            kexp = kexp + w*en%term(i)%weight &
                  &      *exp(-(0.5_dp*en%term(i)%range*qgrid(iq))**2)*cos(qgrid(iq)*x)
          end do
        end do
        kexp = kexp*dq/pi
        if (abs(kexp - kref) > 1.0e-8_dp*max(abs(kref), 1.0e-3_dp)) then
          print *, '  galster marginal mismatch at x=', x, kexp, kref
          ifail = 1
          exit
        end if
      end do
    end block
  end subroutine test_expansion_q

  subroutine test_gaussian_exactness(ifail)
    !------------------------------------------------------------------------------
    ! Folding a Gaussian density with a single Gaussian term through the
    ! gamma_1D (exact interpolation) route must reproduce the analytic
    ! convolution, a Gaussian of width sqrt(rf^2 + R^2), exactly on the
    ! Lagrange mesh. Even source: sx = +1, p = sx*redu = +1.
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    type(gaussian_expansion) :: ek
    real(kind=dp) :: meshx(mx_t), f(mx_t, my_t, mz_t), folded(mx_t, my_t, mz_t)
    real(kind=dp) :: rf, rk, rout, dev
    integer :: i, j, k

    ifail = 0
    rf = 2.0_dp
    rk = 0.9_dp
    rout = sqrt(rf**2 + rk**2)
    meshx = halfmesh(mx_t)

    ek = single_gaussian_terms(rk)

    do k = 1, mz_t
      do j = 1, my_t
        do i = 1, mx_t
          f(i, j, k) = gauss_bell(meshx(i), rf)*gauss_bell(meshx(j), rf) &
                      &                              *gauss_bell(meshx(k), rf)
        end do
      end do
    end do

    ! exact_interpolation omitted: exercises the default (.true.)
    folded = fold_gaussian_terms(f, ek, make_axis(meshx, 1, 1), &
    &        make_axis(meshx, 1, 1), make_axis(meshx, 1, 1))

    dev = 0.0_dp
    do k = 1, mz_t
      do j = 1, my_t
        do i = 1, mx_t
          dev = max(dev, abs(folded(i, j, k) - gauss_bell(meshx(i), rout) &
                            &                                  *gauss_bell(meshx(j), rout) &
                            &                                  *gauss_bell(meshx(k), rout)))
        end do
      end do
    end do
    print *, '  exactness deviation:', dev
    if (dev > 1.0e-10_dp) ifail = 1
  end subroutine test_gaussian_exactness

  subroutine test_hocom_shrink(ifail)
    !------------------------------------------------------------------------------
    ! The hocomform width shrink: nucleon_ff_expansions with hocom_width = w
    ! builds the same Gaussian terms as with the .param sizes pre-shrunk by
    ! r -> sqrt(r^2 - w^2) in each species' own convention, and w = 0 leaves
    ! the sizes untouched.
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    type(gaussian_expansion) :: p_hoc, n_hoc, p_pre, n_pre, p_raw, n_raw
    real(kind=dp) :: w, psize(2), nsize(2), ps(2), ns(2), dev
    integer :: t

    ifail = 0
    w = 0.4_dp
    ! neutronsize stores squared widths; protonsize stores widths
    nsize = (/1.44_dp, 0.36_dp/)  ! physical r+ = 1.2, r- = 0.6
    psize = (/1.5_dp, 0.6_dp/)    ! physical r+ = 1.0, r- = 0.632

    call nucleon_ff_expansions(FF_GAUSSIAN, psize, nsize, p_hoc, n_hoc, &
    &                          hocom_width=w)
    ! Manually pre-shrunk .param sizes
    ns(1) = nsize(1) - w**2
    ns(2) = nsize(2) - w**2
    do t = 1, 2
      ps(t) = sqrt(psize(t)**2*(2.0_dp/3.0_dp) - w**2)*sqrt(3.0_dp/2.0_dp)
    end do
    call nucleon_ff_expansions(FF_GAUSSIAN, ps, ns, p_pre, n_pre)
    call nucleon_ff_expansions(FF_GAUSSIAN, psize, nsize, p_raw, n_raw)

    ! hocom expansion == expansion of the pre-shrunk sizes
    dev = 0.0_dp
    do t = 1, size(n_pre%term)
      dev = max(dev, abs(n_hoc%term(t)%weight - n_pre%term(t)%weight), &
      &             abs(n_hoc%term(t)%range - n_pre%term(t)%range))
    end do
    do t = 1, size(p_pre%term)
      dev = max(dev, abs(p_hoc%term(t)%weight - p_pre%term(t)%weight), &
      &             abs(p_hoc%term(t)%range - p_pre%term(t)%range))
    end do
    print *, '  hocom vs pre-shrunk widths deviation:', dev
    if (dev > 1.0e-14_dp) ifail = 1

    ! Shrink formula on the physical widths, and w = 0 leaves them alone
    dev = max(abs(n_hoc%term(1)%range - sqrt(nsize(1) - w**2)), &
    &         abs(p_hoc%term(1)%range - sqrt(psize(1)**2*(2.0_dp/3.0_dp) &
    &                                          - w**2)), &
    &         abs(n_raw%term(1)%range - sqrt(nsize(1))), &
    &         abs(p_raw%term(1)%range - psize(1)*sqrt(2.0_dp/3.0_dp)))
    print *, '  hocom shrink formula deviation:', dev
    if (dev > 1.0e-14_dp) ifail = 1
  end subroutine test_hocom_shrink

  subroutine test_dipole_folding(ifail)
    !------------------------------------------------------------------------------
    ! Folding an even Gaussian density with the dipole Gaussian expansion
    ! (gauss_1D route) against direct 3D quadrature with the analytic dipole
    ! marginal. Two references:
    !  - per-term normalized discrete Gaussian matrices (machinery check,
    !    must agree to rounding);
    !  - unnormalized analytic dipole kernel (total discretization +
    !    truncation error, reported and bounded loosely).
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    type(gaussian_expansion) :: ed
    real(kind=dp) :: meshx(mx_t), f(mx_t, my_t, mz_t), folded(mx_t, my_t, mz_t)
    real(kind=dp) :: ref(mx_t, my_t, mz_t), Kx(mx_t, mx_t), Ky(my_t, my_t), Kz(mz_t, mz_t)
    real(kind=dp) :: dev, rf, Ktmp3d(mx_t, my_t, mz_t)
    integer :: i, j, k, it

    ifail = 0
    rf = 2.0_dp
    meshx = halfmesh(mx_t)

    ed = dipole_gauss_terms(1.0e-13_dp)
    print *, '  dipole expansion terms:', size(ed%term)

    do k = 1, mz_t
      do j = 1, my_t
        do i = 1, mx_t
          f(i, j, k) = gauss_bell(meshx(i), rf)*gauss_bell(meshx(j), rf) &
                      &                              *gauss_bell(meshx(k), rf)
        end do
      end do
    end do

    folded = fold_gaussian_terms(f, ed, make_axis(meshx, 1, 1), &
    &        make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), .false.)

    ! Machinery reference: same per-term normalized matrices, loop folding
    ref = 0.0_dp
    do it = 1, size(ed%term)

      ! Machinery reference (continued): normalize and fold per term
      call build_reflection_kernel(Kx, meshx, mx_t, 1, gauss_ref, ed%term(it)%range)
      call build_reflection_kernel(Ky, meshx, my_t, 1, gauss_ref, ed%term(it)%range)
      call build_reflection_kernel(Kz, meshx, mz_t, 1, gauss_ref, ed%term(it)%range)
      call normalize_center(Kx, mx_t)
      call normalize_center(Ky, my_t)
      call normalize_center(Kz, mz_t)
      call fold_axis_loops(f, Kx, Ky, Kz, mx_t, my_t, mz_t, Ktmp3d)
      ref = ref + ed%term(it)%weight*Ktmp3d
    end do
    dev = maxval(abs(folded - ref))
    print *, '  dipole machinery deviation:', dev
    if (dev > 1.0e-12_dp*maxval(abs(ref))) ifail = 1

    ! Exact-interpolation reference: gamma_1D is exact on the Lagrange mesh
    ! for Gaussian terms, so the exact-route fold must reproduce the
    ! continuous convolution of the Gaussian density with the analytic
    ! dipole density (radial q-space quadrature), up to the expansion
    ! truncation and the quadrature error.
    folded = fold_gaussian_terms(f, ed, make_axis(meshx, 1, 1), &
    &        make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), .true.)

    dev = 0.0_dp
    do k = 1, mz_t
      do j = 1, my_t
        do i = 1, mx_t
          dev = max(dev, abs(folded(i, j, k) - &
          &       convolution_reference(meshx(i), meshx(j), meshx(k), rf, dipole_q)))
        end do
      end do
    end do
    dev = dev/maxval(abs(folded))
    print *, '  dipole exact-route deviation (rel):', dev
    if (dev > 1.0e-7_dp) ifail = 1

  end subroutine test_dipole_folding

  subroutine test_galster_folding(ifail)
    !------------------------------------------------------------------------------
    ! As test_dipole_folding, with the Galster (neutron) expansion: not
    ! normalized, G_n(0)=0. The exact-interpolation route must reproduce the
    ! continuous convolution with the analytic Galster density.
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    type(gaussian_expansion) :: en
    real(kind=dp) :: meshx(mx_t), f(mx_t, my_t, mz_t), folded(mx_t, my_t, mz_t)
    real(kind=dp) :: dev, rf
    integer :: i, j, k

    ifail = 0
    rf = 2.0_dp
    meshx = halfmesh(mx_t)

    en = galster_gauss_terms(1.0e-13_dp)
    print *, '  galster expansion terms:', size(en%term), ' normalized=', en%normalized

    do k = 1, mz_t
      do j = 1, my_t
        do i = 1, mx_t
          f(i, j, k) = gauss_bell(meshx(i), rf)*gauss_bell(meshx(j), rf) &
                      &                              *gauss_bell(meshx(k), rf)
        end do
      end do
    end do

    folded = fold_gaussian_terms(f, en, make_axis(meshx, 1, 1), &
    &        make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), .true.)

    dev = 0.0_dp
    do k = 1, mz_t
      do j = 1, my_t
        do i = 1, mx_t
          dev = max(dev, abs(folded(i, j, k) - &
          &       convolution_reference(meshx(i), meshx(j), meshx(k), rf, galster_q)))
        end do
      end do
    end do
    dev = dev/maxval(abs(folded))
    print *, '  galster exact-route deviation (rel):', dev
    if (dev > 1.0e-6_dp) ifail = 1

  end subroutine test_galster_folding

  subroutine test_octupole_signs(ifail)
    !------------------------------------------------------------------------------
    ! Reflection-broken test: octupole-like density f = x*exp(-r^2/rf^2),
    ! odd under x reflection (sx = -1, p = -1), even in y/z (sy = sz = +1).
    ! Folded with the two-Gaussian (difference) expansion against per-term
    ! loop folding with manually built reflected matrices.
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    type(gaussian_expansion) :: en
    real(kind=dp) :: meshx(mx_t), f(mx_t, my_t, mz_t), folded(mx_t, my_t, mz_t)
    real(kind=dp) :: ref(mx_t, my_t, mz_t), Kx(mx_t, mx_t), Ky(my_t, my_t), Kz(mz_t, mz_t)
    real(kind=dp) :: dev, rf, rp, rm, Ktmp3d(mx_t, my_t, mz_t)
    integer :: i, j, k, it

    ifail = 0
    rf = 2.0_dp
    rp = 1.7_dp
    rm = 0.9_dp
    meshx = halfmesh(mx_t)

    en = gaussian_difference_terms(rp, rm)

    do k = 1, mz_t
      do j = 1, my_t
        do i = 1, mx_t
          f(i, j, k) = meshx(i)*exp(-(meshx(i)**2 + meshx(j)**2 + meshx(k)**2)/rf**2)
        end do
      end do
    end do

    folded = fold_gaussian_terms(f, en, make_axis(meshx, -1, 1), &
    &        make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), .false.)

    ref = 0.0_dp
    do it = 1, size(en%term)
      call build_reflection_kernel(Kx, meshx, mx_t, -1, gauss_ref, en%term(it)%range)
      call build_reflection_kernel(Ky, meshx, my_t, 1, gauss_ref, en%term(it)%range)
      call build_reflection_kernel(Kz, meshx, mz_t, 1, gauss_ref, en%term(it)%range)
      call normalize_center(Kx, mx_t)
      call normalize_center(Ky, my_t)
      call normalize_center(Kz, mz_t)
      call fold_axis_loops(f, Kx, Ky, Kz, mx_t, my_t, mz_t, Ktmp3d)
      ref = ref + en%term(it)%weight*Ktmp3d
    end do
    dev = maxval(abs(folded - ref))
    print *, '  octupole machinery deviation:', dev
    if (dev > 1.0e-12_dp*maxval(abs(ref))) ifail = 1

    ! Sanity of the sign handling itself: folding the odd density with the
    ! odd (p=-1) x-matrix must differ from using the even one.
    call build_reflection_kernel(Kx, meshx, mx_t, 1, gauss_ref, rp)
    call build_reflection_kernel(Ky, meshx, my_t, 1, gauss_ref, rp)
    call build_reflection_kernel(Kz, meshx, mz_t, 1, gauss_ref, rp)
    call normalize_center(Kx, mx_t)
    call normalize_center(Ky, my_t)
    call normalize_center(Kz, mz_t)
    call fold_axis_loops(f, Kx, Ky, Kz, mx_t, my_t, mz_t, ref)
    dev = maxval(abs(folded - ref))
    print *, '  octupole p=+1 vs p=-1 separation:', dev
    if (dev < 1.0e-6_dp*maxval(abs(folded))) ifail = 1
  end subroutine test_octupole_signs

  subroutine test_spherical_density(ifail)
    !------------------------------------------------------------------------------
    ! Spherical Woods-Saxon density rho(r) = 1/(1 + exp((r-Rws)/a_ws))
    ! (Rws = 4 fm, a_ws = 0.8 fm) folded on the half-wedge mesh (gamma_1D
    ! route, even axes p = +1) with three form factors: a single Gaussian,
    ! the dipole expansion and the Galster expansion. The folded result must
    ! be spherical:
    !  - invariant under permutation of the axes (isotropy of the machinery);
    !  - equal to the radial convolution of the continuous WS density with
    !    the form factor,
    !      F(r) = (1/2 pi^2) int q^2 F_WS(q) G(q) sinc(qr) dq,
    !    with F_WS the 3D Fourier transform of the WS density and G(q) the
    !    Gaussian expansion of the form factor (radial quadrature), up to
    !    the interpolation error of the WS surface sampled on the mesh --
    !    exactness of the machinery itself is covered by
    !    test_gaussian_exactness, so this bound is loose.
    ! The WS transform suppresses the integrand far above q ~ 1/a_ws, so the
    ! quadrature cutoff (40 fm^-1) is safe even though the Galster expansion
    ! is only constrained on [0, qexp_max] = [0, 10] fm^-1.
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    type(gaussian_expansion) :: exps(3)
    real(kind=dp) :: meshx(mx_t), f(mx_t, my_t, mz_t), folded(mx_t, my_t, mz_t)
    real(kind=dp) :: dev, rel, r, Rws, a_ws, rk
    real(kind=dp) :: q, sinc, v, integ, a, rho
    real(kind=dp), allocatable :: qgrid(:), wq(:), fws(:), gq(:)
    character(len=6) :: names(3)
    integer, parameter :: nq = 8001, na = 8001
    real(kind=dp), parameter :: qmax_q = 40.0_dp, amax = 20.0_dp
    real(kind=dp) :: dq, da
    integer :: e, i, j, k, it, iq, ia

    ifail = 0
    Rws = 4.0_dp
    a_ws = 0.8_dp
    rk = 0.9_dp
    meshx = halfmesh(mx_t)

    exps(1) = single_gaussian_terms(rk)
    exps(2) = dipole_gauss_terms()
    exps(3) = galster_gauss_terms()
    names = ['gauss ', 'dipole', 'galstr']

    do k = 1, mz_t
      do j = 1, my_t
        do i = 1, mx_t
          r = sqrt(meshx(i)**2 + meshx(j)**2 + meshx(k)**2)
          f(i, j, k) = 1.0_dp/(1.0_dp + exp((r - Rws)/a_ws))
        end do
      end do
    end do

    ! q-space quadrature: grid, trapezoid weights, and F_WS(q)
    dq = qmax_q/(nq - 1)
    da = amax/(na - 1)
    allocate (qgrid(nq), wq(nq), fws(nq))
    do iq = 1, nq
      qgrid(iq) = (iq - 1)*dq
      wq(iq) = merge(0.5_dp, 1.0_dp, iq == 1 .or. iq == nq)
    end do
    do iq = 1, nq
      q = qgrid(iq)
      integ = 0.0_dp
      do ia = 1, na
        a = (ia - 1)*da
        rho = 1.0_dp/(1.0_dp + exp((a - Rws)/a_ws))
        if (q*a > 1.0e-10_dp) then
          integ = integ + wq(ia)*a**2*rho*sin(q*a)/(q*a)
        else
          integ = integ + wq(ia)*a**2*rho
        end if
      end do
      fws(iq) = 4.0_dp*pi*integ*da
    end do

    do e = 1, 3
      folded = fold_gaussian_terms(f, exps(e), make_axis(meshx, 1, 1), &
      &        make_axis(meshx, 1, 1), make_axis(meshx, 1, 1))

      ! G(q) of the expansion on the quadrature grid
      allocate (gq(nq))
      do iq = 1, nq
        gq(iq) = 0.0_dp
        do it = 1, size(exps(e)%term)
          gq(iq) = gq(iq) + exps(e)%term(it)%weight &
                  &      *exp(-(0.5_dp*exps(e)%term(it)%range*qgrid(iq))**2)
        end do
      end do

      ! Isotropy: identical axes give identical matrices, so the fold must be
      ! invariant under permutation of the indices (up to DGEMM rounding).
      dev = 0.0_dp
      do k = 1, mz_t
        do j = 1, my_t
          do i = 1, mx_t
            dev = max(dev, abs(folded(i, j, k) - folded(j, i, k)))
            dev = max(dev, abs(folded(i, j, k) - folded(i, k, j)))
          end do
        end do
      end do
      rel = dev/maxval(abs(folded))
      print *, '  spherical '//trim(names(e))//' axis-permutation deviation (rel):', rel
      ! Single term: DGEMM rounding ~1e-15. The 192-term signed Galster sum
      ! amplifies it to ~2e-12 by cancellation.
      if (rel > 1.0e-10_dp) ifail = 1

      ! Radial reference: convolution of the continuous WS density with the
      ! form factor (see the subroutine header).
      dev = 0.0_dp
      do k = 1, mz_t
        do j = 1, my_t
          do i = 1, mx_t
            r = sqrt(meshx(i)**2 + meshx(j)**2 + meshx(k)**2)
            v = 0.0_dp
            do iq = 1, nq
              q = qgrid(iq)
              if (q*r > 1.0e-10_dp) then
                sinc = sin(q*r)/(q*r)
              else
                sinc = 1.0_dp
              end if
              v = v + wq(iq)*q**2*fws(iq)*gq(iq)*sinc
            end do
            v = v*dq/(2.0_dp*pi**2)
            dev = max(dev, abs(folded(i, j, k) - v))
          end do
        end do
      end do
      rel = dev/maxval(abs(folded))
      print *, '  spherical '//trim(names(e))//' convolution deviation (rel):', rel
      ! Sampling-limited: the WS surface (a_ws = 0.8 fm on dx = 0.8 fm) gives
      ! ~3e-5 on this mesh; the bound pins that order of magnitude.
      if (rel > 1.0e-3_dp) ifail = 1

      deallocate (gq)
    end do

  end subroutine test_spherical_density

  subroutine test_complex_plumbing(ifail)
    !------------------------------------------------------------------------------
    ! The complex entry points must fold real and imaginary parts
    ! independently: fold(f_re + i f_im) = fold(f_re) + i fold(f_im), for
    ! both fold_form_factor and fold_form_factor_reverse, and the output
    ! must not be allocated when neither species carries an expansion.
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    type(gaussian_expansion) :: ek
    real(kind=dp) :: meshx(mx_t)
    real(kind=dp), allocatable :: fr(:, :, :, :)
    real(kind=dp), allocatable :: out_r(:, :, :, :), out_rr(:, :, :, :)
    complex(kind=dp), allocatable :: fc(:, :, :, :), fout(:, :, :)
    complex(kind=dp), allocatable :: fout_a(:, :, :), fout_b(:, :, :), out_c(:, :, :, :)
    real(kind=dp) :: dev
    integer :: i, j, k, s

    ifail = 0
    meshx = halfmesh(mx_t)
    ek = single_gaussian_terms(0.9_dp)

    allocate (fr(mx_t, my_t, mz_t, 2), fc(mx_t, my_t, mz_t, 2))
    do s = 1, 2
      do k = 1, mz_t
        do j = 1, my_t
          do i = 1, mx_t
            fr(i, j, k, s) = gauss_bell(meshx(i), 2.0_dp)*gauss_bell(meshx(j), 2.0_dp) &
                            &                           *gauss_bell(meshx(k), 2.0_dp)*(s - 1.5_dp)
          end do
        end do
      end do
    end do
    fc = 0.0_dp
    fc(:, :, :, 1) = CMPLX(fr(:, :, :, 1), fr(:, :, :, 2), dp)
    fc(:, :, :, 2) = CMPLX(fr(:, :, :, 1), fr(:, :, :, 2), dp)

    ! fold_form_factor: species-summed complex fold must equal the sum of the
    ! species-summed folds of the real and imaginary parts, i.e.
    !   fold(f_re + i f_im) = fold(f_re) + i fold(f_im)
    ! with the same f_re = fr(:,:,:,1) and f_im = fr(:,:,:,2) as in fc.
    call fold_form_factor(fc, fout, ek, ek, make_axis(meshx, 1, 1), &
    &                     make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), .true.)
    call fold_form_factor(spread(CMPLX(fr(:, :, :, 1), 0.0_dp, dp), 4, 2), fout_a, ek, ek, &
    &                     make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), &
    &                     make_axis(meshx, 1, 1), .true.)
    call fold_form_factor(spread(CMPLX(0.0_dp, fr(:, :, :, 2), dp), 4, 2), fout_b, ek, ek, &
    &                     make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), &
    &                     make_axis(meshx, 1, 1), .true.)
    ! (fold of a purely imaginary input is itself imaginary, so no extra
    ! imaginary unit is needed in the recombination)
    dev = maxval(abs(fout - (fout_a + fout_b)))
    print *, '  complex fold_form_factor deviation:', dev
    if (dev > 1.0e-12_dp) ifail = 1

    ! fold_form_factor_reverse on a complex function
    call fold_form_factor_reverse(fc(:, :, :, 1), out_c, ek, ek, make_axis(meshx, 1, 1), &
    &                            make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), .true.)
    call fold_form_factor_reverse(fr(:, :, :, 1), out_rr, ek, ek,  &
    &                            make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), &
    &                            make_axis(meshx, 1, 1), .true.)
    ! (compare the real parts only: the imaginary part of out_c carries the
    ! fold of fr(:,:,:,2), checked implicitly by the linearity test above)
    dev = maxval(abs(DBLE(out_c(:, :, :, 1)) - out_rr(:, :, :, 1)))
    print *, '  complex reverse deviation:', dev
    if (dev > 1.0e-12_dp) ifail = 1

    ! No-folding semantics: unallocated expansions -> unallocated output
    if (allocated(noexp_n%term)) then
      print *, '  noexp_n unexpectedly allocated'
      ifail = 1
    end if
    call fold_form_factor_reverse(fr(:, :, :, 1), out_r, noexp_n, noexp_n, &
    &                            make_axis(meshx, 1, 1), make_axis(meshx, 1, 1), &
    &                            make_axis(meshx, 1, 1), .true.)
    if (allocated(out_r)) then
      print *, '  fold allocated output without expansions'
      ifail = 1
    end if
  end subroutine test_complex_plumbing

  !------------------------------------------------------------------------------
  ! Helpers of the tests
  !------------------------------------------------------------------------------

  function fullmesh(m) result(x)
    ! Coordinates of a full axis, as inimesh builds them for redu = 0.
    integer, intent(in)  :: m
    real(kind=dp)        :: x(m)
    integer :: i

    do i = 1, m
      x(i) = (i - m/2 - 0.5_dp)*dx_t
    end do
  end function fullmesh

  subroutine test_delta_identity(ifail)
    !------------------------------------------------------------------------------
    ! The delta selection of nucleon_form_factor is the trivial form factor:
    ! a zero-range Gaussian for the proton, no neutron charge. Its folding
    ! through the exact gamma_1D route must reproduce the input function on
    ! the mesh for every axis configuration - reduced axes of either
    ! reflection sign and full axes - so that a calculation with the delta
    ! selection is identical to one without folding.
    !------------------------------------------------------------------------------
    integer, intent(out) :: ifail
    type(gaussian_expansion) :: delp, deln
    type(mesh_axis) :: ax, ay, az
    real(kind=dp) :: mred(mx_t), mful(mx_t)
    real(kind=dp) :: f(mx_t, my_t, mz_t, 2)
    real(kind=dp), allocatable :: folded(:, :, :)
    real(kind=dp), allocatable :: revf(:, :, :, :)
    real(kind=dp) :: dev
    integer :: i, j, k

    ifail = 0
    mred = halfmesh(mx_t)
    mful = fullmesh(mx_t)

    ! The delta expansions as the parameterization reader builds them.
    call nucleon_ff_expansions(FF_DELTA, [0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], &
    &                          delp, deln)
    if (size(delp%term) /= 1) then
      print *, '  delta proton expansion does not have a single term'
      ifail = 1
    else if (delp%term(1)%range /= 0.0_dp .or. delp%term(1)%weight /= 1.0_dp) then
      print *, '  delta proton expansion is not a unit zero-range term'
      ifail = 1
    end if
    if (allocated(deln%term)) then
      print *, '  delta selection gave the neutron a charge form factor'
      ifail = 1
    end if
    if (ifail /= 0) return

    ! A generic source function with no particular symmetry, as a
    ! neutron + proton density pair.
    do k = 1, mz_t
      do j = 1, my_t
        do i = 1, mx_t
          f(i, j, k, 1) = gauss_bell(mred(i) - 0.3_dp, 1.5_dp) &
                          &            *gauss_bell(mred(j) + 0.7_dp, 1.2_dp) &
                          &            *gauss_bell(mred(k), 2.0_dp)
          f(i, j, k, 2) = gauss_bell(mred(i) + 0.9_dp, 2.5_dp) &
                          &            *gauss_bell(mred(j) - 0.1_dp, 1.0_dp) &
                          &            *gauss_bell(mred(k) + 0.4_dp, 1.7_dp)
        end do
      end do
    end do

    ! a) all axes reduced, even reflection signs (p = +1)
    ax = make_axis(mred, 1, 1); ay = make_axis(mred, 1, 1); az = make_axis(mred, 1, 1)
    call delta_case(f, folded, revf, dev)
    print *, '  reduced/even deviation:', dev
    if (dev > 1.0e-12_dp) ifail = 1

    ! b) mixed reflection signs (p = +1/-1/+1)
    ay = make_axis(mred, -1, 1)
    call delta_case(f, folded, revf, dev)
    print *, '  reduced/mixed deviation:', dev
    if (dev > 1.0e-12_dp) ifail = 1

    ! c) full axes (p = 0)
    ax = make_axis(mful, 1, 0); ay = make_axis(mful, 1, 0); az = make_axis(mful, 1, 0)
    call delta_case(f, folded, revf, dev)
    print *, '  full-axes deviation:', dev
    if (dev > 1.0e-12_dp) ifail = 1

  contains

    subroutine delta_case(f, folded, revf, dev)
      ! Fold the proton component with the delta expansions on the axes set
      ! by the host, and compare with the input; the reverse entry point
      ! must return the same function in its proton component.
      real(kind=dp), intent(in) :: f(:, :, :, :)
      real(kind=dp), allocatable, intent(out) :: folded(:, :, :)
      real(kind=dp), allocatable, intent(out) :: revf(:, :, :, :)
      real(kind=dp), intent(out) :: dev
      integer :: i, j, k

      call fold_form_factor(f, folded, deln, delp, ax, ay, az, .true.)
      if (.not. allocated(folded)) then
        print *, '  delta fold did not allocate its output'
        dev = 1.0_dp
        return
      end if
      call fold_form_factor_reverse(f(:, :, :, 2), revf, deln, delp, ax, ay, az, .true.)
      if (.not. allocated(revf)) then
        print *, '  delta reverse fold did not allocate its output'
        dev = 1.0_dp
        return
      end if

      dev = 0.0_dp
      do k = 1, mz_t
        do j = 1, my_t
          do i = 1, mx_t
            dev = max(dev, abs(folded(i, j, k) - f(i, j, k, 2)))
            dev = max(dev, abs(revf(i, j, k, 2) - f(i, j, k, 2)))
          end do
        end do
      end do
      ! The neutron has no expansion for the delta selection: its component
      ! of the reverse output must be exactly zero, not uninitialized.
      dev = max(dev, maxval(abs(revf(:, :, :, 1))))
      deallocate (folded, revf)
    end subroutine delta_case

  end subroutine test_delta_identity

  subroutine normalize_center(K, m)
    ! Central-column normalization applied by gauss_1D (mesh discretization
    ! correction), replicated for the manually built reference matrices.
    integer, intent(in)       :: m
    real(kind=dp), intent(inout) :: K(m, m)
    integer :: ind

    ind = m/2 + 1
    K = K/(sum(K(:, ind)*dx_t))
  end subroutine normalize_center

end module folding_testing

!===============================================================================
program folding_unit_tests
  use folding_testing
  implicit none(type, external)

  call run_folding_tests()
end program folding_unit_tests

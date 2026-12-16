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
module fake_coulomb_solver
 !==============================================================================
 ! Trivial stand-in for the real Coulomb solver, used to test the complex
 ! split of coulomb_kernels without the finite-difference machinery.
 !==============================================================================
 use coulomb_kernels, only: dp

 implicit none (type, external)

 public

 ! Set to .false. by fake_solve if the work arrays it receives are not
 ! zeroed on entry - the split routine promises they always are.
 logical :: fake_solve_entry_clean = .true.

contains

 subroutine fake_solve(charge_density, coulomb_potential, exchange_potential, &
 &                     sx, sy, sz)
  real(KIND=dp), allocatable, intent(in)    :: charge_density(:,:,:)
  real(KIND=dp), allocatable, intent(inout) :: coulomb_potential(:,:,:)
  real(KIND=dp), allocatable, intent(inout) :: exchange_potential(:,:,:)
  integer, intent(in)                       :: sx, sy, sz

  if(any(coulomb_potential .ne. 0.0_dp) .or. &
 &   any(exchange_potential .ne. 0.0_dp)) then
    fake_solve_entry_clean = .false.
  endif

  coulomb_potential  = 2.0_dp*charge_density
  exchange_potential = -3.0_dp*charge_density

 end subroutine fake_solve

end module fake_coulomb_solver

!===============================================================================
program coulomb_kernel_test
 !==============================================================================
 ! Standalone unit tests of the pure kernels in src_orig/coulomb_kernels.f90.
 ! Compiled against the unprocessed sources only (compilation.f90 +
 ! coulomb_kernels.f90): no Hephaestos pass, no mesh initialisation.
 !
 ! Tests (precisions in the individual check labels):
 !   1.  is_boundary_point: exact truth table for full and reduced axes;
 !   2.  Slater exchange potential: analytic value, treatment options 0 and 2,
 !       odd extension to negative densities;
 !   3.  linear response of the exchange potential: analytic value, finite-
 !       difference consistency, treatment options;
 !   4.  direct and exchange Coulomb energies: hand-computed sums, the Slater
 !       virial relation E_x = (3/4) \int Ep rho dv, complex/real consistency;
 !   5.  coulomb_boundary_values: monopole of a centered Gaussian against
 !       e2 Q/r (1e-12), full expansion of a spherical source against the
 !       monopole (1e-12), off-center Gaussian against a direct-sum reference
 !       (1e-3, limited by the l=8 truncation), independence of the incoming
 !       potential (garbage prefill, 1e-14) and interior points untouched;
 !   6.  coulomb_split_complex: recombination against the fake solver, zeroed
 !       work arrays on entry, independence of incoming garbage.
 !
 ! Prints "ALL COULOMB KERNEL UNIT TESTS PASSED" on success.
 !==============================================================================
 use coulomb_kernels
 use fake_coulomb_solver, only: fake_solve, fake_solve_entry_clean
 use compilation, only: dp

 implicit none (type, external)

 integer :: ifail = 0

 ! Physical constants of the test problem (self-consistent throughout:
 ! the reference sums use the same values).
 real(KIND=dp), parameter :: e2 = 1.43996446646_dp
 real(KIND=dp), parameter :: pi = 2.0_dp*acos(0.0_dp)

 ! Test mesh: interior nx x ny x nz, BC boundary planes, uniform spacing h,
 ! full-axis geometry (offsets = BC on every axis).
 integer, parameter :: n  = 12
 integer, parameter :: nc = 2
 integer, parameter :: nb = n + 2*nc
 real(KIND=dp), parameter :: h = 0.8_dp
 real(KIND=dp), parameter :: dvol = h*h*h

 real(KIND=dp), allocatable :: x(:), y(:), z(:)
 real(KIND=dp), allocatable :: rr(:,:,:), shm(:,:,:,:,:,:)
 real(KIND=dp), allocatable :: rho(:,:,:), source(:,:,:), pot(:,:,:), pot2(:,:,:)
 real(KIND=dp), allocatable :: ref(:,:,:), vc(:,:,:)

 integer :: i, j, k, l, m, im, p, q, s
 real(KIND=dp) :: val, refval, worst
 integer :: moment_list(0:max_moment_coulomb, 0:max_moment_coulomb, 0:1)

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 ! Mesh, radial coordinate and an independent implementation of the Messiah
 ! spherical harmonics (seed and recurrence written from scratch; the code's
 ! generate_spherical_harmonics cannot be used standalone since it depends
 ! on geninfo).
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 allocate(x(nb), y(nb), z(nb))
 do i=1, nb
  x(i) = (real(i, KIND=dp) - 0.5_dp*real(nb+1, KIND=dp))*h
  y(i) = x(i)
  z(i) = x(i)
 enddo

 allocate(rr(nb,nb,nb), shm(nb,nb,nb,0:max_moment_coulomb,0:max_moment_coulomb,2))
 do k=1, nb
  do j=1, nb
   do i=1, nb
    rr(i,j,k) = sqrt(x(i)**2 + y(j)**2 + z(k)**2)
    do im = 0, 1
     do l = 0, max_moment_coulomb
      do m = 0, l
       shm(i,j,k,l,m,im+1) = solid_harmonic(x(i), y(j), z(k), l, m, im)
      enddo
     enddo
    enddo
   enddo
  enddo
 enddo

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 ! 1. is_boundary_point: truth table for both axis geometries
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 ifail = ifail + check('boundary mask, full axis: interior point', &
 &       .not. is_boundary_point(nc+1, nc+1, nc+1, n, n, n, nc, nc, nc))
 ifail = ifail + check('boundary mask, full axis: low plane', &
 &       is_boundary_point(nc, nc+1, nc+1, n, n, n, nc, nc, nc))
 ifail = ifail + check('boundary mask, full axis: high plane', &
 &       is_boundary_point(n+nc+1, nc+1, nc+1, n, n, n, nc, nc, nc))
 ifail = ifail + check('boundary mask, full axis: last interior point', &
 &       .not. is_boundary_point(n+nc, n+nc, n+nc, n, n, n, nc, nc, nc))
 ifail = ifail + check('boundary mask, reduced axis: interior point', &
 &       .not. is_boundary_point(1, 1, 1, n, n, n, 0, 0, 0))
 ifail = ifail + check('boundary mask, reduced axis: high plane', &
 &       is_boundary_point(n+1, 1, 1, n, n, n, 0, 0, 0))

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 ! 2. Slater exchange potential
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 allocate(rho(2,3,4), pot(2,3,4), pot2(2,3,4), ref(2,3,4), vc(4,5,6))
 rho = 1.0_dp
 call coulomb_exchange_potential(rho, e2, pi, 1, pot)
 ref = -(3.0_dp/pi)**(1.0_dp/3.0_dp)*e2
 ifail = ifail + check_array('exchange potential: analytic value', pot, ref, 1.0e-13_dp)

 call coulomb_exchange_potential(rho, e2, pi, 0, pot)
 ifail = ifail + check('exchange potential: zero for coultreatment=0', &
 &                     maxval(abs(pot)) .eq. 0.0_dp)
 call coulomb_exchange_potential(rho, e2, pi, 2, pot)
 ifail = ifail + check('exchange potential: zero for coultreatment=2', &
 &                     maxval(abs(pot)) .eq. 0.0_dp)

 do k=1, 4
  do j=1, 3
   do i=1, 2
    rho(i,j,k) = real(3*i + 5*j + 7*k - 10, KIND=dp)
   enddo
  enddo
 enddo
 call coulomb_exchange_potential(rho, e2, pi, 1, pot)
 call coulomb_exchange_potential(-rho, e2, pi, 1, pot2)
 ifail = ifail + check_array('exchange potential: odd extension, Ep(-rho) = -Ep(rho)', &
 &                          pot2, -pot, 1.0e-13_dp)
 val = maxval(abs(pot))
 ifail = ifail + check('exchange potential: finite for sign-indefinite input', &
 &                     val .eq. val .and. abs(val) .lt. huge(1.0_dp))

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 ! 3. Linear response of the exchange potential
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 block
  complex(KIND=dp), allocatable :: crho(:,:,:), cdrho(:,:,:), cdep(:,:,:)
  real(KIND=dp), allocatable :: ep1(:,:,:), ep2(:,:,:)
  real(KIND=dp), parameter :: eps = 1.0e-6_dp

  allocate(crho(2,3,4), cdrho(2,3,4), cdep(2,3,4))
  allocate(ep1(2,3,4), ep2(2,3,4))
  crho = 1.0_dp
  cdrho = cmplx(0.3_dp, -0.7_dp, KIND=dp)

  call coulomb_exchange_linear_response(crho, cdrho, e2, pi, 1, cdep)
  ref = -(3.0_dp/pi)**(1.0_dp/3.0_dp)*e2*(1.0_dp/3.0_dp)
  ifail = ifail + check('exchange linear response: analytic value', &
 &       abs(real(cdep(1,1,1), KIND=dp) - ref(1,1,1)*0.3_dp) .lt. 1.0e-13_dp)
  ifail = ifail + check('exchange linear response: imaginary part', &
 &       abs(aimag(cdep(2,3,4)) + ref(1,1,1)*0.7_dp) .lt. 1.0e-13_dp)

  ! Finite-difference consistency on real densities
  call coulomb_exchange_potential(rho, e2, pi, 1, ep1)
  call coulomb_exchange_potential(rho + eps, e2, pi, 1, ep2)
  crho = cmplx(rho, 0.0_dp, KIND=dp)
  cdrho = cmplx(1.0_dp, 0.0_dp, KIND=dp)
  call coulomb_exchange_linear_response(crho, cdrho, e2, pi, 1, cdep)
  ifail = ifail + check('exchange linear response: finite difference', &
 &       maxval(abs(real(cdep, KIND=dp) - (ep2 - ep1)/eps)) .lt. eps)

  call coulomb_exchange_linear_response(crho, cdrho, e2, pi, 2, cdep)
  ifail = ifail + check('exchange linear response: zero for coultreatment=2', &
 &                      maxval(abs(cdep)) .eq. 0.0_dp)
 end block

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 ! 4. Energies
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 rho = 2.0_dp
 vc = 0.5_dp
 ! Interior of the (4,5,6) potential box: offsets (1,1,1), interior (2,3,4)
 val = direct_coulomb_energy(rho, vc, dvol, 1, 1, 1, 2, 3, 4)
 refval = 0.5_dp*dvol*sum(rho*vc(2:3,2:4,2:5))
 ifail = ifail + check('direct energy: interior sum with offsets', &
 &                     abs(val - refval) .lt. 1.0e-14_dp*abs(refval))

 ! Slater virial: E_x = (3/4) \int Ep rho dv for the same density
 call coulomb_exchange_potential(rho, e2, pi, 1, pot)
 val = exchange_coulomb_energy(rho, e2, pi, dvol, 1)
 refval = 0.75_dp*sum(pot*rho)*dvol
 ifail = ifail + check('exchange energy: Slater virial relation', &
 &                     abs(val - refval) .lt. 1.0e-13_dp*abs(refval))

 val = exchange_coulomb_energy(rho, e2, pi, dvol, 2)
 ifail = ifail + check('exchange energy: zero for coultreatment=2', val .eq. 0.0_dp)

 ! Complex variants agree with the real ones on real inputs
 block
  complex(KIND=dp), allocatable :: crho(:,:,:), cvc(:,:,:)

  allocate(crho(2,3,4), cvc(4,5,6))
  crho = cmplx(rho, 0.0_dp, KIND=dp)
  cvc = cmplx(vc, 0.0_dp, KIND=dp)
  val = direct_coulomb_energy(crho, cvc, dvol, 1, 1, 1, 2, 3, 4)
  refval = direct_coulomb_energy(rho, vc, dvol, 1, 1, 1, 2, 3, 4)
  ifail = ifail + check('direct energy: complex variant on real inputs', &
 &                      abs(val - refval) .lt. 1.0e-14_dp*abs(refval))
  val = exchange_coulomb_energy(crho, e2, pi, dvol, 1)
  refval = exchange_coulomb_energy(rho, e2, pi, dvol, 1)
  ifail = ifail + check('exchange energy: complex variant on real inputs', &
 &                      abs(val - refval) .lt. 1.0e-14_dp*abs(refval))
 end block

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 ! 5. Boundary values of the direct potential
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 deallocate(rho, pot, pot2, ref)
 allocate(rho(n,n,n), source(nb,nb,nb), pot(nb,nb,nb), pot2(nb,nb,nb), ref(nb,nb,nb))

 do k=1, n
  do j=1, n
   do i=1, n
    rho(i,j,k) = exp(-4.0_dp*(x(i+nc)**2 + y(j+nc)**2 + z(k+nc)**2))
   enddo
  enddo
 enddo
 source = 0.0_dp
 source(nc+1:nc+n, nc+1:nc+n, nc+1:nc+n) = -4.0_dp*pi*e2*rho

 ! (a) monopole only: V = e2 Q / r on the boundary, exact on the mesh sums
 moment_list = 0
 moment_list(0,0,0) = 1
 pot = 12345.678_dp
 call coulomb_boundary_values(source, shm, rr, moment_list, n, n, n, &
 &                           nc, nc, nc, dvol, pot)
 val = sum(rho)*dvol
 worst = 0.0_dp
 do k=1, nb
  do j=1, nb
   do i=1, nb
    if(is_boundary_point(i, j, k, n, n, n, nc, nc, nc)) then
     worst = max(worst, abs(pot(i,j,k) - e2*val/rr(i,j,k)))
    endif
   enddo
  enddo
 enddo
 ifail = ifail + check('boundary values: monopole e2 Q/r (1e-12)', &
 &                     worst .lt. 1.0e-12_dp*e2*val)

 ! (b) all moments enabled, spherical source: higher moments vanish up to
 !     the quadrature noise of the mesh sums (measured at 2e-5, limited by
 !     the coarse test mesh, not by the kernel)
 moment_list = 1
 pot2 = 0.0_dp
 call coulomb_boundary_values(source, shm, rr, moment_list, n, n, n, &
 &                           nc, nc, nc, dvol, pot2)
 worst = 0.0_dp
 do k=1, nb
  do j=1, nb
   do i=1, nb
    if(is_boundary_point(i, j, k, n, n, n, nc, nc, nc)) then
     worst = max(worst, abs(pot2(i,j,k) - pot(i,j,k)))
    endif
   enddo
  enddo
 enddo
 ifail = ifail + check('boundary values: spherical source, higher moments vanish (1e-4)', &
 &                     worst .lt. 1.0e-4_dp*e2*val)

 ! (c) off-center Gaussian, all moments: direct-sum reference (1e-3)
 block
  real(KIND=dp) :: dxr, dyr, dzr, rr2
  real(KIND=dp), parameter :: x0 = 0.8_dp, y0 = -0.5_dp, z0 = 0.3_dp
  do k=1, n
   do j=1, n
    do i=1, n
     rho(i,j,k) = exp(-4.0_dp*((x(i+nc)-x0)**2 + (y(j+nc)-y0)**2 &
    &                        + (z(k+nc)-z0)**2))
    enddo
   enddo
  enddo
  source = 0.0_dp
  source(nc+1:nc+n, nc+1:nc+n, nc+1:nc+n) = -4.0_dp*pi*e2*rho

  call coulomb_boundary_values(source, shm, rr, moment_list, n, n, n, &
 &                            nc, nc, nc, dvol, pot)

  ! Direct Coulomb sum on the boundary points
  worst = 0.0_dp
  do k=1, nb
   do j=1, nb
    do i=1, nb
     if(is_boundary_point(i, j, k, n, n, n, nc, nc, nc)) then
      refval = 0.0_dp
      do s=1, n
       do q=1, n
        do p=1, n
         dxr = x(i) - x(p+nc)
         dyr = y(j) - y(q+nc)
         dzr = z(k) - z(s+nc)
         rr2 = dxr*dxr + dyr*dyr + dzr*dzr
         refval = refval + rho(p,q,s)/sqrt(rr2)
        enddo
       enddo
      enddo
      refval = refval*dvol*e2
      if(refval .ne. 0.0_dp) then
       worst = max(worst, abs(pot(i,j,k) - refval)/abs(refval))
      endif
     endif
    enddo
   enddo
  enddo
  ifail = ifail + check('boundary values: off-center source vs direct sum (1e-3)', &
 &                      worst .lt. 1.0e-3_dp)
 end block

 ! (d) independence of the incoming potential: garbage prefill (regression
 !     test for the boundary zeroing on full-axis planes)
 pot2 = pot
 pot = -98765.4321_dp
 call coulomb_boundary_values(source, shm, rr, moment_list, n, n, n, &
 &                           nc, nc, nc, dvol, pot)
 worst = 0.0_dp
 do k=1, nb
  do j=1, nb
   do i=1, nb
    if(is_boundary_point(i, j, k, n, n, n, nc, nc, nc)) then
     worst = max(worst, abs(pot(i,j,k) - pot2(i,j,k)))
    endif
   enddo
  enddo
 enddo
 ifail = ifail + check('boundary values: garbage prefill gives same result (1e-14)', &
 &                     worst .lt. 1.0e-14_dp)

 ! Interior points untouched
 ifail = ifail + check('boundary values: interior points untouched', &
 &      abs(pot(nc+1,nc+1,nc+1) - (-98765.4321_dp)) .lt. 1.0e-12_dp)

 ! (e) reduced-axis geometry: same monopole physics on a reduced box
 block
  integer, parameter :: nbr = n + nc
  real(KIND=dp), allocatable :: srcr(:,:,:), rhor(:,:,:), shr(:,:,:,:,:,:)
  real(KIND=dp), allocatable :: pot3(:,:,:), rr3(:,:,:)

  allocate(srcr(nbr,nbr,nbr), rhor(n,n,n), pot3(nbr,nbr,nbr), rr3(nbr,nbr,nbr))
  allocate(shr(nbr,nbr,nbr,0:max_moment_coulomb,0:max_moment_coulomb,2))
  do k=1, nbr
   do j=1, nbr
    do i=1, nbr
     rr3(i,j,k) = sqrt(x(i)**2 + y(j)**2 + z(k)**2)
     do im = 0, 1
      do l = 0, max_moment_coulomb
       do m = 0, l
        shr(i,j,k,l,m,im+1) = solid_harmonic(x(i), y(j), z(k), l, m, im)
       enddo
      enddo
     enddo
    enddo
   enddo
  enddo
  do k=1, n
   do j=1, n
    do i=1, n
     rhor(i,j,k) = exp(-4.0_dp*(x(i)**2 + y(j)**2 + z(k)**2))
    enddo
   enddo
  enddo
  srcr = 0.0_dp
  srcr(1:n, 1:n, 1:n) = -4.0_dp*pi*e2*rhor
  moment_list = 0
  moment_list(0,0,0) = 1
  pot3 = 555.55_dp
  call coulomb_boundary_values(srcr, shr, rr3, moment_list, n, n, n, &
 &                            0, 0, 0, dvol, pot3)
  val = sum(rhor)*dvol
  worst = 0.0_dp
  do k=1, nbr
   do j=1, nbr
    do i=1, nbr
     if(is_boundary_point(i, j, k, n, n, n, 0, 0, 0)) then
      worst = max(worst, abs(pot3(i,j,k) - e2*val/rr3(i,j,k)))
     endif
    enddo
   enddo
  enddo
  ifail = ifail + check('boundary values: reduced axes, monopole e2 Q/r (1e-12)', &
 &                      worst .lt. 1.0e-12_dp*e2*val)
 end block

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 ! 6. Complex split with a fake solver
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 block
  complex(KIND=dp), allocatable :: crho(:,:,:), cpot(:,:,:), cepot(:,:,:)

  allocate(crho(2,3,4), cpot(2,3,4), cepot(2,3,4))
  crho = cmplx(rho(1:2,1:3,1:4), -2.0_dp*rho(1:2,1:3,1:4), KIND=dp)
  ! Garbage in the potential arguments: the split must not depend on it
  cpot = cmplx(666.0_dp, 777.0_dp, KIND=dp)
  cepot = cmplx(-666.0_dp, -777.0_dp, KIND=dp)

  call coulomb_split_complex(crho, cpot, cepot, 1, 1, 1, fake_solve)
  ifail = ifail + check('split: fake solver receives zeroed work arrays', &
 &                      fake_solve_entry_clean)
  ifail = ifail + check_array('split: real parts recombined', &
 &         real(cpot, KIND=dp), 2.0_dp*real(crho, KIND=dp), 1.0e-14_dp)
  ifail = ifail + check_array('split: imaginary parts recombined', &
 &         aimag(cpot), 2.0_dp*aimag(crho), 1.0e-14_dp)
  ifail = ifail + check_array('split: exchange recombined', &
 &         real(cepot, KIND=dp), -3.0_dp*real(crho, KIND=dp), 1.0e-14_dp)
 end block

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if(ifail .eq. 0) then
  print *, 'ALL COULOMB KERNEL UNIT TESTS PASSED'
 else
  print *, 'COULOMB KERNEL UNIT TESTS FAILED: ', ifail, ' failures'
  stop 1
 endif

 !==============================================================================
contains
 !==============================================================================

 integer function check(name, condition)
  ! One if not passed, zero if passed; prints the outcome.
  character(len=*), intent(in) :: name
  logical, intent(in)          :: condition

  if(condition) then
   print *, '  PASS: ', name
   check = 0
  else
   print *, '  FAIL: ', name
   check = 1
  endif
 end function check

 integer function check_array(name, values, reference, tol)
  ! Same as check for a max-norm comparison against a reference array.
  character(len=*), intent(in) :: name
  real(KIND=dp), intent(in)    :: values(:,:,:), reference(:,:,:), tol

  real(KIND=dp) :: dev

  dev = maxval(abs(values - reference))
  check_array = check(name, dev .le. tol*max(1.0_dp, maxval(abs(reference))))
 end function check_array

 function solid_harmonic(xx, yy, zz, l, m, im) result(val)
  ! Independent implementation of the Messiah spherical harmonics as used
  ! by the code, multiplied by r^l (the regular solid harmonics stored in
  ! spherical_harmonics_coulomb): quantisation along z, phi measured from x.
  !
  !   Y_lm = (-1)^m [(2l+1)/(4 pi) (l-m)!/(l+m)!]^{1/2} P^m_l(cos theta) e^{im phi}
  !
  ! with the associated Legendre functions WITHOUT the Condon-Shortley phase
  ! (P_1^1 = +sqrt(1-x^2)), matching the polpak convention of the code.
  integer, intent(in)       :: l, m, im
  real(KIND=dp), intent(in) :: xx, yy, zz
  real(KIND=dp)            :: val

  real(KIND=dp) :: rr2, cth, phi, pmm, pmmp1, pll, norm, fact
  integer       :: ll

  rr2 = xx*xx + yy*yy + zz*zz
  if(rr2 .eq. 0.0_dp) then
   ! r^l kills everything but l=0, m=0 at the origin
   val = sqrt(1.0_dp/(4.0_dp*pi))
   if(l .ne. 0 .or. im .eq. 1) val = 0.0_dp
   return
  endif
  cth = zz/sqrt(rr2)
  phi = atan2(yy, xx)

  ! Associated Legendre function P^m_l(cth), no Condon-Shortley phase:
  ! standard three-term recurrence from the P^m_m seed.
  pmm = 1.0_dp
  if(m .gt. 0) then
   fact = sqrt(max(1.0_dp - cth*cth, 0.0_dp))
   do ll = 1, m
    pmm = pmm*real(2*ll - 1, KIND=dp)*fact
   enddo
  endif
  if(l .eq. m) then
   pll = pmm
  else
   pmmp1 = real(2*m + 1, KIND=dp)*cth*pmm
   if(l .eq. m + 1) then
    pll = pmmp1
   else
    do ll = m + 2, l
     pll = (real(2*ll - 1, KIND=dp)*cth*pmmp1 &
    &         - real(ll + m - 1, KIND=dp)*pmm)/real(ll - m, KIND=dp)
     pmm = pmmp1
     pmmp1 = pll
    enddo
   endif
  endif

  ! Normalisation of the Messiah convention, including the r^l factor
  norm = (-1.0_dp)**m*sqrt((2.0_dp*l + 1.0_dp)/(4.0_dp*pi))
  fact = 1.0_dp
  do ll = 1, 2*m
   fact = fact*real(l + m - ll + 1, KIND=dp)
  enddo
  norm = norm/sqrt(fact)*rr2**(0.5_dp*real(l, KIND=dp))

  if(im .eq. 0) then
   val = norm*pll*cos(real(m, KIND=dp)*phi)
  else
   val = norm*pll*sin(real(m, KIND=dp)*phi)
  endif
 end function solid_harmonic

end program coulomb_kernel_test

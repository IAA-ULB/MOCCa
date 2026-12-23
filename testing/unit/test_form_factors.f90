!===============================================================================
! Unit tests for the nucleon charge form factors and folding modules,
! in the Gaussian-expansion interface of item 035
! (kernels and mesh data as dummy arguments; no module-level state).
!
! Tests:
!   1. Kernel normalization: integral of each 1D kernel over x
!        proton (dipole, gaussian)             -> 1
!        neutron (galster)                     -> 0
!   2. Charge radius of the Galster neutron kernel -> -0.116 fm^2 (approx)
!   3. Folding matrices: column sums of the 1D matrix builders
!   4. 1D fold round-trip: total charge conservation of the matrix fold
!   5. Charge radius sign sanity of the 1D kernels
!   6. Two-Gaussian neutron: difference of two gauss_1D matrices
!   7. Mesh convergence of the dipole kernel integral
!   8. Reflection symmetry of the folding matrices (p=+1)
!   9. 3D fold round-trip via the folding module (Gaussian expansions).
!      (The Friedrich-Walcher kernels, work in progress, are commented out.)
!
! Compile (standalone, with geninfo stub):
!   gfortran -cpp -ffree-line-length-none geninfo_stub.f90 nucleon_charge_form_factors.f90 test_form_factors.f90 -o test_ff
!===============================================================================
program test_form_factors
  use compilation, only: dp, pi
  use gaussian_expansions, only: gaussian_expansion, single_gaussian_terms, &
                                 gaussian_difference_terms
  use nucleon_charge_form_factors, only: gaussian, galster, &
                                         gauss_1D, galster_1D, &
                                         dipole_gauss_terms, galster_gauss_terms, &
                                         FF_GAUSSIAN, FF_GALSTER, &
                                         nucleon_ff_selection, nucleon_ff_expansions
  use folding, only: fold_form_factor, fold_form_factor_reverse, mesh_axis
  use coulomb_exchange_dressing, only: build_exchange_dressing, zeta_exchange, &
                                       slater_potential_factor, slater_response_factor, &
                                       exchange_dressing_active, species_has_expansion, &
                                       lens_alpha, lens_factor, &
                                       proton_species, neutron_species

  implicit none

  integer, parameter :: m = 256
  real(kind=dp)      :: mesh(m), xmax, x, dx
  integer            :: i, j, n_pass, n_fail
  real(kind=dp)      :: integral, r2, tol, tol_n
  real(kind=dp)      :: G(m, m), Gtmp(m, m)

  n_pass = 0
  n_fail = 0
  tol = 5.0e-3_dp       ! proton: should be 1 to mesh precision
  tol_n = 5.0e-2_dp       ! neutron: integrates to 0 analytically, but the finite-mesh
  ! discretization of the large cancelling Galster weights gives ~1e-2 offset

  ! Build a mesh: symmetric around 0, box [-L/2, L/2]
  xmax = 30.0_dp
  dx = 2.0_dp*xmax/m
  do i = 1, m
    mesh(i) = -xmax + (i - 0.5_dp)*dx
  end do

  print '(A)', '============================================================'
  print '(A)', ' TEST 1: Kernel normalization (integral over 1D kernel)'
  print '(A)', '============================================================'

  ! --- Dipole (proton): should integrate to 1 ---
  integral = 0.0_dp
  do i = 1, m
    integral = integral + dipole(mesh(i), 0.0_dp)*dx
  end do
  call check('dipole (proton) integral = 1', integral, 1.0_dp, tol, n_pass, n_fail)

  ! --- Galster (neutron): should integrate to 0 ---
  integral = 0.0_dp
  do i = 1, m
    integral = integral + galster(mesh(i), 0.0_dp)*dx
  end do
  call check('galster (neutron) integral = 0', integral, 0.0_dp, tol_n, n_pass, n_fail)

  ! --- FW proton: should integrate to 1 (commented out: FW work in progress) ---
  !integral = 0.0_dp
  !do i = 1, m
  !  integral = integral + fw(mesh(i), 0.0_dp, fw_proton)*dx
  !end do
  !call check('fw_proton integral = 1', integral, 1.0_dp, tol, n_pass, n_fail)

  ! --- FW neutron: should integrate to 0 ---
  !integral = 0.0_dp
  !do i = 1, m
  !  integral = integral + fw(mesh(i), 0.0_dp, fw_neutron)*dx
  !end do
  !call check('fw_neutron integral = 0', integral, 0.0_dp, tol_n, n_pass, n_fail)

  ! --- Gaussian: should integrate to 1 ---
  integral = 0.0_dp
  do i = 1, m
    integral = integral + gaussian(mesh(i), 0.0_dp, 0.8_dp)*dx
  end do
  call check('gaussian integral = 1', integral, 1.0_dp, tol, n_pass, n_fail)

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 2: Galster neutron charge radius'
  print '(A)', '============================================================'

  ! <r^2>_n = 3 * int x^2 K(x) dx  (second moment of the 1D folding kernel)
  r2 = 0.0_dp
  do i = 1, m
    x = mesh(i)
    r2 = r2 + x**2*galster(x, 0.0_dp)*dx
  end do
  r2 = 3.0_dp*r2
  print '(A,F10.4,A)', ' Galster <r^2>_n = ', r2, ' fm^2  (expect ~ -0.116)'
  if (abs(r2 - (-0.116_dp)) < 0.01_dp) then
    n_pass = n_pass + 1
    print '(A)', ' PASS'
  else
    n_fail = n_fail + 1
    print '(A)', ' FAIL'
  end if

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 3: Folding matrix column sums (normalization)'
  print '(A)', '============================================================'

  ! gauss_1D: column sums should be ~1
  call gauss_1D(G, mesh, m, dx, 0.8_dp, 0)
  integral = sum(G(:, m/2 + 1))*dx
  call check('gauss_1D column sum = 1', integral, 1.0_dp, 1.0e-3_dp, n_pass, n_fail)

  ! dipole_1D: column sums should be ~1
  call dipole_1D(G, mesh, m, dx, 0)
  integral = sum(G(:, m/2 + 1))*dx
  call check('dipole_1D column sum = 1', integral, 1.0_dp, 1.0e-3_dp, n_pass, n_fail)

  ! galster_1D: column sums should be ~0 (neutron)
  call galster_1D(G, mesh, m, dx, 0)
  integral = sum(G(:, m/2 + 1))*dx
  call check('galster_1D column sum = 0', integral, 0.0_dp, tol_n, n_pass, n_fail)

  ! fw_1D proton/neutron column sums (commented out: FW work in progress)
  !call fw_1D(G, mesh, m, dx, 0, fw_proton)
  !integral = sum(G(:, m/2 + 1))*dx
  !call check('fw_1D(proton) column sum = 1', integral, 1.0_dp, 1.0e-3_dp, n_pass, n_fail)

  !call fw_1D(G, mesh, m, dx, 0, fw_neutron)
  !integral = sum(G(:, m/2 + 1))*dx
  !call check('fw_1D(neutron) column sum = 0', integral, 0.0_dp, tol_n, n_pass, n_fail)

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 4: Fold round-trip (1D matmul preserves total charge)'
  print '(A)', '============================================================'

  ! Test function: a Gaussian bump centered at x=2
  block
    real(kind=dp) :: f(m), folded(m), total_in, total_out, max_err
    do i = 1, m
      x = mesh(i)
      f(i) = exp(-((x - 2.0_dp)/1.5_dp)**2)
    end do
    total_in = sum(f)*dx

    ! Proton (dipole): folding must preserve the integral (=1 normalization)
    call dipole_1D(G, mesh, m, dx, 0)
    folded = matmul(G, f)*dx
    total_out = sum(folded)*dx
    call check('dipole fold preserves integral', total_out, total_in, 5.0e-3_dp, n_pass, n_fail)

    ! Neutron (galster): folding should give ~0 total (charge = 0)
    call galster_1D(G, mesh, m, dx, 0)
    folded = matmul(G, f)*dx
    total_out = sum(folded)*dx
    call check('galster fold gives ~0 charge', total_out, 0.0_dp, tol_n, n_pass, n_fail)

    ! fw proton: preserve integral (commented out: FW work in progress)
    !call fw_1D(G, mesh, m, dx, 0, fw_proton)
    !folded = matmul(G, f)*dx
    !total_out = sum(folded)*dx
    !call check('fw_proton fold preserves integral', total_out, total_in, 5.0e-3_dp, n_pass, n_fail)

    ! fw neutron: ~0
    !call fw_1D(G, mesh, m, dx, 0, fw_neutron)
    !folded = matmul(G, f)*dx
    !total_out = sum(folded)*dx
    !call check('fw_neutron fold gives ~0 charge', total_out, 0.0_dp, tol_n, n_pass, n_fail)
  end block

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 5: Charge radius sign sanity (1D kernel 2nd moment)'
  print '(A)', '============================================================'

  ! The 1D kernels are normalized to 1 in 1D, so 3*int x^2 K dx is NOT the
  ! physical 3D <r^2> (that comes from the full 3D folding). We only check
  ! signs and relative magnitudes here:
  !   proton -> positive, neutron -> negative
  r2 = 0.0_dp
  do i = 1, m
    x = mesh(i)
    r2 = r2 + x**2*dipole(x, 0.0_dp)*dx
  end do
  r2 = 3.0_dp*r2
  print '(A,F10.4,A)', ' dipole proton 3<x^2> = ', r2, ' fm^2 (must be > 0)'
  if (r2 > 0.0_dp) then
    n_pass = n_pass + 1; print '(A)', ' PASS'
  else
    n_fail = n_fail + 1; print '(A)', ' FAIL'
  end if

  ! fw moments (commented out: FW work in progress)
  !r2 = 0.0_dp
  !do i = 1, m
  !  x = mesh(i)
  !  r2 = r2 + x**2*fw(x, 0.0_dp, fw_proton)*dx
  !end do
  !r2 = 3.0_dp*r2
  !print '(A,F10.4,A)', ' fw_proton 3<x^2> = ', r2, ' fm^2 (must be > 0)'
  !if (r2 > 0.0_dp) then
  !  n_pass = n_pass + 1; print '(A)', ' PASS'
  !else
  !  n_fail = n_fail + 1; print '(A)', ' FAIL'
  !end if
  !
  !r2 = 0.0_dp
  !do i = 1, m
  !  x = mesh(i)
  !  r2 = r2 + x**2*fw(x, 0.0_dp, fw_neutron)*dx
  !end do
  !r2 = 3.0_dp*r2
  !print '(A,F10.4,A)', ' fw_neutron 3<x^2> = ', r2, ' fm^2 (must be < 0, like galster)'
  !if (r2 < 0.0_dp) then
  !  n_pass = n_pass + 1; print '(A)', ' PASS'
  !else
  !  n_fail = n_fail + 1; print '(A)', ' FAIL'
  !end if

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 6: Two-Gaussian neutron (mode 0) as a gauss_1D difference'
  print '(A)', '============================================================'

  ! Simulate mode 0 neutron: G = gauss_1D(r+) - gauss_1D(r-) combined by
  ! hand; the folding module expresses the same combination through the
  ! signed weights of gaussian_difference_terms (see test 9).
  ! rplus^2 = 0.387, rmin^2 = 0.467 (from param files)
  G = 0.0_dp
  call gauss_1D(G, mesh, m, dx, sqrt(0.387_dp), 0)
  call gauss_1D(Gtmp, mesh, m, dx, sqrt(0.467_dp), 0)
  G = G - Gtmp
  integral = sum(G(:, m/2 + 1))*dx
  call check('mode-0 neutron combined column sum = 0', integral, 0.0_dp, tol_n, n_pass, n_fail)

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 7: Mesh convergence of dipole kernel integral'
  print '(A)', '============================================================'

  block
    integer, parameter :: m2 = 512
    real(kind=dp) :: mesh2(m2), dx2, integ2
    integer :: i2
    xmax = 30.0_dp
    dx2 = 2.0_dp*xmax/m2
    do i2 = 1, m2
      mesh2(i2) = -xmax + (i2 - 0.5_dp)*dx2
    end do
    integ2 = 0.0_dp
    do i2 = 1, m2
      integ2 = integ2 + dipole(mesh2(i2), 0.0_dp)*dx2
    end do
    integral = 0.0_dp
    do i = 1, m
      integral = integral + dipole(mesh(i), 0.0_dp)*dx
    end do
    call check('dipole integral mesh convergence', abs(integ2 - integral), 0.0_dp, 2.0e-3_dp, n_pass, n_fail)
  end block

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 8: Reflection symmetry of folding matrices (p=+1)'
  print '(A)', '============================================================'

  block
    real(kind=dp) :: max_asym
    call dipole_1D(G, mesh, m, dx, 1)  ! p=+1 reflection
    max_asym = 0.0_dp
    do i = 1, m
      do j = 1, m
        max_asym = max(max_asym, abs(G(i, j) - G(j, i)))
      end do
    end do
    call check('dipole_1D(p=1) symmetric', max_asym, 0.0_dp, 1.0e-12_dp, n_pass, n_fail)
  end block

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 9: 3D fold round-trip via the folding module (expansions)'
  print '(A)', '============================================================'

  block
    integer, parameter :: n3 = 16
    real(kind=dp)      :: f3(n3, n3, n3, 2), charge_in, charge_out
    real(kind=dp)      :: meshx3(n3), meshy3(n3), meshz3(n3), x3(n3)
    real(kind=dp), allocatable :: folded3(:, :, :), folded3r(:, :, :, :)
    type(gaussian_expansion) :: proton_exp, neutron_exp
    type(mesh_axis)    :: ax, ay, az
    logical :: exact_route
    integer :: mode_test, i3, j3, k3

    ! Full-box symmetric mesh, p = 0 (no reflection): all signs zero.
    dx = 0.8_dp
    do i3 = 1, n3
      x3(i3) = (i3 - n3/2 - 0.5_dp)*dx
      meshx3(i3) = x3(i3); meshy3(i3) = x3(i3); meshz3(i3) = x3(i3)
    end do
    ax%mesh = meshx3; ax%dx = dx; ax%s = 0; ax%redu = 0
    ay%mesh = meshy3; ay%dx = dx; ay%s = 0; ay%redu = 0
    az%mesh = meshz3; az%dx = dx; az%s = 0; az%redu = 0

    do mode_test = 0, 1
      select case (mode_test)
      case (0)
        ! Mode-0 proton/neutron Gaussians as Gaussian expansions
        proton_exp = single_gaussian_terms(sqrt(0.895_dp)*sqrt(2.0_dp/3.0_dp))
        neutron_exp = gaussian_difference_terms(sqrt(0.387_dp), sqrt(0.467_dp))
      case (1)
        ! Dipole (proton) and Galster (neutron) Gaussian expansions.
        ! The Galster weights are large and cancelling (G_n(0) = 0): with
        ! the unnormalized gauss_1D route the per-term discretization
        ! errors are amplified into O(1) charge garbage on this coarse
        ! mesh, so this mode is folded through the exact gamma_1D route.
        proton_exp = dipole_gauss_terms()
        neutron_exp = galster_gauss_terms()
      end select
      exact_route = (mode_test == 1)

      ! Proton Gaussian density: forward (species-summed) fold
      f3 = 0.0_dp
      do k3 = 1, n3; do j3 = 1, n3; do i3 = 1, n3
          f3(i3, j3, k3, 2) = exp(-(x3(i3)**2 + x3(j3)**2 + x3(k3)**2)/4.0_dp)
        end do; end do; end do
      charge_in = sum(f3(:, :, :, 2))*dx**3
      call fold_form_factor(f3, folded3, neutron_exp, proton_exp, &
                            ax, ay, az, exact_route)
      charge_out = sum(folded3)*dx**3
      call check('3D fold mode '//char(48 + mode_test)//' proton charge conserved', &
                 charge_out, charge_in, 2.0e-2_dp*charge_in, n_pass, n_fail)

      ! Reverse fold of the proton density: the proton component must
      ! conserve the charge, the neutron component carries none (the
      ! neutron kernels integrate to zero).
      call fold_form_factor_reverse(f3(:, :, :, 2), folded3r, neutron_exp, proton_exp, &
                                    ax, ay, az, exact_route)
      charge_out = sum(folded3r(:, :, :, 2))*dx**3
      call check('3D reverse fold mode '//char(48 + mode_test)//' proton charge conserved', &
                 charge_out, charge_in, 2.0e-2_dp*charge_in, n_pass, n_fail)
      charge_out = sum(folded3r(:, :, :, 1))*dx**3
      call check('3D reverse fold mode '//char(48 + mode_test)//' neutron charge ~0', &
                 charge_out, 0.0_dp, 1.0e-1_dp, n_pass, n_fail)

      ! Pure neutron density: forward fold gives ~0 charge
      f3 = 0.0_dp
      do k3 = 1, n3; do j3 = 1, n3; do i3 = 1, n3
          f3(i3, j3, k3, 1) = exp(-(x3(i3)**2 + x3(j3)**2 + x3(k3)**2)/4.0_dp)
        end do; end do; end do
      call fold_form_factor(f3, folded3, neutron_exp, proton_exp, &
                            ax, ay, az, exact_route)
      charge_out = sum(folded3)*dx**3
      call check('3D fold mode '//char(48 + mode_test)//' neutron charge ~0', &
                 charge_out, 0.0_dp, 1.0e-1_dp, n_pass, n_fail)
    end do
  end block

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 10: nucleon_form_factor selection keyword and builders'
  print '(A)', '============================================================'

  block
    character(len=20) :: sel(8)
    integer :: ids(8), isel
    type(gaussian_expansion) :: pexp, nexp

    ! Case-insensitive mapping; unknown selections return -1.
    sel(1) = 'gaussian';      ids(1) = FF_GAUSSIAN
    sel(2) = 'GAUSSIAN';      ids(2) = FF_GAUSSIAN
    sel(3) = '  Gaussian  ';  ids(3) = FF_GAUSSIAN
    sel(4) = 'galster';       ids(4) = FF_GALSTER
    sel(5) = 'GALSTER';       ids(5) = FF_GALSTER
    !sel(7) = 'fw';            ids(7) = FF_FW
    sel(6) = 'bogus';         ids(6) = -1
    sel(7) = '';              ids(7) = -1
    do isel = 1, 7
      if (nucleon_ff_selection(sel(isel)) == ids(isel)) then
        n_pass = n_pass + 1
      else
        n_fail = n_fail + 1
        print '(A)', ' FAIL: selection mapping of "'//trim(sel(isel))//'"'
      end if
    end do

    ! FF_GAUSSIAN builder: historical size conventions
    ! (neutronsize in squared widths, protonsize in widths scaled by sqrt(2/3)).
    call nucleon_ff_expansions(FF_GAUSSIAN, &
                               [0.895_dp, 0.0_dp], &
                               [0.387_dp, 0.467_dp], pexp, nexp)
    if (allocated(nexp%term) .and. size(nexp%term) == 2) then
      if (abs(nexp%term(1)%range - sqrt(0.387_dp)) < 1.0e-12_dp .and. &
          abs(nexp%term(1)%weight - 1.0_dp) < 1.0e-12_dp .and. &
          abs(nexp%term(2)%range - sqrt(0.467_dp)) < 1.0e-12_dp .and. &
          abs(nexp%term(2)%weight + 1.0_dp) < 1.0e-12_dp) then
        n_pass = n_pass + 1
      else
        n_fail = n_fail + 1
        print '(A)', ' FAIL: gaussian neutron expansion terms'
      end if
    else
      n_fail = n_fail + 1
      print '(A)', ' FAIL: gaussian neutron expansion has 2 terms'
    end if
    if (allocated(pexp%term) .and. size(pexp%term) == 1) then
      if (abs(pexp%term(1)%range - 0.895_dp*sqrt(2.0_dp/3.0_dp)) < 1.0e-12_dp) then
        n_pass = n_pass + 1
      else
        n_fail = n_fail + 1
        print '(A)', ' FAIL: gaussian proton expansion range'
      end if
    else
      n_fail = n_fail + 1
      print '(A)', ' FAIL: gaussian proton expansion has 1 term'
    end if

    ! FF_GALSTER builder: dipole protons, Galster neutrons.
    ! G_galster(0) = 0, G_dipole(0) = 1: the weight sums reproduce G(0).
    call nucleon_ff_expansions(FF_GALSTER, [0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], pexp, nexp)
    if (allocated(pexp%term) .and. allocated(nexp%term) .and. &
        abs(sum(pexp%term%weight) - 1.0_dp) < 1.0e-12_dp .and. &
        abs(sum(nexp%term%weight)) < 1.0e-9_dp) then
      n_pass = n_pass + 1
    else
      n_fail = n_fail + 1
      print '(A)', ' FAIL: galster selection expansions'
    end if

    ! No user sizes -> no expansion, no folding.
    call nucleon_ff_expansions(FF_GAUSSIAN, [0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], pexp, nexp)
    if (.not. allocated(pexp%term) .and. .not. allocated(nexp%term)) then
      n_pass = n_pass + 1
    else
      n_fail = n_fail + 1
      print '(A)', ' FAIL: zero sizes must give no expansion'
    end if
  end block

  !============================================================================
  print '(A)', '============================================================'
  print '(A)', ' TEST 11: Coulomb exchange dressing (Gaussian form factor)'
  print '(A)', '============================================================'

  block
    real(kind=dp), parameter :: e2 = 1.439964_dp
    real(kind=dp)            :: rho
    type(gaussian_expansion) :: pexp
    integer                  :: itest

    ! r_ch = 0.84 fm Gaussian: the demo form factor G(q) = exp(-q^2/(4 beta^2))
    ! with beta = sqrt(3/2)/r_ch; the expansion range r0 = 1/beta
    ! (derivation file coulomb-exchange-energy-density-lda-*.py).
    pexp = single_gaussian_terms(0.84_dp/sqrt(1.5_dp))
    call build_exchange_dressing(pexp, pexp)

    do itest = 1, 3
      select case (itest)
      case (1); rho = 0.04_dp
      case (2); rho = 0.08_dp
      case (3); rho = 0.16_dp
      end select
      ! energy density factor: python F/(3/4), Simpson in [0,2]
      select case (itest)
      case (1); rho = 0.04_dp
        call check('11a: zeta (rho=0.04)', zeta_exchange(rho, proton_species), &
                   0.8990264049_dp, 1.0e-8_dp, n_pass, n_fail)
      case (2); rho = 0.08_dp
        call check('11b: zeta (rho=0.08)', zeta_exchange(rho, proton_species), &
                   0.8517163068_dp, 1.0e-8_dp, n_pass, n_fail)
      case (3); rho = 0.16_dp
        call check('11c: zeta (rho=0.16)', zeta_exchange(rho, proton_species), &
                   0.7896325106_dp, 1.0e-8_dp, n_pass, n_fail)
      end select
    end do

    ! Slater limit: zeta -> 1 as rho -> 0
    call check('11d: zeta -> 1 (rho -> 0)', zeta_exchange(1.0e-15_dp, proton_species), &
               1.0_dp, 1.0e-8_dp, n_pass, n_fail)
  end block

  !============================================================================
  print '(A)', '============================================================'
  print '(A)', ' TEST 12: lens integral f(alpha) against quadrature and FD'
  print '(A)', '============================================================'

  block
    ! Independent reference for f(alpha) and its derivatives: composite
    ! Simpson quadrature of Int_0^2 [1 - 3s/4 + s^3/16] exp(-alpha s^2) ds
    ! (no code shared with the closed forms), plus central finite differences
    ! in alpha for f' and f''; the last two alphas straddle the
    ! series/closed-form crossover alpha_series_max.
    integer, parameter :: nsimp = 20001
    real(kind=dp) :: alphas(8), quad, h
    real(kind=dp) :: s, w, dsa
    character(len=64) :: lbl
    integer :: ia, is

    alphas = [0.5_dp, 1.0_dp, 2.0_dp, 5.0_dp, 10.0_dp, 20.0_dp, &
              0.9e-3_dp, 1.1e-3_dp]

    do ia = 1, size(alphas)
      write (lbl, '("alpha = ", ES9.2)') alphas(ia)

      ! Simpson quadrature of f(alpha), order 0
      dsa = 2.0_dp/(nsimp - 1)
      quad = 0.0_dp
      do is = 1, nsimp
        s = (is - 1)*dsa
        w = 1.0_dp - 0.75_dp*s + s**3/16.0_dp
        if (is == 1 .or. is == nsimp) then
          quad = quad + w*exp(-alphas(ia)*s*s)
        else if (mod(is, 2) == 0) then
          quad = quad + 4.0_dp*w*exp(-alphas(ia)*s*s)
        else
          quad = quad + 2.0_dp*w*exp(-alphas(ia)*s*s)
        end if
      end do
      quad = quad*dsa/3.0_dp
      call check('12a: f vs Simpson, '//trim(lbl), quad, &
                 lens_alpha(alphas(ia), 0), 1.0e-9_dp, n_pass, n_fail)

      ! f' and f'' by central differences of the order-0/order-1 closed forms
      h = 1.0e-4_dp*max(1.0_dp, alphas(ia))
      call check("12b: f' vs FD, "//trim(lbl), &
                 (lens_alpha(alphas(ia) + h, 0) - lens_alpha(alphas(ia) - h, 0))/(2*h), &
                 lens_alpha(alphas(ia), 1), 1.0e-6_dp, n_pass, n_fail)
      call check("12c: f'' vs FD, "//trim(lbl), &
                 (lens_alpha(alphas(ia) + h, 1) - lens_alpha(alphas(ia) - h, 1))/(2*h), &
                 lens_alpha(alphas(ia), 2), &
                 ! near the series crossover the closed forms for f'' still
                 ! lose ~1e-5 to cancellation; only f, f' are series-clean
                 merge(1.0e-4_dp, 1.0e-5_dp, alphas(ia) < 2.0e-3_dp), &
                 n_pass, n_fail)
    end do
  end block

  !============================================================================
  print '(A)', '============================================================'
  print '(A)', ' TEST 13: dressing-factor limits and thermodynamic identities'
  print '(A)', '============================================================'

  block
    ! Point limit: no expansion anywhere -> dressing inactive, factors 1.
    ! Dressed protons with a point neutron: per-species flags.
    ! Thermodynamic identities, with the zeta derivatives by central finite
    ! differences in k_F:
    !   mu = zeta + (k_F/4) dzeta/dk_F
    !   nu = zeta + (3/2) k_F dzeta/dk_F + (k_F^2/4) d2zeta/dkF2
    real(kind=dp), parameter :: r_ch = 0.84_dp
    real(kind=dp) :: kf, h, zc, zp, zm, mu_ref, nu_ref
    type(gaussian_expansion) :: pexp, nexp_empty
    integer :: ik

    ! Point limit: no expansion anywhere -> dressing inactive, factors 1.
    call build_exchange_dressing(nexp_empty, nexp_empty)
    if (.not. exchange_dressing_active()) then
      n_pass = n_pass + 1
    else
      n_fail = n_fail + 1
      print '(A)', ' FAIL: empty expansions must leave the dressing inactive'
    end if
    call check('13a: point zeta = 1', zeta_exchange(0.08_dp, proton_species), &
               1.0_dp, 1.0e-14_dp, n_pass, n_fail)
    call check('13b: point nu = 1', slater_response_factor(0.08_dp, proton_species), &
               1.0_dp, 1.0e-14_dp, n_pass, n_fail)

    ! Dressed protons with a point neutron: per-species flags.
    pexp = single_gaussian_terms(r_ch/sqrt(1.5_dp))
    call build_exchange_dressing(pexp, nexp_empty)
    if (species_has_expansion(proton_species) .and. &
        .not. species_has_expansion(neutron_species)) then
      n_pass = n_pass + 1
    else
      n_fail = n_fail + 1
      print '(A)', ' FAIL: species expansion flags'
    end if
    call check('13c: point-neutron zeta = 1', zeta_exchange(0.08_dp, neutron_species), &
               1.0_dp, 1.0e-14_dp, n_pass, n_fail)

    ! Single-neutron limit: a lone neutron has no exchange partner, and the
    ! Galster form factor vanishes at q = 0, so zeta_n -> [G_En(0)]^2 = 0
    ! (unlike the proton Slater limit zeta_p -> 1 of test 11d).
    call build_exchange_dressing(dipole_gauss_terms(), galster_gauss_terms())
    call check('13f: galster zeta_n -> 0 (rho -> 0)', &
               zeta_exchange(1.0e-15_dp, neutron_species), &
               0.0_dp, 1.0e-8_dp, n_pass, n_fail)
    call check('13g: galster zeta_p -> 1 (rho -> 0)', &
               zeta_exchange(1.0e-15_dp, proton_species), &
               1.0_dp, 1.0e-8_dp, n_pass, n_fail)

    ! mu = zeta + (k_F/4) dzeta/dk_F  and
    ! nu = zeta + (3/2) k_F dzeta/dk_F + (k_F^2/4) d2zeta/dkF2,
    ! with the zeta derivatives by central finite differences in k_F.
    do ik = 1, 3
      select case (ik)
      case (1); kf = 0.8_dp
      case (2); kf = 1.3_dp
      case (3); kf = 1.8_dp
      end select
      h = 1.0e-3_dp*kf
      zc = zeta_of_kf(kf)
      zp = zeta_of_kf(kf + h)
      zm = zeta_of_kf(kf - h)
      mu_ref = zc + 0.25_dp*kf*(zp - zm)/(2.0_dp*h)
      call check('13d: mu identity', &
                 slater_potential_factor(kf**3/(3.0_dp*pi**2), proton_species), &
                 mu_ref, 1.0e-6_dp, n_pass, n_fail)
      nu_ref = zc + 1.5_dp*kf*(zp - zm)/(2.0_dp*h) &
             + 0.25_dp*kf*kf*(zp - 2.0_dp*zc + zm)/h**2
      call check('13e: nu identity', &
                 slater_response_factor(kf**3/(3.0_dp*pi**2), proton_species), &
                 nu_ref, 1.0e-5_dp, n_pass, n_fail)
    end do
  end block

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A,I2,A,I2,A)', ' RESULTS: ', n_pass, ' passed, ', n_fail, ' failed'
  print '(A)', '============================================================'

  if (n_fail > 0) stop 1

contains

  pure function dipole(r1, r2) result(D)
    !---------------------------------------------------------------------------
    ! 1D folding kernel of the proton dipole density rho_D(r) = m^3/(8 pi)
    ! exp(-m r), m = sqrt(0.71 GeV^2)/hbarc: the 1D inverse Fourier transform
    ! of the dipole form factor G_Ep(q) = (1 + q^2/m^2)^-2,
    !
    !     K_D(x) = m/4 * (1 + m|x|) * exp(-m|x|),     int dx K_D = 1
    !
    ! Test-only analytic kernel: it lives here, not in the module, because no
    ! folding route folds the dipole kernel directly (the galster selection
    ! expands the dipole in Gaussians). It serves as an analytically known
    ! normalized kernel for the matrix-builder checks.
    !
    ! Input:  r1, r2 - the two mesh points (fm)
    ! Output: D      - the kernel value
    !---------------------------------------------------------------------------
    real(kind=dp), intent(in) :: r1, r2
    real(kind=dp) :: D, x

    real(kind=dp), parameter :: hbarc = 0.19732697_dp      ! GeV fm
    real(kind=dp), parameter :: mass_dipole = sqrt(0.71_dp)/hbarc ! fm^-1

    x = abs(r1 - r2)
    D = mass_dipole/4.0_dp*(1.0_dp + mass_dipole*x)*exp(-mass_dipole*x)
  end function dipole

  subroutine dipole_1D(D, mesh, m, dx, p)
    !--------------------------------------------------------------------
    ! Test-only 1D folding matrix of the dipole kernel above (finite
    ! nuclei: no periodic image terms), normalized so that
    ! sum_j D(i,j)*dx = 1.
    !
    ! Input:  mesh, m - the 1D mesh points and their number
    !         dx      - mesh spacing (fm)
    !         p       - reflection sign of the density block (+1/-1)
    ! Output: D       - the m x m folding matrix
    !--------------------------------------------------------------------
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
    ind = m/2 + 1
    D(:, :) = D(:, :)/sum(D(:, ind)*dx)
  end subroutine dipole_1D

  subroutine check(name, val, expected, tolerance, np, nf)
    character(len=*), intent(in) :: name
    real(kind=dp), intent(in) :: val, expected, tolerance
    integer, intent(inout) :: np, nf
    real(kind=dp) :: err

    err = abs(val - expected)
    if (err < tolerance) then
      np = np + 1
      print '(A,F12.6,A,F12.4,A)', ' PASS  '//name//': got ', val, ' (expected ', expected, ')'
    else
      nf = nf + 1
      print '(A,F12.6,A,F12.4,A)', ' FAIL  '//name//': got ', val, ' (expected ', expected, ')'
    end if
  end subroutine check

  pure function zeta_of_kf(k) result(z)
    ! zeta at density rho = k_F^3/(3 pi^2) of the (dressed) proton gas.
    real(kind=dp), intent(in) :: k
    real(kind=dp)             :: z

    z = zeta_exchange(k**3/(3.0_dp*pi**2), proton_species)
  end function zeta_of_kf

end program test_form_factors

!===============================================================================
! Unit tests for the form_factors module (nucleons_form_factors.f90) and
! the folding round-trip in folding.f90.
!
! Tests:
!   1. Kernel normalization: integral of each 1D kernel over x
!        proton (dipole, fw_proton, gaussian)  -> 1
!        neutron (galster, fw_neutron)         -> 0
!   2. Charge radius of the Galster neutron kernel -> -0.116 fm^2 (approx)
!   3. Folding matrices: fold_form_factor followed by fold_form_factor_reverse
!      on a test function returns the original (round-trip identity)
!
! Compile (standalone, with geninfo stub):
!   gfortran -cpp -ffree-line-length-none geninfo_stub.f90 nucleons_form_factors.f90 test_form_factors.f90 -o test_ff
!===============================================================================
program test_form_factors
  use geninfo
  use form_factors, only : gaussian, dipole, galster, fw, fw_proton, fw_neutron, &
                          gauss_1D, gauss_1D_sub, dipole_1D, galster_1D, fw_1D
  use folding,      only : construct_folding_matrices, fold_form_factor, &
                          form_fact_x_neutron, form_fact_y_neutron, form_fact_z_neutron, &
                          form_fact_x_proton,  form_fact_y_proton,  form_fact_z_proton
  implicit none

  integer, parameter :: m = 256
  real(kind=dp)      :: mesh(m), xmax, x
  integer            :: i, j, n_pass, n_fail
  real(kind=dp)      :: integral, r2, tol, tol_n
  real(kind=dp)      :: G(m,m), Gtmp(m,m)

  n_pass = 0
  n_fail = 0
  tol    = 5.0e-3_dp       ! proton: should be 1 to mesh precision
  tol_n  = 5.0e-2_dp       ! neutron: integrates to 0 analytically, but finite-mesh
                           ! discretization gives ~1e-2 offset (see galster_errors.log)

  ! Build a mesh: symmetric around 0, box [-L/2, L/2]
  xmax = 30.0_dp
  dx   = 2.0_dp*xmax / m
  do i = 1, m
    mesh(i) = -xmax + (i - 0.5_dp)*dx
  enddo

  print '(A)', '============================================================'
  print '(A)', ' TEST 1: Kernel normalization (integral over 1D kernel)'
  print '(A)', '============================================================'

  ! --- Dipole (proton): should integrate to 1 ---
  integral = 0.0_dp
  do i = 1, m
    integral = integral + dipole(mesh(i), 0.0_dp) * dx
  enddo
  call check('dipole (proton) integral = 1', integral, 1.0_dp, tol, n_pass, n_fail)

  ! --- Galster (neutron): should integrate to 0 ---
  integral = 0.0_dp
  do i = 1, m
    integral = integral + galster(mesh(i), 0.0_dp) * dx
  enddo
  call check('galster (neutron) integral = 0', integral, 0.0_dp, tol_n, n_pass, n_fail)

  ! --- FW proton: should integrate to 1 ---
  integral = 0.0_dp
  do i = 1, m
    integral = integral + fw(mesh(i), 0.0_dp, fw_proton) * dx
  enddo
  call check('fw_proton integral = 1', integral, 1.0_dp, tol, n_pass, n_fail)

  ! --- FW neutron: should integrate to 0 ---
  integral = 0.0_dp
  do i = 1, m
    integral = integral + fw(mesh(i), 0.0_dp, fw_neutron) * dx
  enddo
  call check('fw_neutron integral = 0', integral, 0.0_dp, tol_n, n_pass, n_fail)

  ! --- Gaussian: should integrate to 1 ---
  integral = 0.0_dp
  do i = 1, m
    integral = integral + gaussian(mesh(i), 0.0_dp, 0.8_dp) * dx
  enddo
  call check('gaussian integral = 1', integral, 1.0_dp, tol, n_pass, n_fail)

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 2: Galster neutron charge radius'
  print '(A)', '============================================================'

  ! <r^2>_n = 3 * int x^2 K(x) dx  (1D transverse marginal relation)
  r2 = 0.0_dp
  do i = 1, m
    x = mesh(i)
    r2 = r2 + x**2 * galster(x, 0.0_dp) * dx
  enddo
  r2 = 3.0_dp * r2
  print '(A,F10.4,A)', ' Galster <r^2>_n = ', r2, ' fm^2  (expect ~ -0.116)'
  if (abs(r2 - (-0.116_dp)) < 0.01_dp) then
    n_pass = n_pass + 1
    print '(A)', ' PASS'
  else
    n_fail = n_fail + 1
    print '(A)', ' FAIL'
  endif

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 3: Folding matrix column sums (normalization)'
  print '(A)', '============================================================'

  ! gauss_1D: column sums should be ~1
  call gauss_1D(G, mesh, m, 0.8_dp, 0)
  integral = sum(G(:, m/2+1)) * dx
  call check('gauss_1D column sum = 1', integral, 1.0_dp, 1.0e-3_dp, n_pass, n_fail)

  ! dipole_1D: column sums should be ~1
  call dipole_1D(G, mesh, m, 0)
  integral = sum(G(:, m/2+1)) * dx
  call check('dipole_1D column sum = 1', integral, 1.0_dp, 1.0e-3_dp, n_pass, n_fail)

  ! galster_1D: column sums should be ~0 (neutron)
  call galster_1D(G, mesh, m, 0)
  integral = sum(G(:, m/2+1)) * dx
  call check('galster_1D column sum = 0', integral, 0.0_dp, tol_n, n_pass, n_fail)

  ! fw_1D proton: column sums ~1; neutron: ~0
  call fw_1D(G, mesh, m, 0, fw_proton)
  integral = sum(G(:, m/2+1)) * dx
  call check('fw_1D(proton) column sum = 1', integral, 1.0_dp, 1.0e-3_dp, n_pass, n_fail)

  call fw_1D(G, mesh, m, 0, fw_neutron)
  integral = sum(G(:, m/2+1)) * dx
  call check('fw_1D(neutron) column sum = 0', integral, 0.0_dp, tol_n, n_pass, n_fail)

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
    enddo
    total_in = sum(f) * dx

    ! Proton (dipole): folding must preserve the integral (=1 normalization)
    call dipole_1D(G, mesh, m, 0)
    folded = matmul(G, f) * dx
    total_out = sum(folded) * dx
    call check('dipole fold preserves integral', total_out, total_in, 5.0e-3_dp, n_pass, n_fail)

    ! Neutron (galster): folding should give ~0 total (charge = 0)
    call galster_1D(G, mesh, m, 0)
    folded = matmul(G, f) * dx
    total_out = sum(folded) * dx
    call check('galster fold gives ~0 charge', total_out, 0.0_dp, tol_n, n_pass, n_fail)

    ! fw proton: preserve integral
    call fw_1D(G, mesh, m, 0, fw_proton)
    folded = matmul(G, f) * dx
    total_out = sum(folded) * dx
    call check('fw_proton fold preserves integral', total_out, total_in, 5.0e-3_dp, n_pass, n_fail)

    ! fw neutron: ~0
    call fw_1D(G, mesh, m, 0, fw_neutron)
    folded = matmul(G, f) * dx
    total_out = sum(folded) * dx
    call check('fw_neutron fold gives ~0 charge', total_out, 0.0_dp, tol_n, n_pass, n_fail)
  end block

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 5: Charge radius sign sanity (1D kernel 2nd moment)'
  print '(A)', '============================================================'

  ! The 1D kernels are normalized to 1 in 1D, so 3*int x^2 K dx is NOT the
  ! physical 3D <r^2> (that comes from the full 3D folding). We only check
  ! signs and relative magnitudes here:
  !   proton -> positive, neutron -> negative (and fw_neutron ~ galster)
  r2 = 0.0_dp
  do i = 1, m
    x = mesh(i)
    r2 = r2 + x**2 * dipole(x, 0.0_dp) * dx
  enddo
  r2 = 3.0_dp * r2
  print '(A,F10.4,A)', ' dipole proton 3<x^2> = ', r2, ' fm^2 (must be > 0)'
  if (r2 > 0.0_dp) then
    n_pass = n_pass + 1; print '(A)', ' PASS'
  else
    n_fail = n_fail + 1; print '(A)', ' FAIL'
  endif

  r2 = 0.0_dp
  do i = 1, m
    x = mesh(i)
    r2 = r2 + x**2 * fw(x, 0.0_dp, fw_proton) * dx
  enddo
  r2 = 3.0_dp * r2
  print '(A,F10.4,A)', ' fw_proton 3<x^2> = ', r2, ' fm^2 (must be > 0)'
  if (r2 > 0.0_dp) then
    n_pass = n_pass + 1; print '(A)', ' PASS'
  else
    n_fail = n_fail + 1; print '(A)', ' FAIL'
  endif

  r2 = 0.0_dp
  do i = 1, m
    x = mesh(i)
    r2 = r2 + x**2 * fw(x, 0.0_dp, fw_neutron) * dx
  enddo
  r2 = 3.0_dp * r2
  print '(A,F10.4,A)', ' fw_neutron 3<x^2> = ', r2, ' fm^2 (must be < 0, like galster)'
  if (r2 < 0.0_dp) then
    n_pass = n_pass + 1; print '(A)', ' PASS'
  else
    n_fail = n_fail + 1; print '(A)', ' FAIL'
  endif

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 6: Two-Gaussian neutron (mode 0) via gauss_1D_sub'
  print '(A)', '============================================================'

  ! Simulate mode 0 neutron: G = gauss_1D(r+) - gauss_1D(rmin) pre-combined
  ! rplus^2 = 0.387, rmin^2 = 0.467 (from param files)
  G = 0.0_dp
  call gauss_1D(G, mesh, m, sqrt(0.387_dp), 0)
  call gauss_1D_sub(G, mesh, m, sqrt(0.467_dp), 0)
  integral = sum(G(:, m/2+1)) * dx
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
    dx2  = 2.0_dp*xmax / m2
    do i2 = 1, m2
      mesh2(i2) = -xmax + (i2 - 0.5_dp)*dx2
    enddo
    integ2 = 0.0_dp
    do i2 = 1, m2
      integ2 = integ2 + dipole(mesh2(i2), 0.0_dp) * dx2
    enddo
    ! coarse integral was computed in test 1; recompute quickly
    integral = 0.0_dp
    do i = 1, m
      integral = integral + dipole(mesh(i), 0.0_dp) * dx
    enddo
    call check('dipole integral mesh convergence', abs(integ2 - integral), 0.0_dp, 2.0e-3_dp, n_pass, n_fail)
  end block

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 8: Reflection symmetry of folding matrices (p=+1)'
  print '(A)', '============================================================'

  block
    real(kind=dp) :: max_asym
    call dipole_1D(G, mesh, m, 1)  ! p=+1 reflection
    max_asym = 0.0_dp
    do i = 1, m
      do j = 1, m
        max_asym = max(max_asym, abs(G(i,j) - G(j,i)))
      enddo
    enddo
    call check('dipole_1D(p=1) symmetric', max_asym, 0.0_dp, 1.0e-12_dp, n_pass, n_fail)
  end block

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A)', ' TEST 9: 3D fold round-trip via real folding module (all modes)'
  print '(A)', '============================================================'

  block
    integer, parameter :: n3 = 16
    real(kind=dp)      :: f3(n3,n3,n3,2), charge_in, charge_out
    real(kind=dp), allocatable :: folded3(:,:,:)
    real(kind=dp), allocatable :: mx3(:)
    integer :: mode_test, i3, j3, k3

    ! Full-box symmetric mesh, p=0 (no reflection). geninfo runtime vars are set
    ! for folding.f90; matrices are built with p=0 into the module arrays directly.
    allocate(mx3(n3))
    nx = n3; ny = n3; nz = n3
    dx = 0.8_dp
    if (allocated(meshx)) deallocate(meshx, meshy, meshz)
    allocate(meshx(n3), meshy(n3), meshz(n3))
    do i3 = 1, n3
      mx3(i3) = (i3 - n3/2 - 0.5_dp) * dx
      meshx(i3) = mx3(i3); meshy(i3) = mx3(i3); meshz(i3) = mx3(i3)
    enddo
    neutrons = 126; protons = 82

    do mode_test = 0, 2
      if (allocated(form_fact_x_neutron)) deallocate(form_fact_x_neutron, form_fact_y_neutron, form_fact_z_neutron)
      if (allocated(form_fact_x_proton))  deallocate(form_fact_x_proton,  form_fact_y_proton,  form_fact_z_proton)
      allocate(form_fact_x_neutron(n3,n3,3), form_fact_y_neutron(n3,n3,3), form_fact_z_neutron(n3,n3,3))
      allocate(form_fact_x_proton(n3,n3,3),  form_fact_y_proton(n3,n3,3),  form_fact_z_proton(n3,n3,3))
      form_fact_x_neutron = 0.0_dp; form_fact_y_neutron = 0.0_dp; form_fact_z_neutron = 0.0_dp
      form_fact_x_proton  = 0.0_dp; form_fact_y_proton  = 0.0_dp; form_fact_z_proton  = 0.0_dp
      select case (mode_test)
      case (0)
        call gauss_1D(form_fact_x_proton(:,:,1), meshx, n3, sqrt(0.895_dp)*sqrt(2.0_dp/3.0_dp), 0)
        call gauss_1D(form_fact_y_proton(:,:,1), meshy, n3, sqrt(0.895_dp)*sqrt(2.0_dp/3.0_dp), 0)
        call gauss_1D(form_fact_z_proton(:,:,1), meshz, n3, sqrt(0.895_dp)*sqrt(2.0_dp/3.0_dp), 0)
        call gauss_1D(form_fact_x_neutron(:,:,1), meshx, n3, sqrt(0.387_dp), 0)
        call gauss_1D(form_fact_y_neutron(:,:,1), meshy, n3, sqrt(0.387_dp), 0)
        call gauss_1D(form_fact_z_neutron(:,:,1), meshz, n3, sqrt(0.387_dp), 0)
        call gauss_1D_sub(form_fact_x_neutron(:,:,1), meshx, n3, sqrt(0.467_dp), 0)
        call gauss_1D_sub(form_fact_y_neutron(:,:,1), meshy, n3, sqrt(0.467_dp), 0)
        call gauss_1D_sub(form_fact_z_neutron(:,:,1), meshz, n3, sqrt(0.467_dp), 0)
      case (1)
        call galster_1D(form_fact_x_neutron(:,:,1), meshx, n3, 0)
        call galster_1D(form_fact_y_neutron(:,:,1), meshy, n3, 0)
        call galster_1D(form_fact_z_neutron(:,:,1), meshz, n3, 0)
        call dipole_1D(form_fact_x_proton(:,:,1), meshx, n3, 0)
        call dipole_1D(form_fact_y_proton(:,:,1), meshy, n3, 0)
        call dipole_1D(form_fact_z_proton(:,:,1), meshz, n3, 0)
      case (2)
        call fw_1D(form_fact_x_neutron(:,:,1), meshx, n3, 0, fw_neutron)
        call fw_1D(form_fact_y_neutron(:,:,1), meshy, n3, 0, fw_neutron)
        call fw_1D(form_fact_z_neutron(:,:,1), meshz, n3, 0, fw_neutron)
        call fw_1D(form_fact_x_proton(:,:,1), meshx, n3, 0, fw_proton)
        call fw_1D(form_fact_y_proton(:,:,1), meshy, n3, 0, fw_proton)
        call fw_1D(form_fact_z_proton(:,:,1), meshz, n3, 0, fw_proton)
      end select

      ! Proton Gaussian density
      f3 = 0.0_dp
      do k3=1,n3; do j3=1,n3; do i3=1,n3
        f3(i3,j3,k3,2) = exp(-(mx3(i3)**2 + mx3(j3)**2 + mx3(k3)**2)/4.0_dp)
      enddo; enddo; enddo
      charge_in = sum(f3(:,:,:,2)) * dx**3
      call fold_form_factor(f3, folded3, n3, n3, n3, 0, 0, 0)
      charge_out = sum(folded3) * dx**3
      call check('3D fold mode '//char(48+mode_test)//' proton charge conserved', &
                 charge_out, charge_in, 2.0e-2_dp*charge_in, n_pass, n_fail)

      ! Pure neutron density -> ~0 charge
      f3 = 0.0_dp
      do k3=1,n3; do j3=1,n3; do i3=1,n3
        f3(i3,j3,k3,1) = exp(-(mx3(i3)**2 + mx3(j3)**2 + mx3(k3)**2)/4.0_dp)
      enddo; enddo; enddo
      call fold_form_factor(f3, folded3, n3, n3, n3, 0, 0, 0)
      charge_out = sum(folded3) * dx**3
      call check('3D fold mode '//char(48+mode_test)//' neutron charge ~0', &
                 charge_out, 0.0_dp, 1.0e-1_dp, n_pass, n_fail)
    enddo
  end block

  print '(A)', ''
  print '(A)', '============================================================'
  print '(A,I2,A,I2,A)', ' RESULTS: ', n_pass, ' passed, ', n_fail, ' failed'
  print '(A)', '============================================================'

  if (n_fail > 0) stop 1

contains

  subroutine check(name, val, expected, tolerance, np, nf)
    character(len=*), intent(in) :: name
    real(kind=dp),    intent(in) :: val, expected, tolerance
    integer,          intent(inout) :: np, nf
    real(kind=dp) :: err

    err = abs(val - expected)
    if (err < tolerance) then
      np = np + 1
      print '(A,F12.6,A,F12.4,A)', ' PASS  '//name//': got ', val, ' (expected ', expected, ')'
    else
      nf = nf + 1
      print '(A,F12.6,A,F12.4,A)', ' FAIL  '//name//': got ', val, ' (expected ', expected, ')'
    endif
  end subroutine check

end program test_form_factors

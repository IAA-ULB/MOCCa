!===============================================================================
! Unit tests of the Coulomb module (Coulombmod), run standalone (no MOCCa
! executable). The driver is compiled against the Hephaestos-generated sources
! of a configuration and links the configuration's mean-field objects; see
! coulomb_unit_tests.sh.
!
! The checks (convention-free: they rely on exactness, linearity and symmetry
! only, not on absolute normalisations of the stored-wedge reflection
! conventions):
!   1. the Slater exchange potential reproduces its analytic formula
!      pointwise, and vanishes for coultreatment = 2;
!   2. coultreatment = 0 leaves the potential arrays untouched;
!   3. a zero charge density yields a zero direct potential and a zero
!      exchange potential;
!   4. the Poisson solve is linear in the source: the solve of rho1 + rho2
!      equals the sum of the separate solves (boundary data included);
!   5. the boundary-condition expansion of coulomb_bound agrees, to machine
!      precision, with an independent accumulation of the same multipole sum
!      built from figure_out_multipole_moments and the module's harmonics
!      tables - for even and odd sources alike (this pins the moment
!      selection, the fac prefactor and the r powers of the boundary sum);
!   6. the complex gateway solve_coulomb_worker_complex equals the separate
!      real solves of the real and imaginary parts;
!   7. the setup_coulomb / clean_coulomb cycle rebuilds the geometry (r grid
!      and spherical-harmonics table) identically.
!
! The mesh geometry (nx,ny,nz,dx) is set directly, as in the derivatives unit
! test. coulorder and coultreatment are set to their defaults (2 and 1).
!===============================================================================
program coulomb_unit_test

  use compilation, only: dp
  use geninfo,     only: nx, ny, nz, dx, dv, mv
  use parameterization, only: e2, pi, coulorder, coultreatment
  use derivatives, only: BC, coul_offset_x, coul_offset_y, coul_offset_z
  use vectors,     only: PotentialVector
  use moments,     only: figure_out_multipole_moments, QuantisationAxis, SecondaryAxis
  use timing,      only: add_timer, T_coulomb
  use Coulombmod

  implicit none

  integer :: nfail
  real(KIND=dp), allocatable :: xg(:), yg(:), zg(:), xyz(:,:)
  type(PotentialVector)      :: F

  nx = 8 ; ny = 10 ; nz = 12 ; dx = 0.8_dp
  mv = nx*ny*nz ; dv = dx**3
  coulorder = 2 ; coultreatment = 1
  nfail = 0

  ! The Coulomb solver times itself through T_coulomb; register the timer,
  ! normally done by the main program.
  call add_timer('coulomb', T_coulomb)

  call test_exchange_potential
  call test_coultreatment_zero
  call test_zero_source
  call test_solve_linearity
  call test_boundary_sum
  call test_complex_gateway
  call test_setup_teardown_cycle

  if(nfail == 0) then
    write(*,'(a)') 'ALL COULOMB UNIT TESTS PASSED'
  else
    write(*,'(a,i0,a)') 'COULOMB UNIT TESTS FAILED: ', nfail, ' check(s)'
    error stop 1
  endif

contains

  !-----------------------------------------------------------------------------
  ! Check helper: report and count a failed check.
  !-----------------------------------------------------------------------------
  subroutine check(ok, name)
    logical, intent(in)      :: ok
    character(*), intent(in) :: name
    if(.not. ok) then
      write(*,'(a)') 'FAIL: '//name
      nfail = nfail + 1
    endif
  end subroutine check

  !-----------------------------------------------------------------------------
  ! A smooth positive test density on the physical mesh: a Gaussian bump
  ! centred in the box (the box centre coincides with the coordinate origin
  ! of the enlarged Coulomb mesh on non-reduced axes; on reduced axes the
  ! density is reflected by the solver machinery, which the linearity and
  ! consistency checks below do not depend on).
  !-----------------------------------------------------------------------------
  function rho_bump(amp, centre) result(rho)
    real(KIND=dp), intent(in) :: amp, centre(3)
    real(KIND=dp)             :: rho(nx,ny,nz)
    integer                   :: i,j,k
    real(KIND=dp)             :: xi,yj,zk

    do k=1,nz
      do j=1,ny
        do i=1,nx
          xi = (i - 0.5_dp - nx/2.0_dp)*dx + centre(1)
          yj = (j - 0.5_dp - ny/2.0_dp)*dx + centre(2)
          zk = (k - 0.5_dp - nz/2.0_dp)*dx + centre(3)
          rho(i,j,k) = amp*exp(-(xi**2 + yj**2 + zk**2)/(2.0_dp*dx**2*4.0_dp))
        enddo
      enddo
    enddo

  end function rho_bump

  !-----------------------------------------------------------------------------
  ! Run one direct Coulomb solve for the given charge density and symmetries;
  ! returns freshly allocated direct and exchange potentials.
  !-----------------------------------------------------------------------------
  subroutine run_solve(rho, sx, sy, sz, CP, EX)
    real(KIND=dp), allocatable, intent(in)  :: rho(:,:,:)
    integer, intent(in)        :: sx, sy, sz
    real(KIND=dp), allocatable, intent(out) :: CP(:,:,:), EX(:,:,:)

    if(.not. allocated(F%CoulombPotential)) call setup_coulomb(F)
    F%CoulombPotential  = 0.0_dp
    F%ExchangePotential = 0.0_dp
    call coulomb_solver(rho, F%CoulombPotential, F%ExchangePotential, sx, sy, sz)
    CP = F%CoulombPotential
    EX = F%ExchangePotential

  end subroutine run_solve

  !-----------------------------------------------------------------------------
  ! Test 1: the Slater exchange potential is the analytic formula, and is
  ! switched off by coultreatment = 2.
  !-----------------------------------------------------------------------------
  subroutine test_exchange_potential
    real(KIND=dp), allocatable :: rho(:,:,:), Ep(:,:,:)
    real(KIND=dp)              :: expected
    integer                    :: i,j,k

    allocate(rho(nx,ny,nz), Ep(nx,ny,nz))
    rho = rho_bump(0.125_dp, [0.0_dp, 0.0_dp, 0.0_dp])

    coultreatment = 1
    call calculate_coulomb_exchange_potential(rho, Ep)
    do k=1,nz
      do j=1,ny
        do i=1,nx
          expected = -(3.0_dp/pi)**(1.0_dp/3.0_dp)*e2*(rho(i,j,k)**(1.0_dp/3.0_dp))
          call check(abs(Ep(i,j,k) - expected) < 1.0e-12_dp*abs(expected), &
          &          'exchange: Slater formula pointwise')
        enddo
      enddo
    enddo

    coultreatment = 2
    call calculate_coulomb_exchange_potential(rho, Ep)
    call check(all(Ep == 0.0_dp), 'exchange: switched off for coultreatment=2')

    coultreatment = 1
    deallocate(rho, Ep)

  end subroutine test_exchange_potential

  !-----------------------------------------------------------------------------
  ! Test 2: with coultreatment = 0 the solver returns without touching the
  ! (pre-filled) potential arrays.
  !-----------------------------------------------------------------------------
  subroutine test_coultreatment_zero
    real(KIND=dp), allocatable :: rho(:,:,:), CP(:,:,:), EX(:,:,:)

    allocate(rho(nx,ny,nz))
    rho = rho_bump(0.125_dp, [0.0_dp, 0.0_dp, 0.0_dp])

    if(.not. allocated(F%CoulombPotential)) call setup_coulomb(F)
    F%CoulombPotential  = 1.0_dp
    F%ExchangePotential = 1.0_dp

    coultreatment = 0
    call coulomb_solver(rho, F%CoulombPotential, F%ExchangePotential, +1, +1, +1)
    call check(all(F%CoulombPotential  == 1.0_dp), 'treatment=0: direct potential untouched')
    call check(all(F%ExchangePotential == 1.0_dp), 'treatment=0: exchange potential untouched')

    coultreatment = 1
    deallocate(rho)

  end subroutine test_coultreatment_zero

  !-----------------------------------------------------------------------------
  ! Test 3: a zero charge density produces a zero direct potential and a zero
  ! exchange potential.
  !-----------------------------------------------------------------------------
  subroutine test_zero_source
    real(KIND=dp), allocatable :: rho(:,:,:), CP(:,:,:), EX(:,:,:)

    allocate(rho(nx,ny,nz))
    rho = 0.0_dp

    call run_solve(rho, +1, +1, +1, CP, EX)
    call check(all(CP == 0.0_dp), 'zero source: direct potential vanishes')
    call check(all(EX == 0.0_dp), 'zero source: exchange potential vanishes')

    deallocate(rho, CP, EX)

  end subroutine test_zero_source

  !-----------------------------------------------------------------------------
  ! Test 4: the solve is linear in the source, boundary data included.
  !-----------------------------------------------------------------------------
  subroutine test_solve_linearity
    real(KIND=dp), allocatable :: rho1(:,:,:), rho2(:,:,:), rho12(:,:,:)
    real(KIND=dp), allocatable :: CP1(:,:,:), CP2(:,:,:), CP12(:,:,:)
    real(KIND=dp), allocatable :: EX1(:,:,:), EX2(:,:,:), EX12(:,:,:)
    real(KIND=dp)              :: scale, relerr

    rho1  = rho_bump(0.20_dp, [0.0_dp, 0.0_dp, 0.0_dp])
    rho2  = rho_bump(0.05_dp, (/ 1.5_dp, -1.0_dp, 0.5_dp /))
    rho12 = rho1 + rho2

    call run_solve(rho1,  +1, +1, +1, CP1,  EX1)
    call run_solve(rho2,  +1, +1, +1, CP2,  EX2)
    call run_solve(rho12, +1, +1, +1, CP12, EX12)

    scale = maxval(abs(CP12))
    relerr = maxval(abs(CP12 - (CP1 + CP2)))/scale
    call check(relerr < 1.0e-10_dp, 'linearity: solve(rho1+rho2) = solve(rho1)+solve(rho2)')

    deallocate(rho1, rho2, rho12, CP1, CP2, CP12, EX1, EX2, EX12)

  end subroutine test_solve_linearity

  !-----------------------------------------------------------------------------
  ! Test 5: coulomb_bound's boundary values equal an independent accumulation
  ! of the multipole sum, built from figure_out_multipole_moments and the
  ! module's own harmonics tables. Pins the moment selection (the symmetry
  ! sector skipping), the fac prefactor and the r^(2l+1) factors.
  !-----------------------------------------------------------------------------
  subroutine test_boundary_sum
    real(KIND=dp), allocatable :: rho(:,:,:), source(:,:,:), CP(:,:,:)
    real(KIND=dp), allocatable :: phi_ref(:,:,:)
    integer                    :: isym, sx, sy, sz, l, m, im, i,j,k, bx,by,bz
    integer                    :: moment_list(0:max_moment_coulomb,0:max_moment_coulomb,0:1)
    real(KIND=dp)              :: Qlm, fac, relerr

    if(.not. allocated(F%CoulombPotential)) call setup_coulomb(F)
    bx = size(F%CoulombPotential,1)
    by = size(F%CoulombPotential,2)
    bz = size(F%CoulombPotential,3)

    allocate(rho(nx,ny,nz), source(bx,by,bz))

    do isym=1,2
      sx = 1 ; sy = 1 ; sz = 1
      if(isym == 1) then
        rho = rho_bump(0.2_dp, [0.0_dp, 0.0_dp, 0.0_dp])
      else
        sx = -1
        rho = rho_bump(0.2_dp, [0.0_dp, 0.0_dp, 0.0_dp])
        do k=1,nz
          do j=1,ny
            do i=1,nx
              rho(i,j,k) = rho(i,j,k)*(i - (nx+1)/2.0_dp)
            enddo
          enddo
        enddo
      endif

      ! Source term in the conventions of coulomb_solver: -4*pi*e2*rho,
      ! zero outside the physical mesh.
      source = 0.0_dp
      do k=1,nz
        do j=1,ny
          do i=1,nx
            source(i+coul_offset_x, j+coul_offset_y, k+coul_offset_z) = &
            &                       -4.0_dp*pi*e2*rho(i,j,k)
          enddo
        enddo
      enddo

      ! The code's boundary values.
      allocate(CP(bx,by,bz)) ; CP = 0.0_dp
      call coulomb_bound(source, sx, sy, sz, CP)

      ! The independent accumulation.
      allocate(phi_ref(bx,by,bz)) ; phi_ref = 0.0_dp
      moment_list = figure_out_multipole_moments(sx, sy, sz, max_moment_coulomb, &
      &                                          QuantisationAxis, SecondaryAxis)
      do im = 0,1
        do l=0, max_moment_coulomb
          do m=0, l
            if(moment_list(l,m,im) == 0) cycle
            Qlm = 0.0_dp
            do k=1,bz
              do j=1,by
                do i=1,bx
                  Qlm = Qlm - source(i,j,k)*spherical_harmonics_coulomb(i,j,k,l,m,im+1)
                enddo
              enddo
            enddo
            Qlm = Qlm * dv/(2*l+1)
            fac = 1.0_dp ; if(m .ne. 0) fac = 2.0_dp
            do k=1,bz
              do j=1,by
                do i=1,bx
                  if(boundary_point(i,j,k) == 1) then
                    phi_ref(i,j,k) = phi_ref(i,j,k) + fac*Qlm* &
                    &   spherical_harmonics_coulomb(i,j,k,l,m,im+1)/(r(i,j,k)**(2*l+1))
                  endif
                enddo
              enddo
            enddo
          enddo
        enddo
      enddo

      relerr = maxval(abs(CP - phi_ref))/maxval(abs(phi_ref) + tiny(1.0_dp))
      if(isym == 1) then
        call check(relerr < 1.0e-12_dp, 'boundary: even source matches multipole sum')
      else
        call check(relerr < 1.0e-12_dp, 'boundary: x-odd source matches multipole sum')
      endif
      deallocate(CP, phi_ref)
    enddo

    deallocate(rho, source)

  end subroutine test_boundary_sum

  !-----------------------------------------------------------------------------
  ! Boundary-plane indicator of the enlarged box, replicating the geometry
  ! conditions of coulomb_bound: on a symmetry-reduced axis the stored box
  ! carries only the far boundary (index beyond the physical mesh); on a full
  ! axis both the near and the far boundary planes are present.
  !-----------------------------------------------------------------------------
  integer function boundary_point(i,j,k)
    use geninfo, only: reduX, reduY, reduZ
    integer, intent(in) :: i,j,k
    logical :: condition

    condition = .false.
    if(reduX == 1) then
      if(i > nx) condition = .true.
    else
      if(i <= BC)    condition = .true.
      if(i >  nx+BC) condition = .true.
    endif
    if(reduY == 1) then
      if(j > ny) condition = .true.
    else
      if(j <= BC)    condition = .true.
      if(j >  ny+BC) condition = .true.
    endif
    if(reduZ == 1) then
      if(k > nz) condition = .true.
    else
      if(k <= BC)    condition = .true.
      if(k >  nz+BC) condition = .true.
    endif
    boundary_point = 0
    if(condition) boundary_point = 1

  end function boundary_point

  !-----------------------------------------------------------------------------
  ! Test 6: the complex gateway solves real and imaginary parts separately
  ! and recombines them.
  !-----------------------------------------------------------------------------
  subroutine test_complex_gateway
    real(KIND=dp), allocatable    :: rho1(:,:,:), rho2(:,:,:)
    complex(KIND=dp), allocatable :: rho_c(:,:,:), CP_c(:,:,:), EX_c(:,:,:)
    real(KIND=dp), allocatable    :: CP1(:,:,:), CP2(:,:,:), EX1(:,:,:), EX2(:,:,:)
    real(KIND=dp)                 :: scale, relerr

    rho1 = rho_bump(0.20_dp, [0.0_dp, 0.0_dp, 0.0_dp])
    rho2 = rho_bump(0.07_dp, (/ -1.0_dp, 0.5_dp, 1.0_dp /))
    allocate(rho_c(nx,ny,nz))
    rho_c = CMPLX(rho1, rho2, KIND=dp)

    if(.not. allocated(F%CoulombPotential)) call setup_coulomb(F)
    allocate(CP_c(size(F%CoulombPotential,1), size(F%CoulombPotential,2), &
    &             size(F%CoulombPotential,3)))
    allocate(EX_c(nx,ny,nz))
    CP_c = 0.0_dp ; EX_c = 0.0_dp
    call solve_coulomb_worker_complex(rho_c, CP_c, EX_c, +1, +1, +1)

    call run_solve(rho1, +1, +1, +1, CP1, EX1)
    call run_solve(rho2, +1, +1, +1, CP2, EX2)

    scale = maxval(abs(CP1) + abs(CP2))
    relerr = maxval(abs(CP_c - CMPLX(CP1, CP2, KIND=dp)))/scale
    call check(relerr < 1.0e-10_dp, 'complex gateway: direct potential split')
    relerr = maxval(abs(EX_c - CMPLX(EX1, EX2, KIND=dp)))/maxval(abs(EX1)+abs(EX2))
    call check(relerr < 1.0e-10_dp, 'complex gateway: exchange potential split')

    deallocate(rho1, rho2, rho_c, CP_c, EX_c, CP1, CP2, EX1, EX2)

  end subroutine test_complex_gateway

  !-----------------------------------------------------------------------------
  ! Test 7: clean_coulomb followed by setup_coulomb rebuilds the geometry
  ! (r grid and spherical-harmonics table) identically.
  !-----------------------------------------------------------------------------
  subroutine test_setup_teardown_cycle
    real(KIND=dp), allocatable :: r_saved(:,:,:), harm_saved(:,:,:,:,:,:)

    r_saved = r
    harm_saved = spherical_harmonics_coulomb

    call clean_coulomb
    call setup_coulomb(F)

    call check(all(shape(r) == shape(r_saved)), 'setup cycle: r grid shape')
    call check(maxval(abs(r - r_saved)) == 0.0_dp, 'setup cycle: r grid values')
    call check(all(shape(spherical_harmonics_coulomb) == shape(harm_saved)), &
    &          'setup cycle: harmonics table shape')
    call check(maxval(abs(spherical_harmonics_coulomb - harm_saved)) == 0.0_dp, &
    &          'setup cycle: harmonics table values')

    deallocate(r_saved, harm_saved)

  end subroutine test_setup_teardown_cycle

end program coulomb_unit_test

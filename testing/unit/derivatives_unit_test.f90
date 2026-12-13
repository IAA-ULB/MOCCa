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
!===============================================================================
! Unit test of the derivatives module, standalone: links only compilation,
! geninfo, derivatives and its submodule derivatives_fd (see
! testing/unit/derivatives_unit_tests.sh for the build).
!
! Checks:
!  1. initialize_fd_laplacian(order), order 1-4: sets BC == order, and the
!     clean/init cycle is repeatable.
!  2. coulomb_laplacian of a quadratic x^2+y^2+z^2 on the enlarged Coulomb
!     box: exactly 6 on every plane the stencil covers (machine precision),
!     for the interior (Dirichlet) path and for the reflected planes of
!     symmetry-reduced axes.
!  3. coulomb_laplacian of a linear function: exactly 0 on the covered
!     planes (including the odd-reflection treatment, sx=-1).
!  4. The Lagrange derivatives of an even Gaussian exp(-r^2/2): first
!     derivative and laplacian agree with the analytic results to 2e-3
!     (spectral accuracy of the Lagrange mesh).
!  5. The Kronecker-product inverse Laplacian (added with the feature): for
!     every sector combination allowed by the reduX/reduY/reduZ of the
!     configuration, applying derive_inv_lap after derive_lap returns the
!     input to 1e-11 relative.
!  6. The Kronecker-product pseudo-inverse of the finite-difference Coulomb
!     laplacian (added with the feature), all discretisation orders 1-4 and
!     every sector combination: coulomb_laplacian applied to the embedded
!     result of coulomb_inv_laplacian returns the input to 1e-10 relative
!     (the input minus its mean in periodic builds, where the constant zero
!     mode is dropped and the result is mean-zero).
!  7. Benchmark on a production-sized mesh: the direct Coulomb solve (the
!     pseudo-inverse path now wired into coulomb_solver) against the
!     iterative conjugate-gradient reference below, at the production
!     precision 1e-12/dx^3, with wall-clock timings of both.
!
! The mesh geometry (nx,ny,nz,dx) is set directly; the coordinate convention
! (half-box shifted on reduced axes) is taken from geninfo's inimesh.
!===============================================================================
program derivatives_unit_test

  use compilation, only: dp
  use geninfo,     only: nx, ny, nz, dx, pi, reduX, reduY, reduZ, inimesh,   &
&                        mv, dv
  use derivatives
#if(USE_Periodic==0)
  use preconditioning
#endif
  use timing,       only: add_timer, T_der_kernel

  implicit none

  integer :: nfail
  real(KIND=dp), allocatable :: xg(:), yg(:), zg(:), xyz(:,:)

#if(USE_Periodic>0)
  ! Periodic stencils of order 4 need at least 2*4+1 points per axis; the
  ! small default mesh below underflows them.
  nx = 12 ; ny = 14 ; nz = 16 ; dx = 0.8_dp
#else
  nx = 6 ; ny = 8 ; nz = 10 ; dx = 0.8_dp
#endif
  nfail = 0

  call inilag
  call inimesh(xg, yg, zg, nx, ny, nz, xyz, 0.0_dp, 0.0_dp, 0.0_dp)
  ! The flat-vector inverse laplacian times itself; register its timer.
  call add_timer('derive kernel', T_der_kernel)
  call test_fd_init
  call test_fd_polynomials
  call test_lagrange_gaussian
#if(USE_Periodic>0)
  ! The Lagrange Kronecker inverse is not implemented for periodic
  ! configurations (it errors out by design); only its non-periodic round
  ! trip is meaningful.
#else
  call test_inv_laplacian
#endif
  call test_extension
  call test_fd_inv_laplacian

  !---------------------------------------------------------------------------
  ! Benchmark on a production-sized mesh: resize, rebuild, compare the
  ! direct Coulomb solve against the conjugate-gradient reference.
  !---------------------------------------------------------------------------
  call clean_derivatives
  deallocate(xg, yg, zg, xyz)
  nx = 26 ; ny = 26 ; nz = 26 ; dx = 0.5_dp
  call inilag
  call inimesh(xg, yg, zg, nx, ny, nz, xyz, 0.0_dp, 0.0_dp, 0.0_dp)
  mv = nx*ny*nz ; dv = dx**3
  call test_coulomb_solver_benchmark
#if(USE_Periodic==0)
  call test_precondition_potential
#endif

  call clean_derivatives

  if(nfail == 0) then
    write(*,'(a)') 'ALL DERIVATIVES UNIT TESTS PASSED'
  else
    write(*,'(a,i0,a)') 'DERIVATIVES UNIT TESTS FAILED: ', nfail, ' check(s)'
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
  ! Test 1: the clean/init cycle of the finite-difference stencil sets the
  ! boundary-point count of the enlarged Coulomb box to the stencil order.
  !-----------------------------------------------------------------------------
  subroutine test_fd_init
    integer :: order

    do order=1,4
      call clean_fd_laplacian
      call initialize_fd_laplacian(order)
#if(USE_Periodic>0)
      ! Periodic builds need no boundary points: BC is forced to 0.
      call check(BC == 0, 'fd init: BC == 0 (periodic)')
#else
      call check(BC == order, 'fd init: BC == order')
#endif
    enddo
    call clean_fd_laplacian

  end subroutine test_fd_init

  !-----------------------------------------------------------------------------
  ! Tests 2 & 3: the finite-difference Coulomb laplacian is exact on
  ! polynomials up to degree 2 on every plane the stencil covers
  ! (non-periodic builds). Periodic builds wrap the stencil around the box,
  ! where those polynomials are not periodic; there the check is that the
  ! laplacian annihilates the constant on every plane - i.e. that every row,
  ! wraps included, carries a stencil that sums to zero.
  !-----------------------------------------------------------------------------
  subroutine test_fd_polynomials
    integer          :: order, i,j,k, bx,by,bz, ox,oy,oz
    real(KIND=dp)    :: xi,yj,zk, err_q, err_l
    real(KIND=dp), allocatable :: f(:,:,:), lq(:,:,:), ll(:,:,:)

    do order=1,4
      call clean_fd_laplacian
      call initialize_fd_laplacian(order)

      ! Geometry of the enlarged box, as set by setup_coulomb
      coul_offset_x = BC ; coul_offset_y = BC ; coul_offset_z = BC
      if(reduX == 1) coul_offset_x = 0
      if(reduY == 1) coul_offset_y = 0
      if(reduZ == 1) coul_offset_z = 0

      bx = nx + BC + coul_offset_x
      by = ny + BC + coul_offset_y
      bz = nz + BC + coul_offset_z
      allocate(f(bx,by,bz), lq(bx,by,bz), ll(bx,by,bz))

#if(USE_Periodic>0)
      f = 1.0_dp
      lq = coulomb_laplacian(f, +1, +1, +1)
      err_q = maxval(abs(lq))
      call check(err_q < 1.0e-12_dp, 'fd laplacian of the constant == 0 (periodic)')
#else

      ! Box coordinates: half-box offset on reduced axes (the symmetry plane
      ! sits between index 0 and 1), BC boundary points on the others.
      do k=1,bz
        do j=1,by
          do i=1,bx
            xi = (i - coul_offset_x - 0.5_dp)*dx
            yj = (j - coul_offset_y - 0.5_dp)*dx
            zk = (k - coul_offset_z - 0.5_dp)*dx
            f(i,j,k)  = xi*xi + yj*yj + zk*zk          ! quadratic
          enddo
        enddo
      enddo
      lq = coulomb_laplacian(f, +1, +1, +1)

      ! Linear function, odd under reflection on the reduced axes
      do k=1,bz
        do j=1,by
          do i=1,bx
            xi = (i - coul_offset_x - 0.5_dp)*dx
            f(i,j,k)  = xi
          enddo
        enddo
      enddo
      ll = coulomb_laplacian(f, -1, +1, +1)

      ! Planes covered by the stencil: all of them on a reduced axis, the
      ! interior planes (1+BC .. nx+BC) on a full-line axis.
      err_q = 0.0_dp ; err_l = 0.0_dp
      do k=covered_lo(reduZ),nz+coul_offset_z
        do j=covered_lo(reduY),ny+coul_offset_y
          do i=covered_lo(reduX),nx+coul_offset_x
            err_q = max(err_q, abs(lq(i,j,k) - 6.0_dp))
            err_l = max(err_l, abs(ll(i,j,k)))
          enddo
        enddo
      enddo
      call check(err_q < 1.0e-10_dp, 'fd laplacian of x^2+y^2+z^2 == 6')
      call check(err_l < 1.0e-10_dp, 'fd laplacian of x == 0')
#endif

      deallocate(f, lq, ll)
    enddo
    call clean_fd_laplacian

  end subroutine test_fd_polynomials

  ! First plane covered by the finite-difference stencil on an axis.
  function covered_lo(redu)
    integer :: covered_lo
    integer, intent(in) :: redu
    if(redu == 1) then
      covered_lo = 1
    else
      covered_lo = BC + 1
    endif
  end function covered_lo

  !-----------------------------------------------------------------------------
  ! Test 4: spectral accuracy of the Lagrange derivatives on an even
  ! Gaussian, exp(-r^2/2), whose laplacian is (r^2-3) exp(-r^2/2).
  !-----------------------------------------------------------------------------
  subroutine test_lagrange_gaussian
    integer          :: i,j,k, px,py,pz
    real(KIND=dp)    :: r2, err_x, err_l
    real(KIND=dp), allocatable, target :: f(:,:,:), fx(:,:,:), lf(:,:,:)

    allocate(f(nx,ny,nz), fx(nx,ny,nz), lf(nx,ny,nz))
    do k=1,nz
      do j=1,ny
        do i=1,nx
          r2 = xg(i)**2 + yg(j)**2 + zg(k)**2
          f(i,j,k) = exp(-0.5_dp*r2)
        enddo
      enddo
    enddo

    ! The Gaussian is even: parity quantum number +1 on a reduced axis,
    ! no symmetry quantum number on a full-line axis.
    px = sector_parity(reduX) ; py = sector_parity(reduY) ; pz = sector_parity(reduZ)

    call derive_X(f, px, fx)
    err_x = 0.0_dp
    do k=1,nz
      do j=1,ny
        do i=1,nx
          err_x = max(err_x, abs(fx(i,j,k) + xg(i)*f(i,j,k)))
        enddo
      enddo
    enddo
    call check(err_x < 2.0e-3_dp, 'derive_X of exp(-r^2/2) vs analytic')

    call derive_lap(f, px,py,pz, lf)
    err_l = 0.0_dp
    do k=1,nz
      do j=1,ny
        do i=1,nx
          r2 = xg(i)**2 + yg(j)**2 + zg(k)**2
          err_l = max(err_l, abs(lf(i,j,k) - (r2 - 3.0_dp)*f(i,j,k)))
        enddo
      enddo
    enddo
    call check(err_l < 2.0e-3_dp, 'derive_lap of exp(-r^2/2) vs analytic')

    deallocate(f, fx, lf)

  end subroutine test_lagrange_gaussian

  ! Parity quantum number of an even function on an axis with the given
  ! symmetry reduction.
  function sector_parity(redu)
    integer :: sector_parity
    integer, intent(in) :: redu
    if(redu == 1) then
      sector_parity = +1
    else
      sector_parity = 0
    endif
  end function sector_parity

  !-----------------------------------------------------------------------------
  ! Test 5: the Kronecker-product inverse Laplacian inverts the discrete
  ! Laplacian: derive_lap after derive_inv_lap returns the input. Run for
  ! every sector combination the configuration allows: both parities on a
  ! reduced axis, no quantum number (full-line operator, sector slot 1) on a
  ! full-line one.
  !-----------------------------------------------------------------------------
  subroutine test_inv_laplacian
    integer          :: px,py,pz, ipx,ipy,ipz, i,j,k
    real(KIND=dp)    :: fnorm, err, tol
    real(KIND=dp), allocatable, target :: f(:,:,:), g(:,:,:), f2(:,:,:)

    allocate(f(nx,ny,nz), g(nx,ny,nz), f2(nx,ny,nz))

    ! Deterministic pseudo-random input, roughly O(1).
    do k=1,nz
      do j=1,ny
        do i=1,nx
          f(i,j,k) = sin(1.7_dp*i + 0.9_dp*j + 1.3_dp*k) * exp(-0.1_dp*(i+j+k))
        enddo
      enddo
    enddo
    fnorm = maxval(abs(f))

    tol = 1.0e-11_dp
    do ipx = 1,2
     do ipy = 1,2
      do ipz = 1,2
          px = parities(reduX,ipx) ; py = parities(reduY,ipy) ; pz = parities(reduZ,ipz)
          call derive_inv_lap(f, px,py,pz, g)
          call derive_lap(g, px,py,pz, f2)
          err = maxval(abs(f2 - f)) / fnorm
          call check(err < tol, &
              'inv_lap/lap round trip, sector'//trim(sector_name(px))//trim(sector_name(py))//trim(sector_name(pz)))
      enddo
     enddo
    enddo

    deallocate(f, g, f2)

  end subroutine test_inv_laplacian

  ! The parities derivable on an axis with the given symmetry reduction:
  ! both parities when reduced, the full-line sector (quantum number 0)
  ! twice on a full-line axis.
  function parities(redu, which)
    integer :: parities
    integer, intent(in) :: redu, which
    if(redu == 1) then
      parities = 3 - 2*which    ! which=1 -> -1, which=2 -> +1
    else
      parities = 0
    endif
  end function parities

  function sector_name(p)
    character(3) :: sector_name
    integer, intent(in) :: p
    write(sector_name,'(i3)') p
  end function sector_name

  !-----------------------------------------------------------------------------
  ! Test 6: the Kronecker-product pseudo-inverse of the finite-difference
  ! Coulomb laplacian inverts the interior fd operator: coulomb_laplacian
  ! applied to the embedded result returns the input. In periodic builds the
  ! constant zero mode is dropped, so the round trip returns the input minus
  ! its mean and the result itself is mean-zero.
  !-----------------------------------------------------------------------------
  !-----------------------------------------------------------------------------
  ! Band-limited extension machinery: the Galerkin projection round trip and
  ! the spectral accuracy of the extended fine-mesh values.
  !-----------------------------------------------------------------------------
  subroutine test_extension
    integer          :: i,j,k, sx, sy, sz
    real(KIND=dp)    :: err, sig, r2, integral, int_exact
    real(KIND=dp), allocatable :: f(:,:,:), ff(:,:,:), g(:,:,:), fb(:,:,:)

    sig = 2.5_dp
    allocate(f(nx,ny,nz), g(2*nx,2*ny,2*nz), fb(nx,ny,nz))

    ! Round trip on an arbitrary (hence band-limited) mesh function, per
    ! sector combination: restrict o extend = identity. On reduced axes the
    ! fine grid is interlaced with (not nested in) the coarse one, so the
    ! identity is checked through the restriction operator.
    do sx = -1, 1
     do sy = -1, 1
      do sz = -1, 1
        do k=1,nz
          do j=1,ny
            do i=1,nx
              f(i,j,k) = cos(0.37_dp*i + 1.1_dp*j - 0.6_dp*k)              &
&                      * sin(0.9_dp*i - 0.2_dp*j + 0.8_dp*k)
            enddo
          enddo
        enddo
        ff = extend_3D(f, sx, sy, sz)
        fb = restrict_3D(ff, sx, sy, sz)
        err = 0.0_dp
        do k=1,nz
          do j=1,ny
            do i=1,nx
              err = max(err, abs(fb(i,j,k) - f(i,j,k)))
            enddo
          enddo
        enddo
        call check(err < 1.0e-12_dp,                                       &
&            'extension/restriction round trip, sector'//trim(sector_name(sx))//trim(sector_name(sy))//trim(sector_name(sz)))
      enddo
     enddo
    enddo

    ! Spectral accuracy of the extension: the fine-mesh values of a
    ! well-resolved Gaussian match the analytic function. The checks below
    ! assume all-reduced axes (fine points at (p-1/2)*dx/2 from the
    ! reflection plane, mesh covering one octant).
    if(reduX == 1 .and. reduY == 1 .and. reduZ == 1) then
      sig = 1.2_dp
      do k=1,nz
        do j=1,ny
          do i=1,nx
            f(i,j,k) = exp(-(xg(i)**2 + yg(j)**2 + zg(k)**2)/(2*sig**2))
          enddo
        enddo
      enddo
      ff = extend_3D(f, +1, +1, +1)
      err = 0.0_dp
      do k=1,2*nz
        do j=1,2*ny
          do i=1,2*nx
            r2 = ((i-0.5_dp)*dx/2)**2 + ((j-0.5_dp)*dx/2)**2               &
&                + ((k-0.5_dp)*dx/2)**2
            err = max(err, abs(ff(i,j,k) - exp(-r2/(2*sig**2))))
          enddo
        enddo
      enddo
      call check(err < 5.0e-3_dp, 'extension of a Gaussian is spectrally accurate')

      ! The Galerkin projection removes the product aliasing: the fine-mesh
      ! quadrature of psi^2 matches the octant integral of the Gaussian
      ! squared (the extension is an isometry, so this equals the coarse
      ! quadrature of f^2 up to the product aliasing the extension removes).
      ff = extend_3D(f, +1, +1, +1)**2
      integral = sum(ff)*(dx/2)**3
      int_exact = (sqrt(pi)*sig)**3/8.0_dp
      err = abs(integral - int_exact)
      call check(err < 1.0e-3_dp*int_exact,                                   &
&              'Galerkin quadrature of an extended density product is exact')
    endif

    deallocate(f, g, fb)
  end subroutine test_extension

  subroutine test_fd_inv_laplacian
    integer          :: order, i,j,k, bx,by,bz, ox,oy,oz
    integer          :: px,py,pz, ipx,ipy,ipz
    real(KIND=dp)    :: fnorm, err, fmean, gmean
    real(KIND=dp), allocatable :: f(:,:,:), f2(:,:,:), g(:,:,:)
    real(KIND=dp), allocatable :: emb(:,:,:), lg(:,:,:)

    do order=1,4
      call clean_fd_laplacian
      call initialize_fd_laplacian(order)

      ! Geometry of the enlarged box, as in test_fd_polynomials
      coul_offset_x = BC ; coul_offset_y = BC ; coul_offset_z = BC
      if(reduX == 1) coul_offset_x = 0
      if(reduY == 1) coul_offset_y = 0
      if(reduZ == 1) coul_offset_z = 0
      ox = coul_offset_x ; oy = coul_offset_y ; oz = coul_offset_z
      bx = nx + BC + ox ; by = ny + BC + oy ; bz = nz + BC + oz

      allocate(f(nx,ny,nz), f2(nx,ny,nz), g(nx,ny,nz))
      allocate(emb(bx,by,bz), lg(bx,by,bz))

      ! Deterministic pseudo-random input, roughly O(1), different from the
      ! input of test 5.
      do k=1,nz
        do j=1,ny
          do i=1,nx
            f(i,j,k) = cos(0.7_dp*i + 2.3_dp*j + 0.5_dp*k)                            &
&                     * sin(1.1_dp*i - 0.3_dp*j + 1.9_dp*k)
          enddo
        enddo
      enddo
      fnorm = maxval(abs(f))
      fmean = sum(f)/real(nx*ny*nz, KIND=dp)

      do ipx = 1,2
       do ipy = 1,2
        do ipz = 1,2
          px = parities(reduX,ipx) ; py = parities(reduY,ipy) ; pz = parities(reduZ,ipz)

          g = coulomb_inv_laplacian(f, px,py,pz)

          ! Embed on the interior, homogeneous Dirichlet planes elsewhere.
          emb = 0.0_dp
          emb(ox+1:ox+nx, oy+1:oy+ny, oz+1:oz+nz) = g
          lg = coulomb_laplacian(emb, px,py,pz)

#if(USE_Periodic>0)
          ! The constant zero mode is dropped: the round trip inverts the
          ! input minus its mean, and the result is mean-zero.
          f2 = f - fmean
          gmean = sum(g)/real(nx*ny*nz, KIND=dp)
          call check(abs(gmean) < 1.0e-10_dp*fnorm,                            &
&             'fd inv_laplacian returns a mean-zero potential')
#else
          f2 = f
#endif

          err = 0.0_dp
          do k=1,nz
            do j=1,ny
              do i=1,nx
                err = max(err, abs(lg(ox+i,oy+j,oz+k) - f2(i,j,k)))
              enddo
            enddo
          enddo
          call check(err < 1.0e-10_dp*fnorm,                                    &
&             'fd inv_lap/lap round trip, order '//trim(sectno(order))//' sector'// &
&             trim(sector_name(px))//trim(sector_name(py))//trim(sector_name(pz)))
        enddo
       enddo
      enddo

      deallocate(f, f2, g, emb, lg)
    enddo
    call clean_fd_laplacian

  end subroutine test_fd_inv_laplacian

  function sectno(o)
    character(1) :: sectno
    integer, intent(in) :: o
    write(sectno,'(i1)') o
  end function sectno

  !-----------------------------------------------------------------------------
  ! Test 7 / benchmark: the direct Coulomb solve - the pseudo-inverse path
  ! wired into coulomb_solver - against the iterative conjugate-gradient
  ! reference, on the production precision prec = 1e-12/dx^3 and a
  ! production-sized mesh. Both solvers see the same discrete system: the
  ! source is the finite-difference laplacian of an analytic potential, the
  ! boundary planes of the reference solution carry the analytic values.
  !
  ! Success: the two solutions agree to the solver precision; the wall-clock
  ! timings of initialization, the CG and the direct solve are printed.
  !-----------------------------------------------------------------------------
  subroutine test_coulomb_solver_benchmark
    integer          :: order, i,j,k, bx,by,bz, ox,oy,oz, rep, iters
    integer          :: tstart, tstop, trate, tmax
    real(KIND=dp)    :: xi,yj,zk, r2, phimax, maxdiff, prec, timing
    real(KIND=dp)    :: t_init, t_cg, t_dir, tightdiff, analytic
    real(KIND=dp)    :: folderr
    real(KIND=dp), allocatable :: phi(:,:,:), source(:,:,:), sol_cg(:,:,:)
    real(KIND=dp), allocatable :: sol_dir(:,:,:), fold(:,:,:), bfold(:,:,:)

    ! coulorder = 2 is the production default.
    order = 2
    call system_clock(tstart, trate, tmax)
    call clean_fd_laplacian
    call initialize_fd_laplacian(order)
    call system_clock(tstop)
    t_init = real(tstop-tstart, KIND=dp)/real(trate, KIND=dp)

    coul_offset_x = BC ; coul_offset_y = BC ; coul_offset_z = BC
    if(reduX == 1) coul_offset_x = 0
    if(reduY == 1) coul_offset_y = 0
    if(reduZ == 1) coul_offset_z = 0
    ox = coul_offset_x ; oy = coul_offset_y ; oz = coul_offset_z
    bx = nx + BC + ox ; by = ny + BC + oy ; bz = nz + BC + oz

    ! Analytic solution: a Gaussian at the symmetry centre; the discrete
    ! source is its finite-difference laplacian on the full box, so the
    ! interior problem has phi as its exact discrete solution.
    allocate(phi(bx,by,bz), source(bx,by,bz), sol_cg(bx,by,bz))
    allocate(sol_dir(bx,by,bz), fold(bx,by,bz), bfold(nx,ny,nz))
    do k=1,bz
      do j=1,by
        do i=1,bx
          xi = (i - ox - 0.5_dp)*dx
          yj = (j - oy - 0.5_dp)*dx
          zk = (k - oz - 0.5_dp)*dx
          r2 = (xi*xi + yj*yj + zk*zk)
          phi(i,j,k) = exp(-0.5_dp*r2)
        enddo
      enddo
    enddo
    source = coulomb_laplacian(phi, +1, +1, +1)
    phimax = maxval(abs(phi))

    prec = 1.0e-12_dp/(dx**3)

    ! Conjugate-gradient reference, cold start, production setup: the
    ! boundary planes carry the Dirichlet data (coulomb_bound's role).
    t_cg = 0.0_dp ; iters = 0
    do rep = 1,3
      sol_cg = 0.0_dp
#if(USE_Periodic==0)
      sol_cg = phi
      sol_cg(ox+1:ox+nx, oy+1:oy+ny, oz+1:oz+nz) = 0.0_dp
#endif
      call system_clock(tstart, trate, tmax)
      call cg_reference(sol_cg, source, +1, +1, +1, 1000, prec, iters)
      call system_clock(tstop)
      timing = real(tstop-tstart, KIND=dp)/real(trate, KIND=dp)
      t_cg = max(t_cg, timing)
    enddo

    ! Cross-check the precomputed boundary fold against a full laplacian
    ! application on the planes-only field, once.
#if(USE_Periodic==0)
    sol_dir = phi
    sol_dir(ox+1:ox+nx, oy+1:oy+ny, oz+1:oz+nz) = 0.0_dp
    fold = coulomb_laplacian(sol_dir, +1, +1, +1)
    bfold = coulomb_boundary_fold(sol_dir)
    folderr = 0.0_dp
    do k=1,nz
      do j=1,ny
        do i=1,nx
          folderr = max(folderr,                                        &
&             abs(fold(ox+i,oy+j,oz+k) - bfold(i,j,k)))
        enddo
      enddo
    enddo
    call check(folderr < 1.0e-12_dp*max(phimax, 1.0_dp),                &
&       'boundary fold matches the full laplacian application')
#endif

    ! Direct solve: the pseudo-inverse path of solve_coulomb_direct, with
    ! the precomputed boundary fold.
    t_dir = 0.0_dp
    do rep = 1,3
      sol_dir = 0.0_dp
#if(USE_Periodic==0)
      sol_dir = phi
#endif
      call system_clock(tstart, trate, tmax)
      sol_dir(ox+1:ox+nx, oy+1:oy+ny, oz+1:oz+nz) =                        &
&       coulomb_inv_laplacian(                                            &
&         source(ox+1:ox+nx, oy+1:oy+ny, oz+1:oz+nz)                      &
&         - coulomb_boundary_fold(sol_dir), +1, +1, +1)
      call system_clock(tstop)
      timing = real(tstop-tstart, KIND=dp)/real(trate, KIND=dp)
      t_dir = max(t_dir, timing)
    enddo

    maxdiff = 0.0_dp
    do k=1,nz
      do j=1,ny
        do i=1,nx
          maxdiff = max(maxdiff,                                           &
&             abs(sol_dir(ox+i,oy+j,oz+k) - sol_cg(ox+i,oy+j,oz+k)))
        enddo
      enddo
    enddo

    ! Reference at tight precision: the direct solve is the exact discrete
    ! solution, so the production-precision difference above is the CG's own
    ! remaining error; the agreement check needs the CG converged down to
    ! the direct solution's level.
    sol_cg = 0.0_dp
#if(USE_Periodic==0)
    sol_cg = phi
    sol_cg(ox+1:ox+nx, oy+1:oy+ny, oz+1:oz+nz) = 0.0_dp
#endif
    call cg_reference(sol_cg, source, +1, +1, +1, 4000, 1.0e-24_dp, iters)

    tightdiff = 0.0_dp
    do k=1,nz
      do j=1,ny
        do i=1,nx
          tightdiff = max(tightdiff,                                       &
&             abs(sol_dir(ox+i,oy+j,oz+k) - sol_cg(ox+i,oy+j,oz+k)))
        enddo
      enddo
    enddo

#if(USE_Periodic==0)
    ! The interior problem's exact discrete solution is phi itself.
    analytic = 0.0_dp
    do k=1,nz
      do j=1,ny
        do i=1,nx
          analytic = max(analytic,                                         &
&             abs(sol_dir(ox+i,oy+j,oz+k) - phi(ox+i,oy+j,oz+k)))
        enddo
      enddo
    enddo
    call check(analytic < 1.0e-11_dp*phimax,                               &
&       'direct Coulomb solve reproduces the analytic solution')
#endif
    call check(tightdiff < 1.0e-9_dp*phimax,                               &
&       'direct Coulomb solve matches the CG reference')

    write(*,'(a)') ''
    write(*,'(a)') ' - - - -  Coulomb solver benchmark  - - - - '
    write(*,'(a,i0,a,i0,a,i0,a,f4.2,a,i0,a)')                              &
&      '  mesh ', nx, 'x', ny, 'x', nz, ', dx = ', dx,                     &
&      ', fd order ', order
    write(*,'(a,es10.3,a)')  '  init (eigendecomposition)  : ', t_init,    &
&      ' s'
    write(*,'(a,i0,a,es10.3,a)') '  conjugate gradient      : ', iters,    &
&      ' iterations, ', t_cg, ' s'
    write(*,'(a,es10.3,a)')   '  direct (pseudo-inverse)  : ', t_dir,      &
&      ' s'
    write(*,'(a,f6.1,a)')     '  speedup                  : ',             &
&      t_cg/max(t_dir, 1.0e-30_dp), ' x'
    write(*,'(a,es10.3,a,es10.3,a)')                                       &
&      '  max |direct - CG|       : ', maxdiff, '  (phi max ', phimax, ')'
    write(*,'(a,es10.3)')                                                 &
&      '  max |direct - tight CG| : ', tightdiff
    write(*,'(a)') ' - - - - - - - - - - - - - - - - - - - - - '

    deallocate(phi, source, sol_cg, sol_dir, fold, bfold)
    call clean_fd_laplacian

  end subroutine test_coulomb_solver_benchmark

  !-----------------------------------------------------------------------------
  ! Iterative conjugate-gradient reference solver of the Coulomb problem: a
  ! transcription of the conjug_grad routine formerly in coulomb.f90,
  ! which the direct pseudo-inverse solve has since replaced. The
  ! iteration count replaces the production iprint reporting.
  !-----------------------------------------------------------------------------
  subroutine cg_reference(Solution, SourceTerm, sx, sy, sz, MaxIteration,   &
&                         Precis, iters)
    integer, intent(in)          :: MaxIteration, sx, sy, sz
    real(KIND=dp), intent(in)    :: SourceTerm(:,:,:)
    real(KIND=dp), intent(inout) :: Solution(:,:,:)
    real(KIND=dp), intent(in)    :: Precis
    integer, intent(out)         :: iters

    integer                       :: iteration
    real(KIND=dp), allocatable    :: p_k(:,:,:), Temp(:,:,:), Residual(:,:,:)
    real(KIND=dp)                 :: PoissonNorm, Integral, a_k, c_k
    real(KIND=dp)                 :: NewPoissonNorm

    allocate(p_k, mold=Solution)
    allocate(Temp, mold=Solution)
    allocate(Residual, mold=Solution)

    Residual = -coulomb_laplacian(Solution, sx, sy, sz)
    Residual = Residual + SourceTerm
    p_k = Residual
    PoissonNorm = sum(Residual**2)

    iters = 0
    if(PoissonNorm == 0.0_dp) return

    do iteration = 1,MaxIteration
      Temp = coulomb_laplacian(p_k, sx, sy, sz)
      Integral = sum(Residual*Temp)
      a_k = PoissonNorm/Integral
      Solution = Solution + a_k*p_k
      Residual = Residual - a_k*Temp
      NewPoissonNorm = sum(Residual**2)
      iters = iteration
      if(NewPoissonNorm <= Precis) exit
      c_k = NewPoissonNorm/PoissonNorm
      PoissonNorm = NewPoissonNorm
      p_k = Residual + c_k*p_k
    enddo

    deallocate(p_k, Temp, Residual)

  end subroutine cg_reference

#if(USE_Periodic==0)
  !-----------------------------------------------------------------------------
  ! Test 8 / benchmark: the preconditioner of the potential mixing,
  ! PreconditionPotential = (B + A*Delta)^-1, now applied directly through
  ! the shifted Kronecker inverse of the Lagrange laplacian. Validated
  ! against the operator round trip (preconoperator after the preconditioner
  ! returns the input) and timed against the conjugate-gradient reference
  ! PreconditionPotentialCG.
  !-----------------------------------------------------------------------------
  subroutine test_precondition_potential
    integer          :: i,j,k, it, rep, tstart, tstop, trate, tmax
    real(KIND=dp)    :: precA, precB, potnorm, rterr, cgdiff, timing
    real(KIND=dp)    :: t_dir, t_cg
    real(KIND=dp), allocatable :: pot(:,:), pdir(:,:), pcg(:,:), chk(:)

    allocate(pot(mv,4), pdir(mv,4), pcg(mv,4), chk(mv))

    ! The parameters of the Kerker preconditioner's inner solve:
    ! B + A*Delta with A = -1/mixstepsize and B = kerker_k0**2.
    precA = -1.0_dp ; precB = 0.25_dp

    pot = 0.0_dp
    do k=1,nz
      do j=1,ny
        do i=1,nx
          pot(i+(j-1)*nx+(k-1)*nx*ny, 1)                                  &
&           = exp(-0.5_dp*(xg(i)**2 + yg(j)**2 + zg(k)**2))               &
&             * cos(0.9_dp*xg(i) + 0.7_dp*yg(j) - 0.4_dp*zg(k))
          pot(i+(j-1)*nx+(k-1)*nx*ny, 2)                                  &
&           = sin(1.3_dp*xg(i) - 0.6_dp*yg(j) + 1.1_dp*zg(k))             &
&             * exp(-0.05_dp*(xg(i)**2 + yg(j)**2 + zg(k)**2))
        enddo
      enddo
    enddo
    potnorm = max(maxval(abs(pot(:,1))), maxval(abs(pot(:,2))))

    ! Direct path: the shifted Kronecker inverse.
    pdir = PreconditionPotential(pot, precA, precB, +1, +1, +1)

    ! Operator round trip: (B + A*Delta) applied to the preconditioned
    ! potential returns the input.
    rterr = 0.0_dp
    do it=1,2
      chk = preconoperator(pdir(:,it), precA, precB, +1, +1, +1)
      do k=1,mv
        rterr = max(rterr, abs(chk(k) - pot(k,it)))
      enddo
    enddo
    call check(rterr < 1.0e-10_dp*potnorm,                                &
&       'preconditioner inverts B + A*Delta')

    ! Agreement with the conjugate-gradient reference, and wall clock.
    pcg = PreconditionPotentialCG(pot, precA, precB, +1, +1, +1)
    cgdiff = max(maxval(abs(pdir(:,1)-pcg(:,1))),                        &
&                maxval(abs(pdir(:,2)-pcg(:,2))))
    call check(cgdiff < 1.0e-6_dp*potnorm,                                &
&       'direct preconditioner matches the CG reference')

    t_dir = 0.0_dp
    do rep=1,3
      call system_clock(tstart, trate, tmax)
      pdir = PreconditionPotential(pot, precA, precB, +1, +1, +1)
      call system_clock(tstop)
      timing = real(tstop-tstart, KIND=dp)/real(trate, KIND=dp)
      t_dir = max(t_dir, timing)
    enddo
    t_cg = 0.0_dp
    do rep=1,3
      call system_clock(tstart, trate, tmax)
      pcg = PreconditionPotentialCG(pot, precA, precB, +1, +1, +1)
      call system_clock(tstop)
      timing = real(tstop-tstart, KIND=dp)/real(trate, KIND=dp)
      t_cg = max(t_cg, timing)
    enddo

    write(*,'(a)') ''
    write(*,'(a)') ' - - -  Preconditioner benchmark  - - - '
    write(*,'(a,i0,a,i0,a,i0,a,f4.2,a)')                                  &
&      '  mesh ', nx, 'x', ny, 'x', nz, ', dx = ', dx,                     &
&      ', B + A*Delta with A = -1, B = 0.25'
    write(*,'(a,es10.3,a)') '  conjugate gradient      : ', t_cg, ' s'
    write(*,'(a,es10.3,a)') '  direct (shifted inv)   : ', t_dir, ' s'
    write(*,'(a,f6.1,a)')   '  speedup                : ',                 &
&      t_cg/max(t_dir, 1.0e-30_dp), ' x'
    write(*,'(a,es10.3,a,es10.3)')                                         &
&      '  round-trip error       : ', rterr, '  CG agreement: ', cgdiff
    write(*,'(a)') ' - - - - - - - - - - - - - - - - - - - - '

    deallocate(pot, pdir, pcg, chk)

  end subroutine test_precondition_potential
#endif

end program derivatives_unit_test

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
!
! The mesh geometry (nx,ny,nz,dx) is set directly; the coordinate convention
! (half-box shifted on reduced axes) is taken from geninfo's inimesh.
!===============================================================================
program derivatives_unit_test

  use compilation, only: dp
  use geninfo,     only: nx, ny, nz, dx, pi, reduX, reduY, reduZ, inimesh
  use derivatives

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
  call test_fd_inv_laplacian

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

end program derivatives_unit_test

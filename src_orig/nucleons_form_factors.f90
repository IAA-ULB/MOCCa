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
 ! All distances are in fm; all kernels are in fm^-1.
 ! All physical parameters are hard-coded below.
 !==============================================================================
 use geninfo,         only : dp, dx

 implicit none

 public :: gaussian, dipole, galster, fw
 public :: fw_proton, fw_neutron
 public :: gauss_1D, dipole_1D, galster_1D, fw_1D, gamma_1D
 public :: gauss_1D_sub, gamma_1D_sub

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
 real(kind=dp), parameter :: mn      = 0.939565379_dp  ! neutron mass, GeV (hardcoded)
 real(kind=dp), parameter :: lambda2 = 0.71_dp                   ! GeV^2
 real(kind=dp), parameter :: A_g     = 1.73_dp
 real(kind=dp), parameter :: B_g     = 5.6_dp

 ! Pole positions in fm^-2 and fm^-1
 real(kind=dp), parameter :: gal_alpha = 4.0_dp*mn**2/(B_g*hbarc**2)
 real(kind=dp), parameter :: gal_beta  = lambda2/hbarc**2
 real(kind=dp), parameter :: gal_ma    = sqrt(gal_alpha)
 real(kind=dp), parameter :: gal_mb    = sqrt(gal_beta)

 ! Partial-fraction coefficients
 real(kind=dp), parameter :: gal_c = -gal_alpha*gal_beta**2/(gal_beta-gal_alpha)**2
 real(kind=dp), parameter :: gal_e =  gal_beta**3/(gal_beta-gal_alpha)

 ! Prefactors of the three terms of the marginal kernel
 real(kind=dp), parameter :: gal_t1 = (A_g/B_g)*gal_c/(2.0_dp*gal_ma)
 real(kind=dp), parameter :: gal_t2 = (A_g/B_g)*gal_c/(2.0_dp*gal_mb)
 real(kind=dp), parameter :: gal_t3 = (A_g/B_g)*gal_e/(4.0_dp*gal_mb**3)

 !------------------------------------------------------------------------------
 ! Friedrich-Walcher 2003: sum of two dipoles + a Gaussian "bump" in Q.
 ! Index 1 = proton, 2 = neutron.
 ! a11, a21 [GeV^2], ab [GeV^-2], Qb, sb [GeV]
 !------------------------------------------------------------------------------
 integer, parameter :: fw_proton  = 1
 integer, parameter :: fw_neutron = 2

 real(kind=dp), parameter :: fw_a10(2) = [  1.041_dp,   1.04_dp ]
 real(kind=dp), parameter :: fw_a11(2) = [  0.765_dp,   1.73_dp ]
 real(kind=dp), parameter :: fw_a20(2) = [ -0.041_dp,  -1.04_dp ]
 real(kind=dp), parameter :: fw_a21(2) = [  6.2_dp,     1.54_dp ]
 real(kind=dp), parameter :: fw_ab(2)  = [ -0.23_dp,    0.23_dp ]
 real(kind=dp), parameter :: fw_Qb(2)  = [  0.07_dp,    0.29_dp ]
 real(kind=dp), parameter :: fw_sb(2)  = [  0.27_dp,    0.20_dp ]

 ! Conversions to fm-based units (done once, at compile time)
 real(kind=dp), parameter :: fw_k1(2)  = sqrt(fw_a11)/hbarc   ! fm^-1
 real(kind=dp), parameter :: fw_k2(2)  = sqrt(fw_a21)/hbarc   ! fm^-1
 real(kind=dp), parameter :: fw_amp(2) = fw_ab*hbarc**2       ! fm^2
 real(kind=dp), parameter :: fw_b(2)   = fw_Qb/hbarc          ! fm^-1
 real(kind=dp), parameter :: fw_s(2)   = fw_sb/hbarc          ! fm^-1

contains

 !==============================================================================
 pure function gaussian(r1, r2, r0) result(G)
  !-----------------------------------------------------------------------------
  ! 1D normalized Gaussian kernel, G = exp[-((r1-r2)/r0)^2] / (r0 sqrt(pi)).
  ! The width r0 depends on the Skyrme/input nucleon size and is therefore a
  ! run-time argument, not a hard-coded parameter.
  !-----------------------------------------------------------------------------
  real(kind=dp), intent(in) :: r1, r2, r0
  real(kind=dp) :: G

  G = exp(-((r1-r2)/r0)**2) / (r0*sqrt(pi_ff))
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

  x = abs(r1-r2)
  D = mass_dipole/4.0_dp * (1.0_dp + mass_dipole*x) * exp(-mass_dipole*x)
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

  x = abs(r1-r2)
  G =  gal_t1 * exp(-gal_ma*x)                                  &
    &- gal_t2 * exp(-gal_mb*x)                                  &
    &+ gal_t3 * (1.0_dp + gal_mb*x) * exp(-gal_mb*x)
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
  endif

  x = abs(r1-r2)

  dip = fw_a10(nucleon)*fw_k1(nucleon)/4.0_dp                          &
      &   * (1.0_dp + fw_k1(nucleon)*x) * exp(-fw_k1(nucleon)*x)       &
      &   + fw_a20(nucleon)*fw_k2(nucleon)/4.0_dp                      &
      &   * (1.0_dp + fw_k2(nucleon)*x) * exp(-fw_k2(nucleon)*x)

  bump = 2.0_dp*fw_amp(nucleon)*fw_s(nucleon)/sqrt(2.0_dp*pi_ff)       &
      &   * exp(-0.5_dp*(fw_s(nucleon)*x)**2)                          &
      &   * (  (fw_s(nucleon)**2 + fw_b(nucleon)**2                    &
      &         - fw_s(nucleon)**4*x**2) * cos(fw_b(nucleon)*x)        &
      &      - 2.0_dp*fw_s(nucleon)**2*fw_b(nucleon)*x                 &
      &        * sin(fw_b(nucleon)*x) )

  K = dip + bump
 end function fw

 !==============================================================================
 ! 1D folding-matrix builders. Each constructs an m x m matrix from the
 ! corresponding kernel, adding reflection-symmetry and periodic-image
 ! contributions, and (except gamma_1D and the neutron kernels) normalizing
 ! the central column to compensate for mesh discretization.
 !==============================================================================

 subroutine gauss_1D(G, mesh, m, r0, p)
    ! Constructs a 1D folding matrix with a Gaussian of width r0 and
    ! reflection symmetry sign p. Normalized so that sum_j G(i,j)*dx = 1.
    real(kind=dp)             :: G(m,m)
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: r0, mesh(m)
    integer :: i, j, ind

    do i=1,m
        do j=1,m
            G(i,j) = gaussian(mesh(i), mesh(j), r0)
        enddo
    enddo
    do i=1,m
        do j=1,m
            G(i,j) = G(i,j) + p*gaussian(-mesh(i), mesh(j), r0)
        enddo
    enddo
#if(USE_Periodic==1)
    do i=1,m
        do j=1,m
            G(i,j) = G(i,j) + gaussian(mesh(i)-(1+p)*m*dx, mesh(j), r0)        &
            &      +  gaussian((1-2*p)*mesh(i)+(1+p)*m*dx, mesh(j), r0)
        enddo
    enddo
#endif
    ind = m/2 + 1
    G(:,:) = G(:,:)/(sum(G(:,ind)*dx))
 end subroutine gauss_1D

 subroutine gauss_1D_sub(G, mesh, m, r0, p)
    ! Like gauss_1D but SUBTRACTS the Gaussian matrix from G (for the
    ! neutron two-Gaussian form factor G(r+) - G(r-)).
    real(kind=dp)             :: G(m,m)
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: r0, mesh(m)
    real(kind=dp)             :: tmp(m,m)
    integer :: ind

    call gauss_1D(tmp, mesh, m, r0, p)
    ind = m/2 + 1
    tmp(:,:) = tmp(:,:) / sum(tmp(:,ind)*dx)  ! normalize like gauss_1D
    G(:,:) = G(:,:) - tmp(:,:)
 end subroutine gauss_1D_sub

 subroutine dipole_1D(D, mesh, m, p)
    ! Constructs a 1D folding matrix with the dipole kernel.
    ! Normalized so that sum_j D(i,j)*dx = 1.
    real(kind=dp)             :: D(m,m)
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: mesh(m)
    integer :: i, j, ind

    do i=1,m
        do j=1,m
            D(i,j) = dipole(mesh(i), mesh(j))
        enddo
    enddo
    do i=1,m
        do j=1,m
            D(i,j) = D(i,j) + p*dipole(-mesh(i), mesh(j))
        enddo
    enddo
#if(USE_Periodic==1)
    do i=1,m
        do j=1,m
            D(i,j) = D(i,j) &
            & + dipole(mesh(i)-(1+p)*m*dx, mesh(j)) &
            & + dipole((1-2*p)*mesh(i)+(1+p)*m*dx, mesh(j))
        enddo
    enddo
#endif
    ind = m/2 + 1
    D(:,:) = D(:,:) / sum(D(:,ind)*dx)
 end subroutine dipole_1D

 subroutine galster_1D(G, mesh, m, p)
    ! Constructs a 1D folding matrix with the Galster (neutron) kernel.
    ! NOT normalized: the neutron kernel integrates to zero.
    real(kind=dp)             :: G(m,m)
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: mesh(m)
    integer :: i, j

    do i=1,m
        do j=1,m
            G(i,j) = galster(mesh(i), mesh(j))
        enddo
    enddo
    do i=1,m
        do j=1,m
            G(i,j) = G(i,j) + p*galster(-mesh(i), mesh(j))
        enddo
    enddo
#if(USE_Periodic==1)
    do i=1,m
        do j=1,m
            G(i,j) = G(i,j) &
                & + galster(mesh(i)-(1+p)*m*dx, mesh(j)) &
                & + galster((1-2*p)*mesh(i)+(1+p)*m*dx, mesh(j))
        enddo
    enddo
#endif
 end subroutine galster_1D

 subroutine fw_1D(Fmat, mesh, m, p, nucleon)
    ! Constructs a 1D folding matrix with the Friedrich-Walcher kernel.
    ! Proton: normalized. Neutron: NOT normalized (integral is zero).
    integer, intent(in)       :: m, p, nucleon
    real(kind=dp), intent(in) :: mesh(m)
    real(kind=dp), intent(out):: Fmat(m,m)
    integer :: i, j, ind
    real(kind=dp) :: fw_integral

    do i=1,m
        do j=1,m
            Fmat(i,j) = fw(mesh(i), mesh(j), nucleon)
        enddo
    enddo
    do i=1,m
        do j=1,m
            Fmat(i,j) = Fmat(i,j) + p*fw(-mesh(i), mesh(j), nucleon)
        enddo
    enddo
#if(USE_Periodic==1)
    do i=1,m
        do j=1,m
            Fmat(i,j) = Fmat(i,j) &
                + fw(mesh(i)-(1+p)*m*dx, mesh(j), nucleon) &
                + fw((1-2*p)*mesh(i)+(1+p)*m*dx, mesh(j), nucleon)
        enddo
    enddo
#endif
    ind = m/2 + 1
    fw_integral = sum(Fmat(:,ind))*dx
    if (nucleon == fw_proton) then
        if (abs(fw_integral) < 1.0e-12_dp) then
            error stop "FW proton: central-column integral is zero"
        endif
        Fmat(:,:) = Fmat(:,:) / fw_integral
    endif
    ! Neutron: do NOT normalize (physical integral is zero).
 end subroutine fw_1D

 pure function gamma_function(r1, r2, r0, n, L) result(G)
    ! 1D Gamma function: exp[-(pi*r0/L*(n+1/2))^2] * cos(2*pi/L*(n+1/2)*(r1-r2))
    real(kind=dp), intent(in) :: r1, r2, r0, L
    integer, intent(in)       :: n
    real(kind=dp)             :: exponent, cos_arg, G

    exponent = pi_ff * r0 / L * (n + 1.0_dp/2.0_dp)
    cos_arg  = 2.0_dp * pi_ff / L * (n + 1.0_dp/2.0_dp) * (r1 - r2)
    G = exp(-exponent**2) * cos(cos_arg)
 end function gamma_function

 subroutine gamma_1D(G, mesh, m, r0, p)
    ! Constructs a 1D folding matrix with the Gamma (exact interpolation) kernel.
    ! NOT normalized (unlike gauss_1D).
    real(kind=dp)             :: G(m,m), L
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: r0, mesh(m)
    integer :: i, j, N_total, n

    G = 0.0_dp
    if (abs(p) == 1) then
        N_total = m
    else
        N_total = m/2
    endif
    L = 2*N_total*dx

    do i=1,m
        do j=1,m
            do n=0, N_total-1
                G(i,j) = G(i,j) + gamma_function(mesh(i), mesh(j), r0, n, L)*2_dp/L
            enddo
        enddo
    enddo
    do i=1,m
        do j=1,m
            do n=0, N_total-1
                G(i,j) = G(i,j) + p*gamma_function(-mesh(i), mesh(j), r0, n, L)*2_dp/L
            enddo
        enddo
    enddo
#if(USE_Periodic==1)
    do i=1,m
        do j=1,m
            do n=0, N_total-1
                G(i,j) = G(i,j) + gamma_function(mesh(i)-(1+p)*m*dx, mesh(j), r0, n, L)*2_dp/L &
                &      + gamma_function((1-2*p)*mesh(i)+(1+p)*m*dx, mesh(j), r0, n, L)*2_dp/L
            enddo
        enddo
    enddo
#endif
 end subroutine gamma_1D

 subroutine gamma_1D_sub(G, mesh, m, r0, p)
    ! Like gamma_1D but SUBTRACTS the Gamma matrix from G.
    real(kind=dp)             :: G(m,m)
    integer, intent(in)       :: m, p
    real(kind=dp), intent(in) :: r0, mesh(m)
    real(kind=dp)             :: tmp(m,m)

    call gamma_1D(tmp, mesh, m, r0, p)
    G(:,:) = G(:,:) - tmp(:,:)
 end subroutine gamma_1D_sub

end module form_factors
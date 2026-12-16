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
module coulomb_kernels
 !==============================================================================
 ! Pure computational kernels of the Coulomb problem: the Slater exchange
 ! potential and its linear response, the electrostatic energies, and the
 ! multipole-expansion boundary values of the direct potential.
 !
 ! This module is deliberately free of Hephaestos markers and of any global
 ! state: all mesh geometry, physical constants and coupling constants are
 ! explicit arguments, so the kernels compile standalone (only the `compilation`
 ! module is needed) and are unit-testable without a build configuration.
 ! The build-variant-dependent orchestration lives in the Coulombmod module,
 ! which fills the arguments from the global state and the $-markers.
 !==============================================================================
 ! Boundary conditions: solid-harmonic expansion
 !
 ! Far from the source, the potential due to a charge distribution can be
 ! written as an expansion in terms of solid harmonics:
 !
 !   V(r) = \int d^3r' (|r -r'|)^-1 \rho_c(r')
 !       = \sum_l \sum_{m=-l}^{l} (-1)^m I^{-m}_l(r) Q_lm
 !
 ! with Q_lm = \int d^3r' R^{m}_l(r') \rho_c(r') and (Wikipedia notation)
 !
 ! - irregular solid harmonics I^{m}_l(r) = N Y^m_l(\theta,\phi) / r^{l+1}
 ! - regular solid harmonics   R^{m}_l(r') = N Y^m_l(\theta',\phi') r'^l
 ! - N = \sqrt{4 \pi /(2l+1)}
 !
 ! Because Y^{-m}_l = (-1)^m [Y^m_l]^* and - as a consequence -
 ! Q_l(-m) = (-1)^m Q_lm^*, the potential can be rewritten for a code that
 ! stores the real and imaginary parts of the harmonics separately:
 !
 !   V(r) = \sum_{m=0}^{l} (2 - \delta_{m 0}) \Re [ I^{+m}_l(r) ] \Re [ Q_lm ]
 !        + \sum_{m=1}^{l} (2 - \delta_{m 0}) \Im [ I^{+m}_l(r) ] \Im [ Q_lm ]
 !
 ! which is the expression implemented in coulomb_boundary_values below, with
 ! the normalisation of the harmonics absorbed into Q_lm and the prefactor.
 !==============================================================================
 ! Caveats
 !
 ! - coulomb_boundary_values writes only the boundary points of the Coulomb
 !   box; interior points of the incoming potential are never touched.
 ! - The exchange potential uses the odd real extension of the cube root for
 !   negative charge densities (finite instead of NaN); the linear response
 !   keeps the complex-power linearisation it always had, and the two agree
 !   on positive densities where the physics is defined.
 !==============================================================================
 use compilation, only: dp

 implicit none (type, external)

 public

 ! Maximum l of the multipole moments used in the boundary conditions.
 ! Hardcoded at 8: costs nothing CPU-time wise, shown sufficient in MOCCa.
 integer, parameter :: max_moment_coulomb = 8

 interface
  subroutine coulomb_solve_ifc(charge_density, coulomb_potential, &
  &                           exchange_potential, sx, sy, sz)
   !---------------------------------------------------------------------------
   ! Signature of the real Coulomb solver that coulomb_split_complex applies
   ! to the real and imaginary parts of a complex charge density.
   !---------------------------------------------------------------------------
   import :: dp
   real(KIND=dp), allocatable, intent(in)    :: charge_density(:,:,:)
   real(KIND=dp), allocatable, intent(inout) :: coulomb_potential(:,:,:)
   real(KIND=dp), allocatable, intent(inout) :: exchange_potential(:,:,:)
   integer, intent(in)                       :: sx, sy, sz
  end subroutine coulomb_solve_ifc
 end interface

 interface direct_coulomb_energy
  ! Real charge densities for the mean field, complex ones for the FAM
  ! linearisation: the FAM variant takes the real part of each factor, as
  ! the callers in Coulombmod always did.
  module procedure direct_coulomb_energy_real
  module procedure direct_coulomb_energy_cplx
 end interface

 interface exchange_coulomb_energy
  module procedure exchange_coulomb_energy_real
  module procedure exchange_coulomb_energy_cplx
 end interface

contains

 pure function is_boundary_point(i, j, k, nx, ny, nz, offx, offy, offz) &
 &                                                         result(on_edge)
  !---------------------------------------------------------------------------
  ! True for the points of the enlarged Coulomb box that lie outside the
  ! interior slab [off+1 : off+n] along any axis. For an axis represented at
  ! full length the offset is BC (boundary planes at 1..BC and n+BC+1..n+2BC);
  ! for a symmetry-reduced axis it is 0 (boundary planes at n+1..n+BC).
  !---------------------------------------------------------------------------
  integer, intent(in) :: i, j, k, nx, ny, nz, offx, offy, offz
  logical             :: on_edge

  on_edge = i < offx+1 .or. i > offx+nx &
  &     .or. j < offy+1 .or. j > offy+ny &
  &     .or. k < offz+1 .or. k > offz+nz

 end function is_boundary_point

 subroutine coulomb_exchange_potential(rho, e2, pi, coultreatment, Ep)
  !---------------------------------------------------------------------------
  ! Exchange potential in the Slater approximation.
  !
  ! Input:  rho : the (real part of the) charge density
  !          e2, pi, coultreatment: physical constants and treatment option
  ! Output: Ep  : the exchange potential
  !---------------------------------------------------------------------------
  real(KIND=dp), intent(in)  :: rho(:,:,:)
  real(KIND=dp), intent(in)  :: e2, pi
  integer, intent(in)        :: coultreatment
  real(KIND=dp), intent(out) :: Ep(:,:,:)

  if(coultreatment .eq. 1) then
    ! Odd real extension of the cube root: negative densities give the
    ! negative branch instead of a NaN.
    Ep = -(3.0_dp/pi)**(1.0_dp/3.0_dp)*e2 &
    &    *sign(1.0_dp, rho)*abs(rho)**(1.0_dp/3.0_dp)
  else
    ! No Coulomb exchange
    Ep = 0.0_dp
  endif

 end subroutine coulomb_exchange_potential

 subroutine coulomb_exchange_linear_response(rho, drho, e2, pi, coultreatment, dEp)
  !---------------------------------------------------------------------------
  ! Linear response of the Slater exchange potential around the unperturbed
  ! charge density: d(-C rho^(1/3)) = -C/3 rho^(-2/3) drho with the complex
  ! power branch, as used in the FAM linearisation.
  !
  ! Input:  rho  : the - unperturbed - charge density
  !          drho : the perturbation to the charge density
  ! Output: dEp  : the linear response of the exchange potential
  !---------------------------------------------------------------------------
  complex(KIND=dp), intent(in)  :: rho(:,:,:), drho(:,:,:)
  real(KIND=dp), intent(in)     :: e2, pi
  integer, intent(in)           :: coultreatment
  complex(KIND=dp), intent(out) :: dEp(:,:,:)

  if(coultreatment .eq. 1) then
    dEp = -(3.0_dp/pi)**(1.0_dp/3.0_dp)*e2*(1.0_dp/3.0_dp) &
    &     *rho**(-2.0_dp/3.0_dp)*drho
  else
    ! No Coulomb exchange
    dEp = 0.0_dp
  endif

 end subroutine coulomb_exchange_linear_response

 function direct_coulomb_energy_real(charge_density, coulomb_potential, dv, &
 &                                   offx, offy, offz, nx, ny, nz) &
 &                                   result(CEnergy)
  !---------------------------------------------------------------------------
  ! Direct electrostatic energy 0.5 \int rho V dv, summed over the interior
  ! mesh: the potential argument is the full Coulomb-box array.
  !
  ! Input: charge_density  : on the original mesh (nx,ny,nz)
  !        coulomb_potential: on the enlarged Coulomb box
  !        dv              : volume element of a mesh point
  !        off* / nx,ny,nz : geometry of the original mesh inside the box
  !---------------------------------------------------------------------------
  real(KIND=dp), intent(in) :: charge_density(:,:,:), coulomb_potential(:,:,:)
  real(KIND=dp), intent(in) :: dv
  integer, intent(in)       :: offx, offy, offz, nx, ny, nz
  real(KIND=dp)            :: CEnergy

  CEnergy = dv*0.5_dp*sum(charge_density &
  &    *coulomb_potential(offx+1:offx+nx, offy+1:offy+ny, offz+1:offz+nz))

 end function direct_coulomb_energy_real

 function direct_coulomb_energy_cplx(charge_density, coulomb_potential, dv, &
 &                                   offx, offy, offz, nx, ny, nz) &
 &                                   result(CEnergy)
  !---------------------------------------------------------------------------
  ! Direct electrostatic energy for complex (FAM) densities: the real part of
  ! each factor enters, as in the mean-field variant.
  !---------------------------------------------------------------------------
  complex(KIND=dp), intent(in) :: charge_density(:,:,:), coulomb_potential(:,:,:)
  real(KIND=dp), intent(in)    :: dv
  integer, intent(in)          :: offx, offy, offz, nx, ny, nz
  real(KIND=dp)               :: CEnergy

  CEnergy = dv*0.5_dp*sum(real(charge_density, KIND=dp) &
  &    *real(coulomb_potential(offx+1:offx+nx, offy+1:offy+ny, offz+1:offz+nz), &
  &          KIND=dp))

 end function direct_coulomb_energy_cplx

 function exchange_coulomb_energy_real(charge_density, e2, pi, dv, &
 &                                    coultreatment) result(CEnergy)
  !---------------------------------------------------------------------------
  ! Exchange electrostatic energy in the Slater approximation:
  ! -3/4 (3/pi)^(1/3) e2 \int rho^(4/3) dv.
  !
  ! Input: charge_density: on the original mesh
  !        e2, pi, dv, coultreatment : constants and treatment option
  !---------------------------------------------------------------------------
  real(KIND=dp), intent(in) :: charge_density(:,:,:)
  real(KIND=dp), intent(in) :: e2, pi, dv
  integer, intent(in)       :: coultreatment
  real(KIND=dp)            :: CEnergy

  CEnergy = 0.0_dp
  if(coultreatment .ne. 1) return

  CEnergy = -0.75_dp*(3.0_dp/pi)**(1.0_dp/3.0_dp)*e2*dv &
  &        *sum(charge_density**(4.0_dp/3.0_dp))

 end function exchange_coulomb_energy_real

 function exchange_coulomb_energy_cplx(charge_density, e2, pi, dv, &
 &                                    coultreatment) result(CEnergy)
  !---------------------------------------------------------------------------
  ! Exchange electrostatic energy for complex (FAM) densities: the real part
  ! of rho^(4/3) is summed, as in the mean-field variant.
  !---------------------------------------------------------------------------
  complex(KIND=dp), intent(in) :: charge_density(:,:,:)
  real(KIND=dp), intent(in)    :: e2, pi, dv
  integer, intent(in)          :: coultreatment
  real(KIND=dp)               :: CEnergy

  CEnergy = 0.0_dp
  if(coultreatment .ne. 1) return

  CEnergy = -0.75_dp*(3.0_dp/pi)**(1.0_dp/3.0_dp)*e2*dv &
  &        *sum(real(charge_density, KIND=dp)**(4.0_dp/3.0_dp))

 end function exchange_coulomb_energy_cplx

 subroutine coulomb_boundary_values(source, spherical_harmonics, r, &
 &                                 moment_list, nx, ny, nz, offx, offy, offz, &
 &                                 dv, coulomb_potential)
  !---------------------------------------------------------------------------
  ! Dirichlet boundary values of the direct Coulomb potential from the
  ! multipole expansion of the source (see the module header).
  !
  ! Input:  source     : source term on the enlarged Coulomb box
  !                     (the factor 4*pi*e2 must be included)
  !         spherical_harmonics: (0:lmax,0:lmax) harmonics on the box, real
  !                     and imaginary parts in the last index
  !         r          : radial coordinate on the box
  !         moment_list: (0:lmax,0:lmax,0:1) selection of non-vanishing
  !                     moments, as produced by figure_out_multipole_moments
  !         nx,ny,nz / off*: interior geometry of the original mesh
  !         dv         : volume element of a mesh point
  ! Output: coulomb_potential: the boundary points receive the multipole
  !                     values; interior points are not touched.
  !---------------------------------------------------------------------------
  real(KIND=dp), intent(in)    :: source(:,:,:)
  real(KIND=dp), intent(in)    :: spherical_harmonics(:,:,:,0:,0:,:)
  real(KIND=dp), intent(in)    :: r(:,:,:)
  integer, intent(in)          :: moment_list(0:,0:,0:)
  integer, intent(in)          :: nx, ny, nz, offx, offy, offz
  real(KIND=dp), intent(in)    :: dv
  real(KIND=dp), intent(inout) :: coulomb_potential(:,:,:)

  integer       :: i, j, k, l, m, im, ox, oy, oz
  real(KIND=dp) :: fac, Qlm

  ox = ubound(source,1) ; oy = ubound(source,2) ; oz = ubound(source,3)

  ! Zero the boundary planes: the expansion accumulates on top of them.
  do k=1, oz
    do j=1, oy
      do i=1, ox
        if(is_boundary_point(i, j, k, nx, ny, nz, offx, offy, offz)) then
          coulomb_potential(i,j,k) = 0.0_dp
        endif
      enddo
    enddo
  enddo

  do im = 0,1
    do l=0, min(max_moment_coulomb, ubound(moment_list,1))
      do m=0, l
        Qlm = 0

        ! If the multipole moment is restricted by symmetry, we move on
        if(moment_list(l,m,im) .eq. 0) cycle

        ! The multipole moment Q_lm of the source density
        do k=1, oz
          do j=1, oy
            do i=1, ox
              Qlm = Qlm - source(i,j,k) &
              &                *spherical_harmonics(i,j,k,l,m,im+1)
            enddo
          enddo
        enddo

        ! Volume element (of the original mesh) and normalisation
        Qlm = Qlm*dv/(2*l+1)

        ! The prefactor (2 - \delta_{m 0}): real parts of Q_lm and Q_l(-m)
        ! contribute twice, imaginary parts carry the same sign (see header)
        fac = 1
        if(m .ne. 0) fac = 2

        do k=1, oz
          do j=1, oy
            do i=1, ox
              if(is_boundary_point(i, j, k, nx, ny, nz, offx, offy, offz)) then
                coulomb_potential(i,j,k) = coulomb_potential(i,j,k) &
                &   + fac*Qlm*spherical_harmonics(i,j,k,l,m,im+1) &
                &                            /r(i,j,k)**(2*l+1)
              endif
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo

 end subroutine coulomb_boundary_values

 subroutine coulomb_split_complex(charge_density, coulomb_potential, &
 &                               exchange_potential, sx, sy, sz, solve)
  !---------------------------------------------------------------------------
  ! Split the Coulomb problem for a complex charge density into two real
  ! problems, solve both with the provided real solver and recombine.
  !
  ! Input:  charge_density / coulomb_potential / exchange_potential: complex
  !          sx, sy, sz: reflection symmetries of the charge density
  !          solve: the real Coulomb solver
  ! Output: coulomb_potential, exchange_potential: the combined solution
  !
  ! The incoming contents of the potential arguments are ignored: the work
  ! arrays start from zero whatever the caller passed.
  !---------------------------------------------------------------------------
  complex(KIND=dp), allocatable, intent(in)    :: charge_density(:,:,:)
  complex(KIND=dp), allocatable, intent(inout) :: coulomb_potential(:,:,:)
  complex(KIND=dp), allocatable, intent(inout) :: exchange_potential(:,:,:)
  integer, intent(in)                          :: sx, sy, sz
  procedure(coulomb_solve_ifc)                :: solve

  real(KIND=dp), allocatable :: Re_CD(:,:,:), Im_CD(:,:,:)
  real(KIND=dp), allocatable :: Re_CP(:,:,:), Im_CP(:,:,:)
  real(KIND=dp), allocatable :: Re_EX(:,:,:), Im_EX(:,:,:)

  Re_CD = real(charge_density, KIND=dp)
  Im_CD = aimag(charge_density)

  ! Zeroed work arrays with the shape of the charge density: the incoming
  ! contents of the potential arguments play no role.
  allocate(Re_CP, source=0.0_dp*Re_CD)
  allocate(Im_CP, source=0.0_dp*Re_CD)
  allocate(Re_EX, source=0.0_dp*Re_CD)
  allocate(Im_EX, source=0.0_dp*Re_CD)

  ! Solve the real part ...
  call solve(Re_CD, Re_CP, Re_EX, sx, sy, sz)
  ! ... and the imaginary part of the Coulomb equation
  call solve(Im_CD, Im_CP, Im_EX, sx, sy, sz)

  ! ... and sum the results
  coulomb_potential  = cmplx(Re_CP, Im_CP, KIND=dp)
  exchange_potential = cmplx(Re_EX, Im_EX, KIND=dp)

 end subroutine coulomb_split_complex

end module coulomb_kernels

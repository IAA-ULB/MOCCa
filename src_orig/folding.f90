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
module folding
 !==============================================================================
 ! Module that is useful for folding various functions on the mesh. 
 !==============================================================================
 
 use geninfo
 use form_factors, only: gaussian, dipole, galster, fw, fw_proton, fw_neutron, &
                           gauss_1D, dipole_1D, galster_1D, fw_1D, gamma_1D, &
                           gauss_1D_sub, gamma_1D_sub

 implicit none

 !------------------------------------------------------------------------------
 ! Form factor matrices (their mathematematical form depend on the form factor parameterization chosen)
 !, to be used when folding of the nucleon densities to 
 ! obtain the charge densities are required. 
 ! Notes:
 !  - Neutrons and protons get separate definitions as folding is not 
 !    necessarily active for both species at once.
 !  - The third index handles reflection symmetry (1 or 2).
 !------------------------------------------------------------------------------
 real(KIND=dp), allocatable :: form_fact_x_neutron(:,:,:)
 real(KIND=dp), allocatable :: form_fact_y_neutron(:,:,:)
 real(KIND=dp), allocatable :: form_fact_z_neutron(:,:,:)

 real(KIND=dp), allocatable :: form_fact_x_proton(:,:,:)
 real(KIND=dp), allocatable :: form_fact_y_proton(:,:,:)
 real(KIND=dp), allocatable :: form_fact_z_proton(:,:,:)

 interface fold_form_factor
      module procedure fold_form_factor_real
      module procedure fold_form_factor_complex
 end interface

 interface fold_form_factor_reverse
      module procedure fold_form_factor_reverse_real
      module procedure fold_form_factor_reverse_complex
 end interface


 ! Kernel functions and 1D folding-matrix builders are provided by the
 ! form_factors module (nucleons_form_factors.f90).

contains



 subroutine fold_form_factor_real(f, folded, mx, my, mz, sx, sy, sz) 
  !--------------------------------------------------------------------------
  ! Perform the folding of a function f with neutron and proton components, 
  ! with the relevant form factors for neutrons and protons; summing 
  ! the contributions of protons and neutrons in the final result.
  !
  ! Important: 
  ! - this function assumes that the gaussian folding matrices
  !   have correctly been initialized beforehand, using the
  !   construct_folding_matrices subroutine.
  ! - if no folding is needed, the output folded is not allocated
  ! 
  ! Input:
  !  f       : the function to be folded, with a neutron and proton component
  ! mx/my/mz : the number of mesh points along the X/Y/Z direction
  ! sx/sy/sz : the symmetry sign for folding along the X/Y/Z direction
  !
  ! Output:
  ! Folded : the folded function
  !          with summed contributions of neutrons and protons,
  !---------------------------------------------------------------------------
  real(KIND=dp), intent(in)               :: f(:,:,:,:)
  integer, intent(in)                     :: mx,my,mz
  integer, intent(in)                     :: sx,sy,sz
  real(KIND=dp), intent(out), allocatable :: folded(:,:,:)
  real(KIND=dp)                           :: fn(mx,my,mz), fp(mx,my,mz)

  if(allocated(form_fact_x_neutron) .or. allocated(form_fact_x_proton)) then
    allocate(folded(mx,my,mz))
    folded = 0.0d0
  else
    return ! early return if no folding is needed
  endif 

  fn = fold_form_factor_species(f(:,:,:,1),      &
  &                             form_fact_x_neutron, & 
  &                             form_fact_y_neutron, &
  &                             form_fact_z_neutron, &
  &                             mx, my, mz, sx, sy, sz)

  fp = fold_form_factor_species(f(:,:,:,2),     &
  &                             form_fact_x_proton, & 
  &                             form_fact_y_proton, &
  &                             form_fact_z_proton, &
  &                             mx, my, mz, sx, sy, sz)

  ! Sum the contributions
  folded = fn + fp
 end subroutine fold_form_factor_real

 subroutine fold_form_factor_complex(f, folded, mx, my, mz, sx, sy, sz) 
  !--------------------------------------------------------------------------
  ! Perform the folding of a function f with neutron and proton components, 
  ! with the relevant form factors for neutrons and protons; summing 
  ! the contributions of protons and neutrons in the final result.
  !
  ! Important: 
  ! - this function assumes that the gaussian folding matrices
  !   have correctly been initialized beforehand, using the
  !   construct_folding_matrices subroutine.
  ! - if no folding is needed, the output folded is not allocated
  ! 
  ! Input:
  !  f       : the function to be folded, with a neutron and proton component
  ! mx/my/mz : the number of mesh points along the X/Y/Z direction
  ! sx/sy/sz : the symmetry sign for folding along the X/Y/Z direction
  !
  ! Output:
  ! Folded : the folded function
  !          with summed contributions of neutrons and protons,
  !---------------------------------------------------------------------------
  complex(KIND=dp), intent(in)               :: f(:,:,:,:)
  integer, intent(in)                        :: mx,my,mz
  integer, intent(in)                        :: sx,sy,sz
  complex(KIND=dp), intent(out), allocatable :: folded(:,:,:)

  real(KIND=dp)                              :: f_re(mx,my,mz,2)
  real(KIND=dp)                              :: f_im(mx,my,mz,2)
  real(KIND=dp), allocatable                 :: folded_re(:,:,:)
  real(KIND=dp), allocatable                 :: folded_im(:,:,:)

  if(allocated(form_fact_x_neutron) .or. allocated(form_fact_x_proton)) then
    allocate(folded(mx,my,mz))
    folded = 0.0d0
  else
    return ! early return if no folding is needed
  endif 

  ! Split the complex function into real and imaginary parts
  f_re = DBLE( f)
  f_im = AIMAG(f)

  ! Fold each part separately
  call fold_form_factor_real(f_re, folded_re, mx, my, mz, sx, sy, sz)
  call fold_form_factor_real(f_im, folded_im, mx, my, mz, sx, sy, sz)

  ! recombine complex numbers
  folded = CMPLX(folded_re, folded_im, dp)

 end subroutine fold_form_factor_complex

 subroutine fold_form_factor_reverse_real(f, folded, mx, my, mz, sx, sy, sz) 
  !--------------------------------------------------------------------------
  ! Perform the folding of an (isoscalar) function f with the relevant form 
  ! factors for neutrons and protons, returning both components separately.
  !
  ! Important: 
  ! - this function assumes that the gaussian folding matrices
  !   have correctly been initialized beforehand, using the
  !   construct_folding_matrices subroutine.
  ! - if no folding is needed, the output folded is not allocated
  ! 
  ! Input:
  !  f       : the function to be folded
  ! mx/my/mz : the number of mesh points along the X/Y/Z direction
  ! sx/sy/sz : the symmetry sign for folding along the X/Y/Z direction
  !
  ! Output:
  ! Folded : the folded function, differentiating between protons and neutrons
  !---------------------------------------------------------------------------
  real(KIND=dp), intent(in)         :: f(:,:,:)
  integer, intent(in)               :: mx,my,mz
  integer, intent(in)               :: sx,sy,sz
  real(KIND=dp), intent(out), allocatable :: folded(:,:,:,:)

  if(allocated(form_fact_x_neutron) .or. allocated(form_fact_x_proton)) then
    allocate(folded(mx,my,mz,2))
    folded = 0.0d0
  else
    return ! early return if no folding is needed
  endif 
  

  folded(:,:,:,1) = fold_form_factor_species(f,  &
  &                             form_fact_x_neutron, & 
  &                             form_fact_y_neutron, &
  &                             form_fact_z_neutron, &
  &                             mx, my, mz, sx, sy, sz)

  folded(:,:,:,2) = fold_form_factor_species(f, &
  &                             form_fact_x_proton, & 
  &                             form_fact_y_proton, &
  &                             form_fact_z_proton, &
  &                             mx, my, mz, sx, sy, sz)

 end subroutine fold_form_factor_reverse_real
 
 subroutine fold_form_factor_reverse_complex(f, folded, mx, my, mz, sx, sy, sz) 
  !--------------------------------------------------------------------------
  ! Perform the folding of an (isoscalar) function f with the relevant form 
  ! factors for neutrons and protons, returning both components separately.
  !
  ! Important: 
  ! - this function assumes that the gaussian folding matrices
  !   have correctly been initialized beforehand, using the
  !   construct_folding_matrices subroutine.
  ! - if no folding is needed, the output folded is not allocated
  ! 
  ! Input:
  !  f       : the function to be folded
  ! mx/my/mz : the number of mesh points along the X/Y/Z direction
  ! sx/sy/sz : the symmetry sign for folding along the X/Y/Z direction
  !
  ! Output:
  ! Folded : the folded function, differentiating between protons and neutrons
  !---------------------------------------------------------------------------
  complex(KIND=dp), intent(in)               :: f(:,:,:)
  integer, intent(in)                        :: mx,my,mz
  integer, intent(in)                        :: sx,sy,sz
  complex(KIND=dp), intent(out), allocatable :: folded(:,:,:,:)

  real(KIND=dp)                              :: f_re(mx,my,mz)
  real(KIND=dp)                              :: f_im(mx,my,mz)
  real(KIND=dp), allocatable                 :: folded_re(:,:,:,:)
  real(KIND=dp), allocatable                 :: folded_im(:,:,:,:)

  if(allocated(form_fact_x_neutron) .or. allocated(form_fact_x_proton)) then
    allocate(folded(mx,my,mz,2))
    folded = 0.0d0
  else
    return ! early return if no folding is needed
  endif 

  ! Separate the complex function into real and imaginary parts
  f_re = DBLE( f)
  f_im = AIMAG(f)

  ! ... and perform the folding for each part individually
  call fold_form_factor_reverse_real(f_re, folded_re, mx, my, mz, sx, sy, sz)
  call fold_form_factor_reverse_real(f_im, folded_im, mx, my, mz, sx, sy, sz)

  ! recombine complex numbers
  folded = CMPLX(folded_re, folded_im, dp)

 end subroutine fold_form_factor_reverse_complex

 function fold_form_factor_species(f, FFx,FFy,FFz, mx, my, mz, sx, sy, sz) result(Folded)
  !----------------------------------------------------------------------------------
  ! Fold a function f with possibly multiple form Gaussian form factors.
  ! 
  ! Input:
  !   f       : the function to be folded, defined on a (mx,my,mz) mesh
  !   Gx/y/z  : the folding matrices, defined on a (mx,my,mz) mesh
  !   mx/my/mz: the number of mesh points along the X/Y/Z direction
  !   sx/sy/sz: the symmetry sign for folding along the X/Y/Z direction
  !
  ! Output:
  !   folded : the folded function, defined on a (mx,my,mz) mesh
  !-----------------------------------------------------------------------------------
  real(KIND=dp), intent(in)              :: f(mx,my,mz)
  real(KIND=dp), intent(in), allocatable :: FFx(:,:,:), FFy(:,:,:), FFz(:,:,:)
  integer, intent(in)                    :: mx,my,mz
  integer, intent(in)                    :: sx,sy,sz
  real(KIND=dp)                          :: folded(mx,my,mz)

   folded = 0.0d0
   if(allocated(FFx)) then
    ! Single combined form factor (neutron: G(r+) - G(r-) pre-combined in the matrix)
    folded = fold_one_form_factor(f, &
    &                             FFx, FFy, FFz, &
    &                             mx, my, mz, sx, sy, sz)
  endif

 end function fold_form_factor_species

 function fold_one_form_factor(f,FFx,FFy,FFz, mx, my, mz, sx, sy, sz) result(Folded)
  !-----------------------------------------------------------------------------
  !(Emilien : up to date)
  ! Returns the folded function 
  !
  !
  !  Folded(x2,y2,z2) = int dx1 dy1 dz1 f(x1,y1,z1) 
  !                                Gx(|x1-x2|)Gx(|y1-y2|)Gx(|z1-z2|)
  !
  ! Where the folding functions Gx/Gy/Gz should be constructed beforehand and
  ! passed in. 
  !
  ! Input:
  !   f     : the function to be folded, defined on a (mx,my,mz) mesh
  !   FFx/y/z : the folding matrices, defined on a (mx,my,mz) mesh
  !   mx/my/mz : the number of mesh points along the X/Y/Z direction
  !   sx/sy/sz : the symmetry sign for folding along the X/Y/Z direction
  ! 
  ! Output:
  !   Folded : the folded function, defined on a (mx,my,mz) mesh
  !-----------------------------------------------------------------------------   
  real(KIND=dp), intent(in)         :: f(:,:,:)
  real(KIND=dp), intent(in)         :: FFx(:,:,:), FFy(:,:,:), FFz(:,:,:)
  integer, intent(in)               :: mx,my,mz
  integer, intent(in)               :: sx,sy,sz
  real(KIND=dp)                     :: folded(mx,my,mz)
  integer                           :: i,j,k, index
  !-----------------------------------------------------------------------------
  ! First convolute/fold along the X-direction
  index = 1 + (sx + 1)/2 ! index = 1 for sx = -1/0, index = 2 for sx = +1
  do k=1,mz
    do j=1,my
      folded(:,j,k) = matmul(FFx(:,:,index), f(1:mx,j,k))*dx
    enddo
  enddo
  ! Then the Y-direction
  index = 1 + (sy + 1)/2 ! index = 1 for sy = -1/0, index = 2 for sy = +1
  do k=1,mz
    do i=1,mx
      folded(i,:,k) = matmul(FFy(:,:,index), folded(i,1:my,k))*dx
    enddo
  enddo
  ! Then the Z-direction
  index = 1 + (sz + 1)/2 ! index = 1 for sz = -1/0, index = 2 for sz = +1
  do j=1,my
    do i=1,mx
      folded(i,j,:) = matmul(FFz(:,:,index), folded(i,j,1:mz))*dx
    enddo
  enddo
  !-----------------------------------------------------------------------------
 end function fold_one_form_factor

  subroutine construct_folding_matrices(proton_size, neutron_size, hocomform, & 
 &                             exact_coulomb_folding, nucleon_form_factor, hbm,FFxn,FFyn,FFzn, FFxp, FFyp, FFzp)
    !---------------------------------------------------------------------------
    ! Construct the matrices for Gaussian folding.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input :
    !  protonsize, neutronsize : sizes of the Gaussians for folding
    !  hoconform  : whether to apply the harmonic-oscillator correction
    !  exact_coulomb_folding: whether to apply the integral interpolation procedure
    !  hbm        : hbar^2/m for use in the harmonic-oscillator correction
    !
    ! Output:
    !   FFx/y/zn/p : Form factors for folding the density
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in)  :: neutron_size(2), proton_size(2), hbm(2)
    logical, intent(in)        :: hocomform, exact_coulomb_folding
    real(KIND=dp), allocatable, intent(out) :: FFxn(:,:,:), FFyn(:,:,:), FFzn(:,:,:)
    real(KIND=dp), allocatable, intent(out) :: FFxp(:,:,:), FFyp(:,:,:), FFzp(:,:,:)
    real(KIND=dp)              :: rplus_n, rplus_p, rmin_n, rmin_p
    real(KIND=dp)              :: hbom, mhb, B
    integer                    :: n_gauss_n, n_gauss_p, sign, index
    integer, intent(in) :: nucleon_form_factor
!For now, I will hard code the parameters of my new parameterization in here, before I can discuss with Wouter the good strategy
!maybe the most elegant solution would be to use instantiation insted of  cases, so the variables are managed in a better way

    ! The determination of folding parameters from the parameterization input 
    ! for neutrons and protons is not the same; see documentation.
    rplus_n = sqrt(neutron_size(1))
    rmin_n  = sqrt(neutron_size(2))

    rplus_p = proton_size(1) * sqrt(2.0d0/3.0d0)
    rmin_p  = proton_size(2) * sqrt(2.0d0/3.0d0)


  





    ! Memory management
  
    if(allocated(FFxn)) deallocate(FFxn)
    if(allocated(FFyn)) deallocate(FFyn)
    if(allocated(FFzn)) deallocate(FFzn)
    if(allocated(FFxp)) deallocate(FFxp)
    if(allocated(FFyp)) deallocate(FFyp)
    if(allocated(FFzp)) deallocate(FFzp)

    ! Allocate the folding matrices
    n_gauss_n = 0
    if(rplus_n .gt. 0.0d0) n_gauss_n = 1
    if(rmin_n  .gt. 0.0d0) n_gauss_n = 2

    n_gauss_p = 0
    if(rplus_p .gt. 0.0d0) n_gauss_p = 1
    if(rmin_p .gt. 0.0d0)  n_gauss_p = 2


    select case(nucleon_form_factor)

    case(0)
    ! correspond to the original code, where the form factor is an addition of gaussian    

    if(n_gauss_n .ne. 0) then
      allocate(FFxn(nx,nx,3), FFyn(ny,ny,3), FFzn(nz,nz,3))
      FFxn = 0.0_dp
      FFyn = 0.0_dp
      FFzn = 0.0_dp
    endif
    if(n_gauss_p .ne. 0) then 
      allocate(FFxp(nx,nx,3), FFyp(ny,ny,3), FFzp(nz,nz,3))
      FFxp = 0.0_dp
      FFyp = 0.0_dp
      FFzp = 0.0_dp
    endif
    ! early return if possible
    if(n_gauss_n .eq. 0 .and. n_gauss_p .eq. 0) return
    !---------------------------------------------------------------------------
    ! Harmonic-oscillator correction
    if(hocomform) then
        ! hbar x omega
        hbom  = 41.0d0 * (neutrons + protons)**(-1.0d0/3.0d0)
        ! 2m/hbar^2
        mhb = 2.0d0/(1.0d0/hbm(1)+1.0d0/hbm(2))
        ! B^{-1} = hbar * omega/m * A = 1/2 * A * hbar omega * 2m/hbar^2
        B = sqrt( 1.0d0/( 0.5d0 * hbom/mhb  * (neutrons + protons)))

        if(rplus_n.ne.0.0d0) then
            rplus_n = sqrt(rplus_n**2 - B**2)
        endif
        if(rmin_n.ne.0.0d0) then
            rmin_n   = sqrt(rmin_n**2 - B**2)
        endif

        if(rplus_p.ne.0.0d0) then
            rplus_p = sqrt(rplus_p**2 - B**2)
        endif
        if(rmin_p.ne.0.0d0) then
            rmin_p   = sqrt(rmin_p**2 - B**2)
        endif
    endif

    if (exact_coulomb_folding) then
    	do sign = -1,+1, 2
    	  index = 1 + (sign + 1)/2 ! index = 1 for sign = -1, index = 2 for sign = +1

    	  ! HACK: the multiplication with reduX/Y/Z ensures that the breaking of 
    	  !       a reflection symmetry automatically leads to Gaussian matrices 
    	  !       being constructed with no reflection symmetry.

    	  ! Neutrons
    	  if(rplus_n .ne. 0.0_dp) then
    	    call gamma_1D(FFxn(:,:,index), meshx, nx, rplus_n, sign * reduX)
    	    call gamma_1D(FFyn(:,:,index), meshy, ny, rplus_n, sign * reduY)
    	    call gamma_1D(FFzn(:,:,index), meshz, nz, rplus_n, sign * reduZ)
    	  endif
    	  if(rmin_n .ne. 0.0_dp) then
    	    call gamma_1D_sub(FFxn(:,:,index), meshx, nx, rmin_n,  sign * reduX)
    	    call gamma_1D_sub(FFyn(:,:,index), meshy, ny, rmin_n,  sign * reduY)
    	    call gamma_1D_sub(FFzn(:,:,index), meshz, nz, rmin_n,  sign * reduZ)
    	  endif
    	  ! Protons
    	  if(rplus_p .ne. 0.0_dp) then
    	    call gamma_1D(FFxp(:,:,index), meshx, nx, rplus_p, sign * reduX)
    	    call gamma_1D(FFyp(:,:,index), meshy, ny, rplus_p, sign * reduY)
    	    call gamma_1D(FFzp(:,:,index), meshz, nz, rplus_p, sign * reduZ)
    	  endif
    	  if(rmin_p .ne. 0.0_dp) then
    	    call gamma_1D_sub(FFxp(:,:,index), meshx, nx, rmin_p,  sign * reduX)
    	    call gamma_1D_sub(FFyp(:,:,index), meshy, ny, rmin_p,  sign * reduY)
    	    call gamma_1D_sub(FFzp(:,:,index), meshz, nz, rmin_p,  sign * reduZ)
    	  endif
    	enddo
    else
    	do sign = -1,+1, 2
    	  index = 1 + (sign + 1)/2 ! index = 1 for sign = -1, index = 2 for sign = +1

    	  ! HACK: the multiplication with reduX/Y/Z ensures that the breaking of 
    	  !       a reflection symmetry automatically leads to Gaussian matrices 
    	  !       being constructed with no reflection symmetry.

    	  ! Neutrons
    	  if(rplus_n .ne. 0.0_dp) then
    	    call gauss_1D(FFxn(:,:,index), meshx, nx, rplus_n, sign * reduX)
    	    call gauss_1D(FFyn(:,:,index), meshy, ny, rplus_n, sign * reduY)
    	    call gauss_1D(FFzn(:,:,index), meshz, nz, rplus_n, sign * reduZ)
    	  endif
    	  if(rmin_n .ne. 0.0_dp) then
    	    call gauss_1D_sub(FFxn(:,:,index), meshx, nx, rmin_n,  sign * reduX)
    	    call gauss_1D_sub(FFyn(:,:,index), meshy, ny, rmin_n,  sign * reduY)
    	    call gauss_1D_sub(FFzn(:,:,index), meshz, nz, rmin_n,  sign * reduZ)
    	  endif
    	  ! Protons
    	  if(rplus_p .ne. 0.0_dp) then
    	    call gauss_1D(FFxp(:,:,index), meshx, nx, rplus_p, sign * reduX)
    	    call gauss_1D(FFyp(:,:,index), meshy, ny, rplus_p, sign * reduY)
    	    call gauss_1D(FFzp(:,:,index), meshz, nz, rplus_p, sign * reduZ)
    	  endif
    	  if(rmin_p .ne. 0.0_dp) then
    	    call gauss_1D_sub(FFxp(:,:,index), meshx, nx, rmin_p,  sign * reduX)
    	    call gauss_1D_sub(FFyp(:,:,index), meshy, ny, rmin_p,  sign * reduY)
    	    call gauss_1D_sub(FFzp(:,:,index), meshz, nz, rmin_p,  sign * reduZ)
    	  endif
    	enddo
    endif


    case(1)




    ! early return if possible
    !I use the same logic to let the code know if a folding is necessary. Depending on the nucleon sizes
    !But I just need it to be non zero, probably there is an architectural choice to make here
    ! because its just a hack based on the previous code and is not relevant to the new form factors
    if(n_gauss_n .eq. 0 .and. n_gauss_p .eq. 0) return

    !---------------------------------------------------------------------------
    ! Harmonic-oscillator correction
    if(hocomform) then
        ! hbar x omega
        hbom  = 41.0d0 * (neutrons + protons)**(-1.0d0/3.0d0)
        ! 2m/hbar^2
        mhb = 2.0d0/(1.0d0/hbm(1)+1.0d0/hbm(2))
        ! B^{-1} = hbar * omega/m * A = 1/2 * A * hbar omega * 2m/hbar^2
        B = sqrt( 1.0d0/( 0.5d0 * hbom/mhb  * (neutrons + protons)))

        if(rplus_n.ne.0.0d0) then
            rplus_n = sqrt(rplus_n**2 - B**2)
        endif
        if(rmin_n.ne.0.0d0) then
            rmin_n   = sqrt(rmin_n**2 - B**2)
        endif

        if(rplus_p.ne.0.0d0) then
            rplus_p = sqrt(rplus_p**2 - B**2)
        endif
        if(rmin_p.ne.0.0d0) then
            rmin_p   = sqrt(rmin_p**2 - B**2)
        endif
    endif


    !here the last dimension is a relicate of the previous strategy two construct the neutron form factor
    ! I ll see if I can get rid of it after
    allocate(FFxn(nx,nx,3), FFyn(ny,ny,3), FFzn(nz,nz,3))
    FFxn = 0.0_dp
    FFyn = 0.0_dp
    FFzn = 0.0_dp

    allocate(FFxp(nx,nx,3), FFyp(ny,ny,3), FFzp(nz,nz,3))
    FFxp = 0.0_dp
    FFyp = 0.0_dp
    FFzp = 0.0_dp

    do sign = -1,+1, 2
      index = 1 + (sign + 1)/2 ! index = 1 for sign = -1, index = 2 for sign = +1

      ! HACK: the multiplication with reduX/Y/Z ensures that the breaking of 
      !       a reflection symmetry automatically leads to Gaussian matrices 
      !       being constructed with no reflection symmetry.

      ! Neutrons

      call galster_1D(FFxn(:,:,index), meshx, nx, sign * reduX)
      call galster_1D(FFyn(:,:,index), meshy, ny,  sign * reduY)
      call galster_1D(FFzn(:,:,index), meshz, nz,  sign * reduZ)

      ! Protons

      call dipole_1D(FFxp(:,:,index), meshx, nx, sign * reduX)
      call dipole_1D(FFyp(:,:,index), meshy, ny, sign * reduY)
      call dipole_1D(FFzp(:,:,index), meshz, nz, sign * reduZ)

    enddo


    case(2)
    ! Friedrich-Walcher 2003 for both proton and neutron.
    ! One component is retained to match the existing matrix interface.

    allocate(FFxn(nx,nx,3), FFyn(ny,ny,3), FFzn(nz,nz,3))
    FFxn = 0.0_dp
    FFyn = 0.0_dp
    FFzn = 0.0_dp

    allocate(FFxp(nx,nx,3), FFyp(ny,ny,3), FFzp(nz,nz,3))
    FFxp = 0.0_dp
    FFyp = 0.0_dp
    FFzp = 0.0_dp

    do sign = -1,+1,2
      index = 1 + (sign + 1)/2

      ! Neutron: FW neutron coefficients.
      call fw_1D(FFxn(:,:,index), meshx, nx, sign*reduX, fw_neutron)
      call fw_1D(FFyn(:,:,index), meshy, ny, sign*reduY, fw_neutron)
      call fw_1D(FFzn(:,:,index), meshz, nz, sign*reduZ, fw_neutron)

      ! Proton: FW proton coefficients.
      call fw_1D(FFxp(:,:,index), meshx, nx, sign*reduX, fw_proton)
      call fw_1D(FFyp(:,:,index), meshy, ny, sign*reduY, fw_proton)
      call fw_1D(FFzp(:,:,index), meshz, nz, sign*reduZ, fw_proton)
    enddo

   case default
      error stop "Unknown nucleon form factor selection"

   end select

end subroutine construct_folding_matrices

end module folding

submodule (functional) functional_fields
!==============================================================================
!
! Implementation submodule of module functional: functional_fields
!  Interface block lives in src_orig/functional.f90.
!
!==============================================================================
implicit none
contains

module function Add_potentialvector(F1, F2) result(F)
    !---------------------------------------------------------------------------
    ! Sum two potential-vectors F1 and F2 to get a new potential-vector F, so
    ! that F_a = F1_a + F2_a for every potential with latin index a.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !     F1, F2 : potential-vectors
    ! Output:
    !     F      : new potential vector
    !---------------------------------------------------------------------------
    type(PotentialVector), intent(in) :: F1, F2
    type(PotentialVector)             :: F

    ! Automatically generated expressions for all Skyrme potentials
$INIPOTENTIALS
$ADD_POTENTIALS

    ! Additions for the Coulomb potentials are always executed
    F%CoulombPotential  = F1%CoulombPotential  + F2%CoulombPotential
    F%ExchangePotential = F1%ExchangePotential + F2%ExchangePotential
  
    if(allocated(F1%Foldedcoul)) then
        F%Foldedcoul      = F1%Foldedcoul     + F2%Foldedcoul
        F%Foldedexchange  = F1%Foldedexchange + F2%Foldedexchange
    endif
end function Add_potentialvector


module function multiply_potentialvector(a, F1) result(F)
    !---------------------------------------------------------------------------
    ! Multiply a potential-vector F1 with a scalar a such that 
    ! F_b = a * F1_b for every potential with latin index b.
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !     a      : scalar 
    !     F1     : potential-vector
    ! Output:
    !     F      : new potential vector
    !---------------------------------------------------------------------------
    type(PotentialVector), intent(in) :: F1
    real(KIND=dp), intent(in)         :: a
    type(PotentialVector)             :: F

$INIPOTENTIALS
$MULTIPLY_POTENTIALS

    F%CoulombPotential  = a*F1%CoulombPotential 
    F%ExchangePotential = a*F1%ExchangePotential
 
    if(allocated(F1%Foldedcoul)) then
      F%Foldedcoul      = a*F1%Foldedcoul     
      F%Foldedexchange  = a*F1%Foldedexchange 
    endif
end function multiply_potentialvector


#if( $FAM == 0)
  module function PVectorInproduct(F1, F2) result(x)
    !---------------------------------------------------------------------------
    ! Define a basic inproduct on the space of the potential vectors.
    ! 
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Input: 
    !   F1, F2 : potentialvectors to calculate the inproduct of. 
    !       
    ! Output: 
    !      x: inproduct value, i.e. < F_1 | F_2 >
    !---------------------------------------------------------------------------
    type(PotentialVector), intent(in) :: F1,F2
    real(KIND=dp) :: x

    x = 0.0d0
$PVECTORINPRODUCT
    
 end function PVectorInproduct
#endif


end submodule functional_fields

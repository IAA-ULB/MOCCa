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
module unit_testing
   !============================================================================
   ! Driver for the in-code unit test suites, run on the converged mean-field
   ! state of a calculation armed with unit_test = .true. in &mesh/.
   !
   ! Suites, in the order they run:
   !   1. angular-momentum tests - return to the caller on success
   !   2. linear-momentum tests  - return to the caller on success
   !   3. pairing tests          - return to the caller on success;
   !       skipped without pairing content in storage (HF scenarios)
   !   4. moments tests          - CONTAIN AN EXIT STATEMENT: they terminate
   !       the program. Arming the flag therefore never yields a physics
   !       calculation with analysis or output files.
   !
   ! A new suite is wired in by adding its use statement and a gated call
   ! below, before the moments suite.
   !============================================================================
   implicit none (type, external)
   private
   public :: run_unit_tests

contains

   subroutine run_unit_tests()
      use geninfo,                  only: unit_test
      use moments_testing,          only: run_moments_tests
      use angular_momentum_testing, only: run_angular_momentum_tests
      use linear_momentum_testing,  only: run_linear_momentum_tests
      use pairing_testing,          only: run_pairing_tests

      if (.not. unit_test) return

      call run_angular_momentum_tests()
      call run_linear_momentum_tests()
      call run_pairing_tests()
      call run_moments_tests()
   end subroutine run_unit_tests

end module unit_testing

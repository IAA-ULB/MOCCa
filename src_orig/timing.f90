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
module timing
!-------------------------------------------------------------------------------
! Timing module for MOCCa, allowing for the definition of times in multiple
! (possibly nested) contexts.
!
! W.R. 2019, but heavily based on earlier work by Christopher Gilbreth on the
! Yale SMMC code in 2010/2014.
!-------------------------------------------------------------------------------
  use compilation,     only : dp
  use geninfo,         only : MPI_RANK, NPROCS, MPI_BLOCK_ASSIGNMENTS
  use iso_fortran_env, only : int64, real64
#if(USE_MPI > 0)
  use geninfo        , only : MPI_COMM_WORLD, MPI_BARRIER
#endif
#if(USE_OpenMP > 0)
  ! The nested-context machinery (one shared context tree keyed on the
  ! master thread's nesting bitmask) is single-thread by construction:
  ! worker threads enter a parallel region with threadprivate state that
  ! does not reproduce the master's nesting, so timer calls from inside
  ! OpenMP parallel regions cannot be recorded consistently. They are
  ! skipped entirely (see start_timer/stop_timer); the time of
  ! OMP-parallel work shows up in the "(internal)" time of the
  ! enclosing, serially-timed section.
  use omp_lib, only : omp_get_level
#endif

  implicit none (type,external)

  public

  !-----------------------------------------------------------------------------
  ! Timer IDs. These are set to values by add_timer().
  integer :: T_wfini, T_wfoutput, T_wfinput
  integer :: T_derivatives, T_derivatives_can, T_evolution, T_ortho, T_MOCCa, T_scf
  integer :: T_scf_book, T_scf_adj, T_scf_save, T_scf_admin
  integer :: T_subspace_rotation, T_subrot_transfo, T_subrot_diag
  integer :: T_calc_sph, T_calc_sph_me, T_update_sph
  integer :: T_densities, T_potentials, T_energy, T_pairing, T_den_ph, T_den_pp
  integer :: T_den_der, T_sphamil, T_coulomb, T_den_can, T_MOI
  integer :: T_den_deriv, T_den_expr, T_den_divJ
  integer :: T_sph_copy, T_sph_dtot, T_sph_action
  integer :: T_COM, T_COM1, T_COM2, T_gaps, T_moments, T_feasible, T_spwfangmom
  integer :: T_chargedensity, T_collective_moi, T_microscopic_pairing
  integer :: T_HFdiag, T_Hortho, T_moment_cutoff, T_norm_ortho, T_diag_ortho
  integer :: T_NablaMElements, T_basistransfo, T_COM2_summation, T_pot_precon
  integer :: T_fam, T_ZPE
  integer :: T_den_perturbed, T_den_perturbed_sym, T_den_perturbed_asym
  integer :: T_den_perturbed_pp, T_spme_perturbed_pp
  integer :: T_lock_ladder, T_sph_pairs, T_mom_apply, T_ev_book
  integer :: T_spme_perturbed, T_spme_perturbed_sym, T_spme_perturbed_asym
  integer :: T_spectrum_solve, T_lobpcg_ortho, T_lobpcg_proj, T_lobpcg_precon
  integer :: T_spectrum_count, T_spectrum_ritz
#if(USE_MPI > 0)
  integer :: T_transfer_psi_1to2,T_transfer_psi_2to1, T_allreduce
#endif
  !-----------------------------------------------------------------------------
  ! There are two ways to record the time:
  !  1. cpu_time measures CPU time (excludes time spent in other programs)
  !  2. system_clock measures walltime
  integer, parameter :: CPU_TIME_ = 1, SYSTEM_CLOCK_ = 2
  integer, parameter :: TIME_TYPE = SYSTEM_CLOCK_
  integer(int64)     :: count_rate  ! Conversion for system_clock()

  !-----------------------------------------------------------------------------
  ! Timing info for a timer in a particular context.
  ! When a timer is started, there are usually other timers going already.
  ! The set of which timers are already going is called a "context", and
  ! is represented by a set of binary on/off flags (the key).
  ! We record times in each context separately.
  type context
     ! Binary description of the context (two int64 lanes, see current_context)
     integer(int64) :: key(2)
     ! Whether this slot holds a real context; used instead of a sentinel
     ! value in key, which would collide with a legitimately negative key
     ! (lane 1's sign bit is timer 64's bit).
     logical        :: in_use
     ! # of times this timer has been started in this context
     integer(int64) :: ncalls
     ! for cpu_time
     real(real64)    :: tstart, tstop
     ! for system_clock
     integer(int64) :: itstart, itstop
     ! Total time so far in this context
     real(real64) :: tsum
  end type context

  !-----------------------------------------------------------------------------
  ! Structure to identify a timer and the contexts in which it's been called
  type timer
     integer :: id
     character(len=64) :: name
     ! Array of context-specific timer structures
     type(context), allocatable :: contexts(:)
     ! When this timer is running, this is the index of the relevant context in
     ! contexts(:). When not running, this is the index of the last context in
     ! which it was executed.
     integer :: context_index
  end type timer

  integer                          :: ntimers = 0
  type(timer), allocatable, target :: timers(:)
  ! Bitmask of the running timers, as two int64 lanes: timer id n occupies
  ! bit mod(n-1,64) of lane 1+(n-1)/64. With 9 FAM timers on top of the base
  ! set, FAM builds exceed 64 timers, so a single int64 mask is not enough.
  integer(int64)                   :: current_context(2) = 0

  ! Forensic tracing of selected timers, enabled by MOCCA_TIMER_TRACE in the
  ! environment: every start/stop of a traced timer writes the OMP nesting
  ! level and the calling thread's context bitmask to stderr, including calls
  ! that the OpenMP guard skips.
  logical              :: timer_trace = .false.
  logical, allocatable :: timer_trace_id(:)


contains

  elemental subroutine init_context(c)
    type(context), intent(inout) :: c
    c%key = 0
    c%in_use = .false.
    c%ncalls  = 0
    c%tstart  = 0
    c%tstop   = 0
    c%itstart = 0
    c%itstop  = 0
    c%tsum    = 0
  end subroutine init_context

  elemental logical function context_bit_set(id)
    !---------------------------------------------------------------------------
    ! True when timer id is currently running (bit set in current_context).
    !---------------------------------------------------------------------------
    integer, intent(in) :: id
    context_bit_set = btest(current_context(1+(id-1)/64), mod(id-1,64))
  end function context_bit_set

  subroutine add_timer(name,id)
    !---------------------------------------------------------------------------
    ! Start a new timer with a name and an ID. Contexts are automatically
    ! assigned.
    !---------------------------------------------------------------------------
    character(len=*), intent(in) :: name
    integer, intent(out) :: id
    type(timer), pointer :: t

    integer(int64) :: count

    call allocate_timers(1)
    if (count_rate == 0) then
       call system_clock(count,count_rate)
    end if

    ntimers = ntimers + 1
    id = ntimers
    if (id > 128) then
       ! The context bitmask holds 2 x 64 bits (see current_context).
       stop "Error: too many timers!"
    end if

    t => timers(id)
    t%id = id
    t%name = name
    allocate(t%contexts(4))
    call init_context(t%contexts)
    t%context_index = 1
  end subroutine add_timer

  subroutine clear_timers()
    ntimers = 0
  end subroutine clear_timers

  subroutine allocate_timers(n)
    !---------------------------------------------------------------------------
    ! Allocate new timers (if necessary).
    !---------------------------------------------------------------------------
    integer, intent(in)      :: n
    integer                  :: new_size
    type(timer), allocatable :: timers_tmp(:)

    if (.not. allocated(timers)) then
       allocate(timers(n+15))
       return
    end if

    if (ntimers + n > size(timers)) then
       new_size = size(timers)
       do
          new_size = new_size*2
          if (new_size >= size(timers) + n) exit
       end do
       allocate(timers_tmp(size(timers)))
       timers_tmp = timers
       deallocate(timers)
       allocate(timers(new_size))
       timers(1:ntimers) = timers_tmp
       deallocate(timers_tmp)
    end if
  end subroutine allocate_timers

  subroutine start_timer(id)
    !---------------------------------------------------------------------------
    ! Start the timer with given id.
    !---------------------------------------------------------------------------
    integer, intent(in) :: id

    type(timer),   pointer :: t
    type(context), pointer :: contexts(:), c
    integer :: i, nc

    if (id < 1 .or. id > ntimers) then
      print *, "Error: invalid timer id"
      print *, id
      stop
    endif

    if (timer_trace .and. id <= size(timer_trace_id)) then
      if (timer_trace_id(id)) then
        block
          integer :: trace_lvl
          trace_lvl = 0
#if(USE_OpenMP > 0)
          trace_lvl = omp_get_level()
#endif
          write (0,'(A,1X,A,1X,A,I0,1X,A,2(1X,I0),1X,A,1X,L1)')            &
          &     'TIMER_TRACE:', 'start', trim(adjustl(timers(id)%name))//' ', &
          &     trace_lvl, 'context=', current_context,                  &
          &     'bit_set=', context_bit_set(id)
        end block
      end if
    end if

#if(USE_OpenMP > 0)
    ! The nested-context machinery (one shared context tree keyed on the
    ! master thread's nesting bitmask) is single-thread by construction.
    ! Timer calls from inside OpenMP parallel regions are skipped
    ! entirely rather than racing on the shared context table; the time
    ! of OMP-parallel work shows up in the "(internal)" time of the
    ! enclosing, serially-timed section.
    if (omp_get_level() > 0) then
       write (0,*) 'TIMER: skipped start of ', trim(adjustl(timers(id)%name)), &
       &           ' at OMP level ', omp_get_level()
       return
    end if
#endif
    t => timers(id)
    if (context_bit_set(id)) then
       write (0,*) "Error: timer ", trim(adjustl(t%name)), " Already running"
       stop
    end if

    ! Find the context we're running in, or add a new one if necessary
    contexts => t%contexts
    nc = size(contexts)
    do i=1,nc
       c => contexts(i)
       if (.not. c%in_use) exit
       if (all(c%key == current_context)) exit
    end do
    if (i > nc) then
       call allocate_more_contexts(t)
       c => t%contexts(i)
    end if

    if (.not. c%in_use) then
       c%key = current_context
       c%in_use = .true.
    end if
    current_context(1+(id-1)/64) = ibset(current_context(1+(id-1)/64), mod(id-1,64))

    if (TIME_TYPE == CPU_TIME_) then
       call cpu_time(c%tstart)
    else if (TIME_TYPE == SYSTEM_CLOCK_) then
       call system_clock(c%itstart)
    else
       stop "Error in timers.f90: invalid time_type"
    end if

    t%context_index = i
    c%ncalls = c%ncalls + 1
  end subroutine start_timer

  subroutine stop_timer(id)
    !---------------------------------------------------------------------------
    ! Stop the timer with given id.
    !---------------------------------------------------------------------------
    integer, intent(in)    :: id
    type(timer), pointer   :: t
    type(context), pointer :: contexts(:), c

    if (timer_trace .and. id <= size(timer_trace_id)) then
      if (timer_trace_id(id)) then
        block
          integer :: trace_lvl
          trace_lvl = 0
#if(USE_OpenMP > 0)
          trace_lvl = omp_get_level()
#endif
          write (0,'(A,1X,A,1X,A,I0,1X,A,2(1X,I0),1X,A,1X,L1)')            &
          &     'TIMER_TRACE:', 'stop', trim(adjustl(timers(id)%name))//' ', &
          &     trace_lvl, 'context=', current_context,                 &
          &     'bit_set=', context_bit_set(id)
        end block
      end if
    end if

#if(USE_OpenMP > 0)
    ! See start_timer: timer calls from inside OpenMP parallel regions
    ! are skipped rather than racing on the shared context table.
    if (omp_get_level() > 0) then
       write (0,*) 'TIMER: skipped stop of ', trim(adjustl(timers(id)%name)), &
       &           ' at OMP level ', omp_get_level()
       return
    end if
#endif

    if (id < 1 .or. id > ntimers) stop "Error: invalid timer id"
    t => timers(id)
    if (.not. context_bit_set(id)) then
       write (0,*) "Error: timer ", trim(adjustl(t%name)), " was already stopped"
       stop
    end if
    contexts => t%contexts

    current_context(1+(id-1)/64) = ibclr(current_context(1+(id-1)/64), mod(id-1,64))
    c => contexts(t%context_index)
    if (.not. all(c%key == current_context)) then
       write (0,*) "Error: tried to stop timer ", trim(t%name), " in wrong context!"
       write (0,*) "Timer's context: ", c%key
       write (0,*) "Expected context: ", current_context
       stop
    end if

    if (TIME_TYPE == CPU_TIME_) then
       call cpu_time(c%tstop)
       c%tsum = c%tsum + c%tstop-c%tstart
    else if (TIME_TYPE == SYSTEM_CLOCK_) then
       call system_clock(c%itstop)
       c%tsum = c%tsum + (c%itstop-c%itstart)/real(count_rate,kind(1.d0))
    else
       stop "Error in timers.f90: invalid time_type"
    end if
  end subroutine stop_timer

  real(KIND=dp) function get_time(id) result(time)
    !---------------------------------------------------------------------------
    ! Get time elapsed for the timer indicated by 'id', allowing for the
    ! possibility that the timer is currently running.
    !---------------------------------------------------------------------------
    integer, intent(in) :: id

    type(timer),   pointer :: t
    type(context), pointer :: c
    real(KIND=dp)          :: tstop
    integer(int64)             :: itstop
    integer                :: i
    logical                :: running

#if(USE_OpenMP > 0)
    ! See start_timer: timer calls from inside OpenMP parallel regions
    ! are skipped rather than racing on the shared context table.
    if (omp_get_level() > 0) return
#endif

    if (id < 1 .or. id > ntimers) stop "Error: get_time(): invalid timer id"
    t => timers(id)

    time = 0.d0
    do i=1,size(t%contexts)
       c => t%contexts(i)
       if (c%in_use) then
          time = time + c%tsum
       end if
    end do

    running = context_bit_set(id)
    if (running) then
       c => t%contexts(t%context_index)
       if (TIME_TYPE == CPU_TIME_) then
          call cpu_time(tstop)
          time = time + tstop-c%tstart
       else if (TIME_TYPE == SYSTEM_CLOCK_) then
          call system_clock(itstop)
          time = time + (itstop-c%itstart)/real(count_rate,kind(1.d0))
       else
          stop "Error in timers.f90: invalid time_type"
       end if
    end if
  end function get_time

  subroutine calc_total_time(total)
    !---------------------------------------------------------------------------
    ! Sum time in all outermost contexts. We'll call this the total.
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(out) :: total
    integer                    :: id, ic
    type(timer), pointer       :: t
    type(context), pointer     :: c

    total = 0.d0
    do id=1,ntimers
       t => timers(id)
       do ic=1,size(t%contexts)
          c => t%contexts(ic)
          if (c%in_use .and. all(c%key == 0)) total = total + c%tsum
       end do
    end do
  end subroutine calc_total_time

  subroutine print_all_timers_flat()
    !---------------------------------------------------------------------------
    !
    !---------------------------------------------------------------------------
    integer :: id, ic, r
    type(timer), pointer   :: t
    type(context), pointer :: c
    real(KIND=DP)          :: time, total
    integer(int64)             :: ncalls
#if(USE_MPI>0)
    integer :: mpi_err
#endif
    do r=1, NPROCS
      if(MPI_RANK == r) then
        if (any(current_context /= 0)) then
           write (*,*) "WARNING: There are timers still running. They should be &
                &stopped"
           write (*,*) "before printing out the timers. Some numbers may be&
                & incorrect."
        end if

        call calc_total_time(total)

        print *, 'Timers of MPI-rank ', r
        write (*,'(a2,tr1,a46,tr2,a10,tr2,a12,tr2,a7)') &
             "id", "Timer name                                    ", &
             "# of calls", "time (s)", "% total"
        write (*,'(2("*"),tr1,46("*"),tr2,10("*"),tr2,12("*"),tr2,7("*"))')
        write (*,'(2x,tr1,a,tr41,tr2,a10,tr2,f12.4,tr2,f6.2,"%")') &
                "TOTAL", "-", total, 100.d0

        do id=1,ntimers
           t => timers(id)
           time = 0.d0
           ncalls = 0
           do ic=1,size(t%contexts)
              c => t%contexts(ic)
              if (c%in_use) then
                 time = time + c%tsum
                 ncalls = ncalls + c%ncalls
              end if
           end do
           write (*,'(i2,tr1,a46,tr2,i10,tr2,f12.4,tr2,f6.2,"%")') &
                t%id, t%name, ncalls, time, time/total * 100.d0
        end do
      endif
#if(USE_MPI>0)
      call MPI_BARRIER(MPI_COMM_WORLD,mpi_err)
#endif
    enddo
  end subroutine print_all_timers_flat

  recursive subroutine print_all_timers_aux(icontext,depth,nsub,tsub,&
       total,prnt)
    !---------------------------------------------------------------------------
    ! Recursively print all timers in a given context, and their subtimers.
    !---------------------------------------------------------------------------
    integer,    intent(in)        :: depth
    integer(int64), intent(in)        :: icontext(2)
    integer,    intent(out)       :: nsub
    real(KIND=DP),    intent(out) :: tsub
    real(KIND=DP),    intent(in)  :: total
    logical,    intent(in)        :: prnt

    integer(int64)                    :: isubcontext(2)
    integer                       :: id, ic, nsub1
    real(KIND=DP)                 :: tsub1, tinternal, tpercent
    type(timer),   pointer        :: t
    type(context), pointer        :: c

    character(len=60) :: spaces, str

    nsub = 0; tsub = 0
    spaces = ' '
    do id=1,ntimers
       t => timers(id)
       do ic=1,size(t%contexts)
          c => t%contexts(ic)
          if (c%in_use .and. all(c%key == icontext)) then
             nsub = nsub + 1
             tsub = tsub + c%tsum
             isubcontext = icontext
             isubcontext(1+(id-1)/64) = ibset(isubcontext(1+(id-1)/64), mod(id-1,64))
             if (prnt) then
                write (str,'(a,a)') spaces(1:depth*2), trim(t%name)
                write (*,'(i2,tr1,a40,tr2,i10,tr2,f12.4,tr2,f6.2,"%")') &
                     id, str, c%ncalls, c%tsum, c%tsum/total*100.d0
             end if
             ! Add up the amount of time spent in subtimers
             call print_all_timers_aux(isubcontext,depth+1,nsub1,tsub1,&
                  total,.false.)
             if (nsub1 > 0 .and. prnt) then
                ! Print amount of time spent in this timer, and not in subtimers
                tinternal = c%tsum - tsub1
                tpercent = tinternal/total*100.d0
                if (tpercent >= .01d0) then
                   write (str,'(a,a)') spaces(1:(depth+1)*2), '(internal)'
                   write (*,'(a2,tr1,a40,tr2,a10,tr2,f12.4,tr2,f6.2,"%")') &
                        '', str, '-', tinternal, tpercent
                end if
             end if
             ! Print all the subtimers
             call print_all_timers_aux(isubcontext,depth+1,nsub1,tsub1,&
                  total,prnt)
          end if
       enddo
    enddo

  end subroutine print_all_timers_aux

  subroutine print_all_timers()
    !--------------------------------------------------------------------------
    ! Print the timing information on a run.
    !
    ! For serial execution, this prints a single table reflecting all calculations.
    ! For parallel execution, this prints one table for every symmetry block
    ! with timing information taken from the lowest rank assigned to that
    ! symmetry block.
    !--------------------------------------------------------------------------
    integer :: nsub, r
    real(real64) :: tsub, total

#if(USE_MPI>0)
    integer :: mpi_err, B
#endif

    call calc_total_time(total)

#if(USE_MPI>0)
    do B=1,8
      call MPI_BARRIER(MPI_COMM_WORLD,mpi_err)
      do r = 0, NPROCS-1
         ! Searching for the first rank assigned to this symmetry block
         if(MPI_BLOCK_ASSIGNMENTS(r+1) == B ) then
            if(MPI_RANK == r) then
               print *,'------------------------------------------------------------------------------'
               print *, 'Timers of rank ', r, ' which deals with block B = ', B
               print *,'------------------------------------------------------------------------------'
               write (*,'(a2,tr1,a40,tr2,a10,tr2,a12,tr2,a7)') &
                     "id", "Timer name                                    ", &
                     "# of calls", "time (s)", "% total"
               write (*,'(2("_"),tr1,40("_"),tr2,10("_"),tr2,12("_"),tr2,7("_"))')
               write (*,'(2x,tr1,a,tr35,tr2,a10,tr2,f12.4,tr2,f6.2,"%")') &
                        "TOTAL", "-", total, 100.d0
               call print_all_timers_aux([0_int64,0_int64],0,nsub,tsub,total,.true.)
               write (*,'(2("_"),tr1,40("_"),tr2,10("_"),tr2,12("_"),tr2,7("_"))')
            endif
            exit
         endif
      enddo
      call MPI_BARRIER(MPI_COMM_WORLD,mpi_err)
   enddo
#else
   r = 0
   print *,'------------------------------------------------------------------------------'
   print *, 'Timers of rank ', r
   print *,'------------------------------------------------------------------------------'
   write (*,'(a2,tr1,a40,tr2,a10,tr2,a12,tr2,a7)') &
         "id", "Timer name                                    ", &
         "# of calls", "time (s)", "% total"
   write (*,'(2("_"),tr1,40("_"),tr2,10("_"),tr2,12("_"),tr2,7("_"))')
   write (*,'(2x,tr1,a,tr35,tr2,a10,tr2,f12.4,tr2,f6.2,"%")') &
            "TOTAL", "-", total, 100.d0
   call print_all_timers_aux([0_8,0_8],0,nsub,tsub,total,.true.)
   write (*,'(2("_"),tr1,40("_"),tr2,10("_"),tr2,12("_"),tr2,7("_"))')
#endif

  end subroutine print_all_timers

  subroutine allocate_more_contexts(t)
    type(timer), intent(inout) :: t

    type(context), allocatable :: tmp(:)
    integer :: nc

    nc = size(t%contexts)
    allocate(tmp(nc))
    tmp = t%contexts
    deallocate(t%contexts)
    allocate(t%contexts(nc*2))
    t%contexts(1:nc) = tmp(1:nc)
    call init_context(t%contexts(nc+1:))
  end subroutine allocate_more_contexts

     subroutine initialize_all_timers(fam)
      !----------------------------------------------------------------------------
      ! Initialize all the timers that have been defined.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Input:
      !       fam (logical), optional :  add fam timers
      ! Output:
      !       NONE
      !----------------------------------------------------------------------------

      logical, intent(in), optional :: fam

      call add_timer('MOCCa', T_MOCCa)
      call add_timer('SCF iterations', T_scf)
      call add_timer('SCF: bookkeeping', T_scf_book)
      call add_timer('SCF: constraint/cranking adjust', T_scf_adj)
      call add_timer('SCF: save potential history', T_scf_save)
      call add_timer('SCF: administration', T_scf_admin)
      call add_timer('Wavefunction initialisation', T_wfini)
      call add_timer('Wavefunction output', T_wfoutput)
      call add_timer('Wavefunction reading', T_wfinput)
      call add_timer('HF-basis Derivatives', T_derivatives)
      call add_timer('Canonical basis Derivatives', T_derivatives_can)
      call add_timer('Spwf evolution', T_evolution)
      call add_timer('Orthonormalization', T_ortho)
      call add_timer('Construction of norm matrix', T_norm_ortho)
      call add_timer('Diagonalisation norm matrix', T_diag_ortho)
      call add_timer('Density calculations', T_densities)
      call add_timer('Density: pp', T_den_pp)
      call add_timer('Density: ph', T_den_ph)
      call add_timer('Density: spwf derive', T_den_deriv)
      call add_timer('Density: expression sweep', T_den_expr)
      call add_timer('Density: divJ per spwf', T_den_divJ)
      call add_timer('Density: derivatives', T_den_der)
      call add_timer('Potential calculations', T_potentials)
      call add_timer('Potential preconditioning', T_pot_precon)
      call add_timer('Energy calculations', T_energy)
      call add_timer('Pairing solver ', T_pairing)
      call add_timer('Sp. Hamiltonian ', T_sphamil)
      call add_timer('SpHamil: pot copy+combine', T_sph_copy)
      call add_timer('SpHamil: on-the-fly derive', T_sph_dtot)
      call add_timer('SpHamil: potential action', T_sph_action)
      call add_timer('Coulomb solver', T_coulomb)
      call add_timer('Can. basis construction', T_den_can)
      call add_timer('Moments of inertia ', T_MOI)
      call add_timer('Centre-of-mass correction ', T_COM)
      call add_timer('COM one-body ', T_COM1)
      call add_timer('COM two-body ', T_COM2)
      call add_timer('Matrix elements summation', T_COM2_summation)
      call add_timer('Matrix elements of \nabla ', T_NablaMElements)
      call add_timer('Pairing gaps ', T_gaps)
      call add_timer('Multipole moments ', T_moments)
      call add_timer('Multipole moments cutoff', T_moment_cutoff)
      call add_timer('Feas. Proj. step ', T_feasible)
      call add_timer('Spwf angular momentum ', T_spwfangmom)
      call add_timer('Charge density folding', T_chargedensity)
      call add_timer('Collective MOIs', T_collective_moi)
      call add_timer('Microscopic pairing', T_microscopic_pairing)
      call add_timer('Gradient orthogonalisation', T_Hortho)
      call add_timer('Construction HF transfo', T_HFDiag)
      call add_timer('Basis transformation', T_Basistransfo)
      call add_timer('Subspace rotation', T_subspace_rotation)
      call add_timer('Spwf transformation', T_subrot_transfo)
      call add_timer('Matrix diagonalisation', T_subrot_diag)
      call add_timer('Calculation of h in subspace', T_calc_sph)
      call add_timer('Matrix elements of h', T_calc_sph_me)
      call add_timer('Update of h in subspace', T_update_sph)
      call add_timer('Locking ladder', T_lock_ladder)
      call add_timer('sphamil pairs', T_sph_pairs)
      call add_timer('Momentum application', T_mom_apply)
      call add_timer('Evolution bookkeeping', T_ev_book)
      call add_timer('Spectrum LOBPCG solve', T_spectrum_solve)
      call add_timer('LOBPCG orthonormalization', T_lobpcg_ortho)
      call add_timer('LOBPCG projected eigensolve', T_lobpcg_proj)
      call add_timer('LOBPCG preconditioner', T_lobpcg_precon)
      call add_timer('Chebyshev spectrum count', T_spectrum_count)
      call add_timer('Spectrum Rayleigh-Ritz', T_spectrum_ritz)
#if( USE_MPI > 0)
      call add_timer('Layout transfer: 1D -> 2D', T_transfer_psi_1to2)
      call add_timer('Layout transfer: 2D -> 1D', T_transfer_psi_2to1)
      call add_timer('MPI_ALLREDUCE calls     ', T_allreduce)
#endif
      if (present(fam)) then
         call add_timer('FAM', T_fam)
         call add_timer('Perturbed densities: ph', T_den_perturbed)
         call add_timer('Perturbed densities: ph, symmetric '   , T_den_perturbed_sym)
         call add_timer('Perturbed densities: ph, antisymmetric', T_den_perturbed_asym)
         call add_timer('Perturbed densities: pp', T_den_perturbed_pp)
         call add_timer('Matrix elements of \delta h', T_spme_perturbed)
         call add_timer('Matrix elements of \delta h: symmetric',     T_spme_perturbed_sym)
         call add_timer('Matrix elements of \delta h: antisymmetric', T_spme_perturbed_asym)
         call add_timer('Matrix elements of \delta \Delta', T_spme_perturbed_pp)
      end if

      block
        integer :: k, envstat
        call get_environment_variable('MOCCA_TIMER_TRACE', status=envstat)
        timer_trace = (envstat == 0)
        if (timer_trace) then
          allocate(timer_trace_id(ntimers))
          timer_trace_id = .false.
          do k=1,ntimers
            timer_trace_id(k) = index(timers(k)%name,'Perturbed densities') == 1 &
                 &              .or. trim(timers(k)%name) == 'Density: ph'      &
                 &              .or. trim(timers(k)%name) == 'Density: pp'
          end do
          write (0,*) 'TIMER_TRACE: enabled for ', count(timer_trace_id), ' timers'
        end if
      end block

   end subroutine initialize_all_timers

end module timing

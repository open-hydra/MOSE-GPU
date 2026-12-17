module MOSE_Wrap_Setup

  implicit none

contains


  !> The setup fill: P (the host truth at setup) packed into the resident P_flat, MOSE_open's Fill_Ghost_Cell on the device,
  !> w back into P, ghost cells included.
  subroutine Fill_Ghost_Cell_Setup ( domain )
    use MOSE_Types_m, only: MOSE_domain_type
    use MOSE_Lib_Extrapolation, only: Fill_Ghost_Cell
    use MOSE_Field_m, only: pack_P_to_flat, unpack_flat_to_P, field_update_P_flat_device, field_update_P_flat_host
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    call pack_P_to_flat ( domain )
    call field_update_P_flat_device ()
    call Fill_Ghost_Cell ( domain )
    !$acc wait
    call field_update_P_flat_host ()
    call unpack_flat_to_P ( domain )
  end subroutine Fill_Ghost_Cell_Setup

  subroutine MOSE_setup ( simulation )
    use MOSE_Types_m
    use MOSE_Parameters_m
    use MOSE_Global_m
    use MOSE_IO_Ini
    use MOSE_IO_Table
    use MOSE_IO_Chemistry
    use MOSE_IO_RANS
    use MOSE_Mod_RANS
    use MOSE_IO_Solution
    use MOSE_Mod_Allocate_Data
    use MOSE_Lib_Multigrid
    use MOSE_IO_BC
    use MOSE_IO_Wall
    use MOSE_Lib_Metrics
    use MOSE_Lib_RK
    use MOSE_Mod_Probes
    use MOSE_Mod_Diagnostic, only : unitRES, unitRES_format
    use MOSE_Lib_Extrapolation
    use MOSE_Lib_Interpolation
    use MOSE_Lib_Soot
    use MOSE_Mod_BlockSplit, only: split_domain_for_mpi, rebuild_IOfield_after_split
    use MOSE_Mod_MPI, only: mpi_is_root, is_local_block
    use MOSE_Mod_GhostExchange, only: build_ghost_schedule, build_local_bc_index
    use MOSE_Mod_BC, only: Setup_BC_Device, Check_Device_Boundary_Types
    use MOSE_Lib_Stencil_Metrics, only: Setup_Stencil_Metrics, stencil_vmet, stencil_on, rec_metric_mode
    use MOSE_Lib_BC, only: visc_metric_dev, conn_fast_dev
    use MOSE_Mod_Explicit, only: Setup_Device_Residency
    use MOSE_Mod_Fluxes,   only: Setup_Quasi2D_W
    use MOSE_IO_Ini_Open,  only: open_dialect

    implicit none
    type(MOSE_simulation_type), intent(inout) :: simulation
    ! Local
    integer :: m, ios


    ! Print Header
    if (mpi_is_root) then
    call Print_Header()
    endif
    
    ! Read input.ini
    call Read_Inifile ( simulation%config )

    ! Allocate container objects Domain and IOfield.
    allocate ( simulation%domain  ( simulation%config%MGL ) )
    allocate ( simulation%IOfield ( simulation%config%MGL ) )
    simulation%domain(1)%itermax = simulation%config%itermax

    ! Read file for initial solution.
    call Read_IC ( simulation%IOfield(1), simulation%config%newrun )

    ! Allocation of data structures and copy solution from IOfield.
    call Setup_Data_Structure ( simulation%domain(1), simulation%IOfield(1), simulation%config%MGL )
    allocate(simulation%config%residuotot(nres))
    
    ! With multigrid, allocate Grid and IOfield 2,...,MGL
    if ( simulation%config%MGL > 1 ) then
      call Setup_Multigrid ( simulation )
    end if
    
    ! Read Boundary Conditions file
    call Setup_BC ( simulation%domain, simulation%config%MGL )
    do m = 1, simulation%config%MGL
      call Check_Device_Boundary_Types ( simulation%domain(m) )
    end do

    ! MPI: split blocks if needed to ensure enough blocks for all ranks
    do m = 1, simulation%config%MGL
      !call split_domain_for_mpi(simulation%domain(m))
      !call rebuild_IOfield_after_split(simulation%IOfield(m), simulation%domain(m))
      call build_ghost_schedule(simulation%domain(m))
      call build_local_bc_index(simulation%domain(m))
    end do

   ! Read grid file and setup metrics in each grid level.
    do m = 1, simulation%config%MGL
      if (mpi_is_root) write(*,'(A28,I1,A3)') ' Computing metrics for Grid ', m, '...'
      call Setup_Metrics ( simulation%domain(m) )
      if (mpi_is_root) write(*,'(A8)') ' ...done'
    end do

    ! Flatten the boundary-face list into plain device-mappable
    ! arrays (after Setup_BC has filled bc(:) and n_bf). CPU-only no-op otherwise.
    do m = 1, simulation%config%MGL
      call Setup_BC_Device ( simulation%domain(m) )
    end do

    ! diffusive-metric = stencil (MOSE_open 1.0.0): the face and source metrics from the differences of the cell centres,
    ! with the nodes and the ghost metrics of every block still held (before deallocate_remote_computation_data)
    ! (one set of stencil arrays: the multigrid levels would overwrite each other)
    if ( stencil_on .and. simulation%config%MGL > 1 ) &
      error stop 'diffusive-metric = stencil is not yet on the GPU with more than one multigrid level: use mean'
    ! with more than one multigrid level the record metrics of connection-metric = inverse-mean are not applied (one set of
    ! arrays): the cell metrics, with a note
    if ( simulation%config%MGL > 1 ) then
      if ( mpi_is_root ) write(*,'(A)') ' [metric] more than one multigrid level: connection-metric = inverse-mean not applied'// &
                                        ' (the cell metrics at the connections)'
    else
      call Setup_Stencil_Metrics ( simulation%domain(1), wall_ghost_key )
    end if
    if ( rec_metric_mode > 0 ) then
      ! the records take the face metric of the stencil (2) or the inverse-mean metric of MOSE_open at the connections (1);
      ! with the stencil the connections take their lean twin, the one with the stencil branch
      visc_metric_dev = rec_metric_mode
      if ( rec_metric_mode == 2 ) conn_fast_dev = 2
      !$acc update device(visc_metric_dev, conn_fast_dev)
    end if

    ! Print simulation info onto the logfile/shell.
    if (mpi_is_root) then
    call Print_Shell_Info ( simulation%config )
    endif

    ! Setup probes location, output files, and variables to be printed.
    call Setup_Probes ( simulation%domain(1) )

    ! Solution setup
    call Output_Solution_Setup ( simulation%IOfield, simulation%config%MGL )

    ! Initialize Wall file
    if (WALL .and. mpi_is_root) call Initialize_Wall_File ( simulation%domain(1), simulation%IOfield(1)%tec%extension)
  
    ! Residual history file (only root writes)
    if (mpi_is_root) then
      open(newunit=unitRES,file='OUTPUT/'//trim(MOSE_phase_prefix)//'residual-history.dat',status='unknown',form='formatted')
      if ( .not. simulation%config%newrun ) then
        ios = 0
        do while ( ios == 0 )
          read (unitRES, *, iostat=ios)
        enddo
        backspace (unitRES)
      endif
    end if

    ! Setting the format for writing residual_history file
    write(unitRES_format,'(A11,I0,A7)') '(I8,E20.10,', nres, 'E20.10)'

    ! Initialize run variables depending on scheme
    select case (trim(simulation%config%solver_name))

      case ('explicit')

        simulation%config%MG_level = simulation%config%MGL

        do m = 1, simulation%config%MGL
          simulation%domain(m)%iter = 0

          if (simulation%config%newrun) then
            if (simulation%config%time_accurate) then
              simulation%domain(m)%time = 0.0d0
            else
              simulation%domain(m)%time = -1.0d0
            endif
            simulation%config%iter_general = 0
          else
            if (simulation%config%time_accurate) then
              simulation%domain(m)%time = simulation%IOfield(m)%solutiontime
              simulation%config%iter_general = 0
            else
              simulation%config%iter_general = int(simulation%IOfield(m)%solutiontime)
              simulation%domain(m)%time = -1.d0
            endif
          endif
          simulation%config%time_from_call = simulation%domain(m)%time
          simulation%config%iter_from_call = 0
          simulation%config%dump_dt = obj_io%sol_dtime   ! dump-clip period (a runtime re-read of sol-dtime is NOT followed)
        enddo
        ! mr-restart: the counters and the multirate partition of a native restart file (OUTPUT/field_state_r<rank>.bin)
        if ( .not. simulation%config%newrun ) call Read_Restart_State ( simulation )
        ! MOSE_open dialect: the restart counters MOSE_open 1.0.0 writes with its solutions (the CFL ramp and the unit of
        ! res-threshold go on from them, as MOSE_open)
        if ( .not. simulation%config%newrun .and. open_dialect ) call Read_Open_Restart_Counters ( simulation%config )
        ! MOSE_open: w (v) zero and not integrated in planar quasi-2D / 1-D cases with symmetry k (j) faces, on P before the
        ! device copy
        call Setup_Quasi2D_W ( simulation%domain(1) )
        call Setup_Device_Residency ( simulation%domain(1) )
        call Fill_Ghost_Cell_Setup ( simulation%domain(1) )

        ! Interpolate initial solution on coarser domains
        if ( simulation%config%MGL > 1 ) then
          do m = 2, simulation%config%MGL
            call Restriction ( Fine=simulation%domain(m-1), Coarse=simulation%domain(m) )
            call Fill_Ghost_Cell_Setup ( simulation%domain(m) )
          end do
        endif

    end select

    ! Deallocate heavy arrays from non-local blocks to save memory.
    ! Must run AFTER Setup_Metrics (needs node/M/dl on all blocks),
    ! Setup_Probes (needs node on all blocks), and solver init
    ! (Restriction needs vol/P on all blocks).
    do m = 1, simulation%config%MGL
      call deallocate_remote_computation_data(simulation%domain(m))
    end do

    ! Calculate time at beginning of simulation
    call Cpu_Time ( simulation%config%cputime(1) )


    contains


      subroutine Print_Header()

        write(*,*)
        write(*,'(A89)')'_/\\\\____________/\\\\________/\\\\\___________/\\\\\\\\\\\_____/\\\\\\\\\\\\\\\__      '
        write(*,'(A89)')'_\/\\\\\\________/\\\\\\______/\\\///\\\_______/\\\/////////\\\__\/\\\///////////___     '
        write(*,'(A89)')' _\/\\\//\\\____/\\\//\\\____/\\\/__\///\\\____\//\\\______\///___\/\\\______________    '
        write(*,'(A89)')'  _\/\\\\///\\\/\\\/_\/\\\___/\\\______\//\\\____\////\\\__________\/\\\\\\\\\\\______   '
        write(*,'(A89)')'   _\/\\\__\///\\\/___\/\\\__\/\\\_______\/\\\_______\////\\\_______\/\\\///////_______  '
        write(*,'(A89)')'    _\/\\\____\///_____\/\\\__\//\\\______/\\\___________\////\\\____\/\\\______________ '
        write(*,'(A89)')'     _\/\\\_____________\/\\\___\///\\\__/\\\______/\\\______\//\\\___\/\\\______________'
        write(*,'(A89)')'      _\/\\\_____________\/\\\_____\///\\\\\/______\///\\\\\\\\\\\/____\/\\\\\\\\\\\\\\\_'
        write(*,'(A89)')'       _\///______________\///________\/////__________\///////////______\///////////////_'
        write(*,*)
        write(*,*)
        write(*,'(A89)') "  MO•dern  /'mɒd.ən/  n. 1. Relating to the present or recent times as opposed to the    "
        write(*,'(A89)') '  remote past.                                                                           '
        write(*,'(A89)') '  2. Characterized by or using the most up-to-date techniques, ideas, or equipment.      '
        write(*,'(A89)') '  3. Denoting the form of language that is currently used as opposed to any earlier form.'
        write(*,'(A89)') "  SE•quel  /'si:kw(ə)l/  n. 1. A published, broadcast, or recorded work that continues   "
        write(*,'(A89)') '  the story or develops the theme of an earlier one.                                     '
        write(*,'(A89)') '  2. Something that takes place after or as a result of an earlier event.                '
        write(*,*)
        write(*,'(A89)') '                                                               Oxford English Dictionary '
        write(*,*)
                                           
      end subroutine Print_Header


      subroutine Print_Shell_Info( config )
        use MOSE_Global_m
        implicit none
        type(config_type), intent(in) :: config
        ! Local
        character(llen) :: eosword

        write(*,*)
        write(*,'(A)')   ' IO specifications:'
        write(*,'(2A)')  ' - Initial Conditions --> ',trim(obj_io%nameinit)
        write(*,'(4A)')  ' - Backup format      --> ',trim(obj_io%bck_format(1)),' ',trim(obj_io%bck_format(2))
        write(*,'(4A)')  ' - Solution format    --> ',trim(obj_io%sol_format(1)),' ',trim(obj_io%sol_format(2))

        eosword = 'Ideal'

        write(*,*)
        write(*,'(A)')   ' Gas model:'
        write(*,'(2A)')  ' - Equation of state  --> ', trim(eosword)
        write(*,'(A,I4)')' - Number of species  -->', nsc
        write(*,'(A,I4)')' - Momentum equations -->', nw - nsc
        write(*,*)

        write(*,'(A)')   ' RANS specifications:'
        write(*,'(2A)')  ' - Turbulence model   --> ', trim(obj_rans%rans_name)
        write(*,*)

        if (obj_chem%reactive) then
          write(*,'(A)') ' Chemistry specifications:'
          write(*,*) ' - Mechanism          --> ', trim(obj_chem%mechanism_name)
          write(*,*) ' - Strang operator splitting'
          write(*,*) ' - ODE solver         --> ', trim(obj_chem%ode_name)
           if ( size(obj_chem%no_chem_list) == 0 ) then
            write(*,*) ' - Chemistry active in all blocks'
          else
            write(*,'(A, I0, *( " ", I0))') ' - Blocks without chemistry --> ', obj_chem%no_chem_list
          endif
          write(*,*)
        endif

        if (obj_soot%is_on) then
          write(*,'(A)') ' Soot model specifications:'
          if (trim(obj_soot%model_name)=='LL91') then
            write(*,*) ' - Mechanism          --> Leung (1991)'
          elseif (trim(obj_soot%model_name)=='LIN') then
            write(*,*) ' - Mechanism          --> Lindsted (1994)'
          end if
          if (nsoot==1) then
            write(*,*) ' - C(gr) => Heavy Gas'
          endif
          write(*,*)
        end if

        if (npass>0) then
            write(*,'(A,I5)')' - Number of Passive scalars  --> ', npass
        endif

        write(*,'(A)')' Numerical scheme:'
        if (index(trim(config%limiter_name),'IORD')>0) then
          write(*,'(A)')' - Space  --> I order'
        else
          write(*,'(2A)')' - Space  --> II order with ',trim(config%limiter_name)
        endif
        if (simulation%config%solver_name=='explicit') then
          if (obj_rk%n_RK==1) then
            write(*,'(A)',advance='no') ' - Time   --> explicit Euler'
          else
            write(*,'(2A,I2)',advance='no') ' - Time   --> ', trim(config%solver_name), obj_rk%n_RK
          endif
          write(*,'(3A)')' over the ',trim(config%intvar_name),' variables'
        else
          write(*,'(2A,I2)') ' - Time   --> implicit Euler Newton-Krylov'
        endif
        write(*,'(2A)')' - Fluxes --> ',trim(config%riemann_name)
        write(*,*)

        if ( simulation%config%MGL > 1 ) then
          write(*,'(A21,I1,A8)') ' Full Multigrid with ', config%MGL, ' levels.'
          write(*,*)
        endif

    end subroutine Print_Shell_Info

  
  end subroutine MOSE_setup


  !> mr-restart: read OUTPUT/<field>_state_r<rank>.bin next to the native restart file (Wrap_Postprocess
  !> Write_Restart_State). Applied only if its time is the time of the field read, to the bit; else a warning and nothing.
  !> The restart counters of a MOSE_open 1.0.0 solution (IO_Solution of MOSE_open: DATASETAUXDATA MOSE_ITERATION and
  !> MOSE_RES_REFERENCE at the end of a Tecplot ASCII file): the iteration count of the finest level, which the CFL ramp goes
  !> on from (Compute_dt), and the unit of res-threshold (Explicit_Step). Read from the tail of the restart file; a file
  !> without them (a GPU solution, another format) leaves both as for a new run, as MOSE_open does with a file without
  !> counters.
  subroutine Read_Open_Restart_Counters ( config )
    use iso_fortran_env, only: R8 => real64
    use MOSE_Types_m,    only: config_type
    use MOSE_IO_Solution, only: obj_io
    use MOSE_Mod_MPI,    only: mpi_is_root
    implicit none
    type(config_type), intent(inout) :: config
    ! Local
    integer, parameter :: ntail = 8192
    character(len=ntail) :: tail
    integer :: u, ios, fsize, n0, nr
    real(R8) :: v
    logical :: fit, fres

    fit = .false.; fres = .false.
    if ( index(obj_io%nameinit, '.tec', back=.true.) /= len_trim(obj_io%nameinit) - 3 ) return
    open ( newunit=u, file=trim(obj_io%nameinit), access='stream', form='unformatted', status='old', action='read', iostat=ios )
    if ( ios /= 0 ) return
    inquire ( unit=u, size=fsize )
    nr = min(ntail, fsize)
    n0 = fsize - nr + 1
    tail = ' '
    read ( u, pos=n0, iostat=ios ) tail(1:nr)
    close ( u )
    if ( ios /= 0 ) return
    call aux ( 'MOSE_ITERATION', v, fit )
    if ( fit ) config % restart_iteration = nint(v)
    call aux ( 'MOSE_RES_REFERENCE', v, fres )
    if ( fres ) then
      config % res_reference = v
      config % res_restored  = .true.
    end if
    if ( mpi_is_root .and. ( fit .or. fres ) ) write(*,'(A,I0,A,ES12.5,A)') &
      ' [MOSE_open input] restart counters of the MOSE_open solution: iteration ', config % restart_iteration, &
      ' (the CFL ramp goes on from it), residual reference ', config % res_reference, ' (the unit of res-threshold)'

  contains

    subroutine aux ( key, val, found )
      character(len=*), intent(in) :: key
      real(R8), intent(out) :: val
      logical,  intent(out) :: found
      integer :: k, q1, q2, e
      found = .false.; val = 0.0_R8
      k = index(tail(1:nr), 'DATASETAUXDATA '//key//' ')
      if ( k == 0 ) return
      q1 = index(tail(k:nr), '"') + k - 1
      if ( q1 < k ) return
      q2 = index(tail(q1+1:nr), '"') + q1
      if ( q2 <= q1 ) return
      read ( tail(q1+1:q2-1), *, iostat=e ) val
      found = ( e == 0 )
    end subroutine aux

  end subroutine Read_Open_Restart_Counters


  subroutine Read_Restart_State ( simulation )
    use MOSE_Types_m
    use MOSE_IO_Solution, only: obj_io
    use MOSE_Mod_MPI, only: mpi_rank_, mpi_is_root
    use MOSE_Mod_Multirate_Partition, only: MR_Read_State
    use MOSE_Wrap_Postprocess, only: id_stampa
    implicit none
    type(MOSE_simulation_type), intent(inout) :: simulation
    integer   :: u, ver, it, itg, ntd, k, ids
    real(8)   :: t, tfc
    logical   :: ex, ok
    character(len=16)  :: rk_
    character(len=512) :: fname
    if ( trim(obj_io%rst_format(1)) /= 'native' ) return
    k = index(obj_io%nameinit, '.bin', back=.true.)
    if ( k <= 1 ) return
    write(rk_,'(I0)') mpi_rank_
    fname = obj_io%nameinit(1:k-1)//'_state_r'//trim(rk_)//'.bin'
    inquire ( file=trim(fname), exist=ex )
    if ( .not. ex ) then
      if ( mpi_is_root ) write(*,'(A)') ' [restart] no '//trim(fname)//': counters and multirate partition start afresh'
      return
    end if
    open ( newunit=u, file=trim(fname), form='unformatted', access='stream', status='old', convert='big_endian' )
    read(u) ver
    ! version 2 also holds the number of the output files (id_stampa: field<n>.tec goes on from the run that wrote it)
    ids = -1
    if ( ver >= 2 ) then
      read(u) t, it, itg, ntd, tfc, ids
    else
      read(u) t, it, itg, ntd, tfc
    end if
    if ( t /= simulation%domain(1)%time ) then
      if ( mpi_is_root ) write(*,'(A,ES24.16,A,ES24.16)') ' [restart] WARNING: '//trim(fname)//' is of time ', t, &
        ', the field of ', simulation%domain(1)%time, ': ignored'
      close(u); return
    end if
    simulation%domain(1)%iter = it
    simulation%config%iter_general = itg
    obj_io%n_tdump = ntd
    if ( ids >= 0 ) id_stampa = ids
    simulation%config%time_from_call = tfc
    call MR_Read_State ( simulation%domain(1), u, ok )
    close(u)
    if ( mpi_is_root ) write(*,'(A,I0,A,I0,A,I0,A,L1)') ' [restart] '//trim(fname)//': iter ', it, ', time-based dumps ', ntd, &
      ', output files ', max(ids, 0), ', multirate partition ', ok
  end subroutine Read_Restart_State


end module MOSE_Wrap_Setup

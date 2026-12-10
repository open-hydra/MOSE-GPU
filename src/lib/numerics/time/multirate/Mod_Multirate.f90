!> Multirate: the driver of the levels, in place of the RK loop of Explicit_Step when multirate = t (doc/archive/
!> MULTIRATE_PLAN.md of branch multirate, sec. 1.3 and 1.4). Over the macro step DT a cell of level l takes 2**l Heun steps
!> of h_l = DT / 2**l:
!>   MR_Advance(l, k0):  wo := w on the level-l cells
!>                       Heun stage 1 of level l at k0
!>                       if l < L: stash the level-l halo, MR_Advance(l+1, k0), MR_Advance(l+1, k0 + h_l/2), put it back
!>                       Heun stage 2 of level l at k0 + h_l
!> At stage 1 of level l every finer level is at the start of the step, at stage 2 at its end: only the coarser levels need a
!> state at the stage time, w = wo + theta (w1 - wo) on their halo (wo the start, w1 the stage-1 predictor; theta = 0 and 1
!> give wo and w1 exactly). Times are counted in ticks of the finest sub-step DT / 2**L, so theta and the stage times of the
!> boundary data (667 = MOSE_open 410) are exact; with one level the stages are those of the explicit RK2 step, bit for bit.
!> The stage kernels work on the boxes of the stage's level (Lib_Multirate_Base) and update only its cells.
module MOSE_Mod_Multirate
  use iso_fortran_env, only: R8 => real64, I8 => int64
  use MOSE_Lib_Multirate_Base
  implicit none
  private
  public :: MR_Macro_Step

  integer(I8), save :: tau_tick(0:MR_LMAX_HARD) = 0   !< the tick each level's current step started at

contains


  !> One macro step of the ladder over [time_old, time_old + DT], DT = domain%dtglobal (Compute_dt + Set_Global_dt set the
  !> levels and each cell's sub-step). Called outside any OpenMP parallel region.
  subroutine MR_Macro_Step ( domain, config, External_Function, time_old )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: mpi_is_root
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    type(config_type),      intent(inout) :: config
    external :: External_Function
    real(R8), intent(in) :: time_old
    integer    :: l, c
    integer(8) :: c0_, c1_, cr_
    character(len=6), parameter :: cname(MR_NCALL) = (/ '  halo', ' ghost', 'thermo', '  flux', '    bc', '   ext', &
                                                        '  rans', '   new' /)
    call system_clock ( c0_, cr_ )
    do l = 0, obj_mr%L
      obj_mr%h_lev(l) = domain % dtglobal / ( 2.0_R8 ** l )   ! = the dtlocal of the level's cells (MR_Set_Local_dt)
    end do
    call MR_Advance ( domain, config, External_Function, 0, 0_I8, time_old )
    call system_clock ( c1_ )
    obj_mr%tmacro = obj_mr%tmacro + real(c1_ - c0_, R8) / real(cr_, R8)
    if ( mpi_is_root .and. obj_mr%nprint > 0 ) then
      if ( mod(domain%iter, obj_mr%nprint) == 0 ) then
        write(*,'(A)',advance='no') ' [MR]   stage wall s / stages per level (rank 0):'
        do l = 0, obj_mr%L
          write(*,'(A,I0,A,F9.2,A,I0)',advance='no') '  L', l, ' ', obj_mr%tlev(l), ' / ', obj_mr%nlev(l)
        end do
        write(*,'(A)') ''
        write(*,'(A,F10.2,A,F10.2,A,F9.2,A,F9.2)') ' [MR]   wall s (rank 0): macro steps ', obj_mr%tmacro, '  stages ', &
          sum(obj_mr%tlev(0:obj_mr%L)), '  partition ', obj_mr%tpart, '  of which full ', obj_mr%tfull
        if ( obj_mr%profile ) then
          write(*,'(A,8(A,A))') ' [MR]   profile wall ms per stage (rank 0):', ('  ', cname(c), c = 1, MR_NCALL)
          do l = 0, obj_mr%L
            write(*,'(A,I0,A,8(F8.2))') ' [MR]     L', l, '                               ', &
              ( 1.0e3_R8 * obj_mr%tcall(c,l) / real(max(obj_mr%nlev(l),1), R8), c = 1, MR_NCALL )
          end do
          write(*,'(A)') ' [MR]   profile ghost ms per stage (rank 0):     phys  q2dval  q2dlay    conn  q2dedg   passB   chim' &
                         // '  410 stages'
          do l = 0, obj_mr%L
            write(*,'(A,I0,A,7(F8.2),I8)') ' [MR]     L', l, '                               ', &
              ( 1.0e3_R8 * obj_mr%tgh(c,l) / real(max(obj_mr%nlev(l),1), R8), c = 1, 7 ), nint(obj_mr%tgh(8,l))
          end do
          write(*,'(A,F9.2,A,F9.2,A,F9.2,A,F9.2)') ' [MR]   profile wall s (rank 0): Compute_dt ', obj_mr%tit(1), &
            ' (partition ', obj_mr%tpart, ')  rest of the step ', obj_mr%tit(2), '  between steps ', obj_mr%tit(3)
          write(*,'(A,I0,A,9(F8.2))') ' [MR]   profile full partitions (', obj_mr%nfull, ') wall s: levels boxes ' // &
            'iface+bc faces+cells ghost bclist thermo halo halo_near', obj_mr%tpb(1:9)
        end if
      end if
    end if
  end subroutine MR_Macro_Step


  recursive subroutine MR_Advance ( domain, config, External_Function, l, k0, time_old )
    use MOSE_Types_m
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    type(config_type),      intent(inout) :: config
    external :: External_Function
    integer,     intent(in) :: l
    integer(I8), intent(in) :: k0
    real(R8),    intent(in) :: time_old
    integer(I8) :: hk
    hk = 2_I8 ** ( obj_mr%L - l )          ! the level's step in ticks
    tau_tick(l) = k0
    call MR_Copy_State ( domain, l )
    call MR_Stage ( domain, config, External_Function, l, 1, k0, time_old )
    if ( l < obj_mr%L ) then
      call MR_Halo_Save ( l )
      call MR_Advance ( domain, config, External_Function, l + 1, k0, time_old )
      call MR_Advance ( domain, config, External_Function, l + 1, k0 + hk/2, time_old )
      call MR_Halo_Interp ( l, 1.0_R8 )     ! the stage-1 predictor back on the halo for stage 2
    end if
    call MR_Stage ( domain, config, External_Function, l, 2, k0 + hk, time_old )
  end subroutine MR_Advance


  !> One Heun stage of level l at tick k: the stage sequence of Explicit_Step with the level's boxes armed.
  subroutine MR_Stage ( domain, config, External_Function, l, irk, k, time_old )
    use MOSE_Types_m
    use MOSE_Global_m,          only: RANS
    use MOSE_Lib_Extrapolation, only: Fill_Ghost_Cell, Extrapolate_Wall
    use MOSE_Mod_Thermo_Cache,  only: Refresh_Thermo_Cache
    use MOSE_Mod_Fluxes,        only: Fluxes
    use MOSE_Mod_BC,            only: BC_Fluxes
    use MOSE_Lib_RANS,          only: RANS_Source_Terms
    use MOSE_Lib_Newstate,      only: RK_Newstate
    use MOSE_Mod_BC_Q2D,        only: q2d_time, q2d_time_set
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    type(config_type),      intent(inout) :: config
    external :: External_Function
    integer,     intent(in) :: l, irk
    integer(I8), intent(in) :: k
    real(R8),    intent(in) :: time_old
    integer    :: m
    integer(8) :: c0_, c1_, cr_, ct_
    real(R8)   :: theta
    call system_clock ( c0_, cr_ )
    ct_ = c0_
    ! the coarser levels' halo at this stage's time
    do m = 0, l - 1
      theta = real( k - tau_tick(m), R8 ) / real( 2_I8 ** (obj_mr%L - m), R8 )
      if ( mr_halo_near(l) ) then
        call MR_Halo_Interp_Near ( m, l, theta )   ! mr-ghost-near: only the halo cells the stage reads
      else
        call MR_Halo_Interp ( m, theta )
      end if
    end do
    call mr_toc ( 1, l, ct_ )
    obj_mr%lcur = l; obj_mr%irkcur = irk; obj_mr%in_stage = .true.
    ! boundary data of type 667 (MOSE_open 410): the state of the file at the stage time
    q2d_time = time_old + real(k, R8) * domain % dtglobal / ( 2.0_R8 ** obj_mr%L )
    q2d_time_set = .true.
    call Fill_Ghost_Cell ( domain );      call mr_toc ( 2, l, ct_ )
    call Refresh_Thermo_Cache ( domain ); call mr_toc ( 3, l, ct_ )
    call Fluxes ( domain );               call mr_toc ( 4, l, ct_ )
    call BC_Fluxes ( domain );            call mr_toc ( 5, l, ct_ )
    call External_Function ( domain );    call mr_toc ( 6, l, ct_ )
    if ( RANS ) then
      call Extrapolate_Wall ( domain )
      call RANS_Source_Terms ( domain )
    end if
    call mr_toc ( 7, l, ct_ )
    call RK_Newstate ( domain, irk )
    obj_mr%in_stage = .false.
    !$acc wait
    call mr_toc ( 8, l, ct_ )
    call system_clock ( c1_ )
    obj_mr%tlev(l) = obj_mr%tlev(l) + real(c1_ - c0_, R8) / real(cr_, R8)
    obj_mr%nlev(l) = obj_mr%nlev(l) + 1
  end subroutine MR_Stage

  !> mr-profile: the wall since ct_ (after a device wait) goes to call c of level l; ct_ moves to now.
  subroutine mr_toc ( c, l, ct_ )
    implicit none
    integer,    intent(in)    :: c, l
    integer(8), intent(inout) :: ct_
    integer(8) :: c1_, cr_
    if ( .not. obj_mr%profile ) return
    !$acc wait
    call system_clock ( c1_, cr_ )
    obj_mr%tcall(c,l) = obj_mr%tcall(c,l) + real(c1_ - ct_, R8) / real(cr_, R8)
    ct_ = c1_
  end subroutine mr_toc


  !> wo := w on the cells of level l (the start of their step). One level: the whole-field copy of the explicit step.
  subroutine MR_Copy_State ( domain, l )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    use MOSE_Field_m, only: field_copy_P_flat_to_PO_flat
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: l
    integer :: b, ib
    if ( obj_mr%L == 0 ) then
      call field_copy_P_flat_to_PO_flat ()
      return
    end if
    ! a list level (mr-list-level): the level's cells of every block in one launch, the cells the box copy takes
    if ( obj_mr%listlev >= 0 .and. l >= obj_mr%listlev ) then
      if ( mrcl(l)%n > 0 ) call mr_copy_level_list ( mrcl(l)%c, mrcl(l)%n )
      return
    end if
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      do ib = 1, mrb(b)%nbox(l)
        call mr_copy_level_blk ( b, domain%blk(b)%dtlocal, domain%blk(b)%dim, mrb(b)%box(:,ib,l), obj_mr%h_lev(l) )
      end do
    end do
  end subroutine MR_Copy_State

  subroutine mr_copy_level_blk ( b, dtl, n, bx, hsel )
    use MOSE_Global_m, only: gc, nprim
    use MOSE_Field_m,  only: P_flat, PO_flat, field_block_index_params
    implicit none
    integer,  intent(in) :: b, n(3), bx(6)
    real(R8), intent(in) :: dtl(n(1),n(2),n(3)), hsel
    integer  :: i, j, k, v, c0, boff, pi, pj, i0, i1, j0, j1, k0, k1
    real(R8) :: h_
    call field_block_index_params ( b, boff, pi, pj )
    i0 = bx(1); i1 = bx(2); j0 = bx(3); j1 = bx(4); k0 = bx(5); k1 = bx(6); h_ = hsel
    !$acc parallel loop collapse(3) gang vector present(P_flat, PO_flat, dtl) private(c0, v)
    do k = k0, k1
    do j = j0, j1
    do i = i0, i1
      if ( dtl(i,j,k) /= h_ ) cycle
      c0 = boff + (i+gc-1) + (j+gc-1)*pi + (k+gc-1)*pi*pj + 1
      do v = 1, nprim
        PO_flat(c0, v) = P_flat(c0, v)
      end do
    end do
    end do
    end do
  end subroutine mr_copy_level_blk


  subroutine mr_copy_level_list ( cl, n )
    use MOSE_Global_m, only: nprim
    use MOSE_Field_m,  only: P_flat, PO_flat
    implicit none
    integer, intent(in) :: n, cl(n)
    integer :: e, v
    !$acc parallel loop collapse(2) gang vector present(P_flat, PO_flat, cl)
    do v = 1, nprim
      do e = 1, n
        PO_flat(cl(e), v) = P_flat(cl(e), v)
      end do
    end do
  end subroutine mr_copy_level_list

  !> The stage-1 predictor of the level-m halo cells, stashed before the finer levels run.
  subroutine MR_Halo_Save ( m )
    implicit none
    integer, intent(in) :: m
    if ( .not. allocated(mrh) ) return
    if ( mrh(m)%n == 0 ) return
    call mr_halo_save_list ( mrh(m)%c, mrh(m)%ws, mrh(m)%n )
  end subroutine MR_Halo_Save

  subroutine mr_halo_save_list ( c, ws, n )
    use MOSE_Global_m, only: nprim
    use MOSE_Field_m,  only: P_flat
    implicit none
    integer,  intent(in)    :: n, c(n)
    real(R8), intent(inout) :: ws(n, nprim)
    integer :: e, v
    !$acc parallel loop collapse(2) gang vector present(P_flat, c, ws)
    do v = 1, nprim
      do e = 1, n
        ws(e, v) = P_flat(c(e), v)
      end do
    end do
  end subroutine mr_halo_save_list

  !> w = wo + theta (w1 - wo) on the level-m halo cells: wo exactly at theta = 0, the stashed predictor w1 at theta = 1.
  subroutine MR_Halo_Interp ( m, theta )
    implicit none
    integer,  intent(in) :: m
    real(R8), intent(in) :: theta
    if ( .not. allocated(mrh) ) return
    if ( mrh(m)%n == 0 ) return
    call mr_halo_interp_list ( mrh(m)%c, mrh(m)%ws, mrh(m)%n, theta )
  end subroutine MR_Halo_Interp

  !> A list level with mr-ghost-near reads its own subset of each coarser halo (Mod_Multirate_Partition mr_build_halo_near).
  logical function mr_halo_near ( l )
    integer, intent(in) :: l
    mr_halo_near = .false.
    if ( .not. allocated(mrhn) ) return
    if ( obj_mr%listlev < 0 .or. l < max(obj_mr%listlev, 1) .or. l > ubound(mrhn,2) ) return
    mr_halo_near = .true.
  end function mr_halo_near

  !> MR_Halo_Interp on the cells of the halo of m that the stage of level l reads: the same expression, the predictor of
  !> each cell from its row of the whole halo's ws.
  subroutine MR_Halo_Interp_Near ( m, l, theta )
    implicit none
    integer,  intent(in) :: m, l
    real(R8), intent(in) :: theta
    if ( mrhn(m,l)%n == 0 ) return
    call mr_halo_interp_near_list ( mrhn(m,l)%c, mrhn(m,l)%pos, mrh(m)%ws, mrhn(m,l)%n, mrh(m)%n, theta )
  end subroutine MR_Halo_Interp_Near

  subroutine mr_halo_interp_near_list ( c, pos, ws, n, nw, theta )
    use MOSE_Global_m, only: nprim
    use MOSE_Field_m,  only: P_flat, PO_flat
    implicit none
    integer,  intent(in) :: n, nw, c(n), pos(n)
    real(R8), intent(in) :: ws(nw, nprim), theta
    integer  :: e, v
    real(R8) :: th
    th = theta
    if ( th <= 0.0_R8 ) then
      !$acc parallel loop collapse(2) gang vector present(P_flat, PO_flat, c)
      do v = 1, nprim
        do e = 1, n
          P_flat(c(e), v) = PO_flat(c(e), v)
        end do
      end do
    else if ( th >= 1.0_R8 ) then
      !$acc parallel loop collapse(2) gang vector present(P_flat, c, pos, ws)
      do v = 1, nprim
        do e = 1, n
          P_flat(c(e), v) = ws(pos(e), v)
        end do
      end do
    else
      !$acc parallel loop collapse(2) gang vector present(P_flat, PO_flat, c, pos, ws)
      do v = 1, nprim
        do e = 1, n
          P_flat(c(e), v) = PO_flat(c(e), v) + th * ( ws(pos(e), v) - PO_flat(c(e), v) )
        end do
      end do
    end if
  end subroutine mr_halo_interp_near_list

  subroutine mr_halo_interp_list ( c, ws, n, theta )
    use MOSE_Global_m, only: nprim
    use MOSE_Field_m,  only: P_flat, PO_flat
    implicit none
    integer,  intent(in) :: n, c(n)
    real(R8), intent(in) :: ws(n, nprim), theta
    integer  :: e, v
    real(R8) :: th
    th = theta
    if ( th <= 0.0_R8 ) then
      !$acc parallel loop collapse(2) gang vector present(P_flat, PO_flat, c)
      do v = 1, nprim
        do e = 1, n
          P_flat(c(e), v) = PO_flat(c(e), v)
        end do
      end do
    else if ( th >= 1.0_R8 ) then
      !$acc parallel loop collapse(2) gang vector present(P_flat, c, ws)
      do v = 1, nprim
        do e = 1, n
          P_flat(c(e), v) = ws(e, v)
        end do
      end do
    else
      !$acc parallel loop collapse(2) gang vector present(P_flat, PO_flat, c, ws)
      do v = 1, nprim
        do e = 1, n
          P_flat(c(e), v) = PO_flat(c(e), v) + th * ( ws(e, v) - PO_flat(c(e), v) )
        end do
      end do
    end if
  end subroutine mr_halo_interp_list

end module MOSE_Mod_Multirate

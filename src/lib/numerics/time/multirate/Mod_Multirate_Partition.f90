!> Multirate: the partition of the cells into levels, run by Compute_dt after the reduction of the step and before
!> Set_Global_dt (doc/archive/MULTIRATE_PLAN.md of branch multirate, sec. 1.2 and 2):
!>   dtcap <- dtlocal (each cell's own explicit limit), s = mr-safety (mr-wall-safety on the wall rows),
!>   lev   =  clamp( ceil(log2( s H / dtcap )), 0, L ),         H = mr-ratio * dt_min,
!>   R1    :  the levels of two face neighbours differ by at most one (inside a block),
!>   R2    :  across a block connection the two rows on each side take the largest of the four levels, so a connection
!>            face never separates two levels (its flux is computed by both sides from ghosts; it is not telescoped),
!>   cap   :  H <= min over the cells of dtcap 2**lev / s     (a cell the levels do not resolve shortens the macro step).
!> Between two full partitions (at least every mr-repart macro steps) the levels are frozen and only the cap is refreshed
!> from the new dtcap (a light step); the full partition runs again when the cap falls below mr-repart-hcap of the step
!> the levels were built for.
module MOSE_Mod_Multirate_Partition
  use iso_fortran_env, only: R8 => real64
  use MOSE_Lib_Multirate_Base
  implicit none
  private
  public :: MR_Partition, MR_Set_Local_dt

  integer, parameter :: WALL_TYPES(7) = [5, 6, 8, 9, 10, 12, 13]   !< the viscous walls (MOSE_open 301-309)

contains


  subroutine MR_Partition ( domain, config )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block, mpi_is_root, mpi_allreduce_min_r8, mpi_allreduce_sum_r8_array
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    type(config_type),      intent(in)    :: config
    logical, save :: setup_done = .false.
    integer  :: b, L, ipass, nchg, rnd, l_
    integer(8) :: c0_, c1_, cr_, cp_
    real(R8) :: Hreq, Htry, hcap, tmp, sump, hist(0:MR_LMAX_HARD), cnt(2), smax

    call system_clock ( c0_, cr_ )
    if ( .not. setup_done ) then
      call MR_Setup ( domain, config )
      setup_done = .true.
    end if
    obj_mr%dtmin = domain % dtglobal
    Hreq = obj_mr%ratio * obj_mr%dtmin

    ! light step: frozen levels, the cap from the new limits. They hold while their cap keeps at least repart_hcap of the
    ! step they gave at the full partition, scaled with the request since (a CFL ramp raises the request every step)
    if ( obj_mr%have_part .and. obj_mr%nsince < obj_mr%repart ) then
      call mr_store_dtcap ( domain )
      hcap = mr_cap ( domain )
      Htry = min( Hreq, obj_mr%Hbuilt * Hreq / obj_mr%Hreqb )
      if ( hcap >= obj_mr%repart_hcap * Htry ) then
        obj_mr%nsince = obj_mr%nsince + 1; obj_mr%nlight = obj_mr%nlight + 1
        obj_mr%Hreq = Hreq; obj_mr%Hcap = hcap
        obj_mr%H = min( Hreq, hcap )
        if ( obj_mr%drive ) domain % dtglobal = obj_mr%H
        if ( mpi_is_root .and. mod(domain%iter, max(obj_mr%nprint,1)) == 0 ) &
          write(*,'(A,I0,A,ES10.3,A,F7.3,A,F6.2,A,I0)') ' [MR] iter ', domain%iter, '  light  dt_min ', obj_mr%dtmin, &
            '  H_cap/H_req ', hcap/Hreq, '  R_eff ', obj_mr%H/obj_mr%dtmin, '  since full ', obj_mr%nsince
        call system_clock ( c1_ )
        obj_mr%tpart = obj_mr%tpart + real(c1_ - c0_, R8) / real(cr_, R8)
        return
      end if
    end if

    ! full partition
    obj_mr%nsince = 0; obj_mr%nfull = obj_mr%nfull + 1
    cp_ = c0_
    smax = max( obj_mr%sigma, obj_mr%sigma_wall )
    L = 0
    if ( smax * obj_mr%ratio > 1.0_R8 + 1.0e-12_R8 ) L = ceiling( log(smax*obj_mr%ratio) / log(2.0_R8) - 1.0e-12_R8 )
    if ( obj_mr%lmax >= 0 ) L = min( L, obj_mr%lmax )
    L = max( 0, min(L, MR_LMAX_HARD) )
    obj_mr%L = L
    call mr_store_dtcap ( domain )
    Htry = Hreq
    passes: do ipass = 1, 3
      ! raw levels for the step Htry
      sump = 0.0_R8; hist = 0.0_R8
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        call mr_levels_blk ( mrb(b)%dtcap, mrb(b)%cls, mrb(b)%lev, domain%blk(b)%dim, Htry, obj_mr%sigma, &
                             obj_mr%sigma_wall, L, sump )
      end do
      cnt(1) = sump; cnt(2) = real(mr_ncell(domain), R8)
      call mpi_allreduce_sum_r8_array ( cnt, 2 )
      obj_mr%Cp_raw = cnt(1) / max(cnt(2), 1.0_R8)
      ! the rules: R1 (L passes), then rounds of R2 + R1 until nothing moves
      obj_mr%nrounds = 0; obj_mr%nseam = 0
      if ( L > 0 ) then
        nchg = mr_nest ( domain, L )
        do rnd = 1, 2*L + 2
          nchg = mr_seam ( domain )
          if ( rnd == 1 ) obj_mr%nseam = nchg
          nchg = nchg + mr_nest ( domain, L )
          cnt(1) = real(nchg, R8); cnt(2) = 0.0_R8
          call mpi_allreduce_sum_r8_array ( cnt, 2 )
          obj_mr%nrounds = rnd
          if ( cnt(1) < 0.5_R8 ) exit
        end do
        if ( cnt(1) > 0.5_R8 ) error stop 'multirate: the level rules (R1 nesting, R2 connections) did not converge'
      end if
      hcap = mr_cap ( domain )
      obj_mr%npass = ipass
      if ( hcap >= Htry * ( 1.0_R8 - 1.0e-12_R8 ) ) exit passes
      Htry = hcap      ! a cell the levels do not resolve: rebuild them for the step the cap allows
    end do passes

    ! census of the final levels
    sump = 0.0_R8; hist = 0.0_R8
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      call mr_census_blk ( mrb(b)%lev, domain%blk(b)%dim, hist, sump )
    end do
    call mpi_allreduce_sum_r8_array ( hist, MR_LMAX_HARD+1 )
    tmp = sum(hist)
    cnt(1) = sump; cnt(2) = 0.0_R8
    call mpi_allreduce_sum_r8_array ( cnt, 2 )
    obj_mr%hist = hist; obj_mr%Cp = cnt(1) / max(tmp, 1.0_R8)
    obj_mr%nviol = mr_face_jumps ( domain )
    ! the ladder stops at the finest populated level (the rules leave no empty level between populated ones): an empty
    ! finer level would only cost empty stages
    do while ( L > 0 )
      if ( hist(L) > 0.5_R8 ) exit
      L = L - 1
    end do
    obj_mr%L = L

    ! what the driver needs: the host levels, the boxes, the interface faces, the halo lists
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      !$acc update host(mrb(b)%lev)
    end do
    if ( obj_mr%profile ) call mr_ptoc ( obj_mr%tpb(1), cp_ )   ! mr-profile: the parts of the full partitions
    call mr_build_boxes ( domain, L )
    if ( obj_mr%profile ) call mr_ptoc ( obj_mr%tpb(2), cp_ )
    if ( obj_mr%drive ) call mr_build_iface ( domain )
    if ( obj_mr%drive ) call mr_build_bclist ( domain, L )
    if ( obj_mr%profile ) call mr_ptoc ( obj_mr%tpb(3), cp_ )
    if ( obj_mr%drive .and. obj_mr%listlev >= 0 ) call mr_build_lists ( domain, L, cp_ )
    if ( obj_mr%drive ) call mr_build_halo ( domain, L )
    if ( obj_mr%profile ) call mr_ptoc ( obj_mr%tpb(8), cp_ )
    if ( obj_mr%drive .and. obj_mr%listlev >= 0 ) call mr_build_halo_near ( domain, L )
    if ( obj_mr%profile ) call mr_ptoc ( obj_mr%tpb(9), cp_ )

    obj_mr%Hreq = Hreq; obj_mr%Hcap = hcap
    obj_mr%H = min( Htry, hcap ); obj_mr%Hbuilt = obj_mr%H; obj_mr%Hreqb = Hreq
    obj_mr%have_part = .true.
    if ( obj_mr%drive ) domain % dtglobal = obj_mr%H

    if ( mpi_is_root .and. ( mod(domain%iter, max(obj_mr%nprint,1)) == 0 .or. obj_mr%nfull == 1 ) ) then
      write(*,'(A,I0,A,ES10.3,A,F6.1,A,I0,A,F7.3,A,F6.2,A,F7.4,A,F7.4,A,I0,A,I0)') ' [MR] iter ', domain%iter, &
        '  dt_min ', obj_mr%dtmin, '  R_req ', obj_mr%ratio, '  L ', L, '  H_cap/H_req ', hcap/Hreq, &
        '  R_eff ', obj_mr%H/obj_mr%dtmin, '  C_p ', obj_mr%Cp, '  C_p_raw ', obj_mr%Cp_raw, '  passes ', obj_mr%npass, &
        '  rule rounds ', obj_mr%nrounds
      write(*,'(A)',advance='no') ' [MR]   cells per level %:'
      do l_ = 0, L
        write(*,'(A,I0,A,F8.4)',advance='no') '  L', l_, ' ', 100.0_R8*hist(l_)/max(tmp,1.0_R8)
      end do
      write(*,'(A)') ''
      write(*,'(A,I0,A,I0,A,I0)') ' [MR]   connection cells raised by R2 (round 1, this rank) ', obj_mr%nseam, &
        '  interior faces |dl| > 1 after the rules ', obj_mr%nviol, '  interface faces (this rank) ', obj_mr%nifc
      if ( obj_mr%nviol > 0 ) write(*,'(A)') ' [MR]   WARNING: faces jump more than one level -- the halo and the ' // &
        'telescoping assume |dl| <= 1'
    end if
    call system_clock ( c1_ )
    obj_mr%tpart = obj_mr%tpart + real(c1_ - c0_, R8) / real(cr_, R8)
    obj_mr%tfull = obj_mr%tfull + real(c1_ - c0_, R8) / real(cr_, R8)
  end subroutine MR_Partition


  !> Set_Global_dt under multirate: each cell's own sub-step dtlocal = DT / 2**lev (read by Newstate; it is also the level
  !> predicate of the stage kernels, Lib_Multirate_Base).
  subroutine MR_Set_Local_dt ( domain )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer :: b
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      call mr_set_dt_blk ( domain%blk(b)%dtlocal, mrb(b)%lev, domain%blk(b)%dim, domain%dtglobal, b )
    end do
  end subroutine MR_Set_Local_dt


  !------------------------------------------------------------------------------------------------------------------------
  !> Once: the scheme the driver supports, the per-block arrays (device-resident) and the wall rows.
  subroutine MR_Setup ( domain, config )
    use MOSE_Types_m
    use MOSE_Global_m, only: ROTATING_FRAME, soot
    use MOSE_Mod_MPI, only: is_local_block, mpi_is_root, mpi_allreduce_sum_r8_array
    use MOSE_Lib_RK, only: obj_rk
    use MOSE_Lib_Strang, only: N_strang
    use MOSE_Lib_IRS, only: obj_irs
    use MOSE_Lib_Preconditioning, only: obj_prec
    use MOSE_Lib_Omega_Relax, only: obj_omega_relax
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    type(config_type),      intent(in)    :: config
    integer :: b, n(3), e, c, r, i, j, k, f, nw
    real(R8) :: cnt(2)
    if ( obj_mr%drive ) then
      if ( obj_rk%n_RK /= 2 ) error stop 'multirate: time-scheme = RK2 only (the ladder is built on the Heun stages)'
      if ( trim(config%intvar_name) /= 'conservative' ) error stop 'multirate: integration-variables = cons only'
      if ( .not. config%time_accurate .or. config%HYDRA_time_accurate ) error stop 'multirate: time-accurate runs only'
      if ( N_strang /= 1 ) error stop 'multirate: frozen chemistry only (no Strang splitting in this version)'
      if ( obj_irs%IRS ) error stop 'multirate: no implicit residual smoothing'
      if ( obj_prec%enabled ) error stop 'multirate: no preconditioning'
      if ( obj_omega_relax%active ) error stop 'multirate: no omega-source-relax'
      if ( ROTATING_FRAME .or. soot ) error stop 'multirate: no rotating frame and no soot (host sources)'
      if ( domain%n_chim > 0 ) error stop 'multirate: no chimera faces (666) in this version'
      if ( config%MGL /= 1 ) error stop 'multirate: one multigrid level only'
    end if
    allocate ( mrb(domain%nb) )
    nw = 0
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      n = domain%blk(b)%dim
      allocate ( mrb(b)%lev(n(1),n(2),n(3)), mrb(b)%lev2(n(1),n(2),n(3)), mrb(b)%cls(n(1),n(2),n(3)), &
                 mrb(b)%dtcap(n(1),n(2),n(3)) )
      mrb(b)%lev = 0; mrb(b)%lev2 = 0; mrb(b)%cls = 0; mrb(b)%dtcap = 0.0_R8
      ! the wall rows: mr-wall-rows cells from every viscous wall record, along the inward normal of its face
      if ( obj_mr%sigma_wall > 0.0_R8 .and. domain%bc_blk_hi(b) >= domain%bc_blk_lo(b) ) then
        do e = domain%bc_blk_lo(b), domain%bc_blk_hi(b)
          if ( .not. any( WALL_TYPES == domain%bc_typ(e) ) ) cycle
          i = domain%bc_bi(e); j = domain%bc_bj(e); k = domain%bc_bk(e); f = domain%bc_bf(e)
          do r = 0, obj_mr%wall_rows - 1
            select case (f)
              case (1); c = i + r; if (c > n(1)) exit; mrb(b)%cls(c,j,k) = 1
              case (2); c = i - r; if (c < 1)    exit; mrb(b)%cls(c,j,k) = 1
              case (3); c = j + r; if (c > n(2)) exit; mrb(b)%cls(i,c,k) = 1
              case (4); c = j - r; if (c < 1)    exit; mrb(b)%cls(i,c,k) = 1
              case (5); c = k + r; if (c > n(3)) exit; mrb(b)%cls(i,j,c) = 1
              case (6); c = k - r; if (c < 1)    exit; mrb(b)%cls(i,j,c) = 1
            end select
          end do
        end do
        nw = nw + count( mrb(b)%cls == 1 )
      end if
      !$acc enter data copyin(mrb(b)%lev, mrb(b)%lev2, mrb(b)%cls, mrb(b)%dtcap)
    end do
    cnt(1) = real(nw, R8); cnt(2) = real(mr_ncell(domain), R8)
    call mpi_allreduce_sum_r8_array ( cnt, 2 )
    obj_mr%nwallc = nint(cnt(1))
    if ( mpi_is_root ) then
      write(*,'(A,L1,A,F6.1,A,F5.2,A,I0)') ' [MR] multirate: integrates ', obj_mr%drive, '  mr-ratio ', obj_mr%ratio, &
        '  mr-safety ', obj_mr%sigma, '  mr-lmax ', obj_mr%lmax
      if ( obj_mr%sigma_wall > 0.0_R8 ) write(*,'(A,F5.2,A,I0,A,I0,A,F7.3,A)') ' [MR]   wall margin ', obj_mr%sigma_wall, &
        ' on ', obj_mr%wall_rows, ' rows from the viscous walls: ', obj_mr%nwallc, ' cells (', &
        100.0_R8*cnt(1)/max(cnt(2),1.0_R8), ' %)'
      write(*,'(A,I0,A,F5.2)') ' [MR]   levels rebuilt at least every ', obj_mr%repart, ' macro steps, or when H_cap/H < ', &
        obj_mr%repart_hcap
    end if
  end subroutine MR_Setup


  integer function mr_ncell ( domain ) result ( nc )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer :: b
    nc = 0
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      nc = nc + domain%blk(b)%dim(1) * domain%blk(b)%dim(2) * domain%blk(b)%dim(3)
    end do
  end function mr_ncell


  !> dtcap <- dtlocal on every local block (the per-cell limits Compute_dt just wrote).
  subroutine mr_store_dtcap ( domain )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer :: b
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      call mr_copy_dt_blk ( domain%blk(b)%dtlocal, mrb(b)%dtcap, domain%blk(b)%dim )
    end do
  end subroutine mr_store_dtcap

  subroutine mr_copy_dt_blk ( dtl, dtcap, n )
    implicit none
    integer,  intent(in)    :: n(3)
    real(R8), intent(in)    :: dtl(n(1),n(2),n(3))
    real(R8), intent(inout) :: dtcap(n(1),n(2),n(3))
    integer :: i, j, k, n1, n2, n3
    n1 = n(1); n2 = n(2); n3 = n(3)
    !$acc parallel loop collapse(3) gang vector copy(dtl) present(dtcap)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      dtcap(i,j,k) = dtl(i,j,k)
    end do
    end do
    end do
  end subroutine mr_copy_dt_blk


  !> The cap of the current levels over all ranks: min over the cells of dtcap 2**lev / s.
  real(R8) function mr_cap ( domain ) result ( hcap )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block, mpi_allreduce_min_r8
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer  :: b
    real(R8) :: h
    h = huge(1.0_R8)
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      call mr_cap_blk ( mrb(b)%dtcap, mrb(b)%cls, mrb(b)%lev, domain%blk(b)%dim, obj_mr%sigma, obj_mr%sigma_wall, h )
    end do
    call mpi_allreduce_min_r8 ( h, hcap )
  end function mr_cap

  subroutine mr_cap_blk ( dtcap, cls, lev, n, sig, sigw, hcap )
    implicit none
    integer,  intent(in)    :: n(3), cls(n(1),n(2),n(3)), lev(n(1),n(2),n(3))
    real(R8), intent(in)    :: dtcap(n(1),n(2),n(3)), sig, sigw
    real(R8), intent(inout) :: hcap
    integer  :: i, j, k, n1, n2, n3
    real(R8) :: h_, s_, sig_, sigw_
    n1 = n(1); n2 = n(2); n3 = n(3); h_ = huge(1.0_R8); sig_ = sig; sigw_ = max(sigw, sig)
    !$acc parallel loop collapse(3) gang vector present(dtcap, cls, lev) reduction(min:h_) private(s_)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      s_ = sig_
      if ( cls(i,j,k) == 1 ) s_ = sigw_
      h_ = min( h_, dtcap(i,j,k) * ( 2.0_R8 ** lev(i,j,k) ) / s_ )
    end do
    end do
    end do
    hcap = min( hcap, h_ )
  end subroutine mr_cap_blk


  !> The raw levels of one block for the macro step H; adds sum(2**lev) to sump.
  subroutine mr_levels_blk ( dtcap, cls, lev, n, H, sig, sigw, L, sump )
    implicit none
    integer,  intent(in)    :: n(3), L, cls(n(1),n(2),n(3))
    real(R8), intent(in)    :: dtcap(n(1),n(2),n(3)), H, sig, sigw
    integer,  intent(inout) :: lev(n(1),n(2),n(3))
    real(R8), intent(inout) :: sump
    integer  :: i, j, k, n1, n2, n3, l_, lcap
    real(R8) :: x, s_, H_, sig_, sigw_, sp
    n1 = n(1); n2 = n(2); n3 = n(3); lcap = L; H_ = H; sig_ = sig; sigw_ = max(sigw, sig); sp = 0.0_R8
    !$acc parallel loop collapse(3) gang vector present(dtcap, cls, lev) reduction(+:sp) private(x, s_, l_)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      s_ = sig_
      if ( cls(i,j,k) == 1 ) s_ = sigw_
      x  = s_ * H_ / dtcap(i,j,k)
      l_ = 0
      if ( x > 1.0_R8 ) l_ = ceiling( log(x) / log(2.0_R8) - 1.0e-12_R8 )
      l_ = min( max(l_, 0), lcap )
      lev(i,j,k) = l_
      sp = sp + 2.0_R8 ** l_
    end do
    end do
    end do
    sump = sump + sp
  end subroutine mr_levels_blk


  subroutine mr_census_blk ( lev, n, hist, sump )
    implicit none
    integer,  intent(in)    :: n(3), lev(n(1),n(2),n(3))
    real(R8), intent(inout) :: hist(0:MR_LMAX_HARD), sump
    integer  :: i, j, k, n1, n2, n3, l_
    real(R8) :: s_, h0, h1, h2, h3, h4, h5, h6, h7, h8
    n1 = n(1); n2 = n(2); n3 = n(3); s_ = 0.0_R8
    h0 = 0; h1 = 0; h2 = 0; h3 = 0; h4 = 0; h5 = 0; h6 = 0; h7 = 0; h8 = 0
    !$acc parallel loop collapse(3) gang vector present(lev) &
    !$acc&  reduction(+:s_, h0, h1, h2, h3, h4, h5, h6, h7, h8) private(l_)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      l_ = lev(i,j,k)
      s_ = s_ + 2.0_R8 ** l_
      select case (l_)
        case (0); h0 = h0 + 1
        case (1); h1 = h1 + 1
        case (2); h2 = h2 + 1
        case (3); h3 = h3 + 1
        case (4); h4 = h4 + 1
        case (5); h5 = h5 + 1
        case (6); h6 = h6 + 1
        case (7); h7 = h7 + 1
        case default; h8 = h8 + 1
      end select
    end do
    end do
    end do
    hist = hist + (/ h0, h1, h2, h3, h4, h5, h6, h7, h8 /)
    sump = sump + s_
  end subroutine mr_census_blk


  !> R1, L passes on every local block: lev <- max(lev, max over the six face neighbours of lev - 1). Returns the cells raised.
  integer function mr_nest ( domain, L ) result ( nchg )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: L
    integer :: b, p, nc
    nchg = 0
    do p = 1, L
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        call mr_nest_blk ( mrb(b)%lev, mrb(b)%lev2, domain%blk(b)%dim, nc )
        nchg = nchg + nc
      end do
    end do
  end function mr_nest

  subroutine mr_nest_blk ( lev, lev2, n, nc )
    implicit none
    integer, intent(in)    :: n(3)
    integer, intent(inout) :: lev(n(1),n(2),n(3)), lev2(n(1),n(2),n(3))
    integer, intent(out)   :: nc
    integer :: i, j, k, n1, n2, n3, m, c
    n1 = n(1); n2 = n(2); n3 = n(3); c = 0
    !$acc parallel loop collapse(3) gang vector present(lev, lev2) reduction(+:c) private(m)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      m = lev(i,j,k)
      if (i > 1)  m = max(m, lev(i-1,j,k) - 1)
      if (i < n1) m = max(m, lev(i+1,j,k) - 1)
      if (j > 1)  m = max(m, lev(i,j-1,k) - 1)
      if (j < n2) m = max(m, lev(i,j+1,k) - 1)
      if (k > 1)  m = max(m, lev(i,j,k-1) - 1)
      if (k < n3) m = max(m, lev(i,j,k+1) - 1)
      if (m /= lev(i,j,k)) c = c + 1
      lev2(i,j,k) = m
    end do
    end do
    end do
    !$acc parallel loop collapse(3) gang vector present(lev, lev2)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      lev(i,j,k) = lev2(i,j,k)
    end do
    end do
    end do
    nc = c
  end subroutine mr_nest_blk


  !> Interior faces of the local blocks whose two cells differ by more than one level (0 after the rules).
  integer function mr_face_jumps ( domain ) result ( nv )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block, mpi_allreduce_sum_r8_array
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer  :: b, nb_
    real(R8) :: cnt(2)
    nv = 0
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      call mr_jumps_blk ( mrb(b)%lev, domain%blk(b)%dim, nb_ )
      nv = nv + nb_
    end do
    cnt(1) = real(nv, R8); cnt(2) = 0.0_R8
    call mpi_allreduce_sum_r8_array ( cnt, 2 )
    nv = nint(cnt(1))
  end function mr_face_jumps

  subroutine mr_jumps_blk ( lev, n, nv )
    implicit none
    integer, intent(in)  :: n(3), lev(n(1),n(2),n(3))
    integer, intent(out) :: nv
    integer :: i, j, k, n1, n2, n3, c
    n1 = n(1); n2 = n(2); n3 = n(3); c = 0
    !$acc parallel loop collapse(3) gang vector present(lev) reduction(+:c)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      if (i < n1) then; if (abs(lev(i,j,k) - lev(i+1,j,k)) > 1) c = c + 1; end if
      if (j < n2) then; if (abs(lev(i,j,k) - lev(i,j+1,k)) > 1) c = c + 1; end if
      if (k < n3) then; if (abs(lev(i,j,k) - lev(i,j,k+1)) > 1) c = c + 1; end if
    end do
    end do
    end do
    nv = c
  end subroutine mr_jumps_blk


  !> R2 on the host: the first two rows on both sides of every connection face (local pairs, then the rank seams through
  !> the halo schedule) take the largest of their four levels. Returns the cells raised on this rank.
  integer function mr_seam ( domain ) result ( nchg )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer :: b, p, c, bm, bs, m
    integer :: a1(3), a2(3), b1(3), b2(3)
    nchg = 0
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      !$acc update host(mrb(b)%lev)
    end do
    do p = 1, domain % n_conn_pair
      bm = domain % conn_pair_bm(p); bs = domain % conn_pair_bs(p)
      do c = domain % conn_pair_lo(p), domain % conn_pair_hi(p)
        a1 = (/ domain%conn_im(c), domain%conn_jm(c), domain%conn_km(c) /)
        b1 = (/ domain%conn_is(c), domain%conn_js(c), domain%conn_ks(c) /)
        a2 = mr_row2 ( a1, domain%conn_fm(c), domain%blk(bm)%dim )
        b2 = mr_row2 ( b1, domain%conn_fs(c), domain%blk(bs)%dim )
        m = max( mrb(bm)%lev(a1(1),a1(2),a1(3)), mrb(bm)%lev(a2(1),a2(2),a2(3)), &
                 mrb(bs)%lev(b1(1),b1(2),b1(3)), mrb(bs)%lev(b2(1),b2(2),b2(3)) )
        call mr_raise ( mrb(bm)%lev(a1(1),a1(2),a1(3)), m, nchg )
        call mr_raise ( mrb(bm)%lev(a2(1),a2(2),a2(3)), m, nchg )
        call mr_raise ( mrb(bs)%lev(b1(1),b1(2),b1(3)), m, nchg )
        call mr_raise ( mrb(bs)%lev(b2(1),b2(2),b2(3)), m, nchg )
      end do
    end do
    call mr_seam_ranks ( domain, nchg )
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      !$acc update device(mrb(b)%lev)
    end do
  end function mr_seam

  subroutine mr_raise ( lv, m, nchg )
    implicit none
    integer, intent(inout) :: lv, nchg
    integer, intent(in)    :: m
    if ( lv < m ) then
      lv = m; nchg = nchg + 1
    end if
  end subroutine mr_raise

  !> The second row of a boundary cell: one cell inward along the normal of its face (the cell itself in a one-cell direction).
  function mr_row2 ( c1, f, n ) result ( c2 )
    implicit none
    integer, intent(in) :: c1(3), f, n(3)
    integer :: c2(3), d
    c2 = c1
    d = (f + 1) / 2
    if ( mod(f, 2) == 1 ) then
      c2(d) = min( c1(d) + 1, n(d) )
    else
      c2(d) = max( c1(d) - 1, 1 )
    end if
  end function mr_row2

  !> R2 across the ranks: every send entry of the halo schedule carries the larger level of its donor's two rows, every
  !> receive entry raises its own two rows to it (the schedule pairs the entries of the two ranks in the same order).
  subroutine mr_seam_ranks ( domain, nchg )
    use MOSE_Types_m
    use MOSE_Mod_GhostExchange, only: ghost_sched
#ifdef USE_MPI
    use mpi
    use MOSE_Mod_MPI, only: mpi_rank_
#endif
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(inout) :: nchg
#ifdef USE_MPI
    integer, allocatable :: sbuf(:), rbuf(:), sreq(:), rreq(:)
    integer :: e, r, ierr, tag, b, ns, nr, nsr, nrr, m
    integer :: c1(3), c2(3)
    if ( .not. ghost_sched%built ) return
    ns = ghost_sched%n_send; nr = ghost_sched%n_recv
    nsr = ghost_sched%n_send_ranks; nrr = ghost_sched%n_recv_ranks
    if ( ns == 0 .and. nr == 0 ) return
    allocate ( sbuf(max(ns,1)), rbuf(max(nr,1)), sreq(max(nsr,1)), rreq(max(nrr,1)) )
    do r = 1, nrr
      tag = ghost_sched%recv_groups(r)%rank + 41000
      call MPI_IRECV ( rbuf(ghost_sched%recv_groups(r)%offset), ghost_sched%recv_groups(r)%count, MPI_INTEGER, &
                       ghost_sched%recv_groups(r)%rank, tag, MPI_COMM_WORLD, rreq(r), ierr )
    end do
    do e = 1, ns
      b  = ghost_sched%send_list(e)%local_block
      c1 = (/ ghost_sched%send_list(e)%src_i, ghost_sched%send_list(e)%src_j, ghost_sched%send_list(e)%src_k /)
      c2 = mr_row2 ( c1, ghost_sched%send_list(e)%src_f, domain%blk(b)%dim )
      sbuf(e) = max( mrb(b)%lev(c1(1),c1(2),c1(3)), mrb(b)%lev(c2(1),c2(2),c2(3)) )
    end do
    do r = 1, nsr
      tag = mpi_rank_ + 41000
      call MPI_ISEND ( sbuf(ghost_sched%send_groups(r)%offset), ghost_sched%send_groups(r)%count, MPI_INTEGER, &
                       ghost_sched%send_groups(r)%rank, tag, MPI_COMM_WORLD, sreq(r), ierr )
    end do
    if ( nrr > 0 ) call MPI_WAITALL ( nrr, rreq, MPI_STATUSES_IGNORE, ierr )
    do e = 1, nr
      b  = ghost_sched%recv_list(e)%local_block
      c1 = (/ ghost_sched%recv_list(e)%dst_i, ghost_sched%recv_list(e)%dst_j, ghost_sched%recv_list(e)%dst_k /)
      c2 = mr_row2 ( c1, ghost_sched%recv_list(e)%dst_f, domain%blk(b)%dim )
      m  = max( rbuf(e), mrb(b)%lev(c1(1),c1(2),c1(3)), mrb(b)%lev(c2(1),c2(2),c2(3)) )
      call mr_raise ( mrb(b)%lev(c1(1),c1(2),c1(3)), m, nchg )
      call mr_raise ( mrb(b)%lev(c2(1),c2(2),c2(3)), m, nchg )
    end do
    if ( nsr > 0 ) call MPI_WAITALL ( nsr, sreq, MPI_STATUSES_IGNORE, ierr )
    deallocate ( sbuf, rbuf, sreq, rreq )
#endif
  end subroutine mr_seam_ranks


  subroutine mr_set_dt_blk ( dtl, lev, n, DT, b )
    use MOSE_Global_m, only: gc
    use MOSE_Field_m, only: dt_f, n_cache_f, field_block_index_params
    implicit none
    integer,  intent(in)    :: n(3), b, lev(n(1),n(2),n(3))
    real(R8), intent(in)    :: DT
    real(R8), intent(inout) :: dtl(n(1),n(2),n(3))
    integer  :: i, j, k, n1, n2, n3, boff_, pi_, pj_
    real(R8) :: dt_
    n1 = n(1); n2 = n(2); n3 = n(3); dt_ = DT
    call field_block_index_params ( b, boff_, pi_, pj_ )
    !$acc parallel loop collapse(3) gang vector copy(dtl) present(lev, dt_f)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      dtl(i,j,k) = dt_ / ( 2.0_R8 ** lev(i,j,k) )
      if ( n_cache_f > 1 ) dt_f( boff_ + (i+gc-1) + (j+gc-1)*pi_ + (k+gc-1)*pi_*pj_ + 1 ) = dtl(i,j,k)
    end do
    end do
    end do
  end subroutine mr_set_dt_blk


  !------------------------------------------------------------------------------------------------------------------------
  !> The boxes of every (local block, level) from the host levels: the bounding box of the level's cells, split along the
  !> emptiest slab (signature bisection) while that removes enough empty volume, at most mr-boxes boxes. The stage kernels of
  !> a level sweep its boxes; the cells of other levels inside a box are skipped by the predicate on dtlocal. At the first
  !> full partition the census line also gives the sweep the caps 8, 16, 32 and 64 would give (host only, not kept).
  subroutine mr_build_boxes ( domain, L )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block, mpi_is_root, mpi_allreduce_sum_r8_array
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: L
    integer, parameter :: NCAP = 4, CAPS(NCAP) = (/ 8, 16, 32, 64 /)
    integer  :: b, l_, ic, nb_, bx_(6, MR_NBOX_MAX)
    real(R8) :: vol(0:MR_LMAX_HARD), cells(0:MR_LMAX_HARD), volc(0:MR_LMAX_HARD, NCAP), nlch(0:MR_LMAX_HARD, NCAP)
    real(R8) :: buf(2*(MR_LMAX_HARD+1)), bufc(2*(MR_LMAX_HARD+1)*NCAP)
    logical  :: census
    census = ( obj_mr%nfull == 1 )
    vol = 0.0_R8; cells = 0.0_R8; volc = 0.0_R8; nlch = 0.0_R8
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      mrb(b)%nbox = 0
      do l_ = 0, L
        call mr_boxes_level ( mrb(b)%lev, domain%blk(b)%dim, l_, obj_mr%nboxmax, mrb(b)%nbox(l_), mrb(b)%box(:,:,l_) )
        cells(l_) = cells(l_) + real(count(mrb(b)%lev == l_), R8)
        vol(l_) = vol(l_) + boxes_vol ( mrb(b)%box(:,:,l_), mrb(b)%nbox(l_) )
        if ( census ) then
          do ic = 1, NCAP
            call mr_boxes_level ( mrb(b)%lev, domain%blk(b)%dim, l_, CAPS(ic), nb_, bx_ )
            volc(l_,ic) = volc(l_,ic) + boxes_vol ( bx_, nb_ ); nlch(l_,ic) = nlch(l_,ic) + real(nb_, R8)
          end do
        end if
      end do
    end do
    buf(1:MR_LMAX_HARD+1) = vol; buf(MR_LMAX_HARD+2:) = cells
    call mpi_allreduce_sum_r8_array ( buf, 2*(MR_LMAX_HARD+1) )
    if ( census ) then
      bufc(1:(MR_LMAX_HARD+1)*NCAP) = reshape( volc, (/ (MR_LMAX_HARD+1)*NCAP /) )
      bufc((MR_LMAX_HARD+1)*NCAP+1:) = reshape( nlch, (/ (MR_LMAX_HARD+1)*NCAP /) )
      call mpi_allreduce_sum_r8_array ( bufc, 2*(MR_LMAX_HARD+1)*NCAP )
      volc = reshape( bufc(1:(MR_LMAX_HARD+1)*NCAP), (/ MR_LMAX_HARD+1, NCAP /) )
      nlch = reshape( bufc((MR_LMAX_HARD+1)*NCAP+1:), (/ MR_LMAX_HARD+1, NCAP /) )
    end if
    if ( mpi_is_root .and. census ) then
      write(*,'(A,I0,A)',advance='no') ' [MR]   box sweep / level cells (mr-boxes ', obj_mr%nboxmax, '):'
      do l_ = 0, L
        write(*,'(A,I0,A,F7.3)',advance='no') '  L', l_, ' ', buf(l_+1) / max(buf(MR_LMAX_HARD+2+l_), 1.0_R8)
      end do
      write(*,'(A)') ''
      do ic = 1, NCAP
        write(*,'(A,I2,A)',advance='no') ' [MR]     with mr-boxes ', CAPS(ic), ': sweep / cells (boxes)'
        do l_ = 0, L
          write(*,'(A,I0,A,F7.3,A,I0,A)',advance='no') '  L', l_, ' ', volc(l_,ic) / max(buf(MR_LMAX_HARD+2+l_), 1.0_R8), &
            ' (', nint(nlch(l_,ic)), ')'
        end do
        write(*,'(A)') ''
      end do
    end if

  contains

    real(R8) function boxes_vol ( bx, nbx )
      integer, intent(in) :: bx(6, MR_NBOX_MAX), nbx
      integer :: ib
      boxes_vol = 0.0_R8
      do ib = 1, nbx
        boxes_vol = boxes_vol + real(bx(2,ib)-bx(1,ib)+1, R8) * real(bx(4,ib)-bx(3,ib)+1, R8) * real(bx(6,ib)-bx(5,ib)+1, R8)
      end do
    end function boxes_vol

  end subroutine mr_build_boxes

  subroutine mr_boxes_level ( lev, n, l, nmax, nbox, box )
    implicit none
    integer, intent(in)  :: n(3), lev(n(1),n(2),n(3)), l, nmax
    integer, intent(out) :: nbox, box(6, MR_NBOX_MAX)
    integer  :: cand(6, MR_NBOX_MAX), ncnt(MR_NBOX_MAX), done(MR_NBOX_MAX), ncand, c, cbest, nc_, bx(6), b1(6), b2(6), n1_, n2_
    real(R8) :: waste, wbest
    logical  :: ok
    nbox = 0
    bx = (/ 1, n(1), 1, n(2), 1, n(3) /)
    call tight ( bx, nc_ )
    if ( nc_ == 0 ) return
    ncand = 1; cand(:,1) = bx; ncnt(1) = nc_; done(1) = 0
    do
      if ( ncand >= nmax ) exit
      cbest = 0; wbest = 0.0_R8          ! the open box with the most empty volume
      do c = 1, ncand
        if ( done(c) == 1 ) cycle
        waste = boxvol(cand(:,c)) - real(ncnt(c), R8)
        if ( waste > wbest ) then
          wbest = waste; cbest = c
        end if
      end do
      if ( cbest == 0 ) exit
      call split ( cand(:,cbest), ncnt(cbest), b1, n1_, b2, n2_, ok )
      if ( .not. ok ) then
        done(cbest) = 1; cycle
      end if
      cand(:,cbest) = b1; ncnt(cbest) = n1_; done(cbest) = 0
      ncand = ncand + 1; cand(:,ncand) = b2; ncnt(ncand) = n2_; done(ncand) = 0
    end do
    nbox = ncand; box(:,1:ncand) = cand(:,1:ncand)

  contains

    real(R8) function boxvol ( q )
      integer, intent(in) :: q(6)
      boxvol = real(q(2)-q(1)+1, R8) * real(q(4)-q(3)+1, R8) * real(q(6)-q(5)+1, R8)
    end function boxvol

    !> Shrink q to the bounding box of its level-l cells; nc = their number (q unchanged when 0).
    subroutine tight ( q, nc )
      integer, intent(inout) :: q(6)
      integer, intent(out)   :: nc
      integer :: i, j, k, t(6)
      t = (/ q(2)+1, q(1)-1, q(4)+1, q(3)-1, q(6)+1, q(5)-1 /); nc = 0
      do k = q(5), q(6); do j = q(3), q(4); do i = q(1), q(2)
        if ( lev(i,j,k) /= l ) cycle
        nc = nc + 1
        t(1) = min(t(1), i); t(2) = max(t(2), i); t(3) = min(t(3), j); t(4) = max(t(4), j); t(5) = min(t(5), k); t(6) = max(t(6), k)
      end do; end do; end do
      if ( nc > 0 ) q = t
    end subroutine tight

    !> Cut the tight box q (nq level-l cells) in two tight boxes along the axis and slab that leave the least empty volume:
    !> per slab of each axis the count and the extent of the level's cells in the other two axes, then prefix and suffix
    !> unions, so every cut costs O(1). ok when the cut removes at least a fifth of the empty volume of q.
    subroutine split ( q, nq, q1, nq1, q2, nq2, ok )
      integer, intent(in)  :: q(6), nq
      integer, intent(out) :: q1(6), nq1, q2(6), nq2
      logical, intent(out) :: ok
      integer  :: d, da, db, p, i, j, k, lo, hi, s, ca, cb, first, last
      integer, allocatable :: cnt(:), amn(:), amx(:), bmn(:), bmx(:)
      integer, allocatable :: pc(:), pamn(:), pamx(:), pbmn(:), pbmx(:), plast(:)
      integer, allocatable :: sc(:), samn(:), samx(:), sbmn(:), sbmx(:), sfirst(:)
      real(R8) :: w0, w, wb
      w0 = boxvol(q) - real(nq, R8)
      wb = w0; ok = .false.; nq1 = 0; nq2 = 0; q1 = q; q2 = q
      do d = 1, 3
        lo = q(2*d-1); hi = q(2*d)
        if ( hi - lo < 1 ) cycle
        da = mod(d, 3) + 1; db = mod(d+1, 3) + 1
        allocate ( cnt(lo:hi), amn(lo:hi), amx(lo:hi), bmn(lo:hi), bmx(lo:hi) )
        cnt = 0; amn = huge(1); amx = -huge(1); bmn = huge(1); bmx = -huge(1)
        do k = q(5), q(6); do j = q(3), q(4); do i = q(1), q(2)
          if ( lev(i,j,k) /= l ) cycle
          select case (d)
            case (1); s = i; ca = j; cb = k
            case (2); s = j; ca = k; cb = i
            case default; s = k; ca = i; cb = j
          end select
          cnt(s) = cnt(s) + 1
          amn(s) = min(amn(s), ca); amx(s) = max(amx(s), ca); bmn(s) = min(bmn(s), cb); bmx(s) = max(bmx(s), cb)
        end do; end do; end do
        allocate ( pc(lo:hi), pamn(lo:hi), pamx(lo:hi), pbmn(lo:hi), pbmx(lo:hi), plast(lo:hi) )
        allocate ( sc(lo:hi), samn(lo:hi), samx(lo:hi), sbmn(lo:hi), sbmx(lo:hi), sfirst(lo:hi) )
        do p = lo, hi
          if ( p == lo ) then
            pc(p) = cnt(p); pamn(p) = amn(p); pamx(p) = amx(p); pbmn(p) = bmn(p); pbmx(p) = bmx(p); plast(p) = lo - 1
          else
            pc(p) = pc(p-1) + cnt(p); pamn(p) = min(pamn(p-1), amn(p)); pamx(p) = max(pamx(p-1), amx(p))
            pbmn(p) = min(pbmn(p-1), bmn(p)); pbmx(p) = max(pbmx(p-1), bmx(p)); plast(p) = plast(p-1)
          end if
          if ( cnt(p) > 0 ) plast(p) = p
        end do
        do p = hi, lo, -1
          if ( p == hi ) then
            sc(p) = cnt(p); samn(p) = amn(p); samx(p) = amx(p); sbmn(p) = bmn(p); sbmx(p) = bmx(p); sfirst(p) = hi + 1
          else
            sc(p) = sc(p+1) + cnt(p); samn(p) = min(samn(p+1), amn(p)); samx(p) = max(samx(p+1), amx(p))
            sbmn(p) = min(sbmn(p+1), bmn(p)); sbmx(p) = max(sbmx(p+1), bmx(p)); sfirst(p) = sfirst(p+1)
          end if
          if ( cnt(p) > 0 ) sfirst(p) = p
        end do
        first = sfirst(lo); last = plast(hi)
        do p = lo, hi - 1           ! cut between slabs p and p+1
          if ( pc(p) == 0 .or. sc(p+1) == 0 ) cycle
          w = real(plast(p) - first + 1, R8) * real(pamx(p) - pamn(p) + 1, R8) * real(pbmx(p) - pbmn(p) + 1, R8) &
            - real(pc(p), R8) &
            + real(last - sfirst(p+1) + 1, R8) * real(samx(p+1) - samn(p+1) + 1, R8) * real(sbmx(p+1) - sbmn(p+1) + 1, R8) &
            - real(sc(p+1), R8)
          if ( w < wb ) then
            wb = w; ok = .true.; nq1 = pc(p); nq2 = sc(p+1)
            q1(2*d-1) = first;        q1(2*d) = plast(p)
            q1(2*da-1) = pamn(p);     q1(2*da) = pamx(p)
            q1(2*db-1) = pbmn(p);     q1(2*db) = pbmx(p)
            q2(2*d-1) = sfirst(p+1);  q2(2*d) = last
            q2(2*da-1) = samn(p+1);   q2(2*da) = samx(p+1)
            q2(2*db-1) = sbmn(p+1);   q2(2*db) = sbmx(p+1)
          end if
        end do
        deallocate ( cnt, amn, amx, bmn, bmx, pc, pamn, pamx, pbmn, pbmx, plast, sc, samn, samx, sbmn, sbmx, sfirst )
      end do
      if ( ok ) ok = ( wb <= 0.8_R8 * w0 )
    end subroutine split

  end subroutine mr_boxes_level


  !> The interface faces of every local block (faces between levels l and l+1; the rules allow no larger jump) and the
  !> telescoping accumulators, zeroed: a full partition runs between two macro steps, when no accumulation is pending.
  !> The boundary records of each level by launch of BC_Fluxes_blk (Mod_BC bc_launch_ranges): a stage of level l runs the
  !> launches of its block over bcl(bco(g,l)+1 : bco(g,l)+bcn(g,l)), the records whose interior cell is of level l, in the
  !> order of their range (the set and the order of the predicate on dtlocal, without sweeping the other records).
  subroutine mr_build_bclist ( domain, L )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    use MOSE_Mod_BC,  only: bc_launch_ranges
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: L
    integer :: b, g, ng, glo(6), ghi(6), idx, l_, m
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      if ( allocated(mrb(b)%bcl) ) then
        !$acc exit data delete(mrb(b)%bcl)
        deallocate ( mrb(b)%bcl )
      end if
      mrb(b)%bcn = 0; mrb(b)%bco = 0
      ng = 0
      if ( domain % bc_blk_hi(b) >= domain % bc_blk_lo(b) ) &
        call bc_launch_ranges ( domain%blk(b)%dim, domain % n_bf(b,1:6), domain % bc_blk_lo(b), ng, glo, ghi )
      allocate ( mrb(b)%bcl(max(sum(ghi(1:ng) - glo(1:ng) + 1), 1)) )
      mrb(b)%bcl = 0; m = 0
      do g = 1, ng
        do l_ = 0, L
          mrb(b)%bco(g,l_) = m
          do idx = glo(g), ghi(g)
            if ( mrb(b)%lev(domain%bc_bi(idx), domain%bc_bj(idx), domain%bc_bk(idx)) /= l_ ) cycle
            m = m + 1; mrb(b)%bcl(m) = idx
          end do
          mrb(b)%bcn(g,l_) = m - mrb(b)%bco(g,l_)
        end do
      end do
      !$acc enter data copyin(mrb(b)%bcl)
    end do
  end subroutine mr_build_bclist


  !> The lists of the list path (mr-list-level, Lib_Multirate_Base mr_fl_type / mr_cl_type) for every level l >= listlev:
  !> per direction the interior faces with a cell of level l on either side -- the faces whose fluxes the level's cells
  !> read --, each once, in block order and in each block in the face order of the kernels (i fastest); per face the flat
  !> index of its left cell, the flat strides of the diffusive stencil and the block geometry the kernels read (the
  !> convective widths dl(d, -1..2), the face metric, the cell metrics and wall distances of the two cells); the cells of
  !> level l with the list positions of their six faces; the interface records of the level (MR_Iface_Update) by list
  !> position. Rebuilt with the levels; beta is set to 1 once (the list kernels take beta = 1: no shock detector).
  subroutine mr_build_lists ( domain, L, cp_ )
    use MOSE_Types_m
    use MOSE_Global_m,   only: gc, nprim, nsc
    use MOSE_Mod_MPI,    only: is_local_block, mpi_is_root
    use MOSE_Field_m,    only: field_block_index_params, n_cache_f
    use MOSE_Lib_RANS,   only: mcdiff_dev
    use MOSE_Lib_Limiters, only: SD_space_order
    use MOSE_Lib_Shock_Detector, only: sd_dev
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: L
    integer(8), intent(inout) :: cp_   ! mr-profile clock: faces and cells (tpb 4), ghost (5), boundary (6), thermo (7) lists
    logical, save :: beta_done = .false.
    integer :: l_, d, b, i, j, k, n1, n2, n3, boff, pi, pj, nf(3), ncl, e, ec, ef(3), q, r, ntf, ni(3), ie(3)
    integer :: la, lb, di, dj, dk, f
    integer, allocatable :: pos1(:), pos2(:), pos3(:)
    if ( SD_space_order .or. sd_dev > 0 ) error stop 'mr-list-level: the list kernels take beta = 1 (no shock detector)'
    if ( n_cache_f <= 1 ) error stop 'mr-list-level: the list Newstate seeds T from the flat thermo cache (viscous runs)'
    if ( .not. allocated(mrfl) ) then
      allocate ( mrfl(3, 0:MR_LMAX_HARD), mrcl(0:MR_LMAX_HARD), mrgl(0:MR_LMAX_HARD), mrbl(6, 0:MR_LMAX_HARD), &
                 mrtl(0:MR_LMAX_HARD) )
      allocate ( mr_dn(3, domain%nb) )
      mr_dn = 1
      do b = 1, domain % nb
        if (is_local_block(b)) mr_dn(:,b) = domain%blk(b)%dim
      end do
      !$acc enter data copyin(mr_dn)
    end if
    if ( .not. beta_done ) then
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        call mr_beta_one ( domain%blk(b)%beta, domain%blk(b)%dim )
      end do
      beta_done = .true.
    end if
    ntf = 5
    if ( mcdiff_dev ) ntf = 5 + nsc
    do l_ = 0, MR_LMAX_HARD
      call mr_free_lists ( l_ )
    end do
    do l_ = max(mr_rec_level(), 0), L
      if ( l_ < obj_mr%listlev ) then   ! mr-list-records-level: the record lists only (faces and cells on the boxes)
        call mr_build_ghost_list ( domain, l_ )
        call mr_build_bc_list ( domain, l_ )
        if ( mpi_is_root .and. obj_mr%nfull == 1 ) write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0)') ' [MR]   record lists of level ', &
          l_, ': ghost records ', mrgl(l_)%np, ' + connection ', mrgl(l_)%nc, ' (gather ', mrgl(l_)%npb, ')  410 slots ', &
          mrgl(l_)%nq
        cycle
      end if
      ! count
      nf = 0; ncl = 0; ni = 0
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        n1 = domain%blk(b)%dim(1); n2 = domain%blk(b)%dim(2); n3 = domain%blk(b)%dim(3)
        do k = 1, n3; do j = 1, n2; do i = 1, n1
          la = mrb(b)%lev(i,j,k)
          if ( la == l_ ) ncl = ncl + 1
          if ( i < n1 ) then; if ( la == l_ .or. mrb(b)%lev(i+1,j,k) == l_ ) nf(1) = nf(1) + 1; end if
          if ( j < n2 ) then; if ( la == l_ .or. mrb(b)%lev(i,j+1,k) == l_ ) nf(2) = nf(2) + 1; end if
          if ( k < n3 ) then; if ( la == l_ .or. mrb(b)%lev(i,j,k+1) == l_ ) nf(3) = nf(3) + 1; end if
        end do; end do; end do
        do d = 1, 3
          do q = 1, mrb(b)%ifl(d)%n
            if ( mrb(b)%ifl(d)%lc(q) == l_ .or. mrb(b)%ifl(d)%lc(q) + 1 == l_ ) ni(d) = ni(d) + 1
          end do
        end do
      end do
      do d = 1, 3
        associate ( fl => mrfl(d, l_) )
          fl%n = nf(d); fl%ni = ni(d)
          r = max(nf(d), 1)
          allocate ( fl%c(r), fl%sa(r), fl%sb(r), fl%sc(r), fl%dl(4,r), fl%fm(4,r), fl%mm(3,3,2,r), fl%yn(2,r), &
                     fl%fh(r,nprim), fl%dfh(r,nprim), fl%tf(r,ntf), &
                     fl%if_(max(ni(d),1)), fl%ilc(max(ni(d),1)), fl%isl(max(ni(d),1)) )
          fl%c = 0; fl%sa = 0; fl%sb = 0; fl%sc = 0; fl%if_ = 1; fl%ilc = 0; fl%isl = 1
        end associate
      end do
      mrcl(l_)%n = ncl
      r = max(ncl,1)
      allocate ( mrcl(l_)%c(r), mrcl(l_)%pf(6,r), mrcl(l_)%ijk(3,r), mrcl(l_)%bo(r), mrcl(l_)%pp(2,r), &
                 mrcl(l_)%vol(r), mrcl(l_)%met(3,3,r), mrcl(l_)%wd(r) )
      mrcl(l_)%c = 0; mrcl(l_)%pf = 0; mrcl(l_)%ijk = 1; mrcl(l_)%bo = 0; mrcl(l_)%pp = 1
      mrcl(l_)%vol = 1.0_R8; mrcl(l_)%met = 0.0_R8; mrcl(l_)%wd = 0.0_R8
      ! fill
      ef = 0; ec = 0; ie = 0
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        n1 = domain%blk(b)%dim(1); n2 = domain%blk(b)%dim(2); n3 = domain%blk(b)%dim(3)
        call field_block_index_params ( b, boff, pi, pj )
        allocate ( pos1(max((n1-1)*n2*n3,1)), pos2(max(n1*(n2-1)*n3,1)), pos3(max(n1*n2*(n3-1),1)) )
        pos1 = 0; pos2 = 0; pos3 = 0
        do d = 1, 3
          di = 0; dj = 0; dk = 0
          if ( d == 1 ) di = 1
          if ( d == 2 ) dj = 1
          if ( d == 3 ) dk = 1
          do k = 1, n3 - dk; do j = 1, n2 - dj; do i = 1, n1 - di
            if ( mrb(b)%lev(i,j,k) /= l_ .and. mrb(b)%lev(i+di,j+dj,k+dk) /= l_ ) cycle
            ef(d) = ef(d) + 1; e = ef(d)
            associate ( fl => mrfl(d, l_), bk => domain%blk(b) )
              fl%c(e) = boff + (i+gc-1) + (j+gc-1)*pi + (k+gc-1)*pi*pj + 1
              if ( d == 1 ) then
                f = (i-1) + (j-1)*(n1-1) + (k-1)*(n1-1)*n2 + 1; pos1(f) = e
                fl%sa(e) = 1; fl%sb(e) = pi; fl%sc(e) = pi*pj
                fl%dl(1:4,e) = (/ bk%dl_f(1,i-1,j,k), bk%dl_f(1,i,j,k), bk%dl_f(1,i+1,j,k), bk%dl_f(1,i+2,j,k) /)
                fl%fm(1:4,e) = bk%fm1(1:4,i,j,k)
              else if ( d == 2 ) then
                f = (i-1) + (j-1)*n1 + (k-1)*n1*(n2-1) + 1; pos2(f) = e
                fl%sa(e) = pi; fl%sb(e) = 1; fl%sc(e) = pi*pj
                fl%dl(1:4,e) = (/ bk%dl_f(2,i,j-1,k), bk%dl_f(2,i,j,k), bk%dl_f(2,i,j+1,k), bk%dl_f(2,i,j+2,k) /)
                fl%fm(1:4,e) = bk%fm2(1:4,i,j,k)
              else
                f = (i-1) + (j-1)*n1 + (k-1)*n1*n2 + 1; pos3(f) = e
                fl%sa(e) = pi*pj; fl%sb(e) = 1; fl%sc(e) = pi
                fl%dl(1:4,e) = (/ bk%dl_f(3,i,j,k-1), bk%dl_f(3,i,j,k), bk%dl_f(3,i,j,k+1), bk%dl_f(3,i,j,k+2) /)
                fl%fm(1:4,e) = bk%fm3(1:4,i,j,k)
              end if
              fl%mm(:,:,1,e) = bk%m_f(:,:,i,j,k); fl%mm(:,:,2,e) = bk%m_f(:,:,i+di,j+dj,k+dk)
              fl%yn(1,e) = bk%yn(i,j,k); fl%yn(2,e) = bk%yn(i+di,j+dj,k+dk)
            end associate
          end do; end do; end do
        end do
        do k = 1, n3; do j = 1, n2; do i = 1, n1
          if ( mrb(b)%lev(i,j,k) /= l_ ) cycle
          ec = ec + 1
          mrcl(l_)%c(ec) = boff + (i+gc-1) + (j+gc-1)*pi + (k+gc-1)*pi*pj + 1
          mrcl(l_)%ijk(:,ec) = (/ i, j, k /); mrcl(l_)%bo(ec) = boff; mrcl(l_)%pp(:,ec) = (/ pi, pj /)
          mrcl(l_)%vol(ec) = domain%blk(b)%vol(i,j,k); mrcl(l_)%met(:,:,ec) = domain%blk(b)%m_f(:,:,i,j,k)
          mrcl(l_)%wd(ec) = domain%blk(b)%yn(i,j,k)
          if ( i < n1 ) mrcl(l_)%pf(1,ec) = pos1( (i-1) + (j-1)*(n1-1) + (k-1)*(n1-1)*n2 + 1 )
          if ( i > 1  ) mrcl(l_)%pf(2,ec) = pos1( (i-2) + (j-1)*(n1-1) + (k-1)*(n1-1)*n2 + 1 )
          if ( j < n2 ) mrcl(l_)%pf(3,ec) = pos2( (i-1) + (j-1)*n1 + (k-1)*n1*(n2-1) + 1 )
          if ( j > 1  ) mrcl(l_)%pf(4,ec) = pos2( (i-1) + (j-2)*n1 + (k-1)*n1*(n2-1) + 1 )
          if ( k < n3 ) mrcl(l_)%pf(5,ec) = pos3( (i-1) + (j-1)*n1 + (k-1)*n1*n2 + 1 )
          if ( k > 1  ) mrcl(l_)%pf(6,ec) = pos3( (i-1) + (j-1)*n1 + (k-2)*n1*n2 + 1 )
        end do; end do; end do
        do d = 1, 3
          do q = 1, mrb(b)%ifl(d)%n
            if ( mrb(b)%ifl(d)%lc(q) /= l_ .and. mrb(b)%ifl(d)%lc(q) + 1 /= l_ ) cycle
            ie(d) = ie(d) + 1
            f = mrb(b)%ifl(d)%f(q)
            if ( d == 1 ) mrfl(d,l_)%if_(ie(d)) = pos1(f)
            if ( d == 2 ) mrfl(d,l_)%if_(ie(d)) = pos2(f)
            if ( d == 3 ) mrfl(d,l_)%if_(ie(d)) = pos3(f)
            if ( mrfl(d,l_)%if_(ie(d)) <= 0 ) error stop 'mr_build_lists: an interface face of the level is not in its list'
            mrfl(d,l_)%ilc(ie(d)) = mrb(b)%ifl(d)%lc(q)
            mrfl(d,l_)%isl(ie(d)) = mrb(b)%ifl(d)%s(q)
          end do
        end do
        deallocate ( pos1, pos2, pos3 )
      end do
      if ( any(ef /= nf) .or. ec /= ncl .or. any(ie /= ni) ) error stop 'mr_build_lists: count and fill differ'
      if ( any(mrcl(l_)%pf(:,1:ncl) < 0) ) error stop 'mr_build_lists: a face position is negative'
      do d = 1, 3
        !$acc enter data copyin(mrfl(d,l_)%c, mrfl(d,l_)%sa, mrfl(d,l_)%sb, mrfl(d,l_)%sc, mrfl(d,l_)%dl, mrfl(d,l_)%fm) &
        !$acc&           copyin(mrfl(d,l_)%mm, mrfl(d,l_)%yn, mrfl(d,l_)%if_, mrfl(d,l_)%ilc, mrfl(d,l_)%isl) &
        !$acc&           create(mrfl(d,l_)%fh, mrfl(d,l_)%dfh, mrfl(d,l_)%tf)
      end do
      !$acc enter data copyin(mrcl(l_)%c, mrcl(l_)%pf, mrcl(l_)%ijk, mrcl(l_)%bo, mrcl(l_)%pp, mrcl(l_)%vol, mrcl(l_)%met, &
      !$acc&                  mrcl(l_)%wd)
      if ( obj_mr%profile ) call mr_ptoc ( obj_mr%tpb(4), cp_ )
      call mr_build_ghost_list ( domain, l_ )
      if ( obj_mr%profile ) call mr_ptoc ( obj_mr%tpb(5), cp_ )
      call mr_build_bc_list ( domain, l_ )
      if ( obj_mr%profile ) call mr_ptoc ( obj_mr%tpb(6), cp_ )
      call mr_build_thermo_list ( domain, l_ )
      if ( obj_mr%profile ) call mr_ptoc ( obj_mr%tpb(7), cp_ )
      if ( mpi_is_root .and. obj_mr%nfull == 1 ) write(*,'(A,I0,A,I0,A,3(1X,I0),A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') &
        ' [MR]   list level ', l_, ': cells ', ncl, '  faces i/j/k', nf, '  interface faces ', sum(ni), &
        '  ghost records ', mrgl(l_)%np, ' + connection ', mrgl(l_)%nc, ' (gather ', mrgl(l_)%npb, ') + self pairs ', &
        mrgl(l_)%nself, '  410 slots ', mrgl(l_)%nq
    end do
  end subroutine mr_build_lists

  subroutine mr_free_lists ( l_ )
    implicit none
    integer, intent(in) :: l_
    integer :: d
    if ( .not. allocated(mrfl) ) return
    do d = 1, 3
      if ( allocated(mrfl(d,l_)%c) ) then
        !$acc exit data delete(mrfl(d,l_)%c, mrfl(d,l_)%sa, mrfl(d,l_)%sb, mrfl(d,l_)%sc, mrfl(d,l_)%dl, mrfl(d,l_)%fm) &
        !$acc&          delete(mrfl(d,l_)%mm, mrfl(d,l_)%yn, mrfl(d,l_)%if_, mrfl(d,l_)%ilc, mrfl(d,l_)%isl) &
        !$acc&          delete(mrfl(d,l_)%fh, mrfl(d,l_)%dfh, mrfl(d,l_)%tf)
        deallocate ( mrfl(d,l_)%c, mrfl(d,l_)%sa, mrfl(d,l_)%sb, mrfl(d,l_)%sc, mrfl(d,l_)%dl, mrfl(d,l_)%fm, mrfl(d,l_)%mm, &
                     mrfl(d,l_)%yn, mrfl(d,l_)%fh, mrfl(d,l_)%dfh, mrfl(d,l_)%tf, mrfl(d,l_)%if_, mrfl(d,l_)%ilc, &
                     mrfl(d,l_)%isl )
      end if
      mrfl(d,l_)%n = 0; mrfl(d,l_)%ni = 0
    end do
    do d = 1, 6
      if ( allocated(mrbl(d,l_)%rec) ) then
        !$acc exit data delete(mrbl(d,l_)%rec, mrbl(d,l_)%rb, mrbl(d,l_)%gn, mrbl(d,l_)%gdl, mrbl(d,l_)%gm, mrbl(d,l_)%gy)
        deallocate ( mrbl(d,l_)%rec, mrbl(d,l_)%rb, mrbl(d,l_)%gn, mrbl(d,l_)%gdl, mrbl(d,l_)%gm, mrbl(d,l_)%gy )
      end if
      mrbl(d,l_)%n = 0
    end do
    if ( allocated(mrtl(l_)%ca) ) then
      !$acc exit data delete(mrtl(l_)%ca, mrtl(l_)%cb)
      deallocate ( mrtl(l_)%ca, mrtl(l_)%cb )
    end if
    mrtl(l_)%na = 0; mrtl(l_)%nb = 0
    if ( allocated(mrgl(l_)%pr) ) then
      !$acc exit data delete(mrgl(l_)%pr, mrgl(l_)%pb, mrgl(l_)%pn, mrgl(l_)%pyn, mrgl(l_)%cr, mrgl(l_)%cm, mrgl(l_)%cs, &
      !$acc&                 mrgl(l_)%pbr, mrgl(l_)%pbs)
      deallocate ( mrgl(l_)%pr, mrgl(l_)%pb, mrgl(l_)%pn, mrgl(l_)%pyn, mrgl(l_)%cr, mrgl(l_)%cm, mrgl(l_)%cs, &
                   mrgl(l_)%sp, mrgl(l_)%pbr, mrgl(l_)%pbs )
    end if
    mrgl(l_)%np = 0; mrgl(l_)%nc = 0; mrgl(l_)%nself = 0
    if ( allocated(mrgl(l_)%qk) ) then
      !$acc exit data delete(mrgl(l_)%qk)
      deallocate ( mrgl(l_)%qk )
    end if
    mrgl(l_)%nq = -1
    if ( allocated(mrcl(l_)%c) ) then
      !$acc exit data delete(mrcl(l_)%c, mrcl(l_)%pf, mrcl(l_)%ijk, mrcl(l_)%bo, mrcl(l_)%pp, mrcl(l_)%vol, mrcl(l_)%met, &
      !$acc&                mrcl(l_)%wd)
      deallocate ( mrcl(l_)%c, mrcl(l_)%pf, mrcl(l_)%ijk, mrcl(l_)%bo, mrcl(l_)%pp, mrcl(l_)%vol, mrcl(l_)%met, mrcl(l_)%wd )
    end if
    mrcl(l_)%n = 0
  end subroutine mr_free_lists

  !> The ghost-fill lists of level l_ (Lib_Multirate_Base mr_gl_type): every physical record of the blocks with cells of
  !> the level -- the records the per-block fill of a stage of the level writes --, with the face normal the per-block
  !> kernel reads from fm<dir>; the connection records of the pairs into those blocks from another block, in pair order;
  !> the pairs of a block with itself apart.
  subroutine mr_build_ghost_list ( domain, l_ )
    use MOSE_Types_m
    use MOSE_Global_m,     only: gc
    use MOSE_Parameters_m, only: guide
    use MOSE_Mod_MPI,      only: is_local_block
    use MOSE_Field_m,      only: ncell_total, field_block_index_params
    use MOSE_Mod_BC_Q2D,   only: q2d_n, q2d_idx, q2d_blk
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: l_
    integer :: b, p, idx, c, np_, nc_, ns_, nb_, Im, Jm, Km, Fm, dir, modfm, Fi, Fj, Fk, pass, Bs, g, ib, i, j, k, q
    integer :: n(3), lo(3), hi(3), boff, pi, pj, nq(3,4)
    logical :: near, keep
    logical, allocatable :: nk(:)
    ! the self pairs (their own launch over the whole pair) and, with them, the gather over every record: no selection
    ns_ = 0
    do p = 1, domain % n_conn_pair
      b = domain % conn_pair_bm(p)
      if ( mrb(b)%nbox(l_) > 0 .and. domain % conn_pair_bs(p) == b ) ns_ = ns_ + 1
    end do
    near = obj_mr%ghost_near .and. ns_ == 0
    ! mr-ghost-near: the ghosts the stage reads, on the flat rows -- the boxes of the level grown by gc (the cells the thermo
    ! cache, the face stencils, the boundary records and the SST source of the level read), and the donor ghosts the
    ! transverse gather (Ghost_Connection_pairs_B) of the connection records with a cell of the level reads
    if ( near ) then
      allocate ( nk(ncell_total) ); nk = .false.
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        if ( mrb(b)%nbox(l_) <= 0 ) cycle
        n = domain%blk(b)%dim
        call field_block_index_params ( b, boff, pi, pj )
        do ib = 1, mrb(b)%nbox(l_)
          lo = (/ mrb(b)%box(1,ib,l_), mrb(b)%box(3,ib,l_), mrb(b)%box(5,ib,l_) /)
          hi = (/ mrb(b)%box(2,ib,l_), mrb(b)%box(4,ib,l_), mrb(b)%box(6,ib,l_) /)
          lo = max( lo - gc, 1 - gc ); hi = min( hi + gc, n + gc )
          do k = lo(3), hi(3); do j = lo(2), hi(2); do i = lo(1), hi(1)
            nk( boff + (i+gc-1) + (j+gc-1)*pi + (k+gc-1)*pi*pj + 1 ) = .true.
          end do; end do; end do
        end do
      end do
      do p = 1, domain % n_conn_pair
        b = domain % conn_pair_bm(p); Bs = domain % conn_pair_bs(p)
        if ( mrb(b)%nbox(l_) <= 0 .or. Bs == b ) cycle
        if (.not. is_local_block(Bs)) cycle
        n = domain%blk(Bs)%dim
        call field_block_index_params ( Bs, boff, pi, pj )
        do c = domain % conn_pair_lo(p), domain % conn_pair_hi(p)
          if ( mrb(b)%lev(domain%conn_im(c), domain%conn_jm(c), domain%conn_km(c)) /= l_ ) cycle
          call mr_conn_tnb ( domain, c, nq )
          do q = 1, 4
            if ( all(nq(:,q) >= 1 .and. nq(:,q) <= n) ) cycle   ! interior: always current
            nk( boff + (nq(1,q)+gc-1) + (nq(2,q)+gc-1)*pi + (nq(3,q)+gc-1)*pi*pj + 1 ) = .true.
          end do
        end do
      end do
    end if
    do pass = 1, 2
      np_ = 0; nc_ = 0; nb_ = 0
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        if ( mrb(b)%nbox(l_) <= 0 ) cycle
        call field_block_index_params ( b, boff, pi, pj )
        do idx = domain % bc_blk_lo(b), domain % bc_blk_hi(b)
          Im = domain%bc_bi(idx); Jm = domain%bc_bj(idx); Km = domain%bc_bk(idx); Fm = domain%bc_bf(idx)
          keep = .not. near
          do g = 1, gc
            if ( keep ) exit
            keep = nk( boff + (Im-g*guide(Fm,1)+gc-1) + (Jm-g*guide(Fm,2)+gc-1)*pi + (Km-g*guide(Fm,3)+gc-1)*pi*pj + 1 )
          end do
          if ( .not. keep ) cycle
          np_ = np_ + 1
          if ( pass == 1 ) cycle
          mrgl(l_)%pr(np_) = idx; mrgl(l_)%pb(np_) = b
          mrgl(l_)%pyn(np_) = domain%blk(b)%yn(Im,Jm,Km)
          dir = (Fm + 1)/2; modfm = mod(Fm, 2)
          Fi = Im; Fj = Jm; Fk = Km
          if ( dir == 1 ) then
            Fi = Im - modfm; mrgl(l_)%pn(1:3,np_) = domain%blk(b)%fm1(1:3,Fi,Fj,Fk)
          else if ( dir == 2 ) then
            Fj = Jm - modfm; mrgl(l_)%pn(1:3,np_) = domain%blk(b)%fm2(1:3,Fi,Fj,Fk)
          else
            Fk = Km - modfm; mrgl(l_)%pn(1:3,np_) = domain%blk(b)%fm3(1:3,Fi,Fj,Fk)
          end if
        end do
      end do
      ns_ = 0
      do p = 1, domain % n_conn_pair
        b = domain % conn_pair_bm(p)
        if ( mrb(b)%nbox(l_) <= 0 ) cycle
        if ( domain % conn_pair_bs(p) == b ) then
          ns_ = ns_ + 1
          if ( pass == 2 ) mrgl(l_)%sp(ns_) = p
          cycle
        end if
        call field_block_index_params ( b, boff, pi, pj )
        do c = domain % conn_pair_lo(p), domain % conn_pair_hi(p)
          Im = domain%conn_im(c); Jm = domain%conn_jm(c); Km = domain%conn_km(c); Fm = domain%conn_fm(c)
          keep = .not. near
          do g = 1, gc
            if ( keep ) exit
            keep = nk( boff + (Im-g*guide(Fm,1)+gc-1) + (Jm-g*guide(Fm,2)+gc-1)*pi + (Km-g*guide(Fm,3)+gc-1)*pi*pj + 1 )
          end do
          if ( keep ) then
            nc_ = nc_ + 1
            if ( pass == 2 ) then
              mrgl(l_)%cr(nc_) = c; mrgl(l_)%cm(nc_) = b; mrgl(l_)%cs(nc_) = domain % conn_pair_bs(p)
            end if
          end if
          ! the transverse gather: every record of the pair, or (mr-ghost-near) the records with a cell of the level
          if ( near ) then
            if ( mrb(b)%lev(Im,Jm,Km) /= l_ ) cycle
          else if ( .not. keep ) then
            cycle
          end if
          nb_ = nb_ + 1
          if ( pass == 2 ) then
            mrgl(l_)%pbr(nb_) = c; mrgl(l_)%pbs(nb_) = domain % conn_pair_bs(p)
          end if
        end do
      end do
      if ( pass == 1 ) then
        mrgl(l_)%np = np_; mrgl(l_)%nc = nc_; mrgl(l_)%nself = ns_; mrgl(l_)%npb = nb_
        allocate ( mrgl(l_)%pr(max(np_,1)), mrgl(l_)%pb(max(np_,1)), mrgl(l_)%pn(3,max(np_,1)), mrgl(l_)%pyn(max(np_,1)), &
                   mrgl(l_)%cr(max(nc_,1)), mrgl(l_)%cm(max(nc_,1)), mrgl(l_)%cs(max(nc_,1)), mrgl(l_)%sp(max(ns_,1)), &
                   mrgl(l_)%pbr(max(nb_,1)), mrgl(l_)%pbs(max(nb_,1)) )
        mrgl(l_)%pr = 1; mrgl(l_)%pb = 1; mrgl(l_)%pn = 0.0_R8; mrgl(l_)%pyn = 0.0_R8; mrgl(l_)%cr = 1; mrgl(l_)%cm = 1
        mrgl(l_)%cs = 1; mrgl(l_)%sp = 0; mrgl(l_)%pbr = 1; mrgl(l_)%pbs = 1
      end if
    end do
    ! mr-ghost-near: the 410 slots (Mod_BC_Q2D) of the level's blocks with a ghost the stage reads -- one of its layers, or
    ! at a face edge the ghost Ghost_Q2D_Edges writes beside the first layer (the transverse gather reads it)
    mrgl(l_)%nq = -1
    if ( near .and. q2d_n >= 0 ) then
      do pass = 1, 2
        nb_ = 0
        do q = 1, q2d_n
          idx = q2d_idx(q); b = q2d_blk(q)
          if ( mrb(b)%nbox(l_) <= 0 ) cycle
          n = domain%blk(b)%dim
          call field_block_index_params ( b, boff, pi, pj )
          Im = domain%bc_bi(idx); Jm = domain%bc_bj(idx); Km = domain%bc_bk(idx); Fm = domain%bc_bf(idx)
          keep = .false.
          do g = 1, gc
            if ( keep ) exit
            keep = nk( boff + (Im-g*guide(Fm,1)+gc-1) + (Jm-g*guide(Fm,2)+gc-1)*pi + (Km-g*guide(Fm,3)+gc-1)*pi*pj + 1 )
          end do
          if ( .not. keep ) then
            lo = (/ Im, Jm, Km /) - guide(Fm,1:3)   ! the first layer
            do dir = 1, 3
              if ( keep ) exit
              if ( guide(Fm,dir) /= 0 ) cycle
              do g = -1, 1, 2
                hi = lo; hi(dir) = lo(dir) + g
                if ( hi(dir) /= 0 .and. hi(dir) /= n(dir) + 1 ) cycle   ! an edge ghost only at the face's edge
                if ( nk( boff + (hi(1)+gc-1) + (hi(2)+gc-1)*pi + (hi(3)+gc-1)*pi*pj + 1 ) ) keep = .true.
              end do
            end do
          end if
          if ( .not. keep ) cycle
          nb_ = nb_ + 1
          if ( pass == 2 ) mrgl(l_)%qk(nb_) = q
        end do
        if ( pass == 1 ) then
          mrgl(l_)%nq = nb_
          allocate ( mrgl(l_)%qk(max(nb_,1)) ); mrgl(l_)%qk = 1
        end if
      end do
      !$acc enter data copyin(mrgl(l_)%qk)
    end if
    if ( allocated(nk) ) deallocate ( nk )
    !$acc enter data copyin(mrgl(l_)%pr, mrgl(l_)%pb, mrgl(l_)%pn, mrgl(l_)%pyn, mrgl(l_)%cr, mrgl(l_)%cm, mrgl(l_)%cs, &
    !$acc&                  mrgl(l_)%pbr, mrgl(l_)%pbs)
  end subroutine mr_build_ghost_list

  !> The four transverse neighbours of the donor cell of connection record c (Ghost_Connection_pairs_B), in the donor block.
  subroutine mr_conn_tnb ( domain, c, nq )
    use MOSE_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)  :: c
    integer, intent(out) :: nq(3,4)
    integer :: Is, Js, Ks, d11, d12, d21, d22
    Is = domain%conn_is(c); Js = domain%conn_js(c); Ks = domain%conn_ks(c)
    d11 = domain%conn_d11(c); d12 = domain%conn_d12(c); d21 = domain%conn_d21(c); d22 = domain%conn_d22(c)
    select case ( domain%conn_fs(c) )
      case (1:2)
        nq(:,1) = (/ Is, Js-d11, Ks-d12 /); nq(:,2) = (/ Is, Js+d11, Ks+d12 /)
        nq(:,3) = (/ Is, Js-d21, Ks-d22 /); nq(:,4) = (/ Is, Js+d21, Ks+d22 /)
      case (3:4)
        nq(:,1) = (/ Is-d11, Js, Ks-d12 /); nq(:,2) = (/ Is+d11, Js, Ks+d12 /)
        nq(:,3) = (/ Is-d21, Js, Ks-d22 /); nq(:,4) = (/ Is+d21, Js, Ks+d22 /)
      case default
        nq(:,1) = (/ Is-d11, Js-d12, Ks /); nq(:,2) = (/ Is+d11, Js+d12, Ks /)
        nq(:,3) = (/ Is-d21, Js-d22, Ks /); nq(:,4) = (/ Is+d21, Js+d22, Ks /)
    end select
  end subroutine mr_conn_tnb

  !> The boundary-flux lists of level l_ (Lib_Multirate_Base mr_bl_type): per face f the records of every local block whose
  !> interior cell is of the level, in block order, with the values of bc_record_body.inc gathered from the host block
  !> arrays by the same formulas (0.5 dl is exact, so Bound_Dl and Int_Dl are the device's doubles).
  subroutine mr_build_bc_list ( domain, l_ )
    use MOSE_Types_m
    use MOSE_Global_m, only: gc
    use MOSE_Mod_MPI,  only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: l_
    integer :: b, f, idx, e, lo, nrec(6), Im, Jm, Km, Fm, dir, modfm, gstep, Fi, Fj, Fk, Ii, Ij, Ik
    integer :: Ig_, Jg_, Kg_, o1_, o2_, o3_, o4_, t
    integer :: ef(6)
    nrec = 0
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      if ( domain % bc_blk_hi(b) < domain % bc_blk_lo(b) ) cycle
      lo = domain % bc_blk_lo(b)
      do f = 1, 6
        do idx = lo, lo + domain % n_bf(b,f) - 1
          if ( mrb(b)%lev(domain%bc_bi(idx), domain%bc_bj(idx), domain%bc_bk(idx)) == l_ ) nrec(f) = nrec(f) + 1
        end do
        lo = lo + domain % n_bf(b,f)
      end do
    end do
    do f = 1, 6
      mrbl(f,l_)%n = nrec(f)
      e = max(nrec(f), 1)
      allocate ( mrbl(f,l_)%rec(e), mrbl(f,l_)%rb(e), mrbl(f,l_)%gn(4,e), mrbl(f,l_)%gdl(6,e), mrbl(f,l_)%gm(3,3,2,e), &
                 mrbl(f,l_)%gy(3,e) )
      mrbl(f,l_)%rec = 1; mrbl(f,l_)%rb = 1; mrbl(f,l_)%gn = 0.0_R8; mrbl(f,l_)%gdl = 0.0_R8; mrbl(f,l_)%gm = 0.0_R8
      mrbl(f,l_)%gy = 0.0_R8
    end do
    ef = 0
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      if ( domain % bc_blk_hi(b) < domain % bc_blk_lo(b) ) cycle
      lo = domain % bc_blk_lo(b)
      associate ( bk => domain%blk(b) )
      do f = 1, 6
        do idx = lo, lo + domain % n_bf(b,f) - 1
          Im = domain%bc_bi(idx); Jm = domain%bc_bj(idx); Km = domain%bc_bk(idx); Fm = domain%bc_bf(idx)
          if ( mrb(b)%lev(Im,Jm,Km) /= l_ ) cycle
          t = domain%bc_typ(idx)
          ! rotational periodicity: on an nk = 1 block (2D) the record reads only its own cell; the 3D seam reads dl of the
          ! cells k-1, k, 1, 2 of the block, not gathered
          if ( t == 2 .and. bk%dim(3) /= 1 ) &
            error stop 'mr-list-level: 3D rotational periodic records (type 2) are not on the list path'
          ef(f) = ef(f) + 1; e = ef(f)
          mrbl(f,l_)%rec(e) = idx; mrbl(f,l_)%rb(e) = b
          dir = (Fm + 1)/2; modfm = mod(Fm, 2); gstep = 2*modfm - 1
          Fi = Im; Fj = Jm; Fk = Km; Ii = Im; Ij = Jm; Ik = Km
          if ( dir == 1 ) then
            Fi = Im - modfm; Ii = Im + gstep; mrbl(f,l_)%gn(1:4,e) = bk%fm1(1:4,Fi,Fj,Fk)
          else if ( dir == 2 ) then
            Fj = Jm - modfm; Ij = Jm + gstep; mrbl(f,l_)%gn(1:4,e) = bk%fm2(1:4,Fi,Fj,Fk)
          else
            Fk = Km - modfm; Ik = Km + gstep; mrbl(f,l_)%gn(1:4,e) = bk%fm3(1:4,Fi,Fj,Fk)
          end if
          mrbl(f,l_)%gdl(1,e) = 0.5d0 * bk%dl_f(dir, Im, Jm, Km)
          mrbl(f,l_)%gdl(2,e) = 0.5d0 * bk%dl_f(dir, Ii, Ij, Ik)
          Ig_ = Im; Jg_ = Jm; Kg_ = Km
          if ( dir == 1 ) Ig_ = Im - gstep
          if ( dir == 2 ) Jg_ = Jm - gstep
          if ( dir == 3 ) Kg_ = Km - gstep
          o1_ = modfm*(-gstep*gc) + (1-modfm)*( gstep)
          o2_ = modfm*(-gstep)
          o3_ = (1-modfm)*(-gstep)
          o4_ = (1-modfm)*(-gstep*gc) + modfm*( gstep)
          if ( dir == 1 ) then
            mrbl(f,l_)%gdl(3:6,e) = (/ bk%dl_f(1,Im+o1_,Jm,Km), bk%dl_f(1,Im+o2_,Jm,Km), bk%dl_f(1,Im+o3_,Jm,Km), &
                                       bk%dl_f(1,Im+o4_,Jm,Km) /)
          else if ( dir == 2 ) then
            mrbl(f,l_)%gdl(3:6,e) = (/ bk%dl_f(2,Im,Jm+o1_,Km), bk%dl_f(2,Im,Jm+o2_,Km), bk%dl_f(2,Im,Jm+o3_,Km), &
                                       bk%dl_f(2,Im,Jm+o4_,Km) /)
          else
            mrbl(f,l_)%gdl(3:6,e) = (/ bk%dl_f(3,Im,Jm,Km+o1_), bk%dl_f(3,Im,Jm,Km+o2_), bk%dl_f(3,Im,Jm,Km+o3_), &
                                       bk%dl_f(3,Im,Jm,Km+o4_) /)
          end if
          mrbl(f,l_)%gy(3,e) = 1.0d0                        ! beta_ (1: no shock detector on the list path)
          if ( t == 1 .or. t == 666 ) then
            mrbl(f,l_)%gy(3,e) = bk%beta(Im,Jm,Km)
            mrbl(f,l_)%gm(:,:,1,e) = bk%m_f(:,:,Im,Jm,Km); mrbl(f,l_)%gy(1,e) = bk%yn(Im,Jm,Km)
            mrbl(f,l_)%gm(:,:,2,e) = bk%m_f(:,:,Ig_,Jg_,Kg_); mrbl(f,l_)%gy(2,e) = bk%yn(Ig_,Jg_,Kg_)
          else if ( t == 667 ) then
            mrbl(f,l_)%gy(3,e) = bk%beta(Im,Jm,Km)
            mrbl(f,l_)%gm(:,:,1,e) = bk%m_f(:,:,Im,Jm,Km); mrbl(f,l_)%gy(1,e) = bk%yn(Im,Jm,Km)
            mrbl(f,l_)%gm(:,:,2,e) = bk%m_f(:,:,Ig_,Jg_,Kg_); mrbl(f,l_)%gy(2,e) = mrbl(f,l_)%gy(1,e)
          else if ( t == 3 .or. t == 5 .or. t == 6 ) then
            mrbl(f,l_)%gm(:,:,1,e) = bk%m_f(:,:,Im,Jm,Km); mrbl(f,l_)%gy(1,e) = bk%yn(Im,Jm,Km)
          end if
        end do
        lo = lo + domain % n_bf(b,f)
      end do
      end associate
    end do
    if ( any(ef /= nrec) ) error stop 'mr_build_bc_list: count and fill differ'
    do f = 1, 6
      !$acc enter data copyin(mrbl(f,l_)%rec, mrbl(f,l_)%rb, mrbl(f,l_)%gn, mrbl(f,l_)%gdl, mrbl(f,l_)%gm, mrbl(f,l_)%gy)
    end do
  end subroutine mr_build_bc_list

  !> The thermo-cache lists of level l_ (Lib_Multirate_Base mr_tl_type): per active block the union of its boxes of the
  !> level grown by gc and clipped to the block with its ghosts (ca), and the interior part of that union (cb) -- the cells
  !> Refresh_Thermo_Cache sweeps box by box -- each once, in block and i-fastest order.
  subroutine mr_build_thermo_list ( domain, l_ )
    use MOSE_Types_m
    use MOSE_Global_m, only: gc
    use MOSE_Mod_MPI,  only: is_local_block
    use MOSE_Field_m,  only: field_block_index_params
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: l_
    integer :: b, ib, i, j, k, n(3), lo(3), hi(3), boff, pi, pj, na, nb, pass
    logical, allocatable :: mk(:,:,:)
    do pass = 1, 2
      na = 0; nb = 0
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        if ( mrb(b)%nbox(l_) <= 0 ) cycle
        n = domain%blk(b)%dim
        call field_block_index_params ( b, boff, pi, pj )
        allocate ( mk(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc) ); mk = .false.
        do ib = 1, mrb(b)%nbox(l_)
          lo = (/ mrb(b)%box(1,ib,l_), mrb(b)%box(3,ib,l_), mrb(b)%box(5,ib,l_) /)
          hi = (/ mrb(b)%box(2,ib,l_), mrb(b)%box(4,ib,l_), mrb(b)%box(6,ib,l_) /)
          lo = max( lo - gc, 1 - gc ); hi = min( hi + gc, n + gc )
          mk(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)) = .true.
        end do
        do k = 1-gc, n(3)+gc; do j = 1-gc, n(2)+gc; do i = 1-gc, n(1)+gc
          if ( .not. mk(i,j,k) ) cycle
          na = na + 1
          if ( pass == 2 ) mrtl(l_)%ca(na) = boff + (i+gc-1) + (j+gc-1)*pi + (k+gc-1)*pi*pj + 1
          if ( i < 1 .or. j < 1 .or. k < 1 .or. i > n(1) .or. j > n(2) .or. k > n(3) ) cycle
          nb = nb + 1
          if ( pass == 2 ) mrtl(l_)%cb(nb) = boff + (i+gc-1) + (j+gc-1)*pi + (k+gc-1)*pi*pj + 1
        end do; end do; end do
        deallocate ( mk )
      end do
      if ( pass == 1 ) then
        mrtl(l_)%na = na; mrtl(l_)%nb = nb
        allocate ( mrtl(l_)%ca(max(na,1)), mrtl(l_)%cb(max(nb,1)) )
        mrtl(l_)%ca = 1; mrtl(l_)%cb = 1
      end if
    end do
    !$acc enter data copyin(mrtl(l_)%ca, mrtl(l_)%cb)
  end subroutine mr_build_thermo_list

  subroutine mr_beta_one ( beta, n )
    implicit none
    integer,  intent(in)    :: n(3)
    real(R8), intent(inout) :: beta(n(1), n(2), n(3))
    integer :: i, j, k
    !$acc parallel loop collapse(3) present(beta)
    do k = 1, n(3); do j = 1, n(2); do i = 1, n(1)
      beta(i,j,k) = 1d0
    end do; end do; end do
    !$acc update host(beta)
  end subroutine mr_beta_one


  subroutine mr_build_iface ( domain )
    use MOSE_Types_m
    use MOSE_Global_m, only: nprim
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer :: b, d, i, j, k, n1, n2, n3, la, lb, nfd(3), cur(3), slot
    if ( allocated(gacc) ) then
      !$acc exit data delete(gacc, gsave)
      deallocate ( gacc, gsave )
    end if
    slot = 0
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      do d = 1, 3
        if ( allocated(mrb(b)%ifl(d)%f) ) then
          !$acc exit data delete(mrb(b)%ifl(d)%f, mrb(b)%ifl(d)%lc, mrb(b)%ifl(d)%s)
          deallocate ( mrb(b)%ifl(d)%f, mrb(b)%ifl(d)%lc, mrb(b)%ifl(d)%s )
        end if
        mrb(b)%ifl(d)%n = 0
      end do
      n1 = domain%blk(b)%dim(1); n2 = domain%blk(b)%dim(2); n3 = domain%blk(b)%dim(3)
      nfd = 0
      do k = 1, n3; do j = 1, n2; do i = 1, n1
        la = mrb(b)%lev(i,j,k)
        if ( i < n1 ) then; if ( abs(la - mrb(b)%lev(i+1,j,k)) == 1 ) nfd(1) = nfd(1) + 1; end if
        if ( j < n2 ) then; if ( abs(la - mrb(b)%lev(i,j+1,k)) == 1 ) nfd(2) = nfd(2) + 1; end if
        if ( k < n3 ) then; if ( abs(la - mrb(b)%lev(i,j,k+1)) == 1 ) nfd(3) = nfd(3) + 1; end if
      end do; end do; end do
      do d = 1, 3
        mrb(b)%ifl(d)%n = nfd(d)
        if ( nfd(d) > 0 ) allocate ( mrb(b)%ifl(d)%f(nfd(d)), mrb(b)%ifl(d)%lc(nfd(d)), mrb(b)%ifl(d)%s(nfd(d)) )
      end do
      cur = 0
      do k = 1, n3; do j = 1, n2; do i = 1, n1
        la = mrb(b)%lev(i,j,k)
        do d = 1, 3
          if ( d == 1 ) then; if ( i == n1 ) cycle; lb = mrb(b)%lev(i+1,j,k); end if
          if ( d == 2 ) then; if ( j == n2 ) cycle; lb = mrb(b)%lev(i,j+1,k); end if
          if ( d == 3 ) then; if ( k == n3 ) cycle; lb = mrb(b)%lev(i,j,k+1); end if
          if ( abs(la - lb) /= 1 ) cycle
          cur(d) = cur(d) + 1; slot = slot + 1
          ! the face index of the pass-1 buffers (Mod_Convective conv_cuf_i/j/k)
          if ( d == 1 ) mrb(b)%ifl(d)%f(cur(d)) = (i-1) + (j-1)*(n1-1) + (k-1)*(n1-1)*n2 + 1
          if ( d == 2 ) mrb(b)%ifl(d)%f(cur(d)) = (i-1) + (j-1)*n1 + (k-1)*n1*(n2-1) + 1
          if ( d == 3 ) mrb(b)%ifl(d)%f(cur(d)) = (i-1) + (j-1)*n1 + (k-1)*n1*n2 + 1
          mrb(b)%ifl(d)%lc(cur(d)) = min(la, lb)
          mrb(b)%ifl(d)%s(cur(d))  = slot
        end do
      end do; end do; end do
      do d = 1, 3
        if ( nfd(d) > 0 ) then
          !$acc enter data copyin(mrb(b)%ifl(d)%f, mrb(b)%ifl(d)%lc, mrb(b)%ifl(d)%s)
        end if
      end do
    end do
    obj_mr%nifc = slot
    allocate ( gacc(max(slot,1), nprim), gsave(max(slot,1), nprim) )
    gacc = 0.0_R8; gsave = 0.0_R8
    !$acc enter data copyin(gacc, gsave)
  end subroutine mr_build_iface


  !> The halo lists: for every level m < L, the level-m cells within two cells (any direction, the 5x5x5 neighbourhood) of
  !> a finer cell of the same block, as flat rows of P_flat, concatenated over the local blocks. Across a connection the
  !> two rows of each side have one level (R2), so a finer cell reads coarser cells only inside its own block.
  subroutine mr_build_halo ( domain, L )
    use MOSE_Types_m
    use MOSE_Global_m, only: gc, nprim
    use MOSE_Mod_MPI, only: is_local_block
    use MOSE_Field_m, only: field_block_index_params
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: L
    integer :: m, b, i, j, k, nh, boff, pi, pj, n(3), e
    type :: ivec_type
      integer, allocatable :: v(:)
    end type ivec_type
    type(ivec_type), allocatable :: rows(:)
    integer, allocatable :: nrow(:)
    if ( allocated(mrh) ) then
      do m = lbound(mrh,1), ubound(mrh,1)
        if ( allocated(mrh(m)%c) ) then
          !$acc exit data delete(mrh(m)%c, mrh(m)%ws)
          deallocate ( mrh(m)%c, mrh(m)%ws )
        end if
      end do
      deallocate ( mrh )
    end if
    allocate ( mrh(0:L) )
    allocate ( rows(domain%nb), nrow(domain%nb) )
    do m = 0, L - 1
      nh = 0; nrow = 0
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        call mr_halo_mark_blk ( mrb(b)%lev, mrb(b)%lev2, domain%blk(b)%dim, m )
        !$acc update host(mrb(b)%lev2)
        nrow(b) = count( mrb(b)%lev2 == 1 )
        if ( nrow(b) == 0 ) cycle
        allocate ( rows(b)%v(nrow(b)) )
        call field_block_index_params ( b, boff, pi, pj )
        n = domain%blk(b)%dim; e = 0
        do k = 1, n(3); do j = 1, n(2); do i = 1, n(1)
          if ( mrb(b)%lev2(i,j,k) /= 1 ) cycle
          e = e + 1
          rows(b)%v(e) = boff + (i+gc-1) + (j+gc-1)*pi + (k+gc-1)*pi*pj + 1
        end do; end do; end do
        nh = nh + nrow(b)
      end do
      mrh(m)%n = nh
      allocate ( mrh(m)%c(max(nh,1)), mrh(m)%ws(max(nh,1), nprim) )
      mrh(m)%c = 1; mrh(m)%ws = 0.0_R8
      nh = 0
      do b = 1, domain % nb
        if ( nrow(b) == 0 ) cycle
        mrh(m)%c(nh+1:nh+nrow(b)) = rows(b)%v(1:nrow(b))
        nh = nh + nrow(b)
        deallocate ( rows(b)%v )
      end do
      !$acc enter data copyin(mrh(m)%c, mrh(m)%ws)
    end do
    deallocate ( rows, nrow )
    mrh(L)%n = 0
  end subroutine mr_build_halo

  !> The halo cells each list level reads (Lib_Multirate_Base mr_hn_type), with mr-ghost-near: the cells of the halo of
  !> every coarser level m in the rows the stage of level l reads -- the boxes of l grown by gc (thermo cache, face stencils,
  !> boundary records, SST source) and the interior cells the ghost fill of its records reads (Ghost_Extrapolate: the
  !> record's cell and the next two along the normal; Ghost_Connection_list: the donor's gc cells along its normal and its
  !> four transverse neighbours, which Ghost_Connection_pairs_B reads too). The other halo cells are interpolated by the
  !> stages that read them; the saves and the restore of the predictor (MR_Halo_Save, MR_Halo_Interp at 1) keep the whole
  !> halo. Self pairs (their own launch over the whole pair): every halo cell.
  subroutine mr_build_halo_near ( domain, L )
    use MOSE_Types_m
    use MOSE_Global_m,     only: gc
    use MOSE_Parameters_m, only: guide
    use MOSE_Mod_MPI,      only: is_local_block, mpi_is_root
    use MOSE_Field_m,      only: ncell_total, field_block_index_params
    use MOSE_Mod_BC_Q2D,   only: q2d_n, q2d_idx, q2d_blk
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: L
    integer :: l_, m, b, ib, i, j, k, e, d, q, c, idx, nh, boff, pi, pj, Fm
    integer :: n(3), lo(3), hi(3), x(3), nq(3,4)
    logical, allocatable :: rd(:)
    if ( allocated(mrhn) ) then
      do l_ = lbound(mrhn,2), ubound(mrhn,2)
        do m = lbound(mrhn,1), ubound(mrhn,1)
          if ( .not. allocated(mrhn(m,l_)%c) ) cycle
          !$acc exit data delete(mrhn(m,l_)%c, mrhn(m,l_)%pos)
          deallocate ( mrhn(m,l_)%c, mrhn(m,l_)%pos )
        end do
      end do
      deallocate ( mrhn )
    end if
    if ( .not. obj_mr%ghost_near ) return
    allocate ( mrhn(0:L, 0:L) )
    allocate ( rd(ncell_total) )
    do l_ = max(obj_mr%listlev, 1), L
      rd = ( mrgl(l_)%nself > 0 )
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        if ( mrb(b)%nbox(l_) <= 0 ) cycle
        n = domain%blk(b)%dim
        call field_block_index_params ( b, boff, pi, pj )
        do ib = 1, mrb(b)%nbox(l_)
          lo = (/ mrb(b)%box(1,ib,l_), mrb(b)%box(3,ib,l_), mrb(b)%box(5,ib,l_) /)
          hi = (/ mrb(b)%box(2,ib,l_), mrb(b)%box(4,ib,l_), mrb(b)%box(6,ib,l_) /)
          lo = max( lo - gc, 1 - gc ); hi = min( hi + gc, n + gc )
          do k = lo(3), hi(3); do j = lo(2), hi(2); do i = lo(1), hi(1)
            rd( boff + (i+gc-1) + (j+gc-1)*pi + (k+gc-1)*pi*pj + 1 ) = .true.
          end do; end do; end do
        end do
      end do
      do e = 1, mrgl(l_)%np                      ! physical records: the cell and two more along the normal
        idx = mrgl(l_)%pr(e); b = mrgl(l_)%pb(e); Fm = domain%bc_bf(idx)
        n = domain%blk(b)%dim
        call field_block_index_params ( b, boff, pi, pj )
        do d = 0, 2
          x = (/ domain%bc_bi(idx), domain%bc_bj(idx), domain%bc_bk(idx) /) + d*guide(Fm,1:3)
          if ( any(x < 1) .or. any(x > n) ) exit
          rd( boff + (x(1)+gc-1) + (x(2)+gc-1)*pi + (x(3)+gc-1)*pi*pj + 1 ) = .true.
        end do
      end do
      do e = 1, mrgl(l_)%nc + mrgl(l_)%npb       ! connection records: the donor cells, then the transverse neighbours
        if ( e <= mrgl(l_)%nc ) then
          c = mrgl(l_)%cr(e); b = mrgl(l_)%cs(e)
        else
          c = mrgl(l_)%pbr(e-mrgl(l_)%nc); b = mrgl(l_)%pbs(e-mrgl(l_)%nc)
        end if
        if (.not. is_local_block(b)) cycle
        n = domain%blk(b)%dim
        call field_block_index_params ( b, boff, pi, pj )
        if ( e <= mrgl(l_)%nc ) then
          do d = 0, gc - 1
            x = (/ domain%conn_is(c), domain%conn_js(c), domain%conn_ks(c) /) + d*guide(domain%conn_fs(c),1:3)
            if ( any(x < 1) .or. any(x > n) ) exit
            rd( boff + (x(1)+gc-1) + (x(2)+gc-1)*pi + (x(3)+gc-1)*pi*pj + 1 ) = .true.
          end do
        end if
        call mr_conn_tnb ( domain, c, nq )
        do q = 1, 4
          if ( any(nq(:,q) < 1-gc) .or. any(nq(:,q) > n+gc) ) cycle
          rd( boff + (nq(1,q)+gc-1) + (nq(2,q)+gc-1)*pi + (nq(3,q)+gc-1)*pi*pj + 1 ) = .true.
        end do
      end do
      do e = 1, max(mrgl(l_)%nq, 0)              ! 410 slots: the boundary cell (Ghost_Q2D_Layers)
        idx = q2d_idx(mrgl(l_)%qk(e)); b = q2d_blk(mrgl(l_)%qk(e))
        call field_block_index_params ( b, boff, pi, pj )
        rd( boff + (domain%bc_bi(idx)+gc-1) + (domain%bc_bj(idx)+gc-1)*pi + (domain%bc_bk(idx)+gc-1)*pi*pj + 1 ) = .true.
      end do
      if ( mrgl(l_)%nq < 0 ) rd = .true.          ! every 410 slot filled: no selection (their cells are not listed here)
      do m = 0, l_ - 1
        nh = 0
        do e = 1, mrh(m)%n
          if ( rd(mrh(m)%c(e)) ) nh = nh + 1
        end do
        mrhn(m,l_)%n = nh
        allocate ( mrhn(m,l_)%c(max(nh,1)), mrhn(m,l_)%pos(max(nh,1)) )
        mrhn(m,l_)%c = 1; mrhn(m,l_)%pos = 1
        nh = 0
        do e = 1, mrh(m)%n
          if ( .not. rd(mrh(m)%c(e)) ) cycle
          nh = nh + 1
          mrhn(m,l_)%c(nh) = mrh(m)%c(e); mrhn(m,l_)%pos(nh) = e
        end do
        !$acc enter data copyin(mrhn(m,l_)%c, mrhn(m,l_)%pos)
      end do
      if ( mpi_is_root .and. obj_mr%nfull == 1 ) write(*,'(A,I0,A,9(1X,I0))') ' [MR]   halo cells read by level ', l_, &
        ' (of the halos of the coarser levels):', ( mrhn(m,l_)%n, m = 0, l_ - 1 )
    end do
    deallocate ( rd )
  end subroutine mr_build_halo_near

  !> lev2 = 1 on the level-m cells that have a finer cell in their 5x5x5 neighbourhood inside the block, else 0.
  subroutine mr_halo_mark_blk ( lev, lev2, n, m )
    implicit none
    integer, intent(in)    :: n(3), m, lev(n(1),n(2),n(3))
    integer, intent(inout) :: lev2(n(1),n(2),n(3))
    integer :: i, j, k, n1, n2, n3, ii, jj, kk, f
    n1 = n(1); n2 = n(2); n3 = n(3)
    !$acc parallel loop collapse(3) gang vector present(lev, lev2) private(f, ii, jj, kk)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      f = 0
      if ( lev(i,j,k) == m ) then
        do kk = max(k-2,1), min(k+2,n3)
        do jj = max(j-2,1), min(j+2,n2)
        do ii = max(i-2,1), min(i+2,n1)
          if ( lev(ii,jj,kk) > m ) f = 1
        end do
        end do
        end do
      end if
      lev2(i,j,k) = f
    end do
    end do
    end do
  end subroutine mr_halo_mark_blk

end module MOSE_Mod_Multirate_Partition

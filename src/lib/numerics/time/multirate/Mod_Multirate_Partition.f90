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
    real(R8) :: Hreq, Htry, hcap, tmp, sump, hist(0:MR_LMAX_HARD), cnt(2), smax

    if ( .not. setup_done ) then
      call MR_Setup ( domain, config )
      setup_done = .true.
    end if
    obj_mr%dtmin = domain % dtglobal
    Hreq = obj_mr%ratio * obj_mr%dtmin

    ! light step: frozen levels, the cap from the new limits
    if ( obj_mr%have_part .and. obj_mr%nsince < obj_mr%repart ) then
      call mr_store_dtcap ( domain )
      hcap = mr_cap ( domain )
      Htry = min( Hreq, obj_mr%Hbuilt )
      if ( hcap >= obj_mr%repart_hcap * Htry ) then
        obj_mr%nsince = obj_mr%nsince + 1; obj_mr%nlight = obj_mr%nlight + 1
        obj_mr%Hreq = Hreq; obj_mr%Hcap = hcap
        obj_mr%H = min( Hreq, hcap )
        if ( obj_mr%drive ) domain % dtglobal = obj_mr%H
        if ( mpi_is_root .and. mod(domain%iter, max(obj_mr%nprint,1)) == 0 ) &
          write(*,'(A,I0,A,ES10.3,A,F7.3,A,F6.2,A,I0)') ' [MR] iter ', domain%iter, '  light  dt_min ', obj_mr%dtmin, &
            '  H_cap/H_req ', hcap/Hreq, '  R_eff ', obj_mr%H/obj_mr%dtmin, '  since full ', obj_mr%nsince
        return
      end if
    end if

    ! full partition
    obj_mr%nsince = 0; obj_mr%nfull = obj_mr%nfull + 1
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
    call mr_build_boxes ( domain, L )
    if ( obj_mr%drive ) call mr_build_iface ( domain )
    if ( obj_mr%drive ) call mr_build_halo ( domain, L )

    obj_mr%Hreq = Hreq; obj_mr%Hcap = hcap
    obj_mr%H = min( Htry, hcap ); obj_mr%Hbuilt = obj_mr%H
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
  !> emptiest slab (signature bisection) while that removes enough empty volume, at most MR_NBOX_MAX boxes. The stage
  !> kernels of a level sweep its boxes; the cells of other levels inside a box are skipped by the predicate on dtlocal.
  subroutine mr_build_boxes ( domain, L )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block, mpi_is_root, mpi_allreduce_sum_r8_array
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in) :: L
    integer  :: b, l_, ib
    real(R8) :: vol(0:MR_LMAX_HARD), cells(0:MR_LMAX_HARD), buf(2*(MR_LMAX_HARD+1))
    vol = 0.0_R8; cells = 0.0_R8
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      mrb(b)%nbox = 0
      do l_ = 0, L
        call mr_boxes_level ( mrb(b)%lev, domain%blk(b)%dim, l_, mrb(b)%nbox(l_), mrb(b)%box(:,:,l_) )
        cells(l_) = cells(l_) + real(count(mrb(b)%lev == l_), R8)
        do ib = 1, mrb(b)%nbox(l_)
          vol(l_) = vol(l_) + real( (mrb(b)%box(2,ib,l_)-mrb(b)%box(1,ib,l_)+1) * (mrb(b)%box(4,ib,l_)-mrb(b)%box(3,ib,l_)+1) &
                                  * (mrb(b)%box(6,ib,l_)-mrb(b)%box(5,ib,l_)+1), R8 )
        end do
      end do
    end do
    buf(1:MR_LMAX_HARD+1) = vol; buf(MR_LMAX_HARD+2:) = cells
    call mpi_allreduce_sum_r8_array ( buf, 2*(MR_LMAX_HARD+1) )
    if ( mpi_is_root .and. obj_mr%nfull == 1 ) then
      write(*,'(A)',advance='no') ' [MR]   box sweep / level cells:'
      do l_ = 0, L
        write(*,'(A,I0,A,F7.3)',advance='no') '  L', l_, ' ', buf(l_+1) / max(buf(MR_LMAX_HARD+2+l_), 1.0_R8)
      end do
      write(*,'(A)') ''
    end if
  end subroutine mr_build_boxes

  subroutine mr_boxes_level ( lev, n, l, nbox, box )
    implicit none
    integer, intent(in)  :: n(3), lev(n(1),n(2),n(3)), l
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
      if ( ncand >= MR_NBOX_MAX ) exit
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

!> Multirate time integration: the state shared by the partition (Mod_Multirate_Partition), the driver (Mod_Multirate) and
!> the stage kernels. A cell of level l takes 2**l Heun sub-steps of h_l = DT / 2**l per macro step DT; the levels come from
!> each cell's own explicit limit (Compute_dt). The scheme is the one of branch multirate of DIMA-THRUST/MOSE (88de097,
!> doc/archive/MULTIRATE_PLAN.md sec. 1-3): the recursion of the levels, the coarse halo interpolated in time, the flux
!> telescoping at the level interfaces inside a block, levels equal across the block connections. This version keeps the
!> scheme and drops the launch machinery of that branch: the stage kernels run on boxes of the stage's level.
!>
!>   [MOSE-scheme] multirate      = f | t | census   (census: the levels are built and printed, the step stays explicit)
!>                 mr-ratio       = 16    macro step / smallest cell step, a power of 2
!>                 mr-safety      = 2     a cell's sub-step is at most its own limit / mr-safety
!>                 mr-wall-safety = 0     margin of the cells within mr-wall-rows of a viscous wall (0: mr-safety)
!>                 mr-wall-rows   = 10
!>                 mr-lmax        = -1    finest level (-1: from mr-ratio and the margins)
!>                 mr-repart      = 20    the levels are rebuilt at least every mr-repart macro steps,
!>                 mr-repart-hcap = 0.8   or when the cap of the frozen levels falls below this share of the requested step
!>                 mr-print       = 200   interval (macro steps) of the [MR] census line
module MOSE_Lib_Multirate_Base
  use iso_fortran_env, only: R8 => real64
  implicit none
  private

  integer, parameter, public :: MR_LMAX_HARD = 8   !< the finest level the arrays hold
  integer, parameter, public :: MR_NBOX_MAX  = 8   !< boxes per (block, level)

  type, public :: mr_type
    ! keys
    logical  :: active = .false.          !< multirate = t or census: the partition runs in Compute_dt
    logical  :: drive  = .false.          !< multirate = t: the levels integrate
    real(R8) :: ratio  = 16.0_R8
    real(R8) :: sigma  = 2.0_R8
    real(R8) :: sigma_wall = 0.0_R8
    integer  :: wall_rows = 10
    integer  :: lmax = -1
    integer  :: repart = 20
    real(R8) :: repart_hcap = 0.8_R8
    integer  :: nprint = 200
    ! partition
    integer  :: L = 0                     !< finest level of the ladder
    real(R8) :: dtmin = 0.0_R8, Hreq = 0.0_R8, Hcap = 0.0_R8, H = 0.0_R8, Hbuilt = 0.0_R8, Cp = 1.0_R8, Cp_raw = 1.0_R8
    real(R8) :: hist(0:MR_LMAX_HARD) = 0.0_R8
    logical  :: have_part = .false.
    integer  :: nsince = 0, nlight = 0, nfull = 0, npass = 0
    integer  :: nrounds = 0, nseam = 0, nviol = 0, nwallc = 0
    integer  :: nifc = 0                  !< interface faces of this rank (telescoping slots)
    ! stage
    logical  :: in_stage = .false.        !< inside a stage of the ladder: the kernels take the boxes of level lcur
    integer  :: lcur = 0, irkcur = 1
    real(R8) :: tau_lev(0:MR_LMAX_HARD) = 0.0_R8   !< start (from the macro step start) of the current step of each level
    real(R8) :: h_lev(0:MR_LMAX_HARD) = 0.0_R8     !< its length
    ! census of the stages
    real(R8) :: tlev(0:MR_LMAX_HARD) = 0.0_R8
    integer  :: nlev(0:MR_LMAX_HARD) = 0
  contains
    procedure, pass(self) :: ini_setup => mr_read_ini
  end type mr_type

  type(mr_type), public :: obj_mr

  !> The interface faces of one direction of a block: face index in that direction's fhat/dfhat, coarse level, slot in gacc.
  type, public :: mr_ifl_type
    integer :: n = 0
    integer, allocatable :: f(:), lc(:), s(:)
  end type mr_ifl_type

  !> Per local block: the level of every cell, the scratch of the rules, the margin class (1 = wall row), the cell limit
  !> of the last Compute_dt, the boxes of each level and the interface faces.
  type, public :: mr_blk_type
    integer,  allocatable :: lev(:,:,:), lev2(:,:,:), cls(:,:,:)
    real(R8), allocatable :: dtcap(:,:,:)
    integer :: nbox(0:MR_LMAX_HARD) = 0
    integer :: box(6, MR_NBOX_MAX, 0:MR_LMAX_HARD) = 0      !< (ilo, ihi, jlo, jhi, klo, khi)
    type(mr_ifl_type) :: ifl(3)
  end type mr_blk_type
  type(mr_blk_type), allocatable, public :: mrb(:)

  !> The halo of level m: the level-m cells within two cells (any direction) of a finer cell of their block, as flat rows of
  !> P_flat, and the stash of their stage-1 predictor while the finer levels run.
  type, public :: mr_halo_type
    integer :: n = 0
    integer,  allocatable :: c(:)
    real(R8), allocatable :: ws(:,:)
  end type mr_halo_type
  type(mr_halo_type), allocatable, public :: mrh(:)   ! (0:L)

  real(R8), allocatable, public :: gacc(:,:), gsave(:,:)   ! (nifc, nprim): the telescoping accumulators

  public :: mr_stage_on, mr_block_active, mr_nbox, mr_get_box, mr_dt_sel
  public :: MR_Iface_Update

contains


  subroutine mr_read_ini ( self, fini )
    use Finer, only: file_ini
    use MOSE_Parameters_m, only: codename
    implicit none
    class(mr_type) :: self
    type(file_ini) :: fini
    character(len=32) :: v
    integer :: error, i
    v = 'f'
    call fini%get(section_name=trim(codename)//'-scheme', option_name='multirate', val=v, error=error)
    do i = 1, len_trim(v)
      if ( v(i:i) >= 'A' .and. v(i:i) <= 'Z' ) v(i:i) = achar( iachar(v(i:i)) + 32 )
    end do
    select case ( trim(adjustl(v)) )
      case ('f', 'false', '.false.', 'no'); self%active = .false.; self%drive = .false.
      case ('t', 'true', '.true.', 'yes');  self%active = .true.;  self%drive = .true.
      case ('census');                      self%active = .true.;  self%drive = .false.
      case default
        write(*,'(3A)') ' [MR] ERROR: [MOSE-scheme] multirate = ', trim(v), ': t, f or census'
        error stop 'invalid multirate value (see the [MR] ERROR line)'
    end select
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-ratio', val=self%ratio, error=error)
    if (error /= 0) self%ratio = 16.0_R8
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-safety', val=self%sigma, error=error)
    if (error /= 0) self%sigma = 2.0_R8
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-wall-safety', val=self%sigma_wall, error=error)
    if (error /= 0) self%sigma_wall = 0.0_R8
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-wall-rows', val=self%wall_rows, error=error)
    if (error /= 0) self%wall_rows = 10
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-lmax', val=self%lmax, error=error)
    if (error /= 0) self%lmax = -1
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-repart', val=self%repart, error=error)
    if (error /= 0) self%repart = 20
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-repart-hcap', val=self%repart_hcap, error=error)
    if (error /= 0) self%repart_hcap = 0.8_R8
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-print', val=self%nprint, error=error)
    if (error /= 0) self%nprint = 200
    if ( .not. self%active ) return
    if ( self%ratio < 1.0_R8 .or. abs(log(self%ratio)/log(2.0_R8) - nint(log(self%ratio)/log(2.0_R8))) > 1.0e-9_R8 ) &
      error stop '[MOSE-scheme] mr-ratio must be a power of 2 (1, 2, 4, ...)'
    if ( self%sigma < 1.0_R8 ) error stop '[MOSE-scheme] mr-safety must be >= 1'
    if ( self%sigma_wall /= 0.0_R8 .and. self%sigma_wall < self%sigma ) &
      error stop '[MOSE-scheme] mr-wall-safety must be 0 (off) or >= mr-safety'
    if ( self%wall_rows < 1 ) self%wall_rows = 1
    if ( self%repart < 1 ) self%repart = 1
    if ( self%lmax > MR_LMAX_HARD ) error stop '[MOSE-scheme] mr-lmax: at most 8'
  end subroutine mr_read_ini


  !> True inside a stage of the ladder: the stage kernels then work on the boxes of level obj_mr%lcur.
  logical function mr_stage_on ()
    mr_stage_on = obj_mr%drive .and. obj_mr%in_stage
  end function mr_stage_on

  !> Block b holds cells of the stage's level (always true outside a stage).
  logical function mr_block_active ( b )
    integer, intent(in) :: b
    mr_block_active = .true.
    if ( mr_stage_on() ) mr_block_active = mrb(b)%nbox(obj_mr%lcur) > 0
  end function mr_block_active

  !> The number of cell boxes of block b at this stage (1, the whole block, outside a stage).
  integer function mr_nbox ( b )
    integer, intent(in) :: b
    mr_nbox = 1
    if ( mr_stage_on() ) mr_nbox = mrb(b)%nbox(obj_mr%lcur)
  end function mr_nbox

  !> Box ib of block b at this stage: cells lo(d) .. hi(d); the whole block outside a stage.
  subroutine mr_get_box ( b, ib, n, lo, hi )
    integer, intent(in)  :: b, ib, n(3)
    integer, intent(out) :: lo(3), hi(3)
    if ( mr_stage_on() ) then
      lo(1) = mrb(b)%box(1,ib,obj_mr%lcur); hi(1) = mrb(b)%box(2,ib,obj_mr%lcur)
      lo(2) = mrb(b)%box(3,ib,obj_mr%lcur); hi(2) = mrb(b)%box(4,ib,obj_mr%lcur)
      lo(3) = mrb(b)%box(5,ib,obj_mr%lcur); hi(3) = mrb(b)%box(6,ib,obj_mr%lcur)
    else
      lo = 1; hi = n
    end if
  end subroutine mr_get_box

  !> The level predicate of the cell kernels: inside a stage of level l the sub-step of that level, DT / 2**l (exactly the
  !> dtlocal MR_Set_Local_dt gives its cells: the same expression), else -1 (every cell).
  real(R8) function mr_dt_sel ()
    mr_dt_sel = -1.0_R8
    if ( mr_stage_on() ) mr_dt_sel = obj_mr%h_lev(obj_mr%lcur)
  end function mr_dt_sel


  !> The flux telescoping of block b (plan sec. 3.2), between the face kernels and pass 2 of a stage of level lcur, on the
  !> interface faces of the block (|level difference| = 1). With g = fhat - dfhat, the net flux pass 2 gives the two cells:
  !>   coarse stage 1 : gsave = g                    (the coarse cell uses its own flux at the start of its step)
  !>   fine stages    : gacc += g / 4                (4 = 2 sub-steps x 2 stages of the fine side per coarse step)
  !>   coarse stage 2 : fhat = 2 gacc - gsave, dfhat = 0, then gacc = gsave = 0
  !> so over its step the coarse cell receives exactly the impulse the fine cells took through the face.
  subroutine MR_Iface_Update ( b, fh1, fh2, fh3, dfh1, dfh2, dfh3, nfmax, visc )
    use MOSE_Global_m, only: nprim
    implicit none
    integer,  intent(in)    :: b, nfmax
    logical,  intent(in)    :: visc
    real(R8), intent(inout) :: fh1(nfmax, nprim), fh2(nfmax, nprim), fh3(nfmax, nprim)
    real(R8), intent(inout) :: dfh1(nfmax, nprim), dfh2(nfmax, nprim), dfh3(nfmax, nprim)
    if ( .not. mr_stage_on() ) return
    if ( obj_mr%L == 0 ) return
    if ( mrb(b)%ifl(1)%n > 0 ) call mr_iface_dir ( fh1, dfh1, nfmax, mrb(b)%ifl(1)%f, mrb(b)%ifl(1)%lc, mrb(b)%ifl(1)%s, &
                                                   mrb(b)%ifl(1)%n, obj_mr%lcur, obj_mr%irkcur, visc )
    if ( mrb(b)%ifl(2)%n > 0 ) call mr_iface_dir ( fh2, dfh2, nfmax, mrb(b)%ifl(2)%f, mrb(b)%ifl(2)%lc, mrb(b)%ifl(2)%s, &
                                                   mrb(b)%ifl(2)%n, obj_mr%lcur, obj_mr%irkcur, visc )
    if ( mrb(b)%ifl(3)%n > 0 ) call mr_iface_dir ( fh3, dfh3, nfmax, mrb(b)%ifl(3)%f, mrb(b)%ifl(3)%lc, mrb(b)%ifl(3)%s, &
                                                   mrb(b)%ifl(3)%n, obj_mr%lcur, obj_mr%irkcur, visc )
  end subroutine MR_Iface_Update

  subroutine mr_iface_dir ( fh, dfh, nfmax, f, lc, sl, n, lmin, irk, visc )
    use MOSE_Global_m, only: nprim
    implicit none
    integer,  intent(in)    :: nfmax, n, lmin, irk, f(n), lc(n), sl(n)
    logical,  intent(in)    :: visc
    real(R8), intent(inout) :: fh(nfmax, nprim), dfh(nfmax, nprim)
    integer  :: e, v, ff, ss
    real(R8) :: g
    !$acc parallel loop collapse(2) gang vector present(fh, dfh, f, lc, sl, gacc, gsave) private(g, ff, ss)
    do v = 1, nprim
      do e = 1, n
        ff = f(e); ss = sl(e)
        if ( visc ) then
          g = fh(ff, v) - dfh(ff, v)
        else
          g = fh(ff, v)
        end if
        if ( lmin == lc(e) ) then
          if ( irk == 1 ) then
            gsave(ss, v) = g
          else
            fh(ff, v) = 2.0_R8*gacc(ss, v) - gsave(ss, v)
            if ( visc ) dfh(ff, v) = 0.0_R8
            gacc(ss, v) = 0.0_R8; gsave(ss, v) = 0.0_R8
          end if
        else if ( lmin == lc(e) + 1 ) then
          gacc(ss, v) = gacc(ss, v) + 0.25_R8*g
        end if
      end do
    end do
  end subroutine mr_iface_dir

end module MOSE_Lib_Multirate_Base

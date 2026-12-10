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
!>                 mr-profile     = f     t: the wall of every call of the stages, per level (a device wait after each call)
!>                 mr-boxes       = 8     at most this many cell boxes per block and level (up to MR_NBOX_MAX)
!>                 mr-list-level  = -1    the levels >= this one run their flux phase on lists concatenated over the blocks
!>                                        (one launch per kernel and level; -1: every level on the boxes)
!>                 mr-list-records-level = 0  the levels >= this one (and >= mr-list-level) fill the ghosts, the boundary fluxes
!>                                        and the wall ghosts on the record lists (the coarser list-less levels keep their
!>                                        faces and cells on the boxes; -1: as mr-list-level)
!>                 mr-ghost-near  = t     a list level fills only the ghosts, and interpolates only the coarser halo cells, its
!>                                        stage reads (f: every ghost of its blocks, every coarser halo)
module MOSE_Lib_Multirate_Base
  use iso_fortran_env, only: R8 => real64
  implicit none
  private

  integer, parameter, public :: MR_LMAX_HARD = 8   !< the finest level the arrays hold
  integer, parameter, public :: MR_NBOX_MAX  = 64  !< boxes per (block, level) the arrays hold (mr-boxes: the ones used)
  integer, parameter, public :: MR_NCALL     = 8   !< the calls of a stage timed by mr-profile (Mod_Multirate MR_Stage)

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
    logical  :: profile = .false.
    integer  :: nboxmax = 8
    integer  :: listlev = -1
    integer  :: reclev = 0
    logical  :: ghost_near = .true.
    ! partition
    integer  :: L = 0                     !< finest level of the ladder
    real(R8) :: dtmin = 0.0_R8, Hreq = 0.0_R8, Hcap = 0.0_R8, H = 0.0_R8, Hbuilt = 0.0_R8, Cp = 1.0_R8, Cp_raw = 1.0_R8
    real(R8) :: Hreqb = 1.0_R8           !< the requested step at the last full partition (Hbuilt is the step it gave)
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
    real(R8) :: tcall(MR_NCALL, 0:MR_LMAX_HARD) = 0.0_R8   !< mr-profile: the wall of each call of the stages, per level
    real(R8) :: tmacro = 0.0_R8, tpart = 0.0_R8, tfull = 0.0_R8   !< the wall of the macro steps, of the partition (all, full)
    real(R8) :: tgh(8, 0:MR_LMAX_HARD) = 0.0_R8   !< mr-profile: the ghost fill of the stages by part (Fill_Ghost_Cell_local; 8 = stages with 410 faces)
    real(R8) :: tit(3) = 0.0_R8                    !< mr-profile: Compute_dt (partition included), the rest of the step, between steps
    real(R8) :: tpb(9) = 0.0_R8                    !< mr-profile: the full partitions by part (Mod_Multirate_Partition MR_Partition)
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
  !> of the last Compute_dt, the boxes of each level, the interface faces, and the boundary records of each level by
  !> launch of BC_Fluxes_blk (Mod_BC bc_launch_ranges): bcl(bco(g,l)+1 : bco(g,l)+bcn(g,l)) on the device.
  type, public :: mr_blk_type
    integer,  allocatable :: lev(:,:,:), lev2(:,:,:), cls(:,:,:)
    real(R8), allocatable :: dtcap(:,:,:)
    integer :: nbox(0:MR_LMAX_HARD) = 0
    integer :: box(6, MR_NBOX_MAX, 0:MR_LMAX_HARD) = 0      !< (ilo, ihi, jlo, jhi, klo, khi)
    type(mr_ifl_type) :: ifl(3)
    integer, allocatable :: bcl(:)
    integer :: bcn(6, 0:MR_LMAX_HARD) = 0, bco(6, 0:MR_LMAX_HARD) = 0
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
  !> ... and, per list level l and coarser level m < l (mr-ghost-near), the cells of the halo of m in the rows the stage
  !> of l reads (Mod_Multirate_Partition mr_build_halo_near), with their position in the halo list of m (its ws row).
  type, public :: mr_hn_type
    integer :: n = 0
    integer, allocatable :: c(:), pos(:)
  end type mr_hn_type
  type(mr_hn_type), allocatable, public :: mrhn(:,:)   ! (0:L, 0:L) = (m, l)

  !> List path (mr-list-level): the interior faces of direction d of the cells of one level, concatenated over the local
  !> blocks (each face once), with what the face kernels read from the block arrays gathered by list position: the
  !> flat index c of the face's left cell (the c0 of the convective, the c1 of the diffusive kernel), the flat strides
  !> along the face normal (sa) and the two other axes in the order of the diffusive stencil (sb, sc), the widths
  !> dl(d, -1..2) of the convective stencil, the face metric fm(1:4), the cell metrics M of the two cells and their wall
  !> distances yn; the face buffers fh, dfh, tf (the twins of fhat, dfhat, tface by list position); the interface faces of
  !> the level in the list (position, coarse level, slot), the records MR_Iface_Update works on.
  type, public :: mr_fl_type
    integer :: n = 0, ni = 0
    integer,  allocatable :: c(:), sa(:), sb(:), sc(:)
    real(R8), allocatable :: dl(:,:), fm(:,:), mm(:,:,:,:), yn(:,:)   ! (4,n), (4,n), (3,3,2,n), (2,n)
    real(R8), allocatable :: fh(:,:), dfh(:,:), tf(:,:)               ! (n,nprim), (n,nprim), (n,5[+nsc])
    integer,  allocatable :: if_(:), ilc(:), isl(:)
  end type mr_fl_type
  !> ... and the cells of one level, concatenated over the local blocks: flat index, and the positions of their six faces
  !> in the face lists in the order of pass 2 (i+, i-, j+, j-, k+, k-; 0 = a boundary face, no interior flux); for the
  !> cell kernels (Newstate, SST) the block-local indices ijk, the block's flat offset bo and row lengths pp (pi, pj),
  !> and the block arrays they read at the cell, gathered: volume, metric, wall distance.
  type, public :: mr_cl_type
    integer :: n = 0
    integer,  allocatable :: c(:), pf(:,:), ijk(:,:), bo(:), pp(:,:)
    real(R8), allocatable :: vol(:), met(:,:,:), wd(:)
  end type mr_cl_type
  type(mr_fl_type), allocatable, public :: mrfl(:,:)   ! (3, 0:MR_LMAX_HARD)
  !> ... and the ghost fill of a list level (Lib_Extrapolation Fill_Ghost_Cell_local): the physical boundary records of the
  !> blocks with cells of the level (record, block, the face normal the symmetry / mirror ghosts read), the connection
  !> records of the pairs into those blocks from another block (record, receiving block, donor block), and the pairs of a
  !> block with itself, which keep their own launch. mr-ghost-near: only the records that write a ghost the stage reads (in
  !> the boxes of the level grown by gc, or a donor ghost the transverse gather of a level record reads), and the gather of
  !> the connection records whose cell is of the level (pbr/pbs: record, donor block); otherwise pbr/pbs = cr/cs.
  type, public :: mr_gl_type
    integer :: np = 0, nc = 0, nself = 0, npb = 0, nq = -1
    integer,  allocatable :: pr(:), pb(:), cr(:), cm(:), cs(:), sp(:), pbr(:), pbs(:)
    integer,  allocatable :: qk(:)   ! mr-ghost-near: the 410 slots (Mod_BC_Q2D) whose ghosts the stage reads (nq = -1: all)
    real(R8), allocatable :: pn(:,:), pyn(:)          ! + the wall distance of the record's cell (Extrapolate_Wall)
  end type mr_gl_type
  type(mr_gl_type), allocatable, public :: mrgl(:)     ! (0:MR_LMAX_HARD)
  !> ... and the boundary fluxes of a list level (Mod_BC BC_Fluxes_list): per block face f = 1..6 the records whose interior
  !> cell is of the level, concatenated over the local blocks (record, block), with the values the per-block record body
  !> (bc_record_body.inc) takes from the block arrays gathered by position: normal and area (gn), the half widths and the
  !> four reconstruction widths (gdl: Bound_Dl, Int_Dl, dlc4), the cell metrics of the record and ghost cells (gm), their
  !> wall distances and beta (gy: ynrec, yngho, beta).
  type, public :: mr_bl_type
    integer :: n = 0
    integer,  allocatable :: rec(:), rb(:)
    real(R8), allocatable :: gn(:,:), gdl(:,:), gm(:,:,:,:), gy(:,:)   ! (4,n), (6,n), (3,3,2,n), (3,n)
  end type mr_bl_type
  type(mr_bl_type), allocatable, public :: mrbl(:,:)   ! (6, 0:MR_LMAX_HARD)
  !> ... and the thermo cache of a list level (Mod_Thermo_Cache Refresh_Thermo_Cache): the cells the box refresh sweeps,
  !> each once, as flat rows -- ca: the boxes of the level grown by gc, ghosts included (rho/Rg/T); cb: their interior part
  !> (rho/Rg/T and the viscosity).
  type, public :: mr_tl_type
    integer :: na = 0, nb = 0
    integer, allocatable :: ca(:), cb(:)
  end type mr_tl_type
  type(mr_tl_type), allocatable, public :: mrtl(:)   ! (0:MR_LMAX_HARD)
  integer, allocatable, public :: mr_dn(:,:)            ! (3, nb): the block dimensions on the device (list kernels)
  type(mr_cl_type), allocatable, public :: mrcl(:)     ! (0:MR_LMAX_HARD)

  real(R8), allocatable, public :: gacc(:,:), gsave(:,:)   ! (nifc, nprim): the telescoping accumulators

  public :: mr_stage_on, mr_block_active, mr_nbox, mr_get_box, mr_dt_sel, mr_check_now, mr_list_on, mr_ptoc, mr_rec_on, &
            mr_rec_level
  public :: MR_Iface_Update, MR_Iface_Update_List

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
    v = 'f'
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-profile', val=v, error=error)
    select case ( trim(adjustl(v)) )
      case ('t', 'T', 'true', '.true.', 'yes'); self%profile = .true.
      case default;                             self%profile = .false.
    end select
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-boxes', val=self%nboxmax, error=error)
    if (error /= 0) self%nboxmax = 8
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-list-level', val=self%listlev, error=error)
    if (error /= 0) self%listlev = -1
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-list-records-level', val=self%reclev, error=error)
    if (error /= 0) self%reclev = 0
    v = 't'
    call fini%get(section_name=trim(codename)//'-scheme', option_name='mr-ghost-near', val=v, error=error)
    select case ( trim(adjustl(v)) )
      case ('f', 'F', 'false', '.false.', 'no'); self%ghost_near = .false.
      case default;                              self%ghost_near = .true.
    end select
    if ( .not. self%active ) return
    if ( self%ratio < 1.0_R8 .or. abs(log(self%ratio)/log(2.0_R8) - nint(log(self%ratio)/log(2.0_R8))) > 1.0e-9_R8 ) &
      error stop '[MOSE-scheme] mr-ratio must be a power of 2 (1, 2, 4, ...)'
    if ( self%sigma < 1.0_R8 ) error stop '[MOSE-scheme] mr-safety must be >= 1'
    if ( self%sigma_wall /= 0.0_R8 .and. self%sigma_wall < self%sigma ) &
      error stop '[MOSE-scheme] mr-wall-safety must be 0 (off) or >= mr-safety'
    if ( self%wall_rows < 1 ) self%wall_rows = 1
    if ( self%repart < 1 ) self%repart = 1
    if ( self%lmax > MR_LMAX_HARD ) error stop '[MOSE-scheme] mr-lmax: at most 8'
    if ( self%nboxmax < 1 .or. self%nboxmax > MR_NBOX_MAX ) error stop '[MOSE-scheme] mr-boxes: 1 to 64'
  end subroutine mr_read_ini


  !> mr-profile: t += the wall since the clock ct_ (after the device work queued so far), ct_ := now.
  subroutine mr_ptoc ( t, ct_ )
    real(R8),   intent(inout) :: t
    integer(8), intent(inout) :: ct_
    integer(8) :: c1_, cr_
    !$acc wait
    call system_clock ( c1_, cr_ )
    t = t + real(c1_ - ct_, R8) / real(cr_, R8)
    ct_ = c1_
  end subroutine mr_ptoc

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

  !> The flux phase of this stage runs on the lists of its level (mr-list-level, Mod_Fluxes Fluxes_List).
  logical function mr_list_on ()
    mr_list_on = .false.
    if ( mr_stage_on() .and. obj_mr%listlev >= 0 ) mr_list_on = ( obj_mr%lcur >= obj_mr%listlev )
  end function mr_list_on

  !> The first level whose ghost fill, boundary fluxes and wall ghosts run on the record lists (mr-list-records-level, at
  !> most mr-list-level; -1 without lists).
  integer function mr_rec_level ()
    mr_rec_level = -1
    if ( obj_mr%listlev < 0 ) return
    mr_rec_level = obj_mr%listlev
    if ( obj_mr%reclev >= 0 ) mr_rec_level = min( obj_mr%reclev, obj_mr%listlev )
  end function mr_rec_level

  !> The ghost fill, the boundary fluxes and the wall ghosts of this stage run on the record lists of its level.
  logical function mr_rec_on ()
    mr_rec_on = .false.
    if ( mr_stage_on() .and. obj_mr%listlev >= 0 ) mr_rec_on = ( obj_mr%lcur >= mr_rec_level() )
  end function mr_rec_on

  !> The state check follows this update: always outside a stage; inside, only after stage 2 of level 0, the last stage of
  !> the macro step (every level at its end).
  logical function mr_check_now ()
    mr_check_now = .true.
    if ( mr_stage_on() ) mr_check_now = ( obj_mr%lcur == 0 .and. obj_mr%irkcur == 2 )
  end function mr_check_now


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

  !> The flux telescoping of a stage of level lcur on its face lists (list path): the same records as MR_Iface_Update,
  !> addressed by their positions in the level's lists.
  subroutine MR_Iface_Update_List ( fl, visc )
    implicit none
    type(mr_fl_type), intent(inout) :: fl(3)
    logical, intent(in) :: visc
    integer :: d
    if ( .not. mr_stage_on() ) return
    if ( obj_mr%L == 0 ) return
    do d = 1, 3
      if ( fl(d)%ni > 0 ) call mr_iface_dir ( fl(d)%fh, fl(d)%dfh, fl(d)%n, fl(d)%if_, fl(d)%ilc, fl(d)%isl, fl(d)%ni, &
                                              obj_mr%lcur, obj_mr%irkcur, visc )
    end do
  end subroutine MR_Iface_Update_List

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

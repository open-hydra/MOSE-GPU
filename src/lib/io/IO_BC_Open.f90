!> MOSE_open (ATLAS) bc.txt dialect support.
!>
!> MOSE_GPU keeps its legacy integer BC ids (1 = connection, 4 = inflow/outflow,
!> 11 = extrapolation, ...) all the way down to the flat device arrays
!> (domain%bc_typ) and the device kernel dispatch. MOSE_open/ATLAS writes the
!> same boundary-face list with 3-digit ids and a different property-line layout.
!>
!> This module is the translation layer: it detects the dialect, skips the right
!> number of property lines during the consistency prescan, and reads an open
!> record straight into the legacy fields of MOSE_bc_type, rewriting bc%type to
!> the legacy id. Nothing downstream of Read_BCfile changes -- the solver, the
!> ghost fill and the device path never see a 3-digit id.
!>
!> Mappings that are NOT exactly representable in the legacy field set are
!> refused with an explicit message (never silently approximated).
module MOSE_IO_BC_Open
  use MOSE_Types_m
  use MOSE_Global_m
  use MOSE_IO_Wall, only: viscous_flag, coupling_flag
  use MOSE_Parameters_m, only: DIR_NORMAL

  implicit none
  private

  public :: BC_DIALECT_LEGACY, BC_DIALECT_OPEN
  public :: Detect_BC_Dialect
  public :: Skip_BC_Record
  public :: Read_BC_Record_Open
  public :: Open_BC_Begin, Open_Check_Manifolds

  integer, parameter :: BC_DIALECT_LEGACY = 0
  integer, parameter :: BC_DIALECT_OPEN   = 1

  !> Sentinel written into bc%pamb by the inlet translations. The legacy
  !> BC_Inflow_Outflow reads it as "pure inlet": when the local flow turns
  !> outward the face falls back to a reflective (symmetry) boundary, which is
  !> exactly what every MOSE_open BC_Inlet_* routine does (error = 1).
  real(R8), parameter :: PAMB_FORCE_INFLOW = -3.14d0
  !> The same for 405, which BC_Inflow_Outflow also sends to the supersonic closure at any Mach (MOSE_open
  !> BC_Inlet_Supersonic_Static); the legacy dispatch reaches it for Mach > 1 only.
  real(R8), parameter :: PAMB_FORCE_SUPERSONIC = -2.71d0

  !> Legacy mach-column encodings of the inflow modes (see BC_Subsonic_Inflow):
  !>   >= 0  : stagnation (p0, T0) inlet   -- open 401/402/407
  !>   -10   : mass flux g with TOTAL T    -- open 403
  !>   < 0, /= -10, /= -15 : mass flux g with STATIC T -- open 404
  real(R8), parameter :: MACH_STAGNATION = 0.0d0
  real(R8), parameter :: MACH_MASSFLUX_T0 = -10.0d0
  real(R8), parameter :: MACH_MASSFLUX_T  = -1.0d0
  !> 408 (MOSE_open BC_Inlet_un_T): the normal velocity un in bc%p0, the static T in bc%T0 (BC_Subsonic_Inflow, mass-flux
  !> branch, Un3 = rel_fac un + (1 - rel_fac) Un)
  real(R8), parameter :: MACH_VELOCITY_T  = -2.0d0

  !> The reading of the property lines as MOSE_open 1.0.0 (IO_BC.f90 of MOSE_open: Next_Line, BC_Line_Error, Need_R, Need_I,
  !> Empty_Field): each property line is read whole and its values from that line only, so that a short line, or a word for a
  !> number, stops the run at set-up with the line of the file, the record and the type (a list-directed read of the unit took
  !> the missing values from the next line: BCInput «short», segmentation fault); a value left empty (two commas) stops it
  !> with its name. EMPTY / IEMPTY: the value of a field before the read, left there by an empty field.
  real(R8), parameter :: EMPTY  = -huge(1.0_R8)
  integer,  parameter :: IEMPTY = -huge(1)
  integer,           save :: open_line = 0          !< the line of the file last read (records and property lines)
  character(len=64), save :: open_bc_name = 'bc.txt'
  !> The manifold records (501, the group form of MOSE_open 1.0.0) of the file being read: group id and role, for
  !> Open_Check_Manifolds
  integer, allocatable, save :: open_man(:,:)
  integer,              save :: open_nman = 0

contains

  !> Decide which dialect a bc file is written in by walking its records.
  !>
  !> Both dialects agree that a type-0 (degenerate/none) record carries no
  !> property line, so records can be walked safely until the first typed record
  !> is met -- that record decides, since the two id sets are disjoint.
  function Detect_BC_Dialect ( unitfile ) result ( dialect )
    implicit none
    integer, intent(in) :: unitfile
    integer             :: dialect
    ! Local
    integer :: di(5), ti, ios

    dialect = BC_DIALECT_LEGACY          ! empty file: harmless, the prescan will complain

    rewind(unitfile)
    ios = 0
    do while (ios == 0)
      read( unitfile,*,iostat=ios ) di(1), di(2), di(3), di(4), di(5), ti
      if (ios /= 0) exit
      select case (ti)
        case (0)
          cycle                          ! no property line in either dialect: keep looking
        case (100,101,102,103,104,200,201,300,301:309,400:410,420,501:506)
          dialect = BC_DIALECT_OPEN
          exit
        case (1,2,3,4,5,6,8,9,10,11,12,13,14,22,23,666,667,999,1000,1001)
          dialect = BC_DIALECT_LEGACY
          exit
        case default
          write(*,*) '  [ERROR] Unknown boundary condition type in bc file: ', ti
          error stop 'IO_BC: unknown BC type'
      end select
    end do

    rewind(unitfile)

  end function Detect_BC_Dialect


  !> Consistency-prescan helper: consume the property line(s) of one record.
  !> Mirrors the read loop below (and MOSE_open's Check_BC) exactly -- a wrong
  !> line count here desynchronises the boundary-face count against the IC.
  subroutine Skip_BC_Record ( unitfile, ti, dialect, ios )
    implicit none
    integer, intent(in)    :: unitfile, ti, dialect
    integer, intent(inout) :: ios
    ! Local
    integer :: nd(2), s

    if (dialect == BC_DIALECT_LEGACY) then
      select case (ti)
        case (1,4,5,6,8,9,10,12,13,14,22,1000,1001,999,667)
          read( unitfile,*,iostat=ios )
        case (666)
          ! Chimera: variable-length record -- ni(1)+ni(2) donor lines follow the
          ! ni line (one per donor, matching the reader and MOSE_open's prescan).
          read( unitfile,*,iostat=ios ) nd(1), nd(2)
          do s = 1, nd(1)+nd(2)
            read( unitfile,*,iostat=ios )
          end do
      end select
    else
      select case (ti)
        ! as the prescan of MOSE_open 1.0.0 (IO_BC.f90: 501-506 one property line, 102 and 104 variable length): the
        ! records 503-506 and 104 are refused by Read_BC_Record_Open, so the count must reach them first
        case (101,103,201,301:309,401:408,410,420,501:506)
          read( unitfile,*,iostat=ios )
        case (102,104)
          read( unitfile,*,iostat=ios ) nd(1), nd(2)
          do s = 1, nd(1)+nd(2)
            read( unitfile,*,iostat=ios )
          end do
        ! 0, 200, 300, 400, 409: no property line
      end select
    endif

  end subroutine Skip_BC_Record


  !> Read the property line(s) of one MOSE_open record into the legacy fields of
  !> bc, and rewrite bc%type to the legacy id. The record header (b,i,j,k,f,type)
  !> has already been read by the caller.
  subroutine Read_BC_Record_Open ( unitfile, bc, ios, irec )
    implicit none
    integer, intent(in)                 :: unitfile
    type(MOSE_bc_type), intent(inout)   :: bc
    integer, intent(inout)              :: ios
    integer, intent(in)                 :: irec      !< the record (its place in the file), for the messages
    ! Local
    integer            :: cc, s, ip
    integer            :: open_type
    real(R8)           :: k_rough, eps_wall, rho_grain, sf_geo, psub, psup
    real(R8)           :: man_r(5)
    integer            :: man_i(2)
    character(len=32)  :: alpha_tok, beta_tok
    character(len=256) :: p0file              ! (MOSE_open: llen) a name with directories longer than 32 characters
    character(len=256) :: q2d_line
    character(len=512) :: msg402
    character(len=:), allocatable :: pl

    open_type = bc % type
    bc % open_type = open_type
    open_line = open_line + 1          ! the record line, read by the caller
    pl = ''

    select case (open_type)

      ! ── 0 / 100: face with no boundary condition. No property line. ─────────
      ! ATLAS writes 100 on faces it deliberately leaves unassigned (typically
      ! the blanked faces of a chimera overlap, interleaved with the 102
      ! records); MOSE_open has no case for it either, so no flux is ever
      ! computed there. Legacy type 0 is the same "no flux" face, with a
      ! zero-gradient ghost instead of MOSE_open's extrapolated one.
      case (0, 100)
        bc % type = 0

      ! ── 101/201: block connection (201 = translational periodic connection) ──
      ! MOSE_open dispatches both exactly like a connection (case(101,102,201)).
      case (101, 201)
        bc%bs = IEMPTY; bc%is = IEMPTY; bc%js = IEMPTY; bc%ks = IEMPTY; bc%fs = IEMPTY
        bc%d11 = IEMPTY; bc%d12 = IEMPTY; bc%d21 = IEMPTY; bc%d22 = IEMPTY
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) &
          bc%bs, bc%is, bc%js, bc%ks, bc%fs, bc%d11, bc%d12, bc%d21, bc%d22
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_I_Open ( irec, open_type, [ bc%bs, bc%is, bc%js, bc%ks, bc%fs, bc%d11, bc%d12, bc%d21, bc%d22 ], &
                           'bs is js ks fs d11 d12 d21 d22' )
        allocate ( bc % Pg (nprim, 6) )
        bc % type = 1

      ! ── 102: chimera overlap ────────────────────────────────────────────────
      case (102)
        bc%ni = IEMPTY
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) (bc%ni(cc),cc=1,2)
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_I_Open ( irec, open_type, bc%ni(1:2), 'n1 n2' )
        allocate ( bc%donorID(1:sum(bc%ni),1:4) )
        allocate ( bc%volume_fraction(1:sum(bc%ni)) )
        do s = 1, sum(bc%ni)
          bc%donorID(s,1:4) = IEMPTY; bc%volume_fraction(s) = EMPTY
          call Next_Line_Open ( unitfile, pl, ios )
          if ( ios == 0 ) read( pl,*,iostat=ios ) bc%donorID(s,1:4), bc%volume_fraction(s)
          if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
          call Need_I_Open ( irec, open_type, bc%donorID(s,1:4), 'bD iD jD kD' )
          call Need_R_Open ( irec, open_type, bc%volume_fraction(s:s), 'vol_frac' )
        end do
        allocate ( bc % Pg (nprim, 6) )
        bc % type = 666

      ! ── 103: coupled multi-solver wall ──────────────────────────────────────
      case (103)
        coupling_flag( bc%b , bc%f ) = .true.
        bc%bs = IEMPTY; bc%is = IEMPTY; bc%js = IEMPTY; bc%ks = IEMPTY; bc%fs = IEMPTY
        bc%d11 = IEMPTY; bc%d12 = IEMPTY; bc%d21 = IEMPTY; bc%d22 = IEMPTY
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) &
          bc%bs, bc%is, bc%js, bc%ks, bc%fs, bc%d11, bc%d12, bc%d21, bc%d22
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_I_Open ( irec, open_type, [ bc%bs, bc%is, bc%js, bc%ks, bc%fs, bc%d11, bc%d12, bc%d21, bc%d22 ], &
                           'bs is js ks fs d11 d12 d21 d22' )
        allocate ( bc%ext_flux(nprim) )
        bc%ext_flux = 0.0d0
        allocate ( bc % Pg (1, 6) )
        bc % type = 1000

      ! ── 200: rotational (axisymmetric) periodicity. No property line. ───────
      case (200)
        bc % type = 2

      ! ── 300: Euler symmetry. No property line. ──────────────────────────────
      case (300)
        bc % type = 3

      ! ── 400: extrapolation. No property line. ───────────────────────────────
      case (400)
        bc % type = 11

      ! ── 301: viscous wall, prescribed heat flux (q, ks, eps) ────────────────
      case (301)
        viscous_flag( bc%b , bc%f ) = .true.
        bc%qw = EMPTY; k_rough = 0d0; eps_wall = 0d0
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) bc%qw, k_rough, eps_wall
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_R_Open ( irec, open_type, [ bc%qw ], 'q_wall' )
        call Refuse_Unsupported_Wall_Extras ( open_type, k_rough, eps_wall )
        bc % type = 5

      ! ── 302: viscous wall, prescribed temperature (T, ks, eps) ──────────────
      case (302)
        viscous_flag( bc%b , bc%f ) = .true.
        bc%Tw = EMPTY; k_rough = 0d0; eps_wall = 0d0
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) bc%Tw, k_rough, eps_wall
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_R_Open ( irec, open_type, [ bc%Tw ], 'T_wall' )
        call Refuse_Unsupported_Wall_Extras ( open_type, k_rough, eps_wall )
        bc % type = 6

      ! ── 303: viscous wall, temperature + radiative flux (melting) ───────────
      case (303)
        viscous_flag( bc%b , bc%f ) = .true.
        bc%Tw = EMPTY; bc%qrad = EMPTY; k_rough = 0d0
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) bc%Tw, bc%qrad, k_rough
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_R_Open ( irec, open_type, [ bc%Tw, bc%qrad ], 'T_wall q_rad' )
        call Refuse_Unsupported_Wall_Extras ( open_type, k_rough, 0.0d0 )
        bc % type = 8

      ! ── 304: viscous wall, radiative flux only (pyrolysis/ablation) ─────────
      ! MOSE_open passes 304 to BC_Wall_Pyrolysis, whose material select-case
      ! groups it with the legacy id 9 (HDPE / generic ablation).
      case (304)
        viscous_flag( bc%b , bc%f ) = .true.
        bc%qrad = EMPTY; k_rough = 0d0
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) bc%qrad, k_rough
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_R_Open ( irec, open_type, [ bc%qrad ], 'q_rad' )
        call Refuse_Unsupported_Wall_Extras ( open_type, k_rough, 0.0d0 )
        bc % type = 9

      ! ── 401: subsonic inlet, stagnation T0 + p0 ─────────────────────────────
      case (401)
        allocate( bc % ci(1 : nsc+nrans) )
        bc%T0 = EMPTY; bc%p0 = EMPTY; bc%rel_fac = EMPTY; bc%ci = EMPTY; alpha_tok = ' '; beta_tok = ' '
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) &
          bc%T0, bc%p0, alpha_tok, beta_tok, bc%rel_fac, &
          (bc%ci(s), s = nrans+1, nrans+nsc), (bc%ci(s), s = 1, nrans)
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_Inlet_Open ( irec, open_type, bc, [ bc%T0, bc%p0 ], 'T0 p0', alpha_tok, beta_tok )
        call Set_Inflow_Direction ( bc, alpha_tok, beta_tok, open_type )
        bc%mach = MACH_STAGNATION
        bc%pamb = PAMB_FORCE_INFLOW
        bc % type = 4

      ! ── 402: subsonic inlet, stagnation T0 + time-varying p0 ────────────────
      case (402)
        allocate( bc % ci(1 : nsc+nrans) )
        ! read as one line and split by hand (MOSE_open Read_Inlet_402): read as a list, a file name with a directory would
        ! end at its slash, and the values after it would be lost
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) then
          call Read_Inlet_402_Open ( pl, bc, p0file, alpha_tok, beta_tok, ios, msg402 )
        else
          msg402 = 'the property line is missing'
        end if
        if ( ios /= 0 ) call Stop_Open_Line ( irec, open_type, trim(msg402) )
        ! the table in Pa, as MOSE_open 1.0.0 reads it (IO_BC.f90 of MOSE_open: p0time%initialize(file)); the GPU format keeps
        ! its tables in bar
        call bc%p0time%initialize(file=p0file, bar=.false.)
        call Set_Inflow_Direction ( bc, alpha_tok, beta_tok, open_type )
        bc%mach = MACH_STAGNATION
        bc%pamb = PAMB_FORCE_INFLOW
        bc % type = 4

      ! ── 403: inlet, mass flux g + TOTAL temperature ─────────────────────────
      ! Legacy carries g in the p0 column and selects the total-T closure with
      ! mach == -10 (identical static-T recovery formula).
      case (403)
        allocate( bc % ci(1 : nsc+nrans) )
        bc%T0 = EMPTY; bc%p0 = EMPTY; bc%rel_fac = EMPTY; bc%ci = EMPTY; alpha_tok = ' '; beta_tok = ' '
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) &
          bc%T0, bc%p0, alpha_tok, beta_tok, bc%rel_fac, &
          (bc%ci(s), s = nrans+1, nrans+nsc), (bc%ci(s), s = 1, nrans)
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_Inlet_Open ( irec, open_type, bc, [ bc%T0, bc%p0 ], 'T0 g', alpha_tok, beta_tok )
        call Set_Inflow_Direction ( bc, alpha_tok, beta_tok, open_type )
        call Inward_Mass_Flux ( bc, open_type, bc%p0, 'g' )
        bc%mach = MACH_MASSFLUX_T0
        bc%pamb = PAMB_FORCE_INFLOW
        bc % type = 4

      ! ── 404: inlet, mass flux g + STATIC temperature ────────────────────────
      ! Same closure as the legacy mach<0 (/= -10, /= -15) branch, EXCEPT that
      ! MOSE_open relaxes the imposed g towards the interior mass flux with
      ! rel_fac. The legacy branch has no such relaxation, so only rel_fac == 1
      ! (no relaxation) is an exact translation.
      case (404)
        allocate( bc % ci(1 : nsc+nrans) )
        bc%T0 = EMPTY; bc%p0 = EMPTY; bc%rel_fac = EMPTY; bc%ci = EMPTY; alpha_tok = ' '; beta_tok = ' '
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) &
          bc%T0, bc%p0, alpha_tok, beta_tok, bc%rel_fac, &
          (bc%ci(s), s = nrans+1, nrans+nsc), (bc%ci(s), s = 1, nrans)
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_Inlet_Open ( irec, open_type, bc, [ bc%T0, bc%p0 ], 'T g', alpha_tok, beta_tok )
        call Set_Inflow_Direction ( bc, alpha_tok, beta_tok, open_type )
        if (bc%rel_fac /= 1.0d0) then
          write(*,*) '  [ERROR] BC 404 (mass flux + static T) with rel_fac = ', bc%rel_fac
          write(*,*) '          MOSE_open relaxes g towards the interior mass flux; the MOSE_GPU'
          write(*,*) '          inflow closure has no such relaxation. Only rel_fac = 1 is supported.'
          error stop 'IO_BC (MOSE_open dialect): BC 404 with rel_fac /= 1 not supported'
        endif
        call Inward_Mass_Flux ( bc, open_type, bc%p0, 'g' )
        bc%mach = MACH_MASSFLUX_T
        bc%pamb = PAMB_FORCE_INFLOW
        bc % type = 4

      ! ── 405: supersonic inlet, Mach + static T + static p ───────────────────
      ! The legacy supersonic closure (mach > 1) takes its p0/T0 arguments as
      ! static values, so the open fields map straight across; the direction
      ! follows MOSE_open 80df4ec: a 'normal' angle stays the token (DIR_NORMAL,
      ! Set_Inflow_Direction) and BC_Supersonic_Inflow takes it from the normal
      ! of the face into the domain at every call.
      case (405)
        allocate( bc % ci(1 : nsc+nrans) )
        bc%mach = EMPTY; bc%T0 = EMPTY; bc%p0 = EMPTY; bc%rel_fac = EMPTY; bc%ci = EMPTY; alpha_tok = ' '; beta_tok = ' '
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) &
          bc%mach, bc%T0, bc%p0, alpha_tok, beta_tok, bc%rel_fac, &
          (bc%ci(s), s = nrans+1, nrans+nsc), (bc%ci(s), s = 1, nrans)
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_Inlet_Open ( irec, open_type, bc, [ bc%mach, bc%T0, bc%p0 ], 'mach T p', alpha_tok, beta_tok )
        call Set_Inflow_Direction ( bc, alpha_tok, beta_tok, open_type )
        ! Any Mach, as MOSE_open (BC_Inlet_Supersonic_Static: the state of Mach, T, p in the ghost and the Riemann flux,
        ! subsonic Machs included): the marker sends the record to the supersonic closure whatever its Mach, and closes
        ! the face on outward flow as PAMB_FORCE_INFLOW
        bc%pamb = PAMB_FORCE_SUPERSONIC
        bc % type = 4

      ! ── 407: ambient / far field, T0 + p0 (inflow) or back pressure (outflow)
      ! This is exactly the legacy type-4 dual behaviour: stagnation inlet when
      ! the flow enters, back-pressure outlet when it leaves.
      case (407)
        allocate( bc % ci(1 : nsc+nrans) )
        bc%T0 = EMPTY; bc%p0 = EMPTY; bc%pamb = EMPTY; bc%rel_fac = EMPTY; bc%ci = EMPTY; alpha_tok = ' '; beta_tok = ' '
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) &
          bc%T0, bc%p0, bc%pamb, alpha_tok, beta_tok, bc%rel_fac, &
          (bc%ci(s), s = nrans+1, nrans+nsc), (bc%ci(s), s = 1, nrans)
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_Inlet_Open ( irec, open_type, bc, [ bc%T0, bc%p0, bc%pamb ], 'T0 p0 p_back', alpha_tok, beta_tok )
        call Set_Inflow_Direction ( bc, alpha_tok, beta_tok, open_type )
        bc%mach = MACH_STAGNATION
        bc % type = 4

      ! ── 410: mapped (Q2D) state from a time-varying file ────────────────────
      ! Legacy id 667. The open record separates file name and options with a
      ! comma, the legacy one with a blank.
      case (410)
        allocate ( bc % Pg (nprim, 6) )
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        q2d_line = pl
        q2d_line = adjustl(q2d_line)
        ip = index(trim(q2d_line), ',')
        if (ip > 0) then
          bc%q2d_file = q2d_line(1:ip-1)
          if (index(q2d_line(ip:), 'periodic') > 0) bc%q2d_periodic = .true.
        else
          bc%q2d_file = trim(q2d_line)
        endif
        bc % type = 667

      ! ── 420: choked-nozzle inlet ────────────────────────────────────────────
      ! MOSE_open 1.0.0 (448221e, d940565): the face takes the inflow at T0, p0 for
      ! p_sub <= p < p0, the mass flux g for p_shock <= p < p_sub, and below both the
      ! supersonic design exit state of the record, computed here once
      ! (Nozzle_Design_State). Stored for BC_Inflow_Nozzle as: alpha = p_sub [Pa],
      ! beta = p_shock [Pa], Tw = p_design [Pa], mach = -rho_design (< 0: the
      ! 1.0.0 branches; the legacy 22, mach >= 0, keeps alpha, beta in bar and the
      ! Newton of the face), g in pamb.
      case (420)
        allocate( bc % ci(1 : nsc+nrans) )
        bc%T0 = EMPTY; bc%p0 = EMPTY; psub = EMPTY; psup = EMPTY; bc%pamb = EMPTY; bc%rel_fac = EMPTY; bc%ci = EMPTY
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) &
          bc%T0, bc%p0, psub, psup, bc%pamb, bc%rel_fac, &
          (bc%ci(s), s = nrans+1, nrans+nsc), (bc%ci(s), s = 1, nrans)
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_R_Open ( irec, open_type, [ bc%T0, bc%p0, psub, psup ], 'T0 p0 p_sub p_sup' )
        call Need_R_Open ( irec, open_type, [ bc%pamb, bc%rel_fac ], 'g rel_fac' )
        call Need_R_Open ( irec, open_type, bc%ci(nrans+1:nrans+nsc), 'massf' )
        call Need_R_Open ( irec, open_type, bc%ci(1:nrans), 'turb' )
        call Inward_Mass_Flux ( bc, open_type, bc%pamb, 'g' )
        call Nozzle_States ( bc, psub, psup )
        bc % type = 22

      ! ── 501: manifold mean connection ───────────────────────────────────────
      case (501)
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        if ( Count_Values_Open ( pl ) >= 7 ) then
          ! MOSE_open 1.0.0 (ATLAS): gid, role, K, rel_fac, mdot_ratio, p0_ratio, dh0 -- a manifold group (IO_BC.f90 and
          ! Lib_BC_Fluxes_Manifold.f90 of MOSE_open), checked as MOSE_open does (Need_Manifold here, the groups once every
          ! record is read: Open_Check_Manifolds), which the GPU then refuses: it has no such model
          man_i = IEMPTY; man_r = EMPTY
          read( pl,*,iostat=ios ) man_i(1), man_i(2), man_r(1:5)
          if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
          call Need_I_Open ( irec, open_type, man_i, 'gid role' )
          call Need_R_Open ( irec, open_type, man_r, 'K rel_fac mdot_ratio p0_ratio dh0' )
          call Need_Manifold_Open ( irec, man_i, man_r )
          if ( .not. allocated(open_man) ) allocate ( open_man(2, 64) )
          if ( open_nman == size(open_man,2) ) then
            block
              integer, allocatable :: t(:,:)
              allocate ( t(2, 2*open_nman) ); t(:,1:open_nman) = open_man(:,1:open_nman)
              call move_alloc ( t, open_man )
            end block
          end if
          open_nman = open_nman + 1
          open_man(:,open_nman) = man_i
        else
          ! the legacy form: the mean connection to block bs, face fs
          read( pl,*,iostat=ios ) bc%bs, bc%fs
          if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        end if
        bc % type = 1001

      ! ── 502: SRM grain boundary ─────────────────────────────────────────────
      ! Open order: Taf, a, n, pRef, rhoGrain, SF, massf(1:nsc). haf is no longer
      ! written by ATLAS (zero); rhoGrain/SF_geo have no legacy counterpart.
      case (502)
        ! a declared refusal (grain and ablative walls are not ported): the grain of MOSE_open 1.0.0 is not
        ! the GPU grain (type 14, another property line, the GPU format)
        call Stop_Open_Line ( irec, open_type, 'the grain of MOSE_open 1.0.0 (502) is not on the GPU: the GPU grain reads '// &
                              'another property line (write it in the GPU format)' )

      ! ── 503-506: gas-surface walls of MOSE_open 1.0.0 ───────────────────────
      ! 503 melting, 504 pyrolysis, 505 surface reactions, 506 pyrolysing ablator: a declared refusal, on
      ! the record line, before its property line is read
      case (503:506)
        call Stop_Open_Line ( irec, open_type, 'the gas-surface walls of MOSE_open 1.0.0 (503 melting, 504 pyrolysis, '// &
                              '505 surface reactions, 506 pyrolysing ablator) are not on the GPU' )

      ! ── 104: chimera coupled with another solver (MOSE_open 1.0.0: donors are FUSS cells) ──
      case (104)
        call Stop_Open_Line ( irec, open_type, 'the chimera coupled with another solver of MOSE_open 1.0.0 (104) is not '// &
                              'on the GPU' )

      ! ── 406: back-pressure outlet ───────────────────────────────────────────
      ! No legacy counterpart: the legacy outflow branch neither relaxes the exit
      ! pressure nor closes the face on reversed flow. Internal type 24
      ! (BC_Outlet) implements MOSE_open's contract; host path only, the device
      ! capability guard stops on it.
      case (406)
        bc%pamb = EMPTY; bc%rel_fac = EMPTY
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) bc%pamb, bc%rel_fac
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_R_Open ( irec, open_type, [ bc%pamb, bc%rel_fac ], 'p_back rel_fac' )
        bc % type = 24

      ! ── 408: inlet, prescribed normal velocity + static T ───────────────────
      ! MOSE_open BC_Inlet_un_T (b29130b, with the sign of b41e597): the
      ! inflow closure of type 4 in its mass-flux branch with the marker
      ! MACH_VELOCITY_T (un in p0, T in T0, rel_fac relaxing un towards the
      ! normal velocity of the cell), closing the face when the gas leaves.
      ! Internal type 25: the same flux kernel call as type 4, the cubic
      ! ghost of MOSE_open (Lib_Ghost case default) instead of zero gradient.
      case (408)
        allocate( bc % ci(1 : nsc+nrans) )
        bc%T0 = EMPTY; bc%un = EMPTY; bc%rel_fac = EMPTY; bc%ci = EMPTY; alpha_tok = ' '; beta_tok = ' '
        call Next_Line_Open ( unitfile, pl, ios )
        if ( ios == 0 ) read( pl,*,iostat=ios ) &
          bc%T0, bc%un, alpha_tok, beta_tok, bc%rel_fac, &
          (bc%ci(s), s = nrans+1, nrans+nsc), (bc%ci(s), s = 1, nrans)
        if ( ios /= 0 ) call Line_Error_Open ( irec, open_type, pl )
        call Need_Inlet_Open ( irec, open_type, bc, [ bc%T0, bc%un ], 'T un', alpha_tok, beta_tok )
        call Set_Inflow_Direction ( bc, alpha_tok, beta_tok, open_type )
        call Inward_Mass_Flux ( bc, open_type, bc%un, 'un' )
        bc%p0   = bc%un
        bc%mach = MACH_VELOCITY_T
        bc%pamb = PAMB_FORCE_INFLOW
        bc % type = 25

      ! ── Types that the legacy field set cannot express exactly ──────────────
      case (409)
        write(*,*) '  [ERROR] BC 409 (forced outlet) is not available in MOSE_GPU.'
        error stop 'IO_BC (MOSE_open dialect): BC 409 not supported'

      case (305:309)
        write(*,*) '  [ERROR] Wall BC subtype ', open_type, ' has no MOSE_GPU counterpart.'
        error stop 'IO_BC (MOSE_open dialect): unsupported wall subtype'

      case default
        write(*,*) '  [ERROR] Unknown MOSE_open boundary condition type: ', open_type
        error stop 'IO_BC (MOSE_open dialect): unknown BC type'

    end select

    if (ios /= 0) write(*,*) '  Error in BC file (MOSE_open record, type ', open_type, ')'

  end subroutine Read_BC_Record_Open


  !> MOSE_open b41e597 (23/10/2026): the mass flux g of an inlet 403, 404 or 420 is positive into the domain on every face.
  !> Zero, or a negative value on a face 1, 3 or 5, stops the run (MOSE_open Need_Inward); a negative value on a face 2, 4
  !> or 6 is taken as its magnitude. The closures of the GPU take g along the face normal of the solver, which points
  !> toward growing index (into the domain on faces 1, 3, 5, out of it on 2, 4, 6), so g is stored here as
  !> -BC_Sign |g| = (2 mod(f,2) - 1) |g|, what the flux routines of MOSE_open take: the same bits, with no change to the
  !> device code. A positive value on a face 2, 4 or 6, which before meant gas leaving through the inlet, now enters.
  subroutine Inward_Mass_Flux ( bc, open_type, g, name )
    implicit none
    type(MOSE_bc_type), intent(in) :: bc
    integer,            intent(in) :: open_type
    real(R8),        intent(inout) :: g
    character(len=*),   intent(in) :: name

    if ( g == 0d0 ) then
      write(*,'(A,I0,A,I0,3A,I0,3A)') '  [ERROR] BC ', open_type, ' (block ', bc%b, '): ', name, ' = 0 on face ', bc%f, &
                                     ': an inlet needs a flow into the domain (', name, ' > 0 on every face)'
      error stop 'IO_BC (MOSE_open dialect): inlet with zero mass flux or velocity'
    else if ( g < 0d0 .and. mod(bc%f, 2) == 1 ) then
      write(*,'(A,I0,A,I0,3A,ES12.5,A,I0,A)') '  [ERROR] BC ', open_type, ' (block ', bc%b, '): ', name, ' = ', g, &
                                        ' on face ', bc%f, ' means gas leaving the domain: an inlet only lets gas in'
      error stop 'IO_BC (MOSE_open dialect): inlet with an outward mass flux or velocity'
    end if
    g = real ( 2 * mod(bc%f, 2) - 1, R8 ) * abs ( g )

  end subroutine Inward_Mass_Flux


  !> MOSE_open 1.0.0 Nozzle_States (448221e, d940565) for a record of type 420: the thresholds must satisfy
  !> 0 < p_sup <= p_sub < p0; the supersonic design exit state (p_design, rho_design) and the pressure p_shock behind a
  !> normal shock at that exit from Nozzle_Design_State, with its stops (g above the choked mass flux G* by more than 1e-9
  !> of it; the critical or design state at or below the lowest temperature of the tables; T0 above Tmax - 1). A record
  !> with the T0, p0, |g| and mass fractions of the previous record of type 420 takes its states (ATLAS writes one record
  !> per face cell). Stored as described at case (420).
  subroutine Nozzle_States ( bc, psub, psup )
    use FLINT_Lib_Thermodynamic, only: Tmin, Tmax
    implicit none
    type(MOSE_bc_type), intent(inout) :: bc
    real(R8), intent(in) :: psub, psup
    real(R8), save :: lT0 = -1d0, lp0 = -1d0, lg = -1d0, lpd = 0d0, lrd = 0d0, lps = 0d0
    real(R8), allocatable, save :: lci(:)
    real(R8) :: g, Gstar, pd, rd, ps
    integer  :: status

    if ( .not. ( psup > 0d0 .and. psup <= psub .and. psub < bc%p0 ) ) then
      write(*,'(A,I0,A,3(ES23.16,A))') '  [ERROR] BC 420 (block ', bc%b, '): p_sup = ', psup, ', p_sub = ', psub, &
                                       ', p0 = ', bc%p0, ': the thresholds must satisfy 0 < p_sup <= p_sub < p0'
      error stop 'IO_BC (MOSE_open dialect): BC 420 thresholds'
    end if
    g = abs ( bc%pamb )
    if ( allocated(lci) ) then
      if ( lT0 == bc%T0 .and. lp0 == bc%p0 .and. lg == g .and. all ( lci == bc%ci(nrans+1:nrans+nsc) ) ) then
        bc%alpha = psub; bc%beta = lps; bc%Tw = lpd; bc%mach = - lrd
        return
      end if
    end if
    call Nozzle_Design_State ( bc%T0, bc%p0, g, bc%ci(nrans+1:nrans+nsc), Gstar, pd, rd, ps, status )
    if ( status > 1 ) then
      select case ( status )
      case ( 2 )
        write(*,'(A,2(ES23.16,A),I0,A)') '  [ERROR] BC 420: T0 = ', bc%T0, ', p0 = ', bc%p0, ': the critical state of the '// &
          'reservoir is at or below the lowest temperature of the tables of the gas, ', max(Tmin, 1), ' K'
      case ( 3 )
        write(*,'(A,2(ES23.16,A))') '  [ERROR] BC 420: g = ', g, ' is above the choked mass flux G* = ', Gstar, &
          ' of T0, p0 and the gas: no nozzle exit has that mass flux'
      case ( 4 )
        write(*,'(A,3(ES23.16,A),I0,A)') '  [ERROR] BC 420: T0 = ', bc%T0, ', p0 = ', bc%p0, ', g = ', g, &
          ': the supersonic design exit state is at or below the lowest temperature of the tables of the gas, ', max(Tmin, 1), ' K'
      case ( 6 )
        write(*,'(A,ES23.16,A,I0,A)') '  [ERROR] BC 420: T0 = ', bc%T0, ' is above ', Tmax - 1, &
          ' K, one kelvin below the last row of the tables of the gas'
      case default
        write(*,'(A,3(ES23.16,A))') '  [ERROR] BC 420: T0 = ', bc%T0, ', p0 = ', bc%p0, ', g = ', g, &
          ': the states of the nozzle did not converge'
      end select
      error stop 'IO_BC (MOSE_open dialect): BC 420 design state'
    end if
    bc%alpha = psub; bc%beta = ps; bc%Tw = pd; bc%mach = - rd
    lT0 = bc%T0; lp0 = bc%p0; lg = g; lpd = pd; lrd = rd; lps = ps
    if ( allocated(lci) ) deallocate ( lci )
    allocate ( lci(nsc) ); lci = bc%ci(nrans+1:nrans+nsc)

  end subroutine Nozzle_States


  !> MOSE_open 1.0.0 Lib_BC_Fluxes_Inflow_Nozzle Nozzle_Design_State (448221e, d940565), line by line (host, at set-up):
  !> the throat by a scan of [Tlo, T0] and a golden-section search of the maximum of the isentropic mass flux G(T), the
  !> design exit temperature by a bracketed Newton/bisection of phi(T) = h(T) + (g/rho(T))^2/2 - h0 on [Tlo, Tstar], then
  !> p_design, rho_design, and p_shock by bisection of the impulse residual on [Tstar, T0]. status: 0 the design state;
  !> 1 the sonic state; 2 T0 not above Tlo or the maximum of G at an end; 3 g above (1 + 1e-9) G*; 4 phi(Tlo) <= 0; 5 a loop
  !> did not end; 6 T0 above Tmax - 1. The isentropic integral is the GPU Trapezoidal (Lib_BC), array-free, same order.
  subroutine Nozzle_Design_State ( BC_T0, BC_p0, g, BC_ci, Gstar, p_design, rho_design, p_shock, status )
    use FLINT_Lib_Thermodynamic, only: f_tabT, h_tab, cp_tab, Ri_tab, Tmin, Tmax
    use MOSE_Lib_BC, only: Trapezoidal
    implicit none
    real(R8), intent(in)  :: BC_T0, BC_p0, g, BC_ci(nsc)
    real(R8), intent(out) :: Gstar, p_design, rho_design, p_shock
    integer, intent(out)  :: status
    integer,  parameter :: nscan = 64, max_golden = 60, max_newton = 32, max_steps = 2300, max_shock = 70
    real(R8), parameter :: gr = 0.6180339887498949_R8
    real(R8), parameter :: band = 1.0e-9_R8
    integer  :: s, k, kmax, it, run
    real(R8) :: h0_, Rgas, Tlo, Ta, Tb, Tc, Td, Gc, Gd, Gmax, Tstar, fun_T
    real(R8) :: a, b, x, c, phi, dphi, diff, T_e
    real(R8) :: I_e, f_s, u_s, T_s

    status = 5
    Gstar = 0d0; p_design = 0d0; rho_design = 0d0; p_shock = 0d0
    h0_ = 0d0; Rgas = 0d0
    do s = 1, nsc
      h0_ = h0_ + BC_ci(s) * f_tabT( BC_T0,s,h_tab )
      Rgas = Rgas + BC_ci(s) * Ri_tab(s)
    enddo
    Tlo = real(max(Tmin, 1), R8)
    if (.not. (BC_T0 > Tlo)) then
      status = 2
      return
    endif
    if (BC_T0 > real(Tmax - 1, R8)) then
      status = 6
      return
    endif
    kmax = 0
    Gmax = -1d0
    do k = 0, nscan
      Tc = Tlo + (BC_T0 - Tlo) * real(k, R8) / real(nscan, R8)
      Gc = Mass_Flux ( Tc )
      if (Gc > Gmax) then
        Gmax = Gc
        kmax = k
      endif
    enddo
    if (kmax == 0 .or. kmax == nscan) then
      status = 2
      return
    endif
    Ta = Tlo + (BC_T0 - Tlo) * real(kmax - 1, R8) / real(nscan, R8)
    Tb = Tlo + (BC_T0 - Tlo) * real(kmax + 1, R8) / real(nscan, R8)
    Tc = Tb - gr * (Tb - Ta)
    Td = Ta + gr * (Tb - Ta)
    Gc = Mass_Flux ( Tc )
    Gd = Mass_Flux ( Td )
    do it = 1, max_golden
      if (.not. (Tb - Ta > 1.0e-10_R8 * BC_T0)) exit
      if (Gc > Gd) then
        Tb = Td; Td = Tc; Gd = Gc
        Tc = Tb - gr * (Tb - Ta)
        Gc = Mass_Flux ( Tc )
      else
        Ta = Tc; Tc = Td; Gc = Gd
        Td = Ta + gr * (Tb - Ta)
        Gd = Mass_Flux ( Td )
      endif
    enddo
    if (Tb - Ta > 1.0e-10_R8 * BC_T0) return
    Tstar = 0.5d0 * (Ta + Tb)
    Gstar = Mass_Flux ( Tstar )
    if (g > (1d0 + band) * Gstar) then
      status = 3
      return
    endif
    call Design_Residual ( Tstar, phi, dphi, diff )
    if (phi >= 0d0) then
      T_e = Tstar
      status = 1
    else
      call Design_Residual ( Tlo, phi, dphi, diff )
      if (phi <= 0d0) then
        status = 4
        return
      endif
      a = Tlo
      b = Tstar
      x = 0.5d0 * BC_T0
      if (.not. (x > a .and. x < b)) x = 0.5d0 * (a + b)
      run = 0
      do it = 1, max_steps
        call Design_Residual ( x, phi, dphi, diff )
        if (phi > 0d0) then
          a = x
        else if (phi < 0d0) then
          b = x
        else
          T_e = x
          status = 0
          exit
        endif
        c = x - phi/dphi
        if (diff < 1.d-9) then
          if (c >= a .and. c <= b) then
            T_e = c
          else
            T_e = x
          endif
          status = 0
          exit
        endif
        if (b - a <= 4d0 * spacing(b)) then
          T_e = x
          status = 0
          exit
        endif
        if (c > a .and. c < b .and. run < max_newton) then
          x = c
          run = run + 1
        else
          x = 0.5d0 * (a + b)
          run = 0
        endif
      enddo
      if (status == 5) return
    endif
    call Trapezoidal ( T_e, BC_T0, BC_ci, Rgas, fun_T )
    p_design = BC_P0 / exp (fun_T)
    rho_design = p_design / ( Rgas * T_e )
    I_e = p_design + g * ( g / rho_design )
    call Shock_Residual ( Tstar, f_s, u_s )
    if (f_s >= 0d0) then
      p_shock = p_design
    else
      a = Tstar
      b = BC_T0
      T_s = 0d0
      do it = 1, max_shock
        if (b - a <= 4d0 * spacing(b)) then
          T_s = a
          exit
        endif
        x = 0.5d0 * (a + b)
        call Shock_Residual ( x, f_s, u_s )
        if (f_s < 0d0) then
          a = x
        else if (f_s > 0d0) then
          b = x
        else
          T_s = x
          exit
        endif
      enddo
      if (.not. (T_s > 0d0)) then
        status = 5
        return
      endif
      call Shock_Residual ( T_s, f_s, u_s )
      p_shock = g * Rgas * T_s / u_s
    endif

  contains

    function Mass_Flux ( T ) result ( G )
      real(R8), intent(in) :: T
      real(R8) :: G
      integer  :: s
      real(R8) :: h, p, rho, fun_T
      h = 0d0
      do s = 1, nsc
        h = h + BC_ci(s) * f_tabT( T,s,h_tab )
      enddo
      call Trapezoidal ( T, BC_T0, BC_ci, Rgas, fun_T )
      p = BC_p0 / exp (fun_T)
      rho = p / ( Rgas * T )
      G = rho * sqrt ( max ( 2d0 * (h0_ - h), 0d0 ) )
    end function Mass_Flux

    subroutine Design_Residual ( Sup_T, phi, dh0_Sup, diff_h0_ )
      real(R8), intent(in)  :: Sup_T
      real(R8), intent(out) :: phi, dh0_Sup, diff_h0_
      integer  :: s
      real(R8) :: hSup, cpSup, fun_T, Sup_p, Sup_rho, uSup, Sup_h0_, dpSup, duSup
      hSup = 0d0
      cpSup = 0d0
      do s = 1, nsc
        hSup = hSup + BC_ci(s) * f_tabT( Sup_T,s,h_tab )
        cpSup = cpSup + BC_ci(s) * f_tabT( Sup_T,s,cp_tab )
      enddo
      call Trapezoidal ( Sup_T, BC_T0, BC_ci, Rgas, fun_T )
      Sup_p = BC_P0 / exp (fun_T)
      Sup_rho = Sup_p / ( Rgas * Sup_T )
      uSup = g / Sup_rho
      Sup_h0_ = hSup + 0.5d0 * uSup ** 2
      diff_h0_ = abs(Sup_h0_-h0_)/abs(h0_)
      dpSup = BC_P0 / exp (fun_T) * cpSup / (Rgas * Sup_T)
      duSup = g * Rgas * (Sup_p - dpSup * Sup_T) / Sup_p**2
      dh0_Sup = cpSup + uSup * duSup
      phi = Sup_h0_ - h0_
    end subroutine Design_Residual

    subroutine Shock_Residual ( T, f, u )
      real(R8), intent(in)  :: T
      real(R8), intent(out) :: f, u
      integer  :: s
      real(R8) :: h
      h = 0d0
      do s = 1, nsc
        h = h + BC_ci(s) * f_tabT( T,s,h_tab )
      enddo
      u = sqrt ( max ( 2d0 * (h0_ - h), 0d0 ) )
      f = g * Rgas * T + g * u**2 - I_e * u
    end subroutine Shock_Residual

  end subroutine Nozzle_Design_State


  !> The open direction tokens into the alpha/beta columns, as MOSE_open parse_dir_tok: a number (radians) is kept as
  !> it is, the word 'normal' becomes the token DIR_NORMAL = huge(1.0). The closures read the token at every call
  !> (MOSE_open 80df4ec for the 405, fc8beac and b8aef2f for 401-404 and 407): both 'normal', the gas enters along the
  !> normal of the face; one 'normal', that angle is the one of the normal; explicit 0, 0 is the +x direction (a direction
  !> parallel to the face gives the normal).
  subroutine Set_Inflow_Direction ( bc, alpha_tok, beta_tok, open_type )
    implicit none
    type(MOSE_bc_type), intent(inout) :: bc
    character(len=*),   intent(in)    :: alpha_tok, beta_tok
    integer,            intent(in)    :: open_type

    bc%alpha_from_normal = Is_Normal_Token ( alpha_tok )
    bc%beta_from_normal  = Is_Normal_Token ( beta_tok )
    if (bc%alpha_from_normal) then
      bc%alpha = DIR_NORMAL
    else
      bc%alpha = Parse_Angle_Token ( alpha_tok, open_type )
    end if
    if (bc%beta_from_normal) then
      bc%beta = DIR_NORMAL
    else
      bc%beta = Parse_Angle_Token ( beta_tok, open_type )
    end if

  end subroutine Set_Inflow_Direction


  pure function Is_Normal_Token ( tok ) result ( is_normal )
    implicit none
    character(len=*), intent(in) :: tok
    logical                      :: is_normal
    character(len=len(tok))      :: tok_

    tok_ = adjustl(tok)
    is_normal = index(trim(tok_), 'normal') > 0

  end function Is_Normal_Token


  function Parse_Angle_Token ( tok, open_type ) result ( val )
    implicit none
    character(len=*), intent(in) :: tok
    integer,          intent(in) :: open_type
    real(R8)                     :: val
    ! Local
    integer                 :: ios_loc
    character(len=len(tok)) :: tok_

    tok_ = adjustl(tok)
    read(tok_, *, iostat=ios_loc) val
    if (ios_loc /= 0) then
      write(*,*) '  [ERROR] BC ', open_type, ': unreadable flow-direction token "'//trim(tok_)//'"'
      error stop 'IO_BC (MOSE_open dialect): bad flow-direction token'
    endif

  end function Parse_Angle_Token


  !> Wall records carry roughness / emissivity columns that the MOSE_GPU wall
  !> closures do not model. Zero values are the ATLAS default and are dropped
  !> silently; anything else would change the physics, so it is refused.
  subroutine Refuse_Unsupported_Wall_Extras ( open_type, k_rough, eps_wall )
    implicit none
    integer,  intent(in) :: open_type
    real(R8), intent(in) :: k_rough, eps_wall

    if (k_rough /= 0.0d0 .or. eps_wall /= 0.0d0) then
      write(*,*) '  [ERROR] BC ', open_type, ': wall roughness (', k_rough, ') / emissivity (', &
                 eps_wall, ') are not modelled by the MOSE_GPU wall closures.'
      error stop 'IO_BC (MOSE_open dialect): wall roughness/emissivity not supported'
    endif

  end subroutine Refuse_Unsupported_Wall_Extras


  !─────────────────────────────────────────────────────────────────────────────
  !> The reading of the property lines as MOSE_open 1.0.0 (IO_BC.f90 of MOSE_open).
  !> Open_BC_Begin: before the records of a file are read (the line count, the name of the file in the
  !> messages, the manifold records).
  subroutine Open_BC_Begin ( name )
    implicit none
    character(len=*), intent(in) :: name
    open_line    = 0
    open_bc_name = name
    open_nman    = 0
  end subroutine Open_BC_Begin


  !> Next_Line_Open: the next line of the file that is not blank, whole (MOSE_open Next_Line, Read_Line): open_line counts
  !> every line read, blank ones included. A last line without its end-of-line mark is still a line.
  subroutine Next_Line_Open ( unit, line, ios )
    implicit none
    integer, intent(in)                        :: unit
    character(len=:), allocatable, intent(out) :: line
    integer, intent(out)                       :: ios
    ! Local
    character(len=256) :: piece
    integer :: nread
    do
      line = ''
      do
        read ( unit, '(A)', advance='no', iostat=ios, size=nread ) piece
        line = line // piece(1:nread)
        if ( ios /= 0 ) exit
      end do
      if ( is_iostat_eor(ios) ) ios = 0
      if ( is_iostat_end(ios) .and. len(line) > 0 ) ios = 0
      if ( ios /= 0 ) exit
      open_line = open_line + 1
      if ( len_trim(line) > 0 ) exit
    end do
  end subroutine Next_Line_Open


  !> Stop the run at set-up on line open_line of the file, record n, type btype, with msg (all ranks read the file)
  subroutine Stop_Open_Line ( n, btype, msg )
    use MOSE_Mod_MPI, only: mpi_abort_all
    implicit none
    integer, intent(in)          :: n, btype
    character(len=*), intent(in) :: msg
    character(len=640) :: head
    write(head,'(3A,I0,A,I0,A,I0,2A)') '[ERROR] ', trim(open_bc_name), ' line ', open_line, ' (record ', n, ', type ', btype, &
      '): ', msg
    call mpi_abort_all ( trim(head) )
  end subroutine Stop_Open_Line


  !> MOSE_open BC_Line_Error: a property line that cannot be read as the values of its type (short, or a value that is
  !> not a number); an empty line is the end of the file
  subroutine Line_Error_Open ( n, btype, line )
    use MOSE_Mod_MPI, only: mpi_abort_all
    implicit none
    integer, intent(in)          :: n, btype
    character(len=*), intent(in) :: line
    character(len=200) :: head
    if ( len_trim(line) == 0 ) then
      write(head,'(3A,I0,A,I0)') '[ERROR] ', trim(open_bc_name), ' ends at line ', open_line, ', before the end of record ', n
      call mpi_abort_all ( trim(head) )
    end if
    call Stop_Open_Line ( n, btype, 'the line is short or holds a value that is not a number: "'// &
                          trim(line(1:min(len(line),200)))//'"' )
  end subroutine Line_Error_Open


  !> MOSE_open Need_R, Need_I, Empty_Field: the first of the values v still empty after the read stops the run with its
  !> name (names: blank-separated, in the order of the line; the last one stands for the values after it)
  subroutine Need_R_Open ( n, btype, v, names )
    implicit none
    integer, intent(in)          :: n, btype
    real(R8), intent(in)         :: v(:)
    character(len=*), intent(in) :: names
    integer :: k
    do k = 1, size(v)
      if ( v(k) == EMPTY ) call Stop_Open_Line ( n, btype, 'the value of '//trim(Name_Of_Open(names,k))// &
                                                 ' is empty (docs/user-guide/reference/boundary-conditions.md)' )
    end do
  end subroutine Need_R_Open


  subroutine Need_I_Open ( n, btype, v, names )
    implicit none
    integer, intent(in)          :: n, btype
    integer, intent(in)          :: v(:)
    character(len=*), intent(in) :: names
    integer :: k
    do k = 1, size(v)
      if ( v(k) == IEMPTY ) call Stop_Open_Line ( n, btype, 'the value of '//trim(Name_Of_Open(names,k))// &
                                                  ' is empty (docs/user-guide/reference/boundary-conditions.md)' )
    end do
  end subroutine Need_I_Open


  !> MOSE_open Need_Inlet (the emptiness part): the leading values, alpha, beta, rel_fac, mass fractions, turbulence values
  subroutine Need_Inlet_Open ( n, btype, bc, lead, names, alpha_tok, beta_tok )
    implicit none
    integer, intent(in)            :: n, btype
    type(MOSE_bc_type), intent(in) :: bc
    real(R8), intent(in)           :: lead(:)
    character(len=*), intent(in)   :: names, alpha_tok, beta_tok
    call Need_R_Open ( n, btype, lead, names )
    if ( len_trim(alpha_tok) == 0 ) call Stop_Open_Line ( n, btype, &
      'the value of alpha is empty (docs/user-guide/reference/boundary-conditions.md)' )
    if ( len_trim(beta_tok) == 0 ) call Stop_Open_Line ( n, btype, &
      'the value of beta is empty (docs/user-guide/reference/boundary-conditions.md)' )
    call Need_R_Open ( n, btype, [ bc%rel_fac ], 'rel_fac' )
    call Need_R_Open ( n, btype, bc%ci(nrans+1:nrans+nsc), 'massf' )
    call Need_R_Open ( n, btype, bc%ci(1:nrans), 'turb' )
  end subroutine Need_Inlet_Open


  !> MOSE_open Name_Of: the k-th blank-separated word of names, or the last one when there are fewer
  pure function Name_Of_Open ( names, k ) result ( w )
    implicit none
    character(len=*), intent(in) :: names
    integer, intent(in)          :: k
    character(len=len(names))    :: w
    integer :: p, q, m
    w = ' '
    p = 1
    m = 0
    do
      do while ( p <= len_trim(names) )
        if ( names(p:p) /= ' ' ) exit
        p = p + 1
      end do
      if ( p > len_trim(names) ) exit
      q = index ( names(p:), ' ' )
      if ( q == 0 ) then
        q = len(names) + 1
      else
        q = p + q - 1
      end if
      m = m + 1
      w = names(p:q-1)
      if ( m == k ) exit
      p = q
    end do
  end function Name_Of_Open


  !> The number of values of a line, separated by commas or blanks (the form of a 501 line)
  pure integer function Count_Values_Open ( line ) result ( nv )
    implicit none
    character(len=*), intent(in) :: line
    integer :: p, n
    logical :: inval
    nv = 0
    inval = .false.
    n = len_trim(line)
    do p = 1, n
      if ( line(p:p) == ' ' .or. line(p:p) == ',' .or. line(p:p) == achar(9) ) then
        inval = .false.
      else if ( .not. inval ) then
        inval = .true.
        nv = nv + 1
      end if
    end do
  end function Count_Values_Open


  !> MOSE_open Read_Inlet_402: the property line of an inlet 402 split by hand into T0, p0 file, alpha, beta, rel_fac, mass
  !> fractions (nsc), turbulence values (nrans); separators a comma or blanks, a value in quotes taken whole; unlike
  !> list-directed input a slash is part of a value (a file name with a directory). ios /= 0 with msg when the line is short,
  !> a value is empty or is not a number, or the file name does not fit p0file.
  subroutine Read_Inlet_402_Open ( line, bc, p0file, alpha_tok, beta_tok, ios, msg )
    implicit none
    character(len=*), intent(in)       :: line
    type(MOSE_bc_type), intent(inout)  :: bc
    character(len=*), intent(out)      :: p0file, alpha_tok, beta_tok
    integer, intent(out)               :: ios
    character(len=*), intent(out)      :: msg
    character(len=len(line)) :: tok(5 + nsc + nrans)
    integer :: ntok, need, p, n, s
    character(len=1) :: q
    ios = 0
    msg = ' '
    need = 5 + nsc + nrans
    ntok = 0
    p = 1
    n = len_trim(line)
    do while ( ntok < need )
      do while ( p <= n )
        if ( line(p:p) /= ' ' .and. line(p:p) /= achar(9) ) exit
        p = p + 1
      end do
      if ( p > n ) exit
      ntok = ntok + 1
      tok(ntok) = ' '
      if ( line(p:p) == ',' ) then
        ios = 1
        write(msg,'(A,I0,A)') 'value ', ntok, ' is empty'
        return
      else if ( line(p:p) == '"' .or. line(p:p) == "'" ) then
        q = line(p:p)
        s = index ( line(p+1:n), q )
        if ( s == 0 ) then
          ios = 1
          write(msg,'(A,I0,A)') 'the quotes of value ', ntok, ' are not closed'
          return
        end if
        tok(ntok) = line(p+1:p+s-1)
        p = p + s + 1
      else
        s = p
        do while ( p <= n )
          if ( line(p:p) == ' ' .or. line(p:p) == ',' .or. line(p:p) == achar(9) ) exit
          p = p + 1
        end do
        tok(ntok) = line(s:p-1)
      end if
      do while ( p <= n )
        if ( line(p:p) /= ' ' .and. line(p:p) /= achar(9) ) exit
        p = p + 1
      end do
      if ( p <= n ) then
        if ( line(p:p) == ',' ) p = p + 1
      end if
    end do
    if ( ntok < need ) then
      ios = 1
      write(msg,'(A,I0,A,I0,A)') 'it holds ', ntok, ' values, the inlet needs ', need, &
        ' (T0, p0 file, alpha, beta, rel_fac, mass fractions, turbulence values)'
      return
    end if
    read ( tok(1), *, iostat=ios ) bc % T0
    if ( ios /= 0 ) then
      msg = 'T0 is not a number: '//trim(tok(1))
      return
    end if
    if ( len_trim(tok(2)) > len(p0file) ) then
      ios = 1
      write(msg,'(A,I0,A)') 'the name of the p0 file is longer than ', len(p0file), ' characters'
      return
    end if
    p0file    = tok(2)
    alpha_tok = tok(3)
    beta_tok  = tok(4)
    read ( tok(5), *, iostat=ios ) bc % rel_fac
    if ( ios /= 0 ) then
      msg = 'rel_fac is not a number: '//trim(tok(5))
      return
    end if
    do s = 1, nsc
      read ( tok(5+s), *, iostat=ios ) bc % ci(nrans+s)
      if ( ios /= 0 ) then
        msg = 'a mass fraction is not a number: '//trim(tok(5+s))
        return
      end if
    end do
    do s = 1, nrans
      read ( tok(5+nsc+s), *, iostat=ios ) bc % ci(s)
      if ( ios /= 0 ) then
        msg = 'a turbulence value is not a number: '//trim(tok(5+nsc+s))
        return
      end if
    end do
  end subroutine Read_Inlet_402_Open


  !> MOSE_open Need_Manifold: the values of a 501 line of the group form (man_i: gid, role; man_r: K, rel_fac, mdot_ratio,
  !> p0_ratio, dh0)
  subroutine Need_Manifold_Open ( n, man_i, man_r )
    implicit none
    integer, intent(in)  :: n, man_i(2)
    real(R8), intent(in) :: man_r(5)
    character(len=300) :: msg
    msg = ' '
    if ( man_i(1) < 1 ) then
      write(msg,'(A,I0,A)') 'the group id is ', man_i(1), '; the ids of the manifolds start at 1'
    else if ( man_i(2) /= 1 .and. man_i(2) /= 2 ) then
      write(msg,'(A,I0,A)') 'the role is ', man_i(2), &
        '; it is 1 (outlet: the gas leaves the domain through the face) or 2 (inlet: it comes back)'
    else if ( man_r(1) < 0d0 ) then
      write(msg,'(A,ES12.5,A)') 'K = ', man_r(1), ' is negative; the loss on the dynamic head of the outlet faces is 0 or positive'
    else if ( man_r(2) <= 0d0 .or. man_r(2) > 1d0 ) then
      write(msg,'(A,ES12.5,A)') 'rel_fac = ', man_r(2), ' is outside (0, 1]'
    else if ( man_r(3) <= 0d0 ) then
      write(msg,'(A,ES12.5,A)') 'mdot_ratio = ', man_r(3), &
        ' is not positive; it is the mass flow of the inlet faces over that of the outlet faces'
    else if ( man_r(4) <= 0d0 ) then
      write(msg,'(A,ES12.5,A)') 'p0_ratio = ', man_r(4), &
        ' is not positive; it is the total pressure of the inlet faces over that of the outlet faces'
    end if
    if ( len_trim(msg) > 0 ) call Stop_Open_Line ( n, 501, trim(msg) )
  end subroutine Need_Manifold_Open


  !> Once every record of the file is read: the manifold groups of the 1.0.0 form (501), as MOSE_open Manifold_Setup checks
  !> them (an outlet and an inlet face in each group: MOSE_open's message), then the refusal of the GPU, which has no model of
  !> a manifold group (the legacy 501 of the GPU is the mean connection to one block face, another record form)
  subroutine Open_Check_Manifolds ( level )
    use MOSE_Mod_MPI, only: mpi_abort_all
    implicit none
    integer, intent(in) :: level
    integer :: i, m, ng, nout, nin
    integer :: gids(max(open_nman,1))
    character(len=400) :: msg
    if ( open_nman == 0 ) return
    ng = 0
    do i = 1, open_nman
      if ( all ( gids(1:ng) /= open_man(1,i) ) ) then
        ng = ng + 1
        gids(ng) = open_man(1,i)
      end if
    end do
    do m = 1, ng
      nout = count ( open_man(1,1:open_nman) == gids(m) .and. open_man(2,1:open_nman) == 1 )
      nin  = count ( open_man(1,1:open_nman) == gids(m) .and. open_man(2,1:open_nman) == 2 )
      if ( nout == 0 .or. nin == 0 ) then
        write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] manifold group ', gids(m), ' of grid level ', level, ' has ', &
          nout, ' outlet and ', nin, ' inlet records: a manifold joins at least '// &
          'one face where the gas leaves the domain (role 1) and one where it comes back (role 2)'
        call mpi_abort_all ( trim(msg) )
      end if
    end do
    call mpi_abort_all ( '[ERROR] '//trim(open_bc_name)//': the manifold (501) of MOSE_open 1.0.0, a group of outlet and '// &
      'inlet faces joined by a plenum, is not on the GPU (its 501 is the mean connection to one block face, written as '// &
      'bs, fs)' )
  end subroutine Open_Check_Manifolds

end module MOSE_IO_BC_Open

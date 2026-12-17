!> Face metrics of the viscous fluxes with diffusive-metric = stencil: the port of MOSE_open 1.0.0 Lib_Stencil_Metrics
!> (bd3e23a; 000d28a, f05d444, d55948c, 6925ffd, 601cef9, 163facc, 36f0e7f, cd27e88, 427c44b, 864d2a9), on the GPU types
!> of the boundary records. Setup only, on the host: the arrays it fills are read by the kernels of the later commits.
!>
!> The face gradient takes, for each quantity, one difference across the face and one per tangential direction, and maps
!> them to Cartesian components with a face metric: grad phi = M_f^T D phi. Here M_f comes from the same differences of the
!> cell positions: J^T = [D_a x, D_b x, D_c x] (columns), M_f = (J^T)^-1, so the face gradient of a linear field is exact on
!> any mesh (Vinokur, NASA CR-177416, 1986, p. 26). The column across the face (x_R - x_L, the mean edges of the two cells)
!> and the columns of the index directions with one cell are those of the inverse-mean metric of the two cells.
!>
!> Positions (Ghost_Position): the centre of a cell is the mean of its eight nodes; the first ghost layer takes the position
!> at which its value is right for a linear field, on the GPU types of the records:
!>   0, 4, 22, 24 (zero-gradient fill: 100, 401-407, 420, 406)   the cell itself
!>   3 (300)                                                   the mirror image across the face (the cell on a zero area)
!>   2 (200)                                                   the source cell turned (or translated) as the velocity
!>   5, 6, 11 (301, 302, 400; wall-ghost = wall-value)        x1 + s (x1 - x2) for the extrapolated groups (em), and
!>                                                             2 x_f - x1 for those with a wall value
!>   667 (410)                                                 2 x_f - x1; the turbulence variables at x1 (RANS)
!>   1 (101, 201)                                              the source cell, translated by the period for 201
!>   25, 666, 1001 and the others                              3 x1 - 3 x2 + x3 (2 x1 - x2, x1 on thin blocks)
!> Groups of quantities: 1 species and scalars, 2 temperature, 3 velocity, 4 turbulence variables; em holds bit g-1 when
!> group g sits at the second position xe. These positions hold only with wall-ghost = wall-value (mode 3 of the fill):
!> stencil stops at setup otherwise.
module MOSE_Lib_Stencil_Metrics
  use iso_fortran_env, only: I4 => int32, R8 => real64
  implicit none
  private
  public :: Assign_Diffusive_Metric, Setup_Stencil_Metrics, stencil_on, Extrapolation_Ratio, Stencil_Device_Residency
  public :: Stencil_Mixed_Lists, Assign_Connection_Metric, rec_metric_mode

  !> diffusive-metric = stencil ([MOSE-scheme], read once at start-up; MOSE_open 427c44b)
  logical, protected :: stencil_on = .false.
  !> [MOSE-scheme] connection-metric = cell-mean (default, the GPU dialect) | inverse-mean (put by the MOSE_open dialect,
  !> MOSE_open d1f189c): with diffusive-metric = mean, the faces between blocks (101/201), the chimera faces (102) and the
  !> faces 200 of a 3-D sector take the inverse of the mean of the two inverse metrics, as MOSE_open
  logical, protected :: conn_invmean = .false.
  !> The face metric of the records (Lib_BC visc_metric_dev): 0 the cell metrics, 1 the inverse-mean metric at 101/201,
  !> 102 and 3-D 200 (connection-metric = inverse-mean, mean), 2 the stencil
  integer, protected :: rec_metric_mode = 0

  integer, parameter :: NG = 4, ALL_EXTRAPOLATED = 15   ! groups of quantities of the viscous fluxes; em with every bit set

  !> Cell centres of one block with its ghost layers; behind a wall, a 400 face or a mapped face a second position xe and
  !> the groups that take it (em)
  type :: centres_t
    real(R8), allocatable :: x(:,:,:,:), xe(:,:,:,:)
    integer, allocatable  :: em(:,:,:)
  end type centres_t

  !> The metrics of one block (local blocks only): the face metrics of the three directions, flat as fm1-3 (mf1(3,3,0:n1,n2,n3)
  !> ...), interior faces and the boundary faces of 101/201, 200, 300 (as MOSE_open dir(d)%Mf); the column of the group
  !> metrics of a mixed face (ig, 0 = none) and the group metrics (mg(3,3,NG,nmix)); the cell metrics of the sources, with
  !> their ghost layers (ms velocity, msc density, mst turbulence variables, msa SA-RC; shaped like m_f)
  type, public :: stencil_blk_t
    real(R8), allocatable :: mf1(:,:,:,:,:), mf2(:,:,:,:,:), mf3(:,:,:,:,:)
    integer,  allocatable :: ig1(:,:,:), ig2(:,:,:), ig3(:,:,:)
    real(R8), allocatable :: mg1(:,:,:,:), mg2(:,:,:,:), mg3(:,:,:,:)
    real(R8), allocatable :: ms(:,:,:,:,:), msc(:,:,:,:,:), mst(:,:,:,:,:), msa(:,:,:,:,:)
  end type stencil_blk_t
  type(stencil_blk_t), allocatable, target, public :: stm(:)

  !> Per boundary record (index of bc(:)): the wall metric of 301/302 (wm), the tangential differences of the 302 wall
  !> temperature (wdt), and whether the record has them (wst)
  real(R8), allocatable, public :: rec_wm(:,:,:), rec_wdt(:,:)
  logical,  allocatable, public :: rec_wst(:)

  !> The device pools of the face metrics: smf<d>(3,3, chunks) with the chunk of local block b at offset smfo(d,b), the
  !> layout of the pack pools fm<d>p (MOSE_Pack_m bt_ofm<d>: local blocks in block order), so that the per-block and the
  !> pack kernels read the same face; one element, never read, without stencil. stencil_vmet: 2 with stencil, 0 without
  !> (the flag of the kernels).
  real(R8), allocatable, target, public :: smf1(:,:,:), smf2(:,:,:), smf3(:,:,:)
  integer,  allocatable, public :: smfo(:,:)
  integer,  protected,   public :: stencil_vmet = 0
  !> The face metric of the boundary records by slot (the order of Setup_BC_Device, bc_perm): 101/201, 200 (the faces whose
  !> flux BC_Rotational_Periodic_Visc computes) and 300 (with more than one cell across); zero elsewhere. Device-resident.
  real(R8), allocatable, target, public :: bc_mfs(:,:,:)
  !> ... and for the walls: bc_mfs holds the wall metric wM of 301/302 (Wall_Face_Stencils), bc_wdts(2,slot) the
  !> differences of the 302 wall temperature along the wall (zero elsewhere).
  real(R8), allocatable, target, public :: bc_wdts(:,:)
  !> ... and the mixed record faces (101/201, 200 with a wall ghost cell in the stencil): bc_igs(slot) the column of their
  !> group metrics in bc_mgs(3,3,4,:) (0 = none).
  integer,  allocatable, target, public :: bc_igs(:)
  real(R8), allocatable, target, public :: bc_mgs(:,:,:,:)

  !> The mixed interior faces (a wall ghost cell among the tangential neighbours; ig > 0), for the fix-up kernel of
  !> Mod_Diffusive: per block b and direction d their count mxn(d,b) and offset mxo(d,b) in the lists, the strides of the
  !> directions a, b, c of the face on the flat field (mxs(:,d,b)), and per face the flat row of the low cell (mx_c), the
  !> row of the face in the buffers of the per-block path (mx_row), normal and area (mx_fm), the wall distances of the
  !> two cells (mx_yn) and the four group metrics (mx_mg). Built after the field (Stencil_Mixed_Lists), device-resident.
  integer,  allocatable, public :: mxn(:,:), mxo(:,:), mxs(:,:,:)
  integer,  allocatable, target, public :: mx_c(:), mx_row(:), mx_ijk(:,:)
  !> ... and per direction the map from the flat row of the low cell of a face to its mixed index (0 = not mixed), for
  !> the face lists of the multirate levels (mxmap1-3(ncell_total))
  integer,  allocatable, target, public :: mxmap1(:), mxmap2(:), mxmap3(:)
  real(R8), allocatable, target, public :: mx_fm(:,:), mx_yn(:,:), mx_mg(:,:,:,:)
  logical, save :: smf_resident = .false.

contains

  !> [MOSE-scheme] diffusive-metric = mean (default) | stencil, at start-up only (the ini-diter re-reads do not call it).
  subroutine Assign_Diffusive_Metric ( key_in )
    implicit none
    character(len=*), intent(in) :: key_in

    select case ( trim(adjustl(key_in)) )
      case ('mean');    stencil_on = .false.
      case ('stencil'); stencil_on = .true.
      case default
        write(*,'(3A)') ' [ERROR] [MOSE-scheme] diffusive-metric = ', trim(key_in), ': stencil or mean'
        error stop 'diffusive-metric must be one of: stencil, mean'
    end select

  end subroutine Assign_Diffusive_Metric


  !> Ratio s = l0/l1 of the distances of the MUSCL reconstruction at the first interior face behind boundary face Fm of
  !> cell (Im,Jm,Km): l0 = (dl_g + dl_1)/2, l1 = (dl_1 + dl_2)/2 along the direction of the face, the cell lengths the
  !> norm of the mean edge; the ghost cell of BC_Extrapolate_Metrics (linear ghost nodes) has the edge of the first cell,
  !> so dl_g = dl_1 and s = 2 dl_1/(dl_1 + dl_2); 0 with one cell along that direction. From the nodes. MOSE_open 1.0.0
  !> Lib_Metrics Extrapolation_Ratio (601cef9, with cc4caf1), line by line. Here (moved from Mod_BC) so that this module
  !> uses no module of the boundary fluxes.
  function Extrapolation_Ratio ( node, Im, Jm, Km, Fm, n ) result ( s )
    use MOSE_General_Types_m, only: MOSE_vector_3D_type
    implicit none
    type(MOSE_vector_3D_type), intent(in) :: node(0:,0:,0:)
    integer, intent(in) :: Im, Jm, Km, Fm, n(3)
    real(R8) :: s
    integer  :: d, a(0:2), t1, t2, p, q, x(3)
    real(R8) :: e1(3), e2(3), n0(3), n1(3), n2(3)

    s = 0d0
    d = (Fm + 1) / 2
    if ( n(d) < 2 ) return
    x = [Im, Jm, Km]
    if ( mod(Fm,2) == 1 ) then
      a = [x(d) - 1, x(d), x(d) + 1]
    else
      a = [x(d), x(d) - 1, x(d) - 2]
    end if
    e1 = 0d0 ; e2 = 0d0
    select case (d)
      case (1) ; t1 = 2 ; t2 = 3
      case (2) ; t1 = 1 ; t2 = 3
      case default ; t1 = 1 ; t2 = 2
    end select
    do q = 0, 1
      do p = 0, 1
        x = [Im, Jm, Km]
        x(t1) = x(t1) - 1 + p
        x(t2) = x(t2) - 1 + q
        x(d) = a(0) ; n0 = node(x(1),x(2),x(3)) % c
        x(d) = a(1) ; n1 = node(x(1),x(2),x(3)) % c
        x(d) = a(2) ; n2 = node(x(1),x(2),x(3)) % c
        e1 = e1 + ( n1 - n0 )
        e2 = e2 + ( n2 - n1 )
      enddo
    enddo
    s = 2d0 * norm2(0.25d0*e1) / ( norm2(0.25d0*e1) + norm2(0.25d0*e2) )

  end function Extrapolation_Ratio


  !> [MOSE-scheme] connection-metric = cell-mean | inverse-mean, at start-up only.
  subroutine Assign_Connection_Metric ( key_in )
    implicit none
    character(len=*), intent(in) :: key_in

    select case ( trim(adjustl(key_in)) )
      case ('cell-mean');    conn_invmean = .false.
      case ('inverse-mean'); conn_invmean = .true.
      case default
        write(*,'(3A)') ' [ERROR] [MOSE-scheme] connection-metric = ', trim(key_in), ': cell-mean or inverse-mean'
        error stop 'connection-metric must be one of: cell-mean, inverse-mean'
    end select

  end subroutine Assign_Connection_Metric


  !> Face_Metric of MOSE_open (Lib_Diffusive): the inverse of the mean of the two inverse metrics.
  function Face_Metric_Of ( M1, M2 ) result ( M )
    implicit none
    real(R8), intent(in) :: M1(3,3), M2(3,3)
    real(R8) :: M(3,3)

    M = Inv3 ( 0.5d0 * ( Inv3 ( M1 ) + Inv3 ( M2 ) ) )

  end function Face_Metric_Of


  !> The inverse-mean metric of the records 101/201 and 102 (the cell and its ghost) and of the 200 faces of a 3-D sector
  !> (MOSE_open rM), into their slots of bc_mfs: with connection-metric = inverse-mean and mean (all of them), and with
  !> stencil (102 only, which MOSE_open computes with the inverse-mean metric under every key).
  subroutine Record_Mean_Metrics ( domain, only_chimera )
    use MOSE_Types_m
    use MOSE_Global_m, only: ndir
    use MOSE_Parameters_m, only: guide
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    logical, intent(in) :: only_chimera
    ! Local
    integer :: slot, r, b, Im, Jm, Km, Fm, t

    if ( .not. allocated(domain % bc_perm) ) return
    do slot = 1, size(domain % bc_perm)
      r = domain % bc_perm(slot)
      b = domain % bc(r) % b
      if ( .not. is_local_block(b) ) cycle
      t = domain % bc(r) % type
      Im = domain % bc(r) % i ; Jm = domain % bc(r) % j ; Km = domain % bc(r) % k ; Fm = domain % bc(r) % f
      if ( t == 666 .or. ( t == 1 .and. .not. only_chimera ) ) then
        bc_mfs(:,:,slot) = Face_Metric_Of ( domain % blk(b) % M(Im,Jm,Km) % c, &
                                            domain % blk(b) % M(Im-guide(Fm,1),Jm-guide(Fm,2),Km-guide(Fm,3)) % c )
      else if ( t == 2 .and. .not. only_chimera .and. ndir == 3 .and. Fm == 6 ) then
        bc_mfs(:,:,slot) = Rotational_Mean_Metric ( Im, Jm, Km, Fm, domain % blk(b) )
      end if
    enddo

  end subroutine Record_Mean_Metrics


  !> Centre of cell (i,j,k) of a block: the mean of its eight nodes.
  pure function Cell_Centre ( node, i, j, k ) result ( x )
    use MOSE_General_Types_m, only: MOSE_vector_3D_type
    implicit none
    type(MOSE_vector_3D_type), intent(in) :: node(0:,0:,0:)
    integer, intent(in) :: i, j, k
    real(R8) :: x(3)

    x = 0.125d0 * ( node(i-1,j-1,k-1) % c + node(i,j-1,k-1) % c + node(i-1,j,k-1) % c + node(i,j,k-1) % c &
                  + node(i-1,j-1,k  ) % c + node(i,j-1,k  ) % c + node(i-1,j,k  ) % c + node(i,j,k  ) % c )

  end function Cell_Centre


  !> Centre (mean of the four nodes) and unit normal (direction of growing index) of face Fm of cell (i,j,k); the normal of
  !> a face of zero area is zero (Mirror then gives the point itself).
  pure subroutine Face_Centre_Normal ( node, i, j, k, Fm, xf, nf )
    use MOSE_General_Types_m, only: MOSE_vector_3D_type
    implicit none
    type(MOSE_vector_3D_type), intent(in) :: node(0:,0:,0:)
    integer, intent(in) :: i, j, k, Fm
    real(R8), intent(out) :: xf(3), nf(3)
    ! Local
    real(R8) :: p1(3), p2(3), p3(3), p4(3), d1(3), d2(3), v(3)
    integer :: a

    select case (Fm)
      case (1:2)
        a = i - mod(Fm,2)
        p1 = node(a,j-1,k-1) % c ; p2 = node(a,j,k-1) % c ; p3 = node(a,j,k) % c ; p4 = node(a,j-1,k) % c
      case (3:4)
        a = j - mod(Fm,2)
        p1 = node(i-1,a,k-1) % c ; p2 = node(i,a,k-1) % c ; p3 = node(i,a,k) % c ; p4 = node(i-1,a,k) % c
      case default
        a = k - mod(Fm,2)
        p1 = node(i-1,j-1,a) % c ; p2 = node(i,j-1,a) % c ; p3 = node(i,j,a) % c ; p4 = node(i-1,j,a) % c
    end select
    xf = 0.25d0 * ( p1 + p2 + p3 + p4 )
    d1 = p3 - p1
    d2 = p4 - p2
    v = [ d1(2)*d2(3) - d1(3)*d2(2), d1(3)*d2(1) - d1(1)*d2(3), d1(1)*d2(2) - d1(2)*d2(1) ]
    if ( norm2(v) > 0d0 ) then
      nf = v / norm2(v)
    else
      nf = 0d0
    end if

  end subroutine Face_Centre_Normal


  !> Mirror image of x across the plane of a face (centre xf, unit normal nf).
  pure function Mirror ( x, xf, nf ) result ( y )
    implicit none
    real(R8), intent(in) :: x(3), xf(3), nf(3)
    real(R8) :: y(3)

    y = x - 2d0 * dot_product ( x - xf, nf ) * nf

  end function Mirror


  !> Inverse of a 3x3 matrix by its adjugate (MOSE_open Inverse3 line by line, as Lib_BC Inverse3_seq; a copy, so that
  !> this module uses no module of the boundary fluxes).
  pure function Inv3 ( A ) result ( B )
    implicit none
    real(R8), intent(in) :: A(3,3)
    real(R8) :: B(3,3)
    ! Local
    real(R8) :: det
    integer  :: i, j

    B(1,1) =  ( A(2,2)*A(3,3) - A(2,3)*A(3,2) )
    B(1,2) = -( A(1,2)*A(3,3) - A(1,3)*A(3,2) )
    B(1,3) =  ( A(1,2)*A(2,3) - A(1,3)*A(2,2) )
    B(2,1) = -( A(2,1)*A(3,3) - A(2,3)*A(3,1) )
    B(2,2) =  ( A(1,1)*A(3,3) - A(1,3)*A(3,1) )
    B(2,3) = -( A(1,1)*A(2,3) - A(1,3)*A(2,1) )
    B(3,1) =  ( A(2,1)*A(3,2) - A(2,2)*A(3,1) )
    B(3,2) = -( A(1,1)*A(3,2) - A(1,2)*A(3,1) )
    B(3,3) =  ( A(1,1)*A(2,2) - A(1,2)*A(2,1) )
    det = A(1,1)*B(1,1) + A(1,2)*B(2,1) + A(1,3)*B(3,1)
    do j = 1, 3
      do i = 1, 3
        B(i,j) = B(i,j) / det
      end do
    end do

  end function Inv3


  !> Direction and face indices of face Fm of cell (i,j,k) (Lib_BC Face_Index).
  pure subroutine Face_Idx ( face, dir, ci, cj, ck, fi, fj, fk )
    implicit none
    integer, intent(in)  :: face, ci, cj, ck
    integer, intent(out) :: dir, fi, fj, fk

    dir = ( face + 1 ) / 2
    fi = ci ; fj = cj ; fk = ck
    select case ( dir )
      case (1) ; fi = ci - mod(face,2)
      case (2) ; fj = cj - mod(face,2)
      case default ; fk = ck - mod(face,2)
    end select

  end subroutine Face_Idx


  !> The record indices of each face of each local block, in the order of bc(:) (MOSE_open local_bf_*).
  subroutine Block_Face_Records ( domain, first, cnt, idx )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, allocatable, intent(out) :: first(:,:), cnt(:,:), idx(:)
    ! Local
    integer :: r, b, f, n
    integer, allocatable :: pos(:,:)

    allocate ( first(domain % nb, 6), cnt(domain % nb, 6), pos(domain % nb, 6) )
    cnt = 0
    do r = 1, domain % nbound
      b = domain % bc(r) % b
      if ( .not. is_local_block(b) ) cycle
      cnt(b, domain % bc(r) % f) = cnt(b, domain % bc(r) % f) + 1
    enddo
    n = 0
    do b = 1, domain % nb
      do f = 1, 6
        first(b,f) = n + 1
        n = n + cnt(b,f)
      enddo
    enddo
    allocate ( idx(max(n,1)) )
    pos = first
    do r = 1, domain % nbound
      b = domain % bc(r) % b
      if ( .not. is_local_block(b) ) cycle
      f = domain % bc(r) % f
      idx(pos(b,f)) = r
      pos(b,f) = pos(b,f) + 1
    enddo

  end subroutine Block_Face_Records


  !> Positions of the cell centres (every block) and the metrics of the local blocks for diffusive-metric = stencil.
  !> Called once per grid level after Setup_Metrics and Setup_BC_Device, with the nodes and the cell metrics (ghost layers
  !> included) of every block still held.
  subroutine Setup_Stencil_Metrics ( domain, wall_ghost_key )
    use MOSE_Types_m
    use MOSE_Global_m, only: gc, RANS, VISC
    use MOSE_Mod_MPI, only: is_local_block, mpi_is_root, mpi_abort_all
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    character(len=*), intent(in) :: wall_ghost_key   !< [MOSE-scheme] wall-ghost (Lib_Extrapolation)
    ! Local
    type(centres_t), allocatable :: xc(:)
    integer :: b, i, j, k, n(3), d, r, nmix
    integer, allocatable :: nfill(:,:), bf_first(:,:), bf_cnt(:,:), bf_idx(:)

    if ( .not. VISC ) return
    if ( .not. stencil_on ) then
      ! diffusive-metric = mean: with connection-metric = inverse-mean the record metrics of MOSE_open d1f189c
      if ( conn_invmean ) then
        if ( allocated(bc_mfs) ) deallocate ( bc_mfs, bc_wdts, bc_igs, bc_mgs )
        allocate ( bc_mfs(3,3,max(domain % nbound,1)), bc_wdts(2,max(domain % nbound,1)), bc_igs(max(domain % nbound,1)), &
                   bc_mgs(3,3,4,1) )
        bc_mfs = 0d0 ; bc_wdts = 0d0 ; bc_igs = 0 ; bc_mgs = 0d0
        call Record_Mean_Metrics ( domain, .false. )
        rec_metric_mode = 1
        if ( mpi_is_root ) write(*,'(A)') ' [metric] connection-metric = inverse-mean: 101/201, 102 and 3-D 200 faces with'// &
                                          ' the inverse-mean metric (MOSE_open)'
      end if
      return
    end if
    if ( trim(adjustl(wall_ghost_key)) /= 'wall-value' ) then
      if ( mpi_is_root ) write(*,'(3A)') ' [ERROR] diffusive-metric = stencil needs wall-ghost = wall-value (it is ', &
                                         trim(wall_ghost_key), '): the positions of the ghost cells are those of its values'
      call mpi_abort_all ( 'diffusive-metric = stencil without wall-ghost = wall-value' )
    end if
    do r = 1, domain % nbound
      select case ( domain % bc(r) % type )
        case (0, 1, 2, 3, 4, 5, 6, 11, 22, 24, 25, 666, 667, 1001)
        case default
          if ( mpi_is_root ) write(*,'(A,I0,A,I0,A)') ' [ERROR] diffusive-metric = stencil: record ', r, ' of type ', &
                                                      domain % bc(r) % type, ' has no ghost position on the GPU'
          call mpi_abort_all ( 'diffusive-metric = stencil: boundary type without a ghost position' )
      end select
    enddo
    call Block_Face_Records ( domain, bf_first, bf_cnt, bf_idx )

    ! 1. Centres of the cells of every block
    allocate ( xc(domain % nb) )
    do b = 1, domain % nb
      n = domain % blk(b) % dim
      allocate ( xc(b) % x(3, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc) )
      allocate ( xc(b) % xe, mold = xc(b) % x )
      allocate ( xc(b) % em(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc) )
      xc(b) % x = 0d0
      xc(b) % xe = 0d0
      xc(b) % em = 0
      do k = 1, n(3) ; do j = 1, n(2) ; do i = 1, n(1)
        xc(b) % x(:,i,j,k) = Cell_Centre ( domain % blk(b) % node, i, j, k )
      enddo ; enddo ; enddo
    enddo

    ! 2. Ghost cells of the faces that are not between blocks, every block
    do r = 1, domain % nbound
      if ( domain % bc(r) % type /= 1 ) call Ghost_Position ( domain, xc, r )
    enddo

    ! 3. Ghost cells of the faces between blocks: the centre of the cell across
    do r = 1, domain % nbound
      if ( domain % bc(r) % type == 1 ) call Connection_Ghost_Position ( domain, xc, r )
    enddo

    ! 4. Face metrics of the local blocks
    if ( allocated(stm) ) deallocate ( stm )
    allocate ( stm(domain % nb) )
    allocate ( nfill(3, domain % nb) )
    nfill = 0
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      n = domain % blk(b) % dim
      allocate ( stm(b) % mf1(3,3,0:n(1),n(2),n(3)), stm(b) % mf2(3,3,n(1),0:n(2),n(3)), stm(b) % mf3(3,3,n(1),n(2),0:n(3)) )
      allocate ( stm(b) % ig1(0:n(1),n(2),n(3)), stm(b) % ig2(n(1),0:n(2),n(3)), stm(b) % ig3(n(1),n(2),0:n(3)) )
      stm(b) % mf1 = 0d0 ; stm(b) % mf2 = 0d0 ; stm(b) % mf3 = 0d0
      stm(b) % ig1 = 0 ; stm(b) % ig2 = 0 ; stm(b) % ig3 = 0
      do d = 1, 3
        nmix = Group_Faces ( domain, xc, b, d, bf_first, bf_cnt, bf_idx )
        select case (d)
          case (1) ; allocate ( stm(b) % mg1(3,3,NG,max(nmix,1)) ) ; stm(b) % mg1 = 0d0
          case (2) ; allocate ( stm(b) % mg2(3,3,NG,max(nmix,1)) ) ; stm(b) % mg2 = 0d0
          case (3) ; allocate ( stm(b) % mg3(3,3,NG,max(nmix,1)) ) ; stm(b) % mg3 = 0d0
        end select
      enddo
      call Interior_Face_Metrics ( b, domain % blk(b), xc(b), nfill(:,b) )
    enddo
    do r = 1, domain % nbound
      b = domain % bc(r) % b
      if (.not. is_local_block(b)) cycle
      select case ( domain % bc(r) % type )
        case (1)
          call Connection_Face_Metric ( domain, xc, r, nfill(:,b) )
        case (2)
          call Rotational_Face_Metric ( domain, xc, r, nfill(:,b) )
        case (3)
          call Symmetry_Face_Metric ( domain % blk(b), xc(b), domain % bc(r), b )
      end select
    enddo

    call Face_Metric_Pools ( domain )

    ! 5. Wall faces of the local blocks
    if ( allocated(rec_wm) ) deallocate ( rec_wm, rec_wdt, rec_wst )
    allocate ( rec_wm(3,3,max(domain % nbound,1)), rec_wdt(2,max(domain % nbound,1)), rec_wst(max(domain % nbound,1)) )
    rec_wm = 0d0 ; rec_wdt = 0d0 ; rec_wst = .false.
    call Wall_Face_Stencils ( domain, xc, bf_first, bf_cnt, bf_idx )
    call Record_Face_Metrics ( domain )
    call Record_Mean_Metrics ( domain, .true. )   ! 102: the inverse-mean metric under every key (MOSE_open)
    rec_metric_mode = 2

    ! 6. Cell metrics of the turbulence source terms (RANS runs)
    if ( RANS ) call Cell_Source_Metrics ( domain, xc, bf_first, bf_cnt, bf_idx )

    deallocate ( xc )
    if ( mpi_is_root ) write(*,'(A)') ' [stencil] diffusive-metric = stencil: face metrics from the differences of the cell'// &
                                      ' centres (MOSE_open 1.0.0)'

  end subroutine Setup_Stencil_Metrics


  !> The pools smf1-3 of the face metrics of the local blocks (see their declaration) and their offsets smfo.
  subroutine Face_Metric_Pools ( domain )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    ! Local
    integer :: b, i, j, k, n1, n2, n3, t1, t2, t3, o1, o2, o3

    if ( allocated(smf1) ) deallocate ( smf1, smf2, smf3, smfo )
    allocate ( smfo(3, domain % nb) )
    smfo = 0
    t1 = 0 ; t2 = 0 ; t3 = 0
    do b = 1, domain % nb
      if ( .not. is_local_block(b) ) cycle
      n1 = domain % blk(b) % dim(1) ; n2 = domain % blk(b) % dim(2) ; n3 = domain % blk(b) % dim(3)
      smfo(:,b) = [t1, t2, t3]
      t1 = t1 + (n1+1)*n2*n3 ; t2 = t2 + n1*(n2+1)*n3 ; t3 = t3 + n1*n2*(n3+1)
    enddo
    allocate ( smf1(3,3,max(t1,1)), smf2(3,3,max(t2,1)), smf3(3,3,max(t3,1)) )
    smf1 = 0d0 ; smf2 = 0d0 ; smf3 = 0d0
    do b = 1, domain % nb
      if ( .not. is_local_block(b) ) cycle
      n1 = domain % blk(b) % dim(1) ; n2 = domain % blk(b) % dim(2) ; n3 = domain % blk(b) % dim(3)
      o1 = smfo(1,b) ; o2 = smfo(2,b) ; o3 = smfo(3,b)
      do k = 1, n3 ; do j = 1, n2 ; do i = 0, n1
        smf1(:,:, o1 + i + (n1+1)*((j-1) + n2*(k-1)) + 1) = stm(b) % mf1(:,:,i,j,k)
      enddo ; enddo ; enddo
      do k = 1, n3 ; do j = 0, n2 ; do i = 1, n1
        smf2(:,:, o2 + (i-1) + n1*(j + (n2+1)*(k-1)) + 1) = stm(b) % mf2(:,:,i,j,k)
      enddo ; enddo ; enddo
      do k = 0, n3 ; do j = 1, n2 ; do i = 1, n1
        smf3(:,:, o3 + (i-1) + n1*((j-1) + n2*k) + 1) = stm(b) % mf3(:,:,i,j,k)
      enddo ; enddo ; enddo
    enddo
    stencil_vmet = 2

  end subroutine Face_Metric_Pools


  !> The face metric of every boundary record of type 1, 2 or 3 of a local block into its slot (bc_mfs).
  subroutine Record_Face_Metrics ( domain )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    ! Local
    integer :: slot, r, b, dir, fi, fj, fk, ig, nmr, pass

    if ( allocated(bc_mfs) ) deallocate ( bc_mfs, bc_wdts, bc_igs, bc_mgs )
    allocate ( bc_mfs(3,3,max(domain % nbound,1)), bc_wdts(2,max(domain % nbound,1)), bc_igs(max(domain % nbound,1)) )
    bc_mfs = 0d0 ; bc_wdts = 0d0 ; bc_igs = 0
    if ( .not. allocated(domain % bc_perm) ) then
      allocate ( bc_mgs(3,3,4,1) ) ; bc_mgs = 0d0
      return
    end if
    ! the group metrics of the mixed record faces: 1 count, 2 fill
    do pass = 1, 2
      nmr = 0
      do slot = 1, size(domain % bc_perm)
        r = domain % bc_perm(slot)
        b = domain % bc(r) % b
        if ( .not. is_local_block(b) ) cycle
        if ( domain % bc(r) % type /= 1 .and. domain % bc(r) % type /= 2 ) cycle
        call Face_Idx ( domain % bc(r) % f, dir, domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k, fi, fj, fk )
        select case (dir)
          case (1) ; ig = stm(b) % ig1(fi,fj,fk)
          case (2) ; ig = stm(b) % ig2(fi,fj,fk)
          case default ; ig = stm(b) % ig3(fi,fj,fk)
        end select
        if ( ig <= 0 ) cycle
        nmr = nmr + 1
        if ( pass == 1 ) cycle
        bc_igs(slot) = nmr
        select case (dir)
          case (1) ; bc_mgs(:,:,:,nmr) = stm(b) % mg1(:,:,:,ig)
          case (2) ; bc_mgs(:,:,:,nmr) = stm(b) % mg2(:,:,:,ig)
          case default ; bc_mgs(:,:,:,nmr) = stm(b) % mg3(:,:,:,ig)
        end select
      enddo
      if ( pass == 1 ) then
        allocate ( bc_mgs(3,3,4,max(nmr,1)) ) ; bc_mgs = 0d0
      end if
    enddo
    do slot = 1, size(domain % bc_perm)
      r = domain % bc_perm(slot)
      b = domain % bc(r) % b
      if ( .not. is_local_block(b) ) cycle
      select case ( domain % bc(r) % type )
        case (1, 2, 3)
          call Face_Idx ( domain % bc(r) % f, dir, domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k, fi, fj, fk )
          select case (dir)
            case (1) ; bc_mfs(:,:,slot) = stm(b) % mf1(:,:,fi,fj,fk)
            case (2) ; bc_mfs(:,:,slot) = stm(b) % mf2(:,:,fi,fj,fk)
            case (3) ; bc_mfs(:,:,slot) = stm(b) % mf3(:,:,fi,fj,fk)
          end select
          ! 300 across an index direction with one cell: the cell metric (MOSE_open stores nothing there, the flux
          ! takes the cell M)
          if ( domain % bc(r) % type == 3 .and. domain % blk(b) % dim(dir) == 1 ) &
            bc_mfs(:,:,slot) = domain % blk(b) % M(domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k) % c
        case (5, 6)
          if ( rec_wst(r) ) then
            bc_mfs(:,:,slot) = rec_wm(:,:,r)
            bc_wdts(:,slot)  = rec_wdt(:,r)
          end if
      end select
    enddo

  end subroutine Record_Face_Metrics


  !> The lists of the mixed interior faces (see their declaration), on the device; after field_alloc (the flat offsets).
  subroutine Stencil_Mixed_Lists ( domain )
    use MOSE_Types_m
    use MOSE_Global_m, only: gc
    use MOSE_Mod_MPI, only: is_local_block, mpi_is_root
    use MOSE_Field_m, only: field_block_index_params, ncell_total
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    ! Local
    integer :: pass, b, d, i, j, k, n1, n2, n3, ig, e, ntot, boff, pi, pj, i2, j2, k2

    if ( stencil_vmet /= 2 ) return
    if ( allocated(mxn) ) return
    allocate ( mxn(3, domain % nb), mxo(3, domain % nb), mxs(3, 3, domain % nb) )
    mxn = 0 ; mxo = 0 ; mxs = 0
    do pass = 1, 2                     ! 1: count, 2: fill
      e = 0
      do b = 1, domain % nb
        if ( .not. is_local_block(b) ) cycle
        n1 = domain % blk(b) % dim(1) ; n2 = domain % blk(b) % dim(2) ; n3 = domain % blk(b) % dim(3)
        call field_block_index_params ( b, boff, pi, pj )
        mxs(:,1,b) = [1, pi, pi*pj] ; mxs(:,2,b) = [pi, 1, pi*pj] ; mxs(:,3,b) = [pi*pj, 1, pi]
        do d = 1, 3
          if ( pass == 1 ) mxo(d,b) = e
          do k = 1, n3 ; do j = 1, n2 ; do i = 1, n1
            i2 = i ; j2 = j ; k2 = k
            select case (d)
              case (1) ; if ( i == n1 ) cycle ; ig = stm(b) % ig1(i,j,k) ; i2 = i + 1
              case (2) ; if ( j == n2 ) cycle ; ig = stm(b) % ig2(i,j,k) ; j2 = j + 1
              case (3) ; if ( k == n3 ) cycle ; ig = stm(b) % ig3(i,j,k) ; k2 = k + 1
            end select
            if ( ig <= 0 ) cycle
            e = e + 1
            if ( pass == 1 ) cycle
            mx_c(e) = boff + (i+gc-1) + (j+gc-1)*pi + (k+gc-1)*pi*pj + 1
            mx_ijk(:,e) = [i, j, k]
            select case (d)
              case (1) ; mxmap1(mx_c(e)) = e
              case (2) ; mxmap2(mx_c(e)) = e
              case (3) ; mxmap3(mx_c(e)) = e
            end select
            select case (d)
              case (1)
                mx_row(e) = (i-1) + (j-1)*(n1-1) + (k-1)*(n1-1)*n2 + 1
                mx_fm(:,e) = domain % blk(b) % fm1(:,i,j,k)
                mx_mg(:,:,:,e) = stm(b) % mg1(:,:,:,ig)
              case (2)
                mx_row(e) = (i-1) + (j-1)*n1 + (k-1)*n1*(n2-1) + 1
                mx_fm(:,e) = domain % blk(b) % fm2(:,i,j,k)
                mx_mg(:,:,:,e) = stm(b) % mg2(:,:,:,ig)
              case (3)
                mx_row(e) = (i-1) + (j-1)*n1 + (k-1)*n1*n2 + 1
                mx_fm(:,e) = domain % blk(b) % fm3(:,i,j,k)
                mx_mg(:,:,:,e) = stm(b) % mg3(:,:,:,ig)
            end select
            mx_yn(1,e) = domain % blk(b) % yn(i,j,k) ; mx_yn(2,e) = domain % blk(b) % yn(i2,j2,k2)
          enddo ; enddo ; enddo
          if ( pass == 1 ) mxn(d,b) = e - mxo(d,b)
        enddo
      enddo
      if ( pass == 1 ) then
        ntot = e
        allocate ( mx_c(max(ntot,1)), mx_row(max(ntot,1)), mx_fm(4,max(ntot,1)), mx_yn(2,max(ntot,1)), &
                   mx_mg(3,3,4,max(ntot,1)), mx_ijk(3,max(ntot,1)) )
        mx_c = 1 ; mx_row = 1 ; mx_fm = 0d0 ; mx_yn = 0d0 ; mx_mg = 0d0 ; mx_ijk = 0
        allocate ( mxmap1(ncell_total), mxmap2(ncell_total), mxmap3(ncell_total) )
        mxmap1 = 0 ; mxmap2 = 0 ; mxmap3 = 0
      end if
    enddo
    !$acc enter data copyin(mx_c, mx_row, mx_fm, mx_yn, mx_mg, mx_ijk, mxmap1, mxmap2, mxmap3)
    if ( mpi_is_root ) write(*,'(A,I0)') ' [stencil] interior faces with a wall ghost cell in the stencil (group metrics): ', ntot

  end subroutine Stencil_Mixed_Lists


  !> The pools on the device (Setup_Device_Residency): with stencil those of the setup, without it one element each, so
  !> that the launchers can always name them.
  subroutine Stencil_Device_Residency ()
    implicit none
    integer :: b

    if ( smf_resident ) return
    if ( .not. allocated(smf1) ) then
      allocate ( smf1(3,3,1), smf2(3,3,1), smf3(3,3,1), smfo(3,1) )
      smf1 = 0d0 ; smf2 = 0d0 ; smf3 = 0d0 ; smfo = 0
      stencil_vmet = 0
    end if
    if ( .not. allocated(bc_mfs) ) then
      allocate ( bc_mfs(3,3,1), bc_wdts(2,1), bc_igs(1), bc_mgs(3,3,4,1) )
      bc_mfs = 0d0 ; bc_wdts = 0d0 ; bc_igs = 0 ; bc_mgs = 0d0
    end if
    !$acc enter data copyin(smf1, smf2, smf3, bc_mfs, bc_wdts, bc_igs, bc_mgs)
    ! the cell metrics of the sources (RANS runs with stencil), per local block
    if ( allocated(stm) ) then
      do b = 1, size(stm)
        if ( allocated(stm(b) % ms) ) then
          !$acc enter data copyin(stm(b) % ms, stm(b) % mst, stm(b) % msc)
        end if
        if ( allocated(stm(b) % msa) ) then
          !$acc enter data copyin(stm(b) % msa)
        end if
      enddo
    end if
    smf_resident = .true.

  end subroutine Stencil_Device_Residency


  !> Position of the first ghost cell of boundary record r (not a face between blocks), by GPU type.
  subroutine Ghost_Position ( domain, xc, r )
    use MOSE_Types_m
    use MOSE_Global_m, only: ndir, nrans
    use MOSE_Parameters_m, only: guide
    use MOSE_Lib_Metrics, only: delthe
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    type(centres_t), intent(inout) :: xc(:)
    integer, intent(in) :: r
    ! Local
    integer :: b, Im, Jm, Km, Fm, Ig, Jg, Kg, d, nd, Ks
    integer :: c1(3), c2(3), c3(3)
    real(R8) :: x1(3), x2(3), x3(3), xf(3), nf(3), y(3), ang, sx

    b  = domain % bc(r) % b
    Im = domain % bc(r) % i ; Jm = domain % bc(r) % j ; Km = domain % bc(r) % k
    Fm = domain % bc(r) % f
    Ig = Im - guide(Fm,1) ; Jg = Jm - guide(Fm,2) ; Kg = Km - guide(Fm,3)
    d  = (Fm + 1) / 2
    nd = domain % blk(b) % dim(d)
    c1 = [Im, Jm, Km]
    c2 = c1 + guide(Fm,:)
    c3 = c2 + guide(Fm,:)
    x1 = xc(b) % x(:,c1(1),c1(2),c1(3))

    select case ( domain % bc(r) % type )

      case (0, 4, 22, 24)                       ! zero gradient (100, 401-407, 420, 406): the ghost value is the cell value
        xc(b) % x(:,Ig,Jg,Kg) = x1

      case (3)                                  ! symmetry (300): mirror image across the face
        call Face_Centre_Normal ( domain % blk(b) % node, Im, Jm, Km, Fm, xf, nf )
        xc(b) % x(:,Ig,Jg,Kg) = Mirror ( x1, xf, nf )

      case (2)                                  ! 200: k faces of a wedge or of a 3-D sector, turned or translated
        if ( Fm >= 5 .and. ( ndir == 3 .or. .not. ( delthe >= 0d0 .and. delthe <= 0d0 ) ) ) then
          Ks = domain % blk(b) % dim(3) - Km + 1
          y = xc(b) % x(:,Im,Jm,Ks)
          if ( delthe >= 0d0 .and. delthe <= 0d0 ) then
            ! translated sector: the cell of the other end plus the translation from its outer face (11 - Fm) to this face
            call Face_Centre_Normal ( domain % blk(b) % node, Im, Jm, Km, Fm, xf, nf )
            call Face_Centre_Normal ( domain % blk(b) % node, Im, Jm, Ks, 11 - Fm, x2, nf )
            xc(b) % x(:,Ig,Jg,Kg) = y + ( xf - x2 )
          else
            ang = delthe
            if ( Fm == 5 ) ang = -delthe
            xc(b) % x(:,Ig,Jg,Kg) = [ y(1), y(2)*cos(ang) - y(3)*sin(ang), y(2)*sin(ang) + y(3)*cos(ang) ]
          end if
        else
          xc(b) % x(:,Ig,Jg,Kg) = x1             ! a plane 2-D mesh, where these faces carry no viscous flux
        end if

      case (5, 6, 11)                           ! 301, 302, 400 (Ghost_Wall_Value): x1 + s (x1 - x2) for the extrapolated
        y = x1                                  ! groups (x1 with one cell), 2 x_f - x1 for those with a wall value
        sx = Extrapolation_Ratio ( domain % blk(b) % node, Im, Jm, Km, Fm, domain % blk(b) % dim )
        if ( nd >= 2 ) y = x1 + sx * ( x1 - xc(b) % x(:,c2(1),c2(2),c2(3)) )
        xc(b) % xe(:,Ig,Jg,Kg) = y
        xc(b) % em(Ig,Jg,Kg) = Extrapolated_Groups ( domain % bc(r) % type )
        if ( xc(b) % em(Ig,Jg,Kg) == ALL_EXTRAPOLATED ) then
          xc(b) % x(:,Ig,Jg,Kg) = y
        else
          call Face_Centre_Normal ( domain % blk(b) % node, Im, Jm, Km, Fm, xf, nf )
          xc(b) % x(:,Ig,Jg,Kg) = 2d0 * xf - x1
        end if

      case (667)                                ! 410, mapped face: the state of its file at 2 x_f - x1, the turbulence
        call Face_Centre_Normal ( domain % blk(b) % node, Im, Jm, Km, Fm, xf, nf )   ! variables of the cell at x1
        xc(b) % x(:,Ig,Jg,Kg) = 2d0 * xf - x1
        xc(b) % xe(:,Ig,Jg,Kg) = x1
        xc(b) % em(Ig,Jg,Kg) = 0
        if ( nrans > 0 ) xc(b) % em(Ig,Jg,Kg) = ibset ( xc(b) % em(Ig,Jg,Kg), 3 )

      case default                              ! 3 u1 - 3 u2 + u3 (Ghost_Extrapolate: 408, 501), chimera
        if ( nd >= 3 ) then
          x2 = xc(b) % x(:,c2(1),c2(2),c2(3))
          x3 = xc(b) % x(:,c3(1),c3(2),c3(3))
          xc(b) % x(:,Ig,Jg,Kg) = 3d0 * x1 - 3d0 * x2 + x3
        elseif ( nd == 2 ) then
          x2 = xc(b) % x(:,c2(1),c2(2),c2(3))
          xc(b) % x(:,Ig,Jg,Kg) = 2d0 * x1 - x2
        else
          xc(b) % x(:,Ig,Jg,Kg) = x1
        end if

    end select

  end subroutine Ghost_Position


  !> Position of the first ghost cell of a face between blocks or of a periodic pair (type 1): the centre of the source
  !> cell, plus the translation from the source face to this face for 201.
  subroutine Connection_Ghost_Position ( domain, xc, r )
    use MOSE_Types_m
    use MOSE_Parameters_m, only: guide
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    type(centres_t), intent(inout) :: xc(:)
    integer, intent(in) :: r
    ! Local
    integer :: b, bs, Ig, Jg, Kg

    b  = domain % bc(r) % b
    bs = domain % bc(r) % bs
    Ig = domain % bc(r) % i - guide(domain % bc(r) % f,1)
    Jg = domain % bc(r) % j - guide(domain % bc(r) % f,2)
    Kg = domain % bc(r) % k - guide(domain % bc(r) % f,3)
    xc(b) % x(:,Ig,Jg,Kg) = xc(bs) % x(:,domain % bc(r) % is, domain % bc(r) % js, domain % bc(r) % ks) &
                          + Periodic_Shift ( domain, r )

  end subroutine Connection_Ghost_Position


  !> Groups of quantities extrapolated behind a wall or a 400 face (Ghost_Wall_Value), as bits of em (1 species and
  !> scalars, 2 temperature, 3 velocity, 4 turbulence variables); the others take the wall value.
  pure integer function Extrapolated_Groups ( t )
    implicit none
    integer, intent(in) :: t

    select case (t)
      case (5)
        Extrapolated_Groups = 3                  ! 301: species, temperature
      case (6)
        Extrapolated_Groups = 1                  ! 302: species
      case default
        Extrapolated_Groups = ALL_EXTRAPOLATED   ! 400
    end select

  end function Extrapolated_Groups


  !> Position of the value of group g in cell (i,j,k): the centre, behind a wall or a mapped face the position of the group.
  pure function Pos ( xc, i, j, k, g ) result ( y )
    implicit none
    type(centres_t), intent(in) :: xc
    integer, intent(in) :: i, j, k, g
    real(R8) :: y(3)

    if ( btest(xc % em(i,j,k), g-1) ) then
      y = xc % xe(:,i,j,k)
    else
      y = xc % x(:,i,j,k)
    end if

  end function Pos


  !> A ghost cell whose groups of quantities sit at two positions (a wall ghost cell below).
  pure logical function Wall_Ghost ( xc, i, j, k )
    implicit none
    type(centres_t), intent(in) :: xc
    integer, intent(in) :: i, j, k

    Wall_Ghost = xc % em(i,j,k) /= 0 .and. xc % em(i,j,k) /= ALL_EXTRAPOLATED

  end function Wall_Ghost


  !> Interior face of direction d between cell c and the next one along d: a wall ghost cell among its tangential neighbours.
  pure logical function Interior_Mixed ( xc, n, d, c ) result ( mixed )
    implicit none
    type(centres_t), intent(in) :: xc
    integer, intent(in) :: n(3), d, c(3)
    ! Local
    integer :: t, s, e(3), c2(3), a(3)

    mixed = .false.
    c2 = c
    c2(d) = c(d) + 1
    do t = 1, 3
      if ( t == d .or. n(t) == 1 ) cycle
      e = 0
      e(t) = 1
      do s = -1, 1, 2
        a = c + s*e
        if ( Wall_Ghost(xc, a(1), a(2), a(3)) ) mixed = .true.
        a = c2 + s*e
        if ( Wall_Ghost(xc, a(1), a(2), a(3)) ) mixed = .true.
      enddo
    enddo

  end function Interior_Mixed


  !> Indices in the source block of the cells of Pg(:,3:6) of a connection record (Fill_BC_Ghost_Connection).
  pure subroutine Source_Neighbours ( is_, js_, ks_, fs_, d11, d12, d21, d22, sc )
    implicit none
    integer, intent(in) :: is_, js_, ks_, fs_, d11, d12, d21, d22
    integer, intent(out) :: sc(3,4)

    select case ( fs_ )
      case (1:2)
        sc(:,1) = [is_, js_ - d11, ks_ - d12]
        sc(:,2) = [is_, js_ + d11, ks_ + d12]
        sc(:,3) = [is_, js_ - d21, ks_ - d22]
        sc(:,4) = [is_, js_ + d21, ks_ + d22]
      case (3:4)
        sc(:,1) = [is_ - d11, js_, ks_ - d12]
        sc(:,2) = [is_ + d11, js_, ks_ + d12]
        sc(:,3) = [is_ - d21, js_, ks_ - d22]
        sc(:,4) = [is_ + d21, js_, ks_ + d22]
      case default
        sc(:,1) = [is_ - d11, js_ - d12, ks_]
        sc(:,2) = [is_ + d11, js_ + d12, ks_]
        sc(:,3) = [is_ - d21, js_ - d22, ks_]
        sc(:,4) = [is_ + d21, js_ + d22, ks_]
    end select

  end subroutine Source_Neighbours


  !> The source neighbours of record r (Source_Neighbours on its fields).
  subroutine Record_Source_Neighbours ( domain, r, sc )
    use MOSE_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in) :: r
    integer, intent(out) :: sc(3,4)

    associate ( q => domain % bc(r) )
      call Source_Neighbours ( q % is, q % js, q % ks, q % fs, q % d11, q % d12, q % d21, q % d22, sc )
    end associate

  end subroutine Record_Source_Neighbours


  !> Face of record r between blocks: a wall ghost cell among the tangential neighbours of its gradient, in this block or
  !> among the cells of the source block of Pg(:,3:6).
  logical function Connection_Mixed ( domain, xc, r ) result ( mixed )
    use MOSE_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    type(centres_t), intent(in) :: xc(:)
    integer, intent(in) :: r
    ! Local
    integer :: b, bs, c(3), dir, fi, fj, fk, q, t, tb(2), sc(3,4), n(3), e(3)

    mixed = .false.
    b  = domain % bc(r) % b
    bs = domain % bc(r) % bs
    c  = [domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k]
    n  = domain % blk(b) % dim
    call Face_Idx ( domain % bc(r) % f, dir, c(1), c(2), c(3), fi, fj, fk )
    select case (dir)
      case (1) ; tb = [2, 3]
      case (2) ; tb = [1, 3]
      case default ; tb = [1, 2]
    end select
    call Record_Source_Neighbours ( domain, r, sc )
    do q = 1, 2
      t = tb(q)
      if ( n(t) == 1 ) cycle
      e = 0
      e(t) = 1
      if ( Wall_Ghost(xc(b), c(1)+e(1), c(2)+e(2), c(3)+e(3)) ) mixed = .true.
      if ( Wall_Ghost(xc(b), c(1)-e(1), c(2)-e(2), c(3)-e(3)) ) mixed = .true.
      if ( Wall_Ghost(xc(bs), sc(1,2*q-1), sc(2,2*q-1), sc(3,2*q-1)) ) mixed = .true.
      if ( Wall_Ghost(xc(bs), sc(1,2*q), sc(2,2*q), sc(3,2*q)) ) mixed = .true.
    enddo

  end function Connection_Mixed


  !> Record r is a 200 face whose viscous flux BC_Rotational_Periodic_Visc computes: faces 5 and 6 of a wedge, face 6 of a
  !> 3-D sector, turned or translated.
  logical function Rotational_Flux_Face ( domain, r ) result ( flux )
    use MOSE_Types_m
    use MOSE_Global_m, only: ndir
    use MOSE_Lib_Metrics, only: delthe
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in) :: r

    flux = .false.
    if ( domain % bc(r) % type /= 2 .or. domain % bc(r) % f < 5 ) return
    if ( ndir < 3 .and. ( delthe >= 0d0 .and. delthe <= 0d0 ) ) return
    if ( ndir == 3 .and. domain % bc(r) % f /= 6 ) return
    flux = .true.

  end function Rotational_Flux_Face


  !> 200 face of record r: a wall ghost cell among the neighbours along the face, in the row of the cell or of its source.
  logical function Rotational_Mixed ( domain, xc, r ) result ( mixed )
    use MOSE_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    type(centres_t), intent(in) :: xc(:)
    integer, intent(in) :: r
    ! Local
    integer :: b, Im, Jm, Km, Ks, t, s, n(3), e(3)

    mixed = .false.
    b  = domain % bc(r) % b
    Im = domain % bc(r) % i ; Jm = domain % bc(r) % j ; Km = domain % bc(r) % k
    n  = domain % blk(b) % dim
    Ks = n(3) - Km + 1
    do t = 1, 2
      if ( n(t) == 1 ) cycle
      e = 0
      e(t) = 1
      do s = -1, 1, 2
        if ( Wall_Ghost(xc(b), Im+s*e(1), Jm+s*e(2), Km) ) mixed = .true.
        if ( Wall_Ghost(xc(b), Im+s*e(1), Jm+s*e(2), Ks) ) mixed = .true.
      enddo
    enddo

  end function Rotational_Mixed


  !> Number of the faces of direction d of block b (interior, between blocks, and 200) with a wall ghost cell in their
  !> stencil.
  integer function Group_Faces ( domain, xc, b, d, bf_first, bf_cnt, bf_idx ) result ( nf )
    use MOSE_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    type(centres_t), intent(in) :: xc(:)
    integer, intent(in) :: b, d, bf_first(:,:), bf_cnt(:,:), bf_idx(:)
    ! Local
    integer :: i, j, k, r, f, ii, n(3), e(3)

    nf = 0
    n = domain % blk(b) % dim
    e = 0
    e(d) = 1
    do k = 1, n(3) - e(3) ; do j = 1, n(2) - e(2) ; do i = 1, n(1) - e(1)
      if ( Interior_Mixed(xc(b), n, d, [i,j,k]) ) nf = nf + 1
    enddo ; enddo ; enddo
    do f = 2*d - 1, 2*d
      do ii = bf_first(b,f), bf_first(b,f) + bf_cnt(b,f) - 1
        r = bf_idx(ii)
        select case ( domain % bc(r) % type )
          case (1)
            if ( Connection_Mixed(domain, xc, r) ) nf = nf + 1
          case (2)
            if ( .not. Rotational_Flux_Face(domain, r) ) cycle
            if ( Rotational_Mixed(domain, xc, r) ) nf = nf + 1
        end select
      enddo
    enddo

  end function Group_Faces


  !> Translation of a periodic pair (MOSE_open 201): centre of this face minus centre of the source face; zero for 101.
  function Periodic_Shift ( domain, r ) result ( t )
    use MOSE_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in) :: r
    real(R8) :: t(3)
    ! Local
    real(R8) :: xfm(3), xfs(3), nf(3)
    integer :: b, bs

    t = 0d0
    if ( domain % bc(r) % open_type /= 201 ) return
    b  = domain % bc(r) % b
    bs = domain % bc(r) % bs
    call Face_Centre_Normal ( domain % blk(b) % node, domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k, &
                              domain % bc(r) % f, xfm, nf )
    call Face_Centre_Normal ( domain % blk(bs) % node, domain % bc(r) % is, domain % bc(r) % js, domain % bc(r) % ks, &
                              domain % bc(r) % fs, xfs, nf )
    t = xfm - xfs

  end function Periodic_Shift


  !> Transposed face Jacobian of the inverse-mean metric of two cells, (M1^-1 + M2^-1)/2: its columns are the mean edges.
  function Mean_Edges ( M1, M2 ) result ( JT )
    implicit none
    real(R8), intent(in) :: M1(3,3), M2(3,3)
    real(R8) :: JT(3,3)

    JT = 0.5d0 * ( Inv3 ( M1 ) + Inv3 ( M2 ) )

  end function Mean_Edges


  !> Metric (J^T)^-1 of face f of cell (i,j,k) of block b, or of the cell itself when f = 0. The run stops when the three
  !> differences do not span the space, |det J^T| <= 1e-12 |D_a x| |D_b x| |D_c x| (a declared limit of stencil).
  function Face_Inverse ( JT, b, i, j, k, f, kind ) result ( Mf )
    use MOSE_Mod_MPI, only: mpi_abort_all
    implicit none
    real(R8), intent(in) :: JT(3,3)
    integer, intent(in) :: b, i, j, k, f
    character(len=*), intent(in) :: kind
    real(R8) :: Mf(3,3)
    ! Local
    real(R8) :: det
    integer :: t

    det = JT(1,1) * ( JT(2,2)*JT(3,3) - JT(2,3)*JT(3,2) ) &
        - JT(1,2) * ( JT(2,1)*JT(3,3) - JT(2,3)*JT(3,1) ) &
        + JT(1,3) * ( JT(2,1)*JT(3,2) - JT(2,2)*JT(3,1) )
    if ( .not. ( abs(det) > 1d-12 * norm2(JT(:,1)) * norm2(JT(:,2)) * norm2(JT(:,3)) ) ) then
      if ( f > 0 ) then
        write(*,'(A,I0,A,3(1X,I0),A,I0,A)') ' [ERROR] diffusive-metric = stencil: block ', b, ', cell', i, j, k, &
                                              ', face ', f, ' ('//kind//')'
      else
        write(*,'(A,I0,A,3(1X,I0),A)') ' [ERROR] diffusive-metric = stencil: block ', b, ', cell', i, j, k, ' ('//kind//')'
      end if
      write(*,'(A)') ' [ERROR]   degenerate face or cell: the metric of the stencil is not defined there. The differences'
      write(*,'(A)') ' [ERROR]   of the cell centres it takes:'
      do t = 1, 3
        write(*,'(A,I0,A,3(1X,ES14.6))') ' [ERROR]   difference ', t, ':', JT(:,t)
      enddo
      write(*,'(A)') ' [ERROR] A declared limit of diffusive-metric = stencil; diffusive-metric = mean does not need it.'
      call mpi_abort_all ( 'metric of diffusive-metric = stencil not defined (see above)' )
    end if
    Mf = Inv3 ( JT )

  end function Face_Inverse


  !> Store the face metric Mf of face (fi,fj,fk) of direction d of block b.
  subroutine Put_Mf ( b, d, fi, fj, fk, Mf )
    implicit none
    integer, intent(in) :: b, d, fi, fj, fk
    real(R8), intent(in) :: Mf(3,3)

    select case (d)
      case (1) ; stm(b) % mf1(:,:,fi,fj,fk) = Mf
      case (2) ; stm(b) % mf2(:,:,fi,fj,fk) = Mf
      case (3) ; stm(b) % mf3(:,:,fi,fj,fk) = Mf
    end select

  end subroutine Put_Mf


  !> Store the column ig of the group metrics of face (fi,fj,fk) of direction d, and group metric g.
  subroutine Put_Ig ( b, d, fi, fj, fk, ig )
    implicit none
    integer, intent(in) :: b, d, fi, fj, fk, ig

    select case (d)
      case (1) ; stm(b) % ig1(fi,fj,fk) = ig
      case (2) ; stm(b) % ig2(fi,fj,fk) = ig
      case (3) ; stm(b) % ig3(fi,fj,fk) = ig
    end select

  end subroutine Put_Ig


  subroutine Put_Mg ( b, d, g, ig, Mg )
    implicit none
    integer, intent(in) :: b, d, g, ig
    real(R8), intent(in) :: Mg(3,3)

    select case (d)
      case (1) ; stm(b) % mg1(:,:,g,ig) = Mg
      case (2) ; stm(b) % mg2(:,:,g,ig) = Mg
      case (3) ; stm(b) % mg3(:,:,g,ig) = Mg
    end select

  end subroutine Put_Mg


  !> Face metrics of the interior faces of block b; with a wall ghost cell in the stencil also one per group.
  subroutine Interior_Face_Metrics ( b, blk, xc, nfill )
    use MOSE_Types_m, only: MOSE_block_type
    implicit none
    integer, intent(in) :: b
    type(MOSE_block_type), intent(in) :: blk
    type(centres_t), intent(in) :: xc
    integer, intent(inout) :: nfill(3)
    ! Local
    integer :: i, j, k, n(3), d, t, i2, j2, k2, g
    integer :: e(3,3)
    real(R8) :: JT(3,3), JTg(3,3)

    n = blk % dim
    e = reshape ( [1,0,0, 0,1,0, 0,0,1], [3,3] )
    do d = 1, 3
      do k = 1, n(3) - e(3,d) ; do j = 1, n(2) - e(2,d) ; do i = 1, n(1) - e(1,d)
        i2 = i + e(1,d) ; j2 = j + e(2,d) ; k2 = k + e(3,d)
        JT = Mean_Edges ( blk % M(i,j,k) % c, blk % M(i2,j2,k2) % c )
        do t = 1, 3
          if ( t == d .or. n(t) == 1 ) cycle
          JT(:,t) = 0.25d0 * ( ( xc % x(:,i +e(1,t),j +e(2,t),k +e(3,t)) - xc % x(:,i -e(1,t),j -e(2,t),k -e(3,t)) ) &
                             + ( xc % x(:,i2+e(1,t),j2+e(2,t),k2+e(3,t)) - xc % x(:,i2-e(1,t),j2-e(2,t),k2-e(3,t)) ) )
        enddo
        call Put_Mf ( b, d, i, j, k, Face_Inverse ( JT, b, i, j, k, 2*d, 'interior' ) )
        if ( .not. Interior_Mixed(xc, n, d, [i,j,k]) ) cycle
        nfill(d) = nfill(d) + 1
        call Put_Ig ( b, d, i, j, k, nfill(d) )
        do g = 1, NG
          JTg = JT
          do t = 1, 3
            if ( t == d .or. n(t) == 1 ) cycle
            JTg(:,t) = 0.25d0 * ( ( Pos(xc, i +e(1,t), j +e(2,t), k +e(3,t), g) - Pos(xc, i -e(1,t), j -e(2,t), k -e(3,t), g) ) &
                                + ( Pos(xc, i2+e(1,t), j2+e(2,t), k2+e(3,t), g) - Pos(xc, i2-e(1,t), j2-e(2,t), k2-e(3,t), g) ) )
          enddo
          call Put_Mg ( b, d, g, nfill(d), Face_Inverse ( JTg, b, i, j, k, 2*d, 'interior' ) )
        enddo
      enddo ; enddo ; enddo
    enddo

  end subroutine Interior_Face_Metrics


  !> Face metric of the face of record r between blocks, stored on the face of block b: the two cells in the order of growing
  !> index of block b and their tangential neighbours, for the ghost cell the cells of the source block of Pg(:,3:6).
  subroutine Connection_Face_Metric ( domain, xc, r, nfill )
    use MOSE_Types_m
    use MOSE_Parameters_m, only: guide
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    type(centres_t), intent(in) :: xc(:)
    integer, intent(in) :: r
    integer, intent(inout) :: nfill(3)
    ! Local
    integer :: b, bs, Im, Jm, Km, Fm, Ig, Jg, Kg, dir, fi, fj, fk, t, tb(2), q, n(3), g
    integer :: e(3,3), sc(3,4)
    real(R8) :: JT(3,3), xg(3,4), shift(3), dloc(3), dgh(3), JTg(3,3)

    b  = domain % bc(r) % b
    bs = domain % bc(r) % bs
    Im = domain % bc(r) % i ; Jm = domain % bc(r) % j ; Km = domain % bc(r) % k
    Fm = domain % bc(r) % f
    Ig = Im - guide(Fm,1) ; Jg = Jm - guide(Fm,2) ; Kg = Km - guide(Fm,3)
    n  = domain % blk(b) % dim
    e  = reshape ( [1,0,0, 0,1,0, 0,0,1], [3,3] )
    call Face_Idx ( Fm, dir, Im, Jm, Km, fi, fj, fk )
    select case (dir)
      case (1) ; tb = [2, 3]
      case (2) ; tb = [1, 3]
      case default ; tb = [1, 2]
    end select

    call Record_Source_Neighbours ( domain, r, sc )
    shift = Periodic_Shift ( domain, r )
    do q = 1, 4
      xg(:,q) = xc(bs) % x(:,sc(1,q),sc(2,q),sc(3,q)) + shift
    enddo

    if ( mod(Fm,2) == 0 ) then
      JT = Mean_Edges ( domain % blk(b) % M(Im,Jm,Km) % c, domain % blk(b) % M(Ig,Jg,Kg) % c )
    else
      JT = Mean_Edges ( domain % blk(b) % M(Ig,Jg,Kg) % c, domain % blk(b) % M(Im,Jm,Km) % c )
    end if
    do q = 1, 2
      t = tb(q)
      if ( n(t) == 1 ) cycle
      dloc = xc(b) % x(:,Im+e(1,t),Jm+e(2,t),Km+e(3,t)) - xc(b) % x(:,Im-e(1,t),Jm-e(2,t),Km-e(3,t))
      dgh  = xg(:,2*q) - xg(:,2*q-1)
      if ( mod(Fm,2) == 0 ) then
        JT(:,t) = 0.25d0 * ( dloc + dgh )
      else
        JT(:,t) = 0.25d0 * ( dgh + dloc )
      end if
    enddo
    call Put_Mf ( b, dir, fi, fj, fk, Face_Inverse ( JT, b, Im, Jm, Km, Fm, 'between blocks' ) )

    if ( .not. Connection_Mixed(domain, xc, r) ) return
    nfill(dir) = nfill(dir) + 1
    call Put_Ig ( b, dir, fi, fj, fk, nfill(dir) )
    do g = 1, NG
      JTg = JT
      do q = 1, 2
        t = tb(q)
        if ( n(t) == 1 ) cycle
        dloc = Pos(xc(b), Im+e(1,t), Jm+e(2,t), Km+e(3,t), g) - Pos(xc(b), Im-e(1,t), Jm-e(2,t), Km-e(3,t), g)
        dgh  = Pos(xc(bs), sc(1,2*q), sc(2,2*q), sc(3,2*q), g) - Pos(xc(bs), sc(1,2*q-1), sc(2,2*q-1), sc(3,2*q-1), g)
        if ( mod(Fm,2) == 0 ) then
          JTg(:,t) = 0.25d0 * ( dloc + dgh )
        else
          JTg(:,t) = 0.25d0 * ( dgh + dloc )
        end if
      enddo
      call Put_Mg ( b, dir, g, nfill(dir), Face_Inverse ( JTg, b, Im, Jm, Km, Fm, 'between blocks' ) )
    enddo

  end subroutine Connection_Face_Metric


  !> Face metric of a symmetry face (300) of block b: the cell and its mirror image, the tangential differences of the cell
  !> and of the mirror images of its neighbours. One cell across: nothing to store; a face of zero area: the cell metric.
  subroutine Symmetry_Face_Metric ( blk, xc, rec, b )
    use MOSE_Types_m
    implicit none
    type(MOSE_block_type), intent(in) :: blk
    type(centres_t), intent(in) :: xc
    type(MOSE_bc_type), intent(in) :: rec
    integer, intent(in) :: b
    ! Local
    integer :: Im, Jm, Km, Fm, dir, fi, fj, fk, t, n(3), modfm2
    integer :: e(3,3)
    real(R8) :: JT(3,3), xf(3), nf(3), x1(3), xp(3), xm(3)

    Im = rec % i ; Jm = rec % j ; Km = rec % k ; Fm = rec % f
    n = blk % dim
    e = reshape ( [1,0,0, 0,1,0, 0,0,1], [3,3] )
    call Face_Idx ( Fm, dir, Im, Jm, Km, fi, fj, fk )
    if ( n(dir) == 1 ) return
    if ( .not. ( blk % dir(dir) % f(fi,fj,fk) % a > 0d0 ) ) then
      call Put_Mf ( b, dir, fi, fj, fk, blk % M(Im,Jm,Km) % c )
      return
    end if
    modfm2 = 1 - 2 * mod(Fm,2)
    call Face_Centre_Normal ( blk % node, Im, Jm, Km, Fm, xf, nf )
    x1 = xc % x(:,Im,Jm,Km)
    JT = Inv3 ( blk % M(Im,Jm,Km) % c )
    JT(:,dir) = ( Mirror ( x1, xf, nf ) - x1 ) * modfm2
    do t = 1, 3
      if ( t == dir .or. n(t) == 1 ) cycle
      xp = Pos ( xc, Im+e(1,t), Jm+e(2,t), Km+e(3,t), 3 )        ! the velocity (the only gradient of BC_Symmetry_Visc)
      xm = Pos ( xc, Im-e(1,t), Jm-e(2,t), Km-e(3,t), 3 )
      JT(:,t) = 0.25d0 * ( ( xp - xm ) + ( Mirror ( xp, xf, nf ) - Mirror ( xm, xf, nf ) ) )
    enddo
    call Put_Mf ( b, dir, fi, fj, fk, Face_Inverse ( JT, b, Im, Jm, Km, Fm, 'symmetry' ) )

  end subroutine Symmetry_Face_Metric


  !> The inverse-mean metric of a 200 face (MOSE_open Rotational_Periodic_Face_Metric, the record's rM): the metrics of the
  !> cell and of its image, the source turned (3-D sector) or the k ghost (wedge).
  function Rotational_Mean_Metric ( Im, Jm, Km, Fm, blk ) result ( M )
    use MOSE_Types_m, only: MOSE_block_type
    use MOSE_Global_m, only: ndir
    use MOSE_Parameters_m, only: guide
    use MOSE_Lib_Metrics, only: delthe
    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm
    type(MOSE_block_type), intent(in) :: blk
    real(R8) :: M(3,3)
    ! Local
    integer :: Kg, Ks, d
    real(R8) :: Mg(3,3), g2, g3

    Kg = Km - guide(Fm,3)
    Ks = Km
    if ( ndir == 3 ) Ks = blk % dim(3) - Km + 1
    if ( ndir == 3 ) then
      Mg = blk % M(Im,Jm,Ks) % c
      do d = 1, 3
        g2 = Mg(d,2) ; g3 = Mg(d,3)
        Mg(d,2) = g2 * cos(delthe) + guide(Fm,3) * g3 * sin(delthe)
        Mg(d,3) = g2 * sin(delthe) * (-guide(Fm,3)) + g3 * cos(delthe)
      end do
    else
      Mg = blk % M(Im,Jm,Kg) % c
    end if
    M = Inv3 ( 0.5d0 * ( Inv3 ( blk % M(Im,Jm,Km) % c ) + Inv3 ( Mg ) ) )

  end function Rotational_Mean_Metric


  !> Face metric of a 200 face whose viscous flux BC_Rotational_Periodic_Visc computes: across the face the image minus the
  !> cell along growing k; along the face the differences of the row of the cell and of the row of the source turned.
  subroutine Rotational_Face_Metric ( domain, xc, r, nfill )
    use MOSE_Types_m
    use MOSE_Parameters_m, only: guide
    use MOSE_Lib_Metrics, only: delthe
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    type(centres_t), intent(in) :: xc(:)
    integer, intent(in) :: r
    integer, intent(inout) :: nfill(3)
    ! Local
    integer :: b, Im, Jm, Km, Fm, Kg, Ks, dir, fi, fj, fk, t, g, n(3), modfm2
    integer :: e(3,3)
    real(R8) :: JT(3,3), JTg(3,3), Rt(3,3), ang

    if ( .not. Rotational_Flux_Face(domain, r) ) return
    b  = domain % bc(r) % b
    Im = domain % bc(r) % i ; Jm = domain % bc(r) % j ; Km = domain % bc(r) % k
    Fm = domain % bc(r) % f
    n  = domain % blk(b) % dim
    e  = reshape ( [1,0,0, 0,1,0, 0,0,1], [3,3] )
    Kg = Km - guide(Fm,3)
    Ks = n(3) - Km + 1
    modfm2 = 1 - 2 * mod(Fm,2)
    call Face_Idx ( Fm, dir, Im, Jm, Km, fi, fj, fk )
    ang = delthe
    if ( Fm == 5 ) ang = -delthe
    Rt = reshape ( [1d0, 0d0, 0d0, 0d0, cos(ang), sin(ang), 0d0, -sin(ang), cos(ang)], [3,3] )

    JT = Inv3 ( Rotational_Mean_Metric ( Im, Jm, Km, Fm, domain % blk(b) ) )
    JT(:,3) = ( xc(b) % x(:,Im,Jm,Kg) - xc(b) % x(:,Im,Jm,Km) ) * modfm2
    do t = 1, 2
      if ( n(t) == 1 ) cycle
      JT(:,t) = 0.25d0 * ( ( xc(b) % x(:,Im+e(1,t),Jm+e(2,t),Km) - xc(b) % x(:,Im-e(1,t),Jm-e(2,t),Km) ) &
                         + matmul ( Rt, xc(b) % x(:,Im+e(1,t),Jm+e(2,t),Ks) - xc(b) % x(:,Im-e(1,t),Jm-e(2,t),Ks) ) )
    enddo
    call Put_Mf ( b, dir, fi, fj, fk, Face_Inverse ( JT, b, Im, Jm, Km, Fm, 'type 200' ) )

    if ( .not. Rotational_Mixed(domain, xc, r) ) return
    nfill(dir) = nfill(dir) + 1
    call Put_Ig ( b, dir, fi, fj, fk, nfill(dir) )
    do g = 1, NG
      JTg = JT
      do t = 1, 2
        if ( n(t) == 1 ) cycle
        JTg(:,t) = 0.25d0 * ( ( Pos(xc(b), Im+e(1,t), Jm+e(2,t), Km, g) - Pos(xc(b), Im-e(1,t), Jm-e(2,t), Km, g) ) &
                            + matmul ( Rt, Pos(xc(b), Im+e(1,t), Jm+e(2,t), Ks, g) - Pos(xc(b), Im-e(1,t), Jm-e(2,t), Ks, g) ) )
      enddo
      call Put_Mg ( b, dir, g, nfill(dir), Face_Inverse ( JTg, b, Im, Jm, Km, Fm, 'type 200' ) )
    enddo

  end subroutine Rotational_Face_Metric


  !> Wall faces (GPU types 5 = 301, 6 = 302): the face metric of the wall gradient (rec_wm) and the tangential differences
  !> of the 302 wall temperature (rec_wdt). Across the face modfm3 (x_c - x_f); along the wall the differences of the
  !> centres of the neighbouring wall faces of the same block face and type, central or one-sided; with one cell or no
  !> neighbour the edge of the cell and no difference.
  subroutine Wall_Face_Stencils ( domain, xc, bf_first, bf_cnt, bf_idx )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block, mpi_abort_all
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    type(centres_t), intent(in) :: xc(:)
    integer, intent(in) :: bf_first(:,:), bf_cnt(:,:), bf_idx(:)
    ! Local
    integer, allocatable :: map(:,:)
    integer :: b, f, ii, r, rn(2), q, s, dir, tb(2), n(3), c(3), cn(3), typ, nside
    real(R8) :: JT(3,3), xf(3), nf(3), xfn(3,2), Ac(3,3), dT

    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      n = domain % blk(b) % dim
      do f = 1, 6
        if ( bf_cnt(b,f) == 0 ) cycle
        dir = (f + 1) / 2
        select case (dir)
          case (1) ; tb = [2, 3]
          case (2) ; tb = [1, 3]
          case default ; tb = [1, 2]
        end select
        allocate ( map(n(tb(1)), n(tb(2))) )
        map = 0
        do ii = bf_first(b,f), bf_first(b,f) + bf_cnt(b,f) - 1
          r = bf_idx(ii)
          if ( .not. Is_Wall(domain % bc(r) % type) ) cycle
          c = [domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k]
          map(c(tb(1)), c(tb(2))) = r
        enddo
        do ii = bf_first(b,f), bf_first(b,f) + bf_cnt(b,f) - 1
          r = bf_idx(ii)
          typ = domain % bc(r) % type
          if ( .not. Is_Wall(typ) ) cycle
          c = [domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k]
          call Face_Centre_Normal ( domain % blk(b) % node, c(1), c(2), c(3), f, xf, nf )
          if ( .not. ( norm2(nf) > 0d0 ) ) then
            write(*,'(A,I0,A,3(1X,I0),A,I0,A)') ' [ERROR] diffusive-metric = stencil: block ', b, ', cell', c, ', face ', &
                                                  f, ' (wall): a wall on a face of zero area (an axis).'
            write(*,'(A)') ' [ERROR]   Its gradient is not defined there: use the symmetry condition (300) on the axis.'
            call mpi_abort_all ( 'wall on a face of zero area (see above)' )
          end if
          Ac = Inv3 ( domain % blk(b) % M(c(1),c(2),c(3)) % c )
          JT = 0d0
          JT(:,dir) = Modfm3_Of(f) * ( xc(b) % x(:,c(1),c(2),c(3)) - xf )
          rec_wdt(:,r) = 0d0
          do q = 1, 2
            rn = 0
            do s = 1, 2
              cn = c
              cn(tb(q)) = c(tb(q)) + 3 - 2*s
              if ( cn(tb(q)) < 1 .or. cn(tb(q)) > n(tb(q)) ) cycle
              rn(s) = map(cn(tb(1)), cn(tb(2)))
              if ( rn(s) /= 0 ) then
                if ( domain % bc(rn(s)) % type /= typ ) rn(s) = 0
              end if
              if ( rn(s) /= 0 ) then
                call Face_Centre_Normal ( domain % blk(b) % node, cn(1), cn(2), cn(3), f, xfn(:,s), nf )
              end if
            enddo
            nside = count ( rn /= 0 )
            if ( n(tb(q)) == 1 .or. nside == 0 ) then
              JT(:,tb(q)) = Ac(:,tb(q))
              cycle
            end if
            dT = 0d0
            if ( nside == 2 ) then
              JT(:,tb(q)) = 0.5d0 * ( xfn(:,1) - xfn(:,2) )
              if ( typ == 6 ) dT = 0.5d0 * ( domain % bc(rn(1)) % Tw - domain % bc(rn(2)) % Tw )
            elseif ( rn(1) /= 0 ) then
              JT(:,tb(q)) = xfn(:,1) - xf
              if ( typ == 6 ) dT = domain % bc(rn(1)) % Tw - domain % bc(r) % Tw
            else
              JT(:,tb(q)) = xf - xfn(:,2)
              if ( typ == 6 ) dT = domain % bc(r) % Tw - domain % bc(rn(2)) % Tw
            end if
            rec_wdt(q,r) = dT
          enddo
          rec_wm(:,:,r) = Face_Inverse ( JT, b, c(1), c(2), c(3), f, 'wall' )
          rec_wst(r) = .true.
        enddo
        deallocate ( map )
      enddo
    enddo

  contains

    logical function Is_Wall ( t )
      integer, intent(in) :: t
      Is_Wall = ( t == 5 .or. t == 6 )
    end function Is_Wall

    !> modfm3: +2 on the faces 1, 3, 5, -2 on 2, 4, 6.
    integer function Modfm3_Of ( face )
      integer, intent(in) :: face
      Modfm3_Of = 2 * ( 2 * mod(face,2) - 1 )
    end function Modfm3_Of

  end subroutine Wall_Face_Stencils


  !> Cell metrics of the source terms of the turbulence models (RANS runs): M = (J_c^T)^-1, J_c^T(:,d) = (x_{c+e_d} -
  !> x_{c-e_d})/2 with the positions of the group (ms velocity, msc density, mst turbulence variables where their position
  !> is not that of the velocity), and msa for the velocity gradients of SA-RC: behind 101/201 and a sector turned about x
  !> the position of the cell across (Ghost_Velocity_Gradient), behind the other faces the cell itself. Ghost layers keep
  !> the cell metric.
  subroutine Cell_Source_Metrics ( domain, xc, bf_first, bf_cnt, bf_idx )
    use MOSE_Types_m
    use MOSE_Global_m, only: gc, ndir
    use MOSE_Parameters_m, only: guide
    use MOSE_Lib_Metrics, only: delthe
    use MOSE_Mod_MPI, only: is_local_block
    use MOSE_IO_RANS, only: obj_rans
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    type(centres_t), intent(in) :: xc(:)
    integer, intent(in) :: bf_first(:,:), bf_cnt(:,:), bf_idx(:)
    ! Local
    integer, parameter :: gs(3) = [3, 2, 4]
    integer :: b, i, j, k, d, s, m, n(3), c(3), cn(3), f, ii, r, g(3)
    real(R8) :: JT(3,3,3), JTa(3,3), Ac(3,3), xs(3), xg(3,2,3), xa(3,2)
    logical :: rc, turb, turned
    logical, allocatable :: across(:,:,:)

    rc = obj_rans % SpalartShur
    turned = ndir == 3 .and. .not. ( delthe >= 0d0 .and. delthe <= 0d0 )
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      n = domain % blk(b) % dim
      turb = any ( btest(xc(b) % em, 2) .neqv. btest(xc(b) % em, 3) )
      if ( rc ) then
        allocate ( across(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc) )
        across = .false.
        do f = 1, 6
          do ii = bf_first(b,f), bf_first(b,f) + bf_cnt(b,f) - 1
            r = bf_idx(ii)
            select case ( domain % bc(r) % type )
              case (1)
              case (2)
                if ( .not. turned ) cycle
              case default
                cycle
            end select
            g = [ domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k ] - guide(f,:)
            across(g(1),g(2),g(3)) = .true.
          enddo
        enddo
      end if
      allocate ( stm(b) % ms(3,3,1-gc:n(1)+gc,1-gc:n(2)+gc,1-gc:n(3)+gc) )
      allocate ( stm(b) % msc, mold = stm(b) % ms )
      allocate ( stm(b) % mst, mold = stm(b) % ms )   ! = ms where the turbulence variables sit with the velocity
      if ( rc ) allocate ( stm(b) % msa, mold = stm(b) % ms )
      stm(b) % ms = domain % blk(b) % m_f
      stm(b) % msc = domain % blk(b) % m_f
      stm(b) % mst = domain % blk(b) % m_f
      if ( rc ) stm(b) % msa = domain % blk(b) % m_f
      do k = 1, n(3) ; do j = 1, n(2) ; do i = 1, n(1)
        c = [i, j, k]
        xs = xc(b) % x(:,i,j,k)
        Ac = Inv3 ( domain % blk(b) % M(i,j,k) % c )
        do d = 1, 3
          if ( n(d) == 1 ) then
            do m = 1, 3
              JT(:,d,m) = Ac(:,d)
            enddo
            JTa(:,d) = Ac(:,d)
            cycle
          end if
          do s = 1, 2
            cn = c
            cn(d) = c(d) + 3 - 2*s
            do m = 1, 3
              xg(:,s,m) = Pos ( xc(b), cn(1), cn(2), cn(3), gs(m) )
            enddo
            xa(:,s) = xc(b) % x(:,cn(1),cn(2),cn(3))
            if ( rc .and. ( cn(d) < 1 .or. cn(d) > n(d) ) ) then
              if ( .not. across(cn(1),cn(2),cn(3)) ) xa(:,s) = xs
            end if
          enddo
          do m = 1, 3
            JT(:,d,m) = 0.5d0 * ( xg(:,1,m) - xg(:,2,m) )
          enddo
          JTa(:,d) = 0.5d0 * ( xa(:,1) - xa(:,2) )
        enddo
        stm(b) % ms(:,:,i,j,k) = Face_Inverse ( JT(:,:,1), b, i, j, k, 0, 'cell, source terms, velocity' )
        stm(b) % msc(:,:,i,j,k) = Face_Inverse ( JT(:,:,2), b, i, j, k, 0, 'cell, source terms, density' )
        if ( turb ) then
          stm(b) % mst(:,:,i,j,k) = Face_Inverse ( JT(:,:,3), b, i, j, k, 0, 'cell, source terms, turbulence variables' )
        else
          stm(b) % mst(:,:,i,j,k) = stm(b) % ms(:,:,i,j,k)   ! MOSE_open Source_Metrics: Mt => Mi
        end if
        if ( rc ) stm(b) % msa(:,:,i,j,k) = Face_Inverse ( JTa, b, i, j, k, 0, 'cell, SA-RC' )
      enddo ; enddo ; enddo
      if ( allocated(across) ) deallocate ( across )
    enddo

  end subroutine Cell_Source_Metrics

end module MOSE_Lib_Stencil_Metrics

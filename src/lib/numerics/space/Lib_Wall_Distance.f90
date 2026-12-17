!> Exact wall distance of MOSE_open 1.0.0 (Lib_Metrics.f90 of MOSE_open: module data of the wall faces, K_Move_Per_Cell,
!> Compute_Yn and its helpers Cell_Centre ... Cross3), ported to MOSE-GPU.
!> The distance of a cell centre is the minimum distance to
!> the wall surface, the union of the bilinear wall faces, with the periodic images of the wall across 201 and 200; on an
!> axisymmetric wedge it is measured in the meridional plane. The GPU Compute_Yn (Lib_Metrics) measured the distance to the
!> nearest wall-face centre without images (WallDistance of the MOSE_open tests: errors 0.11 at a corner, 0.16 on an arc,
!> 3 to 350 across periodic boundaries).
!> Changes from MOSE_open, all of type: Compute_Yn -> Compute_Yn_Exact with the angle delthe as an argument (it lives in
!> Lib_Metrics, which uses this module); 101/201 -> type 1 (201 from open_type, Periodic_201), 200 -> type 2; no wall
!> roughness (refused by the GPU reader: facekr = 0, no blk%k_rough); mpi_stop_all -> mpi_abort_all.
!> yn_exact (default .true.) selects it in Lib_Metrics Compute_Yn; .false. keeps the distance to the nearest face centre.
module MOSE_Lib_Wall_Distance
  use iso_fortran_env, only: I4 => int32, R8 => real64, IK8 => int64
  use MOSE_General_Types_m
  use MOSE_Types_m
  use MOSE_Global_m

  implicit none
  private
  public :: Compute_Yn_Exact
  logical, public :: yn_exact = .true.   ! .false.: the distance to the nearest wall-face centre of Lib_Metrics Compute_Yn

  ! The angle of the axisymmetric wedge or of the 3-D sectors (Lib_Metrics delthe), set by Compute_Yn_Exact
  real(R8) :: delthe = 0d0

  ! Wall faces of Compute_Yn, read by the distance functions while the k-d tree is queried: for face n, wall_corner(:,1:4,n)
  ! are its corners in cyclic order and wall_corner(:,0,n) their mean; on an axisymmetric wedge (wall_meridional) the
  ! corners are in the meridional plane (x, r, 0), where corners 1 and 2 are the ends of the trace of the face. Across
  ! periodic boundaries each face is moved, whole, by a periodic translation (Wall_Images). wall_fast(n): the face takes
  ! the four triangles of Wall_Face_Distance, which are the face to the resolution of its coordinates (Face_Fast_Test);
  ! otherwise the certified minimum over the bilinear face (Bilinear_Face_Distance). wall_ghat(n): an upper bound of the gap
  ! between those triangles and the face; wall_fan_ok(n): the triangles are conditioned enough for the margin of the filter
  ! of the second pass (Wall_Distance_Blk); wall_radius(n): every point of the face lies within it of wall_corner(:,0,n).
  real(R8), allocatable :: wall_corner(:,:,:)
  logical               :: wall_meridional = .false.
  logical,  allocatable :: wall_fast(:), wall_fan_ok(:)
  real(R8), allocatable :: wall_ghat(:), wall_radius(:)
  ! Upper bound of the wall distance of the point being searched, from the first pass of Wall_Distance_Blk, and the least
  ! distance computed so far in the second, read by the filter of the second pass (Wall_Exact_Distance): one per thread
  real(R8)              :: wall_upper = 0d0, wall_least = 0d0
  ! The four triangles in local coordinates (Local_Fan_Distance) of the faces met in the first pass of a point, with the
  ! image of the wall they were met in (wall_image): the second pass of the same point takes them from this table instead of
  ! computing them again. A slot holds face, image, the point it belongs to (fanc_tag against fanc_now, which grows by one
  ! for each point, so that the table needs no clearing) and the value; a full table only means more computing. One table
  ! per thread
  integer, parameter    :: FANC = 1024
  integer               :: fanc_face(0:FANC-1) = 0, fanc_img(0:FANC-1) = 0, wall_image = 0
  integer(IK8)          :: fanc_tag(0:FANC-1) = 0, fanc_now = 0
  real(R8)              :: fanc_val(0:FANC-1) = 0d0
  !$omp threadprivate(wall_upper, wall_least, fanc_face, fanc_img, fanc_tag, fanc_now, fanc_val, wall_image)

contains

  pure function K_Move_Per_Cell ( blk, ktop ) result ( cell )
    type(MOSE_block_type), intent(in) :: blk
    integer, intent(in)               :: ktop
    real(R8)                          :: cell
    ! Local
    integer  :: i, j, k
    real(R8) :: s

    cell = 0d0
    do j = 0, blk % dim(2)
      do i = 0, blk % dim(1)
        s = 0d0
        do k = 1, ktop
          s = s + maxval ( abs ( blk % node(i,j,k) % c - blk % node(i,j,k-1) % c ) )
        enddo
        cell = max ( cell, s )
      enddo
    enddo
    cell = cell / ktop

  end function K_Move_Per_Cell


  subroutine Compute_Yn_Exact ( blk, bc, nb, nbound, delthe_in )
    use MOSE_Lib_KDTree, only: kdtree_t, kdtree_build, kdtree_free
    use MOSE_Mod_MPI,    only: is_local_block, mpi_stop_all => mpi_abort_all
    implicit none
    integer, intent(in)                                  :: nb, nbound
    real(R8), intent(in)                                 :: delthe_in   ! the angle of the wedge or sector (Lib_Metrics delthe)
    type(MOSE_block_type), dimension(nb), intent(inout)  :: blk
    type(MOSE_bc_type), dimension(nbound), intent(in)    :: bc
    ! Local
    real(R8), allocatable :: facex(:), facey(:), facez(:), facekr(:), facer(:)
    real(R8) :: corner(3,4)
    integer :: Fm, Bm, Im, Jm, Km, l, b, nwall, n
    logical, dimension(nb) :: needs_yn
    logical :: all_fast
    type(kdtree_t) :: wall_tree
    ! Periodic images of the wall: image n is the wall turned about the x axis by img_angle(n), then translated by
    ! img_shift(:,n); wall_box(:,1:2) are the low and high corners of the box around the wall faces. Lattice of the
    ! periodic translations: basis(:,1:nv) and its dual basis dual(:,1:nv) (dual(:,i) . basis(:,j) = 1 if i = j, 0
    ! otherwise); the wall faces, and each cell centre before its search, are moved into the cell of the lattice
    ! around anchor (Wall_Images, Reduced_Point)
    integer               :: nimg, nv
    real(R8), allocatable :: img_shift(:,:), img_angle(:)
    real(R8)              :: wall_box(3,2), basis(3,3), dual(3,3), anchor(3)

    ! Validation switch: checks every yn against a brute-force scan, roughly
    ! doubling setup cost.  Keep .false. in production.
    logical, parameter  :: DEBUG_KDTREE = .false.
    real(R8), parameter :: KDTREE_TOL   = 1.0e-10_R8

    ! The distance is the minimum distance from the cell centre to the wall surface
    ! (NASA Turbulence Modeling Resource, Spalart-Allmaras page: not the distance to
    ! the nearest wall node or face centre; next to a convex corner, the distance to
    ! the corner), the union of the wall faces, each the bilinear face through its four
    ! nodes. On a 2-D axisymmetric wedge it is measured in the meridional plane
    ! (x, r), from the wall curve: that is the distance to the wall surface of
    ! revolution, whatever the angle of the wedge. Same wedge test as the wedge
    ! stress (Lib_BC_Fluxes_Rotational), delthe of either sign.
    delthe = delthe_in
    wall_meridional = ndir == 2 .and. .not. ( delthe >= 0d0 .and. delthe <= 0d0 )

    nwall = 0
    do l = 1, nbound
      if ( Is_Wall(bc(l) % type) ) nwall = nwall + 1
    enddo
    allocate ( wall_corner(3, 0:4, max(nwall,1)) )
    allocate ( facex(max(nwall,1)), facey(max(nwall,1)), facez(max(nwall,1)), facekr(max(nwall,1)), facer(max(nwall,1)) )

    nwall=0

    ! bc vector processing.
    do l = 1, nbound

      if ( Is_Wall(bc(l) % type) ) then

        Bm = bc(l) % b
        Im = bc(l) % i
        Jm = bc(l) % j
        Km = bc(l) % k
        Fm = bc(l) % f
        nwall = nwall+1

        ! Boundary face nodes, in cyclic order around the face.
        corner = Face_Corners ( blk(Bm), Im, Jm, Km, Fm )

        if ( wall_meridional ) then
          ! Faces 1-4 of a wedge cell cross the meridional plane along a segment,
          ! whose ends are nodes 1 and 2 (the same x and r as nodes 4 and 3).
          if ( Fm > 4 ) error stop 'Compute_Yn: a wall on a face of the axisymmetric wedge (faces 5-6) is not possible'
          wall_corner(:,1,nwall) = Meridional ( corner(:,1) )
          wall_corner(:,2,nwall) = Meridional ( corner(:,2) )
          wall_corner(:,3,nwall) = wall_corner(:,2,nwall)
          wall_corner(:,4,nwall) = wall_corner(:,1,nwall)
        else
          wall_corner(:,1:4,nwall) = corner
        end if

        ! Face centre (mean of the corners) and radius: every point of the face lies
        ! within the radius of the centre, with a margin for round-off.
        wall_corner(:,0,nwall) = 0.25d0 * ( wall_corner(:,1,nwall) + wall_corner(:,2,nwall) + &
                                            wall_corner(:,3,nwall) + wall_corner(:,4,nwall) )
        facex(nwall) = wall_corner(1,0,nwall)
        facey(nwall) = wall_corner(2,0,nwall)
        facez(nwall) = wall_corner(3,0,nwall)
        facer(nwall) = 0d0
        do n = 1, 4
          facer(nwall) = max ( facer(nwall), norm2 ( wall_corner(:,n,nwall) - wall_corner(:,0,nwall) ) )
        enddo
        facer(nwall) = facer(nwall) * ( 1d0 + 1d-10 )

        ! Face sand-grain roughness, inherited by the cells it is nearest to.
        facekr(nwall) = 0d0   ! MOSE-GPU refuses the wall roughness (IO_BC_Open Refuse_Unsupported_Wall_Extras)

      endif

    enddo

    ! After bc processing nwall is the viscous face counter.
    !
    ! Blocks needing yn here: the locally-owned ones, the remote sources of a
    ! local block-connection BC (Yn_Connection reads blk(Bs)%yn), and on root
    ! all of them, for the eddy viscosity it assembles for the solution file.
    ! The rest keep the zero First_Touch_Block wrote and are read by no one.
    needs_yn = .false.
    do b = 1, nb
      if ( is_local_block(b) ) needs_yn(b) = .true.
    enddo
    do l = 1, nbound
      if ( bc(l)%type == 1 .and. is_local_block(bc(l)%b) ) &   ! 101 and 201 are type 1 on the GPU
        needs_yn(bc(l)%bs) = .true.
    enddo
    ! (MOSE_open: on root all of them, for the eddy viscosity of its solution file. The GPU computes yn on the local
    ! blocks and the sources of their connections only, as its Compute_Yn did: the blocks of other ranks are not allocated here.)

    ! No wall anywhere in the domain: leave behind the same sentinel the
    ! brute-force scan did, rather than the k-d tree's huge().
    if ( nwall == 0 ) then
      do b = 1, nb
        if (.not. needs_yn(b)) cycle
        blk(b) % yn ( 1:blk(b)%dim(1), 1:blk(b)%dim(2), 1:blk(b)%dim(3) ) = 1d8
      enddo
      deallocate ( wall_corner )
      return
    end if

    ! Periodic images of the wall. Across a periodic connection (201), and across type
    ! 200 on faces 5-6 of a 3-D mesh without sectors, the mesh goes on translated; across
    ! the rotational periodicity of a 3-D sector (200 on faces 5-6) it goes on turned by
    ! delthe about the x axis: the wall nearest to a cell can be an image of the wall
    ! across those boundaries, and the distance is the minimum over the images too.
    ! The wall faces are moved into one cell of the lattice of the translations, and
    ! so is each cell centre before its search: a few images then suffice, whatever
    ! the size of the mesh against its periods.
    call Wall_Images ( )

    ! Fast path or certified minimum, face by face, on the faces as the search takes them
    ! (moved by Wall_Images). On an axisymmetric wedge the faces are segments of the
    ! meridional plane, whose distance is exact.
    allocate ( wall_fast(nwall), wall_fan_ok(nwall), wall_ghat(nwall), wall_radius(nwall) )
    do n = 1, nwall
      wall_radius(n) = facer(n)
      if ( wall_meridional ) then
        wall_fast(n) = .true.
        wall_fan_ok(n) = .true.
        wall_ghat(n) = 0d0
      else
        call Face_Fast_Test ( wall_corner(:,1:4,n), wall_fast(n), wall_ghat(n), wall_fan_ok(n) )
      end if
    enddo
    all_fast = all ( wall_fast )

    ! One k-d tree over the wall-face centres, with the face radii, shared by every
    ! block and thread: it hands the point-face distance only the faces that can
    ! still be nearer than the nearest found so far (centre within that distance
    ! plus the face radius).
    call kdtree_build ( wall_tree, facex(1:nwall), facey(1:nwall), facez(1:nwall), nwall, facer(1:nwall) )

    ! Compute distance in block b by querying the shared k-d tree.
    do b = 1, nb
      if (.not. needs_yn(b)) cycle
      call Wall_Distance_Blk ( blk(b), wall_tree, facekr(1:nwall) )
    enddo

    ! Validation, off unless DEBUG_KDTREE: prints max |tree - brute| per block
    ! and aborts past KDTREE_TOL.
    if ( DEBUG_KDTREE ) then
      do b = 1, nb
        if (.not. needs_yn(b)) cycle
        call Validate_Tree_Yn ( blk(b), nwall, b )
      enddo
    end if

    call kdtree_free ( wall_tree )
    deallocate ( wall_corner, img_shift, img_angle, wall_fast, wall_fan_ok, wall_ghat, wall_radius )

    contains

      !> A translational periodic connection (MOSE_open 201). On the GPU 101 and 201 are both type 1: the MOSE_open id is
      !> kept in open_type. A file of the GPU dialect (open_type = 0) does not tell them apart: every type-1 record is taken
      !> (a plain connection gives the zero translation, which Wall_Images drops; its cells enter hmin, the scale of the
      !> tolerance only).
      logical function Periodic_201 ( l )
        implicit none
        integer, intent(in) :: l
        Periodic_201 = bc(l) % type == 1 .and. ( bc(l) % open_type == 201 .or. bc(l) % open_type == 0 )
      end function Periodic_201

      !> Corners of face Fm of cell (Im, Jm, Km) of a block, in cyclic order around the face.
      function Face_Corners ( blk, Im, Jm, Km, Fm ) result ( corner )
        implicit none
        type(MOSE_block_type), intent(in) :: blk
        integer, intent(in)               :: Im, Jm, Km, Fm
        real(R8)                          :: corner(3,4)
        ! Local
        integer :: i1, j1, k1, i2, j2, k2, i3, j3, k3, i4, j4, k4

        select case(Fm)
          case(1:2)
            i1 = Im - mod(Fm,2)
            j1 = Jm - 1
            k1 = Km - 1
            i2 = Im - mod(Fm,2)
            j2 = Jm
            k2 = Km - 1
            i3 = Im - mod(Fm,2)
            j3 = Jm - 1
            k3 = Km
            i4 = Im - mod(Fm,2)
            j4 = Jm
            k4 = Km
          case(3:4)
            i1 = Im - 1
            j1 = Jm - mod(Fm,2)
            k1 = Km - 1
            i2 = Im
            j2 = Jm - mod(Fm,2)
            k2 = Km - 1
            i3 = Im - 1
            j3 = Jm - mod(Fm,2)
            k3 = Km
            i4 = Im
            j4 = Jm - mod(Fm,2)
            k4 = Km
          case(5:6)
            i1 = Im - 1
            j1 = Jm - 1
            k1 = Km - mod(Fm,2)
            i2 = Im
            j2 = Jm - 1
            k2 = Km - mod(Fm,2)
            i3 = Im - 1
            j3 = Jm
            k3 = Km - mod(Fm,2)
            i4 = Im
            j4 = Jm
            k4 = Km - mod(Fm,2)
        end select

        corner(:,1) = blk % node(i1,j1,k1) % c
        corner(:,2) = blk % node(i2,j2,k2) % c
        corner(:,3) = blk % node(i4,j4,k4) % c
        corner(:,4) = blk % node(i3,j3,k3) % c

      end function Face_Corners


      !> Thickness of cell (Im, Jm, Km) of a block across its face Fm: the distance from the centre of the face to the
      !> centre of the opposite face of the cell, along the normal of the face (the cross product of its diagonals), or
      !> the distance between the two centres when the face has no normal.
      function Cell_Across ( blk, Im, Jm, Km, Fm ) result ( h )
        implicit none
        type(MOSE_block_type), intent(in) :: blk
        integer, intent(in)               :: Im, Jm, Km, Fm
        real(R8)                          :: h
        ! Local
        real(R8) :: c(3,4), o(3,4), d(3), nrm(3)

        c = Face_Corners ( blk, Im, Jm, Km, Fm )
        o = Face_Corners ( blk, Im, Jm, Km, merge ( Fm + 1, Fm - 1, mod ( Fm, 2 ) == 1 ) )
        d = 0.25d0 * ( sum ( o, dim=2 ) - sum ( c, dim=2 ) )
        nrm = Cross3 ( c(:,3) - c(:,1), c(:,4) - c(:,2) )
        if ( norm2 ( nrm ) > 0d0 ) then
          h = abs ( dot_product ( d, nrm ) ) / norm2 ( nrm )
        else
          h = norm2 ( d )
        end if

      end function Cell_Across


      !> Images of the wall across the periodic boundaries (img_shift, img_angle, nimg), the lattice of the periodic
      !> translations (nv, basis, dual), the wall faces moved into one cell of it (around anchor), and their box.
      !>  - Translations: each periodic connection (201) gives the vector from its source face to its own face (the
      !>    difference of the face centres), in the meridional plane on a wedge, where it must lie along x. On a 3-D mesh
      !>    without sectors (delthe = 0) so does each block whose k faces are closed by type 200: its last k node plane
      !>    is the first one translated (Check_Mesh_Type), and the cells next to face 5 go on in those next to face 6
      !>    (Ghost_Axysimmetry). The two sides of a periodic boundary match only to the round-off of the coordinates in
      !>    the mesh file, so vectors that differ by at most ETA of the thinnest cell across the periodic boundaries are
      !>    the same: the rule of Check_Mesh_Type, relative to the cells and not to the size of the coordinates, whose
      !>    round-off grows with their distance from the origin (at 1e-6 of the size of the coordinates, a periodic
      !>    channel turned by 30 degrees and written with 5 significant digits stops the run). The thickness of a cell
      !>    across a periodic face is the distance from the centre of the face to the centre of the opposite face of
      !>    the cell, along the normal of the face (Cell_Across); for a block closed in k by type 200, the move of its
      !>    nodes per cell in k (Check_Mesh_Type). The distinct vectors, shortest first, are reduced to a basis of the
      !>    lattice they generate; a vector that is not an integer combination of the basis, within that tolerance
      !>    times the number of vectors combined, stops the run. The basis is then reduced pairwise (Lagrange) and,
      !>    with three translations, by threes (Reduce_By_Two): the same lattice, with shorter vectors.
      !>  - Every wall face is moved, whole, by the vector of the lattice that brings its centre into the cell of the
      !>    lattice around anchor, the centre of the first wall face, where |B*_i . (x - anchor)| <= 1/2 (B* the dual
      !>    basis); Reduced_Point moves each cell centre the same way. The periodic wall is the same set.
      !>  - Images: the integer combinations sum k_i B_i with |k_i| <= floor(1 + rho_i + beta_i), rho_i the largest
      !>    |B*_i . (corner - centre)| of a face and beta_i = (1/2) sum_j |(G^-1)_ij| G_jj, G the Gram matrix of the
      !>    basis. The image that holds the point p of a face nearest to a moved cell centre c is a lattice vector
      !>    closest to v = c - p: v less that image is nearer to 0 than to any +-B_j, so its coordinates along B* are
      !>    at most beta_i in size, and those of v at most 1 + rho_i (docs/theory/turbulence.md). The bound does not
      !>    depend on the size of the mesh against its periods.
      !>  - Rotations: on a 3-D mesh whose sectors are closed by type 200 on faces 5-6 (delthe /= 0), the turns by
      !>    m delthe, |m delthe| <= pi; then every translation must lie along x, the axis of the turns, which keep the
      !>    coordinates along x.
      !>  - A number of images that a default integer cannot hold stops the run.
      subroutine Wall_Images ( )
        implicit none
        ! Local
        integer, parameter    :: MAXV = 3
        real(R8), parameter   :: ETA = 1d-2, PI = 3.141592653589793d0
        real(R8), allocatable :: raw(:,:), cand(:,:), clen(:)
        integer,  allocatable :: order(:)
        logical,  allocatable :: closed(:)
        real(R8)              :: ginv(MAXV,MAXV), coef(MAXV), rhs(MAXV), rho(MAXV), beta(MAXV)
        real(R8)              :: t(3), cface(3,4), hmin, tol, lim, mr, images
        integer               :: nraw, nc, kmax(MAXV), mrot, i, j, m, n, l, b, k1, k2, k3, kk(MAXV)
        logical               :: sector, span, changed
        character(len=512)    :: msg

        ! Translations: of the periodic connections, and of the blocks closed in k by type 200 on a 3-D mesh without
        ! sectors; hmin, the thinnest cell across them
        span = ndir == 3 .and. delthe >= 0d0 .and. delthe <= 0d0
        nraw = 0
        do l = 1, nbound
          if ( Periodic_201(l) ) nraw = nraw + 1
        enddo
        if ( span ) nraw = nraw + nb
        allocate ( raw(3, max(nraw,1)), cand(3, max(nraw,1)), clen(max(nraw,1)), order(max(nraw,1)) )
        nraw = 0
        hmin = huge(1d0)
        do l = 1, nbound
          if ( .not. Periodic_201(l) ) cycle
          cface = Face_Corners ( blk(bc(l)%b), bc(l)%i, bc(l)%j, bc(l)%k, bc(l)%f )
          t = 0.25d0 * sum ( cface, dim=2 )
          cface = Face_Corners ( blk(bc(l)%bs), bc(l)%is, bc(l)%js, bc(l)%ks, bc(l)%fs )
          nraw = nraw + 1
          raw(:,nraw) = t - 0.25d0 * sum ( cface, dim=2 )
          hmin = min ( hmin, Cell_Across ( blk(bc(l)%b), bc(l)%i, bc(l)%j, bc(l)%k, bc(l)%f ), &
                             Cell_Across ( blk(bc(l)%bs), bc(l)%is, bc(l)%js, bc(l)%ks, bc(l)%fs ) )
        enddo
        if ( span ) then
          allocate ( closed(nb) )
          closed = .false.
          do l = 1, nbound
            if ( bc(l) % type == 2 .and. bc(l) % f >= 5 ) closed(bc(l) % b) = .true.   ! 200 is type 2 on the GPU
          enddo
          do b = 1, nb
            if ( .not. closed(b) ) cycle
            nraw = nraw + 1
            raw(:,nraw) = blk(b) % node(0,0,blk(b)%dim(3)) % c - blk(b) % node(0,0,0) % c
            ! The move of the nodes per cell in k, as Check_Mesh_Type takes it: along the k lines, so that a block closed
            ! on itself (a full turn about the x axis, translated by zero) gives its cells, not the round-off of its
            ! seam, and its translation, zero or round-off, falls below the tolerance
            hmin = min ( hmin, K_Move_Per_Cell ( blk(b), blk(b) % dim(3) ) )
          enddo
          deallocate ( closed )
        end if
        tol = 0d0
        if ( nraw > 0 ) tol = ETA * hmin
        nc = 0
        do l = 1, nraw
          t = raw(:,l)
          if ( norm2 ( t ) <= tol ) cycle
          if ( wall_meridional ) then
            if ( abs ( t(2) ) > tol .or. abs ( t(3) ) > tol ) &
              call mpi_stop_all ( '[ERROR] Wall distance: a periodic connection (201) of an axisymmetric wedge is not '// &
                                   'a translation along the x axis' )
            t(2:3) = 0d0
          end if
          ! One of the vectors t and -t: the largest component positive. The first largest, as maxloc ( abs ( t ), dim=1 ),
          ! searched by hand: nvfortran 24.11 passes the call to the runtime with the type of DIM not set and the run stops
          ! with "fetch_int: non-integer type"
          n = 1
          if ( abs ( t(2) ) > abs ( t(n) ) ) n = 2
          if ( abs ( t(3) ) > abs ( t(n) ) ) n = 3
          if ( t(n) < 0d0 ) t = -t
          do i = 1, nc
            if ( norm2 ( cand(:,i) - t ) <= tol ) exit
          enddo
          if ( i > nc ) then
            nc = nc + 1
            cand(:,nc) = t
            clen(nc) = norm2 ( t )
          end if
        enddo

        ! Basis of the lattice, shortest vectors first
        do i = 1, nc
          order(i) = i
        enddo
        do i = 2, nc
          j = order(i)
          m = i - 1
          do while ( m >= 1 )
            if ( clen(order(m)) <= clen(j) ) exit
            order(m+1) = order(m)
            m = m - 1
          enddo
          order(m+1) = j
        enddo
        nv = 0
        do i = 1, nc
          t = cand(:,order(i))
          if ( nv > 0 ) then
            ! Least-squares coefficients of t on the basis, and the nearest integer ones
            do m = 1, nv
              rhs(m) = dot_product ( basis(:,m), t )
            enddo
            call Invert_Gram ( basis, nv, ginv )
            coef(1:nv) = matmul ( ginv(1:nv,1:nv), rhs(1:nv) )
            lim = tol * ( 1d0 + sum ( abs ( anint ( coef(1:nv) ) ) ) )
            ! An integer combination of the basis: nothing new
            if ( norm2 ( t - matmul ( basis(:,1:nv), anint ( coef(1:nv) ) ) ) <= lim ) cycle
            ! In the span of the basis, between its integer combinations: the periodic boundaries disagree
            if ( norm2 ( t - matmul ( basis(:,1:nv), coef(1:nv) ) ) <= lim ) then
              write(msg,'(A,3ES12.4,A,ES8.2,A)') '[ERROR] Wall distance: the periodic translation (', t, &
                ') is not an integer combination of the others, to 1e-2 of the thinnest cell across the periodic'// &
                ' boundaries (', hmin, '): the two sides of each periodic boundary must match to that, with the node'// &
                ' coordinates written with enough significant digits'
              call mpi_stop_all ( trim(msg) )
            end if
          end if
          if ( nv == MAXV ) then
            write(msg,'(A,ES8.2,A)') '[ERROR] Wall distance: more than three independent periodic translations, to'// &
              ' 1e-2 of the thinnest cell across the periodic boundaries (', hmin, '): the two sides of each periodic'// &
              ' boundary must match to that, with the node coordinates written with enough significant digits'
            call mpi_stop_all ( trim(msg) )
          end if
          nv = nv + 1
          basis(:,nv) = t
        enddo

        ! Rotational periodicity of 3-D sectors
        sector = .false.
        if ( ndir == 3 .and. .not. ( delthe >= 0d0 .and. delthe <= 0d0 ) ) then
          do l = 1, nbound
            if ( bc(l) % type == 2 .and. bc(l) % f >= 5 ) sector = .true.   ! 200 is type 2 on the GPU
          enddo
        end if
        if ( sector ) then
          do m = 1, nv
            if ( abs ( basis(2,m) ) > tol .or. abs ( basis(3,m) ) > tol ) &
              call mpi_stop_all ( '[ERROR] Wall distance: a periodic connection (201) of a mesh with rotational '// &
                                   'periodicity (200) is not a translation along the x axis' )
          enddo
        end if

        ! Pairwise (Lagrange) reduction of the basis: B_j <- B_j - m B_i, m the integer nearest to B_i.B_j / B_i.B_i,
        ! while that shortens B_j by a factor below 1 - 1e-12 (so it ends). With three translations, when no pair
        ! shortens, also by threes: B_l <- B_l - m_i B_i - m_j B_j (Reduce_By_Two), which finds a short combination
        ! of all three that no pair gives, as B_1 + B_2 + B_3 of three nearly dependent translations. Unimodular
        ! steps: the same lattice
        changed = nv > 1
        do while ( changed )
          changed = .false.
          do i = 1, nv
            do j = 1, nv
              if ( i == j ) cycle
              mr = anint ( dot_product ( basis(:,i), basis(:,j) ) / dot_product ( basis(:,i), basis(:,i) ) )
              if ( abs ( mr ) < 0.5d0 ) cycle
              t = basis(:,j) - mr * basis(:,i)
              if ( norm2 ( t ) < ( 1d0 - 1d-12 ) * norm2 ( basis(:,j) ) ) then
                basis(:,j) = t
                changed = .true.
              end if
            enddo
          enddo
          if ( nv == 3 .and. .not. changed ) then
            do l = 1, 3
              t = Reduce_By_Two ( basis(:,l), basis(:,mod(l,3)+1), basis(:,mod(l+1,3)+1) )
              if ( norm2 ( t ) < ( 1d0 - 1d-12 ) * norm2 ( basis(:,l) ) ) then
                basis(:,l) = t
                changed = .true.
              end if
            enddo
          end if
        enddo

        ! Dual basis, B*_i = sum_j (G^-1)_ij B_j, and beta_i = (1/2) sum_j |(G^-1)_ij| G_jj, bound on the coordinates
        ! along B*_i of a vector nearer to 0 than to any +-B_j (1/2 on an orthogonal basis)
        if ( nv > 0 ) call Invert_Gram ( basis, nv, ginv )
        do i = 1, nv
          dual(:,i) = 0d0
          beta(i) = 0d0
          do j = 1, nv
            dual(:,i) = dual(:,i) + ginv(i,j) * basis(:,j)
            beta(i) = beta(i) + 0.5d0 * abs ( ginv(i,j) ) * dot_product ( basis(:,j), basis(:,j) )
          enddo
        enddo

        ! Every wall face moved, whole, by the vector of the lattice that brings its centre into the cell of the lattice
        ! around the anchor, the centre of the first wall face; a moved face takes its radius again from its moved
        ! corners. rho_i: the largest |B*_i . (corner - centre)| of a face
        anchor = wall_corner(:,0,1)
        rho = 0d0
        if ( nv > 0 ) then
          do n = 1, nwall
            t = Lattice_Shift ( wall_corner(:,0,n) )
            if ( any ( abs ( t ) > 0d0 ) ) then
              do m = 0, 4
                wall_corner(:,m,n) = wall_corner(:,m,n) - t
              enddo
              facex(n) = wall_corner(1,0,n)
              facey(n) = wall_corner(2,0,n)
              facez(n) = wall_corner(3,0,n)
              facer(n) = 0d0
              do m = 1, 4
                facer(n) = max ( facer(n), norm2 ( wall_corner(:,m,n) - wall_corner(:,0,n) ) )
              enddo
              facer(n) = facer(n) * ( 1d0 + 1d-10 )
            end if
            do i = 1, nv
              do m = 1, 4
                rho(i) = max ( rho(i), abs ( dot_product ( dual(:,i), wall_corner(:,m,n) - wall_corner(:,0,n) ) ) )
              enddo
            enddo
          enddo
        end if

        ! Box around the wall faces, as moved
        wall_box(:,1) = minval ( reshape ( wall_corner(:,1:4,1:nwall), [3, 4*nwall] ), dim=2 )
        wall_box(:,2) = maxval ( reshape ( wall_corner(:,1:4,1:nwall), [3, 4*nwall] ), dim=2 )

        ! Bounds of the integer coefficients, |k_i| <= floor(1 + rho_i + beta_i), and of the turns, |m delthe| <= pi;
        ! first the number of images in reals (an upper bound), which a default integer must hold
        images = 1d0
        do i = 1, nv
          images = images * ( 2d0 * aint ( 1d0 + rho(i) + beta(i) ) + 1d0 )
        enddo
        if ( sector ) images = images * ( 2d0 * aint ( PI / abs ( delthe ) + 1d0 ) + 1d0 )
        if ( .not. ( images - 1d0 < real ( huge(nimg), R8 ) ) ) then
          write(msg,'(A,ES10.3,A)') '[ERROR] Wall distance: ', images - 1d0, ' periodic images of the wall, more'// &
            ' than an integer holds'
          call mpi_stop_all ( trim(msg) )
        end if
        kmax = 0
        mrot = 0
        do i = 1, nv
          kmax(i) = floor ( 1d0 + rho(i) + beta(i) )
        enddo
        if ( sector ) mrot = ceiling ( PI / abs ( delthe ) )

        ! The images, all but the identity
        nimg = product ( 2*kmax + 1 ) * ( 2*mrot + 1 ) - 1
        allocate ( img_shift(3, max(nimg,1)), img_angle(max(nimg,1)) )
        img_angle = 0d0
        nimg = 0
        do k3 = -kmax(3), kmax(3)
          do k2 = -kmax(2), kmax(2)
            do k1 = -kmax(1), kmax(1)
              kk = [ k1, k2, k3 ]
              t = 0d0
              do m = 1, nv
                t = t + kk(m) * basis(:,m)
              enddo
              do m = -mrot, mrot
                if ( k1 == 0 .and. k2 == 0 .and. k3 == 0 .and. m == 0 ) cycle
                nimg = nimg + 1
                img_shift(:,nimg) = t
                img_angle(nimg) = m * delthe
              enddo
            enddo
          enddo
        enddo
        deallocate ( raw, cand, clen, order )

      end subroutine Wall_Images


      !> ginv = inverse of the Gram matrix of basis(:,1:nv), nv <= 3 (independent vectors).
      subroutine Invert_Gram ( basis, nv, ginv )
        implicit none
        real(R8), intent(in)  :: basis(:,:)
        integer, intent(in)   :: nv
        real(R8), intent(out) :: ginv(:,:)
        ! Local
        integer  :: i, j
        real(R8) :: gram(3,3), det

        do i = 1, nv
          do j = 1, nv
            gram(i,j) = dot_product ( basis(:,i), basis(:,j) )
          enddo
        enddo
        select case ( nv )
          case ( 1 )
            ginv(1,1) = 1d0 / gram(1,1)
          case ( 2 )
            det = gram(1,1) * gram(2,2) - gram(1,2) * gram(2,1)
            ginv(1,1) =  gram(2,2) / det
            ginv(2,2) =  gram(1,1) / det
            ginv(1,2) = -gram(1,2) / det
            ginv(2,1) = -gram(2,1) / det
          case ( 3 )
            ginv(1,1) = gram(2,2)*gram(3,3) - gram(2,3)*gram(3,2)
            ginv(1,2) = gram(1,3)*gram(3,2) - gram(1,2)*gram(3,3)
            ginv(1,3) = gram(1,2)*gram(2,3) - gram(1,3)*gram(2,2)
            ginv(2,1) = gram(2,3)*gram(3,1) - gram(2,1)*gram(3,3)
            ginv(2,2) = gram(1,1)*gram(3,3) - gram(1,3)*gram(3,1)
            ginv(2,3) = gram(1,3)*gram(2,1) - gram(1,1)*gram(2,3)
            ginv(3,1) = gram(2,1)*gram(3,2) - gram(2,2)*gram(3,1)
            ginv(3,2) = gram(1,2)*gram(3,1) - gram(1,1)*gram(3,2)
            ginv(3,3) = gram(1,1)*gram(2,2) - gram(1,2)*gram(2,1)
            det = gram(1,1)*ginv(1,1) + gram(1,2)*ginv(2,1) + gram(1,3)*ginv(3,1)
            ginv(1:3,1:3) = ginv(1:3,1:3) / det
        end select

      end subroutine Invert_Gram


      !> One step of the reduction by threes of Wall_Images: the shortest of bk - m_i bi - m_j bj over the integers
      !> m_i, m_j nearest to the least-squares coefficients of bk on bi, bj and next to them (bk itself when none is
      !> shorter).
      pure function Reduce_By_Two ( bk, bi, bj ) result ( best )
        implicit none
        real(R8), intent(in) :: bk(3), bi(3), bj(3)
        real(R8)             :: best(3)
        ! Local
        real(R8) :: gii, gij, gjj, ri, rj, det, ci, cj, t(3)
        integer  :: a, b

        gii = dot_product ( bi, bi )
        gij = dot_product ( bi, bj )
        gjj = dot_product ( bj, bj )
        ri  = dot_product ( bi, bk )
        rj  = dot_product ( bj, bk )
        det = gii * gjj - gij * gij
        ci  = anint ( ( gjj * ri - gij * rj ) / det )
        cj  = anint ( ( gii * rj - gij * ri ) / det )
        best = bk
        do a = -1, 1
          do b = -1, 1
            t = bk - ( ci + a ) * bi - ( cj + b ) * bj
            if ( norm2 ( t ) < norm2 ( best ) ) best = t
          enddo
        enddo

      end function Reduce_By_Two


      !> Distance from p to the box wall_box (0 inside).
      pure function Box_Distance ( p ) result ( d )
        implicit none
        real(R8), intent(in) :: p(3)
        real(R8)             :: d

        d = norm2 ( max ( wall_box(:,1) - p, 0d0, p - wall_box(:,2) ) )

      end function Box_Distance


      !> The point at which the image n of the wall is seen as the wall itself: p translated by -img_shift(:,n) and
      !> turned by -img_angle(n) about the x axis.
      pure function Image_Point ( p, n ) result ( q )
        implicit none
        real(R8), intent(in) :: p(3)
        integer, intent(in)  :: n
        real(R8)             :: q(3)
        ! Local
        real(R8) :: ca, sa

        q = p - img_shift(:,n)
        if ( .not. ( img_angle(n) >= 0d0 .and. img_angle(n) <= 0d0 ) ) then
          ca = cos ( img_angle(n) )
          sa = sin ( img_angle(n) )
          q(2:3) = [ q(2) * ca + q(3) * sa, - q(2) * sa + q(3) * ca ]
        end if

      end function Image_Point


      !> The vector of the lattice of the periodic translations that brings the point p into the cell of the lattice
      !> around anchor: sum_i k_i B_i, k_i the integer nearest to B*_i . (p - anchor); zero without translations.
      pure function Lattice_Shift ( p ) result ( s )
        implicit none
        real(R8), intent(in) :: p(3)
        real(R8)             :: s(3)
        ! Local
        integer :: i

        s = 0d0
        do i = 1, nv
          s = s + anint ( dot_product ( dual(:,i), p - anchor ) ) * basis(:,i)
        enddo

      end function Lattice_Shift


      !> The point p moved into the cell of the lattice of the periodic translations around anchor, where Wall_Images
      !> moves the wall faces; p itself without translations.
      pure function Reduced_Point ( p ) result ( q )
        implicit none
        real(R8), intent(in) :: p(3)
        real(R8)             :: q(3)

        q = p - Lattice_Shift ( p )

      end function Reduced_Point


      subroutine Wall_Distance_Blk ( blk, tree, face_kr )
        use MOSE_Lib_KDTree, only: kdtree_t, kdtree_nearest_object
        implicit none
        type(MOSE_block_type), intent(inout) :: blk
        type(kdtree_t), intent(in)           :: tree
        real(R8), intent(in)                 :: face_kr(:)   ! Roughness of each wall face, by original face index
        ! Local
        integer :: i, j, k, iface, n, iup
        real(R8) :: center(3), dist, q(3), upper

        !$omp parallel
        !$omp do collapse(3) private(i, j, k, center, dist, iface, n, q, upper, iup)
        do k = 1, blk % dim(3)
        do j = 1, blk % dim(2)
        do i = 1, blk % dim(1)

          ! The cell centre, moved into the cell of the lattice of the periodic translations that holds the wall faces
          center = Reduced_Point ( Cell_Centre ( blk, i, j, k ) )

          if ( all_fast ) then

            ! Every face is plane to the resolution of its coordinates: its four triangles are the face
            ! (Wall_Face_Distance).
            call kdtree_nearest_object ( tree, center(1), center(2), center(3), Wall_Face_Distance, dist, iface )

            ! Periodic images: an image can be nearer only if the box of the wall, seen
            ! from the moved point, is not farther than the distance found so far. The
            ! query goes on from that distance and face, so ties keep the lowest face.
            do n = 1, nimg
              q = Image_Point ( center, n )
              if ( Box_Distance ( q ) > dist ) cycle
              call kdtree_nearest_object ( tree, q(1), q(2), q(3), Wall_Face_Distance, dist, iface, resume=.true. )
            enddo

          else

            ! First pass, over the faces and their images: an upper bound of the distance, the four triangles of a face
            ! plus the bound of their gap from the face and of the rounding (Wall_Upper_Distance).
            fanc_now = fanc_now + 1
            wall_image = 0
            call kdtree_nearest_object ( tree, center(1), center(2), center(3), Wall_Upper_Distance, upper, iup )
            do n = 1, nimg
              q = Image_Point ( center, n )
              if ( Box_Distance ( q ) > upper ) cycle
              wall_image = n
              call kdtree_nearest_object ( tree, q(1), q(2), q(3), Wall_Upper_Distance, upper, iup, resume=.true. )
            enddo

            ! Second pass: the distance to the bilinear faces (Wall_Exact_Distance), with the search starting from the
            ! bound of the first pass (2^-30 of it added, for the triangles of a face of the fast path computed again)
            ! and no face: the tree prunes by that bound from the start, and the distance is computed only on the faces
            ! whose triangles, less the same bound of their gap and of the rounding, are not farther than it, nor than
            ! the least distance computed so far. The face of the minimum is never left out, and each face computed
            ! gives a pure function of the face, so the distance and its face do not depend on the tree, the threads
            ! or the ranks.
            wall_upper = huge ( 1d0 )
            if ( upper < 0.5d0 * huge ( 1d0 ) ) wall_upper = upper + 2d0**(-30) * upper
            wall_least = huge ( 1d0 )
            dist = wall_upper
            iface = huge ( 1 )
            wall_image = 0
            call kdtree_nearest_object ( tree, center(1), center(2), center(3), Wall_Exact_Distance, dist, iface, &
                                         resume=.true. )
            do n = 1, nimg
              q = Image_Point ( center, n )
              if ( Box_Distance ( q ) > dist ) cycle
              wall_image = n
              call kdtree_nearest_object ( tree, q(1), q(2), q(3), Wall_Exact_Distance, dist, iface, resume=.true. )
            enddo
            if ( iface == huge ( 1 ) ) then
              ! No face below the bound: the four triangles of a face of the fast path rounded differently in the two
              ! passes, by more than the 2^-30 added. Search again with no bound.
              wall_upper = huge ( 1d0 )
              wall_least = huge ( 1d0 )
              wall_image = 0
              call kdtree_nearest_object ( tree, center(1), center(2), center(3), Wall_Exact_Distance, dist, iface )
              do n = 1, nimg
                q = Image_Point ( center, n )
                if ( Box_Distance ( q ) > dist ) cycle
                wall_image = n
                call kdtree_nearest_object ( tree, q(1), q(2), q(3), Wall_Exact_Distance, dist, iface, resume=.true. )
              enddo
            end if

          end if

          blk % yn (i,j,k) = dist
          ! (MOSE_open: blk % k_rough (i,j,k) = face_kr(iface); MOSE-GPU has no wall roughness)

        enddo; enddo; enddo
        !$omp end parallel

      end subroutine Wall_Distance_Blk


      !> Brute-force check of the k-d tree result: recompute each cell's
      !> nearest-wall distance against the full face list and its periodic
      !> images, compare with `blk%yn`, and abort past KDTREE_TOL.
      subroutine Validate_Tree_Yn ( blk, nwall_, b_id )
        use MOSE_Mod_MPI, only: mpi_rank_
        implicit none
        type(MOSE_block_type), intent(in)           :: blk
        integer, intent(in)                         :: nwall_
        integer, intent(in)                         :: b_id
        ! Local
        integer :: i, j, k, ll, n
        real(R8) :: center(3), q(3), dbrute, dummy, err, max_err

        max_err = 0d0

        !$omp parallel
        !$omp do collapse(3) private(i, j, k, ll, n, center, q, dbrute, dummy, err) &
        !$omp             reduction(max:max_err)
        do k = 1, blk % dim(3)
        do j = 1, blk % dim(2)
        do i = 1, blk % dim(1)

          center = Reduced_Point ( Cell_Centre ( blk, i, j, k ) )

          dbrute = 1d8
          do n = 0, nimg
            q = center
            if ( n > 0 ) q = Image_Point ( center, n )
            do ll = 1, nwall_
              dummy = Wall_Face_Exact ( ll, q(1), q(2), q(3) )
              if (dummy < dbrute) dbrute = dummy
            enddo
          enddo

          err = abs( blk % yn(i,j,k) - dbrute )
          if (err > max_err) max_err = err

        enddo; enddo; enddo
        !$omp end parallel

        write(*,'(A,I0,A,I0,A,ES12.5)') &
          ' [KDTREE] rank ', mpi_rank_, '  block ', b_id, '  max |tree - brute| = ', max_err
        if (max_err > KDTREE_TOL) then
          write(*,'(A,ES12.5,A)') ' [KDTREE] ERROR: exceeds tolerance ', KDTREE_TOL, '. Aborting.'
          stop 1
        end if

      end subroutine Validate_Tree_Yn

  end subroutine Compute_Yn_Exact


  !> Point where the wall distance of cell (i,j,k) is measured: the mean of its
  !> eight nodes, in the meridional plane (x, r, 0) on an axisymmetric wedge.
  function Cell_Centre ( blk, i, j, k ) result ( center )
    implicit none
    type(MOSE_block_type), intent(in) :: blk
    integer, intent(in)               :: i, j, k
    real(R8)                          :: center(3)
    ! Local
    integer :: a, b, c

    center = 0d0
    do c = k-1, k
    do b = j-1, j
    do a = i-1, i
      if ( wall_meridional ) then
        center = center + Meridional ( blk % node(a,b,c) % c )
      else
        center = center + blk % node(a,b,c) % c
      end if
    enddo; enddo; enddo
    center = center / 8d0

  end function Cell_Centre


  !> (x, y, z) -> (x, r, 0), with r = sqrt(y^2 + z^2) the distance from the x axis.
  pure function Meridional ( p ) result ( q )
    implicit none
    real(R8), intent(in) :: p(3)
    real(R8)             :: q(3)

    q = [ p(1), sqrt ( p(2)**2 + p(3)**2 ), 0d0 ]

  end function Meridional


  !> Distance from (x,y,z) to wall face i of Compute_Yn (kdtree_object_distance):
  !> the segment of the face in the meridional plane on an axisymmetric wedge;
  !> otherwise the four triangles between the face centre and the sides, which are
  !> the face itself when it is plane, as on every 2-D and wedge mesh.
  function Wall_Face_Distance ( i, x, y, z ) result ( d )
    implicit none
    integer, intent(in)  :: i
    real(R8), intent(in) :: x, y, z
    real(R8)             :: d
    ! Local
    real(R8) :: p(3)

    p = [ x, y, z ]
    if ( wall_meridional ) then
      d = Point_Segment_Distance ( p, wall_corner(:,1,i), wall_corner(:,2,i) )
    else
      d = min ( Point_Triangle_Distance ( p, wall_corner(:,0,i), wall_corner(:,1,i), wall_corner(:,2,i) ), &
                Point_Triangle_Distance ( p, wall_corner(:,0,i), wall_corner(:,2,i), wall_corner(:,3,i) ), &
                Point_Triangle_Distance ( p, wall_corner(:,0,i), wall_corner(:,3,i), wall_corner(:,4,i) ), &
                Point_Triangle_Distance ( p, wall_corner(:,0,i), wall_corner(:,4,i), wall_corner(:,1,i) ) )
    end if

  end function Wall_Face_Distance


  !> Distance from p to the segment ab (a point if a = b).
  pure function Point_Segment_Distance ( p, a, b ) result ( d )
    implicit none
    real(R8), intent(in) :: p(3), a(3), b(3)
    real(R8)             :: d
    ! Local
    real(R8) :: ab(3), ap(3), l2, t

    ab = b - a
    ap = p - a
    l2 = dot_product ( ab, ab )
    t  = 0d0
    if ( l2 > 0d0 ) t = min ( max ( dot_product ( ap, ab ) / l2, 0d0 ), 1d0 )
    d = norm2 ( ap - t * ab )

  end function Point_Segment_Distance


  !> Distance from p to the triangle abc. The triangle is convex: if the projection
  !> of p on its plane falls inside it (on the inner side of the three sides), the
  !> distance is the one from the plane; otherwise the nearest point lies on a side.
  !> A triangle with no area next to its sides (a degenerate face) has no plane and
  !> is treated as its sides.
  pure function Point_Triangle_Distance ( p, a, b, c ) result ( d )
    implicit none
    real(R8), intent(in) :: p(3), a(3), b(3), c(3)
    real(R8)             :: d
    ! Local
    real(R8) :: n(3), n2, e2

    n  = Cross3 ( b - a, c - a )
    n2 = dot_product ( n, n )
    e2 = max ( sum ( (b - a)**2 ), sum ( (c - b)**2 ), sum ( (a - c)**2 ) )
    if ( n2 > ( 1d-12 * e2 )**2 ) then
      if ( dot_product ( Cross3 ( b - a, p - a ), n ) >= 0d0 .and. &
           dot_product ( Cross3 ( c - b, p - b ), n ) >= 0d0 .and. &
           dot_product ( Cross3 ( a - c, p - c ), n ) >= 0d0 ) then
        d = abs ( dot_product ( p - a, n ) ) / sqrt ( n2 )
        return
      end if
    end if
    d = min ( Point_Segment_Distance ( p, a, b ), Point_Segment_Distance ( p, b, c ), &
              Point_Segment_Distance ( p, c, a ) )

  end function Point_Triangle_Distance

  !> Fast path of the wall distance on the face with corners c(:,1:4) in cyclic order (docs/theory/turbulence.md, Wall
  !> distance). The four triangles between the mean of the corners and the sides (Wall_Face_Distance) lie within the gap
  !> g* = min(|T|/16, |T.n|/(2|n|)) of the face, T = c1 - c2 + c3 - c4 its twist and n = (c3 - c1) x (c4 - c2) the cross
  !> product of its diagonals, the second bound when the face projected on the plane normal to n is convex (every corner
  !> between sides of non-zero length turns the same way). The two bounds are computed together with eps1, eps2, proven
  !> bounds of their rounding (u = 2^-53, every operation within 2u, sums in any order, fused multiply-adds), and the face
  !> takes the fast path when one of them is within 8 u M plus its eps, M the largest |coordinate| of the corners: the face
  !> is plane to the resolution of its coordinates. Every parallelogram takes it, and every convex plane face but those with
  !> a corner within (49 + 30 kappa_n) u of a straight or a null angle, kappa_n = |c3 - c1| |c4 - c2| / |n|; the distance
  !> of a face so taken is within 8 u M + 2 eps of the distance to the face, plus the rounding of the triangles. ghat is an
  !> upper bound of g*, for the filter of the second pass of Wall_Distance_Blk; fan_ok: in each triangle, in the coordinates
  !> local to c1 of Local_Fan_Distance, 1/sin of the angle at the mean of the corners is below 1e5, under which the margin
  !> of that filter covers the rounding of the triangles. The sides and the diagonals are differences of the corners
  !> rounded once, as written: VOLATILE, as in Compute_Metric_Tensor (and so not pure: C1589).
  subroutine Face_Fast_Test ( c, fast, ghat, fan_ok )
    implicit none
    real(R8), intent(in)  :: c(3,4)
    logical,  intent(out) :: fast, fan_ok
    real(R8), intent(out) :: ghat
    ! Local
    real(R8), parameter :: U = epsilon(1d0) / 2d0, CNU = 4d0 + 4d0 * sqrt(2d0), CW = 10d0 + 4d0 * sqrt(2d0), &
                           CONDMAX = 1d5
    real(R8), volatile  :: ve(3,4), vd(3,2), vl(3,4)
    real(R8) :: e(3,4), d1(3), d2(3), t(3), n(3), ne(4), nt, nn, nu, m, g, eps, w, epsw, cl(3,4), mc(3), u1(3), u2(3)
    integer  :: k, k1
    logical  :: convex

    do k = 1, 4
      ve(:,k) = c(:,mod(k,4)+1) - c(:,k)
    enddo
    vd(:,1) = c(:,3) - c(:,1)
    vd(:,2) = c(:,4) - c(:,2)
    e = ve
    d1 = vd(:,1)
    d2 = vd(:,2)
    t = - ( e(:,1) + e(:,3) )
    n = Cross3 ( d1, d2 )
    nt = Vnorm ( t )
    nn = Vnorm ( n )
    do k = 1, 4
      ne(k) = Vnorm ( e(:,k) )
    enddo
    m = maxval ( abs ( c ) )

    ! |T|/16, on any face: rounding |T~ - T| <= 2u (|e1| + |e3|) + 2u |T|, of the norm 5u
    g = nt / 16d0
    eps = 2d0 * ( U / 8d0 * ( ne(1) + ne(3) ) + 5d0 * U / 8d0 * nt )
    ghat = g + eps
    fast = g <= 8d0 * U * m + eps

    ! |T.n|/(2|n|), when the projection is convex (corners turning within their rounding are not taken as convex) and
    ! the normal is known to 1/8 of its size: |n~ - n| <= nu = (4 + 4 sqrt 2) u |d1| |d2|
    nu = CNU * U * Vnorm ( d1 ) * Vnorm ( d2 )
    if ( nn > 0d0 .and. nu <= nn / 8d0 ) then
      convex = .true.
      do k = 1, 4
        k1 = mod(k,4) + 1
        w = dot_product ( Cross3 ( e(:,k), e(:,k1) ), n )
        epsw = 2d0 * ne(k) * ne(k1) * ( CW * U * nn + nu )
        if ( .not. ( w >= epsw ) ) convex = .false.
      enddo
      if ( convex ) then
        g = abs ( dot_product ( t, n ) ) / ( 2d0 * nn )
        eps = 2d0 * ( U * ( ne(1) + ne(3) ) + 9d0 * U * nt + nt * nu / nn )
        ghat = min ( ghat, g + eps )
        fast = fast .or. g <= 8d0 * U * m + eps
      end if
    end if

    ! Conditioning of the four triangles in the coordinates local to c1
    do k = 1, 4
      vl(:,k) = c(:,k) - c(:,1)
    enddo
    cl = vl
    mc = 0.25d0 * ( cl(:,1) + cl(:,2) + cl(:,3) + cl(:,4) )
    fan_ok = .true.
    do k = 1, 4
      u1 = cl(:,k) - mc
      u2 = cl(:,mod(k,4)+1) - mc
      if ( .not. ( Vnorm ( u1 ) * Vnorm ( u2 ) < CONDMAX * Vnorm ( Cross3 ( u1, u2 ) ) ) ) fan_ok = .false.
    enddo

  end subroutine Face_Fast_Test


  !> Distance from the point p to the bilinear face with corners c(:,1:4) in cyclic order, x(s,t) = c1 + s a + t b + s t T
  !> (a = c2 - c1, b = c4 - c1, T = c1 - c2 + c3 - c4, s and t in [0,1]): its global minimum, certified within
  !> tau = 256 u S, S = |p - c1| + |a| + |b| + |T|, u = 2^-53 (docs/theory/turbulence.md, Wall distance). Branch and bound
  !> over rectangles of (s,t), depth first, with a stack of fixed size:
  !>  - upper bound best: the distance to points of the face, its four sides (closed form), the centre of each piece and
  !>    projected Newton steps (from the best point of a 5 x 5 grid, and at the end from the best point);
  !>  - lower bound of a piece with corners V00, V10, V11, V01: the larger of the distance to its two triangles across
  !>    V00-V11 less |T_P|/4 (T_P the twist of the piece: piece and triangles are within |T_P|/4 of each other), and the
  !>    distance to the convex hull of its four corners, which holds the piece; both less proven bounds of their rounding
  !>    (Tri_Dist_Lb, Orient);
  !>  - a piece is dropped when its lower bound is within tau of best, resolved when the distance to its centre is, and
  !>    otherwise split in two across its longer side in space; at most 128 levels.
  !> d = best, the distance to a point of the face, within tau + 32 u S of the minimum when no piece is cut at the deepest
  !> level; cert = best less the least lower bound of the pieces left (at most tau then), ncut the pieces cut at that level,
  !> npiece the pieces visited. The coordinates local to c1 are differences rounded once, as written (VOLATILE, as in
  !> Compute_Metric_Tensor), and every quantity of the bounds derives from them; not pure (C1589).
  subroutine Bilinear_Face_Distance ( p, c, d, cert, ncut, npiece )
    implicit none
    real(R8), intent(in)            :: p(3), c(3,4)
    real(R8), intent(out)           :: d
    real(R8), intent(out), optional :: cert
    integer,  intent(out), optional :: ncut, npiece
    ! Local
    real(R8), parameter :: U = epsilon(1d0) / 2d0, KTAU = 256d0
    integer,  parameter :: MAXLEV = 128, MAXSTK = MAXLEV + 8
    real(R8), volatile  :: vq(3), va(3), vb(3), ve(3)
    real(R8) :: q(3), a(3), b(3), e(3), t(3), nt, scale, tau, best, bs, bt, zero(3), v(3,4), lb, lbmin, ub, ls, lt, h2
    real(R8) :: pm0(3), pm1(3), kv(3,4,2), klb(2), ks(2), kt(2), khs(2), kht(2), s0, t0, hs, ht, dd, xg(3), si, ti
    real(R8) :: sk_s0(MAXSTK), sk_t0(MAXSTK), sk_hs(MAXSTK), sk_ht(MAXSTK), sk_lb(MAXSTK), sk_v(3,4,MAXSTK)
    integer  :: sk_lev(MAXSTK), nsk, lev, i, j, kk, nc, npc, ncu, o1, o2

    vq = p - c(:,1)
    va = c(:,2) - c(:,1)
    vb = c(:,4) - c(:,1)
    ve = c(:,3) - c(:,1)
    q = vq
    a = va
    b = vb
    e = ve
    t = e - a - b
    nt = Vnorm ( t )
    scale = Vnorm ( q ) + Vnorm ( a ) + Vnorm ( b ) + nt
    tau = KTAU * U * scale
    zero = 0d0

    ! Upper bound: the four sides, then projected Newton from the best point of a 5 x 5 grid
    best = min ( Point_Segment_Distance ( q, zero, a ), Point_Segment_Distance ( q, a, e ), &
                 Point_Segment_Distance ( q, e, b ), Point_Segment_Distance ( q, b, zero ) )
    bs = 0.5d0
    bt = 0.5d0
    dd = huge ( 1d0 )
    s0 = 0d0
    t0 = 0d0
    do j = 0, 4
      do i = 0, 4
        si = 0.25d0 * i
        ti = 0.25d0 * j
        xg = Bil ( si, ti )
        if ( Vnorm ( xg - q ) < dd ) then
          dd = Vnorm ( xg - q )
          s0 = si
          t0 = ti
        end if
      enddo
    enddo
    call Polish ( s0, t0 )

    ! Branch and bound
    v(:,1) = zero
    v(:,2) = a
    v(:,3) = e
    v(:,4) = b
    npc = 1
    ncu = 0
    lbmin = huge ( 1d0 )
    nsk = 1
    sk_s0(1) = 0d0
    sk_t0(1) = 0d0
    sk_hs(1) = 1d0
    sk_ht(1) = 1d0
    sk_lev(1) = 0
    sk_v(:,:,1) = v
    sk_lb(1) = Lower ( 1d0, 1d0, v, best - tau )
    do while ( nsk > 0 )
      s0 = sk_s0(nsk)
      t0 = sk_t0(nsk)
      hs = sk_hs(nsk)
      ht = sk_ht(nsk)
      lev = sk_lev(nsk)
      v = sk_v(:,:,nsk)
      lb = sk_lb(nsk)
      nsk = nsk - 1
      if ( lb >= best - tau ) then
        lbmin = min ( lbmin, lb )
        cycle
      end if
      ub = Vnorm ( Bil ( s0 + 0.5d0 * hs, t0 + 0.5d0 * ht ) - q )
      if ( ub < best ) then
        best = ub
        bs = s0 + 0.5d0 * hs
        bt = t0 + 0.5d0 * ht
      end if
      if ( ub - lb <= tau .or. lev >= MAXLEV ) then
        if ( lev >= MAXLEV .and. ub - lb > tau ) ncu = ncu + 1
        lbmin = min ( lbmin, lb )
        cycle
      end if
      ! split in two across the longer side in space (the longer of its two sides along s against the longer along t)
      ls = max ( Vnorm ( v(:,2) - v(:,1) ), Vnorm ( v(:,3) - v(:,4) ) )
      lt = max ( Vnorm ( v(:,4) - v(:,1) ), Vnorm ( v(:,3) - v(:,2) ) )
      if ( ls >= lt ) then
        h2 = 0.5d0 * hs
        pm0 = Bil ( s0 + h2, t0 )
        pm1 = Bil ( s0 + h2, t0 + ht )
        ks = [ s0, s0 + h2 ]
        kt = [ t0, t0 ]
        khs = h2
        kht = ht
        kv(:,1,1) = v(:,1)
        kv(:,2,1) = pm0
        kv(:,3,1) = pm1
        kv(:,4,1) = v(:,4)
        kv(:,1,2) = pm0
        kv(:,2,2) = v(:,2)
        kv(:,3,2) = v(:,3)
        kv(:,4,2) = pm1
      else
        h2 = 0.5d0 * ht
        pm0 = Bil ( s0, t0 + h2 )
        pm1 = Bil ( s0 + hs, t0 + h2 )
        ks = [ s0, s0 ]
        kt = [ t0, t0 + h2 ]
        khs = hs
        kht = h2
        kv(:,1,1) = v(:,1)
        kv(:,2,1) = v(:,2)
        kv(:,3,1) = pm1
        kv(:,4,1) = pm0
        kv(:,1,2) = pm0
        kv(:,2,2) = pm1
        kv(:,3,2) = v(:,3)
        kv(:,4,2) = v(:,4)
      end if
      nc = 0
      do kk = 1, 2
        klb(kk) = Lower ( khs(kk), kht(kk), kv(:,:,kk), best - tau )
        npc = npc + 1
      enddo
      ! the child with the larger lower bound goes on the stack first, so the smaller one is taken first
      o1 = 1
      o2 = 2
      if ( klb(1) < klb(2) ) then
        o1 = 2
        o2 = 1
      end if
      do kk = 1, 2
        nc = merge ( o1, o2, kk == 1 )
        if ( klb(nc) >= best - tau ) then
          lbmin = min ( lbmin, klb(nc) )
          cycle
        end if
        if ( nsk >= MAXSTK ) then            ! not reached (the stack holds at most one more piece per level)
          ncu = ncu + 1
          lbmin = min ( lbmin, klb(nc) )
          cycle
        end if
        nsk = nsk + 1
        sk_s0(nsk) = ks(nc)
        sk_t0(nsk) = kt(nc)
        sk_hs(nsk) = khs(nc)
        sk_ht(nsk) = kht(nc)
        sk_lev(nsk) = lev + 1
        sk_v(:,:,nsk) = kv(:,:,nc)
        sk_lb(nsk) = klb(nc)
      enddo
    enddo
    call Polish ( bs, bt )

    d = best
    if ( present(cert) ) cert = best - min ( lbmin, best )
    if ( present(ncut) ) ncut = ncu
    if ( present(npiece) ) npiece = npc

  contains

    !> Point (s, t) of the face, in the local coordinates
    function Bil ( s, tt ) result ( x )
      real(R8), intent(in) :: s, tt
      real(R8)             :: x(3)
      x = s * a + tt * b + ( s * tt ) * t
    end function Bil

    !> Projected Newton steps on |x(s,t) - q|^2 from (sa, ta), clamped to the unit square: they only lower best
    subroutine Polish ( sa, ta )
      real(R8), intent(in) :: sa, ta
      real(R8) :: sc, tc, s1, t1, r(3), xs(3), xt(3), g1, g2, h11, h22, h12, det, ds, dt, d1, lam
      integer  :: it
      sc = sa
      tc = ta
      do it = 1, 30
        r = Bil ( sc, tc ) - q
        xs = a + tc * t
        xt = b + sc * t
        g1 = dot_product ( r, xs )
        g2 = dot_product ( r, xt )
        h11 = dot_product ( xs, xs )
        h22 = dot_product ( xt, xt )
        h12 = dot_product ( xs, xt ) + dot_product ( r, t )
        det = h11 * h22 - h12 * h12
        if ( det > 0d0 .and. h11 > 0d0 ) then
          ds = - ( h22 * g1 - h12 * g2 ) / det
          dt = - ( h11 * g2 - h12 * g1 ) / det
        else
          lam = max ( h11, h22, 1d-300 )
          ds = - g1 / lam
          dt = - g2 / lam
        end if
        if ( .not. ( abs ( ds ) <= 2d0 .and. abs ( dt ) <= 2d0 ) ) then
          ds = sign ( min ( abs ( ds ), 2d0 ), ds )
          dt = sign ( min ( abs ( dt ), 2d0 ), dt )
          if ( .not. ( abs ( ds ) <= 2d0 .and. abs ( dt ) <= 2d0 ) ) exit      ! not a number
        end if
        s1 = min ( max ( sc + ds, 0d0 ), 1d0 )
        t1 = min ( max ( tc + dt, 0d0 ), 1d0 )
        d1 = Vnorm ( Bil ( s1, t1 ) - q )
        if ( d1 < best ) then
          best = d1
          bs = s1
          bt = t1
        end if
        if ( abs ( s1 - sc ) + abs ( t1 - tc ) < 4d0 * U ) exit
        sc = s1
        tc = t1
      enddo
    end subroutine Polish

    !> Lower bound of the distance from q to the piece of sides hs, ht and corners vv (V00, V10, V11, V01). When the
    !> bound (a) already reaches thr, the threshold at which the piece is dropped, it is returned alone: the decisions of
    !> the search, and so the distance, are those of the larger of (a) and (b) (only the certificate can be larger, and
    !> stays within tau)
    function Lower ( hs_, ht_, vv, thr ) result ( lbo )
      real(R8), intent(in) :: hs_, ht_, vv(3,4), thr
      real(R8) :: lbo, da1, da2, db1, db2, lbs, lbh, o, eo, oi, ei, amax, thick, sg, w(3,4)
      integer  :: k
      logical  :: outside
      da1 = Tri_Dist_Lb ( q, vv(:,1), vv(:,2), vv(:,3) )
      da2 = Tri_Dist_Lb ( q, vv(:,1), vv(:,3), vv(:,4) )
      ! (a) the two triangles across V00-V11, within |T_P|/4 = |T| hs ht / 4 of the piece
      lbs = min ( da1, da2 ) - 0.25d0 * nt * hs_ * ht_ * ( 1d0 + 16d0 * U )
      if ( lbs >= thr ) then
        lbo = lbs
        return
      end if
      db1 = Tri_Dist_Lb ( q, vv(:,1), vv(:,2), vv(:,4) )
      db2 = Tri_Dist_Lb ( q, vv(:,2), vv(:,3), vv(:,4) )
      ! (b) the convex hull of the four corners: 0 unless q is certainly outside it (a sub-determinant certainly of the
      ! sign opposite to the whole); a hull flat to the rounding lies within its thickness of the four triangles
      call Orient ( vv(:,1), vv(:,2), vv(:,3), vv(:,4), o, eo )
      if ( .not. ( abs ( o ) > eo ) ) then
        amax = 0.5d0 * max ( Vnorm ( Cross3 ( vv(:,2) - vv(:,1), vv(:,3) - vv(:,1) ) ), &
                             Vnorm ( Cross3 ( vv(:,3) - vv(:,1), vv(:,4) - vv(:,1) ) ), &
                             Vnorm ( Cross3 ( vv(:,2) - vv(:,1), vv(:,4) - vv(:,1) ) ), &
                             Vnorm ( Cross3 ( vv(:,3) - vv(:,2), vv(:,4) - vv(:,2) ) ) )
        thick = 0d0
        if ( amax > 0d0 ) thick = ( abs ( o ) + eo ) / ( 2d0 * amax )
        lbh = min ( da1, da2, db1, db2 ) - thick
      else
        sg = sign ( 1d0, o )
        outside = .false.
        do k = 1, 4
          w = vv
          w(:,k) = q
          call Orient ( w(:,1), w(:,2), w(:,3), w(:,4), oi, ei )
          if ( sg * oi < - ei ) outside = .true.
        enddo
        lbh = 0d0
        if ( outside ) lbh = min ( da1, da2, db1, db2 )
      end if
      lbo = max ( lbs, lbh )
    end function Lower

  end subroutine Bilinear_Face_Distance


  !> A lower bound of the distance from p to the triangle abc in binary64: the distance of Point_Triangle_Distance less a
  !> bound of its rounding, every operation within 2u (docs/theory/turbulence.md, Wall distance). Where the triangle has a
  !> plane, n = (b - a) x (c - a): (32 cond + 20) u (|p - a| + e), cond = |b - a| |c - a| / |n|, e the longest side.
  !> Where Point_Triangle_Distance takes its sides (|n| at most 1e-12 e^2): every point of the triangle lies within its
  !> height |n| / e over the longest side, so that height plus 16 u e + 20 u (|p - a| + e); on the border between the two
  !> (|n|^2 within a factor 4 of the threshold, where the two evaluations of n may fall on either side), the larger of the
  !> two; three corners on one point, 20 u |p - a|.
  pure function Tri_Dist_Lb ( p, a, b, c ) result ( d )
    implicit none
    real(R8), intent(in) :: p(3), a(3), b(3), c(3)
    real(R8)             :: d
    ! Local
    real(R8), parameter :: U = epsilon(1d0) / 2d0
    real(R8) :: ab(3), ac(3), n(3), n2, e2, pa, e, mplane, mside

    ab = b - a
    ac = c - a
    n = Cross3 ( ab, ac )
    n2 = dot_product ( n, n )
    e2 = max ( dot_product ( ab, ab ), dot_product ( c - b, c - b ), dot_product ( ac, ac ) )
    pa = Vnorm ( p - a )
    e = sqrt ( e2 )
    d = Point_Triangle_Distance ( p, a, b, c )
    mplane = 0d0
    if ( n2 > 0d0 ) mplane = ( 32d0 * Vnorm ( ab ) * Vnorm ( ac ) / sqrt ( n2 ) + 20d0 ) * U * ( pa + e )
    mside = 20d0 * U * pa
    if ( e2 > 0d0 ) mside = sqrt ( n2 ) / e + 16d0 * U * e + 20d0 * U * ( pa + e )
    if ( n2 > 4d0 * ( 1d-12 * e2 )**2 ) then
      d = d - mplane
    else if ( n2 > 0.25d0 * ( 1d-12 * e2 )**2 ) then
      d = d - max ( mplane, mside )
    else
      d = d - mside
    end if

  end function Tri_Dist_Lb


  !> o = det [b - a, c - a, d - a] and eo, a bound of its rounding, every operation within 2u: 32 u |b - a| |c - a| |d - a|
  pure subroutine Orient ( a, b, c, d, o, eo )
    implicit none
    real(R8), intent(in)  :: a(3), b(3), c(3), d(3)
    real(R8), intent(out) :: o, eo
    ! Local
    real(R8), parameter :: U = epsilon(1d0) / 2d0
    real(R8) :: u1(3), u2(3), u3(3)

    u1 = b - a
    u2 = c - a
    u3 = d - a
    o = dot_product ( u1, Cross3 ( u2, u3 ) )
    eo = 32d0 * U * Vnorm ( u1 ) * Vnorm ( u2 ) * Vnorm ( u3 )

  end subroutine Orient


  !> |v| = sqrt(v . v), a sum of squares and a root: within 5u of the length, every operation within 2u
  pure function Vnorm ( v ) result ( r )
    implicit none
    real(R8), intent(in) :: v(3)
    real(R8)             :: r

    r = sqrt ( dot_product ( v, v ) )

  end function Vnorm


  !> The four triangles of wall face i of Compute_Yn between the mean of its corners and its sides, in the coordinates local
  !> to its first corner (differences rounded once, VOLATILE): the distance from (x,y,z) for the filter of the second pass
  !> of Wall_Distance_Blk, whose margin (Filter_Margin) covers their rounding at that scale (not pure: C1589).
  function Local_Fan_Distance ( i, x, y, z ) result ( d )
    implicit none
    integer, intent(in)  :: i
    real(R8), intent(in) :: x, y, z
    real(R8)             :: d
    ! Local
    real(R8), volatile :: vq(3), vc(3,4)
    real(R8) :: q(3), cl(3,4), mc(3)
    integer  :: k

    vq = [ x, y, z ] - wall_corner(:,1,i)
    do k = 1, 4
      vc(:,k) = wall_corner(:,k,i) - wall_corner(:,1,i)
    enddo
    q = vq
    cl = vc
    mc = 0.25d0 * ( cl(:,1) + cl(:,2) + cl(:,3) + cl(:,4) )
    d = min ( Point_Triangle_Distance ( q, mc, cl(:,1), cl(:,2) ), Point_Triangle_Distance ( q, mc, cl(:,2), cl(:,3) ), &
              Point_Triangle_Distance ( q, mc, cl(:,3), cl(:,4) ), Point_Triangle_Distance ( q, mc, cl(:,4), cl(:,1) ) )

  end function Local_Fan_Distance


  !> Local_Fan_Distance of wall face i from (x,y,z) through the table of the point (fanc_*): the value met for this face in
  !> the image wall_image of the same point, when the table holds it, else computed and kept. Either way the same function of
  !> the face and the point (the second pass of a point queries the points of the first). Linear probing from a hash of the
  !> face and the image; a slot of another point is free.
  function Fan_Cached ( i, x, y, z ) result ( d )
    implicit none
    integer, intent(in)  :: i
    real(R8), intent(in) :: x, y, z
    real(R8)             :: d
    ! Local
    integer :: h, k, hk, slot

    h = mod ( mod ( i, FANC ) * 31 + mod ( wall_image, FANC ) * 977, FANC )
    slot = -1
    do k = 0, FANC - 1
      hk = mod ( h + k, FANC )
      if ( fanc_tag(hk) /= fanc_now ) then
        slot = hk
        exit
      end if
      if ( fanc_face(hk) == i .and. fanc_img(hk) == wall_image ) then
        d = fanc_val(hk)
        return
      end if
    enddo
    d = Local_Fan_Distance ( i, x, y, z )
    if ( slot >= 0 ) then
      fanc_tag(slot) = fanc_now
      fanc_face(slot) = i
      fanc_img(slot) = wall_image
      fanc_val(slot) = d
    end if

  end function Fan_Cached


  !> Margin of the filter of the second pass for wall face i seen from (x,y,z): 2^-30 (|q - m| + r), m the mean of the
  !> corners and r the radius of the face. It covers the rounding of Local_Fan_Distance on triangles whose angle at the mean
  !> has 1/sin below 1e5, 3 (25 . 1e5 + 16) u (|q - m| + r), that of the local coordinates, and the 288 u S of the certified
  !> minimum (S <= |q - m| + 9 r); it widens the set of the faces computed, not the result.
  pure function Filter_Margin ( i, x, y, z ) result ( mg )
    implicit none
    integer, intent(in)  :: i
    real(R8), intent(in) :: x, y, z
    real(R8)             :: mg

    mg = 2d0**(-30) * ( Vnorm ( [ x, y, z ] - wall_corner(:,0,i) ) + wall_radius(i) )

  end function Filter_Margin


  !> First pass of Wall_Distance_Blk: an upper bound of the distance from (x,y,z) to wall face i. On a face of the fast path
  !> its distance (its four triangles); on another, the four triangles in local coordinates plus ghat and the margin; huge
  !> when those triangles are too ill-conditioned for the margin (the face is then computed in the second pass anyway).
  function Wall_Upper_Distance ( i, x, y, z ) result ( d )
    implicit none
    integer, intent(in)  :: i
    real(R8), intent(in) :: x, y, z
    real(R8)             :: d

    if ( wall_fast(i) ) then
      d = Wall_Face_Distance ( i, x, y, z )
    else if ( wall_fan_ok(i) ) then
      d = Fan_Cached ( i, x, y, z ) + wall_ghat(i) + Filter_Margin ( i, x, y, z )
    else
      d = huge ( 1d0 )
    end if

  end function Wall_Upper_Distance


  !> Second pass of Wall_Distance_Blk: the distance from (x,y,z) to wall face i (Wall_Face_Exact), or huge when the face
  !> cannot be nearer than min(wall_upper, wall_least), the bound of the first pass and the least distance computed so far
  !> in this pass: its four triangles in local coordinates, less ghat and the margin, are farther. Both are at least the
  !> minimum when the second pass ends with a face (wall_least always; wall_upper, else the pass is made again with no
  !> bound), so the face of the minimum is never left out, whatever the order of the search. A face of the fast path is
  !> always computed.
  function Wall_Exact_Distance ( i, x, y, z ) result ( d )
    implicit none
    integer, intent(in)  :: i
    real(R8), intent(in) :: x, y, z
    real(R8)             :: d

    if ( .not. wall_fast(i) .and. wall_fan_ok(i) ) then
      if ( Fan_Cached ( i, x, y, z ) - wall_ghat(i) - Filter_Margin ( i, x, y, z ) > &
           min ( wall_upper, wall_least ) ) then
        d = huge ( 1d0 )
        return
      end if
    end if
    d = Wall_Face_Exact ( i, x, y, z )
    wall_least = min ( wall_least, d )

  end function Wall_Exact_Distance


  !> Distance from (x,y,z) to wall face i of Compute_Yn: its four triangles on a face of the fast path (Wall_Face_Distance:
  !> the face to the resolution of its coordinates, or the meridional segment on a wedge), the certified minimum over the
  !> bilinear face otherwise (Bilinear_Face_Distance).
  function Wall_Face_Exact ( i, x, y, z ) result ( d )
    implicit none
    integer, intent(in)  :: i
    real(R8), intent(in) :: x, y, z
    real(R8)             :: d

    if ( wall_fast(i) ) then
      d = Wall_Face_Distance ( i, x, y, z )
    else
      call Bilinear_Face_Distance ( [ x, y, z ], wall_corner(:,1:4,i), d )
    end if

  end function Wall_Face_Exact



  pure function Cross3 ( u, v ) result ( w )
    implicit none
    real(R8), intent(in) :: u(3), v(3)
    real(R8)             :: w(3)

    w = [ u(2)*v(3) - u(3)*v(2), u(3)*v(1) - u(1)*v(3), u(1)*v(2) - u(2)*v(1) ]

  end function Cross3

end module MOSE_Lib_Wall_Distance

module MOSE_IO_BC
    use MOSE_Types_m

  implicit none


contains

  subroutine Setup_BC ( domain, MGL )
    use MOSE_IO_Wall
    use MOSE_Mod_BC_Q2D, only: Setup_Q2D_BC_Data

    implicit none
    type(MOSE_domain_type), intent(inout) :: domain(MGL)
    integer, intent(in)                   :: MGL
    ! Local
    integer :: m

    do m = 1, MGL
      call Allocate_BC ( domain(m) )
      
      if (allocated(viscous_flag)) deallocate(viscous_flag)
      allocate ( viscous_flag( 6 * domain(m) % nb, 6 ) )
      viscous_flag = .false.

      if (allocated(coupling_flag)) deallocate(coupling_flag)
      allocate ( coupling_flag( 6 * domain(m) % nb, 6 ) )    
      coupling_flag = .false.
    
      call Read_BCfile ( domain(m) % bc, domain(m) % nbound, domain(m) % n_bf, m )
      ! MOSE_open dialect: the records of type 200 against the rule of the type (MOSE_open Check_Rotational_Faces)
      call Check_Rotational_Faces_Open ( domain(m), m )
      ! the connections (101, 201) to a block one cell thick across the face
      call Check_Connection_Thickness ( domain(m), m )

      ! Block-to-rank map, second pass: now that the connection records are known the blocks
      ! go to the ranks by contiguity (before anything reads is_local_block on bc records).
      if (m == 1) call Partition_By_Connectivity ( domain(m) )

      if (m == 1) call Setup_Q2D_BC_Data ( domain(m) )

      if ((any(viscous_flag)) .and. (.not.VISC)) then
        write(*,*) ' [ERROR] Viscous wall BCs assigned with Eulerian model'
        stop
      end if
    
    end do

  end subroutine Setup_BC


  !> MOSE_open 1.0.0 Check_Rotational_Faces (IO_BC.f90:916-1010 of MOSE_open):
  !> type 200 joins the two k faces of one block (beyond a face of type 200 lies the cell next to the other k face of the same
  !> block, in the same column, turned by the angle of the wedge or of the sector). Every record of type 200 on face f of
  !> block b, cell (i, j, k), must lie on face 5 or 6 (R1), in a block of the mesh and inside it (R0), and have a record of
  !> type 200 on face 11 - f of block b in the same column (R2): the first record of the file that does not stops the run
  !> at set-up with MOSE_open's message (and its «Boundary conditions FAIL» and «STOP: boundary condition error» lines).
  !> Without it a sector cut along k, a ring closed by 200, 200 on one k face of a wedge or on a face 1 to 4 ran with wrong
  !> fluxes (SectorViscous split-*). The MOSE_open types of the records (bc%open_type: 0 in the GPU dialect, which is not
  !> checked).
  subroutine Check_Rotational_Faces_Open ( domain, level )
    use MOSE_Mod_MPI,  only: mpi_abort_all
    use MOSE_Global_m, only: MOSE_phase_prefix
    use IR_Precision,  only: str
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)                :: level
    ! Local
    type :: kface_records_type
      integer, allocatable :: r(:,:)
    end type kface_records_type
    type(kface_records_type), allocatable :: rec(:,:)
    logical, allocatable :: closed(:)
    integer :: n, b, f, i, j, k, p, tp
    character(len=512) :: msg
    character(len=64)  :: bcn
    character(len=*), parameter :: rule = ': type 200 joins the k faces of one block: '
    character(len=*), parameter :: cut = 'cut sectors along i or j; join rings by 101 at each junction'

    if ( .not. any ( domain % bc(1:domain % nbound) % open_type == 200 ) ) return
    if ( level == 1 ) then
      bcn = trim(MOSE_phase_prefix)//'bc.txt'
    else
      bcn = trim(MOSE_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt'
    end if

    allocate ( closed(domain % nb) )
    closed = .false.
    do n = 1, domain % nbound
      b = domain % bc(n) % b
      f = domain % bc(n) % f
      if ( domain % bc(n) % open_type == 200 .and. ( f == 5 .or. f == 6 ) .and. b >= 1 .and. b <= domain % nb ) &
        closed(b) = .true.
    end do
    allocate ( rec(domain % nb, 5:6) )
    do b = 1, domain % nb
      if ( .not. closed(b) ) cycle
      do f = 5, 6
        allocate ( rec(b,f) % r(domain % blk(b) % dim(1), domain % blk(b) % dim(2)) )
        rec(b,f) % r = 0
      end do
    end do
    do n = 1, domain % nbound
      b = domain % bc(n) % b
      f = domain % bc(n) % f
      if ( b < 1 .or. b > domain % nb ) cycle
      if ( .not. closed(b) .or. ( f /= 5 .and. f /= 6 ) ) cycle
      i = domain % bc(n) % i
      j = domain % bc(n) % j
      if ( i < 1 .or. i > domain % blk(b) % dim(1) .or. j < 1 .or. j > domain % blk(b) % dim(2) ) cycle
      rec(b,f) % r(i,j) = n
    end do

    do n = 1, domain % nbound
      if ( domain % bc(n) % open_type /= 200 ) cycle
      b = domain % bc(n) % b
      f = domain % bc(n) % f
      i = domain % bc(n) % i
      j = domain % bc(n) % j
      k = domain % bc(n) % k
      msg = ''
      if ( f /= 5 .and. f /= 6 ) then
        write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,1X,I0,A)') '[ERROR] ', trim(bcn), ', record ', n, &
          ': type 200 on face ', f, ' of block ', b, ' at i, j, k = ', i, j, k, &
          ': type 200 is for the k faces (5 and 6) of a wedge or a sector only; declare symmetry (300) on the axis'
      else if ( b < 1 .or. b > domain % nb ) then
        write(msg,'(3A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bcn), ', record ', n, ': type 200 on face ', f, &
          ' of block ', b, ', but the mesh has ', domain % nb, ' blocks'
      else if ( any ( [ i, j, k ] < 1 ) .or. any ( [ i, j, k ] > domain % blk(b) % dim ) ) then
        write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,1X,I0,A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bcn), ', record ', n, &
          ': type 200 on face ', f, ' of block ', b, ' at i, j, k = ', i, j, k, ': the cell is outside the block, of ', &
          domain % blk(b) % dim(1), ' x ', domain % blk(b) % dim(2), ' x ', domain % blk(b) % dim(3), ' cells'
      else
        p = rec(b,11-f) % r(i,j)
        if ( p == 0 ) then
          write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,A,I0,3A,I0,A)') '[ERROR] ', trim(bcn), ', record ', n, &
            ': type 200 on face ', f, ' of block ', b, ' at i, j = ', i, j, ', but face ', 11 - f, ' there has no record', &
            rule, 'give face ', 11 - f, ' there type 200 too'
        else
          tp = domain % bc(p) % open_type
          if ( tp == 101 .or. tp == 201 ) then
            write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,A,I0,A,I0,2A)') '[ERROR] ', trim(bcn), ', record ', n, &
              ': type 200 on face ', f, ' of block ', b, ' at i, j = ', i, j, ', but face ', 11 - f, ' there is of type ', &
              tp, rule, cut
          else if ( tp /= 200 ) then
            write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,A,I0,A,I0,2A,I0,A)') '[ERROR] ', trim(bcn), ', record ', n, &
              ': type 200 on face ', f, ' of block ', b, ' at i, j = ', i, j, ', but face ', 11 - f, ' there is of type ', &
              tp, rule, 'give face ', 11 - f, ' there type 200 too'
          end if
        end if
      end if
      if ( len_trim(msg) > 0 ) then
        write(*,'(A,T35,A)') '   Boundary conditions', 'FAIL'
        write(*,'(4X,A)') trim(msg)
        call mpi_abort_all ( 'STOP: boundary condition error (see above)' )
      end if
    end do

  end subroutine Check_Rotational_Faces_Open


  !> The blocks across the connections (types 101 and 201, both dialects): a record takes its two
  !> ghost cells from the first two cells of the block across the face, so that block needs at least gc = 2 cells in that
  !> direction. With one cell the second ghost would be a ghost cell of that block: one this stage has not filled yet or has,
  !> by the order of the records, or a read outside the block's data. The first such record stops the run at set-up, as
  !> MOSE_open did (2e31d8a); MOSE_open 1.0.0 goes on with a warning and takes the only cell twice (9439d96): not ported.
  subroutine Check_Connection_Thickness ( domain, level )
    use MOSE_Mod_MPI,  only: mpi_abort_all
    use MOSE_Global_m, only: MOSE_phase_prefix, gc
    use IR_Precision,  only: str
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)                :: level
    ! Local
    integer :: n, nd
    character(len=64) :: bcn

    do n = 1, domain % nbound
      if ( domain % bc(n) % type /= 1 ) cycle
      associate ( r => domain % bc(n) )
        if ( r % bs < 1 .or. r % bs > domain % nb .or. r % fs < 1 .or. r % fs > 6 ) cycle   ! not this check's error
        nd = domain % blk(r % bs) % dim((r % fs + 1) / 2)
        if ( nd >= gc ) cycle
        if ( level == 1 ) then
          bcn = trim(MOSE_phase_prefix)//'bc.txt'
        else
          bcn = trim(MOSE_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt'
        end if
        write(*,'(A,T35,A)') '   Boundary conditions', 'FAIL'
        write(*,'(4X,3A,I0,6(A,I0),A)') '[ERROR] ', trim(bcn), ', connection record ', n, ' (block ', r % b, &
          ', face ', r % f, '): block ', r % bs, ' across it has ', nd, ' cell across its face ', r % fs, &
          ', fewer than the ', gc, ' a connection needs'
        call mpi_abort_all ( 'STOP: boundary condition error (see above)' )
      end associate
    end do

  end subroutine Check_Connection_Thickness


  !> Second pass of the block-to-rank partition, once the connection records are known
  !> (Mod_MPI partition_blocks_connectivity): the directed table of connection cells between
  !> blocks (wd(b,bs) = ghost cells of block b fed by block bs), then the final map, printed
  !> per block by the root. The table is dense (nb x nb): above 4096 blocks the pass is skipped.
  subroutine Partition_By_Connectivity ( domain )
    use MOSE_Mod_MPI, only: partition_blocks_connectivity, block_owner, mpi_is_root, mpi_size_

    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: i, b, nb
    integer, allocatable :: wd(:,:), blk_ncells(:)

    nb = domain % nb
    if ( mpi_size_ > 1 ) then
      if ( nb > 4096 ) then
        if ( mpi_is_root ) write(*,'(A)') ' Block partition by connectivity skipped: more than 4096 blocks (LPT by size kept)'
      else
        allocate ( wd(nb, nb), blk_ncells(nb) )
        wd = 0
        do i = 1, domain % nbound
          if ( domain % bc(i) % type /= 1 ) cycle
          wd(domain % bc(i) % b, domain % bc(i) % bs) = wd(domain % bc(i) % b, domain % bc(i) % bs) + 1
        end do
        do b = 1, nb
          blk_ncells(b) = domain % blk(b) % dim(1) * domain % blk(b) % dim(2) * domain % blk(b) % dim(3)
        end do
        call partition_blocks_connectivity ( nb, blk_ncells, wd )
        deallocate ( wd, blk_ncells )
      end if
    end if

    if ( mpi_is_root ) then
      write(*,'(A)') ' Block map (rank per block):'
      do b = 1, nb
        write(*,'(A9,I3,A3,3I5,A8,I3)') ' - Block ', b, ' = ', domain % blk(b) % dim, '  rank =', block_owner(b)
      end do
    end if

  end subroutine Partition_By_Connectivity


  subroutine Allocate_BC ( domain )
    
    implicit none
    class(MOSE_domain_type) :: domain
    ! Local
    integer :: b, n, ni, nj, nk

    n = 0

    do b = 1, domain % nb

      ni = domain % blk(b) % dim(1)
      nj = domain % blk(b) % dim(2)
      nk = domain % blk(b) % dim(3)

      n = n + 2*nj*nk + 2*ni*nk + 2*nj*ni

    end do

    domain % nbound = n
    allocate ( domain % bc ( domain % nbound ) )
    allocate ( domain % n_bf ( domain % nb, 6 ) )
    
  end subroutine Allocate_BC


  subroutine Read_BCfile ( bc, n, n_bf, level )
    use MOSE_Global_m
    use MOSE_IO_Wall
    use MOSE_Mod_GSI, only : setup_GSI
    use IR_Precision
    use MOSE_Mod_MPI
    use MOSE_IO_BC_Open, only: BC_DIALECT_LEGACY, BC_DIALECT_OPEN, Detect_BC_Dialect, &
                               Skip_BC_Record, Read_BC_Record_Open, Open_BC_Begin, Open_Check_Manifolds
    implicit none
    type(MOSE_bc_type), dimension(n), intent(inout) :: bc
    integer, intent(in)                             :: n, level
    integer, dimension(1:,1:), intent(inout)        :: n_bf
    ! Local
    integer :: cc, i, s, nconnect, nwall, ngsi, nSRM, nio, nsym, nper, nchimera, nnozzle, ncoupled, next, nmanifold, nKaffs, nq2d
    integer :: di(5), ti
    integer :: unitfile, ios, cios, n_proof, ip
    integer :: dialect
    character(len=32) :: p0file
    character(len=256) :: q2d_line


    ! Open file
    if (level == 1) then
      open(newunit=unitfile,file='INPUT/'//trim(MOSE_phase_prefix)//'bc.txt',status='old',iostat=ios,action='read')
    else
      open(newunit=unitfile,file='INPUT/'//trim(MOSE_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt',status='old',iostat=ios,action='read')
    endif
    if (ios/=0) error stop 'BC file not found'

    ! Counters for specific BC types
    cios = 0
    nconnect = 0
    nwall = 0
    ngsi = 0
    nSRM = 0
    nio = 0
    nsym = 0
    nper = 0
    nchimera = 0
    nnozzle = 0
    ncoupled = 0
    nmanifold = 0
    next = 0
    nKaffs = 0
    nq2d = 0

    ! Counter for number of cells per face in each block
    n_bf = 0

    ! Which dialect is this file written in? Legacy MOSE ids, or the 3-digit
    ! MOSE_open/ATLAS ids (translated record by record below).
    dialect = Detect_BC_Dialect ( unitfile )
    if (mpi_is_root .and. level == 1 .and. dialect == BC_DIALECT_OPEN) then
      write(*,*)
      write(*,'(A)') ' Boundary condition file in MOSE_open (ATLAS) format'
    endif

    ! Cheak BC file consistency
    ios = 0; n_proof = -1
    do while (ios==0)
      read( unitfile,*,iostat=ios ) di(1), di(2), di(3), di(4), di(5), ti
      call Skip_BC_Record ( unitfile, ti, dialect, ios )
      n_proof = n_proof + 1
    enddo

    if (n_proof /= n) then
      write(*,'(A84)') "[ERROR] Boundary conditions mesh is different than the one of the initial conditions"
      write(*,*) "        Number of assigned BCs in the file = ",n_proof
      write(*,*) "        Number of boundary faces in the IC = ",n
      stop
    endif

    ! Read file
    rewind(unitfile)
    ! the MOSE_open dialect: the property lines read as MOSE_open 1.0.0 does (the line of the file in the messages)
    if (dialect == BC_DIALECT_OPEN) then
      if (level == 1) then
        call Open_BC_Begin ( trim(MOSE_phase_prefix)//'bc.txt' )
      else
        call Open_BC_Begin ( trim(MOSE_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt' )
      end if
    end if
    do i = 1, n
       
      ! First line is equal for every BC type
      read( unitfile,*,iostat=ios ) bc(i)%b, bc(i)%i, bc(i)%j, bc(i)%k, bc(i)%f, bc(i)%type
      if (ios/=0) write(*,*) '  Error in BC file'

      ! n_bf update
      n_bf( bc(i) % b, bc(i) % f ) = n_bf( bc(i) % b, bc(i) % f ) + 1

      ! Second line is BC type-dependent. In the MOSE_open dialect the whole
      ! record is read and translated to the legacy id/fields first, so only the
      ! counters (summary print + WALL/CHIMERA/GSI flags) are left to update.
      if (dialect == BC_DIALECT_OPEN) then

        call Read_BC_Record_Open ( unitfile, bc(i), ios, i )

        select case( bc(i)%type )
          case(1);            nconnect = nconnect + 1
          case(2);            nper     = nper     + 1
          case(3);            nsym     = nsym     + 1
          case(4,24,25);      nio      = nio      + 1
          case(5,6);          nwall    = nwall    + 1
          case(8,9,10,12,13); nwall    = nwall    + 1; ngsi = ngsi + 1
          case(11);           next     = next     + 1
          case(14);           nwall    = nwall    + 1; nSRM = nSRM + 1
          case(22);           nnozzle  = nnozzle  + 1
          case(666);          nchimera = nchimera + 1
          case(667);          nq2d     = nq2d     + 1
          case(1000);         ncoupled = ncoupled + 1
          case(1001);         nmanifold = nmanifold + 1
        end select

        if (bc(i)%p0time%exists) cios = 1        ! drives the 'Time-dependent BC' notice

        cycle

      endif

      select case( bc(i)%type )
        case(1)
          nconnect = nconnect + 1
          read( unitfile,*,iostat=ios ) &
          bc(i)%bs, bc(i)%is, bc(i)%js, bc(i)%ks, bc(i)%fs, bc(i)%d11, bc(i)%d12, bc(i)%d21, bc(i)%d22
          allocate ( bc(i) % Pg (nprim, 6) )
        
        case(2)
          nper = nper + 1
        
        case(3)
          nsym = nsym + 1
        
        case(667)
          nq2d = nq2d + 1
          allocate ( bc(i) % Pg (nprim, 6) )
          read(unitfile, '(A)', iostat=ios) q2d_line
          q2d_line = adjustl(q2d_line)
          ip = index(trim(q2d_line), ' ')
          if (ip > 0) then
            bc(i)%q2d_file = q2d_line(1:ip-1)
            if (index(q2d_line(ip:), 'periodic') > 0) bc(i)%q2d_periodic = .true.
          else
            bc(i)%q2d_file = trim(q2d_line)
          endif

        case(4)
          nio = nio + 1
          allocate( bc(i) % ci(1 : nsc+nrans) )
          read( Unitfile,*,iostat=ios ) &
          bc(i)%mach, bc(i)%T0, p0file, bc(i)%alpha, bc(i)%beta, bc(i)%pamb, bc(i)%rel_fac, (bc(i)%ci(s), s = 1, nsc+nrans)
          ! Time-varying properties: if the read string is not convertible to a real, the BC is time-dependent
          read(p0file,*,iostat=cios) bc(i)%p0
          if (cios/=0) call bc(i)%p0time%initialize(file=p0file,bar=.true.)

        case(5)
          nwall = nwall + 1
          viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          read(unitfile,*,iostat=ios) bc(i)%qw
        
        case(6)
          nwall = nwall + 1
          viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          read(unitfile,*,iostat=ios) bc(i)%Tw
        
        case(8)
          nwall = nwall + 1
          ngsi = ngsi + 1
          viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          read(unitfile,*,iostat=ios) bc(i)%Tw, bc(i)%qrad

        case(9,10,12,13)
          nwall = nwall + 1
          ngsi = ngsi + 1
          viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          read(unitfile,*,iostat=ios) bc(i)%qrad

        case(11)
          next = next + 1

        case(14)
          nwall = nwall + 1
          nSRM = nSRM + 1
          allocate( bc(i) % ci(1 : nsc) )
          read(unitfile,*,iostat=ios) bc(i)%aCoeff, bc(i)%n, bc(i)%pRef, bc(i)%Taf, bc(i)%haf, (bc(i)%ci(s), s = 1, nsc)

        case(22)
          nnozzle = nnozzle + 1
          allocate( bc(i) % ci(1 : nsc+nrans) )
          read( unitfile,*,iostat=ios ) &
          bc(i)%mach, bc(i)%T0, bc(i)%p0, bc(i)%alpha, bc(i)%beta, bc(i)%pamb, bc(i)%rel_fac, (bc(i)%ci(s), s = 1, nsc+nrans)

        case(666)
          nchimera = nchimera + 1
          read( unitfile,*,iostat=ios ) (bc(i)%ni(cc),cc=1,2)
          allocate(bc(i)%donorID(1:sum(bc(i)%ni),1:4))
          allocate(bc(i)%volume_fraction(1:sum(bc(i)%ni)))
          do s = 1, bc(i)%ni(1)
            read( unitfile,*,iostat=ios ) bc(i)%donorID(s,1:4), bc(i)%volume_fraction(s)
          enddo
          do s = bc(i)%ni(1)+1, bc(i)%ni(1)+bc(i)%ni(2)
            read( unitfile,*,iostat=ios ) bc(i)%donorID(s,1:4), bc(i)%volume_fraction(s)
          enddo
          allocate ( bc(i) % Pg (nprim, 6) )

        case(1000)
          ncoupled = ncoupled + 1
          coupling_flag( bc(i)%b , bc(i)%f ) = .true.
          read( unitfile,*,iostat=ios ) &
          bc(i)%bs, bc(i)%is, bc(i)%js, bc(i)%ks, bc(i)%fs, bc(i)%d11, bc(i)%d12, bc(i)%d21, bc(i)%d22
          allocate(bc(i)%ext_flux(nprim))
          bc(i)%ext_flux = 0.0
          allocate ( bc(i) % Pg (1, 6) )
        
        case(1001)
          nmanifold = nmanifold + 1
          read( unitfile,*,iostat=ios ) bc(i)%bs, bc(i)%fs
          
        case(999)
          nKaffs = nKaffs + 1
           read(unitfile,*,iostat=ios) bc(i)%bs, bc(i)%fs

      end select

    end do
    ! MOSE_open dialect: the manifold groups (501) of the 1.0.0 form, checked once every record is read (Open_Check_Manifolds)
    if (dialect == BC_DIALECT_OPEN) call Open_Check_Manifolds ( level )
    ! Set global flags on ALL ranks (not just root) to avoid MPI deadlocks
    if (level == 1) then
      if (nwall > 0) WALL = .true.
      if (nchimera > 0) CHIMERA = .true.
      if (ngsi > 0) call Setup_GSI
    endif

    if (mpi_is_root) then
    if (level == 1) then
    write(*,*)
    write(*,'(A)') ' Boundary Conditions:'
    write(*,'(A,I8)') '  - Connection      --> ', nconnect
    write(*,'(A,I8)') '  - Viscous wall    --> ', nwall
    if (ngsi > 0) then
      write(*,'(A,I8)') '  - GSI (inc. wall) --> ', ngsi
    endif
    write(*,'(A,I8)') '  - Inflow/outflow  --> ', nio
    write(*,'(A,I8)') '  - Symmetry        --> ', nsym
    write(*,'(A,I8)') '  - Periodicity     --> ', nper
    write(*,'(A,I8)') '  - Extrapolation   --> ', next
    if (nchimera > 0) then
      write(*,'(A,I8)') '  - Chimera         --> ', nchimera
    endif
    if (ncoupled > 0) then
      write(*,'(A,I8)') '  - Coupled wall    --> ', ncoupled
    endif
    if (nSRM > 0) then
        write(*,'(A,I8)') '  - SRM wall        --> ', nSRM
    endif
    if (nkaffs > 0) then
       write(*,'(A,I8)') '  - Coupled 1D-MultiD    --> ', nkaffs
    endif
    if (nq2d > 0) then
       write(*,'(A,I8)') '  - Q2D Mapped      --> ', nq2d
    endif
  endif
    if (cios/=0) write(*,*) '  Time-dependent BC'
   endif
    close( Unitfile )

  end subroutine Read_BCfile


end module MOSE_IO_BC

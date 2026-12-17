module MOSE_Lib_Metrics
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_General_Types_m
  use MOSE_Types_m
  use MOSE_Global_m
  use MOSE_Parameters_m

  implicit none
  public
  real(R8), public :: delthe   ! grid axisymmetric angle

contains


  subroutine Setup_Metrics ( domain )

    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: b, f, lower, upper, i, j, k
    integer :: Bm, Im, Jm, Km, Fm, Bs, Is, Js, Ks, Fs, d11s, d12s, d21s, d22s
    type(MOSE_vector_3D_type) :: N1, N2, N3, N4, N5, N6, N7, N8

    call Check_Mesh_Type ( domain )
    
    do b = 1, domain % nb
      !$omp parallel
      ! Compute metric tensor and cell dimension across i,j,k. => block % M, & block % dl      
      !$omp do collapse(3) private(i, j, k, N1, N2, N3, N4, N5, N6, N7, N8)
      do k = 1, domain % blk(b) % dim(3)
      do j = 1, domain % blk(b) % dim(2)
      do i = 1, domain % blk(b) % dim(1)
        N1 % c = domain % blk(b) % node(i-1,j-1,k-1) % c
        N2 % c = domain % blk(b) % node(i-1,j-1,k  ) % c
        N3 % c = domain % blk(b) % node(i-1,j  ,k-1) % c
        N4 % c = domain % blk(b) % node(i-1,j  ,k  ) % c
        N5 % c = domain % blk(b) % node(i  ,j-1,k-1) % c
        N6 % c = domain % blk(b) % node(i  ,j-1,k  ) % c
        N7 % c = domain % blk(b) % node(i  ,j  ,k-1) % c
        N8 % c = domain % blk(b) % node(i  ,j  ,k  ) % c
        call Compute_Metric_Tensor ( N1, N2, N3, N4, N5, N6, N7, N8, domain % blk(b) % M(i,j,k), domain % blk(b) % dl(i,j,k), domain % blk(b) % vol(i,j,k) )
      enddo; enddo; enddo
      !$omp end parallel

      ! Compute Normal & Area
      call Compute_Norm_Area ( domain % blk(b) )
    enddo

    if (VISC) then

      ! Compute wall minimum distance => block%yn
      call Compute_Yn ( domain % blk(:), domain % bc, domain % nb, domain % nbound ) 
      
      !$omp parallel
      ! Set wall-distance in connected cells
      !$omp do schedule (dynamic) private(i, Bm, Im, Jm, Km, Fm, Bs, Is, Js, Ks)
      do i = 1, domain % nbound
        select case ( domain % bc(i) % type )
          case(1)
            Bm = domain % bc(i) % b
            Im = domain % bc(i) % i 
            Jm = domain % bc(i) % j 
            Km = domain % bc(i) % k 
            Fm = domain % bc(i) % f
            Bs = domain % bc(i) % bs
            Is = domain % bc(i) % is
            Js = domain % bc(i) % js
            Ks = domain % bc(i) % ks
            call Yn_Connection ( Im, Jm, Km, Fm, domain % blk(Bm), &
                                 Is, Js, Ks, domain % blk(Bs) )
        end select
      enddo
      !$omp end parallel
    endif
    
    !$omp parallel
    ! Create the nodes for gc layers of ghost cell
    !$omp do schedule (dynamic) private(i, Bm, Im, Jm, Km, Fm, Bs, Is, Js, Ks, Fs, d11s, d12s, d21s, d22s)
    do i = 1, domain % nbound
      Bm = domain % bc(i) % b
      Im = domain % bc(i) % i 
      Jm = domain % bc(i) % j 
      Km = domain % bc(i) % k 
      Fm = domain % bc(i) % f
      select case ( domain % bc(i) % type )
        case(1)
          Bs = domain % bc(i) % bs
          Is = domain % bc(i) % is 
          Js = domain % bc(i) % js 
          Ks = domain % bc(i) % ks 
          Fs = domain % bc(i) % fs
          d11s = domain % bc(i) % d11
          d12s = domain % bc(i) % d12
          d21s = domain % bc(i) % d21
          d22s = domain % bc(i) % d22
          call BC_Connect_Metrics ( Im, Jm, Km, Fm, domain % blk(Bm), &
                                    Is, Js, Ks, Fs, domain % blk(Bs), d11s, d12s, d21s, d22s, &
                                    domain % bc(i) % Mg, domain % bc(i) % dlg, domain % bc(i) % volg, &
                                    periodic = (domain % bc(i) % open_type == 201) )   ! MOSE_open 201: translated ghost nodes
        case(3)
          call BC_Symmetry_Metrics ( Im, Jm, Km, Fm, domain % blk(Bm), &
                                     domain % bc(i) % Mg, domain % bc(i) % dlg, domain % bc(i) % volg )
        case default  ! Rientra qui anche CHIMERA
          call BC_Extrapolate_Metrics ( Im, Jm, Km, Fm, domain % blk(Bm), &
                                        domain % bc(i) % Mg, domain % bc(i) % dlg, domain % bc(i) % volg )
      end select
    enddo
    !$omp end parallel

    ! Flat SoA mirrors of the geometry for device-mappable, coalesced flux
    ! access. Done last so interior (metric loop) AND
    ! ghost cells (BC_*_Metrics above) are already set; full-range copy so
    ! m_f/dl_f mirror M/dl wherever the flux stencils read them.
    do b = 1, domain % nb
      !$omp parallel do collapse(3) private(i,j,k)
      do k = 1-gc, domain % blk(b) % dim(3)+gc
      do j = 1-gc, domain % blk(b) % dim(2)+gc
      do i = 1-gc, domain % blk(b) % dim(1)+gc
        domain % blk(b) % m_f(:,:,i,j,k) = domain % blk(b) % M(i,j,k) % c
        domain % blk(b) % dl_f(:,i,j,k)  = domain % blk(b) % dl(i,j,k) % c
      enddo; enddo; enddo
      ! Face metrics (asymmetric per-direction bounds, matching dir(d)%f)
      associate ( bk => domain % blk(b) )
      do k = 1, bk%dim(3); do j = 1, bk%dim(2); do i = 0, bk%dim(1)
        bk%fm1(1:3,i,j,k) = bk%dir(1)%f(i,j,k)%n;  bk%fm1(4,i,j,k) = bk%dir(1)%f(i,j,k)%a
      enddo; enddo; enddo
      do k = 1, bk%dim(3); do j = 0, bk%dim(2); do i = 1, bk%dim(1)
        bk%fm2(1:3,i,j,k) = bk%dir(2)%f(i,j,k)%n;  bk%fm2(4,i,j,k) = bk%dir(2)%f(i,j,k)%a
      enddo; enddo; enddo
      do k = 0, bk%dim(3); do j = 1, bk%dim(2); do i = 1, bk%dim(1)
        bk%fm3(1:3,i,j,k) = bk%dir(3)%f(i,j,k)%n;  bk%fm3(4,i,j,k) = bk%dir(3)%f(i,j,k)%a
      enddo; enddo; enddo
      end associate
    enddo

  end subroutine Setup_Metrics


  subroutine Check_Mesh_Type( domain )
    use, intrinsic :: iso_fortran_env, only : iostat_end

    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    real(R8) :: theta1, theta2, theta(2)
    real(R8) :: r0, r1  ! radius sqrt(y^2+z^2) at k=0 and k=1 probe node


    ! Mesh definition (2D,2Daxi,3D)
    if (domain%Blk(1)%dim(3)>1) then
      ! 3D
      ndir = 3
      associate( node => domain%Blk(1)%node, jm => domain%Blk(1)%dim(2), km => domain%Blk(1)%dim(3) )
        theta1 = atan2( node(0,1,0)%c(3),node(0,1,0)%c(2) ) ! computes axisymmetric angle
        theta2 = atan2( node(0,1,km)%c(3),node(0,1,km)%c(2) )
        theta(1) = theta2-theta1
        theta1 = atan2( node(0,jm,0)%c(3), node(0,jm,0)%c(2) )
        theta2 = atan2( node(0,jm,km)%c(3), node(0,jm,km)%c(2) )
        theta(2) = theta2-theta1
      end associate
      if ( (theta(1)-theta(2)) < 1.d-5 ) then
        delthe = theta(1)
      else
        delthe = 0d0
      endif
    elseif (domain%Blk(1)%dim(3)==1 .and. domain%Blk(1)%dim(2)==1) then
      ! 1D
      ndir = 1
      delthe = 0d0
    else
      ! 2D
      ndir = 2
      associate( node => domain%Blk(1)%node, jm => domain%Blk(1)%dim(2) )
        theta1 = atan2( node(0,1,0)%c(3),node(0,1,0)%c(2) ) ! computes axisymmetric angle
        theta2 = atan2( node(0,1,1)%c(3),node(0,1,1)%c(2) )
        theta(1) = theta2-theta1
        theta1 = atan2( node(0,jm,0)%c(3), node(0,jm,0)%c(2) )
        theta2 = atan2( node(0,jm,1)%c(3), node(0,jm,1)%c(2) )
        ! For true axisymmetry, the radius r=sqrt(y^2+z^2) must be conserved between k-planes.
        ! A flat-plate mesh with z(k=0)=0 at the wall (y=0) gives r=0, which would
        ! falsely satisfy the theta-difference check. Guard against this degenerate case (MOSE_open).
        r0 = sqrt( node(0,1,0)%c(2)**2 + node(0,1,0)%c(3)**2 )
        r1 = sqrt( node(0,1,1)%c(2)**2 + node(0,1,1)%c(3)**2 )
      end associate
      theta(2) = theta2-theta1
      if ( (theta(1)-theta(2)) < 1.d-5 .and. &
           r0 > 1.d-10 .and. abs(r0-r1) < 1.d-5*r0 ) then
        ! 2Daxi
        delthe = theta(1)
      else
        ! 2D
        delthe = 0.d0
      endif
    endif

  end subroutine Check_Mesh_Type


  subroutine Compute_Norm_Area( b )
  
    implicit none
    class(MOSE_block_type) :: b  
    ! Local
    real(R8) :: Ai, snix, sniy, sniz, Aj, snjx, snjy, snjz, Ak, snkx, snky, snkz
    integer      :: i, j, k, im, jm, km
    real(R8) :: d1(3), d2(3), d3(3)
    real(R8) :: snixx, sniyy, snizz, snjxx, snjyy, snjzz, snkxx, snkyy, snkzz
    real(R8) :: scal, signi, signj, signk
  

    ! Peliminary operations
    im = b%dim(1)
    jm = b%dim(2)
    km = b%dim(3)
  
    ! compute sign of normal vectors to the intefaces
  
    ! i direction
    d1 = b%node(1,1,1)%c - b%node(1,0,0)%c
    d2 = b%node(1,0,1)%c - b%node(1,1,0)%c
  
    d3(1)=(d1(2)*d2(3)-d1(3)*d2(2))
    d3(2)=(d1(3)*d2(1)-d1(1)*d2(3))
    d3(3)=(d1(1)*d2(2)-d1(2)*d2(1))
  
    snixx=d3(1)
    sniyy=d3(2)
    snizz=d3(3)
  
    d1 = 0.25d0*( b%node(1,1,1)%c + b%node(1,0,1)%c + b%node(1,0,0)%c + b%node(1,1,0)%c )
    d2 = 0.25d0*( b%node(0,1,1)%c + b%node(0,0,1)%c + b%node(0,0,0)%c + b%node(0,1,0)%c )
  
    d3(1)=d1(1)-d2(1)
    d3(2)=d1(2)-d2(2)
    d3(3)=d1(3)-d2(3)
  
    scal=d3(1)*snixx+d3(2)*sniyy+d3(3)*snizz
  
    signi=sign(1.d0,scal)

    ! j direction
    d1 = b%node(0,1,1)%c - b%node(1,1,0)%c
    d2 = b%node(1,1,1)%c - b%node(0,1,0)%c
  
    d3(1)=(d1(2)*d2(3)-d1(3)*d2(2))
    d3(2)=(d1(3)*d2(1)-d1(1)*d2(3))
    d3(3)=(d1(1)*d2(2)-d1(2)*d2(1))
  
    snjxx=d3(1)
    snjyy=d3(2)
    snjzz=d3(3)
  
    d1 = 0.25d0*( b%node(1,1,1)%c + b%node(0,1,1)%c + b%node(0,1,0)%c + b%node(1,1,0)%c )
    d2 = 0.25d0*( b%node(1,0,1)%c + b%node(0,0,1)%c + b%node(0,0,0)%c + b%node(1,0,0)%c )
  
    d3(1)=d1(1)-d2(1)
    d3(2)=d1(2)-d2(2)
    d3(3)=d1(3)-d2(3)
  
    scal=d3(1)*snjxx+d3(2)*snjyy+d3(3)*snjzz
  
    signj=sign(1.d0,scal)

    ! k direction
    d1 = b%node(0,1,1)%c - b%node(1,0,1)%c
    d2 = b%node(0,0,1)%c - b%node(1,1,1)%c
  
    d3(1)=(d1(2)*d2(3)-d1(3)*d2(2))
    d3(2)=(d1(3)*d2(1)-d1(1)*d2(3))
    d3(3)=(d1(1)*d2(2)-d1(2)*d2(1))
  
    snkxx=d3(1)
    snkyy=d3(2)
    snkzz=d3(3)
  
    d1 = 0.25d0*( b%node(1,1,1)%c + b%node(0,1,1)%c + b%node(0,0,1)%c + b%node(1,0,1)%c )
    d2 = 0.25d0*( b%node(1,1,0)%c + b%node(0,1,0)%c + b%node(0,0,0)%c + b%node(1,0,0)%c )
  
    d3(1)=d1(1)-d2(1)
    d3(2)=d1(2)-d2(2)
    d3(3)=d1(3)-d2(3)
  
    scal=d3(1)*snkxx+d3(2)*snkyy+d3(3)*snkzz
  
    signk=sign(1.d0,scal)
    
    ! compute metrics: n, A
    
    !$omp parallel private (d1,d2,d3,i,j,k,snix,sniy,sniz,Ai,Aj,snjx,snjy,snjz,Ak,snkx,snky,snkz)
    
    ! i direction
    !$omp do collapse(3)
    do k = 1, km ; do j = 1, jm ; do i = 0, im
  
      d1 = b%node(i,j,k)%c - b%node(i,j-1,k-1)%c
      d2 = b%node(i,j-1,k)%c - b%node(i,j,k-1)%c
  
      d3(1)=(d1(2)*d2(3)-d1(3)*d2(2))*.5d0
      d3(2)=(d1(3)*d2(1)-d1(1)*d2(3))*.5d0
      d3(3)=(d1(1)*d2(2)-d1(2)*d2(1))*.5d0
  
      Ai = sqrt(d3(1)**2+d3(2)**2+d3(3)**2)
  
      if (Ai == 0d0) then
        snix = 0d0
        sniy = 0d0
        sniz = 0d0
      else
        snix = d3(1)/Ai*signi
        sniy = d3(2)/Ai*signi
        sniz = d3(3)/Ai*signi
      end if
  
      !% Assign computed normal and area to metrics object
      b%dir(1)%f(i,j,k)%a = Ai
      b%dir(1)%f(i,j,k)%n = [ snix, sniy, sniz ]
      
    enddo; enddo; enddo
  
    ! j direction
    !$omp do collapse(3)
    do k = 1, km ; do j = 0, jm ; do  i = 1, im
  
      d1 = b%node(i-1,j,k)%c - b%node(i,j,k-1)%c
      d2 = b%node(i,j,k)%c - b%node(i-1,j,k-1)%c
  
      d3(1)=(d1(2)*d2(3)-d1(3)*d2(2))*.5d0
      d3(2)=(d1(3)*d2(1)-d1(1)*d2(3))*.5d0
      d3(3)=(d1(1)*d2(2)-d1(2)*d2(1))*.5d0
  
      Aj = sqrt(d3(1)**2+d3(2)**2+d3(3)**2)
  
      if (Aj == 0d0) then
        snjx = 0d0
        snjy = 0d0
        snjz = 0d0
      else
        snjx = d3(1)/Aj*signj
        snjy = d3(2)/Aj*signj
        snjz = d3(3)/Aj*signj
      end if
  
      !% Assign computed normal and area to metrics object
      b%dir(2)%f(i,j,k)%A = Aj
      b%dir(2)%f(i,j,k)%n = [ snjx, snjy, snjz ]
  
    enddo; enddo; enddo
  
    ! k direction
    !$omp do collapse(3)
    do k = 0, km ; do j = 1, jm ; do i = 1, im
  
      d1 = b%node(i-1,j,k)%c - b%node(i,j-1,k)%c
      d2 = b%node(i-1,j-1,k)%c - b%node(i,j,k)%c
  
      d3(1)=(d1(2)*d2(3)-d1(3)*d2(2))*.5d0
      d3(2)=(d1(3)*d2(1)-d1(1)*d2(3))*.5d0
      d3(3)=(d1(1)*d2(2)-d1(2)*d2(1))*.5d0
  
      Ak = sqrt(d3(1)**2+d3(2)**2+d3(3)**2)
  
      if (Ak == 0d0) then
        snkx = 0d0
        snky = 0d0
        snkz = 0d0
      else
        snkx = d3(1)/Ak*signk
        snky = d3(2)/Ak*signk
        snkz = d3(3)/Ak*signk
      end if
  
      !% Assign computed normal and area to metrics object
      b%dir(3)%f(i,j,k)%A = Ak
      b%dir(3)%f(i,j,k)%n = [ snkx, snky, snkz ]
  
    enddo; enddo; enddo
    !$omp end parallel
  
  end subroutine Compute_Norm_Area


  subroutine Compute_Metric_Tensor( N1, N2, N3, N4, N5, N6, N7, N8, M, dl, vol )

    implicit none
    type(MOSE_vector_3D_type), intent(in)  :: N1, N2, N3, N4, N5, N6, N7, N8
    type(MOSE_tensor_3D_type), intent(out) :: M
    type(MOSE_vector_3D_type), intent(out) :: dl
    real(R8), intent(out)             :: vol
    ! Local
    integer  :: h
    real(R8) :: det, A(3,3), cofactor(3,3)
    real(R8) :: r(3,8), ea(3,3), v
    real(R8), volatile :: rv(3,8)   ! the nodes relative to N1, rounded once as written (the volume, below)

    ! Compute average cell dimension. A is M^-1, inverse of metric tensor.
    ! M1 = [ xcs, ycs, zcs ; xet, yet, zet ; xzi, yzi, zzi ].
    
    A(1,:) = N5 % c - N1 % c + &
             N6 % c - N2 % c + &
             N7 % c - N3 % c + &
             N8 % c - N4 % c
  
    A(2,:) = N3 % c - N1 % c + &
             N4 % c - N2 % c + &
             N7 % c - N5 % c + &
             N8 % c - N6 % c
             
    A(3,:) = N2 % c - N1 % c + &
             N4 % c - N3 % c + &
             N6 % c - N5 % c + &
             N8 % c - N7 % c

    A = 0.25d0 * A

    ! Determinant of M^-1.
    det = A(1,1)*A(2,2)*A(3,3) - A(1,1)*A(2,3)*A(3,2)  &
        - A(1,2)*A(2,1)*A(3,3) + A(1,2)*A(2,3)*A(3,1)  &
        + A(1,3)*A(2,1)*A(3,2) - A(1,3)*A(2,2)*A(3,1)

    if ( abs(det) == 0d0 ) then   ! MOSE_open Lib_Metrics prints the same line as an [ERROR] and stops
      write(*,'(A)') ' [ERROR] Metric tensor det=0: a degenerate cell in the mesh (MOSE_open stops here too)'
      error stop 'Compute_Metric_Tensor: det = 0'

      M % c = 0d0
      do h = 1, 3
        M % c(h,h) = 1d0
      enddo

    else
      
      cofactor(1,1) =  (A(2,2)*A(3,3)-A(2,3)*A(3,2))
      cofactor(1,2) = -(A(2,1)*A(3,3)-A(2,3)*A(3,1))
      cofactor(1,3) =  (A(2,1)*A(3,2)-A(2,2)*A(3,1))
      cofactor(2,1) = -(A(1,2)*A(3,3)-A(1,3)*A(3,2))
      cofactor(2,2) =  (A(1,1)*A(3,3)-A(1,3)*A(3,1))
      cofactor(2,3) = -(A(1,1)*A(3,2)-A(1,2)*A(3,1))
      cofactor(3,1) =  (A(1,2)*A(2,3)-A(1,3)*A(2,2))
      cofactor(3,2) = -(A(1,1)*A(2,3)-A(1,3)*A(2,1))
      cofactor(3,3) =  (A(1,1)*A(2,2)-A(1,2)*A(2,1))

      M % c = cofactor / det

    endif

    ! Cell length in i,j,k
    do h = 1, 3
      dl % c(h) = sqrt( A(h,1)**2 + A(h,2)**2 + A(h,3)**2 )
    enddo

    ! Cell volume (the volume of MOSE_open 1.0.0, Lib_Metrics.f90:546-579 and 654 there).
    ! Not the sum of 5 tetrahedra of the nodes, which on a cell with twisted (non-planar) faces is not the volume bounded by
    ! the bilinear faces (up to +-13 % off on the random cells of ViscousOpenPatch). As MOSE_open 1.0.0: the integral of
    ! det J of the trilinear map of the nodes, whose faces are the bilinear faces of Compute_Norm_Area, shared with the
    ! cells next door:
    !   V = 1/6 sum_d e_d . (S_d- + S_d+),
    ! e_d the mean edge of direction d and S_d-, S_d+ the area vectors, (diagonal x diagonal)/2, of the two faces of
    ! direction d, both along +d. Exact on every cell, twisted faces included; the volumes of the cells sum to the volume
    ! enclosed by the boundary faces. Signed (negative on a left-handed cell), stored in absolute value.
    ! Only differences of nodes enter; the nodes relative to N1 go through a VOLATILE array so that a compiler that may
    ! reassociate floating point does not rewrite a difference of differences (as MOSE_open 1.0.0).
    rv(:,1) = 0d0
    rv(:,2) = N2 % c - N1 % c
    rv(:,3) = N3 % c - N1 % c
    rv(:,4) = N4 % c - N1 % c
    rv(:,5) = N5 % c - N1 % c
    rv(:,6) = N6 % c - N1 % c
    rv(:,7) = N7 % c - N1 % c
    rv(:,8) = N8 % c - N1 % c
    r = rv
    ea(:,1) = 0.25d0 * ( r(:,5) + ( r(:,6) - r(:,2) ) + ( r(:,7) - r(:,3) ) + ( r(:,8) - r(:,4) ) )
    ea(:,2) = 0.25d0 * ( r(:,3) + ( r(:,4) - r(:,2) ) + ( r(:,7) - r(:,5) ) + ( r(:,8) - r(:,6) ) )
    ea(:,3) = 0.25d0 * ( r(:,2) + ( r(:,4) - r(:,3) ) + ( r(:,6) - r(:,5) ) + ( r(:,8) - r(:,7) ) )
    ! The faces, corners in the cyclic order that turns about +d: i N1 N3 N4 N2 and N5 N7 N8 N6, j N1 N2 N6 N5 and
    ! N3 N4 N8 N7, k N1 N5 N7 N3 and N2 N6 N8 N4; twice their area vectors are (3rd - 1st) x (4th - 2nd)
    v =     dot_product ( ea(:,1), Cross3_V ( r(:,4), r(:,2) - r(:,3) ) + Cross3_V ( r(:,8) - r(:,5), r(:,6) - r(:,7) ) )
    v = v + dot_product ( ea(:,2), Cross3_V ( r(:,6), r(:,5) - r(:,2) ) + Cross3_V ( r(:,8) - r(:,3), r(:,7) - r(:,4) ) )
    v = v + dot_product ( ea(:,3), Cross3_V ( r(:,7), r(:,3) - r(:,5) ) + Cross3_V ( r(:,8) - r(:,2), r(:,4) - r(:,6) ) )
    v = v / 12d0
    vol = abs ( v )

    if( vol <= 0d0 ) then
      write(*,*) 'Negative volume'
      stop
    endif


    contains

      pure function Cross3_V ( a, b ) result ( c )
        implicit none
        real(R8), intent(in) :: a(3), b(3)
        real(R8)             :: c(3)
        c(1) = a(2) * b(3) - a(3) * b(2)
        c(2) = a(3) * b(1) - a(1) * b(3)
        c(3) = a(1) * b(2) - a(2) * b(1)
      end function Cross3_V

  end subroutine Compute_Metric_Tensor

  
  !> Wall distance of the cells. With yn_exact (MOSE_Lib_Wall_Distance, default .true.) the exact distance of MOSE_open 1.0.0:
  !> the minimum distance to the wall surface (bilinear faces), with the periodic images of the wall (Compute_Yn_Exact).
  !> Otherwise the distance to the nearest wall-face centre, without images (below).
  subroutine Compute_Yn ( blk, bc, nb, nbound )
    use MOSE_Mod_MPI, only: is_local_block
    use MOSE_Lib_KDTree, only: kdtree_t, kdtree_build, kdtree_free
    use MOSE_Lib_Wall_Distance, only: Compute_Yn_Exact, yn_exact

    implicit none
    integer, intent(in)                                  :: nb, nbound
    type(MOSE_block_type), dimension(nb), intent(inout)  :: blk
    type(MOSE_bc_type), dimension(nbound), intent(in)    :: bc
    ! Local
    real(kind=8), dimension(nbound) :: facex, facey, facez
    real(kind=8) :: x1, x2, x3, x4, y1, y2, y3, y4, z1, z2, z3, z4
    integer :: Fm, Bm, Im, Jm, Km, l, b, nwall
    integer :: i1, j1, k1, i2, j2, k2, i3, j3, k3, i4, j4, k4
    logical, dimension(nb) :: needs_yn
    type(kdtree_t) :: wall_tree

    ! Compile-time flag: when .true., every cell's tree-computed yn is checked
    ! against a brute-force scan after the main loop. Effectively doubles setup
    ! cost; intended for a one-time validation run. Set to .false. for production
    ! (dead-code elimination removes the check entirely).
    logical, parameter  :: DEBUG_KDTREE = .false.
    real(R8), parameter :: KDTREE_TOL   = 1.0e-10_R8

    if ( yn_exact ) then
      call Compute_Yn_Exact ( blk, bc, nb, nbound, delthe )
      return
    end if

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

        ! Boundary face nodes.
        x1 = blk(Bm) % node(i1,j1,k1) % c(1)
        x2 = blk(Bm) % node(i2,j2,k2) % c(1)
        x3 = blk(Bm) % node(i3,j3,k3) % c(1)
        x4 = blk(Bm) % node(i4,j4,k4) % c(1)

        y1 = blk(Bm) % node(i1,j1,k1) % c(2)
        y2 = blk(Bm) % node(i2,j2,k2) % c(2)
        y3 = blk(Bm) % node(i3,j3,k3) % c(2)
        y4 = blk(Bm) % node(i4,j4,k4) % c(2)

        z1 = blk(Bm) % node(i1,j1,k1) % c(3)
        z2 = blk(Bm) % node(i2,j2,k2) % c(3)
        z3 = blk(Bm) % node(i3,j3,k3) % c(3)
        z4 = blk(Bm) % node(i4,j4,k4) % c(3)
        
        ! Face center coordinates.
        facex(nwall) = 0.25d0*( x1 + x2 + x3 + x4 )
        facey(nwall) = 0.25d0*( y1 + y2 + y3 + y4 )
        facez(nwall) = 0.25d0*( z1 + z2 + z3 + z4 )
      
      endif
    
    end do

    ! After bc processing nwall is the viscous face counter.
    ! Decide which blocks need yn on this rank:
    !   - every locally-owned block (solver consumes yn on its own blocks), and
    !   - every remote block referenced as source (Bs) of a local type-1 connection BC,
    !     because Yn_Connection (below, in Setup_Metrics) reads blk(Bs)%yn interior to
    !     fill the ghost layer of the local destination block.
    needs_yn = .false.
    do b = 1, nb
      if (is_local_block(b)) needs_yn(b) = .true.
    end do
    do l = 1, nbound
      if (bc(l)%type == 1 .and. is_local_block(bc(l)%b)) then
        needs_yn(bc(l)%bs) = .true.
      end if
    end do

    ! Build a k-d tree of the wall-face centroids once; each per-cell query below
    ! is then O(log nwall) instead of O(nwall).
    call kdtree_build(wall_tree, facex, facey, facez, nwall)

    ! Compute distance in block b by querying the shared k-d tree.
    do b = 1, nb
      if (.not. needs_yn(b)) cycle
      call Wall_Distance_Blk ( blk(b), wall_tree )
    end do

    ! One-shot validation: compare tree-computed yn against brute-force on every
    ! cell of every computed block. Flip DEBUG_KDTREE = .true. to enable, rebuild,
    ! run once; if it prints "OK" below the kdtree path is trusted. Set back to
    ! .false. for production (compile-time constant -> dead-code elimination).
    if (DEBUG_KDTREE) then
      do b = 1, nb
        if (.not. needs_yn(b)) cycle
        call Validate_Tree_Yn ( blk(b), facex, facey, facez, nwall, b )
      end do
    end if

    call kdtree_free(wall_tree)

  contains

    subroutine Wall_Distance_Blk ( blk, tree )
      use MOSE_Lib_KDTree, only: kdtree_t, kdtree_nearest

      implicit none
      type(MOSE_block_type), intent(inout) :: blk
      type(kdtree_t),        intent(in)    :: tree
      ! Local
      integer :: i, j, k
      real(kind=8) :: center(3), dist

      !$omp parallel
      !$omp do collapse(3) private(i, j, k, center, dist)
      do k = 1, blk % dim(3)
      do j = 1, blk % dim(2)
      do i = 1, blk % dim(1)

        ! Cell center coordinates.
        center = 1d0/8d0 * ( blk % node(i  ,j  ,k  ) % c + blk % node(i  ,j-1,k  ) % c + &
                             blk % node(i  ,j-1,k-1) % c + blk % node(i  ,j  ,k-1) % c + &
                             blk % node(i-1,j  ,k  ) % c + blk % node(i-1,j-1,k  ) % c + &
                             blk % node(i-1,j-1,k-1) % c + blk % node(i-1,j  ,k-1) % c )

        ! Nearest wall-face centroid via k-d tree.
        call kdtree_nearest ( tree, center(1), center(2), center(3), dist )
        blk % yn (i,j,k) = dist

      enddo; enddo; enddo
      !$omp end parallel

    end subroutine Wall_Distance_Blk


    !> Brute-force check for the k-d tree result. For each cell in `blk`, recompute
    !> the nearest-wall distance against the full (fx,fy,fz,nwall) list and compare
    !> against the already-populated `blk%yn`. Reports max |tree - brute| and aborts
    !> if it exceeds KDTREE_TOL. Used only when DEBUG_KDTREE = .true.
    subroutine Validate_Tree_Yn ( blk, fx, fy, fz, nwall_, b_id )
      use MOSE_Mod_MPI, only: mpi_rank_

      implicit none
      type(MOSE_block_type), intent(in)          :: blk
      integer, intent(in)                        :: nwall_
      real(kind=8), intent(in), dimension(nwall_) :: fx, fy, fz
      integer, intent(in)                        :: b_id
      ! Local
      integer :: i, j, k, ll, i_bad, j_bad, k_bad
      real(kind=8) :: center(3), dbrute, dummy, err, max_err, tree_val

      max_err = 0d0
      i_bad = 0 ; j_bad = 0 ; k_bad = 0

      !$omp parallel
      !$omp do collapse(3) private(i, j, k, ll, center, dbrute, dummy, err, tree_val) &
      !$omp             reduction(max:max_err)
      do k = 1, blk % dim(3)
      do j = 1, blk % dim(2)
      do i = 1, blk % dim(1)

        center = 1d0/8d0 * ( blk % node(i  ,j  ,k  ) % c + blk % node(i  ,j-1,k  ) % c + &
                             blk % node(i  ,j-1,k-1) % c + blk % node(i  ,j  ,k-1) % c + &
                             blk % node(i-1,j  ,k  ) % c + blk % node(i-1,j-1,k  ) % c + &
                             blk % node(i-1,j-1,k-1) % c + blk % node(i-1,j  ,k-1) % c )

        dbrute = 1d8
        do ll = 1, nwall_
          dummy = sqrt( (center(1) - fx(ll))**2 + (center(2) - fy(ll))**2 + (center(3) - fz(ll))**2 )
          if (dummy < dbrute) dbrute = dummy
        enddo

        tree_val = blk % yn(i,j,k)
        err = abs(tree_val - dbrute)
        if (err > max_err) max_err = err

      enddo; enddo; enddo
      !$omp end parallel

      write(*,'(A,I0,A,I0,A,ES12.5)') &
        ' [KDTREE] rank ', mpi_rank_, '  block ', b_id, '  max |tree - brute| = ', max_err
      if (max_err > KDTREE_TOL) then
        write(*,'(A,ES12.5,A)') ' [KDTREE] ERROR: exceeds tolerance ', KDTREE_TOL, '. Aborting.'
        error stop 1
      end if

    end subroutine Validate_Tree_Yn

  end subroutine Compute_Yn
  

  subroutine Yn_Connection ( Im, Jm, Km, Fm, blkm, Is, Js, Ks, blks )

    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm, Is, Js, Ks
    type(MOSE_block_type), intent(inout) :: blks
    type(MOSE_block_type), intent(inout) :: blkm
    ! Local
    integer :: Ig, Jg, Kg

    ! Ghost cell coordinates
    Ig = Im - guide(Fm,1)
    Jg = Jm - guide(Fm,2)
    Kg = Km - guide(Fm,3)

    blkm % yn(Ig,Jg,Kg) = blks % yn(Is,Js,Ks)

  end subroutine Yn_Connection


  !> Ghost cells behind an extrapolated face (every type but connections and symmetry): the ghost nodes are extrapolated
  !> linearly, N(-g) = 2 N(-g+1) - N(-g+2), from the face and the first node line (MOSE_open cc4caf1, 8/10/2026): both
  !> ghost layers take the edge of the first cell across the face, no node past the first cell is read, and the first
  !> layer is centred at 2 x_f - x_1. The cubic rule of before, 3 N(-g+1) - 3 N(-g+2) + N(-g+3), made the first ghost cell
  !> e1 (2 - r) long (r the ratio of the second cell to the first), zero at r = 2. The 2-D axisymmetric wedge rotates the
  !> cell (exact); 1-D copies the cell. The checks of MOSE_open on these cells (sign and size, cc4caf1, b7da7a3, 1736750)
  !> only stop a run on a bad mesh and are not ported.
  subroutine BC_Extrapolate_Metrics( Im, Jm, Km, Fm, blk, Mg, dlg, volg )

    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm
    type(MOSE_block_type), intent(inout) :: blk
    type(MOSE_tensor_3D_type), intent(out)    :: Mg(2)
    type(MOSE_vector_3D_type), intent(out)    :: dlg(2)
    real(R8), intent(out)                :: volg(2)
    ! Local
    integer :: g
    type(MOSE_vector_3D_type), dimension(-gc:gc):: N1, N2, N3, N4, N5, N6, N7, N8

    select case (Fm)
      case(1)
        do g = 0, 1
          N1(g)%c = blk % node (Im+g-1,Jm-1,Km-1) % c
          N2(g)%c = blk % node (Im+g-1,Jm-1,Km  ) % c
          N3(g)%c = blk % node (Im+g-1,Jm  ,Km-1) % c
          N4(g)%c = blk % node (Im+g-1,Jm  ,Km  ) % c
        enddo
        do g = -1, -gc, -1
          N1(g)%c = 2d0*N1(g+1)%c - N1(g+2)%c
          N2(g)%c = 2d0*N2(g+1)%c - N2(g+2)%c
          N3(g)%c = 2d0*N3(g+1)%c - N3(g+2)%c
          N4(g)%c = 2d0*N4(g+1)%c - N4(g+2)%c
          call Compute_Metric_Tensor ( N1(g), N2(g), N3(g), N4(g), N1(g+1), N2(g+1), N3(g+1), N4(g+1), &
                                       blk % M(Im+g, Jm, Km), blk % dl(Im+g, Jm, Km), blk % vol(Im+g, Jm, Km))
          Mg(-g)   = blk % M(Im+g, Jm, Km)
          dlg(-g)  = blk % dl(Im+g, Jm, Km)
          volg(-g) = blk % vol(Im+g, Jm, Km)
        enddo
        
      case(2)
        do g = 0, -1, -1
          N5(g)%c = blk % node (Im+g,Jm-1,Km-1) % c
          N6(g)%c = blk % node (Im+g,Jm-1,Km  ) % c
          N7(g)%c = blk % node (Im+g,Jm  ,Km-1) % c
          N8(g)%c = blk % node (Im+g,Jm  ,Km  ) % c
        enddo
        do g = 1, gc
          N5(g)%c = 2d0*N5(g-1)%c - N5(g-2)%c
          N6(g)%c = 2d0*N6(g-1)%c - N6(g-2)%c
          N7(g)%c = 2d0*N7(g-1)%c - N7(g-2)%c
          N8(g)%c = 2d0*N8(g-1)%c - N8(g-2)%c
          call Compute_Metric_Tensor ( N5(g-1), N6(g-1), N7(g-1), N8(g-1), N5(g), N6(g), N7(g), N8(g), &
                                       blk % M(Im+g, Jm, Km), blk % dl(Im+g, Jm, Km), blk % vol(Im+g, Jm, Km))
          Mg(g)   = blk % M(Im+g, Jm, Km)
          dlg(g)  = blk % dl(Im+g, Jm, Km)
          volg(g) = blk % vol(Im+g, Jm, Km)
        enddo

      case(3)
        do g = 0, 1
          N1(g)%c = blk % node (Im-1,Jm+g-1,Km-1) % c
          N2(g)%c = blk % node (Im-1,Jm+g-1,Km  ) % c
          N5(g)%c = blk % node (Im  ,Jm+g-1,Km-1) % c
          N6(g)%c = blk % node (Im  ,Jm+g-1,Km  ) % c
        enddo
        do g = -1, -gc, -1
          N1(g)%c = 2d0*N1(g+1)%c - N1(g+2)%c
          N2(g)%c = 2d0*N2(g+1)%c - N2(g+2)%c
          N5(g)%c = 2d0*N5(g+1)%c - N5(g+2)%c
          N6(g)%c = 2d0*N6(g+1)%c - N6(g+2)%c
          call Compute_Metric_Tensor ( N1(g), N2(g), N1(g+1), N2(g+1), N5(g), N6(g), N5(g+1), N6(g+1), &
                                       blk % M(Im, Jm+g, Km), blk % dl(Im, Jm+g, Km), blk % vol(Im, Jm+g, Km))
          Mg(-g)   = blk % M(Im, Jm+g, Km)
          dlg(-g)  = blk % dl(Im, Jm+g, Km)
          volg(-g) = blk % vol(Im, Jm+g, Km)
        enddo

      case(4)
        do g = 0, -1, -1
          N3(g)%c = blk % node (Im-1,Jm+g,Km-1) % c
          N4(g)%c = blk % node (Im-1,Jm+g,Km  ) % c
          N7(g)%c = blk % node (Im  ,Jm+g,Km-1) % c
          N8(g)%c = blk % node (Im  ,Jm+g,Km  ) % c
        enddo
        do g = 1, gc
          N3(g)%c = 2d0*N3(g-1)%c - N3(g-2)%c
          N4(g)%c = 2d0*N4(g-1)%c - N4(g-2)%c
          N7(g)%c = 2d0*N7(g-1)%c - N7(g-2)%c
          N8(g)%c = 2d0*N8(g-1)%c - N8(g-2)%c
          call Compute_Metric_Tensor ( N3(g-1), N4(g-1), N3(g), N4(g), N7(g-1), N8(g-1), N7(g), N8(g), &
                                       blk % M(Im, Jm+g, Km), blk % dl(Im, Jm+g, Km), blk % vol(Im, Jm+g, Km))
          Mg(g)   = blk % M(Im, Jm+g, Km)
          dlg(g)  = blk % dl(Im, Jm+g, Km)
          volg(g) = blk % vol(Im, Jm+g, Km)
        enddo

      case(5)
        if ( ndir==1 ) then   ! 1D: the k ghost cells take the metrics of the boundary cell (MOSE_open)
          do g = 1, gc
            Mg(g)   = blk % M(Im, Jm, Km)
            dlg(g)  = blk % dl(Im, Jm, Km)
            volg(g) = blk % vol(Im, Jm, Km)
          enddo
        elseif ( ndir==2 .and. delthe==0d0 ) then
          do g = 0, 1
            N1(g)%c = blk % node (Im-1,Jm-1,Km+g-1) % c
            N3(g)%c = blk % node (Im-1,Jm  ,Km+g-1) % c
            N5(g)%c = blk % node (Im  ,Jm-1,Km+g-1) % c
            N7(g)%c = blk % node (Im  ,Jm  ,Km+g-1) % c
          enddo
          do g = -1, -gc, -1
            N1(g)%c = 2d0*N1(g+1)%c - N1(g+2)%c
            N3(g)%c = 2d0*N3(g+1)%c - N3(g+2)%c
            N5(g)%c = 2d0*N5(g+1)%c - N5(g+2)%c
            N7(g)%c = 2d0*N7(g+1)%c - N7(g+2)%c
            call Compute_Metric_Tensor ( N1(g), N1(g+1), N3(g), N3(g+1), N5(g), N5(g+1), N7(g), N7(g+1), &
                                         blk % M(Im, Jm, Km+g), blk % dl(Im, Jm, Km+g), blk % vol(Im, Jm, Km+g) )
            Mg(-g)   = blk % M(Im, Jm, Km+g)
            dlg(-g)  = blk % dl(Im, Jm, Km+g)
            volg(-g) = blk % vol(Im, Jm, Km+g)
          enddo
        elseif (ndir==2 .and. delthe/=0d0) then
          ! 2Dax: extrapolation with a rotation angle delthe (exact).
          do g = 0, 1
            N1(g)%c = blk % node (Im-1,Jm-1,Km+g-1) % c
            N3(g)%c = blk % node (Im-1,Jm  ,Km+g-1) % c
            N5(g)%c = blk % node (Im  ,Jm-1,Km+g-1) % c
            N7(g)%c = blk % node (Im  ,Jm  ,Km+g-1) % c
          enddo
          do g = -1, -gc, -1
            N1(g)%c(1) = N1(0) % c(1) 
            N1(g)%c(2) = N1(0) % c(2) / cos(delthe*0.5d0) * cos(delthe*(0.5d0-g))
            N1(g)%c(3) = N1(0) % c(3) / sin(delthe*0.5d0) * sin(delthe*(0.5d0-g))
            N3(g)%c(1) = N3(0) % c(1) 
            N3(g)%c(2) = N3(0) % c(2) / cos(delthe*0.5d0) * cos(delthe*(0.5d0-g))
            N3(g)%c(3) = N3(0) % c(3) / sin(delthe*0.5d0) * sin(delthe*(0.5d0-g))
            N5(g)%c(1) = N5(0) % c(1) 
            N5(g)%c(2) = N5(0) % c(2) / cos(delthe*0.5d0) * cos(delthe*(0.5d0-g))
            N5(g)%c(3) = N5(0) % c(3) / sin(delthe*0.5d0) * sin(delthe*(0.5d0-g))
            N7(g)%c(1) = N7(0) % c(1) 
            N7(g)%c(2) = N7(0) % c(2) / cos(delthe*0.5d0) * cos(delthe*(0.5d0-g))
            N7(g)%c(3) = N7(0) % c(3) / sin(delthe*0.5d0) * sin(delthe*(0.5d0-g))
            call Compute_Metric_Tensor ( N1(g), N1(g+1), N3(g), N3(g+1), N5(g), N5(g+1), N7(g), N7(g+1), &
                                         blk % M(Im, Jm, Km+g), blk % dl(Im, Jm, Km+g), blk % vol(Im, Jm, Km+g) )
            Mg(-g)   = blk % M(Im, Jm, Km+g)
            dlg(-g)  = blk % dl(Im, Jm, Km+g)
            volg(-g) = blk % vol(Im, Jm, Km+g)
          enddo         
        elseif (ndir==3) then
          do g = 0, 1
            N1(g)%c = blk % node (Im-1,Jm-1,Km+g-1) % c
            N3(g)%c = blk % node (Im-1,Jm  ,Km+g-1) % c
            N5(g)%c = blk % node (Im  ,Jm-1,Km+g-1) % c
            N7(g)%c = blk % node (Im  ,Jm  ,Km+g-1) % c
          enddo
          do g = -1, -gc, -1
            N1(g)%c = 2d0*N1(g+1)%c - N1(g+2)%c
            N3(g)%c = 2d0*N3(g+1)%c - N3(g+2)%c
            N5(g)%c = 2d0*N5(g+1)%c - N5(g+2)%c
            N7(g)%c = 2d0*N7(g+1)%c - N7(g+2)%c
            call Compute_Metric_Tensor ( N1(g), N1(g+1), N3(g), N3(g+1), N5(g), N5(g+1), N7(g), N7(g+1), &
                                         blk % M(Im, Jm, Km+g), blk % dl(Im, Jm, Km+g), blk % vol(Im, Jm, Km+g) )
            Mg(-g)   = blk % M(Im, Jm, Km+g)
            dlg(-g)  = blk % dl(Im, Jm, Km+g)
            volg(-g) = blk % vol(Im, Jm, Km+g)
          enddo
        endif

      case(6)
        if ( ndir==1 ) then   ! 1D: the k ghost cells take the metrics of the boundary cell (MOSE_open)
          do g = 1, gc
            Mg(g)   = blk % M(Im, Jm, Km)
            dlg(g)  = blk % dl(Im, Jm, Km)
            volg(g) = blk % vol(Im, Jm, Km)
          enddo
        elseif ( ndir==2 .and. delthe==0d0 ) then
          do g = 0, -1, -1
            N2(g)%c = blk % node (Im-1,Jm-1,Km+g) % c
            N4(g)%c = blk % node (Im-1,Jm  ,Km+g) % c
            N6(g)%c = blk % node (Im  ,Jm-1,Km+g) % c
            N8(g)%c = blk % node (Im  ,Jm  ,Km+g) % c
          enddo
          do g = 1, gc
            N2(g)%c = 2d0*N2(g-1)%c - N2(g-2)%c
            N4(g)%c = 2d0*N4(g-1)%c - N4(g-2)%c
            N6(g)%c = 2d0*N6(g-1)%c - N6(g-2)%c
            N8(g)%c = 2d0*N8(g-1)%c - N8(g-2)%c
            call Compute_Metric_Tensor ( N2(g-1), N2(g), N4(g-1), N4(g), N6(g-1), N6(g), N8(g-1), N8(g), &
                                         blk % M(Im, Jm, Km+g), blk % dl(Im, Jm, Km+g), blk % vol(Im, Jm, Km+g) )
            Mg(g)   = blk % M(Im, Jm, Km+g)
            dlg(g)  = blk % dl(Im, Jm, Km+g)
            volg(g) = blk % vol(Im, Jm, Km+g)
          enddo
        elseif (ndir==2 .and. delthe/=0d0) then
          ! 2Dax: extrapolation with a rotation angle delthe (exact).
          do g = 0, -1, -1
            N2(g)%c = blk % node (Im-1,Jm-1,Km+g) % c
            N4(g)%c = blk % node (Im-1,Jm  ,Km+g) % c
            N6(g)%c = blk % node (Im  ,Jm-1,Km+g) % c
            N8(g)%c = blk % node (Im  ,Jm  ,Km+g) % c
          enddo
          do g = 1, gc
            N2(g)%c(1) = N2(0) % c(1) 
            N2(g)%c(2) = N2(0) % c(2) / cos(delthe*0.5d0) * cos(delthe*(0.5d0+g))
            N2(g)%c(3) = N2(0) % c(3) / sin(delthe*0.5d0) * sin(delthe*(0.5d0+g))
            N4(g)%c(1) = N4(0) % c(1) 
            N4(g)%c(2) = N4(0) % c(2) / cos(delthe*0.5d0) * cos(delthe*(0.5d0+g))
            N4(g)%c(3) = N4(0) % c(3) / sin(delthe*0.5d0) * sin(delthe*(0.5d0+g))
            N6(g)%c(1) = N6(0) % c(1) 
            N6(g)%c(2) = N6(0) % c(2) / cos(delthe*0.5d0) * cos(delthe*(0.5d0+g))
            N6(g)%c(3) = N6(0) % c(3) / sin(delthe*0.5d0) * sin(delthe*(0.5d0+g))
            N8(g)%c(1) = N8(0) % c(1) 
            N8(g)%c(2) = N8(0) % c(2) / cos(delthe*0.5d0) * cos(delthe*(0.5d0+g))
            N8(g)%c(3) = N8(0) % c(3) / sin(delthe*0.5d0) * sin(delthe*(0.5d0+g))
            call Compute_Metric_Tensor ( N2(g-1), N2(g), N4(g-1), N4(g), N6(g-1), N6(g), N8(g-1), N8(g), &
                                         blk % M(Im, Jm, Km+g), blk % dl(Im, Jm, Km+g), blk % vol(Im, Jm, Km+g) )
            Mg(g)   = blk % M(Im, Jm, Km+g)
            dlg(g)  = blk % dl(Im, Jm, Km+g)
            volg(g) = blk % vol(Im, Jm, Km+g)
          enddo         
        elseif (ndir==3) then
          do g = 0, -1, -1
            N2(g)%c = blk % node (Im-1,Jm-1,Km+g) % c
            N4(g)%c = blk % node (Im-1,Jm  ,Km+g) % c
            N6(g)%c = blk % node (Im  ,Jm-1,Km+g) % c
            N8(g)%c = blk % node (Im  ,Jm  ,Km+g) % c
          enddo
          do g = 1, gc
            N2(g)%c = 2d0*N2(g-1)%c - N2(g-2)%c
            N4(g)%c = 2d0*N4(g-1)%c - N4(g-2)%c
            N6(g)%c = 2d0*N6(g-1)%c - N6(g-2)%c
            N8(g)%c = 2d0*N8(g-1)%c - N8(g-2)%c
            call Compute_Metric_Tensor ( N2(g-1), N2(g), N4(g-1), N4(g), N6(g-1), N6(g), N8(g-1), N8(g), &
                                         blk % M(Im, Jm, Km+g), blk % dl(Im, Jm, Km+g), blk % vol(Im, Jm, Km+g) )
            Mg(g)   = blk % M(Im, Jm, Km+g)
            dlg(g)  = blk % dl(Im, Jm, Km+g)
            volg(g) = blk % vol(Im, Jm, Km+g)
          enddo
        endif

      end select

  end subroutine BC_Extrapolate_Metrics


  subroutine BC_Symmetry_Metrics( Im, Jm, Km, Fm, blk, Mg, dlg, volg )

    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm
    type(MOSE_block_type), intent(inout) :: blk
    type(MOSE_tensor_3D_type), intent(out)    :: Mg(2)
    type(MOSE_vector_3D_type), intent(out)    :: dlg(2)
    real(R8), intent(out)                :: volg(2)
    ! Local
    integer :: g

    do g = 1, gc
      select case (Fm)
        case(1)
          blk % M(Im-g,Jm,Km)   = blk % M(Im+g-1,Jm,Km)
          blk % dl(Im-g,Jm,Km)  = blk % dl(Im+g-1,Jm,Km)
          blk % vol(Im-g,Jm,Km) = blk % vol(Im+g-1,Jm,Km)
          Mg(g)   = blk % M(Im-g,Jm,Km)
          dlg(g)  = blk % dl(Im-g,Jm,Km)
          volg(g) = blk % vol(Im-g,Jm,Km)
        case(2)
          blk % M(Im+g,Jm,Km)   = blk % M(Im-g+1,Jm,Km)
          blk % dl(Im+g,Jm,Km)  = blk % dl(Im-g+1,Jm,Km)
          blk % vol(Im+g,Jm,Km) = blk % vol(Im-g+1,Jm,Km)
          Mg(g)   = blk % M(Im+g,Jm,Km)
          dlg(g)  = blk % dl(Im+g,Jm,Km)
          volg(g) = blk % vol(Im+g,Jm,Km)
        case(3)
          blk % M(Im,Jm-g,Km)   = blk % M(Im,Jm+g-1,Km)
          blk % dl(Im,Jm-g,Km)  = blk % dl(Im,Jm+g-1,Km)
          blk % vol(Im,Jm-g,Km) = blk % vol(Im,Jm+g-1,Km)
          Mg(g)   = blk % M(Im,Jm-g,Km)
          dlg(g)  = blk % dl(Im,Jm-g,Km)
          volg(g) = blk % vol(Im,Jm-g,Km)
        case(4)
          blk % M(Im,Jm+g,Km)   = blk % M(Im,Jm-g+1,Km)
          blk % dl(Im,Jm+g,Km)  = blk % dl(Im,Jm-g+1,Km)
          blk % vol(Im,Jm+g,Km) = blk % vol(Im,Jm-g+1,Km)
          Mg(g)   = blk % M(Im,Jm+g,Km)
          dlg(g)  = blk % dl(Im,Jm+g,Km)
          volg(g) = blk % vol(Im,Jm+g,Km)
        case(5)
          blk % M(Im,Jm,Km-g)   = blk % M(Im,Jm,Km+g-1)
          blk % dl(Im,Jm,Km-g)  = blk % dl(Im,Jm,Km+g-1)
          blk % vol(Im,Jm,Km-g) = blk % vol(Im,Jm,Km+g-1)
          Mg(g)   = blk % M(Im,Jm,Km-g)
          dlg(g)  = blk % dl(Im,Jm,Km-g)
          volg(g) = blk % vol(Im,Jm,Km-g)
        case(6)
          blk % M(Im,Jm,Km+g)   = blk % M(Im,Jm,Km-g+1)
          blk % dl(Im,Jm,Km+g)  = blk % dl(Im,Jm,Km-g+1)
          blk % vol(Im,Jm,Km+g) = blk % vol(Im,Jm,Km-g+1)
          Mg(g)   = blk % M(Im,Jm,Km+g)
          dlg(g)  = blk % dl(Im,Jm,Km+g)
          volg(g) = blk % vol(Im,Jm,Km+g)
      end select
    enddo

  end subroutine BC_Symmetry_Metrics


  subroutine BC_Connect_Metrics ( Im, Jm, Km, Fm, blkm, Is, Js, Ks, Fs, blks, d11s, d12s, d21s, d22s, Mg, dlg, volg, periodic )

    implicit none
    integer, intent(in)               :: Im, Jm, Km, Fm, Is, Js, Ks, Fs, d11s, d12s, d21s, d22s
    type(MOSE_block_type), intent(in) :: blks
    type(MOSE_block_type), intent(inout) :: blkm
    type(MOSE_tensor_3D_type), intent(out)    :: Mg(2)
    type(MOSE_vector_3D_type), intent(out)    :: dlg(2)
    real(R8), intent(out)                :: volg(2)
    ! Local
    integer      :: g, Is1, Js1, Ks1
    integer      :: II, JJ, KK, III, JJJ, KKK      
    integer      :: guidem(6,3), guides(6,3), guidem2(6,3), guides2(6,3)
    type(MOSE_vector_3D_type), dimension(0:gc):: N1, N2, N3, N4, N5, N6, N7, N8
    type(MOSE_vector_3D_type) :: T   ! periodic connection (MOSE_open 201): own boundary node - donor's matching node
    logical, intent(in), optional :: periodic
    logical :: per_
    
    ! ---------------------------------------------------------------------------------------------
    ! Preliminary definitions
    guidem(1,1)=-2 ; guidem(1,2)= 0 ; guidem(1,3)= 0 ; guidem(2,1)=1 ; guidem(2,2)=0 ; guidem(2,3)=0
    guidem(3,1)= 0 ; guidem(3,2)=-2 ; guidem(3,3)= 0 ; guidem(4,1)=0 ; guidem(4,2)=1 ; guidem(4,3)=0
    guidem(5,1)= 0 ; guidem(5,2)=0  ; guidem(5,3)=-2 ; guidem(6,1)=0 ; guidem(6,2)=0 ; guidem(6,3)=1

    guidem2(1,1)=-3 ; guidem2(1,2)= 0 ; guidem2(1,3)= 0 ; guidem2(2,1)=2 ; guidem2(2,2)=0 ; guidem2(2,3)=0
    guidem2(3,1)= 0 ; guidem2(3,2)=-3 ; guidem2(3,3)= 0 ; guidem2(4,1)=0 ; guidem2(4,2)=2 ; guidem2(4,3)=0
    guidem2(5,1)= 0 ; guidem2(5,2)= 0 ; guidem2(5,3)=-3 ; guidem2(6,1)=0 ; guidem2(6,2)=0 ; guidem2(6,3)=2

    guides(1,1)= 0 ; guides(1,2)= 0 ; guides(1,3)= 0 ; guides(2,1)=-1 ; guides(2,2)= 0 ; guides(2,3)= 0
    guides(3,1)= 0 ; guides(3,2)= 0 ; guides(3,3)= 0 ; guides(4,1)= 0 ; guides(4,2)=-1 ; guides(4,3)= 0
    guides(5,1)= 0 ; guides(5,2)= 0 ; guides(5,3)= 0 ; guides(6,1)= 0 ; guides(6,2)= 0 ; guides(6,3)=-1

    guides2(1,1)= 1 ; guides2(1,2)= 0 ; guides2(1,3)= 0 ; guides2(2,1)=-2 ; guides2(2,2)= 0 ; guides2(2,3)= 0
    guides2(3,1)= 0 ; guides2(3,2)= 1 ; guides2(3,3)= 0 ; guides2(4,1)= 0 ; guides2(4,2)=-2 ; guides2(4,3)= 0
    guides2(5,1)= 0 ; guides2(5,2)= 0 ; guides2(5,3)= 1 ; guides2(6,1)= 0 ; guides2(6,2)= 0 ; guides2(6,3)=-2
    ! ---------------------------------------------------------------------------------------------

    select case (Fm)
      case(1)
        N1(0)%c = blkm%node(Im-1,Jm-1,Km-1) % c
        N2(0)%c = blkm%node(Im-1,Jm-1,Km  ) % c
        N3(0)%c = blkm%node(Im-1,Jm  ,Km-1) % c
        N4(0)%c = blkm%node(Im-1,Jm  ,Km  ) % c
      case(2)
        N5(0)%c = blkm%node(Im  ,Jm-1,Km-1) % c
        N6(0)%c = blkm%node(Im  ,Jm-1,Km  ) % c
        N7(0)%c = blkm%node(Im  ,Jm  ,Km-1) % c
        N8(0)%c = blkm%node(Im  ,Jm  ,Km  ) % c
      case(3)
        N1(0)%c = blkm%node(Im-1,Jm-1,Km-1) % c
        N2(0)%c = blkm%node(Im-1,Jm-1,Km  ) % c
        N5(0)%c = blkm%node(Im  ,Jm-1,Km-1) % c
        N6(0)%c = blkm%node(Im  ,Jm-1,Km  ) % c
      case(4)
        N3(0)%c = blkm%node(Im-1,Jm  ,Km-1) % c
        N4(0)%c = blkm%node(Im-1,Jm  ,Km  ) % c
        N7(0)%c = blkm%node(Im  ,Jm  ,Km-1) % c
        N8(0)%c = blkm%node(Im  ,Jm  ,Km  ) % c
      case(5)
        N1(0)%c = blkm%node(Im-1,Jm-1,Km-1) % c
        N3(0)%c = blkm%node(Im-1,Jm  ,Km-1) % c
        N5(0)%c = blkm%node(Im  ,Jm-1,Km-1) % c
        N7(0)%c = blkm%node(Im  ,Jm  ,Km-1) % c
      case(6)
        N2(0)%c = blkm%node(Im-1,Jm-1,Km  ) % c
        N4(0)%c = blkm%node(Im-1,Jm  ,Km  ) % c
        N6(0)%c = blkm%node(Im  ,Jm-1,Km  ) % c
        N8(0)%c = blkm%node(Im  ,Jm  ,Km  ) % c
    end select

    ! MOSE_open BC_Connect_Metrics (periodic = type 201): the ghost nodes are the donor nodes translated by one period,
    ! T = the own boundary node minus the donor node that matches it; T = 0 for a plain connection (x + 0 exact).
    per_ = .false.; if (present(periodic)) per_ = periodic
    T%c = 0._R8
    if (per_) then
      Is1 = Is + gc*guides(Fs,1) - guides2(Fs,1)
      Js1 = Js + gc*guides(Fs,2) - guides2(Fs,2)
      Ks1 = Ks + gc*guides(Fs,3) - guides2(Fs,3)
      select case(Fs)
        case(1:2)
          II=Is1
          JJ=(2*Js1+d11s+d21s)/2
          KK=(2*Ks1+d12s+d22s)/2
        case(3:4)
          II=(2*Is1+d11s+d21s)/2
          JJ=Js1
          KK=(2*Ks1+d12s+d22s)/2
        case(5:6)
          II=(2*Is1+d11s+d21s)/2
          JJ=(2*Js1+d12s+d22s)/2
          KK=Ks1
      end select
      select case(Fm)
        case(1) ; T%c = N4(0)%c - blks%node(II,JJ,KK)%c
        case(2) ; T%c = N8(0)%c - blks%node(II,JJ,KK)%c
        case(3) ; T%c = N6(0)%c - blks%node(II,JJ,KK)%c
        case(4) ; T%c = N8(0)%c - blks%node(II,JJ,KK)%c
        case(5) ; T%c = N7(0)%c - blks%node(II,JJ,KK)%c
        case(6) ; T%c = N8(0)%c - blks%node(II,JJ,KK)%c
      end select
    end if

    do g = 1, gc

      ! connected cell node index
      Is1 = Is + (gc-g)*guides(Fs,1)+(g-1)*guides2(Fs,1)
      Js1 = Js + (gc-g)*guides(Fs,2)+(g-1)*guides2(Fs,2)
      Ks1 = Ks + (gc-g)*guides(Fs,3)+(g-1)*guides2(Fs,3)

      ! compute the indexes in the connected block corresponding to the ghost nodes to update in the local block 
      select case(Fs)
        case(1:2) ! i-faces
          II=Is1
          JJ=(2*Js1+d11s+d21s)/2
          KK=(2*Ks1+d12s+d22s)/2
        case(3:4) ! j-faces
          II=(2*Is1+d11s+d21s)/2
          JJ=Js1
          KK=(2*Ks1+d12s+d22s)/2
        case(5:6) ! k-faces
          II=(2*Is1+d11s+d21s)/2
          JJ=(2*Js1+d12s+d22s)/2
          KK=Ks1
      end select
      if (Fm == 1) then
          N4(g)%c = blks%node(ii,jj,kk)%c + T%c
      elseif (Fm == 2) then
          N8(g)%c = blks%node(ii,jj,kk)%c + T%c
      elseif (Fm == 3) then
          N6(g)%c = blks%node(ii,jj,kk)%c + T%c
      elseif (Fm == 4) then
          N8(g)%c = blks%node(ii,jj,kk)%c + T%c
      elseif (Fm == 5) then
          N7(g)%c = blks%node(ii,jj,kk)%c + T%c
      elseif (Fm == 6) then
          N8(g)%c = blks%node(ii,jj,kk)%c + T%c
      endif

      ! update the remaining 3 indexes (only necessary in the corners, but for good measure)
      ! node i1-1,i2 update
      select case(Fs)
        case(1:2)
          III=II
          JJJ=JJ-d11s
          KKK=KK-d12s
        case(3:4)
          III=II-d11s
          JJJ=JJ
          KKK=KK-d12s
        case(5:6)
          III=II-d11s
          JJJ=JJ-d12s
          KKK=KK
      end select
      if (Fm == 1) then
        N2(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 2) then
        N6(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 3) then
        N2(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 4) then
        N4(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 5) then
        N3(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 6) then
        N4(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      endif

      ! node i1,i2-1 update
      select case(Fs)
        case(1:2)
          III=II
          JJJ=JJ-d21s
          KKK=KK-d22s
        case(3:4)
          III=II-d21s
          JJJ=JJ
          KKK=KK-d22s
        case(5:6)
          III=II-d21s
          JJJ=JJ-d22s
          KKK=KK
      end select
      if (Fm == 1) then
        N3(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 2) then
        N7(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 3) then
        N5(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 4) then
        N7(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 5) then
        N5(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 6) then
        N6(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      endif

      ! node i1-1,i2-1 update
      select case(Fs)
        case(1:2)
          III=II
          JJJ=JJ-d11s-d21s
          KKK=KK-d12s-d22s
        case(3:4)
          III=II-d11s-d21s
          JJJ=JJ
          KKK=KK-d12s-d22s
        case(5:6)
          III=II-d11s-d21s
          JJJ=JJ-d12s-d22s
          KKK=KK
      end select
      if (Fm == 1) then
        N1(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 2) then
        N5(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 3) then
        N1(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 4) then
        N3(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 5) then
        N1(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      elseif (Fm == 6) then
        N2(g)%c = blks%node(iii,jjj,kkk)%c + T%c
      endif

      ! compute metric variables
      select case(Fm)
        case(1)
          call Compute_Metric_Tensor ( N1(g), N2(g), N3(g), N4(g), N1(g-1), N2(g-1), N3(g-1), N4(g-1), &
                                       blkm%M(Im-g, Jm, Km), blkm%dl(Im-g, Jm, Km), blkm%vol(Im-g, Jm, Km))
          Mg(g)   = blkm % M(Im-g, Jm, Km)
          dlg(g)  = blkm % dl(Im-g, Jm, Km)
          volg(g) = blkm % vol(Im-g, Jm, Km)
        case(2)
          call Compute_Metric_Tensor ( N5(g-1), N6(g-1), N7(g-1), N8(g-1), N5(g), N6(g), N7(g), N8(g), &
                                       blkm%M(Im+g, Jm, Km), blkm%dl(Im+g, Jm, Km), blkm%vol(Im+g, Jm, Km))
          Mg(g)   = blkm % M(Im+g, Jm, Km)
          dlg(g)  = blkm % dl(Im+g, Jm, Km)
          volg(g) = blkm % vol(Im+g, Jm, Km)
        case(3)
          call Compute_Metric_Tensor ( N1(g), N2(g), N1(g-1), N2(g-1), N5(g), N6(g), N5(g-1), N6(g-1), &
                                       blkm%M(Im, Jm-g, Km), blkm%dl(Im, Jm-g, Km), blkm%vol(Im, Jm-g, Km))
          Mg(g)   = blkm % M(Im, Jm-g, Km)
          dlg(g)  = blkm % dl(Im, Jm-g, Km)
          volg(g) = blkm % vol(Im, Jm-g, Km)
        case(4)
          call Compute_Metric_Tensor ( N3(g-1), N4(g-1), N3(g), N4(g), N7(g-1), N8(g-1), N7(g), N8(g), &
                                       blkm%M(Im, Jm+g, Km), blkm%dl(Im, Jm+g, Km), blkm%vol(Im, Jm+g, Km))
          Mg(g)   = blkm % M(Im, Jm+g, Km)
          dlg(g)  = blkm % dl(Im, Jm+g, Km)
          volg(g) = blkm % vol(Im, Jm+g, Km)
        case(5)
          call Compute_Metric_Tensor ( N1(g), N1(g-1), N3(g), N3(g-1), N5(g), N5(g-1), N7(g), N7(g-1), &
                                       blkm%M(Im, Jm, Km-g), blkm%dl(Im, Jm, Km-g), blkm%vol(Im, Jm, Km-g))
          Mg(g)   = blkm % M(Im, Jm, Km-g)
          dlg(g)  = blkm % dl(Im, Jm, Km-g)
          volg(g) = blkm % vol(Im, Jm, Km-g)
        case(6)
          call Compute_Metric_Tensor ( N2(g-1), N2(g), N4(g-1), N4(g), N6(g-1), N6(g), N8(g-1), N8(g), &
                                       blkm%M(Im, Jm, Km+g), blkm%dl(Im, Jm, Km+g), blkm%vol(Im, Jm, Km+g))
          Mg(g)   = blkm % M(Im, Jm, Km+g)
          dlg(g)  = blkm % dl(Im, Jm, Km+g)
          volg(g) = blkm % vol(Im, Jm, Km+g)
        end select

    enddo ! End loop over ghost cell           

  end subroutine BC_Connect_Metrics

end module MOSE_Lib_Metrics

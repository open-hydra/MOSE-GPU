!> @brief The rotation/curvature correction of SA-RC (Spalart & Shur 1997; Shur et al. 2000) and SST-RC (Smirnov & Menter
!> 2009) on the device, as MOSE_open 1.0.0 Lib_SpalartShur (f6c0827, bb55bc3): the factor 2 r*/(1 + r*) of fr1, r* = S/Omega,
!> and the numerator of r~, 2 W_ik S_jk DS_ij/Dt, shared by the two models (fr1, with its constants and the denominator of
!> r~, is computed in each source). DS_ij/Dt is the steady convective part u.grad(S_ij) plus, in a rotating frame, the
!> frame-rotation term (eps_imn S_jn + eps_jmn S_in) Omega_m of NASA TMR; W_ik and Omega use the absolute vorticity.
!>
!> Device layout, on the flat rows of P_flat (WR below): gv_f(row, a + 3*(c-1)) = dU_a/dx_c, the cell-centred velocity
!> gradient of Compute_Velocity_Gradient on the interior cells and on the first ghost layer of the six faces: the value of
!> the adjacent interior cell, except behind the faces between blocks and of the periodic pairs (101/201: the gradient of
!> the source cell, from another rank by message) and of rotational periodicity with a sector angle (200: the image cell
!> turned as the velocity), as MOSE_open 1.0.0 Ghost_Velocity_Gradient (864d2a9); rc1_f = 2 r*/(1 + r*) and rc2_f = 2 W_ik S_jk DS_ij/Dt on the interior rows. Allocated at the first call:
!> only the -RC models use them.
module MOSE_Lib_SpalartShur
  use iso_fortran_env, only: R8 => real64
  implicit none
  private
  public :: RC_Prepare, gv_f, rc1_f, rc2_f

  real(R8), allocatable, save :: gv_f(:,:), rc1_f(:), rc2_f(:)

#  define WR(i,j,k) ( boff + ((i)+gc-1) + ((j)+gc-1)*pi + ((k)+gc-1)*pi*pj + 1 )

contains


  !> MOSE_open Compute_Velocity_Gradient and Compute_RC_Terms on every local block, before the -RC sources.
  subroutine RC_Prepare ( domain )
    use MOSE_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    use MOSE_Global_m, only: ROTATING_FRAME
    use MOSE_Lib_RotatingFrame, only: obj_rot
    use MOSE_Field_m, only: ncell_total
    use MOSE_Lib_Stencil_Metrics, only: stencil_vmet, stm

    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: b

    if ( .not. allocated(gv_f) ) then
      allocate ( gv_f(ncell_total, 9), rc1_f(ncell_total), rc2_f(ncell_total) )
      gv_f = 0d0; rc1_f = 0d0; rc2_f = 0d0
      !$acc enter data copyin(gv_f, rc1_f, rc2_f)
    end if
    ! diffusive-metric = stencil (MOSE_open Source_Metrics): the velocity gradient with Ms, the strain-rate gradient with Msa
    do b = 1, domain % nb
      if ( .not. is_local_block(b) ) cycle
      if ( stencil_vmet == 2 ) then
        call Velocity_Gradient_Blk ( b, stm(b) % ms, domain % blk(b) % dim )
      else
        call Velocity_Gradient_Blk ( b, domain % blk(b) % m_f, domain % blk(b) % dim )
      end if
    end do
    call Ghost_Velocity_Gradient ( domain )
    do b = 1, domain % nb
      if ( .not. is_local_block(b) ) cycle
      if ( stencil_vmet == 2 ) then
        call RC_Terms_Blk ( b, stm(b) % msa, ROTATING_FRAME, obj_rot % Omega_vec, domain % blk(b) % dim )
      else
        call RC_Terms_Blk ( b, domain % blk(b) % m_f, ROTATING_FRAME, obj_rot % Omega_vec, domain % blk(b) % dim )
      end if
    end do

  end subroutine RC_Prepare


  !> Compute_Velocity_Gradient on one block: dU/dx = matmul(central differences + 1d-40, M) on the interior cells, then the
  !> ghost layer of each face from the adjacent interior cell (the other two indices on the interior range, as MOSE_open).
  subroutine Velocity_Gradient_Blk ( b, Metric, n )
    use MOSE_Global_m, only: gc, nu
    use MOSE_Field_m, only: P_flat, field_block_index_params

    implicit none
    integer, intent(in) :: b, n(3)
    real(R8), dimension(3, 3, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Metric
    ! Local
    integer  :: boff, pi, pj, i, j, k, a, c, s, n1, n2, n3
    real(R8) :: vd(3,3)

    call field_block_index_params(b, boff, pi, pj)
    n1 = n(1); n2 = n(2); n3 = n(3)
    !$acc data copyin(Metric)
    !$acc parallel loop collapse(3) gang vector present(P_flat, gv_f, Metric) private(vd)
    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
      do a = 1, 3
        vd(a,1) = ( P_flat(WR(i+1,j,k), nu-1+a) - P_flat(WR(i-1,j,k), nu-1+a) )/2d0
        vd(a,2) = ( P_flat(WR(i,j+1,k), nu-1+a) - P_flat(WR(i,j-1,k), nu-1+a) )/2d0
        vd(a,3) = ( P_flat(WR(i,j,k+1), nu-1+a) - P_flat(WR(i,j,k-1), nu-1+a) )/2d0
      end do
      do c = 1, 3
      do a = 1, 3
        gv_f(WR(i,j,k), a+3*(c-1)) = ( vd(a,1) + 1d-40 )*Metric(1,c,i,j,k) + ( vd(a,2) + 1d-40 )*Metric(2,c,i,j,k) &
                                   + ( vd(a,3) + 1d-40 )*Metric(3,c,i,j,k)
      end do
      end do
    end do
    end do
    end do
    ! i faces
    !$acc parallel loop collapse(2) gang vector present(gv_f)
    do k = 1, n3
    do j = 1, n2
      do s = 1, 9
        gv_f(WR(0,j,k), s)    = gv_f(WR(1,j,k), s)
        gv_f(WR(n1+1,j,k), s) = gv_f(WR(n1,j,k), s)
      end do
    end do
    end do
    ! j faces
    !$acc parallel loop collapse(2) gang vector present(gv_f)
    do k = 1, n3
    do i = 1, n1
      do s = 1, 9
        gv_f(WR(i,0,k), s)    = gv_f(WR(i,1,k), s)
        gv_f(WR(i,n2+1,k), s) = gv_f(WR(i,n2,k), s)
      end do
    end do
    end do
    ! k faces
    !$acc parallel loop collapse(2) gang vector present(gv_f)
    do j = 1, n2
    do i = 1, n1
      do s = 1, 9
        gv_f(WR(i,j,0), s)    = gv_f(WR(i,j,1), s)
        gv_f(WR(i,j,n3+1), s) = gv_f(WR(i,j,n3), s)
      end do
    end do
    end do
    !$acc end data

  end subroutine Velocity_Gradient_Blk


  !> MOSE_open 1.0.0 Ghost_Velocity_Gradient (864d2a9): the first ghost layer of the velocity gradient behind the faces
  !> between blocks and of the periodic pairs (type 1 = 101/201) takes the gradient of the source cell of the record, as
  !> the connection fills the velocity, from another rank by exchange_velocity_gradient; behind a face of rotational
  !> periodicity (type 2 = 200) with a sector angle, the gradient of the image cell of Ghost_Axysimmetry turned about x as
  !> the velocity is, R G R^T. Behind the other faces, and behind 200 with a zero sector angle, the copy of the cell of
  !> Velocity_Gradient_Blk stays. The gradient is a tensor in Cartesian components: it is copied whatever the orientation
  !> of the two blocks. Every write is a ghost row and every read an interior row, so the records need no order.
  subroutine Ghost_Velocity_Gradient ( domain )
    use MOSE_Types_m
    use MOSE_Global_m, only: ndir
    use MOSE_Lib_Metrics, only: delthe
    use MOSE_Mod_MPI, only: is_local_block
    use MOSE_Mod_GhostExchange, only: exchange_velocity_gradient
    use MOSE_Field_m, only: ncell_total, field_block_index_params

    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer  :: p, b, boff_m, pi_m, pj_m, boff_s, pi_s, pj_s
    real(R8) :: cs, sn

    ! 101/201 with both blocks on the rank: per ordered block pair, the tables of Ghost_Connection_pair
    do p = 1, domain % n_conn_pair
      call field_block_index_params ( domain % conn_pair_bm(p), boff_m, pi_m, pj_m )
      call field_block_index_params ( domain % conn_pair_bs(p), boff_s, pi_s, pj_s )
      call Gv_Connection_Pair ( gv_f, ncell_total, boff_m, pi_m, pj_m, boff_s, pi_s, pj_s, domain % n_conn, &
                                domain % conn_im, domain % conn_jm, domain % conn_km, domain % conn_fm, &
                                domain % conn_is, domain % conn_js, domain % conn_ks, &
                                domain % conn_pair_lo(p), domain % conn_pair_hi(p) )
    end do

    ! 200 with a sector angle (a wedge or a sector turned about x)
    if ( .not. ( delthe >= 0d0 .and. delthe <= 0d0 ) ) then
      cs = cos(delthe); sn = sin(delthe)
      do b = 1, domain % nb
        if ( .not. is_local_block(b) ) cycle
        if ( domain % bc_blk_hi(b) < domain % bc_blk_lo(b) ) cycle
        call field_block_index_params ( b, boff_m, pi_m, pj_m )
        call Gv_Rotational_Blk ( gv_f, ncell_total, boff_m, pi_m, pj_m, domain % blk(b) % dim(3), &
                                 domain % bc_bi, domain % bc_bj, domain % bc_bk, domain % bc_bf, domain % bc_typ, &
                                 domain % nbound, domain % bc_blk_lo(b), domain % bc_blk_hi(b), ndir, cs, sn )
      end do
    end if

    ! 101/201 from another rank
    call exchange_velocity_gradient ( gv_f, ncell_total )

  end subroutine Ghost_Velocity_Gradient


  !> Ghost_Velocity_Gradient, one ordered block pair (Bm receives, Bs gives): the ghost behind the receiver face cell takes
  !> the 9 components of the donor face cell.
  subroutine Gv_Connection_Pair ( gv, ncw, boff_m, pi_m, pj_m, boff_s, pi_s, pj_s, nconn, c_im, c_jm, c_km, c_fm, &
                                  c_is, c_js, c_ks, lo, hi )
    use MOSE_Global_m, only: gc
    use MOSE_Parameters_m, only: guide

    implicit none
    integer,  intent(in)    :: ncw, boff_m, pi_m, pj_m, boff_s, pi_s, pj_s, nconn, lo, hi
    real(R8), intent(inout) :: gv(ncw, 9)
    integer,  intent(in)    :: c_im(nconn), c_jm(nconn), c_km(nconn), c_fm(nconn), c_is(nconn), c_js(nconn), c_ks(nconn)
    ! Local
    integer :: c, s, Fm, rm, rs

    if ( hi < lo ) return
    !$acc parallel loop gang vector collapse(2) present(gv, c_im, c_jm, c_km, c_fm, c_is, c_js, c_ks) private(Fm, rm, rs)
    do c = lo, hi
    do s = 1, 9
      Fm = c_fm(c)
      rm = boff_m + (c_im(c)-guide(Fm,1)+gc-1) + (c_jm(c)-guide(Fm,2)+gc-1)*pi_m &
                  + (c_km(c)-guide(Fm,3)+gc-1)*pi_m*pj_m + 1
      rs = boff_s + (c_is(c)+gc-1) + (c_js(c)+gc-1)*pi_s + (c_ks(c)+gc-1)*pi_s*pj_s + 1
      gv(rm, s) = gv(rs, s)
    end do
    end do

  end subroutine Gv_Connection_Pair


  !> Ghost_Velocity_Gradient, the 200 records of one block: the image of Ghost_Axysimmetry (the cell itself on a wedge,
  !> the cell next to the opposite k face of a sector), turned about x by -guide(f,3) delthe:
  !> v' = cos v + g3 sin w, w' = -g3 sin v + cos w, so G' = R G R^T.
  subroutine Gv_Rotational_Blk ( gv, ncw, boff, pi, pj, n3, bc_bi, bc_bj, bc_bk, bc_bf, bc_typ, nbnd, lo, hi, ndir_l, &
                                 cs, sn )
    use MOSE_Global_m, only: gc
    use MOSE_Parameters_m, only: guide

    implicit none
    integer,  intent(in)    :: ncw, boff, pi, pj, n3, nbnd, lo, hi, ndir_l
    real(R8), intent(inout) :: gv(ncw, 9)
    integer,  intent(in)    :: bc_bi(nbnd), bc_bj(nbnd), bc_bk(nbnd), bc_bf(nbnd), bc_typ(nbnd)
    real(R8), intent(in)    :: cs, sn
    ! Local
    integer  :: e, a, c, m, Im, Jm, Km, Ks, Fm, rg, rs
    real(R8) :: g3, G(3,3), Rot(3,3), RGm(3,3), v

    !$acc parallel loop gang vector present(gv, bc_bi, bc_bj, bc_bk, bc_bf, bc_typ) &
    !$acc&  private(a, c, m, Im, Jm, Km, Ks, Fm, rg, rs, g3, G, Rot, RGm, v)
    do e = lo, hi
      if ( bc_typ(e) == 2 ) then
        Im = bc_bi(e); Jm = bc_bj(e); Km = bc_bk(e); Fm = bc_bf(e)
        g3 = real(guide(Fm,3), R8)
        Ks = Km
        if ( ndir_l == 3 ) Ks = n3 - Km + 1
        rg = WR(Im-guide(Fm,1), Jm-guide(Fm,2), Km-guide(Fm,3))
        rs = WR(Im, Jm, Ks)
        do c = 1, 3
        do a = 1, 3
          G(a,c) = gv(rs, a+3*(c-1))
          Rot(a,c) = 0d0
        end do
        end do
        Rot(1,1) = 1d0
        Rot(2,2) = cs;     Rot(2,3) = g3*sn
        Rot(3,2) = -g3*sn; Rot(3,3) = cs
        do c = 1, 3
        do a = 1, 3
          v = 0d0
          do m = 1, 3
            v = v + Rot(a,m)*G(m,c)
          end do
          RGm(a,c) = v
        end do
        end do
        do c = 1, 3
        do a = 1, 3
          v = 0d0
          do m = 1, 3
            v = v + RGm(a,m)*Rot(c,m)
          end do
          gv(rg, a+3*(c-1)) = v
        end do
        end do
      end if
    end do

  end subroutine Gv_Rotational_Blk


  !> Compute_RC_Terms on one block: the strain gradient by central differences of the strain tensors of the neighbours,
  !> to the physical frame component by component; 2 r*/(1 + r*) = 2 S/(S + Omega) (Omega = |absolute vorticity|) and
  !> 2 W_ik S_jk DS_ij/Dt, the numerator of r~ (its denominator differs between SA and SST). Where S + Omega <= 1d-30 the
  !> factor is 1 and the numerator 0, as MOSE_open 1.0.0 Compute_RC_Terms.
  subroutine RC_Terms_Blk ( b, Metric, rotating_frame, omega_vec, n )
    use MOSE_Global_m, only: gc, nu, nv, nw
    use MOSE_Field_m, only: P_flat, field_block_index_params
    use MOSE_Mod_Fluid, only: Strain_Tensor, Vorticity_Vector, Vorticity_Tensor

    implicit none
    integer, intent(in) :: b, n(3)
    real(R8), dimension(3, 3, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Metric
    logical, intent(in) :: rotating_frame
    real(R8), intent(in) :: omega_vec(3)
    ! Local
    integer  :: boff, pi, pj, i, j, k, a, c, d, ii, jj, kk, rp, rm
    real(R8) :: Gp(3,3), Gm(3,3), Sp(3,3), Sm(3,3), sg(3,3,3), sgm(3,3,3), Sij(3,3), Wij(3,3), st(3,3), omega(3), cf(3,3)
    real(R8) :: S, O, rtilde, ov1_, ov2_, ov3_

    call field_block_index_params(b, boff, pi, pj)
    ov1_ = omega_vec(1); ov2_ = omega_vec(2); ov3_ = omega_vec(3)
    !$acc data copyin(Metric)
    !$acc parallel loop collapse(3) gang vector present(P_flat, gv_f, rc1_f, rc2_f, Metric) &
    !$acc&  private(Gp, Gm, Sp, Sm, sg, sgm, Sij, Wij, st, omega, cf)
    do k = 1, n(3)
    do j = 1, n(2)
    do i = 1, n(1)

      ! Finite difference strain rate tensor
      do d = 1, 3
        if ( d == 1 ) then
          rp = WR(i+1,j,k); rm = WR(i-1,j,k)
        else if ( d == 2 ) then
          rp = WR(i,j+1,k); rm = WR(i,j-1,k)
        else
          rp = WR(i,j,k+1); rm = WR(i,j,k-1)
        end if
        do c = 1, 3
        do a = 1, 3
          Gp(a,c) = gv_f(rp, a+3*(c-1))
          Gm(a,c) = gv_f(rm, a+3*(c-1))
        end do
        end do
        Sp = Strain_Tensor ( Gp )
        Sm = Strain_Tensor ( Gm )
        do jj = 1, 3
        do ii = 1, 3
          sg(ii,jj,d) = ( Sp(ii,jj) - Sm(ii,jj) )*0.5d0
        end do
        end do
      end do

      ! Transformation component by component: sgm(ii,jj,:) = matmul(sg(ii,jj,:), M)
      do jj = 1, 3
      do ii = 1, 3
        do c = 1, 3
          sgm(ii,jj,c) = sg(ii,jj,1)*Metric(1,c,i,j,k) + sg(ii,jj,2)*Metric(2,c,i,j,k) + sg(ii,jj,3)*Metric(3,c,i,j,k)
        end do
      end do
      end do

      do c = 1, 3
      do a = 1, 3
        Gp(a,c) = gv_f(WR(i,j,k), a+3*(c-1))
      end do
      end do
      Sij = Strain_Tensor ( Gp )
      omega = Vorticity_Vector ( Gp )
      ! the absolute vorticity in a rotating frame: omega_abs = omega_rel + 2*Omega_frame
      if ( rotating_frame ) then
        omega(1) = omega(1) + 2.0d0 * ov1_
        omega(2) = omega(2) + 2.0d0 * ov2_
        omega(3) = omega(3) + 2.0d0 * ov3_
      end if
      Wij = Vorticity_Tensor ( omega )
      S = sqrt ( 2d0*sum (Sij**2) )
      O = sqrt ( sum(omega**2) )
      ! the factor 2 r*/(1 + r*) of fr1 as 2 S/(S + O): where the vorticity vanishes it takes its limit 2; where strain and
      ! vorticity are both below 1d-30 1/s r* is not defined and the factor is 1 (simple shear), with r~ = 0 below
      if ( S + O > 1d-30 ) then
        rc1_f(WR(i,j,k)) = 2d0*S/(S + O)
      else
        rc1_f(WR(i,j,k)) = 1d0
      end if

      ! Material derivative of the strain rate tensor, the time term neglected
      do jj = 1, 3
      do ii = 1, 3
        st(ii,jj) = P_flat(WR(i,j,k), nu)*sgm(ii,jj,1) + P_flat(WR(i,j,k), nv)*sgm(ii,jj,2) &
                  + P_flat(WR(i,j,k), nw)*sgm(ii,jj,3)
      end do
      end do
      ! in a rotating frame also (eps_imn S_jn + eps_jmn S_in) Omega_m (NASA TMR SA-RC, SST-RC): with cf(:,jj) the cross
      ! product of Omega and row jj of S, the term (ii,jj) is cf(ii,jj) + cf(jj,ii)
      if ( rotating_frame ) then
        do jj = 1, 3
          cf(1,jj) = ov2_*Sij(jj,3) - ov3_*Sij(jj,2)
          cf(2,jj) = ov3_*Sij(jj,1) - ov1_*Sij(jj,3)
          cf(3,jj) = ov1_*Sij(jj,2) - ov2_*Sij(jj,1)
        end do
        do jj = 1, 3
        do ii = 1, 3
          st(ii,jj) = st(ii,jj) + cf(ii,jj) + cf(jj,ii)
        end do
        end do
      end if
      rtilde = 0d0
      do ii = 1, 3
      do jj = 1, 3
      do kk = 1, 3
        rtilde = rtilde + Wij(ii,kk)*Sij(jj,kk)*st(ii,jj)
      end do
      end do
      end do
      if ( S + O <= 1d-30 ) rtilde = 0d0
      rc2_f(WR(i,j,k)) = 2d0*rtilde   ! the denominator of r~ is in each source

    end do
    end do
    end do
    !$acc end data

  end subroutine RC_Terms_Blk

end module MOSE_Lib_SpalartShur

!> @brief Module for Kappa-Omega SST (2003) model. see https://turbmodels.larc.nasa.gov/sst.html.
module MOSE_Mod_SST
  use MOSE_Lib_Multirate_Base, only: mr_q   ! expl-async: the stage queue of the block kernels
  implicit none
  real(kind=8), parameter, public :: &
  sigma_k1 = 0.85d0, &
  sigma_k2 = 1.0d0, &
  sigma_w1 = 0.5d0, &
  sigma_w2 = 0.856d0, &
  beta_1 = 0.075d0, &
  beta_2 = 0.0828d0, &
  beta_star = 0.09d0, &
  karman = 0.41d0, &
  alpha_1 = 0.31d0, &
  gamma_1 = 5d0/9d0, &
  gamma_2 = 0.44d0, &
  cr1 = 1.d0, &
  cr2 = 2.d0, &
  cr3 = 1.d0

! The device SST source (SST_Blk) reads state from the
! var-LAST flat SoA w on the GPU device path (_OPENACC), else var-first Prim(=P). It reads NEIGHBOUR
! cells (i+-1,j+-1,k+-1) for the velocity + k/omega gradients -> at the inter-rank seam
! those neighbours are GHOSTS, so this reader MUST be on w once the n>1 halo fills w ghosts
! (not P). Accessors: PS(s,i,j,k) scalar, PV(i,j,k) the nu:nw velocity slice, PSUM(i,j,k)
! the species-sum; WR = flat row (boff/pi/pj from field_block_index_params). Res stays
! var-first (NOT switched). Flag OFF -> PS/PV/PSUM == Prim(...), byte-identical.
#  define SSTARG  b
#  define SSTPASS b
#  define WR(i,j,k) ( boff + ((i)+gc-1) + ((j)+gc-1)*pi + ((k)+gc-1)*pi*pj + 1 )
#  define PS(s,i,j,k) P_flat( WR(i,j,k), s )
#  define PV(i,j,k)   P_flat( WR(i,j,k), nu:nw )
#  define PSUM(i,j,k) sum( P_flat( WR(i,j,k), 1:nsc ) )

contains


  subroutine SST_Source_Terms ( domain )
    use MOSE_Types_m
    use MOSE_IO_RANS, only: obj_rans
    use MOSE_Mod_MPI, only: is_local_block
    use MOSE_Global_m, only: ROTATING_FRAME, sst_dd_c
    use MOSE_Lib_RotatingFrame, only: obj_rot
    use MOSE_Lib_SpalartShur, only: RC_Prepare
    use MOSE_Lib_Stencil_Metrics, only: stencil_vmet, stm
    use MOSE_Lib_Multirate_Base, only: mr_block_active, mr_nbox, mr_get_box, mr_dt_sel, mr_list_on, mrcl, obj_mr

    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: b, ib, lo(3), hi(3)

    ! One launch (`!$omp single`): SST_Source_Terms runs inside the Mod_Explicit `!$omp parallel` region.
    !$omp single
    if ( obj_rans % SpalartShur ) then   ! SST-RC: the velocity gradient and the correction terms first (MOSE_open order)
      call RC_Prepare ( domain )
      do b = 1, domain % nb
        if ( .not. ( is_local_block(b) ) ) cycle
        if ( stencil_vmet == 2 ) then   ! diffusive-metric = stencil: the cell metrics of the sources (Lib_Stencil_Metrics)
        call SST_RC_Blk ( SSTPASS, domain % blk(b) % r, stm(b) % ms, stm(b) % mst, stm(b) % msc, domain % blk(b) % vol, &
                          domain % blk(b) % yn, domain % blk(b) % rho_c, domain % blk(b) % mil_c, &
                          domain % blk(b) % dtlocal, obj_rans % point_implicit, obj_rans % k_energy_coupling, &
                          ROTATING_FRAME, obj_rot % Omega_vec, domain % blk(b) % dim )
        else
        call SST_RC_Blk ( SSTPASS, domain % blk(b) % r, domain % blk(b) % m_f, domain % blk(b) % m_f, domain % blk(b) % m_f, domain % blk(b) % vol, &
                          domain % blk(b) % yn, domain % blk(b) % rho_c, domain % blk(b) % mil_c, &
                          domain % blk(b) % dtlocal, obj_rans % point_implicit, obj_rans % k_energy_coupling, &
                          ROTATING_FRAME, obj_rot % Omega_vec, domain % blk(b) % dim )
        end if
      end do
    else if ( mr_list_on() ) then   ! a list level of a multirate stage: one launch over the level's cells of every block
      if ( mrcl(obj_mr%lcur)%n > 0 ) then
        if ( sst_dd_c(1) > 0 ) then   ! sst-dilatation-dissipation: its twin
        call SST_DD_List ( mrcl(obj_mr%lcur)%ijk, mrcl(obj_mr%lcur)%bo, mrcl(obj_mr%lcur)%pp, mrcl(obj_mr%lcur)%met, &
                           mrcl(obj_mr%lcur)%vol, mrcl(obj_mr%lcur)%wd, mrcl(obj_mr%lcur)%n, mr_dt_sel(), &
                           obj_rans % point_implicit, obj_rans % k_energy_coupling, ROTATING_FRAME, obj_rot % Omega_vec )
        else
        call SST_List ( mrcl(obj_mr%lcur)%ijk, mrcl(obj_mr%lcur)%bo, mrcl(obj_mr%lcur)%pp, mrcl(obj_mr%lcur)%met, &
                        mrcl(obj_mr%lcur)%vol, mrcl(obj_mr%lcur)%wd, mrcl(obj_mr%lcur)%n, mr_dt_sel(), &
                        obj_rans % point_implicit, obj_rans % k_energy_coupling, ROTATING_FRAME, obj_rot % Omega_vec )
        end if
      end if
    else
    do b = 1, domain % nb
      if ( .not. ( is_local_block(b) ) ) cycle
      if ( .not. mr_block_active(b) ) cycle   ! multirate stage: the boxes of the stage's level, its cells only
      do ib = 1, mr_nbox(b)
        call mr_get_box ( b, ib, domain%blk(b)%dim, lo, hi )
        if ( sst_dd_c(1) > 0 ) then   ! sst-dilatation-dissipation: its twin
        if ( stencil_vmet == 2 ) then   ! diffusive-metric = stencil: the cell metrics of the sources (Lib_Stencil_Metrics)
        call SST_DD_Blk ( SSTPASS, domain % blk(b) % r, stm(b) % ms, stm(b) % mst, stm(b) % msc, domain % blk(b) % vol, &
                          domain % blk(b) % yn, domain % blk(b) % rho_c, domain % blk(b) % mil_c, &
                          domain % blk(b) % dtlocal, obj_rans % point_implicit, obj_rans % k_energy_coupling, &
                          ROTATING_FRAME, obj_rot % Omega_vec, domain % blk(b) % dim, lo, hi, mr_dt_sel() )
        else
        call SST_DD_Blk ( SSTPASS, domain % blk(b) % r, domain % blk(b) % m_f, domain % blk(b) % m_f, domain % blk(b) % m_f, domain % blk(b) % vol, &
                          domain % blk(b) % yn, domain % blk(b) % rho_c, domain % blk(b) % mil_c, &
                          domain % blk(b) % dtlocal, obj_rans % point_implicit, obj_rans % k_energy_coupling, &
                          ROTATING_FRAME, obj_rot % Omega_vec, domain % blk(b) % dim, lo, hi, mr_dt_sel() )
        end if
        else
        if ( stencil_vmet == 2 ) then   ! diffusive-metric = stencil: the cell metrics of the sources (Lib_Stencil_Metrics)
        call SST_Blk ( SSTPASS,                  &
                           domain % blk(b) % r,      &
                           stm(b) % ms, stm(b) % mst, stm(b) % msc,    &
                           domain % blk(b) % vol,    &
                           domain % blk(b) % yn,     &
                           domain % blk(b) % rho_c,  &
                           domain % blk(b) % mil_c,  &
                           domain % blk(b) % dtlocal, obj_rans % point_implicit, &
                           obj_rans % k_energy_coupling, &
                           ROTATING_FRAME,           &
                           obj_rot % Omega_vec,      &
                           domain % blk(b) % dim, lo, hi, mr_dt_sel() )
        else
        call SST_Blk ( SSTPASS,                  &
                           domain % blk(b) % r,      &
                           domain % blk(b) % m_f, domain % blk(b) % m_f, domain % blk(b) % m_f,    &
                           domain % blk(b) % vol,    &
                           domain % blk(b) % yn,     &
                           domain % blk(b) % rho_c,  &
                           domain % blk(b) % mil_c,  &
                           domain % blk(b) % dtlocal, obj_rans % point_implicit, &
                           obj_rans % k_energy_coupling, &
                           ROTATING_FRAME,           &
                           obj_rot % Omega_vec,      &
                           domain % blk(b) % dim, lo, hi, mr_dt_sel() )
        end if
        end if
      end do
    end do
    end if
    !$omp end single

  end subroutine SST_Source_Terms



  !> Device twin of SST_Blk (the RANS/SST source term); SST-RC runs its twin SST_RC_Blk below (the same body with
  !> MOSE_RC_KERNEL: the stored gradient of Lib_SpalartShur and fr1).
  !> Mirrors the host loop math; only the per-cell arithmetic is reordered (sums
  !> written explicitly to avoid device array temporaries), so it is validated to
  !> the device-FP oracle (~1e-8) vs CPU, not bit-identical.
  !>  - the derived-type metric M(i,j,k)%c is replaced by the flat, already-
  !>    device-resident Metric(:,:,i,j,k) (== blk%m_f).
  !>  - Grad rows are gathered into contiguous gradk_c/gradw_c before compute_F
  !>    (the nvfortran strided-section gotcha, same as SST_RANS_Diffusive_Flux).
  subroutine SST_Blk ( SSTARG, Res, Metric, MetricT, MetricC, Volume, WDist, rho_c, mil_c, dtl, pimp, &
                           k_energy_coupling, rotating_frame, omega_vec, n, lo, hi, hsel )
    use MOSE_Global_m
    use MOSE_Mod_Fluid, only: Strain_Tensor, Vorticity_Vector, Vorticity_Tensor
    use MOSE_Field_m, only: P_flat, R_flat, ncell_total, field_block_index_params, rho_c_f, mil_c_f

    implicit none
    integer, intent(in) :: n(3)
    integer, intent(in) :: b
    integer, intent(in) :: lo(3), hi(3)   ! the cells: the whole block, or a box of a multirate stage
    real(kind=8), intent(in) :: hsel      ! > 0: only the cells with dtl == hsel (a multirate level); else all
    integer :: boff, pi, pj
    real(kind=8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(inout) :: Res
    real(kind=8), dimension(3, 3, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Metric, MetricT, MetricC   ! the cell metrics of the sources: velocity, turbulence variables,
    ! density (all m_f with diffusive-metric = mean; Lib_Stencil_Metrics ms, mst, msc with stencil)
    real(kind=8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Volume, WDist
    real(kind=8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: rho_c, mil_c
    real(kind=8), dimension(n(1), n(2), n(3)), intent(in) :: dtl   !< local time step (point-implicit destruction)
    logical, intent(in) :: pimp
    real(kind=8) :: fk_, fw_
    logical, intent(in) :: k_energy_coupling, rotating_frame
    real(kind=8), intent(in) :: omega_vec(3)
    ! Local (per cell, fixed-size)
    integer      :: i, j, k, a, c
    real(kind=8) :: rho, mil, kap, ome, dist, Gtmp(3,3), Gradvel(3,3), Divel
    real(kind=8) :: Sij(3,3), S, S2, Wij(3,3), O, O2, mi_t, F(2)
    real(kind=8) :: vort(3), Grw(2,3), Grad(2,3), gradk_c(3), gradw_c(3)
    real(kind=8) :: Prod(2), dkDotdw, Diff, beta, gamma, Diss(2), Source(2)
    real(kind=8) :: sum_im, sum_ip, sum_jm, sum_jp, sum_km, sum_kp
    ! Dims as scalars -- a dummy array referenced inside the acc region
    ! is implicitly copy()d per launch (upload+download+sync); scalars ride the
    ! launch parameters for free.
    integer :: nb1_, nb2_, nb3_, lo1_, hi1_, lo2_, hi2_, lo3_, hi3_
    real(kind=8) :: ov1_, ov2_, ov3_, hsel_
    nb1_ = n(1); nb2_ = n(2); nb3_ = n(3)
    lo1_ = lo(1); hi1_ = hi(1); lo2_ = lo(2); hi2_ = hi(2); lo3_ = lo(3); hi3_ = hi(3); hsel_ = hsel
    ov1_ = omega_vec(1); ov2_ = omega_vec(2); ov3_ = omega_vec(3)

    call field_block_index_params(b, boff, pi, pj)
    !$acc data copy(Res) copyin(Metric, MetricT, MetricC, Volume, WDist, rho_c, mil_c, dtl)
    !$acc parallel loop collapse(3) gang vector async(mr_q) &
    !$acc&  present(P_flat, R_flat, Res, Metric, MetricT, MetricC, Volume, WDist, rho_c, mil_c, dtl, rho_c_f, mil_c_f) &
    !$acc&  private(Gtmp, Gradvel, Sij, Wij, vort, Grw, Grad, gradk_c, gradw_c, &
    !$acc&          Prod, Diss, Source, F)
    do k = lo3_, hi3_
    do j = lo2_, hi2_
    do i = lo1_, hi1_
      if ( hsel_ > 0.0d0 ) then
        if ( dtl(i,j,k) /= hsel_ ) cycle
      end if

#include "sst_body.inc"

    end do
    end do
    end do
    !$acc end data

  end subroutine SST_Blk

  !> The SST source on the cell list of a multirate level (list path): the body of SST_Blk (sst_body.inc) per listed cell,
  !> at the cell's block-local indices with its block's flat offset and row lengths (WR, PS), the metric, volume and wall
  !> distance gathered by the list, dtl = the level's sub-step (the dtlocal of every cell of the level).
  subroutine SST_List ( ijk, bo, pp, gmet, gvol, gwd, ne, dtlev, pimp, k_energy_coupling, rotating_frame, omega_vec )
    use MOSE_Lib_Multirate_Base, only: mr_q
    use MOSE_Global_m
    use MOSE_Mod_Fluid, only: Strain_Tensor, Vorticity_Vector, Vorticity_Tensor
    use MOSE_Field_m, only: P_flat, R_flat, ncell_total, rho_c_f, mil_c_f
    implicit none
    integer,      intent(in) :: ne, ijk(3, ne), bo(ne), pp(2, ne)
    real(kind=8), intent(in) :: gmet(3, 3, 2, ne), gvol(ne), gwd(ne), dtlev   ! gmet(:,:,1|2,e): velocity | turbulence
    logical,      intent(in) :: pimp, k_energy_coupling, rotating_frame
    real(kind=8), intent(in) :: omega_vec(3)
    integer      :: e, i, j, k, a, c, boff, pi, pj
    real(kind=8) :: fk_, fw_
    real(kind=8) :: rho, mil, kap, ome, dist, Gtmp(3,3), Gradvel(3,3), Divel
    real(kind=8) :: Sij(3,3), S, S2, Wij(3,3), O, O2, mi_t, F(2)
    real(kind=8) :: vort(3), Grw(2,3), Grad(2,3), gradk_c(3), gradw_c(3)
    real(kind=8) :: Prod(2), dkDotdw, Diff, beta, gamma, Diss(2), Source(2)
    real(kind=8) :: sum_im, sum_ip, sum_jm, sum_jp, sum_km, sum_kp
    real(kind=8) :: ov1_, ov2_, ov3_, dtl_
    ov1_ = omega_vec(1); ov2_ = omega_vec(2); ov3_ = omega_vec(3); dtl_ = dtlev
#  define Metric(a_,c_,i_,j_,k_) gmet(a_,c_,1,e)
#  define MetricT(a_,c_,i_,j_,k_) gmet(a_,c_,2,e)
#  define Volume(i_,j_,k_) gvol(e)
#  define WDist(i_,j_,k_) gwd(e)
#  define dtl(i_,j_,k_) dtl_
    !$acc parallel loop gang vector async(mr_q) present(P_flat, R_flat, rho_c_f, mil_c_f, ijk, bo, pp, gmet, gvol, gwd) &
    !$acc&  private(i, j, k, boff, pi, pj, Gtmp, Gradvel, Sij, Wij, vort, Grw, Grad, gradk_c, gradw_c, &
    !$acc&          Prod, Diss, Source, F)
    do e = 1, ne
      i = ijk(1,e); j = ijk(2,e); k = ijk(3,e)
      boff = bo(e); pi = pp(1,e); pj = pp(2,e)

#include "sst_body.inc"

    end do
#  undef Metric
#  undef MetricT
#  undef Volume
#  undef WDist
#  undef dtl
  end subroutine SST_List


  !> The sst-dilatation-dissipation twin of SST_Blk (MOSE_SSTDD_KERNEL, MOSE_open 9c25457): the destruction coefficients
  !> beta* (1 + xi F(Mt)) and max(beta - beta* xi F(Mt), 0). SST_Blk keeps its code and its bits.
  subroutine SST_DD_Blk ( SSTARG, Res, Metric, MetricT, MetricC, Volume, WDist, rho_c, mil_c, dtl, pimp, &
                           k_energy_coupling, rotating_frame, omega_vec, n, lo, hi, hsel )
    use MOSE_Global_m
    use MOSE_Mod_Fluid, only: Strain_Tensor, Vorticity_Vector, Vorticity_Tensor
    use FLINT_Lib_ThermoTransport_dev, only: f_ss_dev
    use MOSE_Field_m, only: P_flat, R_flat, ncell_total, field_block_index_params, rho_c_f, mil_c_f, Rg_c_f

    implicit none
    integer, intent(in) :: n(3)
    integer, intent(in) :: b
    integer, intent(in) :: lo(3), hi(3)   ! the cells: the whole block, or a box of a multirate stage
    real(kind=8), intent(in) :: hsel      ! > 0: only the cells with dtl == hsel (a multirate level); else all
    integer :: boff, pi, pj
    real(kind=8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(inout) :: Res
    real(kind=8), dimension(3, 3, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Metric, MetricT, MetricC   ! the cell metrics of the sources: velocity, turbulence variables,
    ! density (all m_f with diffusive-metric = mean; Lib_Stencil_Metrics ms, mst, msc with stencil)
    real(kind=8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Volume, WDist
    real(kind=8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: rho_c, mil_c
    real(kind=8), dimension(n(1), n(2), n(3)), intent(in) :: dtl   !< local time step (point-implicit destruction)
    logical, intent(in) :: pimp
    real(kind=8) :: fk_, fw_
    logical, intent(in) :: k_energy_coupling, rotating_frame
    real(kind=8), intent(in) :: omega_vec(3)
    ! Local (per cell, fixed-size)
    integer      :: i, j, k, a, c
    real(kind=8) :: rho, mil, kap, ome, dist, Gtmp(3,3), Gradvel(3,3), Divel
    real(kind=8) :: Sij(3,3), S, S2, Wij(3,3), O, O2, mi_t, F(2)
    real(kind=8) :: vort(3), Grw(2,3), Grad(2,3), gradk_c(3), gradw_c(3)
    real(kind=8) :: Prod(2), dkDotdw, Diff, beta, gamma, Diss(2), Source(2)
    real(kind=8) :: sum_im, sum_ip, sum_jm, sum_jp, sum_km, sum_kp
    real(kind=8) :: Fdd, Mach_t, bstar_c, beta_c, rhoi_(nsc)   ! sst-dilatation-dissipation
    ! Dims as scalars -- a dummy array referenced inside the acc region
    ! is implicitly copy()d per launch (upload+download+sync); scalars ride the
    ! launch parameters for free.
    integer :: nb1_, nb2_, nb3_, lo1_, hi1_, lo2_, hi2_, lo3_, hi3_
    real(kind=8) :: ov1_, ov2_, ov3_, hsel_
    nb1_ = n(1); nb2_ = n(2); nb3_ = n(3)
    lo1_ = lo(1); hi1_ = hi(1); lo2_ = lo(2); hi2_ = hi(2); lo3_ = lo(3); hi3_ = hi(3); hsel_ = hsel
    ov1_ = omega_vec(1); ov2_ = omega_vec(2); ov3_ = omega_vec(3)

    call field_block_index_params(b, boff, pi, pj)
    !$acc data copy(Res) copyin(Metric, MetricT, MetricC, Volume, WDist, rho_c, mil_c, dtl)
    !$acc parallel loop collapse(3) gang vector async(mr_q) &
    !$acc&  present(P_flat, R_flat, Rg_c_f, Res, Metric, MetricT, MetricC, Volume, WDist, rho_c, mil_c, dtl, rho_c_f, mil_c_f) &
    !$acc&  private(Gtmp, Gradvel, Sij, Wij, vort, Grw, Grad, gradk_c, gradw_c, &
    !$acc&          Prod, Diss, Source, F, rhoi_)
    do k = lo3_, hi3_
    do j = lo2_, hi2_
    do i = lo1_, hi1_
      if ( hsel_ > 0.0d0 ) then
        if ( dtl(i,j,k) /= hsel_ ) cycle
      end if

#define MOSE_SSTDD_KERNEL
#include "sst_body.inc"
#undef MOSE_SSTDD_KERNEL

    end do
    end do
    end do
    !$acc end data

  end subroutine SST_DD_Blk

  !> The sst-dilatation-dissipation twin of SST_List (MOSE_SSTDD_KERNEL).
  subroutine SST_DD_List ( ijk, bo, pp, gmet, gvol, gwd, ne, dtlev, pimp, k_energy_coupling, rotating_frame, omega_vec )
    use MOSE_Lib_Multirate_Base, only: mr_q
    use MOSE_Global_m
    use MOSE_Mod_Fluid, only: Strain_Tensor, Vorticity_Vector, Vorticity_Tensor
    use FLINT_Lib_ThermoTransport_dev, only: f_ss_dev
    use MOSE_Field_m, only: P_flat, R_flat, ncell_total, rho_c_f, mil_c_f, Rg_c_f
    implicit none
    integer,      intent(in) :: ne, ijk(3, ne), bo(ne), pp(2, ne)
    real(kind=8), intent(in) :: gmet(3, 3, 2, ne), gvol(ne), gwd(ne), dtlev   ! gmet(:,:,1|2,e): velocity | turbulence
    logical,      intent(in) :: pimp, k_energy_coupling, rotating_frame
    real(kind=8), intent(in) :: omega_vec(3)
    integer      :: e, i, j, k, a, c, boff, pi, pj
    real(kind=8) :: fk_, fw_
    real(kind=8) :: rho, mil, kap, ome, dist, Gtmp(3,3), Gradvel(3,3), Divel
    real(kind=8) :: Sij(3,3), S, S2, Wij(3,3), O, O2, mi_t, F(2)
    real(kind=8) :: vort(3), Grw(2,3), Grad(2,3), gradk_c(3), gradw_c(3)
    real(kind=8) :: Prod(2), dkDotdw, Diff, beta, gamma, Diss(2), Source(2)
    real(kind=8) :: sum_im, sum_ip, sum_jm, sum_jp, sum_km, sum_kp
    real(kind=8) :: Fdd, Mach_t, bstar_c, beta_c, rhoi_(nsc)   ! sst-dilatation-dissipation
    real(kind=8) :: ov1_, ov2_, ov3_, dtl_
    ov1_ = omega_vec(1); ov2_ = omega_vec(2); ov3_ = omega_vec(3); dtl_ = dtlev
#  define Metric(a_,c_,i_,j_,k_) gmet(a_,c_,1,e)
#  define MetricT(a_,c_,i_,j_,k_) gmet(a_,c_,2,e)
#  define Volume(i_,j_,k_) gvol(e)
#  define WDist(i_,j_,k_) gwd(e)
#  define dtl(i_,j_,k_) dtl_
    !$acc parallel loop gang vector async(mr_q) present(P_flat, R_flat, Rg_c_f, rho_c_f, mil_c_f, ijk, bo, pp, gmet, gvol, gwd) &
    !$acc&  private(i, j, k, boff, pi, pj, Gtmp, Gradvel, Sij, Wij, vort, Grw, Grad, gradk_c, gradw_c, &
    !$acc&          Prod, Diss, Source, F, rhoi_)
    do e = 1, ne
      i = ijk(1,e); j = ijk(2,e); k = ijk(3,e)
      boff = bo(e); pi = pp(1,e); pj = pp(2,e)

#define MOSE_SSTDD_KERNEL
#include "sst_body.inc"
#undef MOSE_SSTDD_KERNEL

    end do
#  undef Metric
#  undef MetricT
#  undef Volume
#  undef WDist
#  undef dtl
  end subroutine SST_DD_List


  !> The -RC twin (MOSE_RC_KERNEL): the stored gradient and the correction factor fr1 on the production; it carries the
  !> sst-dilatation-dissipation code too (sst_body.inc, MOSE_RC_KERNEL or MOSE_SSTDD_KERNEL).
  subroutine SST_RC_Blk ( SSTARG, Res, Metric, MetricT, MetricC, Volume, WDist, rho_c, mil_c, dtl, pimp, &
                           k_energy_coupling, rotating_frame, omega_vec, n)
    use MOSE_Global_m
    use MOSE_Mod_Fluid, only: Strain_Tensor, Vorticity_Vector, Vorticity_Tensor
    use FLINT_Lib_ThermoTransport_dev, only: f_ss_dev
    use MOSE_Lib_SpalartShur, only: gv_f, rc1_f, rc2_f
    use MOSE_Field_m, only: P_flat, R_flat, ncell_total, field_block_index_params, rho_c_f, mil_c_f, Rg_c_f

    implicit none
    integer, intent(in) :: n(3)
    integer, intent(in) :: b
    integer :: boff, pi, pj
    real(kind=8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(inout) :: Res
    real(kind=8), dimension(3, 3, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Metric, MetricT, MetricC   ! the cell metrics of the sources: velocity, turbulence variables,
    ! density (all m_f with diffusive-metric = mean; Lib_Stencil_Metrics ms, mst, msc with stencil)
    real(kind=8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Volume, WDist
    real(kind=8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: rho_c, mil_c
    real(kind=8), dimension(n(1), n(2), n(3)), intent(in) :: dtl   !< local time step (point-implicit destruction)
    logical, intent(in) :: pimp
    real(kind=8) :: fk_, fw_
    logical, intent(in) :: k_energy_coupling, rotating_frame
    real(kind=8), intent(in) :: omega_vec(3)
    ! Local (per cell, fixed-size)
    real(kind=8) :: rc1, Drc, rtilde, frot, fr1   ! SST-RC (Smirnov & Menter 2009)
    integer      :: i, j, k, a, c
    real(kind=8) :: rho, mil, kap, ome, dist, Gtmp(3,3), Gradvel(3,3), Divel
    real(kind=8) :: Sij(3,3), S, S2, Wij(3,3), O, O2, mi_t, F(2)
    real(kind=8) :: vort(3), Grw(2,3), Grad(2,3), gradk_c(3), gradw_c(3)
    real(kind=8) :: Prod(2), dkDotdw, Diff, beta, gamma, Diss(2), Source(2)
    real(kind=8) :: sum_im, sum_ip, sum_jm, sum_jp, sum_km, sum_kp
    real(kind=8) :: Fdd, Mach_t, bstar_c, beta_c, rhoi_(nsc)   ! sst-dilatation-dissipation
    ! Dims as scalars -- a dummy array referenced inside the acc region
    ! is implicitly copy()d per launch (upload+download+sync); scalars ride the
    ! launch parameters for free.
    integer :: nb1_, nb2_, nb3_
    real(kind=8) :: ov1_, ov2_, ov3_
    nb1_ = n(1); nb2_ = n(2); nb3_ = n(3)
    ov1_ = omega_vec(1); ov2_ = omega_vec(2); ov3_ = omega_vec(3)

    call field_block_index_params(b, boff, pi, pj)
    !$acc data copy(Res) copyin(Metric, MetricT, MetricC, Volume, WDist, rho_c, mil_c, dtl)
    !$acc parallel loop collapse(3) gang vector &
    !$acc&  present(P_flat, R_flat, Rg_c_f, gv_f, rc1_f, rc2_f, Res, Metric, MetricT, MetricC, Volume, WDist, rho_c, mil_c, dtl, rho_c_f, mil_c_f) &
    !$acc&  private(Gtmp, Gradvel, Sij, Wij, vort, Grw, Grad, gradk_c, gradw_c, &
    !$acc&          Prod, Diss, Source, F, rhoi_)
    do k = 1, n(3)
    do j = 1, n(2)
    do i = 1, n(1)

#define MOSE_RC_KERNEL
#include "sst_body.inc"
#undef MOSE_RC_KERNEL

    end do
    end do
    end do
    !$acc end data

  end subroutine SST_RC_Blk




  subroutine SST_Eddy_Viscosity ( mi_t, rkw, mi_l, rho, Gradvel, dist )
    !$acc routine seq
    use MOSE_Global_m
    use MOSE_Mod_Fluid

    implicit none
    real(kind=8), intent(in), dimension(nRANS) :: rkw        ! : rkw = [rho*k rho*w]
    real(kind=8), intent(in)                   :: mi_l       ! : Molecular viscosity
    real(kind=8), intent(in)                   :: rho        ! : Density
    real(kind=8), intent(in)                   :: dist       ! : Wall distance
    real(kind=8), intent(in), dimension(3,3)   :: Gradvel    ! : Velocity gradient
    real(kind=8), intent(out)                  :: mi_t       ! : Eddy viscosity
    ! Local
    real(kind=8) :: kap, ome, Sij(3,3), S, F2, vort(3), Wij(3,3), O

    kap = rkw(1) / rho
    ome = rkw(2) / rho
    F2 = compute_F2 ( rho=rho, w=ome, k=kap, mil=mi_l, d=dist )
    Sij = Strain_Tensor ( Gradvel )
    S = Sqrt ( 2d0 * sum ( Sij**2 ) )
    vort = vorticity_vector ( gradvel )
    Wij = Vorticity_Tensor ( vort )
    O = Sqrt ( 2d0 * sum ( Wij**2 ) )
    mi_t = rho*kap*alpha_1 / Max ( alpha_1*ome, S*F2 )

  end subroutine SST_Eddy_Viscosity


  subroutine SST_RANS_Diffusive_Flux ( Flux, rkw, mi_l, Gradvel, Gradkw, rho, Area, Normal, Dist )
    !$acc routine seq
    use MOSE_Global_m

    implicit none
    real(kind=8), intent(in), dimension(nRANS)   :: rkw                    ! : [ rho*k rho*w ]
    real(kind=8), intent(in)                     :: mi_l                   ! : laminar viscosity
    real(kind=8), intent(in), dimension(3,3)     :: Gradvel                ! : Velocity gradient
    real(kind=8), intent(in), dimension(nRANS,3) :: Gradkw                 ! : Gradient of [ k w ]
    real(kind=8), intent(in)                     :: rho                    ! : Density
    real(kind=8), intent(in)                     :: Area, Normal(3), Dist  ! : Metrics
    real(kind=8), intent(out), dimension(nRANS)  :: Flux                   ! : Diffusive flux
    ! Local
    real(kind=8) :: kap, ome, F1, sigma_k, sigma_w, mi_t
    ! Contiguous gathers of the strided Gradkw rows — passing Gradkw(1,:) (a row
    ! of the (nRANS,3) dummy, stride nRANS) straight into compute_F1's Gradk(3)
    ! is misread by nvfortran on the device. (CPU path unchanged.)
    real(kind=8) :: gradk_c(3), gradw_c(3)

    kap = rkw(1)/rho
    ome = rkw(2)/rho
    gradk_c(1)=Gradkw(1,1); gradk_c(2)=Gradkw(1,2); gradk_c(3)=Gradkw(1,3)
    gradw_c(1)=Gradkw(2,1); gradw_c(2)=Gradkw(2,2); gradw_c(3)=Gradkw(2,3)
    F1 = compute_F1 (rho=rho, w=ome, k=kap, mil=mi_l, &
                     gradk=gradk_c, gradw=gradw_c, d=dist)
    sigma_k = sigma_k1*F1 + sigma_k2*(1d0-F1)
    sigma_w = sigma_w1*F1 + sigma_w2*(1d0-F1)
    call SST_Eddy_Viscosity( mi_t=mi_t, rkw=rkw, mi_l=mi_l, rho=rho, &
                             Gradvel=Gradvel, dist=dist )
    Flux(1) = ( mi_l + sigma_k*mi_t ) * Dot_Product ( Gradkw(1,:), Normal )
    Flux(2) = ( mi_l + sigma_w*mi_t ) * Dot_Product ( Gradkw(2,:), Normal )
    Flux = Flux * Area

  end subroutine SST_RANS_Diffusive_Flux


  subroutine SST_Set_Wall_Values ( mi_l, rkw, dist )
    use MOSE_Global_m

    implicit none
    real(kind=8), intent(out), dimension(nRANS)  :: rkw              ! : [ rho*k rho*w ] at wall
    real(kind=8), intent(in)                     :: mi_l             ! : laminar viscosity at wall
    real(kind=8), intent(in)                     :: dist             ! : cell center distance from wall
    
    rkw(1) = 0d0 ! Solid surface condition on k
    rkw(2) = omega_wall_c(1) * mi_l / ( dist**2 ) ! smooth surface: Menter practical (800) or asymptotic (80), omega-wall-bc

  end subroutine SST_Set_Wall_Values


  subroutine SST_Blowing_Correction ( rho, mil, tau, rkw, mdot, dist )
    use MOSE_Global_m

    implicit none
    real(kind=8), intent(out), dimension(nRANS)  :: rkw
    real(kind=8), intent(in)                     :: rho, mil, mdot, dist
    real(kind=8), dimension(3), intent(in)       :: tau
    ! Local
    real(kind=8) :: tauw, uT, v_w, v_plus, SB
    
    rkw(1) = 0d0 ! Solid surface condition on k
    tauw = sqrt( sum(tau**2) )
    uT = sqrt ( tauw / rho )
    v_w = abs(mdot)/rho
    v_plus = v_w / uT
    SB = 25d0 / ( v_plus*( 1d0 + 5d0 * v_plus ) )
    rkw(2) = (rho*uT)**2 * SB / mil ! Wilcox BC for mass injection

  end subroutine SST_Blowing_Correction


  subroutine SST_Blowing_noCorrection ( rho, mil, tau, rkw, mdot, dist )
    use MOSE_Global_m

    implicit none
    real(kind=8), intent(out), dimension(nRANS)  :: rkw
    real(kind=8), intent(in)                     :: rho, mil, mdot, dist
    real(kind=8), dimension(3), intent(in)       :: tau
    
    rkw(1) = 0d0
    rkw(2) = omega_wall_c(1) * mil / ( dist**2 )

  end subroutine SST_Blowing_noCorrection


  subroutine SST_Extrapolate_Wall ( prim, wall_prim, rho, wall_rho, ghost_prim )
    use MOSE_Global_m
    implicit none
    real(kind=8), intent(in),  dimension(nRANS) :: prim, wall_prim  ! : boundary cell and wall variables
    real(kind=8), intent(in) :: rho, wall_rho ! : boundary cell density and wall density
    real(kind=8), intent(out), dimension(nRANS) :: ghost_prim ! : ghost cell RANS variables

    ghost_prim(1) = - prim(1) ! enforcing k_wall == 0
    ghost_prim(2) = rho * 2d0 * wall_prim(2)/wall_rho - prim(2) ! extrapolating from omega_wall

  end subroutine SST_Extrapolate_Wall


  subroutine SST_Enforce_Realizability ( rhokrhow )

    implicit none
    real(kind=8), intent(inout),  dimension(:) :: rhokrhow
    if ( rhokrhow(1) < 1d-10 ) rhokrhow(1) = 1d-10
    if ( rhokrhow(2) < 1d-10 ) rhokrhow(2) = 1d-10

  end subroutine SST_Enforce_Realizability


  function compute_F ( rho, w, k, mil, Gradw, Gradk, d ) result ( F )
    !$acc routine seq
    implicit none
    real(kind=8), intent(in) :: rho, w, k, mil, Gradw(3), Gradk(3), d
    real(kind=8) :: CD, arg1, arg2, F(2)

    CD = Max ( 2d0*rho*sigma_w2/w*Dot_Product( Gradw, Gradk ), 1d-10 )
    arg1 = Min ( Max ( Sqrt(k)/(beta_star*w*d), &
                       5d2*mil/(rho*w*d**2) ), &
                 4d0*sigma_w2*rho*k/(CD*d**2) )
    arg2 = Max ( 2d0*Sqrt(k)/(beta_star*w*d), 5d2*mil/(rho*w*d**2) )
    F(1) = Tanh ( arg1**4 )
    F(2) = Tanh ( arg2**2 )
  end function compute_F

  function compute_F1 ( rho, w, k, mil, Gradw, Gradk, d ) result ( F1 )
    !$acc routine seq
    implicit none
    real(kind=8), intent(in) :: rho, w, k, mil, Gradw(3), Gradk(3), d
    real(kind=8) :: CD, arg1, F1

    CD = Max ( 2d0*rho*sigma_w2/w*Dot_Product( Gradw, Gradk ), 1d-10 )
    arg1 = Min ( Max ( Sqrt(k)/(beta_star*w*d), &
                       5d2*mil/(rho*w*d**2) ), &
                 4d0*sigma_w2*rho*k/(CD*d**2) )
    F1 = Tanh ( arg1**4 )
  end function compute_F1

  function compute_F2 ( rho, w, k, mil, d ) result ( F2 )
    !$acc routine seq
    implicit none
    real(kind=8), intent(in) :: rho, w, k, mil, d
    real(kind=8) :: arg2, F2

    arg2 = Max ( 2d0*Sqrt(k)/(beta_star*w*d), 5d2*mil/(rho*w*d**2) )
    F2 = Tanh ( arg2**2 )

  end function compute_F2
  
  
end module MOSE_Mod_SST

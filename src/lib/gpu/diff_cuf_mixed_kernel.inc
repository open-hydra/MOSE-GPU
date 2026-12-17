! ---------------------------------------------------------------------------------------------
! diffusive-metric = stencil, the MIXED interior faces (a wall ghost cell among the tangential neighbours of the stencil,
! MOSE_open 1.0.0 Lib_Stencil_Metrics Interior_Mixed): the face again, after the pass-1 kernel of its direction, with one
! face metric per group of quantities (species and scalars, temperature, velocity, turbulence variables: MOSE_open
! Diffusive_Flux with Mg), its row of the face buffers overwritten. The list kernel (diff_cuf_list_kernel.inc) with the
! metric transform of diff_physics.inc under DCUF_MIXED, the faces of one block and direction from the lists of
! Lib_Stencil_Metrics (offset eo), the rows rowoff + row(e) of the buffers of the launching path (per-block: dfhat/tface,
! rowoff 0; pack: dfhp*/tfp, rowoff bt_ofh). Instantiated twice in Mod_Diffusive (production / _mc), as the list kernel.
! ---------------------------------------------------------------------------------------------
  attributes(global) launch_bounds(128) subroutine DCUF_KX ( &
       w, dfh, nrow, ntr, ne, eo, rowoff, d, sa, sb, sc, c, row, fmg, mgg, yng, rho_c, T_c, mijk, o1, h1, o2, h2, o3, h3, &
       tf, ncell, &
       RANS, stress_dev, eddy_dev, sc_dev, sct_dev, prt_dev)
    integer, value :: ncell, nrow, ntr, ne, eo, rowoff, d, sa, sb, sc, o1, h1, o2, h2, o3, h3
    integer  :: mijk(3, *)   ! the cell (i,j,k) of the face: only the faces of the box o:h (a multirate box) are redone
    integer, value :: stress_dev, eddy_dev
    logical, value :: RANS
    real(R8), value :: sc_dev, sct_dev, prt_dev
    real(R8) :: w(ncell, nprim), dfh(nrow, nprim)
    integer  :: c(*), row(*)
    real(R8) :: fmg(4, *), mgg(3, 3, 4, *), yng(2, *)
#ifdef MOSE_MCDIFF_KERNEL
    real(R8) :: tf(ntr, 5+nsc)
#else
    real(R8) :: tf(ntr, 5)
#endif
    real(R8) :: rho_c(ncell), T_c(ncell)
    integer :: e, s, ia, ib, ic
    real(R8) :: p1(NPRIM_DEV),p2(NPRIM_DEV),p3(NPRIM_DEV),p4(NPRIM_DEV),p5(NPRIM_DEV)
    real(R8) :: p6(NPRIM_DEV),p7(NPRIM_DEV),p8(NPRIM_DEV),p9(NPRIM_DEV),p10(NPRIM_DEV)
    real(R8) :: rho_n10(10), T_n10(10), M1l(3,3), M2l(3,3), nrm(3), res0(NPRIM_DEV)
    real(R8) :: area, wd1, wd2, rho_f, T_f, mil_f, kl_f, cp_f
    integer  :: c1,c2,c3,c4,c5,c6,c7,c8,c9,c10
    real(R8) :: Mgl(3,3,4)
    integer  :: gq_, eg_, rw_
    include 'diff_decls.inc'
    e = (blockIdx%x-1)*blockDim%x + threadIdx%x
    if (e > ne) return
    eg_ = eo + e
    if ( mijk(1,eg_) < o1 .or. mijk(1,eg_) > h1 .or. mijk(2,eg_) < o2 .or. mijk(2,eg_) > h2 .or. &
         mijk(3,eg_) < o3 .or. mijk(3,eg_) > h3 ) return
    rw_ = rowoff + row(eg_)
    if (d == 1) then
      ia=1; ib=2; ic=3
    else if (d == 2) then
      ia=2; ib=1; ic=3
    else
      ia=3; ib=1; ic=2
    end if
    c1 = c(eg_)
    c2 = c1 + sa
    c3 = c1 - sb; c4 = c1 + sb; c5 = c2 - sb; c6 = c2 + sb
    c7 = c1 - sc; c8 = c1 + sc; c9 = c2 - sc; c10 = c2 + sc
    do s = 1, nprim
      p1(s)=w(c1,s); p2(s)=w(c2,s)   ! p3..p10 streamed load-at-use in diff_physics.inc (Grad ib/ic)
    end do
    rho_n10(1)=rho_c(c1);   rho_n10(2)=rho_c(c2)
    rho_n10(3)=rho_c(c3); rho_n10(4)=rho_c(c4)
    rho_n10(5)=rho_c(c5); rho_n10(6)=rho_c(c6)
    rho_n10(7)=rho_c(c7); rho_n10(8)=rho_c(c8)
    rho_n10(9)=rho_c(c9); rho_n10(10)=rho_c(c10)
    T_n10(1)=T_c(c1);   T_n10(2)=T_c(c2)
    T_n10(3)=T_c(c3); T_n10(4)=T_c(c4)
    T_n10(5)=T_c(c5); T_n10(6)=T_c(c6)
    T_n10(7)=T_c(c7); T_n10(8)=T_c(c8)
    T_n10(9)=T_c(c9); T_n10(10)=T_c(c10)
    Mgl = mgg(:,:,:,eg_)
    M1l = Mgl(:,:,3); M2l = M1l   ! not read under DCUF_MIXED
    nrm(1)=fmg(1,eg_); nrm(2)=fmg(2,eg_); nrm(3)=fmg(3,eg_)
    area = fmg(4,eg_); wd1 = yng(1,eg_); wd2 = yng(2,eg_)
    rho_f=tf(rw_,1); T_f=tf(rw_,2); mil_f=tf(rw_,3); kl_f=tf(rw_,4); cp_f=tf(rw_,5)
#define DCUF_TF tf
#define DCUF_ROW rw_
#define DCUF_MIXED
#include "diff_physics.inc"
#undef DCUF_MIXED
#undef DCUF_TF
#undef DCUF_ROW
    do s = 1, nprim
      dfh(rw_, s) = res0(s)
    end do
  end subroutine DCUF_KX

! One boundary record of BC_Fluxes_blk (idx set by the caller's loop).
! Shared by both loops so the box and the list launches do the same work per record.
        Im = bc_bi(idx); Jm = bc_bj(idx); Km = bc_bk(idx); Fm = bc_bf(idx)
        dir   = (Fm + 1)/2
        modfm = mod(Fm, 2)
        gstep = 2*modfm - 1

        ! Boundary-face index + metric (fm<dir> includes the boundary face at 0:n)
        Fi = Im; Fj = Jm; Fk = Km
        Ii = Im; Ij = Jm; Ik = Km
        select case (dir)
          case (1)
            Fi = Im - modfm; Ii = Im + gstep
            normal(1) = fm1(1,Fi,Fj,Fk); normal(2) = fm1(2,Fi,Fj,Fk); normal(3) = fm1(3,Fi,Fj,Fk)
            area = fm1(4,Fi,Fj,Fk)
          case (2)
            Fj = Jm - modfm; Ij = Jm + gstep
            normal(1) = fm2(1,Fi,Fj,Fk); normal(2) = fm2(2,Fi,Fj,Fk); normal(3) = fm2(3,Fi,Fj,Fk)
            area = fm2(4,Fi,Fj,Fk)
          case (3)
            Fk = Km - modfm; Ik = Km + gstep
            normal(1) = fm3(1,Fi,Fj,Fk); normal(2) = fm3(2,Fi,Fj,Fk); normal(3) = fm3(3,Fi,Fj,Fk)
            area = fm3(4,Fi,Fj,Fk)
        end select
        Bound_Dl = 0.5d0 * dl_f(dir, Im, Jm, Km)
        Int_Dl   = 0.5d0 * dl_f(dir, Ii, Ij, Ik)
        ! 5r-b: the ghost cell and the four dl points the connection twins used to index themselves
        Ig_ = Im; Jg_ = Jm; Kg_ = Km
        if ( dir == 1 ) Ig_ = Im - gstep
        if ( dir == 2 ) Jg_ = Jm - gstep
        if ( dir == 3 ) Kg_ = Km - gstep
        o1_ = modfm*(-gstep*gc) + (1-modfm)*( gstep)
        o2_ = modfm*(-gstep)
        o3_ = (1-modfm)*(-gstep)
        o4_ = (1-modfm)*(-gstep*gc) + modfm*( gstep)
        if ( dir == 1 ) then
          dlc4_(1) = dl_f(1, Im+o1_, Jm, Km); dlc4_(2) = dl_f(1, Im+o2_, Jm, Km)
          dlc4_(3) = dl_f(1, Im+o3_, Jm, Km); dlc4_(4) = dl_f(1, Im+o4_, Jm, Km)
        else if ( dir == 2 ) then
          dlc4_(1) = dl_f(2, Im, Jm+o1_, Km); dlc4_(2) = dl_f(2, Im, Jm+o2_, Km)
          dlc4_(3) = dl_f(2, Im, Jm+o3_, Km); dlc4_(4) = dl_f(2, Im, Jm+o4_, Km)
        else
          dlc4_(1) = dl_f(3, Im, Jm, Km+o1_); dlc4_(2) = dl_f(3, Im, Jm, Km+o2_)
          dlc4_(3) = dl_f(3, Im, Jm, Km+o3_); dlc4_(4) = dl_f(3, Im, Jm, Km+o4_)
        end if

        ! 5r-c: the values the branches used to index out of the per-block arrays
        Mrec_ = 0.0d0; ynrec_ = 0.0d0; Mgho_ = 0.0d0; yngho_ = 0.0d0; beta_ = 1.0d0
        wdt_ = 0.0d0
        igr_ = 0   ! diffusive-metric = stencil: the column of the group metrics of a mixed 101/201 or 200 face
        if ( visc_metric_dev == 2 .and. ( bc_typ(idx) == 1 .or. bc_typ(idx) == 2 ) ) igr_ = bc_igs(idx)
        ! ... and -1 on 666 (102): two gradients with the inverse-mean metric, as MOSE_open under every key
        if ( visc_metric_dev == 2 .and. bc_typ(idx) == 666 ) igr_ = -1
        if ( visc_metric_dev == 2 .and. bc_typ(idx) == 6 ) then
          wdt_(1) = bc_wdts(1,idx); wdt_(2) = bc_wdts(2,idx)
        end if
        if ( bc_typ(idx) == 1 .or. bc_typ(idx) == 666 ) then
          beta_  = beta(Im,Jm,Km)
          Mrec_  = m_f(:,:,Im,Jm,Km);  ynrec_ = yn(Im,Jm,Km)
          Mgho_  = m_f(:,:,Ig_,Jg_,Kg_); yngho_ = yn(Ig_,Jg_,Kg_)
          ! the record metric as both metrics (the twins take their mean, = it exactly): with diffusive-metric = stencil the
          ! face metric of the stencil at 101/201 (the lean twin then takes one face gradient), with connection-metric =
          ! inverse-mean the inverse-mean metric of MOSE_open; 666 (102) the inverse-mean metric with either (MOSE_open)
          if ( visc_metric_dev >= 1 ) then
            Mrec_ = bc_mfs(:,:,idx); Mgho_ = Mrec_
          end if
        else if ( bc_typ(idx) == 667 ) then
          ! MOSE_open 410: the connection twins on the ghost of the file. The wall distance of the ghost is that of the cell:
          ! the ghost yn is written behind the 101 faces only (MOSE_open Yn_Chimera takes the same for the 102)
          beta_  = beta(Im,Jm,Km)
          Mrec_  = m_f(:,:,Im,Jm,Km);  ynrec_ = yn(Im,Jm,Km)
          Mgho_  = m_f(:,:,Ig_,Jg_,Kg_); yngho_ = ynrec_
        else if ( bc_typ(idx) == 3 .or. bc_typ(idx) == 5 .or. bc_typ(idx) == 6 ) then
          Mrec_  = m_f(:,:,Im,Jm,Km);  ynrec_ = yn(Im,Jm,Km)
          ! the walls take their gradient metric in Mgho_: the cell metric, with diffusive-metric = stencil the metric of
          ! the wall face (Wall_Face_Stencils; the 301 wall temperature keeps the cell metric, Mrec_); 300 the face metric
          Mgho_  = Mrec_
          if ( visc_metric_dev == 2 ) then
            if ( bc_typ(idx) == 3 ) then
              Mrec_ = bc_mfs(:,:,idx)
            else
              Mgho_ = bc_mfs(:,:,idx)
            end if
          end if
        else if ( bc_typ(idx) == 2 ) then
          ! the rotational periodic seam (BC_Rotational_Periodic_Visc, 3D: the record of face 6): the metric and wall distance
          ! of the cell and of the source of its image, the cell next to the opposite k face (not turned: the routine turns it)
          Mrec_  = m_f(:,:,Im,Jm,Km);  ynrec_ = yn(Im,Jm,Km)
          Mgho_  = m_f(:,:,Im,Jm,nb3_-Km+1); yngho_ = yn(Im,Jm,nb3_-Km+1)
          ! the 2-D axisymmetric wedge (one cell in k): the image is the k ghost of the cell, its metric the exact rotation of
          ! the cell (BC_Extrapolate_Metrics), its wall distance that of the cell (MOSE_open: the source is the cell)
          if ( nb3_ == 1 ) then
            Mgho_ = m_f(:,:,Im,Jm,Kg_); yngho_ = ynrec_
          end if
          ! the record metric as Mrec_ (BC_Rotational_Periodic_Visc takes it whole): the face metric of the stencil, or on a
          ! 3-D sector the inverse-mean metric of MOSE_open (rM; the wedge computes it in the routine)
          if ( visc_metric_dev == 2 .or. ( visc_metric_dev == 1 .and. nb3_ > 1 ) ) Mrec_ = bc_mfs(:,:,idx)
        end if
#include "bc_record_apply.inc"

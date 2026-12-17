! The BC applied to one record, with every value already in a scalar: shared verbatim by the
! per-block kernels (which derive them from their own arrays) and by the fused kernel (which reads
! them from the per-level gather), so the two paths cannot drift.
        select case (bc_typ(idx))
          case (1, 666, 667)   ! connection & chimera (donor data already in the receiver ghosts / bc_pg;
                          ! chimera ghosts filled by Ghost_Chimera -- host BC_Fluxes routes 666
                          ! through the connection twins identically); 667 = MOSE_open 410, the ghost of the
                          ! file (Ghost_Q2D_Layers/_Edges) and the Riemann flux of the connection, as MOSE_open
            ! mr-conn-fast (Lib_BC conn_fast_dev): 2 lean (default), 1 the face state once, 0 as before -- the same operations
            ! one flux per 101/201 face (MOSE_open 1.0.0 Connection_Fluxes): the record that does not own the face
            ! (bc_conn(1) = 0) takes the shock sensor of the owner's cell, read in P_flat at the partner cell with the partner
            ! block's row and plane lengths (bc_conn(2:4), Setup_Conn_Partner): the inputs and the order of the owner, so the
            ! two records of the face give one flux. The owner, 666 and 667 keep the sensor of their own cell (as MOSE_open)
            ! An owner on another rank (bc_conn(2) = -1): its cell is the first ghost of the record and its six
            ! neighbours are this cell, the second ghost and bc_pg(3:6), all of this stage; bc_conn(3) their order
            usep_ = 0; betap_ = beta_
            if ( bc_typ(idx) == 1 .and. ( sd_dev > 0 .or. SD_space_order ) ) then
              if ( bc_conn(1,idx) == 0 .and. bc_conn(2,idx) > 0 ) then
                c0p_ = bc_conn(2,idx); s1_ = bc_conn(3,idx); s2_ = bc_conn(4,idx)
                betap_ = SD_beta ( max(sd_dev,1), w(c0p_,np), w(c0p_-1,np), w(c0p_+1,np), w(c0p_-s1_,np), w(c0p_+s1_,np), &
                                   w(c0p_-s2_,np), w(c0p_+s2_,np) )
                usep_ = 1
              else if ( bc_conn(1,idx) == 0 .and. bc_conn(2,idx) < 0 ) then
                c0p_ = boff + (Im+gc-1) + (Jm+gc-1)*pi + (Km+gc-1)*pi*pj + 1
                s2_ = 1; if (Fm > 2) s2_ = pi; if (Fm > 4) s2_ = pi*pj
                s1_ = merge ( -s2_, s2_, mod(Fm,2) == 1 )   ! outwards across the face
                betap_ = SD_beta_remote ( max(sd_dev,1), bc_conn(3,idx), w(c0p_+s1_,np), w(c0p_,np), w(c0p_+2*s1_,np), &
                                          bc_pg(np,3,idx), bc_pg(np,4,idx), bc_pg(np,5,idx), bc_pg(np,6,idx) )
                usep_ = 1
              end if
            end if
            if (conn_fast_dev == 2) then
              call BC_Connection_Eul_lean ( PWARG, r, betap_, usep_, dlc4_, nb1_, nb2_, nb3_, &
                                            Im, Jm, Km, Fm, normal, area )
            else
              call BC_Connection_Eul ( PWARG, r, betap_, usep_, dlc4_, nb1_, nb2_, nb3_, &
                                           Im, Jm, Km, Fm, normal, area )
            end if
            ! 667 (MOSE_open 410): no viscous flux, as MOSE_open (Mod_BC_Fluxes: only BC_Connection_Eul)
            if (VISC .and. bc_typ(idx) /= 667) then
              if (conn_fast_dev == 2) then
                call BC_Connection_Visc_lean ( PWARG, r, Mrec_, Mgho_, &
                                               ynrec_, yngho_, bc_pg(:,:,idx), &
                                               nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area, bc_mgs, igr_ )
              else if (conn_fast_dev == 1) then
                call BC_Connection_Visc_fast ( PWARG, r, Mrec_, Mgho_, &
                                               ynrec_, yngho_, bc_pg(:,:,idx), &
                                               nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area )
              else
                call BC_Connection_Visc ( PWARG, r, Mrec_, Mgho_, &
                                              ynrec_, yngho_, bc_pg(:,:,idx), &
                                              nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area )
              end if
            end if
          case (2)   ! rotational periodicity (wedge seam, faces 5-6; reads block-own
                     ! opposite-k cells + rotates donor (v,w) by delthe — no ghost)
            call BC_Rotational_Periodic_Eul ( PWARG, r, dl_f, nb1_, nb2_, nb3_, &
                                                  Im, Jm, Km, Fm, normal, area, delthe )
            ! its viscous flux (MOSE_open BC_Rotational_Periodic_Visc: 3D, face 6 only; the 2-D wedge, both faces, 5d40c95). The
            ! 3D records stay off the lists (Lib_Multirate_Base mr_gather_bc_list); the 2-D wedge records are on them, with the
            ! metric and wall distance of the cell and of its k ghost gathered there as in bc_record_body.inc
            if (VISC .and. seam_visc_dev == 1) &
              call BC_Rotational_Periodic_Visc ( PWARG, r, Mrec_, Mgho_, ynrec_, yngho_, nb1_, nb2_, nb3_, &
                                                 Im, Jm, Km, Fm, normal, area, delthe, bc_mgs, igr_ )
          case (3)   ! symmetry
            call BC_Symmetry_Eul ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, &
                                       normal, area, Bound_Dl, Int_Dl )
            if (VISC) &
              call BC_Symmetry_Visc ( PWARG, r, Mrec_, ynrec_, &
                                          nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area )
          case (5)   ! no-slip wall = Euler pressure (mirrors case 3) + viscous wall stress
            call BC_Symmetry_Eul ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, &
                                       normal, area, Bound_Dl, Int_Dl )
            if (VISC) &
              call BC_Wall_Heat_dev ( PWARG, r, Mrec_, ynrec_, &
                                      nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area, bc_tw(idx), Mgho_ )
          case (6)   ! isothermal no-slip wall: Euler pressure + viscous stress + conduction
            call BC_Symmetry_Eul ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, &
                                       normal, area, Bound_Dl, Int_Dl )
            if (VISC) &
              call BC_Wall_Temperature_dev ( PWARG, r, Mrec_, ynrec_, &
                                             nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area, bc_tw(idx), Mgho_, wdt_ )
          case (4, 25)   ! inflow/outflow (25: MOSE_open 408, the same closure). Falls back to symmetry on closed (outflow) inlet.
            call BC_Inflow_Outflow ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area, &
                                         bc_tvec(:,idx), bc_mach(idx), bc_t0(idx), bc_p0(idx), &
                                         bc_relfac(idx), bc_alpha(idx), bc_beta(idx), bc_pamb(idx), &
                                         bc_ci(:,idx), bc_rans(1:max(nrans,1),idx), ierr )
            if (ierr == 1) &
              call BC_Symmetry_Eul ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, &
                                         normal, area, Bound_Dl, Int_Dl )
          case (22)  ! nozzle injector (real device twin; pressure-regime selector).
            call BC_Inflow_Nozzle ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area, &
                                        bc_tvec(:,idx), bc_mach(idx), bc_t0(idx), bc_p0(idx), &
                                        bc_relfac(idx), bc_alpha(idx), bc_beta(idx), bc_pamb(idx), &
                                        bc_ci(:,idx), bc_rans(1:max(nrans,1),idx), ierr, bc_tw(idx) )
            if (ierr == 1) &
              call BC_Symmetry_Eul ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, &
                                         normal, area, Bound_Dl, Int_Dl )
          case (24)  ! back-pressure outlet (MOSE_open 406): symmetry flux on reversed flow, as the host
            call BC_Outlet ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area, &
                                 bc_pamb(idx), bc_relfac(idx), ierr )
            if (ierr == 1) &
              call BC_Symmetry_Eul ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, &
                                         normal, area, Bound_Dl, Int_Dl )
          case (11)  ! extrapolation
            call BC_Extrapolation ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area, x400_ )
            if ( bc_s400(idx) > 0 ) bc_x400(bc_s400(idx)) = x400_   ! the gas entering (MOSE_open Note_400_Entering)
          case (1001) ! manifold mean connection: mass-flux inflow (mach=-10) with the
                      ! per-substage (T0, g, pstat) scalars written into bc_t0/bc_p0/bc_pamb
                      ! by BC_Manifold_Update; static params preset in Setup_BC_Device.
                      ! Mirrors the host BC_Fluxes case(1001) -> BC_Inflow_Outflow call.
            call BC_Inflow_Outflow ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area, &
                                         bc_tvec(:,idx), bc_mach(idx), bc_t0(idx), bc_p0(idx), &
                                         bc_relfac(idx), bc_alpha(idx), bc_beta(idx), bc_pamb(idx), &
                                         bc_ci(:,idx), bc_rans(1:max(nrans,1),idx), ierr )
            ! NB: host case(1001) has NO symmetry fallback on ierr==1 (adds no flux) -- mirror that.
        end select
        ! MOSE_open 1.0.0 (5092eb2): with k in the total energy (stress_dev = 2) the -2/3 rho k of the boundary cell acts on
        ! the open faces (400-408, 410, 420, 501) as a pressure; one call site for all of them
        if (stress_dev == 2) then
          if (bc_typ(idx) == 4 .or. bc_typ(idx) == 11 .or. bc_typ(idx) == 22 .or. bc_typ(idx) == 24 .or. &
              bc_typ(idx) == 25 .or. bc_typ(idx) == 667 .or. bc_typ(idx) == 1001) &
            call BC_Open_Turbulent_Stress ( PWARG, r, nb1_, nb2_, nb3_, Im, Jm, Km, Fm, normal, area )
        end if

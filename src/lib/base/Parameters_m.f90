module MOSE_Parameters_m

  implicit none

  integer, parameter            :: hlen=1024
  integer, parameter            :: llen=200
  integer, parameter            :: clen=20
  character(clen)               :: codename = 'MOSE'

  !> The flow-direction token 'normal' of an inlet record of the MOSE_open dialect: alpha or beta is stored as
  !> DIR_NORMAL = huge(1.0), as MOSE_open parse_dir_tok does, and a closure recognises it as >= DIR_NORMAL_MIN
  !> (MOSE_open Is_Normal_Dir, 80df4ec).
  integer,     parameter, private :: rk_ = selected_real_kind(15, 307)
  real(rk_),   parameter          :: DIR_NORMAL     = huge(1.0_rk_)
  real(rk_),   parameter          :: DIR_NORMAL_MIN = 0.5_rk_ * huge(1.0_rk_)

  integer, dimension(6,3), parameter ::  guide  = reshape((/ 1, 0, 0, &
                                                            -1, 0, 0, &
                                                             0, 1, 0, &
                                                             0,-1, 0, &
                                                             0, 0, 1, &
                                                             0, 0,-1 /), shape(guide), order=(/2,1/) )


end module MOSE_Parameters_m

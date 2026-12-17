module MOSE_Lib_Limiters
  use, intrinsic :: iso_fortran_env, only : I4 => int32, R8 => real64
  implicit none
  private
  public :: assign_limiter
  public :: rlimiter_MINMOD   ! exposed for the devirtualized device convective flux
  public :: rlimiter      ! the device limiter dispatch (lim_dev = 1 minmod, 2 vanleer, 3 vanalbada, 4 mc, 5 superbee)
  public :: rlimiter_b    ! the same with the bounds cx, cy of MOSE_open 1836d7d (faces between cells of any lengths)

  logical, public :: SD_space_order
  !> Read inside the device convective flux (`if (SD_space_order)`); make it
  !> device-resident. Synced at the end of Assign_Limiter.
  !$acc declare create(SD_space_order)

  !> The limiter id of the device kernels (rlimiter): 1 Min-Mod, 2 Van Leer, 3 Van Albada, 4 MC, 5 Super-Bee,
  !> 6 first order; 0 = a limiter the device kernels do not have (Assign_RS stops).
  integer, public :: lim_dev = 0
  !$acc declare create(lim_dev)

contains

  subroutine Assign_Limiter(limiter_word)
    implicit none
    character(len=*), intent(inout) :: limiter_word

    lim_dev = 0
    if ( limiter_word(len_trim(limiter_word)-1:len_trim(limiter_word)) == 'SD' ) then
      limiter_word = trim(limiter_word(1:len_trim(limiter_word)-3))
      SD_space_order = .true.
    else
      SD_space_order = .false.
    endif

    select case (limiter_word)
      case ('IORD')
        lim_dev = 6   ! first order on the device: zero slope (rlimiter case 6)
      case ('MINMOD','MinMod','Min-Mod')
        limiter_word = 'Min-Mod'
        lim_dev = 1   ! device-supported limiter
      case ('VANLEER','VanLeer','Van Leer')
        limiter_word = 'Van Leer'
        lim_dev = 2
      case ('VANALBADA','VanAlbada','Van Albada')
        limiter_word = 'Van Albada'
        lim_dev = 3
      case ('MC')
        limiter_word = 'MC'
        lim_dev = 4
      case ('LIMO3')
        limiter_word = 'LIMO3'
      case ('SUPERBEE','Super-Bee','Super Bee')
        limiter_word = 'Super-Bee'
        lim_dev = 5
      case default
        limiter_word = 'IORD'
    end select

    if (SD_space_order) limiter_word = trim(limiter_word)//' with shock detection'

    !$acc update device(SD_space_order, lim_dev)

  end subroutine Assign_Limiter

  !> The device limiter with the two bounds of MOSE_open 1836d7d (Lib_Limiters.f90, 28/10/2026): the limited slope phi(r)*x
  !> of a cell from the slopes x and y across its two faces along a grid line, r = y/x, with phi bounded for r > 0 by cx and
  !> by cy*r, so that the limited slope is at most cx*|x| and, up to the 1d-30 added to x in ru, cy*|y|. The caller passes
  !> the ratios of the distances between the centres to the half length of the cell (Reconstruction of MOSE_open): the
  !> value of the cell at the face then lies between the cell and the neighbour across it on a line of cells of any
  !> lengths. On a line of equal cells the bounds are exactly 2, which no limiter exceeds: the slope is the limiter's own,
  !> bit for bit. Min-Mod (slope at most |x| and |y|) and first order take no bound. Van Albada, whose phi is not zero for
  !> r < 0, takes them for r > 0 only.
  pure function rlimiter_b(lim, x, y, cx, cy) result(result)
    !$acc routine seq
    use, intrinsic :: iso_fortran_env, only : I4 => int32, R8 => real64
    implicit none
    integer,  intent(in) :: lim
    real(R8), intent(in) :: x, y, cx, cy
    real(R8) :: ru, phi, result
    select case (lim)
    case (1)   ! Min-Mod: the statements of rlimiter_MINMOD (bit-identical), no bound
      result = 0.d0
      if (x*y<0.d0) return
      result = x
      if (abs(x)>abs(y)) result = y
    case (2)   ! Van Leer (rlimiter_VANLEER)
      ru = y/(x + 1d-30)
      phi = (ru+abs(ru))/(1d0+abs(ru))
      phi = min(phi,cx,max(cy*ru,0d0))
      result = phi*x
    case (3)   ! Van Albada (rlimiter_VANALBADA): the bounds for ru > 0 only
      ru = y/(x+1d-30)
      phi = (ru*ru+ru)/(1d0+ru*ru)
      if (ru>0d0) phi = min(phi,cx,cy*ru)
      result = phi*x
    case (4)   ! MC (rlimiter_MC)
      ru = y/(x+1d-30)
      phi = max(0d0, min(2d0*ru, 0.5d0*(1d0+ru), 2d0))
      phi = min(phi,cx,max(cy*ru,0d0))
      result = phi*x
    case (5)   ! Super-Bee (rlimiter_SB)
      ru = y/(x+1d-30)
      phi = max(0d0, min(2d0*ru,1d0), min(ru,2d0))
      phi = min(phi,cx,max(cy*ru,0d0))
      result = phi*x
    case default   ! 6 = IORD (first order): zero slope
      result = 0d0
    end select
  end function rlimiter_b

  !> The device limiter: one function dispatched by lim_dev (acc routine for the OpenACC BC kernels and the host side of
  !> the device build; the CUF convective kernels carry their own copy rlimiter_d). Case 1 is rlimiter_MINMOD verbatim.
  !> Without bounds: the limiter of a line of equal cells, that is rlimiter_b with cx = cy = 2 (MOSE_open 1836d7d passes
  !> 2, 2 at the symmetry and wall faces and at the supersonic inflows of 405 and 420, whose ghost cell is the mirror image
  !> of the cell or the inflow state; those bounds change no slope).
  pure function rlimiter(lim, x, y) result(result)
    !$acc routine seq
    use, intrinsic :: iso_fortran_env, only : I4 => int32, R8 => real64
    implicit none
    integer,  intent(in) :: lim
    real(R8), intent(in) :: x, y
    real(R8) :: ru, phi, result
    select case (lim)
    case (1)   ! Min-Mod: the statements of rlimiter_MINMOD (bit-identical)
      result = 0.d0
      if (x*y<0.d0) return
      result = x
      if (abs(x)>abs(y)) result = y
    case (2)   ! Van Leer (rlimiter_VANLEER)
      ru = y/(x + 1d-30)
      phi = (ru+abs(ru))/(1d0+abs(ru))
      result = phi*x
    case (3)   ! Van Albada (rlimiter_VANALBADA)
      ru = y/(x+1d-30)
      phi = (ru*ru+ru)/(1d0+ru*ru)
      result = phi*x
    case (4)   ! MC (rlimiter_MC: maxval/minval of the same values)
      ru = y/(x+1d-30)
      phi = max(0d0, min(2d0*ru, 0.5d0*(1d0+ru), 2d0))
      result = phi*x
    case (5)   ! Super-Bee (rlimiter_SB)
      ru = y/(x+1d-30)
      phi = max(0d0, min(2d0*ru,1d0), min(ru,2d0))
      result = phi*x
    case default   ! 6 = IORD (first order): zero slope
      result = 0d0
    end select
  end function rlimiter

  !> Min-Mod flux limiter
  pure function rlimiter_MINMOD(x,y) result(result)
    !$acc routine seq
    use, intrinsic :: iso_fortran_env, only : I4 => int32, R8 => real64
    implicit none
    real(R8), intent(in) :: x, y
    real(R8) :: ru
    real(R8) :: phi
    real(R8) :: result
    
    result = 0.d0
    if (x*y<0.d0) return
    result = x
    if (abs(x)>abs(y)) result = y

  end function rlimiter_MINMOD

end module MOSE_Lib_Limiters
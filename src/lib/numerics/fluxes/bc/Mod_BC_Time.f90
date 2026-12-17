module MOSE_Mod_BC_Time
  implicit none
  private

  type, public :: time_bc_type
    logical              :: exists=.false.
    logical              :: periodic=.false.
    character(len=5)     :: name
    integer              :: n
    real(8), allocatable :: time(:), var(:)
  contains
    procedure, pass(self) :: initialize
    procedure, pass(self) :: update
  end type time_bc_type

contains

subroutine initialize(self,file,bar)
  !> As MOSE_open 1.0.0 (Series_Data_m.f90 initialize): one (time, value) pair per line, blank lines and the
  !> 'periodic' line are not pairs; a file that cannot be opened, without pairs, with a value that is not finite or with times
  !> that decrease stops the run at set-up, with the name of the file (before: a missing table ran with no table, times
  !> that decrease ran, BCInput «missing», «decreasing»). bar: the values in bar (the GPU dialect), multiplied by 1e5;
  !> the MOSE_open dialect reads its tables in Pa.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use MOSE_Mod_MPI, only: mpi_abort_all
  implicit none
  class(time_bc_type), intent(inout) :: self
  character(len=*), intent(in)     :: file
  logical, intent(in)              :: bar
  character(len=256)               :: line
  character(len=512)               :: msg
  integer :: ios, i
  integer :: UnitFree

  self%exists = .true.
  self%n = 0

  open(newunit=UnitFree, file = trim(file), status = 'OLD', action = 'READ', form = 'FORMATTED', iostat=ios)
  if (ios /= 0) call mpi_abort_all('[ERROR] Time table '//trim(file)//': the file cannot be opened')
  do
    read(UnitFree,'(A)',iostat=ios) line
    if (ios /= 0) exit
    if (index(line, 'periodic') > 0) then
      self%periodic = .true.
    elseif (len_trim(line) > 0) then
      self%n = self%n + 1
    endif
  enddo
  if (self%n < 1) call mpi_abort_all('[ERROR] Time table '//trim(file)//': no (time, value) pair in the file')
  rewind(UnitFree)
  allocate(self%time(1:self%n))
  allocate(self%var(1:self%n))
  i = 0
  do while (i < self%n)
    read(UnitFree,'(A)',iostat=ios) line
    if (ios /= 0) exit
    if (index(line, 'periodic') > 0 .or. len_trim(line) == 0) cycle
    i = i + 1
    read(line,*,iostat=ios) self%time(i), self%var(i)
    if (ios /= 0) then
      write(msg,'(A,I0,A)') '[ERROR] Time table '//trim(file)//', pair ', i, ': the line is not a time and a value'
      call mpi_abort_all(trim(msg))
    endif
    if (.not. ieee_is_finite(self%time(i)) .or. .not. ieee_is_finite(self%var(i))) then
      write(msg,'(A,I0,A)') '[ERROR] Time table '//trim(file)//', pair ', i, ': a value that is not finite (NaN or infinity)'
      call mpi_abort_all(trim(msg))
    endif
  enddo
  close(UnitFree)
  ! update interpolates between consecutive times: they must not decrease (two equal times make a jump)
  if (self%n > 1) then
    if (any(self%time(2:) < self%time(:self%n-1))) &
      call mpi_abort_all('[ERROR] Time table '//trim(file)//': the times decrease')
  endif

  if (bar) self%var = self%var*1d+5

end subroutine initialize


pure function update(self,time) result(varout)
  implicit none
  class(time_bc_type), intent(in) :: self
  real(8), intent(in)  :: time
  real(8)              :: varout
  real(8)              :: period, t_
  integer              :: i

  associate( time_ => self%time , var_ => self%var)
  t_ = time
  if (self%periodic) then
    period = time_(self%n) - time_(1)
    if (period > 0d0) t_ = time_(1) + modulo(t_ - time_(1), period)
  endif

  ! As MOSE_open 1.0.0: at or before the first instant the first value, after the last instant the last value (a table
  ! that starts after the start of the run had no value before its first time: BCInput «late»)
  if (t_ <= time_(1)) then
      varout = var_(1)
      return
  endif

  do i = 2, size(time_)
    if (t_>time_(i-1) .and. t_<=time_(i)) then
      varout = (var_(i)-var_(i-1))/(time_(i)-time_(i-1))*(t_-time_(i-1))+var_(i-1)
      return
    endif
  enddo
  varout = var_(size(var_))
  endassociate

end function update

end module MOSE_Mod_BC_Time
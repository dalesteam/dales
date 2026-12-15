!> Implementation of the 2D FFT type using the FFTPACK backend.
module modfft2d_fftpack_t

  use fortran_support, only: finish
  use fftnew,          only: rfftf, rfftb, rffti
  use modfft2d_t,      only: fft2d_t, FORWARD_FFT, BACKWARD_FFT
  use modprecision,    only: pois_r, int32
  use modmpiinterface, only: mpi_comm
  use modtranspose,    only: transposer_t
  use modtimer,        only: timer_tic, timer_toc

  implicit none

  private

  character(len=*), parameter :: modname = 'modfft2d_fftpack_t'

  public :: fft2d_fftpack_t

  !> Implementation of the FFT type using the FFTPACK backend.
  type, extends(fft2d_t) :: fft2d_fftpack_t
    private
    integer :: size_x  !< Size of the FFT in the x-direction.
    integer :: size_y  !< Size of the FFT in the y-direction.
    integer :: n_fft_x !< Number of FFTs to perform in the x-direction.
    integer :: n_fft_y !< Number of FFTs to perform in the y-direction.

    real(pois_r), allocatable :: work_x(:) !< Workspace for the FFT in the x-direction.
    real(pois_r), allocatable :: work_y(:) !< Workspace for the FFT in the y-direction.
    ! Note: the same workspace cannot be used for both transforms as FFTPACK stores some coefficients in the workspaces.

    type(transposer_t) :: transposer !< Transposer engine that will transpose data between FFT's.

    real(pois_r), pointer :: data(:) => null() !< Pointer to the data to be transformed.
  contains
    procedure :: init => fftpack2d_init
    procedure :: exec => fftpack2d_exec
    procedure :: finalize => fftpack2d_finalize
  end type fft2d_fftpack_t

contains

  !> Compute the required size of the workspace for FFTPACK for a given signal length.
  function get_worksize(fft_size) result(worksize)

    integer, intent(in) :: fft_size !< Signal length.

    integer :: worksize !< Required size of the workspace (number of elements).

    worksize = 2 * fft_size + 15

  end function get_worksize

  !! Initialize an FFT with the FFTPACK backend.
  subroutine fftpack2d_init(this, grid_sizes, nh, lperiodic, pgrid_sizes, pgrid_idx, comm, input)

    class(fft2d_fftpack_t), intent(inout) :: this

    integer,               intent(in) :: grid_sizes(3)  !< Sizes of the grid in x y and z directions.
    type(mpi_comm),        intent(in) :: comm           !< MPI communicator for the process grid.
    integer,               intent(in) :: nh             !< Number of halo cells.
    logical,               intent(in) :: lperiodic(5)   !< Periodicity of the grid in each direction.
    integer,               intent(in) :: pgrid_sizes(2) !< Sizes of the process grid in x and y directions.
    integer,               intent(in) :: pgrid_idx(2)   !< Coordinates of the process in the process grid.
    real(pois_r), target,  intent(in) :: input(:)       !< Pointer to the input data.

    character(len=*), parameter :: routine = modname//'//fftpack_init'

    integer :: iony, jonx, konx

    if (.not. any(lperiodic)) then
      call finish(routine, 'non-periodic boundary conditions are not supported with FFTPACK. Change solver_id')
    end if

    this%size_x = grid_sizes(1)
    this%size_y = grid_sizes(2)

    iony = grid_sizes(1) / pgrid_sizes(2)
    if (mod(grid_sizes(1), pgrid_sizes(2)) /= 0) iony = iony + 1
    jonx = grid_sizes(2) / pgrid_sizes(1)
    if (mod(grid_sizes(2), pgrid_sizes(1)) /= 0) jonx = jonx + 1
    konx = grid_sizes(3) / pgrid_sizes(1)
    if (mod(grid_sizes(3), pgrid_sizes(1)) /= 0) konx = konx + 1

    this%n_fft_x = (grid_sizes(2) / pgrid_sizes(2)) * konx
    this%n_fft_y = iony * konx

    allocate(this%work_x(get_worksize(this%size_x)), &
             this%work_y(get_worksize(this%size_y)))

    call rffti(int(this%size_x, int32), this%work_x)
    call rffti(int(this%size_y, int32), this%work_y)

    this%transposer = transposer_t()

    this%data => input

  end subroutine fftpack2d_init

  !> Execute FFT with the FFTPACK backend.
  subroutine fftpack2d_exec(this, direction)

    class(fft2d_fftpack_t), intent(inout) :: this

    integer, intent(in) :: direction !< Direction of the FFT (FORWARD_FFT or BACKWARD_FFT).

    character(len=*), parameter :: routine = modname//'//fftpack_exec'

    integer :: i, j, k
    integer :: ibatch
    integer :: signal_start

    call timer_tic(routine)

    select case (direction)
      case (FORWARD_FFT)
        call this%transposer%z_to_x(this%data)

        do ibatch = 1, this%n_fft_x
          signal_start = 1 + (ibatch - 1) * this%size_x
          call rfftf(int(this%size_x, int32), this%data(signal_start:), this%work_x)
        end do

        call this%transposer%x_to_y(this%data)
        
        do ibatch = 1, this%n_fft_y
          signal_start = 1 + (ibatch - 1) * this%size_y
          call rfftf(int(this%size_y, int32), this%data(signal_start:), this%work_y)
        end do

        call this%transposer%y_to_z(this%data)
      case (BACKWARD_FFT)
        call this%transposer%z_to_y(this%data)

        do ibatch = 1, this%n_fft_y
          signal_start = 1 + (ibatch - 1) * this%size_y
          call rfftb(int(this%size_y, int32), this%data(signal_start:), this%work_y)
        end do

        call this%transposer%y_to_x(this%data)

        do ibatch = 1, this%n_fft_x
          signal_start = 1 + (ibatch - 1) * this%size_x
          call rfftb(int(this%size_x, int32), this%data(signal_start:), this%work_x)
        end do

        call this%transposer%x_to_z(this%data)
      case default
        call finish(routine, 'Invalid FFT direction')
    end select

    call timer_toc(routine)

  end subroutine fftpack2d_exec

  !> Finalize the FFTPACK backend.
  subroutine fftpack2d_finalize(this)

    class(fft2d_fftpack_t), intent(inout) :: this

    character(len=*), parameter :: routine = modname//'//fftpack_finalize'

    deallocate(this%work_x, this%work_y)

  end subroutine fftpack2d_finalize

end module modfft2d_fftpack_t
!> Provides a factory method for creating FFT plans.
submodule(modfft2d_t) submodfft_factory

  use fortran_support,    only: finish
  use modfft2d_cufft_t,   only: fft2d_cufft_t
  use modfft2d_fftpack_t, only: fft2d_fftpack_t
  use modfft2d_fftw_t,    only: fft2d_fftw_t

  implicit none

  character(len=*), parameter :: modname = 'submodfft_factory'

contains

  !> Create and initialize an FFT plan.
  !!
  !! @param[inout] object Allocatable object of type fft_t to be created.
  !! @param[in] backend_id ID of the FFT backend to use.
  !! @param[in] direction Direction of the FFT (FORWARD_FFT or BACKWARD_FFT).
  !! @param[in] size Size of the FFT.
  !! @param[in] nbatch Number of FFTs to perform in a batch.
  !! @param[in] in Input data.
  !! @param[in] out Output data.
  module subroutine fft2d_make_plan(object, backend_id, grid_sizes, nh, lperiodic, pgrid_sizes, pgrid_idx, comm, input)

    class(fft2d_t), allocatable, intent(inout) :: object

    integer, intent(in) :: backend_id
    integer, intent(in) :: grid_sizes(3)
    integer, intent(in) :: nh
    logical, intent(in) :: lperiodic(5)
    integer, intent(in) :: pgrid_sizes(2)
    integer, intent(in) :: pgrid_idx(2) !< Coordinates of the process in the process grid.
    type(mpi_comm), intent(in) :: comm
    real(pois_r), target, intent(in) :: input(:)

    character(len=*), parameter :: routine = modname//'/fft_make_plan'

    if (allocated(object)) deallocate(object)

    select case(backend_id)
      case (0)
        allocate(fft2d_fftpack_t :: object)
      case (100)
        allocate(fft2d_fftw_t :: object)
      case (200)
        allocate(fft2d_cufft_t :: object)
      case default
        call finish(routine, 'Unknown FFT backend ID')
    end select

    call object%init(grid_sizes, nh, lperiodic, pgrid_sizes, pgrid_idx, comm, input)

  end subroutine fft2d_make_plan

end submodule submodfft_factory
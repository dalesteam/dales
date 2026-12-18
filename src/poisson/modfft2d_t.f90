module modfft2d_t

  use modprecision, only: pois_r
  use modmpiinterface, only: mpi_comm

  implicit none

  private

  public :: fft2d_t
  public :: FORWARD_FFT
  public :: BACKWARD_FFT
  public :: fft2d_make_plan

  integer, parameter :: FORWARD_FFT = 1
  integer, parameter :: BACKWARD_FFT = -1

  !> Abstract type for FFT implementations. Executes batched 1D FFTs.
  type, abstract :: fft2d_t
  contains
    !> Constructor.
    procedure(fft2d_init), deferred :: init
    !> Execute the FFT.
    procedure(fft2d_exec), deferred :: exec
    !> Destructor.
    procedure(fft2d_finalize), deferred :: finalize
  end type fft2d_t

  abstract interface
    !> Initialize an FFT.
    !!
    !! @param[in] direction Direction of the FFT (FORWARD_FFT or BACKWARD_FFT).
    !! @param[in] size Size of the FFT.
    !! @param[in] nbatch Number of FFTs to perform in a batch.
    !! @param[in] in Input data.
    !! @param[out] out Output data.
    subroutine fft2d_init(this, grid_sizes, nh, lperiodic, pgrid_sizes, pgrid_idx, comm, input)
      import :: fft2d_t, mpi_comm, pois_r
      class(fft2d_t), intent(inout) :: this
      integer, intent(in) :: grid_sizes(3)
      integer, intent(in) :: nh
      logical, intent(in) :: lperiodic(5)
      integer, intent(in) :: pgrid_sizes(2)
      integer, intent(in) :: pgrid_idx(2) !< Coordinates of the process in the process grid.
      type(mpi_comm), intent(in) :: comm
      real(pois_r), target, intent(in) :: input(:)
    end subroutine fft2d_init

    !> Execute the FFT.
    subroutine fft2d_exec(this, direction)
      import :: fft2d_t, pois_r
      class(fft2d_t), intent(inout) :: this
      integer, intent(in) :: direction !< Direction of the FFT (FORWARD_FFT or BACKWARD_FFT).
    end subroutine fft2d_exec

    !> Finalize the FFT.
    subroutine fft2d_finalize(this)
      import :: fft2d_t
      class(fft2d_t), intent(inout) :: this
    end subroutine fft2d_finalize

  end interface

  interface
    !> Create and initialize an FFT plan.
    !!
    !! @param[inout] object Allocatable object of type fft2d_t to be created.
    !! @param[in] backend_id ID of the FFT backend to use.
    !! @param[in] grid_sizes Size of the grid.
    !! @param[in] nh Number of harmonics.
    !! @param[in] grid_offsets Offset of the grid.
    !! @param[in] comm MPI communicator.
    !! @param[in] input Input data.
    !! @param[in] output Output data.
    module subroutine fft2d_make_plan(object, backend_id, grid_sizes, nh, lperiodic, pgrid_sizes, pgrid_idx, comm, input)
      class(fft2d_t), allocatable, intent(inout) :: object
      integer, intent(in) :: backend_id
      integer, intent(in) :: grid_sizes(3)
      integer, intent(in) :: nh
      logical, intent(in) :: lperiodic(5)
      integer, intent(in) :: pgrid_sizes(2)
      integer, intent(in) :: pgrid_idx(2)
      type(mpi_comm), intent(in) :: comm
      real(pois_r), target, intent(in) :: input(:)
    end subroutine fft2d_make_plan
  end interface

end module modfft2d_t
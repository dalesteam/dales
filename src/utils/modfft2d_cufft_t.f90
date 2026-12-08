!> cuFFT backend for 2D FFT operations.
module modfft2d_cufft_t

#ifdef USE_CUDA
  use cufft
#endif
  use fortran_support, only: finish
  use modfft2d_t,      only: fft2d_t, FORWARD_FFT, BACKWARD_FFT
  use modmpiinterface, only: mpi_comm
  use modprecision,    only: pois_r
  use modtranspose,    only: transposer_t

  implicit none

  private

  character(len=*), parameter :: modname = 'modfft2d_cufft_t'

  public :: fft2d_cufft_t

  !> Implementation of the 2D FFT type using the cuFFT backend.
  !!
  !! The 2D transform is composed of batched 1D transforms in x and y, with transposes in between.
  !! cuFFT works out-of-place between the compact data array and a padded staging buffer, as the
  !! transposer expects unpadded pencils. Sizes must be even.
  type, extends(fft2d_t) :: fft2d_cufft_t
    private
    integer :: size_x   !< Size of the FFT in the x-direction.
    integer :: size_y   !< Size of the FFT in the y-direction.
    integer :: nbatch_x !< Number of FFTs in a batch in the x-direction.
    integer :: nbatch_y !< Number of FFTs in a batch in the y-direction.

    integer :: plan_x_fwd = 0 !< cuFFT plan handle for the forward FFT in x.
    integer :: plan_x_bwd = 0 !< cuFFT plan handle for the backward FFT in x.
    integer :: plan_y_fwd = 0 !< cuFFT plan handle for the forward FFT in y.
    integer :: plan_y_bwd = 0 !< cuFFT plan handle for the backward FFT in y.

    type(transposer_t) :: transposer !< Transposer engine that will transpose data between FFT's.

    real(pois_r), allocatable :: scratch(:) !< Staging buffer for the padded complex cuFFT data.
    real(pois_r), pointer :: data(:) => null()
  contains
    procedure :: init => cufft2d_init
    procedure :: exec => cufft2d_exec
    procedure :: finalize => cufft2d_finalize
  end type fft2d_cufft_t

contains

  !> Initialize a 2D FFT with the cuFFT backend.
  !!
  !! The input array is assumed to be allocated on the GPU already.
  subroutine cufft2d_init(this, grid_sizes, nh, pgrid_sizes, pgrid_idx, comm, input)

    class(fft2d_cufft_t), intent(inout) :: this

    integer,              intent(in) :: grid_sizes(3)
    integer,              intent(in) :: nh
    integer,              intent(in) :: pgrid_sizes(2)
    integer,              intent(in) :: pgrid_idx(2) !< Coordinates of the process in the process grid.
    type(mpi_comm),       intent(in) :: comm
    real(pois_r), target, intent(in) :: input(:)

    character(len=*), parameter :: routine = modname//'/cufft2d_init'

#ifdef USE_CUDA
    integer :: iony, konx, jmax
    integer :: istat

    if (any(grid_sizes <= 0)) call finish(routine, 'FFT grid sizes must be positive')
    if (mod(grid_sizes(1), 2) /= 0 .or. mod(grid_sizes(2), 2) /= 0) then
      call finish(routine, 'The cuFFT backend requires an even number of grid points in x and y')
    end if

    this%size_x = grid_sizes(1)
    this%size_y = grid_sizes(2)

    iony = grid_sizes(1) / pgrid_sizes(2)
    if (mod(grid_sizes(1), pgrid_sizes(2)) /= 0) iony = iony + 1
    konx = grid_sizes(3) / pgrid_sizes(1)
    if (mod(grid_sizes(3), pgrid_sizes(1)) /= 0) konx = konx + 1
    jmax = grid_sizes(2) / pgrid_sizes(2)

    ! x-pencils: data(itot, jmax, konx); y-pencils: data(jtot, konx, iony)
    this%nbatch_x = jmax * konx
    this%nbatch_y = konx * iony

    ! TODO transposer: implement padding
    this%transposer = transposer_t(2, 2)

    this%data => input

    ! Each signal occupies n + 2 reals in the staging buffer (n / 2 + 1 complex coefficients).
    allocate(this%scratch(max((this%size_x + 2) * this%nbatch_x, (this%size_y + 2) * this%nbatch_y)))
    this%scratch = 0

    call make_plan(this%plan_x_fwd, this%size_x, this%nbatch_x, .true.)
    call make_plan(this%plan_x_bwd, this%size_x, this%nbatch_x, .false.)
    call make_plan(this%plan_y_fwd, this%size_y, this%nbatch_y, .true.)
    call make_plan(this%plan_y_bwd, this%size_y, this%nbatch_y, .false.)

#else
    call finish(routine, "DALES was not compiled with CUDA support")
#endif

    !$acc enter data copyin(this, this%scratch, this%transposer%workspace)

  end subroutine cufft2d_init

#ifdef USE_CUDA
  !> Create an out-of-place plan for batched, contiguous 1D real-to-complex (or complex-to-real) transforms.
  subroutine make_plan(plan, n, nbatch, forward)

    integer, intent(out) :: plan

    integer, intent(in) :: n       !< Size of the FFT.
    integer, intent(in) :: nbatch  !< Number of FFTs to perform in a batch.
    logical, intent(in) :: forward !< Forward (real-to-complex) or backward (complex-to-real).

    character(len=*), parameter :: routine = modname//'/make_plan'

    integer           :: istat
    integer           :: nphi ! Number of complex coefficients
    character(len=64) :: msg

    nphi = n / 2 + 1

    if (forward) then
#if POIS_PRECISION == 32
      istat = cufftPlanMany(plan, 1, n, n, 1, nphi * 2, nphi, 1, nphi, CUFFT_R2C, nbatch)
#else
      istat = cufftPlanMany(plan, 1, n, n, 1, nphi * 2, nphi, 1, nphi, CUFFT_D2Z, nbatch)
#endif
    else
#if POIS_PRECISION == 32
      istat = cufftPlanMany(plan, 1, n, nphi, 1, nphi, n, 1, nphi * 2, CUFFT_C2R, nbatch)
#else
      istat = cufftPlanMany(plan, 1, n, nphi, 1, nphi, n, 1, nphi * 2, CUFFT_Z2D, nbatch)
#endif
    end if

    if (istat /= 0) then
      write(msg, *) "cuFFT returned non-zero exit code: ", istat
      call finish(routine, msg)
    end if

  end subroutine make_plan
#endif

  !> Execute the 2D FFT with the cuFFT backend.
  subroutine cufft2d_exec(this, direction)

    class(fft2d_cufft_t), intent(inout) :: this

    integer, intent(in) :: direction !< Direction of the FFT (FORWARD_FFT or BACKWARD_FFT).

    character(len=*), parameter :: routine = modname//'/cufft2d_exec'

    integer :: ibatch, batch_offset
    integer :: istat

#ifdef USE_CUDA
    select case (direction)
      case (FORWARD_FFT)
        call this%transposer%z_to_x(this%data)

        !$acc host_data use_device(this%data)
        !$omp target data use_device_addr(this%data)
#if POIS_PRECISION == 32
        istat = cufftExecR2C(this%plan_x_fwd, this%data, this%data) 
#else
        istat = cufftExecD2Z(this%plan_x_fwd, this%data, this%data) 
#endif
        !$acc end host_data
        !$omp end target data

        !$acc parallel loop default(present)
        !$omp target teams loop
        do ibatch = 0, this%nbatch_x - 1
          batch_offset = ibatch * (this%size_x + 2)
          this%data(2 + batch_offset) = this%data(this%size_x + 1 + batch_offset)
        end do

        call this%transposer%x_to_y(this%data)

        !$acc host_data use_device(this%data)
        !$omp target data use_device_addr(this%data)
#if POIS_PRECISION == 32
        istat = cufftExecR2C(this%plan_y_fwd, this%data, this%data) 
#else
        istat = cufftExecD2Z(this%plan_y_fwd, this%data, this%data) 
#endif
        !$acc end host_data
        !$omp end target data

        !$acc parallel loop default(present)
        !$omp target teams loop
        do ibatch = 0, this%nbatch_y - 1
          batch_offset = ibatch * (this%size_y + 2)
          this%data(2 + batch_offset) = this%data(this%size_y + 1 + batch_offset)
        end do

        call this%transposer%y_to_z(this%data)
      case (BACKWARD_FFT)
        call this%transposer%z_to_y(this%data)

        !$acc parallel loop default(present)
        !$omp target teams loop
        do ibatch = 0, this%nbatch_y - 1
          batch_offset = ibatch * (this%size_y + 2)
          this%data(this%size_y + 1 + batch_offset) = this%data(2 + batch_offset)
          this%data(2 + batch_offset) = 0
        end do

        !$acc host_data use_device(this%data)
        !$omp target data use_device_addr(this%data)
#if POIS_PRECISION == 32
        istat = cufftExecC2R(this%plan_y_bwd, this%data, this%data) 
#else
        istat = cufftExecZ2D(this%plan_y_bwd, this%data, this%data) 
#endif
        !$acc end host_data
        !$omp end target data

        call this%transposer%y_to_x(this%data)

        !$acc parallel loop default(present)
        !$omp target teams loop
        do ibatch = 0, this%nbatch_x - 1
          batch_offset = ibatch * (this%size_x + 2)
          this%data(this%size_x + 1 + batch_offset) = this%data(2 + batch_offset)
          this%data(2 + batch_offset) = 0
        end do

        !$acc host_data use_device(this%data)
        !$omp target data use_device_addr(this%data)
#if POIS_PRECISION == 32
        istat = cufftExecC2R(this%plan_x_bwd, this%data, this%data) 
#else
        istat = cufftExecZ2D(this%plan_x_bwd, this%data, this%data) 
#endif
        !$acc end host_data
        !$omp end target data

        call this%transposer%x_to_z(this%data)
      case default
        call finish(routine, 'Invalid FFT direction')
    end select
#endif

  end subroutine cufft2d_exec

#ifdef USE_CUDA
  !> Execute a real-to-complex cuFFT plan. Both arrays are assumed to be allocated on GPU already.
  subroutine exec_r2c(plan, in, out)

    integer,      intent(in)    :: plan
    real(pois_r), intent(inout) :: in(:)
    real(pois_r), intent(inout) :: out(:)

    character(len=*), parameter :: routine = modname//'/exec_r2c'

    integer           :: istat
    character(len=64) :: msg

    !$acc host_data use_device(in, out)
    !$omp target data use_device_addr(in, out)
#if POIS_PRECISION == 32
    istat = cufftExecR2C(plan, in, out)
#else
    istat = cufftExecD2Z(plan, in, out)
#endif
    !$acc end host_data
    !$omp end target data

    if (istat /= 0) then
      write(msg, *) "cuFFT returned non-zero exit code: ", istat
      call finish(routine, msg)
    end if

  end subroutine exec_r2c

  !> Execute a complex-to-real cuFFT plan. Both arrays are assumed to be allocated on GPU already.
  subroutine exec_c2r(plan, in, out)

    integer,      intent(in)    :: plan
    real(pois_r), intent(inout) :: in(:)
    real(pois_r), intent(inout) :: out(:)

    character(len=*), parameter :: routine = modname//'/exec_c2r'

    integer           :: istat
    character(len=64) :: msg

    !$acc host_data use_device(in, out)
    !$omp target data use_device_addr(in, out)
#if POIS_PRECISION == 32
    istat = cufftExecC2R(plan, in, out)
#else
    istat = cufftExecZ2D(plan, in, out)
#endif
    !$acc end host_data
    !$omp end target data

    if (istat /= 0) then
      write(msg, *) "cuFFT returned non-zero exit code: ", istat
      call finish(routine, msg)
    end if

  end subroutine exec_c2r

#endif

  !> Destroy the cuFFT plans and free resources.
  subroutine cufft2d_finalize(this)

    class(fft2d_cufft_t), intent(inout) :: this

    character(len=*), parameter :: routine = modname//'/cufft2d_finalize'

#ifdef USE_CUDA
    call destroy_plan(this%plan_x_fwd)
    call destroy_plan(this%plan_x_bwd)
    call destroy_plan(this%plan_y_fwd)
    call destroy_plan(this%plan_y_bwd)

    if (allocated(this%scratch)) then
      !$acc exit data delete(this%scratch)
      !$omp target exit data map(delete: this%scratch)
      deallocate(this%scratch)
    end if
#endif

    this%data => null()

  end subroutine cufft2d_finalize

#ifdef USE_CUDA
  !> Destroy a cuFFT plan and reset the handle.
  subroutine destroy_plan(plan)

    integer, intent(inout) :: plan

    character(len=*), parameter :: routine = modname//'/destroy_plan'

    integer           :: istat
    character(len=64) :: msg

    if (plan /= 0) then
      istat = cufftDestroy(plan)

      if (istat /= 0) then
        write(msg, *) "cuFFT returned non-zero exit code: ", istat
        call finish(routine, msg)
      end if

      plan = 0
    end if

  end subroutine destroy_plan
#endif

end module modfft2d_cufft_t

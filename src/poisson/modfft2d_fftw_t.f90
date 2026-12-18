!> FFTW backend for 2D FFT operations.
module modfft2d_fftw_t

  use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_associated, c_int
#ifdef USE_FFTW
  use modfftw_interface,           only: fftw_plan_many_r2r_if, fftw_execute_r2r_if, &
                                         fftw_destroy_plan, fftwf_destroy_plan, C_FFTW_R2R_KIND, &
                                         FFTW_R2HC, FFTW_HC2R, FFTW_MEASURE, FFTW_REDFT10, &
                                         FFTW_REDFT01
#endif
  use modfft2d_t,                  only: fft2d_t, FORWARD_FFT, BACKWARD_FFT
  use modmpiinterface,             only: mpi_comm
  use modprecision,                only: pois_r
  use modtranspose,                only: transposer_t
  use fortran_support,             only: finish
  use modtimer,                    only: timer_tic, timer_toc

  implicit none

  private

  character(len=*), parameter :: modname = 'modfft_fftw_t'

  public :: fft2d_fftw_t

  !> Implementation of the 2D FFT type using the FFTW backend.
  !!
  !! The 2D transform is composed of batched 1D transforms in x and y, with transposes in between.
  type, extends(fft2d_t) :: fft2d_fftw_t
    private
    integer :: size_x  !< Size of the FFT in the x-direction.
    integer :: size_y  !< Size of the FFT in the y-direction.
    integer :: konx    !< Number of k-levels per process in the x-pencil.
    integer :: iony    !< Number of i-points per process in the y-pencil.
    integer :: konx_me !< Number of k-levels in use on this process in the x-pencil.
    integer :: iony_me !< Number of i-points in use on this process in the y-pencil.

    type(c_ptr) :: plan_x_fwd = c_null_ptr !< FFTW plan for the forward FFT in x.
    type(c_ptr) :: plan_x_bwd = c_null_ptr !< FFTW plan for the backward FFT in x.
    type(c_ptr) :: plan_y_fwd = c_null_ptr !< FFTW plan for the forward FFT in y.
    type(c_ptr) :: plan_y_bwd = c_null_ptr !< FFTW plan for the backward FFT in y.

    type(transposer_t) :: transposer !< Transposer engine that will transpose data between FFT's.

    real(pois_r), pointer :: data(:) => null()
  contains
    procedure :: init => fftw2d_init
    procedure :: exec => fftw2d_exec
    procedure :: finalize => fftw2d_finalize
  end type fft2d_fftw_t

contains

  !> Initialize a 2D FFT with the FFTW backend.
  subroutine fftw2d_init(this, grid_sizes, nh, lperiodic, pgrid_sizes, pgrid_idx, comm, input)

    class(fft2d_fftw_t), intent(inout) :: this

    integer,               intent(in) :: grid_sizes(3)  !< Sizes of the grid in x y and z directions.
    type(mpi_comm),        intent(in) :: comm           !< MPI communicator for the process grid.
    integer,               intent(in) :: nh             !< Number of halo cells.
    logical,               intent(in) :: lperiodic(5)   !< Periodicity of the grid in each direction.
    integer,               intent(in) :: pgrid_sizes(2) !< Sizes of the process grid in x and y directions.
    integer,               intent(in) :: pgrid_idx(2)   !< Coordinates of the process in the process grid.
    real(pois_r), target,  intent(in) :: input(:)       !< Pointer to the input data.

    character(len=*), parameter :: routine = modname//'/fftw2d_init'

#ifdef USE_FFTW
    integer :: iony, konx, jmax

    if (any(grid_sizes <= 0)) call finish(routine, 'FFT grid sizes must be positive')

    this%size_x = grid_sizes(1)
    this%size_y = grid_sizes(2)

    iony = grid_sizes(1) / pgrid_sizes(2)
    if (mod(grid_sizes(1), pgrid_sizes(2)) /= 0) iony = iony + 1
    konx = grid_sizes(3) / pgrid_sizes(1)
    if (mod(grid_sizes(3), pgrid_sizes(1)) /= 0) konx = konx + 1
    jmax = grid_sizes(2) / pgrid_sizes(2)

    this%iony = iony
    this%konx = konx

    ! Some processes may hold fewer (or no) elements if the sizes are not divisible.
    this%konx_me = max(min(konx, grid_sizes(3) - konx * pgrid_idx(1)), 0)
    this%iony_me = max(min(iony, grid_sizes(1) - iony * pgrid_idx(2)), 0)

    this%transposer = transposer_t()

    this%data => input

    ! x-pencils: data(itot, jmax, konx); y-pencils: data(jtot, konx, iony)
    if (lperiodic(1)) then
      this%plan_x_fwd = make_plan(this%data, this%size_x, jmax * konx, FFTW_R2HC)
      this%plan_x_bwd = make_plan(this%data, this%size_x, jmax * konx, FFTW_HC2R)
    else
      this%plan_x_fwd = make_plan(this%data, this%size_x, jmax * konx, FFTW_REDFT10)
      this%plan_x_bwd = make_plan(this%data, this%size_x, jmax * konx, FFTW_REDFT01)
    end if

    if (lperiodic(3)) then
      this%plan_y_fwd = make_plan(this%data, this%size_y, konx * iony, FFTW_R2HC)
      this%plan_y_bwd = make_plan(this%data, this%size_y, konx * iony, FFTW_HC2R)
    else
      this%plan_y_fwd = make_plan(this%data, this%size_y, konx * iony, FFTW_REDFT10)
      this%plan_y_bwd = make_plan(this%data, this%size_y, konx * iony, FFTW_REDFT01)
    end if

    if (.not. (c_associated(this%plan_x_fwd) .and. c_associated(this%plan_x_bwd) .and. &
               c_associated(this%plan_y_fwd) .and. c_associated(this%plan_y_bwd))) then
      call finish(routine, 'Failed to create FFTW plan')
    end if
#else
    call finish(routine, "DALES was not compiled with FFTW support. Please recompile with FFTW enabled.")
#endif

  end subroutine fftw2d_init

#ifdef USE_FFTW
  !> Create an in-place plan for batched, contiguous 1D r2r transforms.
  ! TODO: implement discrete cosine transform
  function make_plan(data, n, nbatch, kind) result(plan)

    real(pois_r), pointer :: data(:)

    integer, intent(in) :: n      !< Size of the FFT.
    integer, intent(in) :: nbatch !< Number of FFTs to perform in a batch.
    integer, intent(in) :: kind   !< FFTW transform kind.

    type(c_ptr) :: plan

    integer(c_int) :: embed(1)
    integer(c_int) :: kinds(1)
    integer(c_int) :: howmany

    embed(1) = n
    kinds(1) = kind
    howmany = nbatch

    plan = fftw_plan_many_r2r_if( &
      rank=1, &
      n=embed, &
      howmany=howmany, &
      in=data, &
      inembed=embed, &
      istride=1, &
      idist=n, &
      out=data, &
      onembed=embed, &
      ostride=1, &
      odist=n, &
      kind=kinds, &
      flags=FFTW_MEASURE &
    )

  end function make_plan
#endif

  !> Execute the 2D FFT with the FFTW backend.
  subroutine fftw2d_exec(this, direction)

    class(fft2d_fftw_t), intent(inout) :: this

    integer, intent(in) :: direction !< Direction of the FFT (FORWARD_FFT or BACKWARD_FFT).

    character(len=*), parameter :: routine = modname//'/fftw2d_exec'

#ifdef USE_FFTW
    real(pois_r), pointer :: p201(:,:,:)

    call timer_tic(routine)

    if (.not. c_associated(this%plan_x_fwd)) call finish(routine, 'FFTW plan is not initialized')

    select case (direction)
      case (FORWARD_FFT)
        call this%transposer%z_to_x(this%data)
        call fftw_execute_r2r_if(this%plan_x_fwd, this%data, this%data)

        call this%transposer%x_to_y(this%data)

        ! Zero the unused part, avoids SIGFPE from the FFT (Debug mode).
        p201(1:this%size_y, 1:this%konx, 1:this%iony) => this%data(1:this%size_y * this%konx * this%iony)
        if (this%konx_me < this%konx) p201(:, this%konx_me+1:, :) = 0
        if (this%iony_me < this%iony) p201(:, :, this%iony_me+1:) = 0

        call fftw_execute_r2r_if(this%plan_y_fwd, this%data, this%data)

        call this%transposer%y_to_z(this%data)
      case (BACKWARD_FFT)
        call this%transposer%z_to_y(this%data)
        call fftw_execute_r2r_if(this%plan_y_bwd, this%data, this%data)

        call this%transposer%y_to_x(this%data)
        call fftw_execute_r2r_if(this%plan_x_bwd, this%data, this%data)

        call this%transposer%x_to_z(this%data)
      case default
        call finish(routine, 'Invalid FFT direction')
    end select

    call timer_toc(routine)
#endif

  end subroutine fftw2d_exec

  !> Finalize the FFTW backend and free resources.
  subroutine fftw2d_finalize(this)

    class(fft2d_fftw_t), intent(inout) :: this

#ifdef USE_FFTW
    call destroy_plan(this%plan_x_fwd)
    call destroy_plan(this%plan_x_bwd)
    call destroy_plan(this%plan_y_fwd)
    call destroy_plan(this%plan_y_bwd)
#endif

    this%data => null()

  end subroutine fftw2d_finalize

#ifdef USE_FFTW
  !> Destroy an FFTW plan and reset the handle.
  subroutine destroy_plan(plan)

    type(c_ptr), intent(inout) :: plan

    if (c_associated(plan)) then
#if POIS_PRECISION == 32
      call fftwf_destroy_plan(plan)
#else
      call fftw_destroy_plan(plan)
#endif
      plan = c_null_ptr
    end if

  end subroutine destroy_plan
#endif

end module modfft2d_fftw_t
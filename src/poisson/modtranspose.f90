!> Transposition routines for Poisson solver.
module modtranspose

  use modglobal,    only: itot, jtot, imax, jmax, kmax, i1, j1, ih, jh
  use modmpi,       only: MPI_ALLTOALL, commrow, commcol, nprocs, nprocx, &
                          nprocy, MPI_REAL4, MPI_REAL8, MPI_DATATYPE, &
                          MPI_IN_PLACE
  use modprecision, only: pois_r, longint
  use modtimer,     only: ltimer, timer_tic, timer_toc

  implicit none

  private

  character(len=*), parameter :: modname = 'modtranspose'

  public :: transposer_t

  interface transposer_t
    procedure :: build_transposer
  end interface transposer_t

  ! Derived type that wraps the transpose routines.
  type :: transposer_t
    !> Pencil dimensions.
    integer :: iony, jonx, konx
    !> Extra elements appended to each contiguous x- and y-pencil (e.g. for in-place real-to-complex FFTs).
    integer :: pad_x = 0, pad_y = 0
    real(pois_r), allocatable :: workspace(:)
  contains
    procedure :: get_buffer_size => transpose_get_buffer_size
    procedure :: z_to_x => transpose_z_to_x
    procedure :: x_to_z => transpose_x_to_z
    procedure :: x_to_y => transpose_x_to_y
    procedure :: y_to_x => transpose_y_to_x
    procedure :: y_to_z => transpose_y_to_z
    procedure :: z_to_y => transpose_z_to_y
  end type transposer_t

  type(MPI_DATATYPE) :: MPI_DTYPE

  ! TODO transposer
  ! 1. loosen coupling to modmpi and modglobal
  ! 2. implement backend for cu/hipDecomp

contains

  !> Initialize transpose object.
  !!
  !! With padding, x-pencils have shape (itot + pad_x, jmax, konx) and y-pencils (jtot + pad_y, konx, iony).
  !! The padding elements are never read or written by the transposes.
  pure function build_transposer(pad_x, pad_y) result(this)

    integer, intent(in), optional :: pad_x !< Padding of the x-pencils (default 0).
    integer, intent(in), optional :: pad_y !< Padding of the y-pencils (default 0).

    type(transposer_t) :: this

    if (present(pad_x)) this%pad_x = pad_x
    if (present(pad_y)) this%pad_y = pad_y

    this%iony = itot / nprocy
    if (mod(itot, nprocy) > 0) this%iony = this%iony + 1

    this%jonx = jtot / nprocx
    if (mod(jtot, nprocx) > 0) this%jonx = this%jonx + 1

    this%konx = kmax / nprocx
    if (mod(kmax, nprocx) > 0) this%konx = this%konx + 1

    if (allocated(this%workspace)) deallocate(this%workspace)

    allocate(this%workspace(this%get_buffer_size()))

    this%workspace(:) = 0

  end function build_transposer

  !> Compute the minimum size of the workspace for transposing.
  !!
  !! @return minimum buffer size for transposing.
  pure function transpose_get_buffer_size(this) result(size)
    
    class(transposer_t), intent(in) :: this

    integer(longint) :: size_x, size_y, size_z, size_z2, size

    ! x-contiguous pencils
    size_x = itot * jmax * this%konx

    ! y-contiguous pencils
    size_y = this%iony * jtot * this%konx

    ! z-contiguous pencils
    size_z = imax * jmax * kmax

    ! z-contiguious pencils, other flavour
    size_z2 = this%iony * this%jonx * this%konx * nprocx

    size = max(size_x, size_y, size_z, size_z2)

  end function transpose_get_buffer_size

  !> Tranpose z-contiguous pencils to x-contiguous pencils.
  !!
  !! @param[in] pz Input data.
  !! @param[out] px Output data.
  subroutine transpose_z_to_x(this, p)

    class(transposer_t),  intent(inout) :: this

    real(pois_r), pointer, intent(inout) :: p(:)

    character(len=*), parameter :: routine = modname//'/transpose_z_to_x'

    integer :: i, j, k, n, ii
    integer :: n1, n2, n3
    integer :: mpierr

    real(pois_r), pointer :: pz(:,:,:)
    real(pois_r), pointer :: px(:,:,:)

#if POIS_PRECISION == 64
     MPI_DTYPE = MPI_REAL8
#else
     MPI_DTYPE = MPI_REAL4
#endif

    if (ltimer) call timer_tic(routine, 2)

    pz(2-ih:i1+ih,2-jh:j1+jh,1:kmax) => p(1:(imax+2*ih)*(jmax+2*jh)*kmax)
    px(1:itot+this%pad_x,1:jmax,1:this%konx) => p(1:(itot+this%pad_x)*jmax*this%konx)

    n1 = imax
    n2 = jmax
    n3 = this%konx

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocx-1
      do k = 1, n3
        do j = 1, n2
          do i = 1, n1
            ii = i + (j-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            if (k+n*n3 <= kmax) then
              this%workspace(ii) = pz(i+1,j+1,k+n*n3)
            else
              this%workspace(ii) = 0
            end if
          end do
        end do
      end do
    end do

    !$acc host_data use_device(this%workspace)
    call MPI_ALLTOALL(MPI_IN_PLACE, 0, MPI_DTYPE, &
                      this%workspace, n1*n2*n3, MPI_DTYPE, commrow, mpierr)
    !$acc end host_data

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocx-1
      do k = 1, n3
        do j = 1, n2
          do i = 1, n1
            ii = i + (j-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            px(i+n*n1,j,k) = this%workspace(ii)
          end do
        end do
      end do
    end do

    if(ltimer) call timer_toc(routine)

  end subroutine transpose_z_to_x

  !> Tranpose x-contiguous pencils to z-contiguous pencils.
  !!
  !! @param[in] px Input data.
  !! @param[out] pz Output data.
  subroutine transpose_x_to_z(this, p)

    class(transposer_t), intent(inout) :: this

    real(pois_r), pointer, intent(inout) :: p(:)

    character(len=*), parameter :: routine = modname//'/transpose_x_to_z'

    integer :: i, j, k, n, ii
    integer :: n1, n2, n3
    integer :: mpierr

    real(pois_r), pointer :: pz(:,:,:)
    real(pois_r), pointer :: px(:,:,:)

    if (ltimer) call timer_tic(routine, 2)

    pz(2-ih:i1+ih,2-jh:j1+jh,1:kmax) => p(1:(imax+2*ih)*(jmax+2*jh)*kmax)
    px(1:itot+this%pad_x,1:jmax,1:this%konx) => p(1:(itot+this%pad_x)*jmax*this%konx)
      
    n1 = imax
    n2 = jmax
    n3 = this%konx

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocx-1
      do k = 1, n3
        do j = 1, n2
          do i = 1, n1
            ii = i + (j-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            this%workspace(ii) = px(i+n*n1,j,k)
          end do
        end do
      end do
    end do

    !$acc host_data use_device(this%workspace)
    call MPI_ALLTOALL(MPI_IN_PLACE, 0, MPI_DTYPE, &
                      this%workspace, n1*n2*n3, MPI_DTYPE, commrow, mpierr)
    !$acc end host_data

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocx-1
      do k = 1, n3
        do j = 1, n2
          do i = 1, n1
            ii = i + (j-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            if (k+n*n3 <= kmax) pz(i+1,j+1,k+n*n3) = this%workspace(ii)
          end do
        end do
      end do
    end do

    if (ltimer) call timer_toc(routine)

  end subroutine transpose_x_to_z

  !> Tranpose x-contiguous pencils to y-contiguous pencils.
  !!
  !! @param[in] px Input data.
  !! @param[out] py Output data.
  subroutine transpose_x_to_y(this, p)

    class(transposer_t), intent(inout) :: this

    real(pois_r), pointer, intent(inout) :: p(:)

    character(len=*), parameter :: routine = modname//'/transpose_x_to_y'

    integer :: i, j, k, n, ii
    integer :: n1, n2, n3
    integer :: mpierr

    real(pois_r), pointer :: px(:,:,:)
    real(pois_r), pointer :: py(:,:,:)

    if (ltimer) call timer_tic(routine, 2)

    px(1:itot+this%pad_x,1:jmax,1:this%konx) => p(1:(itot+this%pad_x)*jmax*this%konx)
    py(1:jtot+this%pad_y,1:this%konx,1:this%iony) => p(1:this%iony*(jtot+this%pad_y)*this%konx)

    n1 = this%iony
    n2 = jmax
    n3 = this%konx

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocy-1
      do k = 1, n3
        do j = 1, n2
          do i = 1, n1
            ii = i + (j-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            if (i+n*n1 <= itot) then
              this%workspace(ii) = px(i+n*n1,j,k)
            else
              this%workspace(ii) = 0
            end if
          end do
        end do
      end do
    end do

    !$acc host_data use_device(this%workspace)
    call MPI_ALLTOALL(MPI_IN_PLACE, 0, MPI_DTYPE, &
                      this%workspace, n1*n2*n3, MPI_DTYPE, &
                      commcol, mpierr)
    !$acc end host_data

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocy-1
      do k = 1, n3
        do i = 1, n1
          do j = 1, n2
            ii = i + (j-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            py(j+n*n2,k,i) = this%workspace(ii)
          end do
        end do
      end do
    end do

    if (ltimer) call timer_toc(routine)

  end subroutine transpose_x_to_y

  !> Tranpose y-contiguous pencils to x-contiguous pencils.
  !!
  !! @param[in] py Input data.
  !! @param[out] px Output data.
  subroutine transpose_y_to_x(this, p)

    class(transposer_t),          intent(inout) :: this

    real(pois_r), pointer, intent(in) :: p(:)

    character(len=*), parameter :: routine = modname//'/transpose_y_to_x'

    integer :: i, j, k, n, ii
    integer :: n1, n2, n3
    integer :: mpierr

    real(pois_r), pointer :: px(:,:,:)
    real(pois_r), pointer :: py(:,:,:)

    if (ltimer) call timer_tic(routine, 2)

    px(1:itot+this%pad_x,1:jmax,1:this%konx) => p(1:(itot+this%pad_x)*jmax*this%konx)
    py(1:jtot+this%pad_y,1:this%konx,1:this%iony) => p(1:this%iony*(jtot+this%pad_y)*this%konx)

    n1 = this%iony
    n2 = jmax
    n3 = this%konx

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocy-1
      do k = 1, n3
        do i = 1, n1
          do j = 1, n2
            ii = i + (j-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            this%workspace(ii) = py(j+n*n2,k,i)
          end do
        end do
      end do
    end do

    !$acc host_data use_device(this%workspace)
    call MPI_ALLTOALL(MPI_IN_PLACE, 0, MPI_DTYPE, &
                      this%workspace, n1*n2*n3, MPI_DTYPE, &
                      commcol, mpierr)
    !$acc end host_data

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocy-1
      do k = 1, n3
        do j = 1, n2
          do i = 1, n1
            ii = i + (j-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            if (i+n*n1 <= itot) px(i+n*n1,j,k) = this%workspace(ii)
          end do
        end do
      end do
    end do

    if (ltimer) call timer_toc(routine)

  end subroutine transpose_y_to_x

  !> Tranpose y-contiguous pencils to z-contiguous pencils.
  !!
  !! @param[in] py Input data.
  !! @param[out] pz Output data.
  subroutine transpose_y_to_z(this, p)

    class(transposer_t), intent(inout) :: this

    real(pois_r), pointer, intent(inout) :: p(:)

    character(len=*), parameter :: routine = modname//'/transpose_y_to_z'

    integer :: i, j, k, n, ii
    integer :: n1, n2, n3
    integer :: mpierr

    real(pois_r), pointer :: py(:,:,:)
    real(pois_r), pointer :: pz(:,:,:)

    if (ltimer) call timer_tic(routine, 2)

    py(1:jtot+this%pad_y,1:this%konx,1:this%iony) => p(1:this%iony*(jtot+this%pad_y)*this%konx)
    pz(1:this%iony,1:this%jonx,1:kmax) => p(1:this%iony*this%jonx*kmax)

    n1 = this%jonx
    n2 = this%iony
    n3 = this%konx

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocx-1
      do k = 1, n3
        do i = 1, n2
          do j = 1, n1
            ii = j + (i-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            if (j+n*n1 <= jtot) then
              this%workspace(ii) = py(j+n*n1,k,i)
            else
              this%workspace(ii) = 0
            end if
          end do
        end do
      end do
    end do

    !$acc host_data use_device(this%workspace)
    call MPI_ALLTOALL(MPI_IN_PLACE, 0, MPI_DTYPE, &
                      this%workspace, n1*n2*n3, MPI_DTYPE, &
                      commrow, mpierr)
    !$acc end host_data

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocx-1
      do k = 1, n3
        do j = 1, n1
          do i = 1, n2
            ii = j + (i-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            if (k+n*n3 <= kmax) pz(i,j,k+n*n3) = this%workspace(ii)
          end do
        end do
      end do
    end do

    if (ltimer) call timer_toc(routine)

  end subroutine transpose_y_to_z

  !> Tranpose y-contiguous pencils to x-contiguous pencils.
  !!
  !! @param[in] py Input data.
  !! @param[out] px Output data.
  subroutine transpose_z_to_y(this, p)

    class(transposer_t),          intent(inout) :: this

    real(pois_r), pointer, intent(inout) :: p(:)

    character(len=*), parameter :: routine = modname//'/transpose_z_to_y'

    integer :: i, j, k, n, ii
    integer :: n1, n2, n3
    integer :: mpierr

    real(pois_r), pointer :: py(:,:,:)
    real(pois_r), pointer :: pz(:,:,:)

    if (ltimer) call timer_tic(routine, 2)

    py(1:jtot+this%pad_y,1:this%konx,1:this%iony) => p(1:this%iony*(jtot+this%pad_y)*this%konx)
    pz(1:this%iony,1:this%jonx,1:kmax) => p(1:this%iony*this%jonx*kmax)

    n1 = this%jonx
    n2 = this%iony
    n3 = this%konx

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocx-1
      do k = 1, n3
        do j = 1, n1
          do i = 1, n2
            ii = j + (i-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            if (k+n*n3 <= kmax) then
              this%workspace(ii) = pz(i,j,k+n*n3)
            else
              this%workspace(ii) = 0
            end if
          end do
        end do
      end do
    end do

    !$acc host_data use_device(this%workspace)
    call MPI_ALLTOALL(MPI_IN_PLACE, 0, MPI_DTYPE, &
                      this%workspace, n1*n2*n3, MPI_DTYPE, &
                      commrow, mpierr)
    !$acc end host_data

    !$acc parallel loop collapse(4) default(present) private(ii)
    do n = 0, nprocx-1
      do k = 1, n3
        do i = 1, n2
          do j = 1, n1
            ii = j + (i-1)*n1 + (k-1)*n1*n2 + n*n1*n2*n3
            if (j+n*n1 <= jtot) py(j+n*n1,k,i) = this%workspace(ii)
          end do
        end do
      end do
    end do

    if (ltimer) call timer_toc(routine)

  end subroutine transpose_z_to_y

end module modtranspose

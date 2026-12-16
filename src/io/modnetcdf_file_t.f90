!> Type definitions for various NetCDF file types.
module modnetcdf_file_t

  use fortran_support, only: finish
  use mpi_f08,         only: MPI_Comm_split, MPI_Comm_free
  use modglobal,       only: imax, jmax, kmax, itot, jtot, rtimee, cexpnr, output_prefix, &
                             coordinate_axis_x, coordinate_axis_y, coordinate_axis_z, coordinate_axis_zs
  use modmpi,          only: comm3d, myid, myidx, myidy, cmyid, nprocx, nprocy, mpierr, &
                             mpi_comm, commrow, commcol
  use modprecision,    only: field_r
  use modstat_nc

  implicit none

  private

  character(len=*), parameter :: modname = 'modnetcdf_file_t'

  public :: netcdf_file_t
  public :: time_series_file_t
  public :: profiles_file_t
  public :: multi_profile_file_t
  public :: multi_timeseries_file_t
  public :: cross_section_file_t
  public :: field_dump_file_t
  public :: slurb_3d_file_t

  interface time_series_file_t
    procedure :: time_series_file_init
  end interface time_series_file_t

  interface profiles_file_t
    procedure :: profiles_file_init
  end interface profiles_file_t

  interface multi_profile_file_t
    procedure :: multi_profile_file_init
  end interface multi_profile_file_t

  interface multi_timeseries_file_t
    procedure :: multi_timeseries_file_init
  end interface multi_timeseries_file_t

  interface cross_section_file_t
    procedure :: cross_section_file_init
  end interface cross_section_file_t

  interface field_dump_file_t
    procedure :: field_dump_file_init
  end interface field_dump_file_t

  interface slurb_3d_file_t
    procedure :: slurb_3d_file_init
  end interface slurb_3d_file_t

  !> Base NetCDF file type.
  type, abstract :: netcdf_file_t
    character(len=80) :: filename       !< Name of the file.
    integer           :: ncid = 0       !< NetCDF file ID.
    integer           :: nvar = 0       !< Number of variables.
    integer           :: nrec = 0       !< Number of records.
    character(len=128) :: timeinfo(1,4)  !< Metadata of time dimension.
    logical           :: lgpu = .false. !< Buffer is on GPU.
    character(len=128), allocatable :: names(:,:) !< Variable metadata.
    character(len=128), allocatable :: index_dims(:,:) !< Dimension strings to be used for indexing (optional, default: same as dim in names).
  contains
    procedure :: add_var => netcdf_file_add_var
    procedure :: get_var_id => netcdf_file_get_var_id
    procedure :: set_filename => netcdf_file_set_filename
    procedure :: close => netcdf_file_close
    procedure(netcdf_file_open),  deferred :: open
    procedure(netcdf_file_write), deferred :: write
  end type netcdf_file_t

  abstract interface
    subroutine netcdf_file_open(this)
      import :: netcdf_file_t
      class(netcdf_file_t), intent(inout) :: this
    end subroutine netcdf_file_open
  end interface

  abstract interface
    subroutine netcdf_file_write(this)
      import :: netcdf_file_t
      class(netcdf_file_t), intent(inout) :: this
    end subroutine netcdf_file_write
  end interface

  !> File containing time series data.
  type, extends(netcdf_file_t) :: time_series_file_t
    private
    real(field_r), allocatable :: buffer(:) !< Memory for variable data.
  contains
    procedure :: open => time_series_file_open
    procedure :: write => time_series_file_write
    procedure :: get_pointer => time_series_file_get_pointer
  end type time_series_file_t

  !> File containing multiple time series in a single file.
  type, extends(netcdf_file_t) :: multi_timeseries_file_t
    private
    integer :: npoints = 0 !< Number of measurement points.
    integer :: nlocal_points = 0 !< Number of points owned by this rank.
    logical :: has_active_comm = .false. !< Whether active_comm has been created.
    logical :: is_active_rank = .true. !< True when this rank owns at least one point.
    type(mpi_comm) :: active_comm !< Communicator for ranks with nlocal_points > 0.
    integer, allocatable :: point_ids(:) !< Global contiguous point ids owned by this rank.
    real(field_r), allocatable :: locx(:) !< X-location metadata for each point.
    real(field_r), allocatable :: locy(:) !< Y-location metadata for each point.
    real(field_r), allocatable :: buffer(:,:) !< Memory for variable data (nlocal_points, nvar).
  contains
    procedure :: open => multi_timeseries_file_open
    procedure :: write => multi_timeseries_file_write
    procedure :: close => multi_timeseries_file_close
    procedure :: get_pointer => multi_timeseries_file_get_pointer
  end type multi_timeseries_file_t
  type, extends(netcdf_file_t) :: profiles_file_t
    private
    integer :: nz = 0  !< Number of vertical levels.
    integer :: nzs = 0 !< Number of vertical levels in soil grid.
    real(field_r), allocatable :: buffer(:,:) !< Memory for variable data.
  contains
    procedure :: open => profiles_file_open
    procedure :: write => profiles_file_write
    procedure :: get_pointer => profiles_file_get_pointer
  end type profiles_file_t

  !> File containing multiple vertical profiles in a single file.
  type, extends(netcdf_file_t) :: multi_profile_file_t
    private
    integer :: nz = 0  !< Number of vertical levels.
    integer :: nzs = 0 !< Number of vertical levels in soil grid.
    integer :: nprofiles = 0 !< Number of profiles/columns.
    integer :: nlocal_profiles = 0 !< Number of profiles owned by this rank.
    logical :: has_active_comm = .false. !< Whether active_comm has been created.
    logical :: is_active_rank = .true. !< True when this rank owns at least one profile.
    type(mpi_comm) :: active_comm !< Communicator for ranks with nlocal_profiles > 0.
    integer, allocatable :: profile_ids(:) !< Global profile ids owned by this rank.
    real(field_r), allocatable :: locx(:) !< X-location metadata for each profile.
    real(field_r), allocatable :: locy(:) !< Y-location metadata for each profile.
    real(field_r), allocatable :: buffer(:,:,:) !< Memory for variable data (nz, nlocal_profiles, nvar).
  contains
    procedure :: open => multi_profile_file_open
    procedure :: write => multi_profile_file_write
    procedure :: close => multi_profile_file_close
    procedure :: get_pointer => multi_profile_file_get_pointer
  end type multi_profile_file_t
  type, extends(netcdf_file_t) :: cross_section_file_t
    private
    integer       :: nx = 1      !< Number of cells in the x-direction.
    integer       :: ny = 1      !< Number of cells in the y-direction.
    integer       :: nz = 1      !< Number of vertical layers.
    integer       :: nzs = 0     !< Number of vertical layers in the soil grid.
    real(field_r), allocatable :: loc !< Location of the cross section, if specified.
    integer       :: x_start = 0 !< Writing offset in the x-direction.
    integer       :: y_start = 0 !< Writing offset in the y-direction.
    integer       :: nvals_x = 0 !< Number of values that will be written by calling process in the x-direction.
    integer       :: nvals_y = 0 !< Number of values that will be written by calling process in the y-direction.
    integer       :: slice_axis = 0
    real(field_r), allocatable :: buffer(:,:,:) !< Memory for variable data.
  contains
    procedure :: open => cross_section_file_open
    procedure :: write => cross_section_file_write
    procedure :: get_pointer => cross_section_file_get_pointer
  end type cross_section_file_t

  !> File containing 3D field dumps.
  type, extends(netcdf_file_t) :: field_dump_file_t
    private
    integer :: nx = 0      !< Number of cells in the x-direction.
    integer :: ny = 0      !< Number of cells in the y-direction.
    integer :: nz = 0      !< Number of vertical levels.
    integer :: nzs = 0     !< Number of vertical levels in the soil grid.
    integer :: ncoarse = 1 !< Coarse graining factor.
    integer :: klo = 1     !< Vertical lower bound.
    integer :: khi = 1     !< Vertical upper bound.
    integer :: x_start = 0 !< Writing offset in the x-direction.
    integer :: y_start = 0 !< Writing offset in the y-direction.
    integer :: nvals_x = 0 !< Number of values that will be written by calling process in the x-direction.
    integer :: nvals_y = 0 !< Number of values that will be written by calling process in the y-direction.
    real(field_r), allocatable :: buffer(:,:,:,:) !< Memory for variable data.
  contains
    procedure :: open => field_dump_file_open
    procedure :: write => field_dump_file_write
    procedure :: get_pointer => field_dump_file_get_pointer
  end type field_dump_file_t

  !> File containing SLURB 3D dumps with dimensions ordered as nzs,nx,ny.
  type, extends(netcdf_file_t) :: slurb_3d_file_t
    private
    integer :: nx = 0      !< Number of cells in the x-direction.
    integer :: ny = 0      !< Number of cells in the y-direction.
    integer :: nzs = 0     !< Number of vertical levels in the soil grid.
    integer :: ncoarse = 1 !< Coarse graining factor.
    integer :: x_start = 0 !< Writing offset in the x-direction.
    integer :: y_start = 0 !< Writing offset in the y-direction.
    integer :: nvals_x = 0 !< Number of values that will be written by calling process in the x-direction.
    integer :: nvals_y = 0 !< Number of values that will be written by calling process in the y-direction.
    real(field_r), allocatable :: buffer(:,:,:,:) !< Memory for variable data (nzs,nx,ny,nvar).
  contains
    procedure :: open => slurb_3d_file_open
    procedure :: write => slurb_3d_file_write
    procedure :: get_pointer => slurb_3d_file_get_pointer
  end type slurb_3d_file_t

contains

  !> Add a variable to a NetCDF file.
  subroutine netcdf_file_add_var(this, name, long_name, unit, dim, index_dim)
    use modstat_nc, only: print_netcdf_info

    class(netcdf_file_t), intent(inout) :: this

    character(len=*), intent(in) :: name       !< Name of variable.
    character(len=*), intent(in) :: long_name  !< Long name of variable.
    character(len=*), intent(in) :: unit       !< Unit of variable.
    character(len=*), intent(in) :: dim        !< Dimensions of variable.
    character(len=*), intent(in), optional :: index_dim  !< Dimensions to be used for indexing (optional, default: same as dim).

    character(len=*), parameter :: routine = modname//'/netcdf_file_add_var'

    integer :: id

    character(len=128), allocatable :: tmp(:,:)

    ! Check if this variable already exists
    id = this%get_var_id(name)

    if (id > 0) then
      call finish(routine, 'variable '//trim(name)//' already exists in file ' &
                            //trim(this%filename))
    else
      ! Grow the list of names
      this%nvar = this%nvar + 1
      allocate(tmp(this%nvar,4))
      if (allocated(this%names)) tmp(1:this%nvar-1,:) = this%names(:,:)
      call move_alloc(tmp, this%names)
      allocate(tmp(this%nvar,1))
      if (allocated(this%index_dims)) tmp(1:this%nvar-1,:) = this%index_dims(:,:)
      call move_alloc(tmp, this%index_dims)

      ! Add info of the new variable
      this%names(this%nvar,1) = trim(name)
      this%names(this%nvar,2) = trim(long_name)
      this%names(this%nvar,3) = trim(unit)
      this%names(this%nvar,4) = trim(dim)
      if (present(index_dim)) then
        this%index_dims(this%nvar,1) = trim(index_dim)
      else
        this%index_dims(this%nvar,1) = trim(dim)
      end if
    end if

  end subroutine netcdf_file_add_var

  !> Get the internal index of variable by name.
  function netcdf_file_get_var_id(this, name) result(id)

    class(netcdf_file_t), intent(in) :: this
    character(len=*),     intent(in) :: name !< Name of the variable.

    integer :: id !< Index of variable in variable list of this file

    !we explicitly don't set. found=.false. at the declaration as this will persist the result of a search across calls...
    logical :: found
    found = .false.

    do id = 1, this%nvar
      if (trim(name) == trim(this%names(id,1))) then
        found = .true.
        exit
      end if
    end do

    if (.not. found) id = -1

  end function netcdf_file_get_var_id

  !> Sets the filename, takes care of the .nc suffix and any other suffix.
  subroutine netcdf_file_set_filename(this, filename, suffix)

    class(netcdf_file_t), intent(inout) :: this

    character(len=*), intent(in) :: filename

    character(len=*), intent(in), optional :: suffix

    integer           :: strlen
    character(len=80) :: the_filename

    the_filename = adjustr(filename)
    strlen = len(trim(the_filename))

    ! Find out if the given filename already ends in '.nc'
    ! If so, strip it
    if (the_filename(strlen-3+1:) == '.nc') then
      the_filename(strlen-3+1:) = ' '
      the_filename = trim(the_filename)
    end if

    if (present(suffix)) the_filename = trim(the_filename)//'.'//trim(suffix)

    ! Add the experiment ID and the .nc suffix
    the_filename = trim(the_filename)//'.'//cexpnr//'.nc'

    this%filename = the_filename

  end subroutine netcdf_file_set_filename

  !> Close the NetCDF file.
  subroutine netcdf_file_close(this)

    class(netcdf_file_t), intent(inout) :: this

    if (this%ncid /= 0) call exitstat_nc(this%ncid)

  end subroutine netcdf_file_close

  !> Constructor; initialize a NetCDF file containing time series data.
  function time_series_file_init(filename, lgpu) result(this)

    character(len=*), intent(in)  :: filename !< Name of the file.

    logical, intent(in), optional :: lgpu !< Allocate buffer on GPU.

    type(time_series_file_t) :: this !< New time series file object.

    if (present(lgpu)) this%lgpu = lgpu

    call this%set_filename(filename)

  end function time_series_file_init

  !> Open the NetCDF file, define dimensions and allocate memory.
  subroutine time_series_file_open(this)

    class(time_series_file_t), intent(inout) :: this

    integer :: ivar

    call open_nc(this%filename, this%ncid, this%nrec)

    call nctiminfo(this%timeinfo)

    call define_nc(this%ncid, 1, this%timeinfo)
    if (this%nrec == 0) then
      call writestat_dims_nc(this%ncid)
    end if

    call define_nc(this%ncid, this%nvar, this%names)

    allocate(this%buffer(this%nvar))

    do ivar = 1, this%nvar
      this%buffer(ivar) = 0.0_field_r
    end do

    !$acc enter data copyin(this, this%buffer) if(this%lgpu)

  end subroutine time_series_file_open

  !> Write data to disk.
  subroutine time_series_file_write(this)

    class(time_series_file_t), intent(inout) :: this

    integer :: ivar

    !$acc update host(this%buffer) if(this%lgpu)

    call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, &
                      this%nrec, .true.)

    !$acc parallel loop default(present) if(this%lgpu)
    do ivar = 1, this%nvar
      this%buffer(ivar) = 0.0_field_r
    end do

  end subroutine time_series_file_write

  !> Setup a pointer to the buffer of a variable.
  subroutine time_series_file_get_pointer(this, name, ptr)

    class(time_series_file_t), target, intent(in) :: this
    character(len=*),                  intent(in) :: name !< Name of the variable.

    real(field_r), pointer, intent(out) :: ptr !< Pointer to the variable's buffer.

    character(len=*), parameter :: routine = &
      modname//'time_series_file_get_pointer'

    integer :: id

    id = this%get_var_id(name)

    if (id < 0) then
      call finish(routine, 'variable '//trim(name)//' not found')
    end if

    ptr => this%buffer(id)

  end subroutine time_series_file_get_pointer

  !> Constructor; initialize a NetCDF file containing multiple time series.
  function multi_timeseries_file_init(filename, npoints, lgpu, locx, locy, point_ids) result(this)

    character(len=*), intent(in) :: filename !< Name of the file.

    integer, intent(in) :: npoints !< Number of measurement points.
    logical, intent(in), optional :: lgpu !< Allocate buffer on GPU.
    real(field_r), intent(in), optional :: locx(:) !< X-location metadata for each point.
    real(field_r), intent(in), optional :: locy(:) !< Y-location metadata for each point.
    integer, intent(in), optional :: point_ids(:) !< Global ids for local points.

    type(multi_timeseries_file_t) :: this !< New multi-timeseries file object.
    integer :: i

    if (present(lgpu)) this%lgpu = lgpu
    this%npoints = npoints

    if (present(point_ids)) then
      this%nlocal_points = size(point_ids)
      allocate(this%point_ids(this%nlocal_points))
      this%point_ids = point_ids
    else
      this%nlocal_points = npoints
      allocate(this%point_ids(this%nlocal_points))
      this%point_ids = [(i, i=1,this%nlocal_points)]
    end if

    if (present(locx)) then
      allocate(this%locx(npoints))
      this%locx = locx
    end if
    if (present(locy)) then
      allocate(this%locy(npoints))
      this%locy = locy
    end if

    if (NC_HAVE_PARALLEL) then
      call this%set_filename(filename)
    else
      call this%set_filename(trim(output_prefix)//filename, suffix=cmyid)
    end if

  end function multi_timeseries_file_init

  !> Open the NetCDF file, define dimensions and allocate memory.
  subroutine multi_timeseries_file_open(this)

    class(multi_timeseries_file_t), intent(inout) :: this

    integer :: ip, color
    character(len=*), parameter :: routine = modname//'/multi_timeseries_file_open'
    real(field_r), allocatable :: xcoord(:), ycoord(:)

    if (NC_HAVE_PARALLEL) then
      if (this%has_active_comm) then
        call MPI_Comm_free(this%active_comm, mpierr)
        this%has_active_comm = .false.
      end if

      color = merge(1, 0, this%nlocal_points > 0)
      call MPI_Comm_split(comm3d, color, myid, this%active_comm, mpierr)
      if (mpierr /= 0) call finish(routine, 'MPI_Comm_split failed')

      this%has_active_comm = .true.
      this%is_active_rank = (color == 1)

      if (.not. this%is_active_rank) return

      call open_nc(this%filename, this%ncid, this%nrec, nindex=this%npoints, &
                   n1=merge(1, 0, allocated(this%locx)), &
                   n2=merge(1, 0, allocated(this%locy)), comm=this%active_comm)
    else
      this%is_active_rank = (this%nlocal_points > 0)
      if (.not. this%is_active_rank) return

      call open_nc(this%filename, this%ncid, this%nrec, nindex=this%nlocal_points, &
                   n1=merge(1, 0, allocated(this%locx)), &
                   n2=merge(1, 0, allocated(this%locy)))
    end if

    call nctiminfo(this%timeinfo)

    call define_nc(this%ncid, 1, this%timeinfo, lcollective=.true.)
    if (this%nrec == 0) then
      if (NC_HAVE_PARALLEL) then
        allocate(xcoord(this%npoints), ycoord(this%npoints))
        do ip = 1, this%npoints
          xcoord(ip) = real(ip, kind=field_r)
          ycoord(ip) = real(ip, kind=field_r)
        end do
        if (allocated(this%locx)) xcoord = this%locx
        if (allocated(this%locy)) ycoord = this%locy
        call writestat_dims_nc(this%ncid, x_vals=xcoord, y_vals=ycoord, index_vals=this%point_ids)
        deallocate(xcoord, ycoord)
      else
        allocate(xcoord(this%nlocal_points), ycoord(this%nlocal_points))
        do ip = 1, this%nlocal_points
          xcoord(ip) = real(ip, kind=field_r)
          ycoord(ip) = real(ip, kind=field_r)
          if (allocated(this%locx)) xcoord(ip) = this%locx(this%point_ids(ip))
          if (allocated(this%locy)) ycoord(ip) = this%locy(this%point_ids(ip))
        end do
        call writestat_dims_nc(this%ncid, x_vals=xcoord, y_vals=ycoord, index_vals=this%point_ids)
        deallocate(xcoord, ycoord)
      end if
    end if
    call define_nc(this%ncid, this%nvar, this%names, lcollective=.true., index_dim=this%index_dims)

    allocate(this%buffer(this%nlocal_points, this%nvar))

    this%buffer = 0.0_field_r

    !$acc enter data copyin(this, this%buffer) if(this%lgpu)

  end subroutine multi_timeseries_file_open

  !> Write data to disk.
  subroutine multi_timeseries_file_write(this)

    class(multi_timeseries_file_t), intent(inout) :: this

    integer :: ip, ivar, point_start

    if (.not. this%is_active_rank) return

    !$acc update host(this%buffer) if(this%lgpu)

    call writestat_nc(this%ncid, 1, this%timeinfo, [rtimee], this%nrec, lraise=.true.)

    if (NC_HAVE_PARALLEL) then
      point_start = this%point_ids(1)
      call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, this%nrec, &
                        dim1=this%nlocal_points, offsets=[point_start])
    else
      call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, this%nrec, &
                        dim1=this%nlocal_points)
    end if

    !$acc parallel loop collapse(2) default(present) if(this%lgpu)
    do ivar = 1, this%nvar
      do ip = 1, this%nlocal_points
        this%buffer(ip, ivar) = 0.0_field_r
      end do
    end do

  end subroutine multi_timeseries_file_write

  subroutine multi_timeseries_file_close(this)

    class(multi_timeseries_file_t), intent(inout) :: this

    character(len=*), parameter :: routine = modname//'/multi_timeseries_file_close'

    if (this%ncid /= 0) call exitstat_nc(this%ncid)
    this%ncid = 0

    if (NC_HAVE_PARALLEL .and. this%has_active_comm) then
      call MPI_Comm_free(this%active_comm, mpierr)
      if (mpierr /= 0) call finish(routine, 'MPI_Comm_free failed')
      this%has_active_comm = .false.
    end if

  end subroutine multi_timeseries_file_close

  !> Setup a pointer to the buffer of a variable for a specific point.
  subroutine multi_timeseries_file_get_pointer(this, name, point_idx, ptr)

    class(multi_timeseries_file_t), target, intent(in) :: this
    character(len=*), intent(in) :: name !< Name of the variable.
    integer, intent(in) :: point_idx !< Index of the measurement point.

    real(field_r), pointer, intent(out) :: ptr !< Pointer to the variable's buffer for this point.

    character(len=*), parameter :: routine = modname//'/multi_timeseries_file_get_pointer'

    integer :: id, local_idx

    id = this%get_var_id(name)

    if (id < 0) then
      call finish(routine, 'variable '//trim(name)//' not found')
    end if

    if (point_idx < 1 .or. point_idx > this%npoints) then
      call finish(routine, 'point index out of range')
    end if

    local_idx = findloc(this%point_ids, point_idx, dim=1)
    if (local_idx < 1) then
      call finish(routine, 'point index not owned by this rank')
    end if

    ptr => this%buffer(local_idx, id)

  end subroutine multi_timeseries_file_get_pointer

  !> Constructor; initialize a NetCDF file containing vertical profiles.
  function profiles_file_init(filename, nz, nzs, lgpu) result(this)

    character(len=*), intent(in) :: filename !< Name of the file.

    integer, intent(in), optional :: nz   !< Number of vertical levels.
    integer, intent(in), optional :: nzs  !< Number of vertical levels in the soil grid.
    logical, intent(in), optional :: lgpu !< Allocate buffer on GPU.

    type(profiles_file_t) :: this !< New profiles file object.

    character(len=*), parameter :: routine = modname//'/profiles_file_open'

    if (.not. any([present(nz), present(nzs)], dim=1)) then
      call finish(routine, 'no vertical dimension length given')
    end if

    if (present(lgpu)) this%lgpu = lgpu

    call this%set_filename(filename)

    if (present(nz)) this%nz = nz
    if (present(nzs)) this%nzs = nzs

  end function profiles_file_init

  !> Open the NetCDF file, define dimensions and allocate memory.
  subroutine profiles_file_open(this)

    class(profiles_file_t), intent(inout) :: this

    integer :: k, ivar

    call open_nc(this%filename, this%ncid, this%nrec, n3=this%nz, ns=this%nzs)

    call nctiminfo(this%timeinfo)

    call define_nc(this%ncid, 1, this%timeinfo)
    if (this%nrec == 0) then
      call writestat_dims_nc(this%ncid)
    end if

    call define_nc(this%ncid, this%nvar, this%names)

    if (this%nz > 0) then
      allocate(this%buffer(this%nz,this%nvar))
    else if (this%nzs > 0) then
      allocate(this%buffer(this%nzs,this%nvar))
    end if

    do k = 1, size(this%buffer, dim=1)
      do ivar = 1, this%nvar
        this%buffer(k,ivar) = 0.0_field_r
      end do
    end do

    !$acc enter data copyin(this, this%buffer) if(this%lgpu)

  end subroutine profiles_file_open

  !> Write data to disk.
  subroutine profiles_file_write(this)

    class(profiles_file_t), intent(inout) :: this

    integer :: k, ivar, nlevels

    nlevels = size(this%buffer, dim=1)

    !$acc update host(this%buffer) if(this%lgpu)

    call writestat_nc(this%ncid, 1, this%timeinfo, [rtimee], this%nrec, &
                      lraise=.true.)
    call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, &
                      this%nrec, dim1=nlevels)

    !$acc parallel loop collapse(2) default(present) if(this%lgpu)
    do k = 1, nlevels
      do ivar = 1, this%nvar
        this%buffer(k,ivar) = 0.0_field_r
      end do
    end do

  end subroutine profiles_file_write

  !> Setup a pointer to the buffer of a variable.
  subroutine profiles_file_get_pointer(this, name, ptr)

    class(profiles_file_t), target, intent(in) :: this
    character(len=*),               intent(in) :: name !< Name of the variable.

    real(field_r), pointer, intent(out) :: ptr(:) !< Pointer to the variable's buffer.

    character(len=*), parameter :: routine = &
      modname//'/profiles_file_get_pointer'

    integer :: id

    id = this%get_var_id(name)

    if (id < 0) then
      call finish(routine, 'variable '//trim(name)//' not found')
    end if

    ptr => this%buffer(:,id)

  end subroutine profiles_file_get_pointer

  !> Constructor; initialize a NetCDF file containing multiple profiles.
  function multi_profile_file_init(filename, nprofiles, nz, nzs, lgpu, locx, locy, profile_ids) result(this)

    character(len=*), intent(in) :: filename !< Name of the file.

    integer, intent(in) :: nprofiles !< Number of profiles.
    integer, intent(in), optional :: nz   !< Number of vertical levels.
    integer, intent(in), optional :: nzs  !< Number of vertical levels in the soil grid.
    logical, intent(in), optional :: lgpu !< Allocate buffer on GPU.
    real(field_r), intent(in), optional :: locx(:) !< X-location metadata for each profile.
    real(field_r), intent(in), optional :: locy(:) !< Y-location metadata for each profile.
    integer, intent(in), optional :: profile_ids(:) !< Global ids for local profiles.

    type(multi_profile_file_t) :: this !< New multi-profile file object.
    integer :: i

    if (present(nz)) this%nz = nz
    if (present(nzs)) this%nzs = nzs
    if (present(lgpu)) this%lgpu = lgpu
    this%nprofiles = nprofiles

    if (present(profile_ids)) then
      this%nlocal_profiles = size(profile_ids)
      allocate(this%profile_ids(this%nlocal_profiles))
      this%profile_ids = profile_ids
    else
      this%nlocal_profiles = nprofiles
      allocate(this%profile_ids(this%nlocal_profiles))
      this%profile_ids = [(i, i=1,this%nlocal_profiles)]
    end if

    if (present(locx)) then
      allocate(this%locx(nprofiles))
      this%locx = locx
    end if
    if (present(locy)) then
      allocate(this%locy(nprofiles))
      this%locy = locy
    end if

    if (NC_HAVE_PARALLEL) then
      call this%set_filename(filename)
    else
      call this%set_filename(trim(output_prefix)//filename, suffix=cmyid)
    end if

  end function multi_profile_file_init

  !> Open the NetCDF file, define dimensions and allocate memory.
  subroutine multi_profile_file_open(this)

    class(multi_profile_file_t), intent(inout) :: this

    integer :: k, nlevels, color
    character(len=*), parameter :: routine = modname//'/multi_profile_file_open'
    real(field_r), allocatable :: xcoord(:), ycoord(:)

    if (this%nz > 0) then
      nlevels = this%nz
    else if (this%nzs > 0) then
      nlevels = this%nzs
    else
      nlevels = 0
    end if

    if (NC_HAVE_PARALLEL) then
      if (this%has_active_comm) then
        call MPI_Comm_free(this%active_comm, mpierr)
        this%has_active_comm = .false.
      end if

      color = merge(1, 0, this%nlocal_profiles > 0)
      call MPI_Comm_split(comm3d, color, myid, this%active_comm, mpierr)
      if (mpierr /= 0) call finish(routine, 'MPI_Comm_split failed')

      this%has_active_comm = .true.
      this%is_active_rank = (color == 1)

      if (.not. this%is_active_rank) return

      call open_nc(this%filename, this%ncid, this%nrec, nindex=this%nprofiles, n1=this%nprofiles, n2=this%nprofiles, n3=nlevels, comm=this%active_comm)
    else
      this%is_active_rank = (this%nlocal_profiles > 0)
      if (.not. this%is_active_rank) return

      call open_nc(this%filename, this%ncid, this%nrec, nindex=this%nlocal_profiles, n1=this%nlocal_profiles, n2=this%nlocal_profiles, n3=nlevels)
    end if

    call nctiminfo(this%timeinfo)

    call define_nc(this%ncid, 1, this%timeinfo, lcollective=.true.)
    if (this%nrec == 0) then

      if (NC_HAVE_PARALLEL) then
        allocate(xcoord(this%nprofiles), ycoord(this%nprofiles))
        do k = 1, this%nprofiles
          xcoord(k) = real(k, kind=field_r)
          ycoord(k) = real(k, kind=field_r)
        end do
        if (allocated(this%locx)) xcoord = this%locx
        if (allocated(this%locy)) ycoord = this%locy
        call writestat_dims_nc(this%ncid, x_vals=xcoord, y_vals=ycoord, index_vals=this%profile_ids)
        deallocate(xcoord, ycoord)
      else
        allocate(xcoord(this%nlocal_profiles), ycoord(this%nlocal_profiles))
        do k = 1, this%nlocal_profiles
          xcoord(k) = real(k, kind=field_r)
          ycoord(k) = real(k, kind=field_r)
          if (allocated(this%locx)) xcoord(k) = this%locx(this%profile_ids(k))
          if (allocated(this%locy)) ycoord(k) = this%locy(this%profile_ids(k))
        end do
        call writestat_dims_nc(this%ncid, x_vals=xcoord, y_vals=ycoord, index_vals=this%profile_ids)
        deallocate(xcoord, ycoord)
      end if

    end if

    call define_nc(this%ncid, this%nvar, this%names, lcollective=.true., index_dim=this%index_dims)

    if (allocated(this%buffer)) deallocate(this%buffer)
    allocate(this%buffer(this%nlocal_profiles, nlevels, this%nvar))

    this%buffer = 0.0_field_r

    !$acc enter data copyin(this, this%buffer) if(this%lgpu)

  end subroutine multi_profile_file_open

  !> Write data to disk.
  subroutine multi_profile_file_write(this)

    class(multi_profile_file_t), intent(inout) :: this

    integer :: k, ip, ivar, profile_start

    if (.not. this%is_active_rank) return

    !$acc update host(this%buffer) if(this%lgpu)

    call writestat_nc(this%ncid, 1, this%timeinfo, [rtimee], this%nrec, lraise=.true.)

    if (NC_HAVE_PARALLEL) then
      ! Each rank writes one contiguous profile slice.
      profile_start = this%profile_ids(1)
      call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, this%nrec, &
                        dim1=this%nlocal_profiles, dim2=size(this%buffer, dim=2), &
                        offsets=[profile_start, 1])
    else
      call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, this%nrec, &
                        dim1=this%nlocal_profiles, dim2=size(this%buffer, dim=2))
    end if

    !$acc parallel loop collapse(3) default(present) if(this%lgpu)
    do ivar = 1, this%nvar
      do ip = 1, this%nlocal_profiles
        do k = 1, size(this%buffer, dim=2)
          this%buffer(ip,k,ivar) = 0.0_field_r
        end do
      end do
    end do

  end subroutine multi_profile_file_write

  subroutine multi_profile_file_close(this)

    class(multi_profile_file_t), intent(inout) :: this

    character(len=*), parameter :: routine = modname//'/multi_profile_file_close'

    if (this%ncid /= 0) call exitstat_nc(this%ncid)
    this%ncid = 0

    if (NC_HAVE_PARALLEL .and. this%has_active_comm) then
      call MPI_Comm_free(this%active_comm, mpierr)
      if (mpierr /= 0) call finish(routine, 'MPI_Comm_free failed')
      this%has_active_comm = .false.
    end if

  end subroutine multi_profile_file_close

  !> Setup a pointer to the buffer of a variable for a specific profile.
  subroutine multi_profile_file_get_pointer(this, name, profile_idx, ptr)

    class(multi_profile_file_t), target, intent(in) :: this
    character(len=*), intent(in) :: name !< Name of the variable.
    integer, intent(in) :: profile_idx !< Index of the profile.

    real(field_r), pointer, intent(out) :: ptr(:) !< Pointer to the variable's buffer for this profile.

    character(len=*), parameter :: routine = modname//'/multi_profile_file_get_pointer'

    integer :: id, local_idx

    id = this%get_var_id(name)

    if (id < 0) then
      call finish(routine, 'variable '//trim(name)//' not found')
    end if

    local_idx = findloc(this%profile_ids, profile_idx, dim=1)
    if (local_idx < 1) then
      call finish(routine, 'profile index not owned by this rank')
    end if

    ptr => this%buffer(local_idx, :, id)


  end subroutine multi_profile_file_get_pointer

  !> Constructor; initialize a NetCDF file containing cross section data.
  function cross_section_file_init(filename, nx, ny, nz, nzs, loc, lgpu, slice_axis) &
    result(this)

    character(len=*), intent(in) :: filename !< Name of the file.

    integer,       intent(in), optional :: nx   !< Number of cells in the x-direction.
    integer,       intent(in), optional :: ny   !< Number of cells in the y-direction.
    integer,       intent(in), optional :: nz   !< Number of vertical levels.
    integer,       intent(in), optional :: nzs  !< Number of vertical levels in the soil grid.
    real(field_r), intent(in), optional :: loc  !< Location of the cross section.
    logical,       intent(in), optional :: lgpu !< Allocate buffer on GPU.
    integer,       intent(in), optional :: slice_axis !< Axis normal to the cross section.
    type(cross_section_file_t) :: this !< New cross section file object.

    character(len=*), parameter :: routine = modname//'/cross_section_file_open'

    if (count([present(nx), present(ny), present(nz), present(nzs)], dim=1) > 2) then
      call finish(routine, 'cross section file can contain only two dimensions')
    end if

    if (present(nz) .and. present(nzs)) then
      call finish(routine, 'invalid vertical dimensions')
    end if

    if (present(loc)) then
      if (.not. present(slice_axis)) then
        call finish(routine, 'cross section with a location requires a slice axis')
      end if
      if (present(slice_axis)) then
        select case (slice_axis)
        case (coordinate_axis_x)
          if (.not. present(ny) .or. present(nx) .or. .not. (present(nz) .or. present(nzs))) &
            call finish(routine, 'x slice requires y and vertical dimensions')
        case (coordinate_axis_y)
          if (.not. present(nx) .or. present(ny) .or. .not. (present(nz) .or. present(nzs))) &
            call finish(routine, 'y slice requires x and vertical dimensions')
        case (coordinate_axis_z, coordinate_axis_zs)
          if (.not. (present(nx) .and. present(ny))) &
            call finish(routine, 'vertical slice requires x and y dimensions')
        case default
          call finish(routine, 'invalid slice axis')
        end select
        this%slice_axis = slice_axis
      end if
    else if (present(slice_axis)) then
      call finish(routine, 'slice axis requires a location')
    end if

    if (present(nz)) this%nz = nz

    if (present(nzs)) then
      this%nzs = nzs
      this%nz = 0 ! nz=1 by default
    end if

    if (present(loc)) then
      ! we allocate this%loc, so we can separate loc=0 from loc not set
      allocate(this%loc)
      this%loc = loc
    end if
  
    if (present(lgpu)) this%lgpu = lgpu

    if (NC_HAVE_PARALLEL) then
      if (present(nx)) then
        this%nx = itot ! this is how much our file has
        this%x_start = myidx * imax + 1
        this%nvals_x = imax ! this is how much we write
      end if
      if (present(ny)) then
        this%ny = jtot ! this is how much our file has
        this%y_start = myidy * jmax + 1
        this%nvals_y = jmax ! this is how much we write
      end if

      call this%set_filename(filename)
    else
      if (present(nx)) then
        this%nx = imax ! this is how much our file has
        this%x_start = 1
        this%nvals_x = imax ! this is how much we write
      end if
      if (present(ny)) then
        this%ny = jmax
        this%y_start = 1
        this%nvals_y = jmax
      end if

      ! Every rank writes to its own file, distinguish with cmyid
      call this%set_filename(trim(output_prefix)//filename, suffix=cmyid)
    end if

  end function cross_section_file_init

  !> Open the NetCDF file, define dimensions and allocate memory.
  subroutine cross_section_file_open(this)

    class(cross_section_file_t), intent(inout) :: this

    character(len=*), parameter :: routine = modname//'/cross_section_file_open'

    integer :: n1, n2, n3, ns, n1_file, n2_file, ivar
    integer :: buffer_dim1_len, buffer_dim2_len
    type(mpi_comm), pointer :: comm

    n1 = 0 ! amount we write
    n1_file = 0 ! amount the file has
    n2 = 0 ! amount we write
    n2_file = 0 ! amount the file has
    n3 = 0
    ns = 0

    if (this%nvals_x > 0 .and. this%nvals_y > 0) then
      ! Horizontal (XY) cross section
      n1 = this%nvals_x
      n1_file = this%nx
      n2 = this%nvals_y
      n2_file = this%ny

      buffer_dim1_len = this%nvals_x
      buffer_dim2_len = this%nvals_y
      comm => comm3d

    else if (this%nvals_x > 0) then
      ! Vertical (XZ) cross section, sliced at a fixed y-location
      n1 = this%nvals_x
      n1_file = this%nx
      buffer_dim1_len = this%nvals_x
      comm => commrow

      if (this%nz > 0) then
        n3 = this%nz
        buffer_dim2_len = this%nz
      else if (this%nzs > 0) then
        ns = this%nzs
        buffer_dim2_len = this%nzs
      else
        call finish(routine, 'File type not supported: no vertical dimension specified')
      end if

    else if (this%nvals_y > 0) then
      ! Vertical (YZ) cross section, sliced at a fixed x-location
      n2 = this%nvals_y
      n2_file = this%ny
      buffer_dim1_len = this%nvals_y
      comm => commcol

      if (this%nz > 0) then
        n3 = this%nz
        buffer_dim2_len = this%nz
      else if (this%nzs > 0) then
        ns = this%nzs
        buffer_dim2_len = this%nzs
      else
        call finish(routine, 'File type not supported: no vertical dimension specified')
      end if

    else
      call finish(routine, 'point type file has to have either x or y dimension')
    end if

    ! if lcrosssection_add_slice_coordinate, we need to adjust the cross-section dimensions
    if (allocated(this%loc) .and. lcrosssection_add_slice_coordinate) then
      select case (this%slice_axis)
      case (coordinate_axis_x)
        n1 = 1
        n1_file = 1
      case (coordinate_axis_y)
        n2 = 1
        n2_file = 1
      case (coordinate_axis_z)
        n3 = 1
      case (coordinate_axis_zs)
        ns = 1
      end select
    end if

    if (NC_HAVE_PARALLEL) then
      call open_nc(this%filename, this%ncid, this%nrec, n1=n1_file, &
                   n2=n2_file, n3=n3, ns=ns, comm=comm)
    else
      call open_nc(this%filename, this%ncid, this%nrec, n1=n1, &
                   n2=n2, n3=n3, ns=ns)
    end if

    call nctiminfo(this%timeinfo(1,:))

    call define_nc(this%ncid, 1, this%timeinfo, lcollective=.true.)
    if (this%nrec == 0) then
      if (allocated(this%loc) .and. lcrosssection_add_slice_coordinate) then
        select case (this%slice_axis)
        case (coordinate_axis_x)
          call writestat_dims_nc(this%ncid, offset_x=1, offset_y=max(1,this%y_start), &
                                 x_vals=[this%loc])
        case (coordinate_axis_y)
          call writestat_dims_nc(this%ncid, offset_x=max(1,this%x_start), offset_y=1, &
                                 y_vals=[this%loc])
        case (coordinate_axis_z)
          call writestat_dims_nc(this%ncid, offset_x=max(1,this%x_start), offset_y=max(1,this%y_start), &
                                 z_vals=[this%loc])
        case (coordinate_axis_zs)
          call writestat_dims_nc(this%ncid, offset_x=max(1,this%x_start), offset_y=max(1,this%y_start), &
                                 zts_vals=[this%loc])
        end select
      else
        call writestat_dims_nc(this%ncid, offset_x=max(1,this%x_start), offset_y=max(1,this%y_start))
      end if
    end if

    call define_nc(this%ncid, this%nvar, this%names, lcollective=.true.)

    allocate(this%buffer(buffer_dim1_len, buffer_dim2_len, this%nvar))

    do ivar = 1, this%nvar
      do n2 = 1, size(this%buffer, dim=2)
        do n1 = 1, size(this%buffer, dim=1)
          this%buffer(n1,n2,ivar) = 0.0_field_r
        end do
      end do
    end do

    !$acc enter data copyin(this, this%buffer) if(this%lgpu)

  end subroutine cross_section_file_open

  !> Write data to disk.
  subroutine cross_section_file_write(this)
    class(cross_section_file_t), intent(inout) :: this

    integer :: n1, n2, ivar
    integer :: offsets(2)
    integer :: slice_start(4), slice_count(4)

    !$acc update host(this%buffer) if(this%lgpu)

    if (this%nvals_x > 0 .and. this%nvals_y > 0) then
      offsets = [this%x_start, this%y_start]
    else if (this%nvals_x > 0) then
      offsets = [this%x_start, 1]
    else if (this%nvals_y > 0) then
      offsets = [this%y_start, 1]
    else
      call finish(modname//'/cross_section_file_write', 'No horizontal cross-section dimensions are defined')
    end if

    call writestat_nc(this%ncid, 1, this%timeinfo, [rtimee], this%nrec, &
                      lraise=.true.)
    n1 = size(this%buffer,1)
    n2 = size(this%buffer,2)
    if (allocated(this%loc) .and. lcrosssection_add_slice_coordinate) then
      select case (this%slice_axis)
      case (coordinate_axis_x)
        slice_start = [1, offsets, this%nrec]
        slice_count = [1, n1, n2, 1]
      case (coordinate_axis_y)
        slice_start = [offsets(1), 1, offsets(2), this%nrec]
        slice_count = [n1, 1, n2, 1]
      case (coordinate_axis_z, coordinate_axis_zs)
        slice_start = [offsets, 1, this%nrec]
        slice_count = [n1, n2, 1, 1]
      end select
      call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, this%nrec, n1, n2, &
                        slice_start=slice_start, slice_count=slice_count)
    else
      call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, &
                        this%nrec, dim1=n1, dim2=n2, offsets=offsets)
    end if

    !$acc parallel loop collapse(3) default(present) if(this%lgpu)
    do ivar = 1, this%nvar
      do n2 = 1, size(this%buffer, dim=2)
        do n1 = 1, size(this%buffer, dim=1)
          this%buffer(n1,n2,ivar) = 0.0_field_r
        end do
      end do
    end do

  end subroutine cross_section_file_write

  !> Setup a pointer to the buffer of a variable.
  !!
  !! @note Lower bounds of the pointer will be set to 2 for horizontal directions.
  subroutine cross_section_file_get_pointer(this, name, ptr)

    class(cross_section_file_t), target, intent(in) :: this
    character(len=*),                    intent(in) :: name

    real(field_r), pointer, intent(out) :: ptr(:,:)

    character(len=*), parameter :: routine = &
      modname//'/cross_section_file_get_pointer'

    integer :: id
    integer :: lbound_1 !< Lower bound of first pointer dimension
    integer :: lbound_2 !< Lower bound of second pointer dimension

    id = this%get_var_id(name)

    ! Set lower bounds to 2 so that we can easily access pointers and
    ! fields in conjunction
    lbound_1 = 2
    lbound_2 = 2

    ! For vertical slices, the second dimension (= vertical) starts from 1
    if (.not. (this%nx > 1 .and. this%ny > 1)) lbound_2 = 1

    ptr(lbound_1:,lbound_2:) => this%buffer(:,:,id)

  end subroutine cross_section_file_get_pointer

  !> Constructor; initialize a NetCDF file containing 3d field dumps.
  function field_dump_file_init(filename, nz, nzs, ncoarse, klo, khi, lgpu) &
    result(this)

    character(len=*), intent(in) :: filename !< Name of the file.

    integer, intent(in), optional :: nz      !< Number of vertical levels.
    integer, intent(in), optional :: nzs     !< Number of vertical levels in the soil grid.
    integer, intent(in), optional :: ncoarse !< Coarse graining factor (e.g.: 2 means saving only half of the data).
    integer, intent(in), optional :: klo     !< Vertical lower bound.
    integer, intent(in), optional :: khi     !< Vertical upper bound.
    logical, intent(in), optional :: lgpu    !< Allocate buffer on GPU.

    type(field_dump_file_t) :: this !< New field dump file object.

    character(len=*), parameter :: routine = modname//'/field_dump_file_open'

    if (.not. present(nz) .and. .not. present(nzs)) then
      call finish(routine, 'field dump file has to have at least one&
        & vertical dimension')
    end if

    if (present(ncoarse)) this%ncoarse = ncoarse

    if (present(klo)) then
      this%klo = klo
    else
      this%klo = 1
    end if

    if (present(khi)) then
      this%khi = khi
    else
      this%khi = kmax
    end if

    if (present(lgpu)) this%lgpu = lgpu

    if (NC_HAVE_PARALLEL) then
      call this%set_filename(filename)
      this%nx = itot
      this%ny = jtot
      this%x_start = myidx * (imax / this%ncoarse) + 1
      this%y_start = myidy * (jmax / this%ncoarse) + 1
    else
      call this%set_filename(trim(output_prefix)//filename, suffix=cmyid)
      this%nx = imax
      this%ny = jmax
      this%x_start = 1
      this%y_start = 1
    end if

    this%nx = this%nx / this%ncoarse
    this%ny = this%ny / this%ncoarse
    this%nvals_x = imax / this%ncoarse
    this%nvals_y = jmax / this%ncoarse

    if (present(nz)) this%nz = khi - klo + 1 ! Passed value of nz not actually used...

  end function field_dump_file_init

  !> Open the NetCDF file, define dimensions and allocate memory.
  subroutine field_dump_file_open(this)

    class(field_dump_file_t), intent(inout) :: this

    integer :: n1, n2, n3, ivar

    if (NC_HAVE_PARALLEL) then
      call open_nc(this%filename, this%ncid, this%nrec, n1=this%nx, &
                   n2=this%ny, n3=this%nz, ns=this%nzs, comm=comm3d)
    else
      call open_nc(this%filename, this%ncid, this%nrec, n1=this%nx, &
                   n2=this%ny, n3=this%nz, ns=this%nzs)
    end if

    call nctiminfo(this%timeinfo)

    call define_nc(this%ncid, 1, this%timeinfo, lcollective=.true.)
    if (this%nrec == 0) then
      call writestat_dims_nc(this%ncid, ncoarse=this%ncoarse, klow=this%klo, &
                             offset_x=this%x_start, offset_y=this%y_start)
    end if

    call define_nc(this%ncid, this%nvar, this%names, lcollective=.true.)

    if (this%nz > 0) then
      n3 = this%nz
    else
      n3 = this%nzs
    end if

    allocate(this%buffer(this%nvals_x,this%nvals_y,n3,this%nvar))

    do ivar = 1, this%nvar
      do n3 = 1, size(this%buffer, dim=3)
        do n2 = 1, size(this%buffer, dim=2)
          do n1 = 1, size(this%buffer, dim=1)
            this%buffer(n1,n2,n3,ivar) = 0.0_field_r
          end do
        end do
      end do
    end do

    !$acc enter data copyin(this, this%buffer) if(this%lgpu)

  end subroutine field_dump_file_open

  !> Write data to disk.
  subroutine field_dump_file_write(this)

    class(field_dump_file_t), intent(inout) :: this

    integer :: n1, n2, n3, ivar

    !$acc update host(this%buffer) if(this%lgpu)

    call writestat_nc(this%ncid, 1, this%timeinfo, [rtimee], this%nrec, &
                      lraise=.true.)
    call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, &
                      this%nrec, dim1=this%nvals_x, dim2=this%nvals_y, &
                      dim3=size(this%buffer, dim=3), &
                      offsets=[this%x_start, this%y_start, 1])

    !$acc parallel loop collapse(4) default(present) if(this%lgpu)
    do ivar = 1, this%nvar
      do n3 = 1, size(this%buffer, dim=3)
        do n2 = 1, size(this%buffer, dim=2)
          do n1 = 1, size(this%buffer, dim=1)
            this%buffer(n1,n2,n3,ivar) = 0.0_field_r
          end do
        end do
      end do
    end do

  end subroutine field_dump_file_write

  !> Setup a pointer to the buffer of a variable.
  !!
  !! @note Lower bounds of the pointer will be set to 2 for horizontal directions.
  subroutine field_dump_file_get_pointer(this, name, ptr)

    class(field_dump_file_t), target, intent(in) :: this
    character(len=*),                 intent(in) :: name

    real(field_r), pointer, intent(out) :: ptr(:,:,:)

    character(len=*), parameter :: routine = &
      modname//'/field_dump_file_get_pointer'

    integer :: id

    id = this%get_var_id(name)

    if (id < 0) then
      call finish(routine, 'variable '//trim(name)//' not found')
    end if

    ptr(2:,2:,1:) => this%buffer(:,:,:,id)

  end subroutine field_dump_file_get_pointer

  !> Constructor; initialize a NetCDF file containing SLURB 3D data. (z,x,y) instead of (x,y,z)!
  function slurb_3d_file_init(filename, nzs, ncoarse, lgpu) &
    result(this)

    character(len=*), intent(in) :: filename !< Name of the file.

    integer, intent(in), optional :: nzs     !< Number of vertical levels in the soil grid.
    integer, intent(in), optional :: ncoarse !< Coarse graining factor.
    logical, intent(in), optional :: lgpu    !< Allocate buffer on GPU.

    type(slurb_3d_file_t) :: this !< New slurb 3D file object.

    character(len=*), parameter :: routine = modname//'/slurb_3d_file_init'

    if (.not. present(nzs)) then
      call finish(routine, 'slurb 3d file needs nzs vertical dimension')
    end if

    if (present(ncoarse)) this%ncoarse = ncoarse

    if (present(lgpu)) this%lgpu = lgpu

    if (NC_HAVE_PARALLEL) then
      call this%set_filename(filename)
      this%nx = itot
      this%ny = jtot
      this%x_start = myidx * (imax / this%ncoarse) + 1
      this%y_start = myidy * (jmax / this%ncoarse) + 1
    else
      call this%set_filename(trim(output_prefix)//filename, suffix=cmyid)
      this%nx = imax
      this%ny = jmax
      this%x_start = 1
      this%y_start = 1
    end if

    this%nx = this%nx / this%ncoarse
    this%ny = this%ny / this%ncoarse
    this%nvals_x = imax / this%ncoarse
    this%nvals_y = jmax / this%ncoarse

    this%nzs = nzs

  end function slurb_3d_file_init

  !> Open the NetCDF file, define dimensions and allocate memory.
  subroutine slurb_3d_file_open(this)

    class(slurb_3d_file_t), intent(inout) :: this

    integer :: n1, n2, nlev, ivar

    if (NC_HAVE_PARALLEL) then
      call open_nc(this%filename, this%ncid, this%nrec, n1=this%nx, &
                   n2=this%ny, ns=this%nzs, comm=comm3d)
    else
      call open_nc(this%filename, this%ncid, this%nrec, n1=this%nx, &
                   n2=this%ny, ns=this%nzs)
    end if

    call nctiminfo(this%timeinfo)

    call define_nc(this%ncid, 1, this%timeinfo, lcollective=.true.)
    if (this%nrec == 0) then
      call writestat_dims_nc(this%ncid, ncoarse=this%ncoarse, &
                             offset_x=this%x_start, offset_y=this%y_start)
    end if

    call define_nc(this%ncid, this%nvar, this%names, lcollective=.true.)

    nlev = this%nzs
    allocate(this%buffer(nlev,this%nvals_x,this%nvals_y,this%nvar))

    do ivar = 1, this%nvar
      do n2 = 1, this%nvals_y
        do n1 = 1, this%nvals_x
          do nlev = 1, size(this%buffer, dim=1)
            this%buffer(nlev,n1,n2,ivar) = 0.0_field_r
          end do
        end do
      end do
    end do

    !$acc enter data copyin(this, this%buffer) if(this%lgpu)

  end subroutine slurb_3d_file_open

  !> Write data to disk.
  subroutine slurb_3d_file_write(this)

    class(slurb_3d_file_t), intent(inout) :: this

    integer :: n1, n2, nlev, ivar

    !$acc update host(this%buffer) if(this%lgpu)

    call writestat_nc(this%ncid, 1, this%timeinfo, [rtimee], this%nrec, &
                      lraise=.true.)
    call writestat_nc(this%ncid, this%nvar, this%names, this%buffer, &
                      this%nrec, dim1=size(this%buffer, dim=1), &
                      dim2=this%nvals_x, dim3=this%nvals_y, &
                      offsets=[1, this%x_start, this%y_start])

    !$acc parallel loop collapse(4) default(present) if(this%lgpu)
    do ivar = 1, this%nvar
      do n2 = 1, this%nvals_y
        do n1 = 1, this%nvals_x
          do nlev = 1, size(this%buffer, dim=1)
            this%buffer(nlev,n1,n2,ivar) = 0.0_field_r
          end do
        end do
      end do
    end do

  end subroutine slurb_3d_file_write

  !> Setup a pointer to the buffer of a variable.
  !!
  !! @note Lower bounds of horizontal pointer dimensions are set to 2.
  subroutine slurb_3d_file_get_pointer(this, name, ptr)

    class(slurb_3d_file_t), target, intent(in) :: this
    character(len=*),              intent(in) :: name

    real(field_r), pointer, intent(out) :: ptr(:,:,:)

    character(len=*), parameter :: routine = &
      modname//'/slurb_3d_file_get_pointer'

    integer :: id

    id = this%get_var_id(name)

    if (id < 0) then
      call finish(routine, 'variable '//trim(name)//' not found')
    end if

    ptr(1:,2:,2:) => this%buffer(:,:,:,id)

  end subroutine slurb_3d_file_get_pointer

end module modnetcdf_file_t

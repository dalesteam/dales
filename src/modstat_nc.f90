!> \file modstat_nc.f90
!!  Background routines to write NetCDF output

!>
!!  Background routines to write NetCDF output.
!>
!! All calls to the netcdf library should be directed through here.
!! Inspired on the UCLA-LES routine by Bjorn Stevens.
!!  \author Thijs Heus,MPI-M
!!  \par Revision list
!!  \todo documentation
!!   \todo restartfiles in NetCDF?
!  This file is part of DALES.
!
! DALES is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! DALES is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
!  Copyright 1993-2026 Delft University of Technology, Wageningen University, Utrecht University, KNMI
!
module modstat_nc
    use, intrinsic :: iso_fortran_env
    use netcdf
  use modglobal,    only: imax, jmax, itot, jtot
    use modprecision, only: field_r
    use modmpi,       only: myid, comm3d, myidx, myidy, mpi_info_null, mpi_comm
    use modlogging, only: finish, warning
    implicit none

    character(len=*), parameter :: modname = 'modstat_nc'

#if defined(NC_HAS_PARALLEL)
    logical :: NC_HAVE_PARALLEL = .true.
#else
    logical :: NC_HAVE_PARALLEL = .false.
#endif

    logical :: lnetcdf = .true.
    logical :: lsync   = .false.     ! Sync NetCDF file after each writestat_*_nc
    logical :: lclassic = .false.    ! Create netCDF in CLASSIC format (less RAM usage, compression not supported)
    logical :: lparallel = .false.    !< Enable parallel I/O when supported by the library and when running with MPI.
    integer :: deflate = 2           ! Deflate level for netCDF files (only for NETCDF4 format)
    logical :: lxychunk_tot = .false.  !< Use total domain size for xy chunking (default: left to NetCDF library)
    logical :: lxychunk_mpi = .false.  !< Use MPI subdomain size for xy chunking (default: left to NetCDF library)
    logical :: lcrosssection_coordinate = .true.

    integer, save :: timeID=0, ztID=0, zmID=0, xtID=0, xmID=0, ytID=0, ymID=0,ztsID=0, zqID=0, indexID=0
    real(kind=4) :: nc_fillvalue = -999.

    interface nchandle_error
      module procedure nchandle_error_print
      module procedure nchandle_error_noprint
    end interface nchandle_error
!> The only interface necessary to write data to netcdf, regardless of the dimensions.
    interface writestat_nc
      module procedure writestat_time_nc
      module procedure writestat_time_nc_float
      module procedure writestat_1D_nc
      module procedure writestat_1D_nc_float
      module procedure writestat_2D_nc
      module procedure writestat_2D_nc_float
      module procedure writestat_3D_nc
      module procedure writestat_3D_short_nc
      module procedure writestat_3D_nc_float
    end interface writestat_nc

    !> Read a field from a netCDF file by its name
    interface read_nc_field
        module procedure read_nc_field_1D_real4
        module procedure read_nc_field_1D_real8
        module procedure read_nc_field_1D_int
        module procedure read_nc_field_2D_real4
        module procedure read_nc_field_2D_real8
        module procedure read_nc_field_2D_int
        module procedure read_nc_field_3D_real4
        module procedure read_nc_field_3D_real8
        module procedure read_nc_field_3D_int
    end interface read_nc_field

    interface read_nc_attribute
      module procedure read_nc_attribute_char
      module procedure read_nc_attribute_r4
      module procedure read_nc_attribute_r8
      module procedure read_nc_attribute_logical
    end interface read_nc_attribute

    private :: read_nc_field_1D_real4
    private :: read_nc_field_1D_real8
    private :: read_nc_field_1D_int
    private :: read_nc_field_2D_real4
    private :: read_nc_field_2D_real8
    private :: read_nc_field_2D_int
    private :: read_nc_field_3D_real4
    private :: read_nc_field_3D_real8
    private :: read_nc_field_3D_int

    private :: read_nc_attribute_char
    private :: read_nc_attribute_r4
    private :: read_nc_attribute_r8
    private :: read_nc_attribute_logical

    private :: modname
    private :: finish

    private :: nchandle_error_noprint
    private :: nchandle_error_print

contains

  subroutine get_grid_dimension_codes(u_dims, v_dims, w_dims, scalar_dims)
    implicit none

    character(len=4), intent(out) :: u_dims, v_dims, w_dims, scalar_dims

    u_dims = 'mttt'
    v_dims = 'tmtt'
    w_dims = 'ttmt'
    scalar_dims = 'tttt'
  end subroutine get_grid_dimension_codes

  subroutine crosssection_dimensions(plane, u_dims, v_dims, w_dims, scalar_dims, soil, slice_coordinate)
    use modglobal, only: crosssection_xy, crosssection_xz, crosssection_yz
    implicit none
    logical, intent(in), optional :: soil, slice_coordinate

    integer, intent(in) :: plane
    character(len=*), intent(out), optional :: u_dims, v_dims, w_dims, scalar_dims
    character(len=4) :: base_u_dims, base_v_dims, base_w_dims, base_scalar_dims
    logical :: lsoil, lslice_coordinate

    lsoil = .false.
    if (present(soil)) lsoil = soil
    lslice_coordinate = .false.
    if (present(slice_coordinate)) lslice_coordinate = slice_coordinate
    if (lsoil .and. (present(u_dims) .or. present(v_dims) .or. present(w_dims))) then
      call finish('modstat_nc/crosssection_dimensions', 'Soil cross sections only support scalar dimensions')
    end if

    select case (plane)
    case (crosssection_xy)
      base_u_dims = 'mt0t'
      base_v_dims = 'tm0t'
      base_w_dims = 'tt0t'
      base_scalar_dims = 'tt0t'
    case (crosssection_xz)
      base_u_dims = 'm0tt'
      base_v_dims = 't0tt'
      base_w_dims = 't0mt'
      base_scalar_dims = 't0tt'
    case (crosssection_yz)
      base_u_dims = '0ttt'
      base_v_dims = '0mtt'
      base_w_dims = '0tmt'
      base_scalar_dims = '0ttt'
    case default
      call finish('modstat_nc/crosssection_dimensions', 'Unknown cross-section plane')
    end select
    if (lslice_coordinate) then
      call get_grid_dimension_codes(base_u_dims, base_v_dims, base_w_dims, base_scalar_dims)
    end if
    if (lsoil .and. plane /= crosssection_xy) then
      if (present(scalar_dims)) scalar_dims = trim(base_scalar_dims)//'s'
    else
      if (present(scalar_dims)) scalar_dims = base_scalar_dims
    end if
    if (.not. lsoil) then
      if (present(u_dims)) u_dims = base_u_dims
      if (present(v_dims)) v_dims = base_v_dims
      if (present(w_dims)) w_dims = base_w_dims
    end if
  end subroutine crosssection_dimensions

  subroutine initstat_nc
    use modglobal, only : ifnamopt,fname_options,checknamelisterror
    use modmpi,    only : mpierr,comm3d,myid,D_MPI_BCAST
    use fortran_support, only : nnml_output, warning
    implicit none

    character(len=*), parameter :: routine = modname//'/initstat_nc'

    integer             :: ierr

    namelist/NAMNETCDFSTATS/ &
    lnetcdf, lsync, lclassic, lparallel, deflate, lxychunk_tot, lxychunk_mpi, lcrosssection_coordinate

    if(myid==0)then
      open(ifnamopt,file=fname_options,status='old',iostat=ierr)
      read (ifnamopt,NAMNETCDFSTATS,iostat=ierr)
      call checknamelisterror(ierr, ifnamopt, 'NAMNETCDFSTATS')
      write(nnml_output, NAMNETCDFSTATS)
      close(ifnamopt)
    end if

    call D_MPI_BCAST(lnetcdf     ,1, 0,comm3d,mpierr)
    call D_MPI_BCAST(lsync       ,1, 0,comm3d,mpierr)
    call D_MPI_BCAST(lclassic    ,1, 0,comm3d,mpierr)
    call D_MPI_BCAST(lparallel   ,1, 0,comm3d,mpierr)
    call D_MPI_BCAST(deflate     ,1, 0,comm3d,mpierr)
    call D_MPI_BCAST(lxychunk_tot,1, 0,comm3d,mpierr)
    call D_MPI_BCAST(lxychunk_mpi,1, 0,comm3d,mpierr)
    call D_MPI_BCAST(lcrosssection_coordinate,1, 0,comm3d,mpierr)

    if (lxychunk_mpi .and. lxychunk_tot) then
      call finish(routine, "Can't have both lxychunk_mpi and lxychunk_tot set to true. Please choose one, or none.")
    end if

    if (lparallel) then
      if (.not. NC_HAVE_PARALLEL) then
        call warning(routine, 'Parallel I/O requested but not supported by the&
          & NetCDF library. Falling back to serial I/O.')
      else
        call warning(routine, 'Using parallel I/O for NetCDF output. Please note that DALES may hang or crash when run in the same folder as a run without parallel netcdf, or different dimensions/chunk sizes.')
        if (deflate > 0) then
          call warning(routine, 'Parallel NetCDF with compression (deflate > 0) can fail with HDF5 collective chunk writes on some stacks! Also, performance can be degraded.')
        end if
      end if
      call warning(routine, 'Warm starts do not work with parallel I/O yet.')
    else
      NC_HAVE_PARALLEL = .false.
    end if

  end subroutine initstat_nc
!
! ----------------------------------------------------------------------
!> Subroutine Open_NC: Opens a NetCDF File and identifies starting record
!
  subroutine open_nc (fname, ncid,nrec,n1, n2, n3, ns, nq, nindex, comm)
    use modglobal, only : author,version,rtimee
    use modversion, only : git_version
    implicit none
    integer, intent (out) :: ncid,nrec
    integer, optional, intent (in) :: n1, n2, n3, ns, nq
    integer, optional, intent (in) :: nindex !< Size of the 'index' dimension; when given, xt/yt/xm/ym become auxiliary coordinate variables on 'index' instead of self-indexed coordinate dimensions.
    character (len=40), intent (in) :: fname
    type(mpi_comm), intent(in), optional :: comm

    character(len=*), parameter :: routine = modname//'/open_nc'

    character (len=12):: date='',time=''
    integer :: iret,varid,ncall,RecordDimID,old_fill_mode
    real, allocatable :: xtimes(:)
    logical :: exans

    inquire(file=trim(fname),exist=exans)

    ncall = 0
    if (.not.exans) then
      call date_and_time(date,time)
      if (lclassic) then
         call nchandle_error(nf90_create(fname,NF90_CLASSIC_MODEL,ncid))
      else
        if (present(comm) .and. NC_HAVE_PARALLEL) then
          call nchandle_error(nf90_create(fname, NF90_NETCDF4, ncid, &
                                          comm=comm%mpi_val, info=mpi_info_null%mpi_val))
        else
          call nchandle_error(nf90_create(fname,NF90_NETCDF4,ncid))
        end if
      end if
      call nchandle_error(nf90_set_fill(ncid, NF90_NOFILL, old_fill_mode))

      call nchandle_error(ncid,nf90_put_att(ncid,NF90_GLOBAL,'title',fname))
      call nchandle_error(ncid,nf90_put_att(ncid,NF90_GLOBAL,'history','Created on '//trim(date)//' at '//trim(time)))
      call nchandle_error(ncid,nf90_put_att(ncid, NF90_GLOBAL, 'Source',trim(version)//' git: '//trim(git_version)))
      call nchandle_error(ncid,nf90_put_att(ncid, NF90_GLOBAL, 'Author',trim(author)))
      call nchandle_error(ncid,nf90_def_dim(ncID, 'time', NF90_UNLIMITED, timeID))
      if (present(nindex)) then
        if (nindex > 0) then
          ! Indexed mode: a single 'index' dimension backs xt/yt/xm/ym as auxiliary
          ! coordinate variables, rather than creating separate xt/yt dimensions.
          call nchandle_error(ncid,nf90_def_dim(ncID, 'index', nindex, indexID))
          call nchandle_error(ncid,nf90_def_var(ncID,'index',NF90_INT,indexID,VarID))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','Point/profile index'))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','1'))
          if (present(n1)) then
            if (n1 > 0) then
              call nchandle_error(ncid,nf90_def_var(ncID,'xt',NF90_FLOAT,indexID,VarID))
              call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','West-East displacement of cell centers'))
              call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
              call nchandle_error(ncid,nf90_def_var(ncID,'xm',NF90_FLOAT,indexID,VarID))
              call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','West-East displacement of cell edges'))
              call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
            end if
          end if
          if (present(n2)) then
            if (n2 > 0) then
              call nchandle_error(ncid,nf90_def_var(ncID,'yt',NF90_FLOAT,indexID,VarID))
              call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','South-North displacement of cell centers'))
              call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
              call nchandle_error(ncid,nf90_def_var(ncID,'ym',NF90_FLOAT,indexID,VarID))
              call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','South-North displacement of cell edges'))
              call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
            end if
          end if
        end if
      else
        if (present(n1)) then
          if (n1 > 0) then
            call nchandle_error(ncid,nf90_def_dim(ncID, 'xt', n1, xtID))
            call nchandle_error(ncid,nf90_def_dim(ncID, 'xm', n1, xmID))
            call nchandle_error(ncid,nf90_def_var(ncID,'xt',NF90_FLOAT,xtID ,VarID))
            call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','West-East displacement of cell centers'))
            call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
            call nchandle_error(ncid,nf90_def_var(ncID,'xm',NF90_FLOAT,xmID,VarID))
            call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','West-East displacement of cell edges'))
            call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
          end if
        end if
        if (present(n2)) then
          if (n2 > 0) then
            call nchandle_error(ncid,nf90_def_dim(ncID, 'yt', n2, ytID))
            call nchandle_error(ncid,nf90_def_dim(ncID, 'ym', n2, ymID))
            call nchandle_error(ncid,nf90_def_var(ncID,'yt',NF90_FLOAT,ytID ,VarID))
            call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','South-North displacement of cell centers'))
            call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
            call nchandle_error(ncid,nf90_def_var(ncID,'ym',NF90_FLOAT,ymID,VarID))
            call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','South-North displacement of cell edges'))
            call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
          end if
        end if
      end if
      if (present(n3)) then
        if (n3 > 0) then
          call nchandle_error(ncid,nf90_def_dim(ncID, 'zt', n3, ztID))
          call nchandle_error(ncid,nf90_def_dim(ncID, 'zm', n3, zmID))
          call nchandle_error(ncid,nf90_def_var(ncID,'zt',NF90_FLOAT,(/ztID/) ,VarID))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','Vertical displacement of cell centers'))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
          call nchandle_error(ncid,nf90_def_var(ncID,'zm',NF90_FLOAT,(/zmID/),VarID))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','Vertical displacement of cell edges'))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
        end if
      end if
      if (present(ns)) then
        if (ns > 0) then
          call nchandle_error(ncid,nf90_def_dim(ncID, 'zts', ns, ztsID))
          call nchandle_error(ncid,nf90_def_var(ncID,'zts',NF90_FLOAT,(/ztsID/) ,VarID))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','Soil level depth of cell centers'))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
        end if
      end if
      if (present(nq)) then
        if (nq > 0) then
          call nchandle_error(ncid,nf90_def_dim(ncID, 'zq', nq, zqID))
          call nchandle_error(ncid,nf90_def_var(ncID,'zq',NF90_FLOAT,(/zqID/) ,VarID))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name','Heights of interface levels'))
          call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units','m'))
        end if
      end if

    else
       nrec = 0
       ncall= 0
       if (present(comm)) then
         call nchandle_error(nf90_open (trim(fname), NF90_WRITE, ncid, &
                             comm=comm%mpi_val, info=mpi_info_null%mpi_val))
       else
         call nchandle_error(nf90_open (trim(fname), NF90_WRITE, ncid))
       end if
       call nchandle_error(nf90_set_fill(ncid, NF90_NOFILL, old_fill_mode))
       call nchandle_error(ncid,nf90_inquire(ncid, unlimitedDimId = RecordDimID))
       call nchandle_error(ncid,nf90_inquire_dimension(ncid, RecordDimID, len=nrec))
       if (nrec>0) then
        call nchandle_error(ncid,nf90_inq_varid(ncid,'time',timeID))
        allocate (xtimes(nrec))
        call nchandle_error(ncid,nf90_get_var(ncid, timeId, xtimes(1:nrec)))

        ! Find the index where writing should continue.
        ! The next record to be written is ncall+1
        ! A warm start run does not write statistics immediately, thus
        ! fields up to and including the current time should be preserved.
        do while(xtimes(ncall+1)  <= rtimee)
            ncall=ncall+1
            if (ncall >= nrec) exit
        end do
        deallocate(xtimes)
       end if
       if (present(nindex)) then
        if (nindex > 0) then
         iret = nf90_inq_dimid(ncid,'index',indexId)
        end if
       end if
       if (present(n1)) then
         iret = nf90_inq_dimid(ncid,'xt',xtId)
         iret = nf90_inq_dimid(ncid,'xm',xmId)
       end if
       if (present(n2)) then
         iret = nf90_inq_dimid(ncid,'yt',ytId)
         iret = nf90_inq_dimid(ncid,'ym',ymId)
       end if
       if (present(n3)) then
         iret = nf90_inq_dimid(ncid,'zt',ztId)
         iret = nf90_inq_dimid(ncid,'zm',zmId)
       end if
       if (present(ns)) then
         iret = nf90_inq_dimid(ncid,'zts',ztsId)
       end if
       if (present(nq)) then
         iret = nf90_inq_dimid(ncid,'zq',zqId)
       end if
    end if
    nrec = ncall

    iret = nf90_enddef(ncID)
    ! Fails with  NetCDF: Operation not allowed in data mode
    ! when the netCDF files already exist

  end subroutine open_nc

  !
  ! ----------------------------------------------------------------------
  !> Subroutine Define_NC: Defines the structure of the nc file (if not
  !! already open)
  !
  subroutine define_nc(ncID, nVar, sx, lcollective, index_dim)
    implicit none
    character(len=*), parameter :: routine = modname//'/define_nc'
    integer, intent (in) :: nVar, ncID
    character (*), intent (in) :: sx(nVar,4) ! NC variable name, long name, units, dimension string
    logical, intent(in), optional :: lcollective
    character (*), intent (in), optional :: index_dim(nVar,1) ! which dimension string to use when we have indexed dims instead of actual dims.
    integer, save ::  dim_mttt(4) = 0, dim_tmtt(4) = 0, dim_ttmt(4) = 0, dim_tttt(4) = 0, &
                      dim_tt(2)= 0, dim_mt(2)= 0,dim_t0tt(3)=0,dim_m0tt(3)=0,dim_t0mt(3)=0,dim_tt0t(3)=0, &
                      dim_mt0t(3)=0,dim_tm0t(3)=0,dim_0ttt(3)=0,dim_0mtt(3)=0,dim_0tmt(3)=0,&
                      dim_tts(2)=0,dim_t0tts(3)=0,dim_0ttts(3)=0,dim_tttts(4)=0,dim_qt(2)=0,dim_tttts_slurb(4)=0, &
                      dim_it(2)=0, dim_izt(3)=0, dim_izmt(3)=0, dim_izst(3)=0

    integer :: iret, n, VarID

    logical :: use_parallel !< whether we want to use parallel netcdf output

    integer :: xt_chunksize, xm_chunksize, yt_chunksize, ym_chunksize, zt_chunksize, zm_chunksize, nsoil_chunksize, nq_chunksize, index_chunksize
    integer, allocatable :: chunking(:) !< the chunking sizes for a variable
    logical :: var_needs_chunking !< whether we want an individual var to be chunked (not for index vars)
    logical :: custom_chunking !< whether we want to use custom chunking (only for parallel netcdf)

    if (present(lcollective)) then
      use_parallel = (lcollective .and. NC_HAVE_PARALLEL .and. (.not. lclassic))
    else
      use_parallel = .false.
    end if
    custom_chunking = (lxychunk_tot .or. lxychunk_mpi) .and. use_parallel

    ! These calls are allowed to fail - not all files have all dimensions
    iret = nf90_inq_dimid(ncid,'time',timeId)
    iret = nf90_inq_dimid(ncid,'xt',xtId)
    iret = nf90_inq_dimid(ncid,'xm',xmId)
    iret = nf90_inq_dimid(ncid,'yt',ytId)
    iret = nf90_inq_dimid(ncid,'ym',ymId)
    iret = nf90_inq_dimid(ncid,'zt',ztId)
    iret = nf90_inq_dimid(ncid,'zm',zmId)
    iret = nf90_inq_dimid(ncid,'zts',ztsId)
    iret = nf90_inq_dimid(ncid,'zq',zqId)
    iret = nf90_inq_dimid(ncid,'index',indexId)
    iret = nf90_redef(ncid)
    dim_tt = (/ztId,timeId/)
    dim_mt = (/zmId,timeId/)

    dim_t0tt= (/xtID,ztID,timeId/)! thermo point
    dim_t0mt= (/xtID,zmID,timeId/)! zpoint
    dim_m0tt= (/xmID,ztID,timeId/)! upoint
    dim_tt0t= (/xtID,ytID,timeId/)! thermo point
    dim_tm0t= (/xtID,ymID,timeId/)! vpoint
    dim_mt0t= (/xmID,ytID,timeId/)! upoint
    dim_0ttt= (/ytID,ztID,timeId/)! thermo point
    dim_0tmt= (/ytID,zmID,timeId/)! wpoint
    dim_0mtt= (/ymID,ztID,timeId/)! vpoint

    dim_tttt= (/xtID,ytID,ztID,timeId/)! thermo point
    dim_ttmt= (/xtID,ytID,zmID,timeId/)! zpoint
    dim_mttt= (/xmID,ytID,ztID,timeId/)! upoint
    dim_tmtt= (/xtID,ymID,ztId,timeId/)! ypoint

    dim_tts = (/ztsId,timeId/)
    dim_t0tts= (/xtID,ztsID,timeId/)! thermo soil point
    dim_0ttts= (/ytID,ztsID,timeId/)! thermo point
    dim_tttts= (/xtID,ytID,ztsID,timeId/)! thermo point
    dim_tttts_slurb= (/ztsID,xtID,ytID,timeId/)! thermo point

    dim_qt = (/zqId,timeId/)

    ! Indexed dim types: index + z (or soil) + time
    dim_it   = (/indexID, timeId/)
    dim_izt  = (/indexID, ztID,  timeId/)
    dim_izmt = (/indexID, zmID,  timeId/)
    dim_izst = (/indexID, ztsID, timeId/)

    ! Query actual z/soil/quadrant dimension lengths, as we don't have access to klow, khigh etc.
    xt_chunksize = 1; xm_chunksize = 1; yt_chunksize = 1; ym_chunksize = 1
    zt_chunksize = 1; zm_chunksize = 1; nsoil_chunksize = 1; nq_chunksize = 1; index_chunksize = 1
    if (custom_chunking) then
      if (ztID /= 0) iret = nf90_inquire_dimension(ncid, ztID, len=zt_chunksize)
      if (zmID /= 0) iret = nf90_inquire_dimension(ncid, zmID, len=zm_chunksize)
      if (ztsID /= 0) iret = nf90_inquire_dimension(ncid, ztsID, len=nsoil_chunksize)
      if (zqID /= 0) iret = nf90_inquire_dimension(ncid, zqID, len=nq_chunksize)
      if (indexID /= 0) iret = nf90_inquire_dimension(ncid, indexID, len=index_chunksize)
      if (lxychunk_mpi) then
        xt_chunksize = imax
        xm_chunksize = imax
        yt_chunksize = jmax
        ym_chunksize = jmax
      end if
      if (lxychunk_tot) then
        xt_chunksize = itot
        xm_chunksize = itot
        yt_chunksize = jtot
        ym_chunksize = jtot
      end if
    end if

    do n=1,nVar
      iret = nf90_inq_varid(ncid, trim(sx(n,1)), VarID)
      if (iret == 0) cycle ! var already exists, so no need to redefine it. We'll need to set the parallel access mode later, though.
      ! we need to translate the dimension string to an integer array of dimension IDs, which is done by translate_dims_to_int, to clean up the code here.
      iret = nf90_def_var(ncID,sx(n,1),NF90_FLOAT,translate_dims_to_int(sx(n,4)) ,VarID)

      if (iret/=0) then
        write (*,*) 'nvar', nvar, sx(n,:)
        call nchandle_error(ncid,iret)
      end if

      if (present(index_dim)) then
        if (index_dim(n,1) /= sx(n,4)) then
          ! this variable has special index dimension handling, so we add the coordinates as attributes rather than dimensions
          ! we need to get a string like 'xt yt zm time' from the dimension translation array
          call nchandle_error(ncid, nf90_put_att(ncid, varid, 'coordinates', trim(translate_dims_to_str(index_dim(n,1)))))
        end if
      endif

      if (custom_chunking) then
        call translate_chunk(sx(n,4), chunking, var_needs_chunking)
        if (var_needs_chunking) then
          call nchandle_error(ncid,nf90_def_var_chunking(ncid,varID,NF90_CHUNKED,chunking))
        end if
      end if

      if (deflate > 0 .and. .not. lclassic) then
        call nchandle_error(ncid,nf90_def_var_deflate(ncid,varID, 0, 1, deflate_level = deflate))
        ! NETCDF4 only
      end if

      if (present(lcollective) .and. NC_HAVE_PARALLEL) then
        if (lcollective) then
          call nchandle_error(ncid,nf90_var_par_access(ncid, varid, NF90_COLLECTIVE))
        end if
      end if
      call nchandle_error(ncid,nf90_put_att(ncID,VarID,'long_name',sx(n,2)))
      call nchandle_error(ncid,nf90_put_att(ncID,VarID,'units',sx(n,3)))
      call nchandle_error(ncid,nf90_put_att(ncid, VarID, '_FillValue',nc_fillvalue))
      !fails "NetCDF: Not a valid data type or _FillValue type mismatch"
      !on Fugaku with netCDF-Fortran 4.5.2, netCDF 4.7.3

    end do
    ! a new loop over all variables, ensuring we're in the right collective state. this is always necessary, even if the file already exists.
    if (use_parallel) then
      do n=1,nVar
        iret = nf90_inq_varid(ncid, trim(sx(n,1)), VarID)
        if (iret == 0) then
          ! var already exists, but we still need to set the parallel access mode if requested, as the mode is not stored in the file.
          call nchandle_error(ncid,nf90_var_par_access(ncid, varid, NF90_COLLECTIVE))
        end if
      end do
    end if
    iret= nf90_enddef(ncID)

    contains


    subroutine translate_chunk(dim_name, chunk, requires_chunking)
      ! translate_chunk lives inside define_nc, so we know the dim lengths already
      character(*), intent(in) :: dim_name
      integer, allocatable, intent(out) :: chunk(:)
      logical, intent(out) :: requires_chunking
      integer :: time_chunk = 1
      requires_chunking = .true.
      select case(trim(dim_name))
        case ('time')
          chunk = ((/time_chunk/))
        case ('tt')
          chunk = ((/zt_chunksize, time_chunk/))
        case ('mt')
          chunk = ((/zm_chunksize, time_chunk/))
        case ('t0tt')
          chunk = ((/xt_chunksize, zt_chunksize, time_chunk/))
        case ('t0mt')
          chunk = ((/xt_chunksize, zm_chunksize, time_chunk/))
        case ('m0tt')
          chunk = ((/xm_chunksize, zt_chunksize, time_chunk/))
        case ('tt0t')
          chunk = ((/xt_chunksize, yt_chunksize, time_chunk/))
        case ('tm0t')
          chunk = ((/xt_chunksize, ym_chunksize, time_chunk/))
        case ('mt0t')
          chunk = ((/xm_chunksize, yt_chunksize, time_chunk/))
        case ('0ttt')
          chunk = ((/yt_chunksize, zt_chunksize, time_chunk/))
        case ('0tmt')
          chunk = ((/yt_chunksize, zm_chunksize, time_chunk/))
        case ('0mtt')
          chunk = ((/ym_chunksize, zt_chunksize, time_chunk/))
        case ('tttt')
          chunk = ((/xt_chunksize, yt_chunksize, zt_chunksize, time_chunk/))
        case ('ttmt')
          chunk = ((/xt_chunksize, yt_chunksize, zm_chunksize, time_chunk/))
        case ('mttt')
          chunk = ((/xm_chunksize, yt_chunksize, zt_chunksize, time_chunk/))
        case ('tmtt')
          chunk = ((/xt_chunksize, ym_chunksize, zt_chunksize, time_chunk/))
        case ('tts')
          chunk = ((/nsoil_chunksize, time_chunk/))
        case ('t0tts')
          chunk = ((/xt_chunksize, nsoil_chunksize, time_chunk/))
        case ('0ttts')
          chunk = ((/yt_chunksize, nsoil_chunksize, time_chunk/))
        case ('tttts')
          chunk = ((/xt_chunksize, yt_chunksize, nsoil_chunksize, time_chunk/))
        case ('tttts_slurb')
          chunk = ((/nsoil_chunksize, xt_chunksize, yt_chunksize, time_chunk/))
        case ('qt')
          chunk = ((/nq_chunksize, time_chunk/))
        case ('it')
          chunk = ((/1/))
          requires_chunking = .false.
        case ('izt')
          chunk = ((/1/))
          requires_chunking = .false.
        case ('izmt')
          chunk = ((/1/))
          requires_chunking = .false.
        case ('izst')
          chunk = ((/1/))
          requires_chunking = .false.
        case default
          call finish("define_nc/translate_chunk","Unrecognized dimension string: "//trim(dim_name))
      end select
    end subroutine translate_chunk

    function translate_dims_to_int(dim_name) result(dimension_translation)
      character(*), intent(in) :: dim_name
      integer, allocatable :: dimension_translation(:)
        select case(trim(dim_name))
          case ('time')
          dimension_translation = ((/timeID/))
        case ('tt')
          dimension_translation = dim_tt
        case ('mt')
          dimension_translation = dim_mt
        !2D Fields
        case ('t0tt')
          dimension_translation = dim_t0tt
        case ('t0mt')
          dimension_translation = dim_t0mt
        case ('m0tt')
          dimension_translation = dim_m0tt
        case ('tt0t')
          dimension_translation = dim_tt0t
        case ('tm0t')
          dimension_translation = dim_tm0t
        case ('mt0t')
          dimension_translation = dim_mt0t
        case ('0ttt')
          dimension_translation = dim_0ttt
        case ('0tmt')
          dimension_translation = dim_0tmt
        case ('0mtt')
          dimension_translation = dim_0mtt
        !3D Fields
        case ('tttt')
          dimension_translation = dim_tttt
        case ('mttt')
          dimension_translation = dim_mttt
        case ('tmtt')
          dimension_translation = dim_tmtt
        case ('ttmt')
          dimension_translation = dim_ttmt
        !Soil fields
        case ('tts')
          dimension_translation = dim_tts
        case ('t0tts')
          dimension_translation = dim_t0tts
        case ('0ttts')
          dimension_translation = dim_0ttts
        case ('tttts')
          dimension_translation = dim_tttts
        case ('tttts_slurb')
          dimension_translation = dim_tttts_slurb

        !Quadrant analysis fields
        case('qt')
          dimension_translation = dim_qt
        !Indexed scattered-point fields (index dimension instead of xt/yt as dims)
        case('it') ! Indexed scattered-point fields, time dimension only
          dimension_translation = dim_it
        case('izt') ! Indexed scattered-point fields, zt and time dimensions
          dimension_translation = dim_izt
        case('izmt') ! Indexed scattered-point fields, zm and time dimensions
          dimension_translation = dim_izmt
        case('izst') ! Indexed scattered-point fields, zts and time dimensions
          dimension_translation = dim_izst
        case default
          call finish("define_nc/translate_dims_to_int","Unrecognized dimension string: "//trim(dim_name))
        end select
    end function translate_dims_to_int

    function translate_dims_to_str(dim_name) result(dimension_translation)
      character(*), intent(in) :: dim_name
      character(len=80) :: dimension_translation
        select case(trim(dim_name))
          case ('time')
          dimension_translation = "time"
        case ('tt')
          dimension_translation = "zt time"
        case ('mt')
          dimension_translation = "zm time"
        !2D Fields
        case ('t0tt')
          dimension_translation = "xt zt time"
        case ('t0mt')
          dimension_translation = "xt zm time"
        case ('m0tt')
          dimension_translation = "xm zt time"
        case ('tt0t')
          dimension_translation = "xt yt time"
        case ('tm0t')
          dimension_translation = "xt ym time"
        case ('mt0t')
          dimension_translation = "xm yt time"
        case ('0ttt')
          dimension_translation = "yt zt time"
        case ('0tmt')
          dimension_translation = "yt zm time"
        case ('0mtt')
          dimension_translation = "ym zt time"
        !3D Fields
        case ('tttt')
          dimension_translation = "xt yt zt time"
        case ('mttt')
          dimension_translation = "xm yt zt time"
        case ('tmtt')
          dimension_translation = "xt ym zt time"
        case ('ttmt')
          dimension_translation = "xt yt zm time"
        !Soil fields
        case ('tts')
          dimension_translation = "zts time"
        case ('t0tts')
          dimension_translation = "xt zts time"
        case ('0ttts')
          dimension_translation = "yt zts time"
        case ('tttts')
          dimension_translation = "xt yt zts time"
        case ('tttts_slurb')
          dimension_translation = "zts xt yt time"

        !Quadrant analysis fields
        case('qt')
          dimension_translation = "zq time"
        !Indexed scattered-point fields (index dimension instead of xt/yt as dims)
        case('it')
          dimension_translation = "index time"
        case('izt')
          dimension_translation = "index zt time"
        case('izmt')
          dimension_translation = "index zm time"
        case('izst')
          dimension_translation = "index zts time"
        case default
          call finish("define_nc/translate_dims_to_str","Unrecognized dimension string: "//trim(dim_name))
        end select
    end function translate_dims_to_str

  end subroutine define_nc

  subroutine define_crosssection_coordinate(ncid, nvar, names, grid_dims, axis, location, writer_rank)
    use modglobal, only: dx, dy, zf, zh, coordinate_axis_x, coordinate_axis_y, coordinate_axis_z
    implicit none
    integer, intent(in)       :: ncid, nvar
    integer, intent(in)       :: axis !< the axis for which we slice the crosssection. 1=x, 2=y, 3=z
    integer, intent(in)       :: writer_rank
    character(*), intent(in)  :: names(nvar,4), grid_dims(nvar,1)
    real(field_r), intent(in) :: location

    integer                   :: coordinate_ids(2), ivar, level
    character(len=2)         :: coordinate_names(2)

    real(field_r)             :: staggered_location
    logical                   :: has_staggered

    ! we want a yz variable to look like var(yt, zt, time)
    ! var:coordinates = 'slice_x_m' for u, 'slice_x' otherwise
    select case (axis)
    case (coordinate_axis_x)
      coordinate_names = ['xt', 'xm']
      staggered_location = location - 0.5_field_r * dx
    case (coordinate_axis_y)
      coordinate_names = ['yt', 'ym']
      staggered_location = location - 0.5_field_r * dy
    case (coordinate_axis_z)
      coordinate_names = ['zt', 'zm']
      ! going to look up zh for prescribed zf later
      staggered_location = location
    case default
      call finish(modname, 'Invalid cross-section axis')
    end select

    has_staggered = .false.
    do ivar = 1, nvar
      ! check if any of the vars are a (xm/ym/zm) variable
      if (grid_dims(ivar,1)(axis:axis) == 'm') has_staggered = .true.
    end do

    ! crossxy, check which zm/zh belongs to our zt/zf
    if (axis == coordinate_axis_z .and. has_staggered) then
      level = findloc(zf, location, dim=1)
      if (level == 0) call finish(modname, 'Cross-section height is not a full level')
      staggered_location = zh(level)
    end if

    do ivar = 1, 2
      call nchandle_error(nf90_inq_varid(ncid, coordinate_names(ivar), coordinate_ids(ivar)))
    end do

    if (NC_HAVE_PARALLEL .and. .not. lclassic) then
      call nchandle_error(nf90_var_par_access(ncid, coordinate_ids(1), NF90_COLLECTIVE))
      call nchandle_error(nf90_var_par_access(ncid, coordinate_ids(2), NF90_COLLECTIVE))
    end if

    call nchandle_error(nf90_put_var(ncid, coordinate_ids(1), [location]))
    call nchandle_error(nf90_put_var(ncid, coordinate_ids(2), [staggered_location]))
  end subroutine define_crosssection_coordinate

  subroutine redefine_nc(ncid)
  implicit none
    integer, intent(in) :: ncid
    call nchandle_error(ncid,nf90_redef(ncid))
  end subroutine redefine_nc

  subroutine exitstat_nc(ncid)

   implicit none
   integer, intent(in) :: ncid
   integer status

   status = nf90_close(ncid)
   call nchandle_error(ncid,status)
 end subroutine exitstat_nc

 subroutine writestat_dims_nc(ncid, ncoarse, klow, proc, offset_x, offset_y, &
                              x_vals, y_vals, z_vals, index_vals)
    ! optional arguments ncoarse (coarsegraining in the horizontal directions)
    !                    klow    (lower bound for z. Upper bound is taken from the size of the dimension)
    !                    proc    (if present and length on horizontal cooridinates is 1 include processor starting edges and center)
    use modglobal, only : dx,dy,zf,zh,jmax,imax,x0,y0
    use modsurfdata, only : zsoilc,isurf
    use modlsmdata, only : z_soil
    use modmpi, only : myidx,myidy
    implicit none
    integer, intent(in) :: ncid
    integer, optional, intent(in) :: ncoarse, klow
    logical, optional, intent(in) :: proc
    integer, optional, intent(in) :: offset_x
    integer, optional, intent(in) :: offset_y
    real(field_r), optional, intent(in) :: x_vals(:) !< Values of x-coordinates of cell centers.
    real(field_r), optional, intent(in) :: y_vals(:) !< Values of y-coordinates of cell centers.
    real(field_r), optional, intent(in) :: z_vals(:) !< Values of z-coordinates of cell centers.
    integer, optional, intent(in) :: index_vals(:) !< Values of z-coordinates of cell centers.
    integer             :: i=0,iret,length,varid, nc
    integer             :: kl
    logical             :: lproc
    logical             :: do_parallel = .false.
    integer             :: xstart(1), ystart(1)
    integer             :: index_start(1)
    logical             :: l_indexed

    real(field_r), allocatable :: dim_vals_t(:)
    real(field_r), allocatable :: dim_vals_m(:)

    if (present(index_vals) .and. present(ncoarse)) then
      call finish('modstat_nc/writestat_dims_nc', 'index_vals and ncoarse cannot be used together')
    end if

    lproc = .false.
    if (present(ncoarse)) then
      nc = ncoarse
    else
      nc = 1
    end if
    if (present(klow)) then
      kl = klow
    else
      kl = 1
    end if
    if (present(proc)) then
      lproc = .true.
    end if
    if (present(offset_x)) then
      xstart = offset_x
    else
      xstart = 1
    end if
    if (present(offset_y)) then
      ystart = offset_y
    else
      ystart = 1
    end if
    if (present(index_vals)) then
      l_indexed = .true.
    else
      l_indexed = .false.
    end if

    ! In indexed mode xt/yt/xm/ym are auxiliary coordinate variables on 'index'
    ! rather than self-indexed coordinate dimensions.
    if (l_indexed) then
      ! Write canonical point/profile index values 1..N for the index coordinate.
      iret = nf90_inq_varid(ncid, 'index', varid)
      if (iret == nf90_noerr) then
        iret = nf90_inquire_dimension(ncid, indexID, len=length)
        ! Make sure we write indices in their right spot
        if (size(index_vals) > 0) then
          if (size(index_vals) == length) then
            index_start(1) = 1
          else
            index_start(1) = max(1, minval(index_vals))
          end if
          iret = nf90_put_var(ncid, varid, index_vals, start=index_start)
        end if
      end if

      ! --- Indexed mode: write x-coordinates to xt(index) / xm(index) ---
      iret = nf90_inq_varid(ncid, 'xt', varid)
      if (iret == nf90_noerr) then
        iret = nf90_inquire_dimension(ncid, indexID, len=length)
        if (present(x_vals)) then
          allocate(dim_vals_t, dim_vals_m, source=x_vals)
          dim_vals_m(:) = dim_vals_m(:) - 0.5_field_r * dx
        else
          allocate(dim_vals_t(length), dim_vals_m(length))
          do i = 1, length
            dim_vals_t(i) = real(i, kind=field_r)
            dim_vals_m(i) = real(i, kind=field_r) - 0.5_field_r
          end do
        end if
        iret = nf90_put_var(ncid, varid, dim_vals_t, start=xstart)
        iret = nf90_inq_varid(ncid, 'xm', varid)
        iret = nf90_put_var(ncid, varid, dim_vals_m, start=xstart)
        deallocate(dim_vals_t, dim_vals_m)
      end if
      ! --- Write y-coordinates to yt(index) / ym(index) ---
      iret = nf90_inq_varid(ncid, 'yt', varid)
      if (iret == nf90_noerr) then
        iret = nf90_inquire_dimension(ncid, indexID, len=length)
        if (present(y_vals)) then
          allocate(dim_vals_t, dim_vals_m, source=y_vals)
          dim_vals_m(:) = dim_vals_m(:) - 0.5_field_r * dy
        else
          allocate(dim_vals_t(length), dim_vals_m(length))
          do i = 1, length
            dim_vals_t(i) = real(i, kind=field_r)
            dim_vals_m(i) = real(i, kind=field_r) - 0.5_field_r
          end do
        end if
        iret = nf90_put_var(ncid, varid, dim_vals_t, start=ystart)
        iret = nf90_inq_varid(ncid, 'ym', varid)
        iret = nf90_put_var(ncid, varid, dim_vals_m, start=ystart)
        deallocate(dim_vals_t, dim_vals_m)
      end if
    else
      ! --- Regular mode: xt/yt are self-indexed coordinate dimensions ---
      ! Check if the x dimension is defined
      iret = nf90_inq_dimid(ncid, 'xt', xtid)
      if (iret == 0) then
        if (present(x_vals)) then ! User-provided coordinate values
          allocate(dim_vals_t, dim_vals_m, source=x_vals)
          dim_vals_m(:) = dim_vals_m(:) - 0.5 * dx
        else
          iret = nf90_inquire_dimension(ncid, xtid, len=length)
          ! length counts coarse points; if nc>1 length != imax
          ! if we're writing part of the file (parallel) we need to cap the length to the local slice size
          if (present(offset_x)) length = min(length, imax / nc)
          allocate(dim_vals_t(length), dim_vals_m(length))
          do i = 1, length
            dim_vals_t(i) = x0 + dx * (0.5 + nc * (i - 1))
            dim_vals_m(i) = x0 + dx * nc * (i - 1)
          end do
          ! length * nc = imax if we have the full domain in this direction
          if (length * nc == imax .or. lproc) then
            ! Add offset for this rank
            dim_vals_t(:) = dim_vals_t(:) + myidx * imax * dx
            dim_vals_m(:) = dim_vals_m(:) + myidx * imax * dx
          end if
        end if
        ! Now write the coordinate info
        iret = nf90_inq_varid(ncid, 'xt', varid)
        iret = nf90_put_var(ncid, varid, dim_vals_t, start=xstart)
        iret = nf90_inq_varid(ncid, 'xm', varid)
        iret = nf90_put_var(ncid, varid, dim_vals_m, start=xstart)
        deallocate(dim_vals_t, dim_vals_m)
      end if
      ! Now do the same for y
      iret = nf90_inq_dimid(ncid, 'yt', ytid)
      if (iret == 0) then
        if (present(y_vals)) then ! User-provided coordinate values
          allocate(dim_vals_t, dim_vals_m, source=y_vals)
          dim_vals_m(:) = dim_vals_m(:) - 0.5 * dy
        else
          iret = nf90_inquire_dimension(ncid, ytid, len=length)
          if (present(offset_y)) length = min(length, jmax / nc)
          allocate(dim_vals_t(length), dim_vals_m(length))
          do i = 1, length
            dim_vals_t(i) = y0 + dy * (0.5 + nc * (i - 1))
            dim_vals_m(i) = y0 + dy * nc * (i - 1)
          end do
          if (length * nc == jmax .or. lproc) then
            ! Add offset for this rank
            dim_vals_t(:) = dim_vals_t(:) + myidy * jmax * dy
            dim_vals_m(:) = dim_vals_m(:) + myidy * jmax * dy
          end if
        end if
        ! Now write the coordinate info
        iret = nf90_inq_varid(ncid, 'yt', varid)
        iret = nf90_put_var(ncid, varid, dim_vals_t, start=ystart)
        iret = nf90_inq_varid(ncid, 'ym', varid)
        iret = nf90_put_var(ncid, varid, dim_vals_m, start=ystart)
        deallocate(dim_vals_t, dim_vals_m)
      end if
    end if

    iret = nf90_inq_dimid(ncid, 'zt', ztid)

    if (iret == 0) then
      if (present(z_vals)) then
        allocate(dim_vals_t, dim_vals_m, source=z_vals)
        do i = 1, size(z_vals)
          dim_vals_m(i) = zh(findloc(zf, z_vals(i), dim=1))
        end do
      else
        iret = nf90_inquire_dimension(ncid, ztid, len=length)
        allocate(dim_vals_t(length), dim_vals_m(length))
        dim_vals_t(:) = zf(kl:kl+length-1)
        dim_vals_m(:) = zh(kl:kl+length-1)
      end if
      iret = nf90_inq_varid(ncid, 'zt', varid)
      iret = nf90_put_var(ncid, varid, dim_vals_t)
      iret = nf90_inq_varid(ncid, 'zm', varid)
      iret = nf90_put_var(ncid, varid, dim_vals_m)

      deallocate(dim_vals_t, dim_vals_m)
    end if

    if (isurf==1) then
      iret = nf90_inq_varid(ncid, 'zts', VarID)
      if (iret==0) iret = nf90_inquire_dimension(ncid, ztsID, len=length)
      if (iret==0) iret = nf90_put_var(ncid, varID, zsoilc(1:length),(/1/))
    else if (isurf==11) then
      iret = nf90_inq_varid(ncid, 'zts', VarID)
      if (iret==0) iret = nf90_inquire_dimension(ncid, ztsID, len=length)
      if (iret==0) iret = nf90_put_var(ncid, varID, z_soil(1:length),(/1/))
    end if

  end subroutine writestat_dims_nc

  subroutine writestat_dims_q_nc(ncid,k1,k2)
    use modglobal, only : dx,dy,zf,zh,jmax,imax,x0,y0
    use modsurfdata, only : zsoilc,isurf
    use modlsmdata, only : z_soil
    use modmpi, only : myidx,myidy
    implicit none

    character(len=*), parameter :: routine = modname//'/writestat_dims_q_nc'
    
    integer, intent(in) :: ncid,k1,k2
    integer             :: i=0,iret,length,varid
    iret = nf90_inq_varid(ncid, 'xt', VarID)
    if (iret==0) iret=nf90_inquire_dimension(ncid, xtID, len=length)
    if (iret==0) iret = nf90_put_var(ncid, varID, (/(x0+dx*(0.5+i)+myidx*imax*dx,i=0,length-1)/),(/1/))
    iret = nf90_inq_varid(ncid, 'xm', VarID)
    if (iret==0) iret=nf90_inquire_dimension(ncid, xmID, len=length)
    if (iret==0) iret = nf90_put_var(ncid, varID, (/(x0+dx*i+myidx*imax*dx,i=0,length-1)/),(/1/))

    iret = nf90_inq_varid(ncid, 'yt', VarID)
    if (iret==0) iret=nf90_inquire_dimension(ncid, ytID, len=length)
    if (iret==0) iret = nf90_put_var(ncid, varID, (/(y0+dy*(0.5+i)+myidy*jmax*dy,i=0,length-1)/),(/1/))
    iret = nf90_inq_varid(ncid, 'ym', VarID)
    if (iret==0) iret=nf90_inquire_dimension(ncid, ymID, len=length)
    if (iret==0) iret = nf90_put_var(ncid, varID, (/(y0+dy*i+myidy*jmax*dy,i=0,length-1)/),(/1/))

    iret = nf90_inq_varid(ncid, 'zt', VarID)
    if (iret==0) iret=nf90_inquire_dimension(ncid,ztID, len=length)
    if (iret==0) iret = nf90_put_var(ncid, varID, zf(1:length),(/1/))
    iret = nf90_inq_varid(ncid, 'zm', VarID)
    if (iret==0) iret=nf90_inquire_dimension(ncid, zmID, len=length)
    if (iret==0) iret = nf90_put_var(ncid, varID, zh(1:length),(/1/))
    if (isurf==1) then
      iret = nf90_inq_varid(ncid, 'zts', VarID)
      if (iret==0) iret = nf90_inquire_dimension(ncid, ztsID, len=length)
      if (iret==0) iret = nf90_put_var(ncid, varID, zsoilc(1:length),(/1/))
  else if (isurf==11) then
      iret = nf90_inq_varid(ncid, 'zts', VarID)
      if (iret==0) iret = nf90_inquire_dimension(ncid, ztsID, len=length)
      if (iret==0) iret = nf90_put_var(ncid, varID, z_soil(1:length),(/1/))
    end if

    iret = nf90_inq_varid(ncid, 'zq', VarID)
    if (iret==0) iret=nf90_inquire_dimension(ncid,zqID, len=length)
    if (length .ne. (1+k2-k1)) then
      call finish(routine, "Problem in writestat_dims_q_nc: not matching lengths. k1=",k1,", k2=" ,k2,", length=",length)
    endif
    if (iret==0) iret = nf90_put_var(ncid, varID, zh(k1:k2),(/1/))

  end subroutine writestat_dims_q_nc

  subroutine writestat_time_nc(ncid,nvar,ncname,vars,nrec,lraise)
    implicit none
    integer, intent(in)                      :: ncid,nvar
    integer, intent(inout)                   :: nrec
    real,dimension(nvar),intent(in)          :: vars
    character(*), dimension(:,:),intent(in)  :: ncname
    logical, intent(in)                      :: lraise

    integer :: n,varid
    if(lraise) then
      nrec = nrec+1
    end if
    do n=1,nvar
       call nchandle_error(ncid,nf90_inq_varid(ncid, ncname(n,1), VarID))
       call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(n), start=(/nrec/)))
    end do
    if (lsync) call sync_nc(ncid)
  end subroutine writestat_time_nc

  subroutine writestat_time_nc_float(ncid,nvar,ncname,vars,nrec,lraise)
    implicit none
    integer, intent(in)                      :: ncid,nvar
    integer, intent(inout)                   :: nrec
    real(real32),dimension(nvar),intent(in)          :: vars
    character(*), dimension(:,:),intent(in)  :: ncname
    logical, intent(in)                      :: lraise

    integer :: n,varid
    if(lraise) then
      nrec = nrec+1
    end if
    do n=1,nvar
       call nchandle_error(ncid,nf90_inq_varid(ncid, ncname(n,1), VarID))
       call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(n), start=(/nrec/)))
    end do
    if (lsync) call sync_nc(ncid)
  end subroutine writestat_time_nc_float

  subroutine writestat_1D_nc(ncid,nvar,ncname,vars,nrec,dim1,offsets)
    implicit none
    integer, intent(in)                      :: ncid,nvar,dim1
    integer, intent(in)                      :: nrec
    real,dimension(dim1,nvar),intent(in)     :: vars
    character(*), dimension(:,:),intent(in)  :: ncname
    integer, intent(in), optional            :: offsets(1)

    integer :: n,varid
    integer :: start(2)

    if (present(offsets)) then
      start(1) = offsets(1)
    else
      start(1) = 1
    end if
    start(2) = nrec

    do n=1,nvar
       call nchandle_error(ncid,nf90_inq_varid(ncid, ncname(n,1), VarID))
       call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,n),start,(/dim1,1/)))
    end do
    if (lsync) call sync_nc(ncid)
  end subroutine writestat_1D_nc

  subroutine writestat_1D_nc_float(ncid,nvar,ncname,vars,nrec,dim1,offsets)
    implicit none
    integer, intent(in)                      :: ncid,nvar,dim1
    integer, intent(in)                      :: nrec
    real(real32),dimension(dim1,nvar),intent(in)     :: vars
    character(*), dimension(:,:),intent(in)  :: ncname
    integer, intent(in), optional            :: offsets(1)

    integer :: n,varid
    integer :: start(2)

    if (present(offsets)) then
      start(1) = offsets(1)
    else
      start(1) = 1
    end if
    start(2) = nrec

    do n=1,nvar
       call nchandle_error(ncid,nf90_inq_varid(ncid, ncname(n,1), VarID))
       call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,n),start,(/dim1,1/)))
    end do
    if (lsync) call sync_nc(ncid)
  end subroutine writestat_1D_nc_float

  subroutine writestat_2D_nc(ncid,nvar,ncname,vars,nrec,dim1,dim2,offsets,slice_start,slice_count,slice_map)
    implicit none
    integer, intent(in)                      :: ncid,nvar,dim1,dim2
    integer, intent(in)                      :: nrec
    real,dimension(:,:,:),intent(in)         :: vars
    character(*), dimension(:,:),intent(in)  :: ncname
    integer, intent(in), optional            :: offsets(2)
    integer, intent(in), optional            :: slice_start(4), slice_count(4), slice_map(4)

    integer :: n,varid
    integer :: start(3)

    if (present(offsets)) then
      start(1:2) = offsets(:)
    else
      start(:) = 1
    end if

    start(3) = nrec

    do n=1,nvar
       call nchandle_error(ncid,nf90_inq_varid(ncid, ncname(n,1), VarID))
       if (present(slice_start)) then
        if (present(slice_map)) then
          call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,1:dim2,n), &
                       start=slice_start, count=slice_count, map=slice_map))
        else
          call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,1:dim2,n), &
                       start=slice_start, count=slice_count))
        end if
       else
        call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,1:dim2,n),start,(/dim1,dim2,1/)))
       end if
    end do
    if (lsync) call sync_nc(ncid)
  end subroutine writestat_2D_nc
  subroutine writestat_2D_nc_float(ncid,nvar,ncname,vars,nrec,dim1,dim2,offsets,slice_start,slice_count,slice_map)
    implicit none
    integer, intent(in)                      :: ncid,nvar,dim1,dim2
    integer, intent(in)                      :: nrec
    real(real32),dimension(:,:,:),intent(in)         :: vars
    character(*), dimension(:,:),intent(in)  :: ncname
    integer, intent(in), optional            :: offsets(2)
    integer, intent(in), optional            :: slice_start(4), slice_count(4), slice_map(4)

    integer :: n,varid
    integer :: start(3)

    if (present(offsets)) then
      start(1:2) = offsets(:)
    else
      start(1:2) = 1
    end if

    start(3) = nrec

    do n=1,nvar
       call nchandle_error(ncid,nf90_inq_varid(ncid, ncname(n,1), VarID))
       if (present(slice_start)) then
        if (present(slice_map)) then
          call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,1:dim2,n), &
                       start=slice_start, count=slice_count, map=slice_map))
        else
          call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,1:dim2,n), &
                       start=slice_start, count=slice_count))
        end if
       else
        call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,1:dim2,n),start,(/dim1,dim2,1/)))
       end if
    end do
    if (lsync) call sync_nc(ncid)
  end subroutine writestat_2D_nc_float
  subroutine writestat_3D_nc(ncid,nvar,ncname,vars,nrec,dim1,dim2,dim3,offsets)
    implicit none
    integer, intent(in)                      :: ncid,nvar,dim1,dim2,dim3
    integer, intent(in)                      :: nrec
    real,dimension(dim1,dim2,dim3,nvar),intent(in)       :: vars
    character(*), dimension(:,:),intent(in)  :: ncname
    integer, intent(in), optional            :: offsets(3)

    integer :: n,varid
    integer :: start(4)

    if (present(offsets)) then
      start(1:3) = offsets(:)
    else
      start(1:3) = 1
    end if

    start(4) = nrec

    do n=1,nvar
       call nchandle_error(ncid,nf90_inq_varid(ncid, ncname(n,1), VarID))
       call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,1:dim2,1:dim3,n),start,(/dim1,dim2,dim3,1/)))
    end do
    if (lsync) call sync_nc(ncid)
  end subroutine writestat_3D_nc
  subroutine writestat_3D_nc_float(ncid,nvar,ncname,vars,nrec,dim1,dim2,dim3,offsets)
    implicit none
    integer, intent(in)                      :: ncid,nvar,dim1,dim2,dim3
    integer, intent(in)                      :: nrec
    real(real32),dimension(dim1,dim2,dim3,nvar),intent(in)       :: vars
    character(*), dimension(:,:),intent(in)  :: ncname
    integer, intent(in), optional            :: offsets(3)

    integer :: n,varid
    integer :: start(4)

    if (present(offsets)) then
      start(1:3) = offsets(:)
    else
      start(1:3) = 1
    end if

    start(4) = nrec

    do n=1,nvar
       call nchandle_error(ncid,nf90_inq_varid(ncid, ncname(n,1), VarID))
       call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,1:dim2,1:dim3,n),start,(/dim1,dim2,dim3,1/)))
    end do
    if (lsync) call sync_nc(ncid)
  end subroutine writestat_3D_nc_float
  subroutine writestat_3D_short_nc(ncid,nvar,ncname,vars,nrec,dim1,dim2,dim3)
    implicit none
    integer, intent(in)                      :: ncid,nvar,dim1,dim2,dim3
    integer, intent(in)                      :: nrec
    integer(KIND=selected_int_kind(4)),dimension(dim1,dim2,dim3,nvar),intent(in)       :: vars
    character(*), dimension(:,:),intent(in)  :: ncname

    integer :: n,varid
    do n=1,nvar
       call nchandle_error(ncid,nf90_inq_varid(ncid, ncname(n,1), VarID))
       call nchandle_error(ncid,nf90_put_var(ncid, VarID, vars(1:dim1,1:dim2,1:dim3,n),(/1,1,1,nrec/),(/dim1,dim2,dim3,1/)))
    end do
    if (lsync) call sync_nc(ncid)
  end subroutine writestat_3D_short_nc
  !> Read a 1D integer field from a netCDF by its name.
  !!
  !! Optionally, a fill value can be provided, which the is used in case the
  !! requested variable is not found in the netCDF file. If optionally requirefill is set to false, the array is left as-is
  !! @param ncid ID of the opened netCDF file.
  !! @param varname Name of the variable to read.
  !! @param array Array to fill.
  !! @param fillvalue Default value to fill array with in case the variable
  !! is not found.
  !! @param requirefill Set to false to allow the array to left unfilled if the variable is missing.
  !! Use for arrays that are pre-initialized, which you want to replace with some user input.
  subroutine read_nc_field_1D_int(ncid, varname, array, start, count, fillvalue, requirefill)
    integer,       intent(in)           :: ncid
    character(*),  intent(in)           :: varname
    integer,       intent(inout)        :: array(:)
    integer,       intent(in), optional :: start
    integer,       intent(in), optional :: count
    integer,       intent(in), optional :: fillvalue
    logical,       intent(in), optional :: requirefill

    integer :: varid
    integer :: ierr
    integer :: start_(1), count_(1)
    logical :: requirefill_ = .true. !< default value which is actually used in the code, if requirefill is present, override this value.

    if (present(requirefill)) requirefill_ = requirefill

    ierr = nf90_inq_varid(ncid, varname, varid)

    if (present(start)) then 
      start_(1) = start
    else
      start_(1) = 1
    end if

    if (present(count)) then
      count_(1) = count
    else
      count_(1) = size(array)
    end if

    select case (ierr)
      case (NF90_ENOTVAR)
        if (requirefill_) then
          if (present(fillvalue)) then
            array(:) = fillvalue
          else
            call nchandle_error(ncid,ierr)
          end if
        else
          return
        endif
      case (NF90_NOERR)
        call nchandle_error(ncid,nf90_get_var(ncid, varid, array, start=start_, count=count_))
      case default
        call nchandle_error(ncid,ierr)
    end select

  end subroutine read_nc_field_1D_int
  !> Read a 1D real field from a netCDF by its name.
  !!
  !! Optionally, a fill value can be provided, which the is used in case the
  !! requested variable is not found in the netCDF file.
  !! @param ncid ID of the opened netCDF file.
  !! @param varname Name of the variable to read.
  !! @param array Array to fill.
  !! @param fillvalue Default value to fill array with in case the variable
  !! is not found.
  !! @param requirefill Set to false to allow the array to left unfilled if the variable is missing.
  !! Use for arrays that are pre-initialized, which you want to replace with some user input.
  subroutine read_nc_field_1D_real4(ncid, varname, array, start, count, fillvalue, requirefill)
    integer,       intent(in)           :: ncid
    character(*),  intent(in)           :: varname
    real(real32), intent(inout)        :: array(:)
    integer,       intent(in), optional :: start
    integer,       intent(in), optional :: count
    real(real32), intent(in), optional :: fillvalue
    logical,       intent(in), optional :: requirefill

    integer :: varid
    integer :: ierr
    integer :: start_(1), count_(1)
    logical :: requirefill_ = .true. !< default value which is actually used in the code, if requirefill is present, override this value.

    if (present(requirefill)) requirefill_ = requirefill

    ierr = nf90_inq_varid(ncid, varname, varid)

    if (present(start)) then 
      start_(1) = start
    else
      start_(1) = 1
    end if

    if (present(count)) then
      count_(1) = count
    else
      count_(1) = size(array)
    end if

    select case (ierr)
      case (NF90_ENOTVAR)
        if (requirefill_) then
          if (present(fillvalue)) then
            array(:) = fillvalue
          else
            call nchandle_error(ncid,ierr)
          end if
        else
          return
        endif
      case (NF90_NOERR)
        call nchandle_error(ncid,nf90_get_var(ncid, varid, array, start=start_, count=count_))
      case default
        call nchandle_error(ncid,ierr)
    end select

  end subroutine read_nc_field_1D_real4
  !> Read a 1D real field from a netCDF by its name.
  !!
  !! Optionally, a fill value can be provided, which the is used in case the
  !! requested variable is not found in the netCDF file.
  !! @param ncid ID of the opened netCDF file.
  !! @param varname Name of the variable to read.
  !! @param array Array to fill.
  !! @param fillvalue Default value to fill array with in case the variable
  !! is not found.
  !! @param requirefill Set to false to allow the array to left unfilled if the variable is missing.
  !! Use for arrays that are pre-initialized, which you want to replace with some user input.
  subroutine read_nc_field_1D_real8(ncid, varname, array, start, count, fillvalue, requirefill)
    integer,       intent(in)           :: ncid
    character(*),  intent(in)           :: varname
    real(real64), intent(inout)        :: array(:)
    integer,       intent(in), optional :: start
    integer,       intent(in), optional :: count
    real(real64), intent(in), optional :: fillvalue
    logical,       intent(in), optional :: requirefill

    integer :: varid
    integer :: ierr
    integer :: start_(1), count_(1)
    logical :: requirefill_ = .true. !< default value which is actually used in the code, if requirefill is present, override this value.

    if (present(requirefill)) requirefill_ = requirefill

    ierr = nf90_inq_varid(ncid, varname, varid)

    if (present(start)) then 
      start_(1) = start
    else
      start_(1) = 1
    end if

    if (present(count)) then
      count_(1) = count
    else
      count_(1) = size(array)
    end if

    select case (ierr)
      case (NF90_ENOTVAR)
        if (requirefill_) then
          if (present(fillvalue)) then
            array(:) = fillvalue
          else
            call nchandle_error(ncid,ierr)
          end if
        else
          return
        endif
      case (NF90_NOERR)
        call nchandle_error(ncid,nf90_get_var(ncid, varid, array, start=start_, count=count_))
      case default
        call nchandle_error(ncid,ierr)
    end select

  end subroutine read_nc_field_1D_real8
  !> Read a 2D real field from a netCDF by its name.
  !!
  !! Optionally, a fill value can be provided, which the is used in case the
  !! requested variable is not found in the netCDF file.
  !! @param ncid ID of the opened netCDF file.
  !! @param varname Name of the variable to read.
  !! @param array Array to fill.
  !! @param fillvalue Default value to fill array with in case the variable
  !! is not found.
  !! @param requirefill Set to false to allow the array to left unfilled if the variable is missing.
  !! Use for arrays that are pre-initialized, which you want to replace with some user input.
  subroutine read_nc_field_2D_real4(ncid, varname, array, start, count, fillvalue, requirefill)
    integer,       intent(in)           :: ncid
    character(*),  intent(in)           :: varname
    real(real32), intent(inout)        :: array(:,:)
    integer,       intent(in), optional :: start(2)
    integer,       intent(in), optional :: count(2)
    real(real32), intent(in), optional :: fillvalue
    logical,       intent(in), optional :: requirefill

    integer :: varid
    integer :: ierr
    integer :: start_(2), count_(2)
    logical :: requirefill_ = .true. !< default value which is actually used in the code, if requirefill is present, override this value.

    if (present(requirefill)) requirefill_ = requirefill

    ierr = nf90_inq_varid(ncid, varname, varid)

    if (present(start)) then 
      start_(:) = start(:)
    else
      start_(:) = 1
    end if

    if (present(count)) then
      count_(:) = count(:)
    else
      count_(:) = shape(array)
    end if

    select case (ierr)
      case (NF90_ENOTVAR)
        if (requirefill_) then
          if (present(fillvalue)) then
            array(:,:) = fillvalue
          else
            call nchandle_error(ncid,ierr)
          end if
        else
          return
        endif
      case (NF90_NOERR)
        call nchandle_error(ncid,nf90_get_var(ncid, varid, array, start=start_, count=count_))
      case default
        call nchandle_error(ncid,ierr)
    end select

  end subroutine read_nc_field_2D_real4
  !> Read a 2D real field from a netCDF by its name.
  !!
  !! Optionally, a fill value can be provided, which the is used in case the
  !! requested variable is not found in the netCDF file.
  !! @param ncid ID of the opened netCDF file.
  !! @param varname Name of the variable to read.
  !! @param array Array to fill.
  !! @param fillvalue Default value to fill array with in case the variable
  !! is not found.
  !! @param requirefill Set to false to allow the array to left unfilled if the variable is missing.
  !! Use for arrays that are pre-initialized, which you want to replace with some user input.
  subroutine read_nc_field_2D_real8(ncid, varname, array, start, count, fillvalue, requirefill)
    integer,       intent(in)           :: ncid
    character(*),  intent(in)           :: varname
    real(real64), intent(inout)        :: array(:,:)
    integer,       intent(in), optional :: start(2)
    integer,       intent(in), optional :: count(2)
    real(real64), intent(in), optional :: fillvalue
    logical,       intent(in), optional :: requirefill

    integer :: varid
    integer :: ierr
    integer :: start_(2), count_(2)
    logical :: requirefill_ = .true. !< default value which is actually used in the code, if requirefill is present, override this value.

    if (present(requirefill)) requirefill_ = requirefill

    ierr = nf90_inq_varid(ncid, varname, varid)

    if (present(start)) then 
      start_(:) = start(:)
    else
      start_(:) = 1
    end if

    if (present(count)) then
      count_(:) = count(:)
    else
      count_(:) = shape(array)
    end if

    select case (ierr)
      case (NF90_ENOTVAR)
        if (requirefill_) then
          if (present(fillvalue)) then
            array(:,:) = fillvalue
          else
            call nchandle_error(ncid,ierr)
          end if
        else
          return
        endif
      case (NF90_NOERR)
        call nchandle_error(ncid,nf90_get_var(ncid, varid, array, start=start_, count=count_))
      case default
        call nchandle_error(ncid,ierr)
    end select

  end subroutine read_nc_field_2D_real8

  !> Read a 2D integer field from a netCDF by its name.
  !!
  !! Optionally, a fill value can be provided, which the is used in case the
  !! requested variable is not found in the netCDF file.
  !! @param ncid ID of the opened netCDF file.
  !! @param varname Name of the variable to read.
  !! @param array Array to fill.
  !! @param fillvalue Default value to fill array with in case the variable
  !! is not found.
  !! @param requirefill Set to false to allow the array to left unfilled if the variable is missing.
  !! Use for arrays that are pre-initialized, which you want to replace with some user input.
  subroutine read_nc_field_2D_int(ncid, varname, array, start, count, fillvalue, requirefill)
    integer,       intent(in)           :: ncid
    character(*),  intent(in)           :: varname
    integer,       intent(inout)        :: array(:,:)
    integer,       intent(in), optional :: start(2)
    integer,       intent(in), optional :: count(2)
    integer,       intent(in), optional :: fillvalue
    logical,       intent(in), optional :: requirefill

    integer :: varid
    integer :: ierr
    integer :: start_(2), count_(2)
    logical :: requirefill_ = .true. !< default value which is actually used in the code, if requirefill is present, override this value.

    if (present(requirefill)) requirefill_ = requirefill

    ierr = nf90_inq_varid(ncid, varname, varid)

    if (present(start)) then 
      start_(:) = start(:)
    else
      start_(:) = 1
    end if

    if (present(count)) then
      count_(:) = count(:)
    else
      count_(:) = shape(array)
    end if

    select case (ierr)
      case (NF90_ENOTVAR)
        if (requirefill_) then
          if (present(fillvalue)) then
            array(:,:) = fillvalue
          else
            call nchandle_error(ncid,ierr)
          end if
        else
          return
        endif
      case (NF90_NOERR)
        call nchandle_error(ncid,nf90_get_var(ncid, varid, array, start=start_, count=count_))
      case default
        call nchandle_error(ncid,ierr)
    end select

  end subroutine read_nc_field_2D_int

  !> Read a 3D real field from a netCDF by its name.
  !!
  !! Optionally, a fill value can be provided, which the is used in case the
  !! requested variable is not found in the netCDF file.
  !! @param ncid ID of the opened netCDF file.
  !! @param varname Name of the variable to read.
  !! @param array Array to fill.
  !! @param fillvalue Default value to fill array with in case the variable
  !! is not found.
  !! @param requirefill Set to false to allow the array to left unfilled if the variable is missing.
  !! Use for arrays that are pre-initialized, which you want to replace with some user input.
  subroutine read_nc_field_3D_real4(ncid, varname, array, start, count, fillvalue, requirefill)
    integer,       intent(in)           :: ncid
    character(*),  intent(in)           :: varname
    real(real32), intent(inout)        :: array(:,:,:)
    integer,       intent(in), optional :: start(3)
    integer,       intent(in), optional :: count(3)
    real(real32), intent(in), optional :: fillvalue
    logical,       intent(in), optional :: requirefill

    integer :: varid
    integer :: ierr
    integer :: start_(3), count_(3)
    logical :: requirefill_ = .true. !< default value which is actually used in the code, if requirefill is present, override this value.

    if (present(requirefill)) requirefill_ = requirefill

    ierr = nf90_inq_varid(ncid, varname, varid)

    if (present(start)) then 
      start_(:) = start(:)
    else
      start_(:) = 1
    end if

    if (present(count)) then
      count_(:) = count(:)
    else
      count_(:) = shape(array)
    end if

    select case (ierr)
      case (NF90_ENOTVAR)
        if (requirefill_) then
          if (present(fillvalue)) then
            array(:,:,:) = fillvalue
          else
            call nchandle_error(ncid,ierr)
          end if
        else
          return
        endif
      case (NF90_NOERR)
        call nchandle_error(ncid,nf90_get_var(ncid, varid, array, start=start_, count=count_))
      case default
        call nchandle_error(ncid,ierr)
    end select

  end subroutine read_nc_field_3D_real4

  !> Read a 3D real field from a netCDF by its name.
  !!
  !! Optionally, a fill value can be provided, which the is used in case the
  !! requested variable is not found in the netCDF file.
  !! @param ncid ID of the opened netCDF file.
  !! @param varname Name of the variable to read.
  !! @param array Array to fill.
  !! @param fillvalue Default value to fill array with in case the variable
  !! is not found.
  !! @param requirefill Set to false to allow the array to left unfilled if the variable is missing.
  !! Use for arrays that are pre-initialized, which you want to replace with some user input.
  subroutine read_nc_field_3D_real8(ncid, varname, array, start, count, fillvalue, requirefill)
    integer,       intent(in)           :: ncid
    character(*),  intent(in)           :: varname
    real(real64), intent(inout)        :: array(:,:,:)
    integer,       intent(in), optional :: start(3)
    integer,       intent(in), optional :: count(3)
    real(real64), intent(in), optional :: fillvalue
    logical,       intent(in), optional :: requirefill

    integer :: varid
    integer :: ierr
    integer :: start_(3), count_(3)
    logical :: requirefill_ = .true. !< default value which is actually used in the code, if requirefill is present, override this value.

    if (present(requirefill)) requirefill_ = requirefill

    ierr = nf90_inq_varid(ncid, varname, varid)

    if (present(start)) then 
      start_(:) = start(:)
    else
      start_(:) = 1
    end if

    if (present(count)) then
      count_(:) = count(:)
    else
      count_(:) = shape(array)
    end if

    select case (ierr)
      case (NF90_ENOTVAR)
        if (requirefill_) then
          if (present(fillvalue)) then
            array(:,:,:) = fillvalue
          else
            call nchandle_error(ncid,ierr)
          end if
        else
          return
        endif
      case (NF90_NOERR)
        call nchandle_error(ncid,nf90_get_var(ncid, varid, array, start=start_, count=count_))
      case default
        call nchandle_error(ncid,ierr)
    end select

  end subroutine read_nc_field_3D_real8

  !> Read a 3D integer field from a netCDF by its name.
  !!
  !! Optionally, a fill value can be provided, which the is used in case the
  !! requested variable is not found in the netCDF file.
  !! @param ncid ID of the opened netCDF file.
  !! @param varname Name of the variable to read.
  !! @param array Array to fill.
  !! @param fillvalue Default value to fill array with in case the variable
  !! is not found.
  !! @param requirefill Set to false to allow the array to left unfilled if the variable is missing.
  !! Use for arrays that are pre-initialized, which you want to replace with some user input.
  subroutine read_nc_field_3D_int(ncid, varname, array, start, count, fillvalue, requirefill)
    integer,       intent(in)           :: ncid
    character(*),  intent(in)           :: varname
    integer,       intent(inout)        :: array(:,:,:)
    integer,       intent(in), optional :: start(3)
    integer,       intent(in), optional :: count(3)
    integer,       intent(in), optional :: fillvalue
    logical,       intent(in), optional :: requirefill

    integer :: varid
    integer :: ierr
    integer :: start_(3), count_(3)
    logical :: requirefill_ = .true. !< default value which is actually used in the code, if requirefill is present, override this value.

    if (present(requirefill)) requirefill_ = requirefill

    ierr = nf90_inq_varid(ncid, varname, varid)

    if (present(start)) then 
      start_(:) = start(:)
    else
      start_(:) = 1
    end if

    if (present(count)) then
      count_(:) = count(:)
    else
      count_(:) = shape(array)
    end if

    select case (ierr)
      case (NF90_ENOTVAR)
        if (requirefill_) then
          if (present(fillvalue)) then
            array(:,:,:) = fillvalue
          else
            call nchandle_error(ncid,ierr)
          end if
        else
          return
        endif
      case (NF90_NOERR)
        call nchandle_error(ncid,nf90_get_var(ncid, varid, array, start=start_, count=count_))
      case default
        call nchandle_error(ncid,ierr)
    end select

  end subroutine read_nc_field_3D_int

  subroutine read_nc_attribute_char(ncid, varid, attname, value, default)
    integer,      intent(in)           :: ncid
    integer,      intent(in)           :: varid
    character(*), intent(in)           :: attname
    character(*), intent(out)          :: value
    character(*), intent(in), optional :: default

    integer :: ierr

    ierr = nf90_get_att(ncid, varid, attname, value)

    if (ierr == NF90_ENOTATT) then
      if (present(default)) value = default
    else
      call nchandle_error(ncid,ierr)
    end if

  end subroutine read_nc_attribute_char

  subroutine read_nc_attribute_r4(ncid, varid, attname, value, default)
    integer,      intent(in)           :: ncid
    integer,      intent(in)           :: varid
    character(*), intent(in)           :: attname
    real(4),      intent(out)          :: value
    real(4),      intent(in), optional :: default

    integer :: ierr

    ierr = nf90_get_att(ncid, varid, attname, value)

    if (ierr == NF90_ENOTATT) then
      if (present(default)) value = default
    else
      call nchandle_error(ncid,ierr)
    end if

  end subroutine read_nc_attribute_r4

  subroutine read_nc_attribute_r8(ncid, varid, attname, value, default)
    integer,      intent(in)           :: ncid
    integer,      intent(in)           :: varid
    character(*), intent(in)           :: attname
    real(8),      intent(out)          :: value
    real(8),      intent(in), optional :: default

    integer :: ierr

    ierr = nf90_get_att(ncid, varid, attname, value)

    if (ierr == NF90_ENOTATT) then
      if (present(default)) value = default
    else
      call nchandle_error(ncid,ierr)
    end if

  end subroutine read_nc_attribute_r8

  subroutine read_nc_attribute_logical(ncid, varid, attname, value, default)
    integer,      intent(in)           :: ncid
    integer,      intent(in)           :: varid
    character(*), intent(in)           :: attname
    logical,      intent(out)          :: value
    logical,      intent(in), optional :: default

    integer :: ierr, value_

    character(len=*), parameter :: routine = modname//'/read_nc_attribute_logical'
    
    ierr = nf90_get_att(ncid, varid, attname, value_)

    select case (ierr)
      case (NF90_ENOTATT)
        if (present(default)) then
          value = default
        else
          call nchandle_error(ncid,ierr)
        end if
      case (NF90_NOERR)
        select case (value_)
          case (1)
            value = .true.
          case (0)
            value = .false.
          case default
            call finish(routine, "Invalid value provided for ", attname)
        end select
      case default
        call nchandle_error(ncid,ierr)
    end select
    
  end subroutine read_nc_attribute_logical

  subroutine ncinfo(out,in1,in2,in3,in4)

    implicit none
    character(*), dimension(4),intent(out) ::out
    character(*), intent(in) ::in1,in2,in3,in4
    out(1) = in1
    out(2) = in2
    out(3) = in3
    out(4) = in4
  end subroutine ncinfo

  subroutine nchandle_error_print(ncid, status)
    use netcdf
    implicit none

    integer, intent(in) :: ncid
    integer, intent(in) :: status

    integer, parameter :: NC_ERANGE = -60

    if(status /= nf90_noerr) then
#if defined(USE_NETCDF_DEBUG_ERRORS)
      ! in collective calls, this netcdf print info function can hang....
      if (.not.NC_HAVE_PARALLEL) call print_netcdf_info(ncid)
      if (status /= NC_ERANGE) then
        call warning("modstat:", trim(nf90_strerror(status)))
      else
        call finish("modstat:", trim(nf90_strerror(status)))
      end if
#endif
    end if

  end subroutine nchandle_error_print

  subroutine nchandle_error_noprint(status)
    use netcdf
    implicit none

    integer, intent(in) :: status

    if(status /= nf90_noerr) then
      call finish("modstat:", trim(nf90_strerror(status)))
    end if

  end subroutine nchandle_error_noprint

  subroutine sync_nc(ncid)
    implicit none
    integer, intent(in) :: ncid
    integer :: iret

    iret = nf90_sync(ncid)
    call nchandle_error(ncid,iret)
  end subroutine sync_nc
  !> Print a human-readable summary of an open netCDF file.
  subroutine print_netcdf_info(ncid)
    implicit none
    integer, intent(in) :: ncid

    integer :: ierr
    integer :: ndims, nvars, ngatts, unlimdimid
    integer :: dimid, varid, vndims, i, dimlen, vnatts
    integer :: attnum, atttype, attlen
    integer :: dimids(NF90_MAX_VAR_DIMS)
    character(len=NF90_MAX_NAME) :: dimname, varname
    character(len=NF90_MAX_NAME) :: attname
    character(len=1024) :: dimlist
    character(len=1024) :: dimlenlist
    character(10) :: dimlenstr

    ierr = nf90_inquire(ncid, ndims, nvars, ngatts, unlimdimid)
    call nchandle_error(ierr)
    write(*,'(a,i0)') 'Global attributes: ', ngatts
    do attnum = 1, ngatts
      ierr = nf90_inq_attname(ncid, NF90_GLOBAL, attnum, attname)
      call nchandle_error(ierr)
      ierr = nf90_inquire_attribute(ncid, NF90_GLOBAL, trim(attname), xtype=atttype, len=attlen)
      call nchandle_error(ierr)
      call print_attribute_summary(NF90_GLOBAL, trim(attname), atttype, attlen, '--')
    end do
    write(*,'(a,i0)') 'Number of dimensions: ', ndims
    do dimid = 1, ndims
      write(*,'(a,i0)') 'Inquiring dimension: ', dimid
      ierr = nf90_inquire_dimension(ncid, dimid, dimname, dimlen)
      call nchandle_error(ierr)
      write(*,'(a,a,a,i0,a,i0)') '  ', trim(dimname), '(', dimlen, '), id=', dimid
    end do
    write(*,*) ''
    write(*,*) ''
    write(*,'(a,i0)') 'Number of variables: ', nvars
    do varid = 1, nvars
      ierr = nf90_inquire_variable(ncid, varid, varname, ndims=vndims, dimids=dimids, natts=vnatts)
      call nchandle_error(ierr)

      dimlist = '('
      dimlenlist = '('
      dimlenstr = ''
      do i = 1, vndims
        dimid = dimids(i)
        ierr = nf90_inquire_dimension(ncid, dimid, dimname, dimlen)
        call nchandle_error(ierr)
        if (i > 1) dimlist = trim(dimlist) // ', '
        if (i > 1) dimlenlist = trim(dimlenlist) // ', '
        dimlist = trim(dimlist) // trim(dimname)
        write(dimlenstr,'(i0)') dimlen
        dimlenlist = trim(dimlenlist) // trim(dimlenstr)
      end do
      dimlist = trim(dimlist) // ') '
      dimlenlist = trim(dimlenlist) // ')'

      if (vndims > 0) then
        write(*,'(a,a,a,a,a,i0)') '  ', trim(varname), trim(dimlist), trim(dimlenlist), ', id=', varid
      else
        write(*,'(a,a,a,i0)') '  ', trim(varname), ', id=', varid
      end if
      write(*,'(a,i0)') '    attributes: ', vnatts
      do attnum = 1, vnatts
        ierr = nf90_inq_attname(ncid, varid, attnum, attname)
        call nchandle_error(ierr)
        ierr = nf90_inquire_attribute(ncid, varid, trim(attname), xtype=atttype, len=attlen)
        call nchandle_error(ierr)
        call print_attribute_summary(varid, trim(attname), atttype, attlen, '------')
      end do
    end do

  contains

    subroutine print_attribute_summary(target_varid, target_attname, attr_type, attr_len, indent)
      implicit none
      integer, intent(in) :: target_varid, attr_type, attr_len
      character(*), intent(in) :: target_attname, indent

      character(len=:), allocatable :: cval
      real(real32), allocatable :: r4vals(:)
      real(real64), allocatable :: r8vals(:)

      write(*,'(a,a,a,a,a)') trim(indent), trim(target_attname), ' [', trim(nc_type_name(attr_type)), ']'

      select case (attr_type)
        case (NF90_CHAR)
          if (attr_len > 0) then
            allocate(character(len=attr_len) :: cval)
            ierr = nf90_get_att(ncid, target_varid, target_attname, cval)
            call nchandle_error(ierr)
            write(*,'(a,a,a)') trim(indent)//'  = "', trim(cval), '"'
            deallocate(cval)
          else
            write(*,'(a)') trim(indent)//'  = ""'
          end if
        case (NF90_FLOAT)
          allocate(r4vals(attr_len))
          ierr = nf90_get_att(ncid, target_varid, target_attname, r4vals)
          call nchandle_error(ierr)
          write(*,'(a)', advance='no') trim(indent)//'  = '
          write(*,*) r4vals
          deallocate(r4vals)
        case (NF90_DOUBLE)
          allocate(r8vals(attr_len))
          ierr = nf90_get_att(ncid, target_varid, target_attname, r8vals)
          call nchandle_error(ierr)
          write(*,'(a)', advance='no') trim(indent)//'  = '
          write(*,*) r8vals
          deallocate(r8vals)
      end select
    end subroutine print_attribute_summary

    function nc_type_name(xtype) result(name)
      implicit none
      integer, intent(in) :: xtype
      character(len=16) :: name

      select case (xtype)
        case (NF90_CHAR)
          name = 'char'
        case (NF90_BYTE)
          name = 'byte'
        case (NF90_UBYTE)
          name = 'ubyte'
        case (NF90_SHORT)
          name = 'short'
        case (NF90_USHORT)
          name = 'ushort'
        case (NF90_INT)
          name = 'int'
        case (NF90_UINT)
          name = 'uint'
        case (NF90_INT64)
          name = 'int64'
        case (NF90_UINT64)
          name = 'uint64'
        case (NF90_FLOAT)
          name = 'float'
        case (NF90_DOUBLE)
          name = 'double'
        case default
          name = 'unknown'
      end select
    end function nc_type_name

  end subroutine print_netcdf_info
  subroutine nctiminfo(info)
    use modglobal, only: xyear, xday, xtime
    implicit none
    character(*), dimension(4), intent(out) :: info
    character(len=33)                       :: unitstr
    integer                                 :: dt(6)

    if (xyear > 0 .and. xday > 0) then
      call get_date_time(xyear,xday,xtime,dt)
      write(unitstr,'(A14,I4.4,A1,I2.2,A1,I2.2,A1,I2.2,A1,I2.2,A1,I2.2)') 'seconds since ',dt(1),'-',dt(2),'-',dt(3),'T',dt(4),':',dt(5),':',dt(6)
      call ncinfo(info(:),'time','Time',unitstr,'time')
    else
      call ncinfo(info(:),'time','Time','s','time')
    end if
  end subroutine nctiminfo

  ! Utility converting year + day to full date
  ! day = 1 is first day of the year
  ! hours > 24 advances the day, and day > 365 or 366 advances the year
  subroutine get_date_time(year, day, hours, datetime)
    implicit none
    integer, intent(in)     :: year
    real, intent(in)        :: day
    real, intent(in)        :: hours
    integer, intent(out)    :: datetime(6)
    real                    :: rh
    integer                 :: dd,hh,mm,ss,date(3)

    rh = (day - floor(day)) * 24 + hours
    hh = floor(rh)
    mm = floor((rh - hh) * 60)
    ss = floor((rh - hh - mm/60.) * 3600)
    dd = hh / 24
    hh = hh - 24 * dd
    call get_date(year,floor(day) + dd, date)
    datetime(1:3) = date(1:3)
    datetime(4) = hh
    datetime(5) = mm
    datetime(6) = ss
  end subroutine get_date_time

  ! Utility converting year + day to full date
  ! day = 1 is first day of the year
  subroutine get_date(year, day, date)
    implicit none
    integer, intent(in)     :: year
    integer, intent(in)     :: day
    integer, intent(out)    :: date(3)
    integer                 :: i,yy,mm,dd,dsum,ndays
    integer                 :: mdays(12)

    yy = year
    dsum = 0
    do
      ndays = 365
      if (leap_year(yy)) then
        ndays = 366
      endif
      if (dsum + ndays >= day) then
        exit
      endif
      dsum = dsum + ndays
      yy = yy + 1
    enddo
    dd = day - dsum
    mdays = (/ 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 /)
    if (leap_year(yy)) then
      mdays(2) = 29
    endif
    dsum = 0
    mm = 0
    do i=1,12
      mm = i
      if (dsum + mdays(i) >= dd) then
        exit
      endif
      dd = dd - mdays(i)
    enddo
    date(1) = yy
    date(2) = mm
    date(3) = dd
  end subroutine get_date

  ! Utility checking whether the input year is a leap year
  function leap_year(year) result(isleap)
    implicit none
    integer, intent(in) :: year
    logical             :: isleap

    isleap = ((mod(year, 4) == 0) .and. (mod(year, 100) /= 0)) .or. (mod(year, 400) == 0)
  end function leap_year

end module modstat_nc

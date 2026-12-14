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

!> Dumps instantaneous cross sections of several fields.
module modcrosssection

  use modlogging,   only: nnml_output, finish, warning
  use modglobal,         only: longint, kmax, nsv, cu, cv, itot, jtot, imax, &
                               jmax, kmax, i1, j1, ifnamopt, dtav_glob, &
                               rk3step, checknamelisterror, dx, dy, zf, x0, y0, &
                               xt_global, yt_global, &
                               global_to_local_coordinate, &
                               coordinate_axis_x, coordinate_axis_y, coordinate_axis_z, coordinate_index_interior, &
                               crosssection_xy, crosssection_xz, crosssection_yz
  use modstat_nc,        only: crosssection_dimensions, lcrosssection_add_slice_coordinate
  use modtracers,        only: tracer_prop
  use modnetcdf_file_t,  only: cross_section_file_t
  use modstat_nc_files,  only: add_output_file, is_sampling_timestep
  use modprecision,      only: field_r
  use modthermodynamics, only: calc_virt_pot_temp
  use modmpi,            only: D_MPI_BCAST, commwrld, mpierr, myid, myidx, &
                               myidy
  use modfields,         only: u0, v0, w0, thl0, qt0, ql0, thvf, e120, exnf, sv0

  implicit none

  private

  character(len=*), parameter :: modname = 'modcrosssection'

  public :: crosssection_read_namelist
  public :: initcrosssection
  public :: crosssection

  ! User settings
  logical :: lcross = .false. !< switch for doing the crosssection (on/off).
  real    :: dtav             !< Sampling interval [s].
  integer :: crossplane(100)  !< Locations of the xz cross sections.
  integer :: crossheight(100) !< Locations of the xy cross sections.
  integer :: crossortho(100)  !< Locations of the yz cross sections.
  logical :: lxz = .true.     !< Switch for doing xz crosssections.
  logical :: lxy = .true.     !< Switch for doing xy crosssections.
  logical :: lyz = .true.     !< Switch for doing yz crosssections.

  integer :: nxz = 0 !< Number of xz cross sections.
  integer :: nxy = 0 !< Number of xy cross sections.
  integer :: nyz = 0 !< Number of yz cross sections.

  ! NetCDF files.
  type(cross_section_file_t), allocatable :: xy_files(:)    !< List of xy cross files.
  type(cross_section_file_t), allocatable :: xz_files(:)    !< List of xz cross files.
  type(cross_section_file_t), allocatable :: yz_files(:)    !< List of yz cross files.
  integer,                    allocatable :: xy_file_ids(:) !< List of xy cross file ids.
  integer,                    allocatable :: yz_file_ids(:) !< List of yz cross file ids.
  integer,                    allocatable :: xz_file_ids(:) !< List of xz cross file ids.

  ! Local model-array indices (2-indexed: halo at 1, first physical cell at 2) for
  ! each active cross-section plane on this MPI rank.  Sized nxz / nyz.
  integer,                    allocatable :: crossplane_local(:) !< Local j-indices for xz cross sections.
  integer,                    allocatable :: crossortho_local(:) !< Local i-indices for yz cross sections.

contains

  !> Read the cross section namelist.
  subroutine crosssection_read_namelist(nml_filename)

    character(len=*), intent(in) :: nml_filename !< Filename of the namelist.

    integer :: ierr

    namelist /NAMCROSSSECTION/ lcross, dtav, crossheight, crossplane, &
                   crossortho, lxy, lxz, lyz

    crossheight(1) = 2
    crossheight(2:100) = -999
    crossplane(1) = 2
    crossplane(2:100) = -999
    crossortho(1) = 2
    crossortho(2:100) = -999

    dtav = dtav_glob

    if (myid==0) then
      open(ifnamopt, file=nml_filename, status='old', iostat=ierr)
      read(ifnamopt, NAMCROSSSECTION, iostat=ierr)
      call checknamelisterror(ierr, ifnamopt, 'NAMCROSSSECTION')
      write(nnml_output, NAMCROSSSECTION)
      close(ifnamopt)
    end if

    call D_MPI_BCAST(dtav, 1, 0, commwrld, mpierr)
    call D_MPI_BCAST(lcross, 1, 0, commwrld, mpierr)
    call D_MPI_BCAST(crossheight(1:100), 100, 0, commwrld, mpierr)
    call D_MPI_BCAST(crossplane(1:100), 100, 0, commwrld, mpierr)
    call D_MPI_BCAST(crossortho(1:100), 100, 0, commwrld, mpierr)
    call D_MPI_BCAST(lxy, 1, 0, commwrld, mpierr)
    call D_MPI_BCAST(lxz, 1, 0, commwrld, mpierr)
    call D_MPI_BCAST(lyz, 1, 0, commwrld, mpierr)

  end subroutine crosssection_read_namelist

  !> Initializing Crosssection. Read out the namelist, initializing the variables
  subroutine initcrosssection

    character(len=*), parameter :: routine = modname//'/initcrosssection'

    integer          :: k, n, ifile
    integer, allocatable :: crossplane_j_all(:), crossortho_i_all(:)
    integer, allocatable :: crossplane_class(:), crossortho_class(:)
    real(field_r)    :: loc
    character(len=4) :: cloc
    character(len=4) :: u_dims, v_dims, w_dims, scalar_dims

    if (.not. lcross) return

    if (any(crossheight > kmax) .or. any(crossplane > jtot + 1) &
        .or. any(crossortho > itot + 1)) then
      call finish(routine, 'crosssection out of range')
    end if

    do k = 1, size(crossheight)
      if (crossheight(k) > 0 .and. crossheight(k) <= kmax) then
        nxy = nxy + 1
      end if
    end do

    allocate(crossplane_j_all(size(crossplane)), crossortho_i_all(size(crossortho)))
    allocate(crossplane_class(size(crossplane)), crossortho_class(size(crossortho)))
    ! class tells us if cross is in interior, ghost or outside.
    do k = 1, size(crossplane)
      crossplane_j_all(k) = global_to_local_coordinate(crossplane(k), coordinate_axis_y, crossplane_class(k))
      if (crossplane_class(k) == coordinate_index_interior) nxz = nxz + 1
    end do

    do k = 1, size(crossortho)
      crossortho_i_all(k) = global_to_local_coordinate(crossortho(k), coordinate_axis_x, crossortho_class(k))
      if (crossortho_class(k) == coordinate_index_interior) nyz = nyz + 1
    end do

    ! XY cross sections

    if (lxy) then
      allocate(xy_files(nxy), xy_file_ids(nxy))

      ifile = 0
      do k = 1, size(crossheight)
        if (crossheight(k) > 0 .and. crossheight(k) <= kmax) then
          ifile = ifile + 1
          write(cloc, '(i4.4)') crossheight(k)
          loc = zf(crossheight(k))
          xy_files(ifile) = cross_section_file_t('crossxy.'//cloc, nx=itot, &
                                                ny=jtot, loc=loc, lgpu=.true., slice_axis=coordinate_axis_z)
          call add_output_file(xy_files(ifile), dtav, xy_file_ids(ifile))
        end if
      end do

      do ifile = 1, nxy
        call crosssection_dimensions(crosssection_xy, u_dims, v_dims, w_dims, scalar_dims, &
                                    add_slice_coordinate=lcrosssection_add_slice_coordinate)
        ! u will be u(mttt) instead of u(mt0t) if add_slice_coordinate is true
        ! so zt will be written to file. w will be w(ttmt) instead of w(tt0t)
        call xy_files(ifile)%add_var('u',    'xy crosssection of the west-east velocity',                 'm/s',     u_dims)
        call xy_files(ifile)%add_var('v',    'xy crosssection of the south-north velocity',               'm/s',     v_dims)
        call xy_files(ifile)%add_var('w',    'xy crosssection of the vertical velocity',                  'm/s',     w_dims)
        call xy_files(ifile)%add_var('thl',  'xy crosssection of the liquid water potential temperature', 'K',       scalar_dims)
        call xy_files(ifile)%add_var('thv',  'xy crosssection of the virtual potential temperature',      'K',       scalar_dims)
        call xy_files(ifile)%add_var('qt',   'xy crosssection of the total water specific humidity',      'kg/kg',   scalar_dims)
        call xy_files(ifile)%add_var('ql',   'xy crosssection of the liquid water specific humidity',     'kg/kg',   scalar_dims)
        do n = 1, nsv
          call xy_files(ifile)%add_var(trim(tracer_prop(n)%tracname), &
                                      trim(tracer_prop(n)%traclong), trim(tracer_prop(n)%unit), scalar_dims)
        end do
        call xy_files(ifile)%add_var('buoy', 'xy crosssection of the buoyancy',                           'K',       scalar_dims)
        call xy_files(ifile)%add_var('e120', 'xy crosssection of the sqrt(turbulent kinetic energy',      'm^2/s^2', scalar_dims)
      end do
    end if

    ! XZ cross sections
    if (lxz) then
      allocate(xz_files(nxz), xz_file_ids(nxz), crossplane_local(nxz))

      ifile = 0
      do k = 1, size(crossplane)
        if (crossplane_class(k) == coordinate_index_interior) then
          ifile = ifile + 1
          crossplane_local(ifile) = crossplane_j_all(k)  ! 2-indexed; used by wrtvert
          write(cloc, '(i4.4)') crossplane(k)  ! 1-indexed global number
          loc = yt_global(crossplane(k))
          xz_files(ifile) = cross_section_file_t('crossxz.'//cloc, nx=itot, &
                                                nz=kmax, loc=loc, lgpu=.true., slice_axis=coordinate_axis_y)
          call add_output_file(xz_files(ifile), dtav, xz_file_ids(ifile))
        end if
      end do

      do ifile = 1, nxz
        call crosssection_dimensions(crosssection_xz, u_dims, v_dims, w_dims, scalar_dims, &
                                    add_slice_coordinate=lcrosssection_add_slice_coordinate)
        call xz_files(ifile)%add_var('u',    'xz crosssection of the west-east velocity',                 'm/s',     u_dims)
        call xz_files(ifile)%add_var('v',    'xz crosssection of the south-north velocity',               'm/s',     v_dims)
        call xz_files(ifile)%add_var('w',    'xz crosssection of the vertical velocity',                  'm/s',     w_dims)
        call xz_files(ifile)%add_var('thl',  'xz crosssection of the liquid water potential temperature', 'K',       scalar_dims)
        call xz_files(ifile)%add_var('thv',  'xz crosssection of the virtual potential temperature',      'K',       scalar_dims)
        call xz_files(ifile)%add_var('qt',   'xz crosssection of the total water specific humidity',      'kg/kg',   scalar_dims)
        call xz_files(ifile)%add_var('ql',   'xz crosssection of the liquid water specific humidity',     'kg/kg',   scalar_dims)
        do n = 1, nsv
          call xz_files(ifile)%add_var(trim(tracer_prop(n)%tracname), &
                                      trim(tracer_prop(n)%traclong), trim(tracer_prop(n)%unit), scalar_dims)
        end do
        call xz_files(ifile)%add_var('buoy', 'xz crosssection of the buoyancy',                           'K',       scalar_dims)
        call xz_files(ifile)%add_var('e120', 'xz crosssection of the sqrt(turbulent kinetic energy',      'm^2/s^2', scalar_dims)
      end do
    end if
    ! YZ cross sections
    if (lyz) then
      allocate(yz_files(nyz), yz_file_ids(nyz), crossortho_local(nyz))

      ifile = 0
      do k = 1, size(crossortho)
        if (crossortho_class(k) == coordinate_index_interior) then
          ifile = ifile + 1
          crossortho_local(ifile) = crossortho_i_all(k)  ! 2-indexed; used by wrtorth
          write(cloc, '(i4.4)') crossortho(k)  ! 1-indexed global number
          loc = xt_global(crossortho(k))
          yz_files(ifile) = cross_section_file_t('crossyz.'//cloc, ny=jtot, &
                                                nz=kmax, loc=loc, lgpu=.true., slice_axis=coordinate_axis_x)
          call add_output_file(yz_files(ifile), dtav, yz_file_ids(ifile))
        end if
      end do

      do ifile = 1, nyz
        call crosssection_dimensions(crosssection_yz, u_dims, v_dims, w_dims, scalar_dims, &
                                    add_slice_coordinate=lcrosssection_add_slice_coordinate)
        call yz_files(ifile)%add_var('u',    'yz crosssection of the west-east velocity',                 'm/s',     u_dims)
        call yz_files(ifile)%add_var('v',    'yz crosssection of the south-north velocity',               'm/s',     v_dims)
        call yz_files(ifile)%add_var('w',    'yz crosssection of the vertical velocity',                  'm/s',     w_dims)
        call yz_files(ifile)%add_var('thl',  'yz crosssection of the liquid water potential temperature', 'K',       scalar_dims)
        call yz_files(ifile)%add_var('thv',  'yz crosssection of the virtual potential temperature',      'K',       scalar_dims)
        call yz_files(ifile)%add_var('qt',   'yz crosssection of the total water specific humidity',      'kg/kg',   scalar_dims)
        call yz_files(ifile)%add_var('ql',   'yz crosssection of the liquid water specific humidity',     'kg/kg',   scalar_dims)
        do n = 1, nsv
          call yz_files(ifile)%add_var(trim(tracer_prop(n)%tracname), &
                                      trim(tracer_prop(n)%traclong), trim(tracer_prop(n)%unit), scalar_dims)
        end do
        call yz_files(ifile)%add_var('buoy', 'yz crosssection of the buoyancy',                           'K',       scalar_dims)
        call yz_files(ifile)%add_var('e120', 'yz crosssection of the sqrt(turbulent kinetic energy',      'm^2/s^2', scalar_dims)
      end do
    end if

  end subroutine initcrosssection

  !> Run crosssection.
  subroutine crosssection

    if (lcross .and. rk3step == 3) then
      if (lxz) call wrtvert
      if (lxy) call wrthorz
      if (lyz) call wrtorth
    end if

  end subroutine crosssection


  !> Do the xz crosssections and dump them to file.
  subroutine wrtvert

    integer :: i, j, k, n, cross

    real(field_r), pointer :: u(:,:)
    real(field_r), pointer :: v(:,:)
    real(field_r), pointer :: w(:,:)
    real(field_r), pointer :: thl(:,:)
    real(field_r), pointer :: thv(:,:)
    real(field_r), pointer :: qt(:,:)
    real(field_r), pointer :: ql(:,:)
    real(field_r), pointer :: buoy(:,:)
    real(field_r), pointer :: e12(:,:)
    real(field_r), pointer :: svcross(:,:)

    if (nxz > 0) then
      if (is_sampling_timestep(xz_file_ids(1))) then
        ! Setup the pointers
        ! CJ: this could be done one time during initialization, have to make sure that
        ! the buffer is allocated though...
        do cross = 1, nxz
          call xz_files(cross)%get_pointer('u', u)
          call xz_files(cross)%get_pointer('v', v)
          call xz_files(cross)%get_pointer('w', w)
          call xz_files(cross)%get_pointer('thl', thl)
          call xz_files(cross)%get_pointer('thv', thv)
          call xz_files(cross)%get_pointer('qt', qt)
          call xz_files(cross)%get_pointer('ql', ql)
          call xz_files(cross)%get_pointer('buoy', buoy)
          call xz_files(cross)%get_pointer('e120', e12)

          j = crossplane_local(cross)  ! 2-indexed local array index

          do n = 1, nsv
            call xz_files(cross)%get_pointer(trim(tracer_prop(n)%tracname), svcross)
            !$acc kernels default(present) async
            svcross(:,:) = sv0(2:i1,j,1:kmax,n)
            !$acc end kernels
          end do

          !$acc kernels default(present) async
          u(:,:) = u0(2:i1,j,1:kmax) + cu
          v(:,:) = v0(2:i1,j,1:kmax) + cv
          w(:,:) = w0(2:i1,j,1:kmax)
          e12(:,:) = e120(2:i1,j,1:kmax)
          !$acc end kernels

          !$acc parallel loop collapse(2) default(present) async
          do k = 1, kmax
            do i = 2, i1
              qt(i,k) = qt0(i,j,k)
              ql(i,k) = ql0(i,j,k)
              thl(i,k) = thl0(i,j,k)
              thv(i,k) = calc_virt_pot_temp(thl0(i,j,k), qt0(i,j,k), &
                                            ql0(i,j,k), exnf(k))
              buoy(i,k) = thv(i,k) - thvf(k)
            end do
          end do
        end do
      end if
    end if

  end subroutine wrtvert

  !> Do the xy crosssections and dump them to file.
  subroutine wrthorz

    integer :: i, j, k, n, cross

    real(field_r), pointer :: u(:,:)
    real(field_r), pointer :: v(:,:)
    real(field_r), pointer :: w(:,:)
    real(field_r), pointer :: thl(:,:)
    real(field_r), pointer :: thv(:,:)
    real(field_r), pointer :: qt(:,:)
    real(field_r), pointer :: ql(:,:)
    real(field_r), pointer :: buoy(:,:)
    real(field_r), pointer :: e12(:,:)
    real(field_r), pointer :: svcross(:,:)

    if (is_sampling_timestep(xy_file_ids(1))) then
      do cross = 1, nxy
        call xy_files(cross)%get_pointer('u', u)
        call xy_files(cross)%get_pointer('v', v)
        call xy_files(cross)%get_pointer('w', w)
        call xy_files(cross)%get_pointer('thl', thl)
        call xy_files(cross)%get_pointer('thv', thv)
        call xy_files(cross)%get_pointer('qt', qt)
        call xy_files(cross)%get_pointer('ql', ql)
        call xy_files(cross)%get_pointer('buoy', buoy)
        call xy_files(cross)%get_pointer('e120', e12)

        k = crossheight(cross)

        do n = 1, nsv
          call xy_files(cross)%get_pointer(trim(tracer_prop(n)%tracname), svcross)
          !$acc kernels default(present) async
          svcross(:,:) = sv0(2:i1,2:j1,k,n)
          !$acc end kernels
        end do

        !$acc kernels default(present) async
        u(:,:) = u0(2:i1,2:j1,k) + cu
        v(:,:) = v0(2:i1,2:j1,k) + cv
        w(:,:) = w0(2:i1,2:j1,k)
        e12(:,:) = e120(2:i1,2:j1,k)
        !$acc end kernels

        !$acc parallel loop collapse(2) default(present) async
        do j = 2, j1
          do i = 2, i1
            qt(i,j) = qt0(i,j,k)
            ql(i,j) = ql0(i,j,k)
            thl(i,j) = thl0(i,j,k)
            thv(i,j) = calc_virt_pot_temp(thl0(i,j,k), qt0(i,j,k), &
                                          ql0(i,j,k), exnf(k))
            buoy(i,j) = thv(i,j) - thvf(k)
          end do
        end do
      end do
    end if

  end subroutine wrthorz

  !> Do the yz crosssections and dump them to file.
  subroutine wrtorth

    integer :: i, j, k, n, cross

    real(field_r), pointer :: u(:,:)
    real(field_r), pointer :: v(:,:)
    real(field_r), pointer :: w(:,:)
    real(field_r), pointer :: thl(:,:)
    real(field_r), pointer :: thv(:,:)
    real(field_r), pointer :: qt(:,:)
    real(field_r), pointer :: ql(:,:)
    real(field_r), pointer :: buoy(:,:)
    real(field_r), pointer :: e12(:,:)
    real(field_r), pointer :: svcross(:,:)

    if (nyz > 0) then
      if (is_sampling_timestep(yz_file_ids(1))) then
        do cross = 1, nyz
          call yz_files(cross)%get_pointer('u', u)
          call yz_files(cross)%get_pointer('v', v)
          call yz_files(cross)%get_pointer('w', w)
          call yz_files(cross)%get_pointer('thl', thl)
          call yz_files(cross)%get_pointer('thv', thv)
          call yz_files(cross)%get_pointer('qt', qt)
          call yz_files(cross)%get_pointer('ql', ql)
          call yz_files(cross)%get_pointer('buoy', buoy)
          call yz_files(cross)%get_pointer('e120', e12)

          i = crossortho_local(cross)  ! 2-indexed local array index

          do n = 1, nsv
            call yz_files(cross)%get_pointer(trim(tracer_prop(n)%tracname), svcross)
            !$acc kernels default(present) async
            svcross(:,:) = sv0(i,2:j1,1:kmax,n)
            !$acc end kernels
          end do

          !$acc kernels default(present) async
          u(:,:) = u0(i,2:j1,1:kmax) + cu
          v(:,:) = v0(i,2:j1,1:kmax) + cv
          w(:,:) = w0(i,2:j1,1:kmax)
          e12(:,:) = e120(i,2:j1,1:kmax)
          !$acc end kernels

          !$acc parallel loop collapse(2) default(present) async
          do k = 1, kmax
            do j = 2, j1
              qt(j,k) = qt0(i,j,k)
              ql(j,k) = ql0(i,j,k)
              thl(j,k) = thl0(i,j,k)
              thv(j,k) = calc_virt_pot_temp(thl0(i,j,k), qt0(i,j,k), &
                                            ql0(i,j,k), exnf(k))
              buoy(j,k) = thv(j,k) - thvf(k)
            end do
          end do
        end do
      end if
    end if

  end subroutine wrtorth

end module modcrosssection

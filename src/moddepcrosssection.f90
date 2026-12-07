!> \file moddepcrosssection.f90
!!  Dumps fields of deposition data of scalars to depo_*.myidx.myidy.expnr
!! If netcdf is true, this module leads the depcross.myidx.myidy.expnr.nc output
!!
!!  \author Leon Geers, TNO
!!  \par Revision list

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
!  Copyright 1993-2026 Delft University of Technology, Wageningen University, Utrecht University, KNMI, TNO
!
module moddepcrosssection
  use tstep, only: limit_dt_to_time, calc_next_time_from_interval, is_interval_due
  use modlsm, only : llsm
  use moddrydeposition, only : ldrydep
  use modglobal, only : longint, nsv
  use modtracers, only: tracer_prop
  use modlogging, only: finish

  implicit none
  character(len=*), parameter :: modname = 'moddepcrossection'
  private
  public :: initdepcrosssection, depcrosssection, exitdepcrosssection
  save
  ! NetCDF variables
  integer :: ncid, nrec = 0
  character(80) :: fname
  character(80), allocatable, dimension(:, :) :: ncname
  character(80), dimension(1, 4) :: tncname

  ! integer :: nvar = 0  !< Number of variables (for now, equal to nsv, not using svskip)
  real :: dtav
  integer(kind=longint) :: idtav, tnext
  logical :: ldepcrosssection = .false.  !< Switch for doing depcrosssection (on/off)


contains
  !> Initializing depcrosssection. Read out the namelist, initializing the variables
  subroutine initdepcrosssection
    use modmpi, only : myid, comm3d, myidx, myidy, &
        mpierr, D_MPI_BCAST
    use modglobal, only : dtav_glob, ifnamopt, fname_options, &
      checknamelisterror, tres, ladaptive, &
        dtmax, iexpnr, imax, jmax, output_prefix
    use modstat_nc, only : lnetcdf, open_nc, define_nc, ncinfo, &
        nctiminfo, writestat_dims_nc
    use moddrydeposition, only : ndeptracers
    use fortran_support,  only : nnml_output

    implicit none

    character(len=*), parameter :: routine = modname//'/initdepcrosssection'

    integer :: ierr, isv, idt
    character(80) :: varname, varlongname

    namelist/NAMDEPCROSSSECTION/ ldepcrosssection, dtav

    dtav = dtav_glob
    if (myid==0) then
      open(ifnamopt, file=fname_options, status='old', iostat=ierr)
      read(ifnamopt, NAMDEPCROSSSECTION, iostat=ierr)
      call checknamelisterror(ierr, ifnamopt, 'NAMDEPCROSSSECTION')
      write(nnml_output, NAMDEPCROSSSECTION)
      close(ifnamopt)
    end if

    if (ldepcrosssection .and. (.not. llsm .or. .not. ldrydep .or. ndeptracers == 0)) then
      ldepcrosssection = .false.
      write (6, *) "Ignoring ldepcrosssection, since no dry deposition &
        & and/or land surface model defined"
   end if

#if defined(DALES_GPU)
    if (ldepcrosssection) then
      call finish(routine, "depcrosssection not supported on GPU")
    end if
#endif

    call D_MPI_BCAST(dtav,             1, 0, comm3d, mpierr)
    call D_MPI_BCAST(ldepcrosssection, 1, 0, comm3d, mpierr)

    idtav = int(dtav / tres, kind=kind(idtav))
    tnext = calc_next_time_from_interval(idtav)
    if(.not. ldepcrosssection) return
    call limit_dt_to_time([tnext])

    if (.not. ladaptive .and. abs(dtav/dtmax-nint(dtav/dtmax))>1e-4) then
      call finish(routine, 'depcrosssection: dtav should be a integer multiple of dtmax')
    end if

    if ( lnetcdf ) then
      write(fname, '(a,i3.3,a,i3.3,a,i3.3,a)') 'depcross.', myidx, &
        '.', myidy, '.', iexpnr, '.nc'

      allocate(ncname(ndeptracers, 4))

      call nctiminfo(tncname(1, :))
      idt = 1
      do isv = 1, nsv
        if (.not. tracer_prop(isv)%ldep) cycle
        write (varname, '(a,a)') 'drydep_', trim(tracer_prop(isv)%tracname)
        write (varlongname, '(a,a)')  'Dry deposition flux of ', trim(tracer_prop(isv)%tracname)
        call ncinfo(ncname(idt, :), varname, varlongname, 'kg / (m2 * s)', 'tt0t')
        idt = idt+1
      end do
      call open_nc(trim(output_prefix)//fname, ncid, nrec, n1=imax, n2=jmax)
      if (nrec==0) then
        call define_nc(ncid, 1, tncname)
        call writestat_dims_nc(ncid)
        call define_nc(ncid, ndeptracers, ncname)
      end if
    end if
  end subroutine initdepcrosssection

  !> Do crosssection. Collect data to truncated (2 byte) integers, and write them to file
  subroutine depcrosssection
    use modglobal, only : rk3step
    use modstat_nc, only : writestat_nc
    implicit none

    if (.not. ldepcrosssection) return
    if (rk3step/=3) return
    if (.not. is_interval_due(idtav)) then
      call limit_dt_to_time([tnext])
      return
    end if
    tnext = calc_next_time_from_interval(idtav)
    call limit_dt_to_time([tnext])

    call wrtdrydepfields

  end subroutine depcrosssection

  subroutine wrtdrydepfields
    use moddrydeposition, only : depfield
    use modglobal, only : i1, j1, nsv, imax, jmax, rtimee
    use modfields, only : rhof
    use modstat_nc, only : lnetcdf, writestat_nc
    use moddrydeposition, only : ndeptracers
    use modtracers, only : tracer_prop
    implicit none

    real, allocatable :: depfield_massflux(:, :, :)
    integer :: isv, idt
    real    :: MW_air = 28.9644

    allocate(depfield_massflux(1:imax, 1:jmax, ndeptracers))

    ! Store the flux as a positive number
    ! depfield_massflux(1:imax, 1:jmax, 1:ndeptracers) = -depfield(2:i1, 2:j1, 1:ndeptracers) &
    !     * rhof(1) * 1e-6  ! to go from ug*m/(s*g) to kg/(m2*s)
    idt = 1
    do isv = 1, nsv
      if (.not. tracer_prop(isv)%ldep) cycle
      depfield_massflux(1:imax, 1:jmax, idt) = -depfield(2:i1, 2:j1, idt) &
          * rhof(1) * (tracer_prop(isv)%molar_mass/MW_air) * 1e-9  ! from ppb m s-1 to kg/(m2*s)
      idt = idt + 1
    end do

    if (lnetcdf) then
      call writestat_nc(ncid, 1, tncname, (/rtimee/), nrec, .true.)
      call writestat_nc(ncid, ndeptracers, ncname, depfield_massflux, nrec, imax, jmax)
    end if

    deallocate(depfield_massflux)
  end subroutine wrtdrydepfields

  !> Clean up when leaving the run
  subroutine exitdepcrosssection
    use modstat_nc, only : exitstat_nc, lnetcdf
    implicit none

    if(ldepcrosssection .and. lnetcdf) then
      call exitstat_nc(ncid)
      deallocate(ncname)
    end if
  end subroutine exitdepcrosssection

end module moddepcrosssection

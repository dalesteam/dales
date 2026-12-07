!> \file modcloudfield.f90
!!  Dumps all the wet points in the field

!>
!! Dumps all the wet points in the field to clouds.myid.expnr
!>
!!  \author Harm Jonker, TU Delft
!  This file is part of DALES.
!  \todo
!  Write into netcdf files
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

module modcloudfield

  use tstep, only: limit_dt_to_time, calc_next_time_from_interval, is_interval_due
  use modglobal, only : longint
  use modlogging, only: finish

implicit none
character(len=*), parameter :: modname = 'modcloudfield'
private
PUBLIC :: initcloudfield, cloudfield
save

  real    :: dtav
  integer(kind=longint) :: idtav,tnext
  logical :: lcloudfield= .false. !< switch for writing cloud field (on/off)
  logical :: laddinfo   = .false. !< switch to write ql and w values (on/off)

contains
!> Initializing Cloudfield. Read out the namelist, initializing the variables
  subroutine initcloudfield
    use modmpi,   only :myid,mpierr,comm3d,D_MPI_BCAST
    use modglobal,only :ifnamopt,fname_options,dtmax,dtav_glob,ladaptive,tres,checknamelisterror
    use fortran_support, only: nnml_output
    implicit none
    character(len=*), parameter :: routine = modname//'/initcloudfield'
    integer :: ierr
    namelist/NAMCLOUDFIELD/ &
    dtav,lcloudfield, laddinfo

    dtav = dtav_glob

    if(myid==0)then
      open(ifnamopt,file=fname_options,status='old',iostat=ierr)
      read (ifnamopt,NAMCLOUDFIELD,iostat=ierr)
       call checknamelisterror(ierr, ifnamopt, 'NAMCLOUDFIELD')
      write(nnml_output ,NAMCLOUDFIELD)
      close(ifnamopt)
    end if

    call D_MPI_BCAST(dtav         ,1,0,comm3d,mpierr)
    call D_MPI_BCAST(lcloudfield  ,1,0,comm3d,mpierr)
    call D_MPI_BCAST(laddinfo     ,1,0,comm3d,mpierr)

    idtav = int(dtav / tres, kind=kind(idtav))
    tnext = calc_next_time_from_interval(idtav)

    if(.not.(lcloudfield)) return

#if defined(DALES_GPU)
    call finish(routine, "cloudfield not supported on GPU")
#endif

    if (.not. ladaptive .and. abs(dtav/dtmax-nint(dtav/dtmax))>1e-4) then
      call finish(routine, 'dtav should be a integer multiple of dtmax')
    end if


  end subroutine initcloudfield
!>Run cloudfield. Dump the coordinates to file
   subroutine cloudfield
    use modglobal, only : imax,i1,jmax,j1,kmax, rk3step,rtimee, cexpnr,ifoutput
    use modfields, only : w0,ql0
    use modmpi,    only : cmyid
    implicit none

    integer  :: ncl
    integer,allocatable ::   ipos(:), jpos(:), kpos(:)
    integer,allocatable ::   wcl(:), qlcl(:)
    integer i,j,k,n,cldpoints

    if (.not. lcloudfield) return
    if (rk3step/=3) return
    if(.not. is_interval_due(idtav)) then
      call limit_dt_to_time([tnext])
      return
    end if
    tnext = calc_next_time_from_interval(idtav)
    call limit_dt_to_time([tnext])

    ncl  = imax*jmax*kmax
    allocate (ipos(ncl),jpos(ncl),kpos(ncl),wcl(ncl),qlcl(ncl))

    if(laddinfo) then
      n = 0
      do  i=2,i1
      do  j=2,j1
      do  k=1,kmax
        if (ql0(i,j,k) > 0 ) then
          n = n + 1
          ipos(n) = i-1
          jpos(n) = j-1
          kpos(n) = k
          qlcl(n) = nint(1.0e6 * ql0(i,j,k))
          wcl(n)  = nint(100.0  * (w0(i,j,k)+w0(i,j,k+1))/2)
        end if
      end do
      end do
      end do
    else
      n = 0
      do  i=2,i1
      do  j=2,j1
      do  k=1,kmax
        if (ql0(i,j,k) > 0 ) then
          n = n + 1
          ipos(n) = i-1
          jpos(n) = j-1
          kpos(n) = k
        end if
      end do
      end do
      end do
    end if

    cldpoints = n

    open(ifoutput,file='clouds'//cmyid//'.'//cexpnr,position='append')

    if(laddinfo) then
      write(ifoutput,'(2i10)') nint(rtimee),cldpoints
      if( cldpoints > 0 ) then
      write(ifoutput,'(i3,2i4,2i5)') &
          (ipos(n),jpos(n),kpos(n),qlcl(n),wcl(n),n=1,cldpoints)
      end if
    else
      write(ifoutput,'(2i10)') nint(rtimee),cldpoints
      if( cldpoints > 0 ) then
      write(ifoutput,'(i3,2i4)') &
          (ipos(n),jpos(n),kpos(n),n=1,cldpoints)
      end if
    end if

    close(ifoutput)

    deallocate(ipos,jpos,kpos,wcl,qlcl)

  end subroutine cloudfield

end module modcloudfield

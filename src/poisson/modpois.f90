!> \file modpois.f90
!!  Solves the Poisson equation for the pressure fluctuations

!>
!!  Solves the Poisson equation for the pressure fluctuations
!>
!!  \author Harm Jonker, TU Delft
!!  \author Hans Cuijpers, IMAU
!!  \todo documentation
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
!  Copyright 1993-2026 Delft University of Technology, Wageningen University, Utrecht University, KNMI
!            2014      Netherlands eScience Center
!

module modpois
use modglobal,    only : ifnamopt, checknamelisterror, lperiodic
use modmpi,       only : myid, commwrld, d_mpi_bcast
use modprecision, only : pois_r
use modpois_data, only: p, Fp, d, xyrt, pup, pvp, pwp, a, b, c, ps, pe, qs, &
                          qe, maxiter, tolerance, n_pre, n_post, precond_id, &
                          maxiter_precond, hypre_logging, psolver, solver_id
use modtimer
use modlogging,   only: finish
use modpois_fft_solver, only: fft_solver_init, fft_solve, fft_solver_exit
use modchecksim, only: chkdiv
implicit none
character(len=*), parameter :: modname = 'modpois'
private
public :: initpois,poisson,exitpois
public :: poisson_solver_read_namelist

contains

  subroutine poisson_solver_read_namelist(nml_filename)

    use fortran_support, only: nnml_output

    character(len=*), intent(in) :: nml_filename !< Name of namelist file.

    integer :: ierr !< Error code.

    namelist /solver/ solver_id, maxiter, tolerance, n_pre, n_post, &
      precond_id, maxiter_precond, hypre_logging

    ! Set a default solver based on how DALES is compiled.
#if defined(DALES_GPU)
    solver_id = 200
#elif defined(USE_FFTW)
    solver_id = 100
#else
    solver_id = 0
#endif

    if (myid == 0) then
      open(ifnamopt, file=nml_filename, status='old', iostat=ierr)
      read(ifnamopt, solver, iostat=ierr)
      call checknamelisterror(ierr, ifnamopt, 'solver')
      write(nnml_output ,solver)
      close(ifnamopt)
    end if

    call d_mpi_bcast(solver_id, 1, 0, commwrld, ierr)
    call d_mpi_bcast(maxiter, 1, 0, commwrld, ierr)
    call d_mpi_bcast(n_pre, 1, 0, commwrld, ierr)
    call d_mpi_bcast(n_post, 1, 0, commwrld, ierr)
    call d_mpi_bcast(tolerance, 1, 0, commwrld, ierr)
    call d_mpi_bcast(precond_id, 1, 0, commwrld, ierr)
    call d_mpi_bcast(maxiter_precond, 1, 0, commwrld, ierr)

  end subroutine poisson_solver_read_namelist

  subroutine initpois
    use modglobal, only : i1,j1,ih,jh,k1,kmax
    use modhypre, only : inithypre_grid, inithypre_solver

    implicit none

    character(len=*), parameter :: routine = modname//'/initpois'

    call fft_solver_init(solver_id, lperiodic, p)

    select case (solver_id)
      case (0, 100, 200) ! FFT-based solvers
        call fft_solver_init(solver_id, lperiodic, p)
      case default ! TODO: add explicit value for solver_id for HYPRE solver
        ! HYPRE based solver

        ! by default, DALES does not fallback on FFT based solver when HYPRE doesn't converge. If you do want that:
        ! (1) uncomment this line, and
        !call fft_solver_init(0, lperiodic, p)

        ! 2) comment out this line
        allocate(p(2-ih:i1+ih,2-jh:j1+jh,kmax))

        call inithypre_grid
        call inithypre_solver(psolver,solver_id,maxiter,tolerance,precond_id,n_pre,n_post,maxiter_precond)
    end select


    allocate(pup(2-ih:i1+ih,2-jh:j1+jh,kmax))
    allocate(pvp(2-ih:i1+ih,2-jh:j1+jh,kmax))
    allocate(pwp(2-ih:i1+ih,2-jh:j1+jh,k1))

    pup = 0 ! these fields use only one halo cell but are exchanged with ih,jh halo cells
    pvp = 0 ! initialize now to not have uninitialized data in the unused halo cells

    allocate(a(kmax), b(kmax), c(kmax))
    !$acc enter data copyin(pup, pvp)
    !$omp target enter data map(to:pup,pvp)
    !$acc enter data create(pwp, a, b, c)
    !$omp target enter data map(alloc:pwp,a,b,c)

  end subroutine initpois

  subroutine exitpois
    use modhypre, only : exithypre_grid, exithypre_solver

    implicit none

    select case (solver_id)
      case (0, 100, 200) ! FFT-based solvers
        call fft_solver_exit()
        !$acc exit data delete(pup, pvp, pwp, a, b, c)
      case default ! TODO: add explicit value for solver_id for HYPRE solver
      ! HYPRE based solver
        !call fft_solver_exit()
        deallocate(p)
        call exithypre_grid
        call exithypre_solver(psolver)
    end select

  end subroutine exitpois

  subroutine poisson
    use modmpi, only : myid
    use modhypre, only : solve_hypre, set_zero_guess

    implicit none
    !real wtime
    logical converged

    call timer_tic('modpois/poisson', 0)

    call fillps

    select case (solver_id)
      case (0, 100, 200) ! FFT-based solvers
        ! Already solved in fft_solve
        call fft_solve(p)
      case default ! TODO: add explicit value for solver_id for HYPRE solver
        ! HYPRE based solver
        call solve_hypre(psolver, p, converged)
        if (.not. converged) then
          if (myid == 0) then
            write (*,*) 'Not converged'
          endif
          !call set_zero_guess()
          !call solve_hypre(psolver, p, converged)
          !call fillps

          !call fft_solve(p)

          ! Re-use our current solution as the next initial guess
          !call set_initial_guess(p)
        endif
    end select

    call tderive

    call timer_toc('modpois/poisson')
  end subroutine poisson

  subroutine fillps
! **************************************************************
! Fill the right hand for the poisson solver.
! Call excj to set the values in the halo zone.
! Also we take wp(i,j,1) and wp(i,j,k1) equal to zero.
! **************************************************************

  ! Chiel van Heerwaarden,  19 June 2007
  ! Adapted fillps for RK3 time loop

    use modfields, only : up, vp, wp, um, vm, wm, rhobf,rhobh
    use modglobal, only : rk3step,i1,j1,kmax,k1,dx,dy,dzf,rdt,ih,jh, &
      lboundary,lopenbc,i2,j2,lperiodic
    use modmpi,    only : excjs
    use modopenboundary, only : openboundary_excjs
    implicit none

    integer :: i, j, k, ex, ey
    real(pois_r) :: rk3coef_inv

    call timer_tic('modpois/fillps', 1)

    ex = i1
    ey = j1

    if(lopenbc) then
       ! do exchanges here, because we have boundary conditions for up, vp but not for pup,pvp below
       ! note: needs um, vm to be exchanged also
      call openboundary_excjs(up   , 2,i1,2,j1,1,k1,ih,jh,.not.lboundary(1:4).or.lperiodic(1:4))
      call openboundary_excjs(vp   , 2,i1,2,j1,1,k1,ih,jh,.not.lboundary(1:4).or.lperiodic(1:4))
      call openboundary_excjs(um   , 2,i1,2,j1,1,k1,ih,jh,.not.lboundary(1:4).or.lperiodic(1:4))
      call openboundary_excjs(vm   , 2,i1,2,j1,1,k1,ih,jh,.not.lboundary(1:4).or.lperiodic(1:4))
      ex = i2
      ey = j2
   endif

  ! TODO: allocate these in initpois
  rk3coef_inv = (4. - dble(rk3step)) / rdt

  !$acc parallel loop collapse(3) default(present) async(1)
  !$omp target teams loop collapse(3) defaultmap(present:aggregate)&
  !$omp defaultmap(present:allocatable)
  do k=1,kmax
    do j=2,ey ! openbc needs these to i2,j2. Periodic bc needs them to i1,j1
      do i=2,ex
        pup(i,j,k) = up(i,j,k) + um(i,j,k) * rk3coef_inv
        pvp(i,j,k) = vp(i,j,k) + vm(i,j,k) * rk3coef_inv
        pwp(i,j,k) = wp(i,j,k) + wm(i,j,k) * rk3coef_inv
      end do
    end do
  end do


  !****************************************************************

  !     Fill the right hand for the poisson solver.
  !     Call excjs to set the values in the halo zone.
  !     Also we take wp(i,j,1) and wp(i,j,k1) equal to zero.

  !**************************************************************

    !$acc parallel loop collapse(2) default(present) async(1)
    !$omp target teams loop collapse(2) defaultmap(present:aggregate)&
    !$omp defaultmap(present:allocatable)
    do j=2,j1
      do i=2,i1
        pwp(i,j,1)  = 0.
        pwp(i,j,k1) = wp(i,j,k1) + wm(i,j,k1) * rk3coef_inv
        !pwp(i,j,k1) = 0.
      end do
    end do

    ! Already implemented in loop for pup and periodicity check for up and vp for openbc
    !call excjs(pup,2,i1,2,j1,1,kmax,ih,jh)
    !call excjs(pvp,2,i1,2,j1,1,kmax,ih,jh)
    if(.not. lopenbc) then
      ! FIXME: do mpi on GPU
      !$omp target update from(pup, pvp)
      call excjs( pup           , 2,i1,2,j1,1,kmax,ih,jh)
      call excjs( pvp           , 2,i1,2,j1,1,kmax,ih,jh)
      !$omp target update to(pup, pvp)
    endif

    !$acc parallel loop collapse(3) default(present) async(1)
    !$omp target teams loop collapse(3) defaultmap(present:aggregate)&
    !$omp defaultmap(present:allocatable)
    do k=1,kmax
      do j=2,j1
        do i=2,i1
          p(i,j,k)  =  rhobf(k)*(( pup(i+1,j,k)-pup(i,j,k) ) / dx &
                                +( pvp(i,j+1,k)-pvp(i,j,k) ) / dy ) &
                      +( pwp(i,j,k+1)*rhobh(k+1)-pwp(i,j,k)*rhobh(k)) / dzf(k)
        end do
      end do
    end do

    !$acc wait(1)

    call timer_toc('modpois/fillps')

  end subroutine fillps

  subroutine tderive
!-----------------------------------------------------------------|
!                                                                 |
!*** *tderive*  read input fields for initialisation              |
!                                                                 |
!      Hans Cuijpers   I.M.A.U.     06/01/1995                    |
!                                                                 |
!     purpose.                                                    |
!     --------                                                    |
!                                                                 |
!     Refill array p with pressure values.                        |
!                                                                 |
!     Further we set cyclic boundary conditions for the pressure- |
!     fluctuations in the x-y plane.                              |
!                                                                 |
!**   interface.                                                  |
!     ----------                                                  |
!                                                                 |
!             *tderive* is called from *program*.                 |
!                                                                 |
!-----------------------------------------------------------------|

    use modfields, only : up, vp, wp
    use modglobal, only : i1,j1,kmax,dx,dy,dzh,ih,jh,lopenbc,lboundary,i2,j2,lperiodic
    use modmpi,    only : excjs
    use modopenboundary, only : openboundary_excjs
    implicit none
    integer i,j,k

    call timer_tic('modpois/tderive', 1)

  ! **  Cyclic boundary conditions **************
  ! **  set by the commcart communication in excj
  if(lopenbc) then ! If openboundaries are used only cyclic conditions for non-domain boundaries, hom. Neumann otherwise.
    call openboundary_excjs(p   , 2,i1,2,j1,1,kmax,ih,jh,.not.lboundary(1:4).or.lperiodic(1:4))
    if(lboundary(1).and. .not. lperiodic(1)) p(1,:,:) = p(2,:,:)
    if(lboundary(2).and. .not. lperiodic(2)) p(i2,:,:) = p(i1,:,:)
    if(lboundary(3).and. .not. lperiodic(3)) p(:,1,:) = p(:,2,:)
    if(lboundary(4).and. .not. lperiodic(4)) p(:,j2,:) = p(:,j1,:)
  else
    ! FIXME: mpi on gpu
    call excjs( p, 2,i1,2,j1,1,kmax,ih,jh)
    !$omp target update to(p)
  endif

  !*****************************************************************
  ! **  Calculate time-derivative for the velocities with known ****
  ! **  pressure gradients.  ***************************************
  !*****************************************************************

    !$acc parallel loop collapse(3) default(present) async(1)
    !$omp target teams loop collapse(3) defaultmap(present:aggregate)&
    !$omp defaultmap(present:allocatable)
    do k=1,kmax
      do j=2,j1
        do i=2,i1
          up(i,j,k) = up(i,j,k)-(p(i,j,k)-p(i-1,j,k))/dx
          vp(i,j,k) = vp(i,j,k)-(p(i,j,k)-p(i,j-1,k))/dy
        end do
      end do
    end do

    !$acc parallel loop collapse(3) default(present) async(1)
    !$omp target teams loop collapse(3) defaultmap(present:aggregate)&
    !$omp defaultmap(present:allocatable)
    do k=2,kmax
      do j=2,j1
        do i=2,i1
          wp(i,j,k) = wp(i,j,k)-(p(i,j,k)-p(i,j,k-1))/dzh(k)
        end do
      end do
    end do

    !$acc wait(1)

    call timer_toc('modpois/tderive')

    return
  end subroutine tderive
end module modpois

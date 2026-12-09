!> \file modlsmcrosssection.f90
!!   Dumps an instantenous lsmcrosssection of the field
!! lsmcrosssections in the yz-plane and in the xy-plane            |
!        of u,v,w,thl,thv,qt,ql. Written to movv_*.expnr and movh_*.expnr
!! If netcdf is true, this module leads the cross.myid.expnr.nc output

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
!
module modlsmcrosssection

  use modglobal,          only : longint
  use modlogging,         only : finish, warning
  use modnetcdf_file_t,   only : cross_section_file_t
  use modprecision,       only : field_r
  use modstat_nc_files,   only : add_output_file, is_sampling_timestep
  use modsurfdata,        only : ksoilmax

  implicit none

  character(len=*), parameter :: modname = 'modlsmcrosssection'

  private

  public :: initlsmcrosssection, lsmcrosssection

  save

  real    :: dtav
  integer(kind=longint) :: idtav, tnext
  logical :: lcross = .false.     !< switch for doing the lsmcrosssection (on/off)
  logical :: lcrosssoil = .false. !< switch for doing vertical soil crosssection (on/off)
  integer :: crossplane = 2       !< Location of the xz lsmcrosssection
  integer :: crossplane_local = -1 !< Local j-index of xz crosssection on this rank
  integer :: crossheight = 2      !< Height of the xy lsmcrosssection
  character(4) :: cheight

  type(cross_section_file_t) :: soil_xz_file
  type(cross_section_file_t) :: soil_xy_file
  type(cross_section_file_t) :: surf_file

  integer :: soil_xz_file_id = 0
  integer :: soil_xy_file_id = 0
  integer :: surf_file_id = 0

  logical :: soil_xz_enabled = .false.
  logical :: soil_xy_enabled = .false.
  logical :: surf_enabled = .false.
  logical :: lenable_gradients = .true.
  logical :: lenable_temp_more = .true.
  logical :: lsubgrid_output = .true.
  logical :: ltile_output = .false.
  logical :: ltile_h = .true., ltile_le = .true., ltile_g = .true.
  logical :: ltile_wthl = .true., ltile_wqt = .true., ltile_tskin = .true.
  logical :: ltile_thlskin = .true., ltile_qtskin = .true., ltile_db = .true.
  logical :: ltile_qnet = .true., ltile_obuk = .true., ltile_ustar = .true., ltile_ra = .true.

contains

  !> Initializing lsmcrosssection. Read out the namelist, initializing the variables
  subroutine initlsmcrosssection
    use modmpi,     only : myid, myidy, mpierr, comm3d, D_MPI_BCAST
    use modglobal,  only : ifnamopt, fname_options, dtmax, dtav_glob, ladaptive, &
      dt_lim, tres, btime, checknamelisterror, itot, jtot, output_prefix, &
      global_to_local_coordinate, coordinate_axis_y, coordinate_axis_zs, coordinate_index_interior, yt_global, &
      crosssection_xy, crosssection_xz
    use modstat_nc, only : lnetcdf, crosssection_dimensions, lcrosssection_add_slice_coordinate
    use modsurfdata, only : isurf, zsoilc
    use modlsm,     only : lags
    use modlsmdata, only : tile, nlu, z_soil
    use fortran_support, only : nnml_output

    implicit none

    character(len=*), parameter :: routine = modname//'/initlsmcrossection'

    integer :: ierr, crossplane_global, ilu_idx, crossplane_class
    real(field_r) :: loc
    character(len=4) :: cloc
    character(len=5) :: scalar_dims
    character(len=4) :: surface_scalar_dims
    character(len=64) :: vname

    namelist/NAMLSMCROSSSECTION/ &
    lcross, lcrosssoil, dtav, crossheight, crossplane, &
    lenable_gradients, lenable_temp_more, lsubgrid_output, ltile_output, &
    ltile_h, ltile_le, ltile_g, ltile_wthl, ltile_wqt, ltile_tskin, &
    ltile_thlskin, ltile_qtskin, ltile_db, ltile_qnet, ltile_obuk, ltile_ustar, ltile_ra

    dtav = dtav_glob
    if(myid==0)then
      open(ifnamopt,file=fname_options,status='old',iostat=ierr)
      read (ifnamopt,NAMLSMCROSSSECTION,iostat=ierr)
       call checknamelisterror(ierr, ifnamopt, 'NAMLSMCROSSSECTION')
      write(nnml_output ,NAMLSMCROSSSECTION)
      close(ifnamopt)
    end if

    if (lcross .and. .not. (isurf == 1 .or. isurf == 2 .or. isurf == 11)) then
       lcross = .FALSE.
       call warning(routine, "Ignoring lcross, lsmcrossection currently implemented only for isurf==1, 2, or 11.")
    endif

    if (lcrosssoil .and. .not. (isurf == 1 .or. isurf == 11)) then
       lcrosssoil = .FALSE.
       call warning (routine, "Ignoring lcrosssoil, lsm soil crossection currently implemented only for isurf==1 or 11.")
    endif

    if (lcross .and. .not. lnetcdf) then
       lcross = .FALSE.
       call warning (routine, "Ignoring lcross, lcross output implemented only for netcdf output.")
    endif

     if (lenable_temp_more .and. .not. (isurf == 1 .or. isurf == 11)) then
       lenable_temp_more = .FALSE.
       call warning(routine, "Ignoring lenable_temp_more, extra LSM diagnostics are only available for isurf==1 or 11.")
     endif

    if (lsubgrid_output .and. .not. (isurf == 1 .or. isurf == 11)) then
      lsubgrid_output = .false.
    end if

    call D_MPI_BCAST(dtav       ,1,0,comm3d,mpierr)
    call D_MPI_BCAST(lcross     ,1,0,comm3d,mpierr)
    call D_MPI_BCAST(lcrosssoil ,1,0,comm3d,mpierr)
    call D_MPI_BCAST(crossheight,1,0,comm3d,mpierr)
    call D_MPI_BCAST(crossplane ,1,0,comm3d,mpierr)
    call D_MPI_BCAST(lenable_gradients,1,0,comm3d,mpierr)
    call D_MPI_BCAST(lenable_temp_more,1,0,comm3d,mpierr)
    call D_MPI_BCAST(lsubgrid_output,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_output,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_h,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_le,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_g,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_wthl,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_wqt,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_tskin,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_thlskin,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_qtskin,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_db,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_qnet,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_obuk,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_ustar,1,0,comm3d,mpierr)
    call D_MPI_BCAST(ltile_ra,1,0,comm3d,mpierr)

    idtav = int(dtav / tres, kind=kind(idtav))

    if(.not.(lcross .or. lcrosssoil)) return

    if (lcrosssoil) then
      crossplane_global = crossplane
      if (crossheight < 1 .or. crossheight > ksoilmax .or. crossplane_global < 1 .or. crossplane_global > jtot + 1) then
        call finish(routine, 'lsmcrosssection: lsmcrosssection out of range')
      end if
      if (.not. ladaptive .and. abs(dtav/dtmax-nint(dtav/dtmax))>1e-4) then
        call finish(routine, 'lsmcrosssection: dtav should be a integer multiple of dtmax')
      end if
      
      if (.not. lnetcdf) return
      
      crossplane_local = global_to_local_coordinate(crossplane_global, axis=coordinate_axis_y,classification=crossplane_class)
      if (crossplane_class == coordinate_index_interior) then
        call crosssection_dimensions(crosssection_xz, scalar_dims=scalar_dims, soil=.true., &
                   add_slice_coordinate=lcrosssection_add_slice_coordinate)
        write(cloc, '(i4.4)') crossplane_global
        loc = yt_global(crossplane_global)
        soil_xz_file = cross_section_file_t(trim(output_prefix)//'lsmcrossxz.'//cloc, nx=itot, nzs=ksoilmax, &
                    loc=loc, lgpu=.false., slice_axis=coordinate_axis_y)
        call soil_xz_file%add_var('tsoil', 'xz crosssection of the Soil temperature', 'K', scalar_dims)
        call soil_xz_file%add_var('phiw', 'xz crosssection of the Soil moisture', 'm3/m3', scalar_dims)
        call add_output_file(soil_xz_file, dtav, soil_xz_file_id)
        soil_xz_enabled = .true.
      end if

      write(cheight, '(i4.4)') crossheight
      if (isurf == 1) then
        loc = zsoilc(crossheight)
      else
        loc = z_soil(crossheight)
      end if
      soil_xy_file = cross_section_file_t(trim(output_prefix)//'lsmcrossxy.'//cheight, nx=itot, ny=jtot, &
                  loc=loc, lgpu=.false., slice_axis=coordinate_axis_zs)
      call crosssection_dimensions(crosssection_xy, scalar_dims=scalar_dims, soil=.true., &
                   add_slice_coordinate=lcrosssection_add_slice_coordinate)
      call soil_xy_file%add_var('tsoil', 'xy crosssection of the Soil temperature', 'K', scalar_dims)
      call soil_xy_file%add_var('phiw', 'xy crosssection of the Soil moisture', 'm3/m3', scalar_dims)
      call add_output_file(soil_xy_file, dtav, soil_xy_file_id)
      soil_xy_enabled = .true.
    end if

    if (lcross.and.lnetcdf) then
      call crosssection_dimensions(crosssection_xy, scalar_dims=surface_scalar_dims)
      surf_file = cross_section_file_t(trim(output_prefix)//'surfcross', nx=itot, ny=jtot, lgpu=.false.)
      surf_enabled = .true.
      call add_output_file(surf_file, dtav, surf_file_id)

      if (isurf == 1) then
        call surf_file%add_var('Qnet', 'Net radiation', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('H', 'Sensible heat flux', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('LE', 'Latent heat flux', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('G0', 'Ground heat flux', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('tskin', 'Skin temperature', 'K', surface_scalar_dims)
        call surf_file%add_var('tendskin', 'Skin tendency', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('rs', 'Surface resistance', 's/m', surface_scalar_dims)
        call surf_file%add_var('ra', 'Aerodynamic resistance', 's/m', surface_scalar_dims)
        call surf_file%add_var('cliq', 'Fraction of vegetated surface covered with liquid water', '-', surface_scalar_dims)
        call surf_file%add_var('Wl', 'Liquid water reservoir', 'm', surface_scalar_dims)
        call surf_file%add_var('rssoil', 'Soil evaporation resistance', 's/m', surface_scalar_dims)
        call surf_file%add_var('rsveg', 'Vegetation resistance', 's/m', surface_scalar_dims)
      else if (isurf == 2) then
        call surf_file%add_var('hfss', 'Surface upward sensible heat flux', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('hfls', 'Surface upward latent heat flux', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('obuk', 'Obukhov length', 'm', surface_scalar_dims)
        call surf_file%add_var('ustar', 'Friction velocity', 'm/s^-1', surface_scalar_dims)
        call surf_file%add_var('Cs', 'Drag coefficient for scalars', '-', surface_scalar_dims)
        call surf_file%add_var('Cm', 'Drag coefficient for momentum', '-', surface_scalar_dims)
        call surf_file%add_var('z0h', 'Surface roughness length for heat', 'm', surface_scalar_dims)
        call surf_file%add_var('z0m', 'Surface roughness length for momentum', 'm', surface_scalar_dims)
      else if (isurf == 11) then
        call surf_file%add_var('H', 'Sensible heat flux', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('LE', 'Latent heat flux', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('G0', 'Ground heat flux', 'W/m^2', surface_scalar_dims)
        call surf_file%add_var('tskin', 'Skin temperature', 'K', surface_scalar_dims)
        call surf_file%add_var('obuk', 'Obukhov length', 'm', surface_scalar_dims)
        call surf_file%add_var('ustar', 'Friction velocity', 'm/s^-1', surface_scalar_dims)
        call surf_file%add_var('cliq', 'Fraction of vegetated surface covered with liquid water', '-', surface_scalar_dims)
        call surf_file%add_var('wl', 'Liquid water reservoir', 'm', surface_scalar_dims)
        call surf_file%add_var('ra', 'Aerodynamic resistance', 's/m', surface_scalar_dims)
        call surf_file%add_var('rssoil', 'Soil evaporation resistance', 's/m', surface_scalar_dims)
        call surf_file%add_var('rsveg', 'Vegetation resistance', 's/m', surface_scalar_dims)
        call surf_file%add_var('f1', 'f1(SWD) function vegetation resistance', 's/m', surface_scalar_dims)
        call surf_file%add_var('f2_b', 'f2(theta) function soil resistance', 's/m', surface_scalar_dims)
        call surf_file%add_var('Qnet', 'Net radiation', 'W/m^2', surface_scalar_dims)
        if (lags) then
          call surf_file%add_var('an_co2', 'Net CO2 assimilation', 'ppm m s-1', surface_scalar_dims)
          call surf_file%add_var('resp_co2', 'CO2 respiration soil + plant', 'ppm m s-1', surface_scalar_dims)
        end if

        if (ltile_output) then
        do ilu_idx = 1, nlu
          if (ltile_h) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_H', vname)
          call surf_file%add_var(trim(vname), 'Tile sensible heat flux', 'W/m^2', surface_scalar_dims)
          end if
          if (ltile_le) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_LE', vname)
          call surf_file%add_var(trim(vname), 'Tile latent heat flux', 'W/m^2', surface_scalar_dims)
          end if
          if (ltile_g) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_G', vname)
          call surf_file%add_var(trim(vname), 'Tile ground heat flux', 'W/m^2', surface_scalar_dims)
          end if
          if (ltile_wthl) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_wthl', vname)
          call surf_file%add_var(trim(vname), 'Tile kinematic heat flux', 'K m/s', surface_scalar_dims)
          end if
          if (ltile_wqt) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_wqt', vname)
          call surf_file%add_var(trim(vname), 'Tile kinematic moisture flux', 'kg/kg m/s', surface_scalar_dims)
          end if
          if (ltile_tskin) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_tskin', vname)
          call surf_file%add_var(trim(vname), 'Tile skin temperature', 'K', surface_scalar_dims)
          end if
          if (ltile_thlskin) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_thlskin', vname)
          call surf_file%add_var(trim(vname), 'Tile skin liquid water potential temperature', 'K', surface_scalar_dims)
          end if
          if (ltile_qtskin) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_qtskin', vname)
          call surf_file%add_var(trim(vname), 'Tile skin specific humidity', 'kg/kg', surface_scalar_dims)
          end if
          if (ltile_db) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_db', vname)
          call surf_file%add_var(trim(vname), 'Tile buoyancy difference surface-atmosphere', 'm s^-2', surface_scalar_dims)
          end if
          if (ltile_qnet) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_Qnet', vname)
          call surf_file%add_var(trim(vname), 'Tile net radiation', 'W/m^2', surface_scalar_dims)
          end if
          if (ltile_obuk) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_obuk', vname)
          call surf_file%add_var(trim(vname), 'Tile Obukhov length', 'm', surface_scalar_dims)
          end if
          if (ltile_ustar) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_ustar', vname)
          call surf_file%add_var(trim(vname), 'Tile friction velocity', 'm/s^-1', surface_scalar_dims)
          end if
          if (ltile_ra) then
          call make_tile_var_name(tile(ilu_idx)%lushort, '_ra', vname)
          call surf_file%add_var(trim(vname), 'Tile aerodynamic resistance', 's/m', surface_scalar_dims)
          end if
        end do
        end if
      end if

      if (lenable_gradients) then
        call surf_file%add_var('dudz', 'U-wind gradient in surface layer', 's^-1', surface_scalar_dims)
        call surf_file%add_var('dvdz', 'V-wind gradient in surface layer', 's^-1', surface_scalar_dims)
        call surf_file%add_var('dqtdz', 'Specific humidity gradient in surface layer', 'kg kg^-1 m^-1', surface_scalar_dims)
        call surf_file%add_var('dthldz', 'Liquid water potential temperature gradient in surface layer', 'K m^-1', surface_scalar_dims)
      end if

      if (lenable_temp_more) then
        call surf_file%add_var('thlskin', 'Grid-cell mean skin liquid water potential temperature', 'K', surface_scalar_dims)
        call surf_file%add_var('qtskin', 'Grid-cell mean skin specific humidity', 'kg/kg', surface_scalar_dims)
        call surf_file%add_var('db', 'Grid-cell mean buoyancy difference surface-atmosphere', 'm s^-2', surface_scalar_dims)
        call surf_file%add_var('thl0_1', 'Lowest model level liquid water potential temperature', 'K', surface_scalar_dims)
        call surf_file%add_var('qt0_1', 'Lowest model level specific humidity', 'kg/kg', surface_scalar_dims)
      end if

      if (lsubgrid_output) then
        call surf_file%add_var('sbtke', 'Lowest model level turbulent kinetic energy', 'm^2/s^2', surface_scalar_dims)
        call surf_file%add_var('ekm', 'Lowest model level momentum eddy diffusivity', 'm^2/s', surface_scalar_dims)
        call surf_file%add_var('tdef2', 'Lowest model level deformation term at the surface', 's^-2', surface_scalar_dims)
        call surf_file%add_var('tdef2_uvw', 'Surface deformation component from resolved velocity gradients', 's^-2', surface_scalar_dims)
        call surf_file%add_var('tdef2_xz', 'Surface deformation component from x-z shear', 's^-2', surface_scalar_dims)
        call surf_file%add_var('tdef2_xy', 'Surface deformation component from horizontal shear coupling', 's^-2', surface_scalar_dims)
        call surf_file%add_var('tdef2_yz', 'Surface deformation component from y-z shear', 's^-2', surface_scalar_dims)
        call surf_file%add_var('sbshr', 'Lowest model level shear', 'm^2/s^2', surface_scalar_dims)
        call surf_file%add_var('sbbuo', 'Lowest model level buoyancy', 'm^2/s^2', surface_scalar_dims)
        call surf_file%add_var('sbdiss', 'Lowest model level dissipation', 'm^2/s^2', surface_scalar_dims)
      end if
    end if

  end subroutine initlsmcrosssection
!>Run lsmcrosssection. Mainly timekeeping
  subroutine lsmcrosssection
    use modglobal, only : rk3step
    use modstat_nc, only : lnetcdf

    implicit none


    if (.not. (lcross .or. lcrosssoil)) return
    if (rk3step/=3) return

    if (lcrosssoil) then
       call wrtvert
       call wrthorz
    end if
    if (lcross) then
       call wrtsurf
    end if
  end subroutine lsmcrosssection


!> Do the xz lsmcrosssections and dump them to file
  subroutine wrtvert
    use modglobal,   only : i1, j1, cexpnr, ifoutput
    use modstat_nc,  only : lnetcdf
    use modsurfdata, only : tsoil, phiw

    implicit none

    integer :: i, k
    real(field_r), pointer :: tsoil_ptr(:,:), phiw_ptr(:,:)

    if (.not. is_sampling_timestep(soil_xz_file_id)) return

    if (crossplane_local < 2 .or. crossplane_local > j1) return

    open(ifoutput,file='movv_tsoil.'//cexpnr,position='append',action='write')
    write(ifoutput,'(es12.5)') ((tsoil(i,crossplane_local,k),i=2,i1),k=1,ksoilmax)
    close(ifoutput)

    open(ifoutput,file='movv_phiw.'//cexpnr,position='append',action='write')
    write(ifoutput,'(es12.5)') ((phiw(i,crossplane_local,k),i=2,i1),k=1,ksoilmax)
    close(ifoutput)

    if (.not. (lnetcdf .and. soil_xz_enabled)) return

    call soil_xz_file%get_pointer('tsoil', tsoil_ptr)
    call soil_xz_file%get_pointer('phiw', phiw_ptr)

    tsoil_ptr(:,:) = tsoil(2:i1, crossplane_local, 1:ksoilmax)
    phiw_ptr(:,:) = phiw(2:i1, crossplane_local, 1:ksoilmax)
  end subroutine wrtvert

!> Do the xy lsmcrosssections and dump them to file
  subroutine wrthorz
    use modglobal,   only : i1, j1, cexpnr, ifoutput
    use modstat_nc,  only : lnetcdf
    use modsurfdata, only : tsoil, phiw

    implicit none

    integer :: i, j
    real(field_r), pointer :: tsoil_ptr(:,:), phiw_ptr(:,:)

    if (.not. is_sampling_timestep(soil_xy_file_id)) return

    write(cheight,'(i4.4)') crossheight
    open(ifoutput,file='movh_tsoil.'//cexpnr,position='append',action='write')
    write(ifoutput,'(es12.5)') ((tsoil(i,j,crossheight),i=2,i1),j=2,j1)
    close(ifoutput)

    open(ifoutput,file='movh_phiw.'//cexpnr,position='append',action='write')
    write(ifoutput,'(es12.5)') ((phiw(i,j,crossheight),i=2,i1),j=2,j1)
    close(ifoutput)

    if (.not. (lnetcdf .and. soil_xy_enabled)) return

    call soil_xy_file%get_pointer('tsoil', tsoil_ptr)
    call soil_xy_file%get_pointer('phiw', phiw_ptr)

    tsoil_ptr(:,:) = tsoil(2:i1, 2:j1, crossheight)
    phiw_ptr(:,:) = phiw(2:i1, 2:j1, crossheight)
  end subroutine wrthorz

  !> Do the xy lsmcrosssections and dump them to file
  subroutine wrtsurf
    use modglobal,   only : i1, j1, cp, rlv, cu, cv, dzfi, dxi, dyi
    use modfields,   only : rhof, rhobf, e120, thl0, qt0, u0, v0, w0
    use modlsm,      only : f1, f2b, lags, an_co2, resp_co2
    use modslurb,    only : enable_slurb, fraction_slurb
    use modlsmdata,  only : tile, nlu
    use modsubgriddata, only : ekm, sbshr, sbbuo, sbdiss
    use modstat_nc,  only : lnetcdf
    use modsurfdata, only : Qnet, H, LE, G0, rs, ra, tskin, tendskin, &
                            cliq, rsveg, rssoil, Wl, isurf, obl, ustar, &
                            Cs, Cm, z0h, z0m, qtflux, thlflux, dudz, dvdz, dqtdz, dthldz, qskin

    implicit none

    integer :: i, j, ilu_idx
    character(len=64) :: vname
    real(field_r), pointer :: qnet_ptr(:,:), h_ptr(:,:), le_ptr(:,:), g0_ptr(:,:), tskin_ptr(:,:), tendskin_ptr(:,:), &
                              rs_ptr(:,:), ra_ptr(:,:), cliq_ptr(:,:), wl_ptr(:,:), rssoil_ptr(:,:), rsveg_ptr(:,:), &
                              hfss_ptr(:,:), hfls_ptr(:,:), obuk_ptr(:,:), ustar_ptr(:,:), cs_ptr(:,:), cm_ptr(:,:), &
                  z0h_ptr(:,:), z0m_ptr(:,:), f1_ptr(:,:), f2_b_ptr(:,:), an_co2_ptr(:,:), resp_co2_ptr(:,:), &
                  dudz_ptr(:,:), dvdz_ptr(:,:), dqtdz_ptr(:,:), dthldz_ptr(:,:), thlskin_ptr(:,:), qtskin_ptr(:,:), &
                db_ptr(:,:), thl0_1_ptr(:,:), qt0_1_ptr(:,:), tile_ptr(:,:), sbtke_ptr(:,:), ekm_ptr(:,:), tdef2_ptr(:,:), &
                tdef2_uvw_ptr(:,:), tdef2_xz_ptr(:,:), tdef2_xy_ptr(:,:), tdef2_yz_ptr(:,:), sbshr_ptr(:,:), sbbuo_ptr(:,:), sbdiss_ptr(:,:)

    real(field_r) :: horv, uwflux, vwflux, local_dudz, local_dvdz
    real(field_r) :: tdef2_uvw, tdef2_xz, tdef2_xy, tdef2_yz

    if (.not. (lnetcdf .and. surf_enabled)) return

    if (.not. is_sampling_timestep(surf_file_id)) return 

    if (isurf == 1) then
      call surf_file%get_pointer('Qnet', qnet_ptr)
      call surf_file%get_pointer('H', h_ptr)
      call surf_file%get_pointer('LE', le_ptr)
      call surf_file%get_pointer('G0', g0_ptr)
      call surf_file%get_pointer('tskin', tskin_ptr)
      call surf_file%get_pointer('tendskin', tendskin_ptr)
      call surf_file%get_pointer('rs', rs_ptr)
      call surf_file%get_pointer('ra', ra_ptr)
      call surf_file%get_pointer('cliq', cliq_ptr)
      call surf_file%get_pointer('Wl', wl_ptr)
      call surf_file%get_pointer('rssoil', rssoil_ptr)
      call surf_file%get_pointer('rsveg', rsveg_ptr)

      qnet_ptr(:,:) = Qnet(2:i1,2:j1)
      h_ptr(:,:) = H(2:i1,2:j1)
      le_ptr(:,:) = LE(2:i1,2:j1)
      g0_ptr(:,:) = G0(2:i1,2:j1)
      if (enable_slurb) then
        do ilu_idx = 1, nlu
          if (tile(ilu_idx)%lushort == 'slb') then
            g0_ptr(:,:) = g0_ptr(:,:) + fraction_slurb(2:i1,2:j1) * tile(ilu_idx)%G(2:i1,2:j1)
          end if
        end do
      end if
      tskin_ptr(:,:) = tskin(2:i1,2:j1)
      tendskin_ptr(:,:) = tendskin(2:i1,2:j1)
      rs_ptr(:,:) = rs(2:i1,2:j1)
      ra_ptr(:,:) = ra(2:i1,2:j1)
      cliq_ptr(:,:) = cliq(2:i1,2:j1)
      wl_ptr(:,:) = Wl(2:i1,2:j1)
      rssoil_ptr(:,:) = rssoil(2:i1,2:j1)
      rsveg_ptr(:,:) = rsveg(2:i1,2:j1)
    else if (isurf == 2) then
      call surf_file%get_pointer('hfss', hfss_ptr)
      call surf_file%get_pointer('hfls', hfls_ptr)
      call surf_file%get_pointer('obuk', obuk_ptr)
      call surf_file%get_pointer('ustar', ustar_ptr)
      call surf_file%get_pointer('Cs', cs_ptr)
      call surf_file%get_pointer('Cm', cm_ptr)
      call surf_file%get_pointer('z0h', z0h_ptr)
      call surf_file%get_pointer('z0m', z0m_ptr)

      hfss_ptr(:,:) = rhof(1) * cp * thlflux(2:i1,2:j1)
      hfls_ptr(:,:) = rhof(1) * rlv * qtflux(2:i1,2:j1)
      obuk_ptr(:,:) = obl(2:i1,2:j1)
      ustar_ptr(:,:) = ustar(2:i1,2:j1)
      cs_ptr(:,:) = Cs(2:i1,2:j1)
      cm_ptr(:,:) = Cm(2:i1,2:j1)
      z0h_ptr(:,:) = z0h(2:i1,2:j1)
      z0m_ptr(:,:) = z0m(2:i1,2:j1)
    else if (isurf == 11) then
      !$acc update host(H, LE, G0, tskin, qskin, obl, ustar, cliq, Wl, ra, rssoil, rsveg, f1, f2b, dudz, dvdz, dqtdz, dthldz, thl0, qt0)
      !$omp target update from(h,le,g0,tskin,obl,ustar,cliq,wl,ra,rssoil,&
      !$omp& rsveg,f1,f2b,qnet)
      if (ltile_output .or. enable_slurb) then
      do ilu_idx = 1, nlu
        !$acc update host(tile(ilu_idx)%H, tile(ilu_idx)%LE, tile(ilu_idx)%G, tile(ilu_idx)%wthl, tile(ilu_idx)%wqt, &
        !$acc& tile(ilu_idx)%tskin, tile(ilu_idx)%thlskin, tile(ilu_idx)%qtskin, tile(ilu_idx)%db, tile(ilu_idx)%Qnet, &
        !$acc& tile(ilu_idx)%obuk, tile(ilu_idx)%ustar, tile(ilu_idx)%ra)
      end do
      end if
      call surf_file%get_pointer('H', h_ptr)
      call surf_file%get_pointer('LE', le_ptr)
      call surf_file%get_pointer('G0', g0_ptr)
      call surf_file%get_pointer('tskin', tskin_ptr)
      call surf_file%get_pointer('obuk', obuk_ptr)
      call surf_file%get_pointer('ustar', ustar_ptr)
      call surf_file%get_pointer('cliq', cliq_ptr)
      call surf_file%get_pointer('wl', wl_ptr)
      call surf_file%get_pointer('ra', ra_ptr)
      call surf_file%get_pointer('rssoil', rssoil_ptr)
      call surf_file%get_pointer('rsveg', rsveg_ptr)
      call surf_file%get_pointer('f1', f1_ptr)
      call surf_file%get_pointer('f2_b', f2_b_ptr)
      call surf_file%get_pointer('Qnet', qnet_ptr)

      h_ptr(:,:) = H(2:i1,2:j1)
      le_ptr(:,:) = LE(2:i1,2:j1)
      g0_ptr(:,:) = G0(2:i1,2:j1)
      tskin_ptr(:,:) = tskin(2:i1,2:j1)
      obuk_ptr(:,:) = obl(2:i1,2:j1)
      ustar_ptr(:,:) = ustar(2:i1,2:j1)
      cliq_ptr(:,:) = cliq(2:i1,2:j1)
      wl_ptr(:,:) = Wl(2:i1,2:j1)
      ra_ptr(:,:) = ra(2:i1,2:j1)
      rssoil_ptr(:,:) = rssoil(2:i1,2:j1)
      rsveg_ptr(:,:) = rsveg(2:i1,2:j1)
      f1_ptr(:,:) = f1(2:i1,2:j1)
      f2_b_ptr(:,:) = f2b(2:i1,2:j1)
      qnet_ptr(:,:) = Qnet(2:i1,2:j1)

      if (ltile_output) then
      do ilu_idx = 1, nlu
        if (ltile_h) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_H', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%H(2:i1,2:j1)
        end if

        if (ltile_le) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_LE', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%LE(2:i1,2:j1)
        end if

        if (ltile_g) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_G', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%G(2:i1,2:j1)
        end if

        if (ltile_wthl) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_wthl', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%wthl(2:i1,2:j1)
        end if

        if (ltile_wqt) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_wqt', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%wqt(2:i1,2:j1)
        end if

        if (ltile_tskin) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_tskin', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%tskin(2:i1,2:j1)
        end if

        if (ltile_thlskin) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_thlskin', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%thlskin(2:i1,2:j1)
        end if

        if (ltile_qtskin) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_qtskin', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%qtskin(2:i1,2:j1)
        end if

        if (ltile_db) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_db', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%db(2:i1,2:j1)
        end if

        if (ltile_qnet) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_Qnet', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%Qnet(2:i1,2:j1)
        end if

        if (ltile_obuk) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_obuk', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%obuk(2:i1,2:j1)
        end if

        if (ltile_ustar) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_ustar', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%ustar(2:i1,2:j1)
        end if

        if (ltile_ra) then
        call make_tile_var_name(tile(ilu_idx)%lushort, '_ra', vname)
        call surf_file%get_pointer(trim(vname), tile_ptr)
        tile_ptr(:,:) = tile(ilu_idx)%ra(2:i1,2:j1)
        end if
      end do
      end if

      if (lags) then
        call surf_file%get_pointer('an_co2', an_co2_ptr)
        call surf_file%get_pointer('resp_co2', resp_co2_ptr)

        an_co2_ptr(:,:) = an_co2(2:i1,2:j1)
        resp_co2_ptr(:,:) = resp_co2(2:i1,2:j1)
      end if
    end if

    if (lenable_gradients) then
      call surf_file%get_pointer('dudz', dudz_ptr)
      call surf_file%get_pointer('dvdz', dvdz_ptr)
      call surf_file%get_pointer('dqtdz', dqtdz_ptr)
      call surf_file%get_pointer('dthldz', dthldz_ptr)

      dudz_ptr(:,:) = dudz(2:i1,2:j1)
      dvdz_ptr(:,:) = dvdz(2:i1,2:j1)
      dqtdz_ptr(:,:) = dqtdz(2:i1,2:j1)
      dthldz_ptr(:,:) = dthldz(2:i1,2:j1)
    end if

    if (lenable_temp_more) then
      do ilu_idx = 1, nlu
        !$acc update host(tile(ilu_idx)%thlskin, tile(ilu_idx)%qtskin, tile(ilu_idx)%db, tile(ilu_idx)%frac)
      end do

      call surf_file%get_pointer('thlskin', thlskin_ptr)
      call surf_file%get_pointer('qtskin', qtskin_ptr)
      call surf_file%get_pointer('db', db_ptr)
      call surf_file%get_pointer('thl0_1', thl0_1_ptr)
      call surf_file%get_pointer('qt0_1', qt0_1_ptr)

      thlskin_ptr(:,:) = tskin(2:i1,2:j1)
      qtskin_ptr(:,:) = qskin(2:i1,2:j1)
      thl0_1_ptr(:,:) = thl0(2:i1,2:j1,1)
      qt0_1_ptr(:,:) = qt0(2:i1,2:j1,1)

      db_ptr(:,:) = 0._field_r
      do ilu_idx = 1, nlu
        do j = 2, j1
          do i = 2, i1
            db_ptr(i,j) = db_ptr(i,j) + tile(ilu_idx)%frac(i,j) * tile(ilu_idx)%db(i,j)
          end do
        end do
      end do
    end if

    if (lsubgrid_output) then
      !$acc update host(u0, v0, w0, ustar, dudz, dvdz)

      call surf_file%get_pointer("sbtke", sbtke_ptr)
      call surf_file%get_pointer('ekm', ekm_ptr)
      call surf_file%get_pointer('tdef2', tdef2_ptr)
      call surf_file%get_pointer('tdef2_uvw', tdef2_uvw_ptr)
      call surf_file%get_pointer('tdef2_xz', tdef2_xz_ptr)
      call surf_file%get_pointer('tdef2_xy', tdef2_xy_ptr)
      call surf_file%get_pointer('tdef2_yz', tdef2_yz_ptr)
      call surf_file%get_pointer("sbshr", sbshr_ptr)
      call surf_file%get_pointer("sbbuo", sbbuo_ptr)
      call surf_file%get_pointer("sbdiss", sbdiss_ptr)

      sbtke_ptr(:,:) = e120(2:i1,2:j1,1)**2 * rhobf(1)
      ekm_ptr(:,:) = ekm(2:i1,2:j1,1)

      do j = 2, j1
        do i = 2, i1
          tdef2_uvw = 2._field_r * ( &
              ((u0(i+1,j  ,1)-u0(i,j,1))*dxi)**2 + &
              ((v0(i  ,j+1,1)-v0(i,j,1))*dyi)**2 + &
              ((w0(i  ,j  ,2)-w0(i,j,1))*dzfi(1))**2 )

          horv = max(sqrt((u0(i,j,1)+cu)**2 + (v0(i,j,1)+cv)**2), 0.01_field_r)
          uwflux = -ustar(i,j)*ustar(i,j) * ((u0(i,j,1)+cu)/horv)
          local_dudz = -uwflux / ekm(i,j,1)
          tdef2_xz = (0.25_field_r*(w0(i+1,j,2)-w0(i-1,j,2))*dxi + local_dudz)**2

          tdef2_xy = 0.25_field_r * ( &
              ((u0(i  ,j+1,1)-u0(i  ,j  ,1))*dyi + (v0(i  ,j+1,1)-v0(i-1,j+1,1))*dxi)**2 + &
              ((u0(i  ,j  ,1)-u0(i  ,j-1,1))*dyi + (v0(i  ,j  ,1)-v0(i-1,j  ,1))*dxi)**2 + &
              ((u0(i+1,j  ,1)-u0(i+1,j-1,1))*dyi + (v0(i+1,j  ,1)-v0(i  ,j  ,1))*dxi)**2 + &
              ((u0(i+1,j+1,1)-u0(i+1,j  ,1))*dyi + (v0(i+1,j+1,1)-v0(i  ,j+1,1))*dxi)**2 )

          vwflux = -ustar(i,j)*ustar(i,j) * ((v0(i,j,1)+cv)/horv)
          local_dvdz = -vwflux / ekm(i,j,1)
          tdef2_yz = (0.25_field_r*(w0(i,j+1,2)-w0(i,j-1,2))*dyi + local_dvdz)**2

          tdef2_ptr(i,j) = tdef2_uvw + tdef2_xz + tdef2_xy + tdef2_yz
          tdef2_uvw_ptr(i,j) = tdef2_uvw
          tdef2_xz_ptr(i,j) = tdef2_xz
          tdef2_xy_ptr(i,j) = tdef2_xy
          tdef2_yz_ptr(i,j) = tdef2_yz
        end do
      end do

      sbshr_ptr(:,:) = sbshr(2:i1,2:j1,1) * rhobf(1)
      sbbuo_ptr(:,:) = sbbuo(2:i1,2:j1,1) * rhobf(1)
      sbdiss_ptr(:,:) = sbdiss(2:i1,2:j1,1) * rhobf(1)

    end if


  end subroutine wrtsurf

  !> Build tile variable names stripping null separators out.
  !> some LSM input has null terminators, which messes up a simple name//suffix approach for netCDF.
  subroutine make_tile_var_name(raw_short_name, suffix, out_name)
    character(len=*), intent(in) :: raw_short_name
    character(len=*), intent(in) :: suffix
    character(len=*), intent(out) :: out_name

    character(len=64) :: base_name
    character(len=64) :: routine = 'make_tile_var_name'
    integer :: nul_pos

    base_name = ' '
    ! is the string null terminated? nul_pos will be > 0
    nul_pos = index(raw_short_name, achar(0))

    if (nul_pos > 0) then
      if (nul_pos > 1) then
        base_name = trim(raw_short_name(:nul_pos-1))
      else
        call finish(routine, "Invalid raw_short_name!")
      end if
    else
      base_name = trim(raw_short_name)
    end if

    out_name = trim(base_name)//suffix
  end subroutine make_tile_var_name

end module modlsmcrosssection

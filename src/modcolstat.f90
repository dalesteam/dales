!> Point-column statistics output.
module modcolstat

  use fortran_support,   only: nnml_output
  use modglobal,         only: ifnamopt, fname_options, checknamelisterror, &
                               kmax,k1, itot, jtot, &
                               dtav_glob, timeav_glob, &
                               cp, rlv, rd, rv, dzf, dzh, dzhi, dxi, dyi, cu, cv, eps1, nsv, tdn, tup, output_prefix, &
                               xt_local, yt_local, &
                               global_to_local_coordinate, coordinate_axis_x, coordinate_axis_y, coordinate_index_interior
  use modstat_nc,        only: get_grid_dimension_codes
  use modfields,         only: um, vm, u0, v0, w0, thl0, thl0h, qt0, qt0h, ql0, ql0h, &
                               e12m, e120, exnf, exnh, presf, presh, rhof, rhobf, rhobh, tmp0, sv0, svm, svp, thlpcar
  use modsubgriddata,    only: ekm, ekh, sbshr, sbbuo, sbdiss, csz
  use modsurfdata,       only: thlflux, qtflux, ustar, thls, qts, svflux
  use modraddata,        only: lwd, lwu, swd, swu, lwdca, lwuca, swdca, swuca, thlprad
  use modthermodynamics, only: qsat_tab, thv0
  use modtracers,        only: tracer_prop, get_tracer_index
  use modmicrodata,      only: imicro, imicro_sice, imicro_sice2
  use modsimpleice_data, only: tuprsg, tdnrsg
  use modmpi,            only: myid, comm3d, mpierr, d_mpi_bcast, &
                               nprocs, D_MPI_ALLREDUCE, mpi_sum
  use modlogging,        only: finish
  use modnetcdf_file_t,  only: multi_profile_file_t
  use modprecision,      only: field_r
  use modstat_nc_files,  only: add_output_file, is_sampling_timestep, is_writing_timestep

  implicit none

  private

  character(len=*), parameter :: modname = 'modcolstat'
  integer, parameter :: max_points = 999 !< Max number of column statistics points.

  public :: initcolstat
  public :: colstat
  public :: exitcolstat

  logical :: lcolstat = .false.
  real :: dtav, timeav
  integer :: nsamples = 1
  integer :: samples_col = 0
  logical :: l_sbtke_beg_set = .false.
  real(field_r), allocatable :: sbtke_beg_col(:,:), sbtke_last_col(:,:)
  integer :: npoints = 0
  integer :: x_idx(max_points) = 0
  integer :: y_idx(max_points) = 0

  type(multi_profile_file_t) :: ofile
  integer :: ofile_id
  integer, allocatable :: i_local(:), j_local(:), global_index(:)
  real(field_r), allocatable :: locx(:), locy(:)

contains

  subroutine initcolstat

    integer :: ierr, ip, nlocal, n, il, rank_offset
    integer, allocatable :: nlocal_send(:), nlocal_all_arr(:)
    integer :: x_idx_local, y_idx_local, x_class, y_class
    character(len=4) :: u_dims, v_dims, w_dims, scalar_dims
    real(field_r), allocatable :: locx_all(:), locy_all(:)

    character(len=*), parameter :: routine = modname//'/initcolstat'

    namelist /NAMCOLSTAT/ lcolstat, dtav, timeav, npoints, x_idx, y_idx

    dtav = dtav_glob
    timeav = timeav_glob
    x_idx = 0
    y_idx = 0
    npoints = 0

    if (myid == 0) then
      open(ifnamopt, file=fname_options, status='old', iostat=ierr)
      read(ifnamopt, NAMCOLSTAT, iostat=ierr)
      call checknamelisterror(ierr, ifnamopt, 'NAMCOLSTAT')
      write(nnml_output, NAMCOLSTAT)
      close(ifnamopt)
    end if

    call d_mpi_bcast(lcolstat, 1, 0, comm3d, mpierr)
    call d_mpi_bcast(dtav, 1, 0, comm3d, mpierr)
    call d_mpi_bcast(timeav, 1, 0, comm3d, mpierr)
    call d_mpi_bcast(npoints,  1, 0, comm3d, mpierr)
    call d_mpi_bcast(x_idx, max_points, 0, comm3d, mpierr)
    call d_mpi_bcast(y_idx, max_points, 0, comm3d, mpierr)

    if (.not. lcolstat) return

    call get_grid_dimension_codes(u_dims, v_dims, w_dims, scalar_dims)

    if (dtav <= 0.0) then
      call finish(routine, 'NAMCOLSTAT: dtav must be > 0 when lcolstat is true')
    end if
    nsamples = nint(timeav / dtav)
    if (nsamples < 1) then
      call finish(routine, 'NAMCOLSTAT: timeav must be >= dtav when lcolstat is true')
    end if
    if (abs(timeav / dtav - real(nsamples)) > 1e-4) then
      call finish(routine, 'NAMCOLSTAT: timeav must be an integer multiple of dtav when lcolstat is true')
    end if
    if (npoints < 1 .or. npoints > max_points) then
      call finish(routine, 'NAMCOLSTAT: npoints must be between 1 and ', max_points)
    end if

    do ip = 1, npoints
      if (x_idx(ip) < 1 .or. x_idx(ip) > itot) then
        call finish(routine, 'NAMCOLSTAT: x_idx out of range at entry ', ip)
      end if
      if (y_idx(ip) < 1 .or. y_idx(ip) > jtot) then
        call finish(routine, 'NAMCOLSTAT: y_idx out of range at entry ', ip)
      end if
    end do

    nlocal = 0
    do ip = 1, npoints
      x_idx_local = global_to_local_coordinate(x_idx(ip), coordinate_axis_x, x_class)
      y_idx_local = global_to_local_coordinate(y_idx(ip), coordinate_axis_y, y_class)
      if (x_class == coordinate_index_interior .and. y_class == coordinate_index_interior) then
        nlocal = nlocal + 1
      end if
    end do

    allocate(i_local(nlocal), j_local(nlocal), global_index(nlocal))
    allocate(locx(nlocal), locy(nlocal))
    allocate(locx_all(npoints), locy_all(npoints))

    ! here we determine the global index of each local point, and the local x,y coordinates of each point
    nlocal = 0
    do ip = 1, npoints
      x_idx_local = global_to_local_coordinate(x_idx(ip), coordinate_axis_x, x_class)
      y_idx_local = global_to_local_coordinate(y_idx(ip), coordinate_axis_y, y_class)
      if (x_class == coordinate_index_interior .and. y_class == coordinate_index_interior) then
        nlocal = nlocal + 1
        i_local(nlocal) = x_idx_local
        j_local(nlocal) = y_idx_local
        global_index(nlocal) = ip
        locx(nlocal) = xt_local(x_idx_local)
        locy(nlocal) = yt_local(y_idx_local)
      end if
    end do

    ! we want to write each measurement into a contiguous slice in a collective array in the output file.
    ! to do this, we need to know the offset of each rank's local points in the global array.
    ! we create an array of length nprocs. then in index myid we store the number of local points.
    ! myid starts at 0, so we add 1 for proper indicing
    allocate(nlocal_send(nprocs), nlocal_all_arr(nprocs))
    nlocal_send = 0
    nlocal_send(myid + 1) = nlocal

    ! then we do an allreduce sum to get the total number of points on each rank.
    call D_MPI_ALLREDUCE(nlocal_send, nlocal_all_arr, nprocs, MPI_SUM, comm3d, mpierr)
    ! we sum the array up to myid-1 to get the offset for this rank UP UNTIL THIS ID.
    ! that way, we have counted all measurement points before our own in the global array
    rank_offset = sum(nlocal_all_arr(1:myid))
    deallocate(nlocal_send, nlocal_all_arr)

    ! we construct the contiguous slice of points in the global array
    global_index = [(rank_offset + il, il = 1, nlocal)]

    ! set all global x,y coordinates to 0
    locx_all = 0.0_field_r
    locy_all = 0.0_field_r
    ! hopefully, at this point all ranks are properly separated
    do il = 1, nlocal
      locx_all(rank_offset + il) = locx(il)
      locy_all(rank_offset + il) = locy(il)
    end do
    ! when we sum, and we're properly separated, each PE will be left with the correct coordinate array
    call D_MPI_ALLREDUCE(locx_all, npoints, MPI_SUM, comm3d, mpierr)
    call D_MPI_ALLREDUCE(locy_all, npoints, MPI_SUM, comm3d, mpierr)

    ofile = multi_profile_file_t(trim(output_prefix)//'colstat', npoints, nz=kmax, lgpu=.false., &
                                locx=locx_all, locy=locy_all, profile_ids=global_index)
    call add_output_file(ofile, dtav, ofile_id, dt_write=timeav)

    call ofile%add_var('rhof','Full level slab averaged density','kg/m^3','izt',scalar_dims)
    call ofile%add_var('rhobf','Full level base-state density','kg/m^3','izt',scalar_dims)
    call ofile%add_var('rhobh','Half level base-state density','kg/m^3','izmt',w_dims)
    call ofile%add_var('presh','Pressure at cell center','Pa','izt',scalar_dims)
    call ofile%add_var('u','West-East velocity','m/s','izt',u_dims)
    call ofile%add_var('v','South-North velocity','m/s','izt',v_dims)
    call ofile%add_var('w','Vertical velocity','m/s','izmt',w_dims)
    call ofile%add_var('thl','Liquid water potential temperature','K','izt',scalar_dims)
    call ofile%add_var('thv','Virtual potential temperature','K','izt',scalar_dims)
    call ofile%add_var('qt','Total water specific humidity','kg/kg','izt',scalar_dims)
    call ofile%add_var('ql','Liquid water specific humidity','kg/kg','izt',scalar_dims)
    call ofile%add_var('wthls','SFS-Theta_l flux','Km/s','izmt',w_dims)
    call ofile%add_var('wthvs','SFS-buoyancy flux','Km/s','izmt',w_dims)
    call ofile%add_var('wqts','SFS-moisture flux','kg/kg m/s','izmt',w_dims)
    call ofile%add_var('wqls','SFS-liquid water flux','kg/kg m/s','izmt',w_dims)
    call ofile%add_var('uws','SFS-momentum flux (uw)','m^2/s^2','izmt',w_dims)
    call ofile%add_var('vws','SFS-momentum flux (vw)','m^2/s^2','izmt',w_dims)
    call ofile%add_var('w2s','SFS-TKE','m^2/s^2','izmt',w_dims)
    call ofile%add_var('cs','Smagorinsky constant','-','izt',scalar_dims)
    call ofile%add_var('cfrac','Cloud fraction','-','izt',scalar_dims)
    call ofile%add_var('hur','Relative humidity','%','izt',scalar_dims)
    call ofile%add_var('hus','Specific humidity','kg/kg','izt',scalar_dims)
    call ofile%add_var('ta', 'Temperature','K','izt',scalar_dims)
    call ofile%add_var('clw', 'Specific cloud liquid water content','kg/kg','izt',scalar_dims)
    call ofile%add_var('cli', 'Specific cloud ice content','kg/kg','izt',scalar_dims)
    call ofile%add_var('plw', 'Specific precipitation liquid water content','kg/kg','izt',scalar_dims)
    call ofile%add_var('pli', 'Specific precipitation ice content','kg/kg','izt',scalar_dims)
    do n = 1, nsv
      call ofile%add_var(trim(tracer_prop(n)%tracname), trim(tracer_prop(n)%traclong), trim(tracer_prop(n)%unit),'izt',scalar_dims)
      call ofile%add_var(trim(tracer_prop(n)%tracname)//'p', trim(tracer_prop(n)%traclong)//' tendency',trim(tracer_prop(n)%unit)//'/s)','izt',scalar_dims)
      call ofile%add_var('w'//trim(tracer_prop(n)%tracname)//'s','SFS '//trim(tracer_prop(n)%traclong)//' flux',trim(tracer_prop(n)%unit)//' m/s','izmt',w_dims)
    end do
    ! modbudget variables
    call ofile%add_var('sbtke','Subgrid TKE','kg/ms^2','izt',scalar_dims)
    call ofile%add_var('sbshr','Subgrid Shear','kg/m^2s^2','izt',scalar_dims)
    call ofile%add_var('sbbuo','Subgrid Buoyancy','kg/m^2s^2','izt',scalar_dims)
    call ofile%add_var('sbdiss','Subgrid Dissipation','kg/m^2s^2','izt',scalar_dims)
    call ofile%add_var('sbstor','Subgrid Storage','kg/m^2s^2','izt',scalar_dims)
    call ofile%add_var('sbbudg','Subgrid Budget = sum of contributions excl storage','kg/m^2s^2','izt',scalar_dims)
    call ofile%add_var('sbresid','Subgrid Residual = budget - storage','kg/m^2s^2','izt',scalar_dims)
    call ofile%add_var('ekm','Turbulent exchange coefficient momentum','m^2/s','izt',scalar_dims)
    call ofile%add_var('khkm','Kh / Km, in post-processing used to determine filter-grid ratio','-','izt',scalar_dims)
    ! modradstat variables
    call ofile%add_var('thltend','Total radiative tendency','K/s','izt',scalar_dims)
    call ofile%add_var('thllwtend','Long wave radiative tendency','K/s','izt',scalar_dims)
    call ofile%add_var('thlswtend','Short wave radiative tendency','K/s','izt',scalar_dims)
    call ofile%add_var('thlradls','Prescribed large scale radiative tendency','K/s','izt',scalar_dims)
    call ofile%add_var('lwu','Long wave upward radiative flux','W/m^2','izmt',w_dims)
    call ofile%add_var('lwd','Long wave downward radiative flux','W/m^2','izmt',w_dims)
    call ofile%add_var('swu','Short wave upward radiative flux','W/m^2','izmt',w_dims)
    call ofile%add_var('swd','Short wave downward radiative flux','W/m^2','izmt',w_dims)
    call ofile%add_var('lwuca','Long wave clear air upward radiative flux','W/m^2','izmt',w_dims)
    call ofile%add_var('lwdca','Long wave clear air downward radiative flux','W/m^2','izmt',w_dims)
    call ofile%add_var('swuca','Short wave clear air upward radiative flux','W/m^2','izmt',w_dims)
    call ofile%add_var('swdca','Short wave clear air downward radiative flux','W/m^2','izmt',w_dims)
    call ofile%add_var('thllwtendca','Long wave clear air radiative tendency','K/s','izt',scalar_dims)
    call ofile%add_var('thlswtendca','Short wave clear air radiative tendency','K/s','izt',scalar_dims)

    deallocate(locx_all, locy_all)

    allocate(sbtke_beg_col(kmax, nlocal), sbtke_last_col(kmax,nlocal))
    samples_col = 0

  end subroutine initcolstat

  subroutine colstat

    integer :: col_idx, i, j, k, n, iqr
    real(field_r) :: ekhalf !< K_m at half level
    real(field_r) :: euhalf !< K_m at half level, u cell edge
    real(field_r) :: evhalf !< K_m at half level, v cell edge
    real(field_r) :: wthls  !< w theta_l subgrid flux
    real(field_r) :: wqts  !< w q_t subgrid flux
    real(field_r) :: wqls  !< w q_l subgrid flux
    real(field_r) :: wthvs  !< w theta_v subgrid flux
    real(field_r) :: uws  !< w u subgrid flux
    real(field_r) :: vws  !< w v subgrid flux
    real(field_r) :: upcu !< u with galilean transformation applied (m/s)
    real(field_r) :: vpcv !< v with galilean transformation applied (m/s)
    real(field_r) :: sbtke_inst !< subgrid turbulent kinetic energy instantaneous value
    real(field_r) :: qs0h !< half level vapor specific humidity
    real(field_r) :: t0h, den, cthl, cqt, a_dry, b_dry, a_moist, b_moist, c1, c2, tsurf, qsat
    real(field_r) :: wsvs
    real(field_r) :: scale_rn, ilratio

    ! genstat variables
    real(field_r), pointer :: rhof_col(:), rhobf_col(:), rhobh_col(:), presh_col(:)
    real(field_r), pointer :: u_col(:), v_col(:), w_col(:), thl_col(:), thv_col(:), qt_col(:), ql_col(:)
    real(field_r), pointer :: wthls_col(:), wthvs_col(:), wqts_col(:), wqls_col(:), uws_col(:), vws_col(:), w2s_col(:)
    real(field_r), pointer :: cs_col(:), cfrac_col(:), hur_col(:), hus_col(:), ta_col(:)
    real(field_r), pointer :: clw_col(:), cli_col(:), plw_col(:), pli_col(:)

    real(field_r), pointer :: sv_col(:), svp_col(:), wsvs_col(:)
    ! modbudget variables
    real(field_r), pointer :: sbtke_col(:), sbshr_col(:), sbbuo_col(:), sbdiss_col(:)
    real(field_r), pointer :: sbstor_col(:), sbbudg_col(:), sbresid_col(:), ekm_col(:), khkm_col(:)
    ! radstat variables
    real(field_r), pointer :: thltend_col(:), thllwtend_col(:), thlswtend_col(:), thlradls_col(:)
    real(field_r), pointer :: lwu_col(:), lwd_col(:), swu_col(:), swd_col(:)
    real(field_r), pointer :: lwuca_col(:), lwdca_col(:), swuca_col(:), swdca_col(:)
    real(field_r), pointer :: thllwtendca_col(:), thlswtendca_col(:)

    if (.not. lcolstat) return
    if (.not. allocated(i_local)) return

    if (.not. is_sampling_timestep(ofile_id)) return
    samples_col = samples_col + 1
    ! ----------------------------------------------------------------
    ! Accumulation pass — every dtav, add instantaneous column values
    ! ----------------------------------------------------------------
    do col_idx = 1, size(i_local)

      i = i_local(col_idx)
      j = j_local(col_idx)
      call get_pointers(col_idx)


      do k = 1, kmax
        u_col(k)     = u_col(k)    + u0(i,j,k)
        v_col(k)     = v_col(k)    + v0(i,j,k)
        w_col(k)     = w_col(k)    + w0(i,j,k)
        thl_col(k)   = thl_col(k)  + thl0(i,j,k)
        qt_col(k)    = qt_col(k)   + qt0(i,j,k)
        ql_col(k)    = ql_col(k)   + ql0(i,j,k)
        ta_col(k)    = ta_col(k)   + tmp0(i,j,k)
        thv_col(k)   = thv_col(k)  + thv0(i,j,k)

        presh_col(k)  = presh_col(k)  + presh(k)
        rhof_col(k)   = rhof_col(k)   + rhof(k)
        rhobf_col(k)  = rhobf_col(k)  + rhobf(k)
        rhobh_col(k)  = rhobh_col(k)  + rhobh(k)

        w2s_col(k)   = w2s_col(k)   + e12m(i,j,k)**2

        if (k == 1) then
          wthls = thlflux(i,j)
          wqts  = qtflux(i,j)
          wqls  = 0.0_field_r

          ! qls is 0 as in modgenstat
          tsurf = thls * exnh(1)
          qsat  = qts

          a_dry   = 1.0_field_r + (rv/rd - 1.0_field_r) * qts
          b_dry   = rv/rd - 1.0_field_r

          a_moist = (1.0_field_r - qts + rv/rd * qsat * (1.0_field_r + rlv / (rv * tsurf))) / &
                    (1.0_field_r + rlv / (rv * tsurf) * rlv / (cp * tsurf) * qsat)
          b_moist = a_moist * rlv / (tsurf * cp) - 1.0_field_r

          c1 = a_dry
          c2 = b_dry

          wthvs = c1 * thlflux(i,j) + c2 * thls * qtflux(i,j)

          upcu = um(i,j,1) + cu
          upcu = sign(1.0_field_r, upcu) * max(abs(upcu), eps1)
          uws = - (0.5_field_r * (ustar(i,j) + ustar(i-1,j)))**2 * upcu / &
                    sqrt(upcu**2 + ((vm(i,j,1) + vm(i-1,j,1) + vm(i,j+1,1) + vm(i-1,j+1,1)) / 4.0_field_r + cv)**2)

          vpcv = vm(i,j,1) + cv
          vpcv = sign(1.0_field_r, vpcv) * max(abs(vpcv), eps1)
          vws = - (0.5_field_r * (ustar(i,j) + ustar(i,j-1)))**2 * vpcv / &
                    sqrt(vpcv**2 + ((um(i,j,1) + um(i+1,j,1) + um(i,j-1,1) + um(i+1,j-1,1)) / 4.0_field_r + cu)**2)
        else
          !-----------------------------------------------------------
          ! Calculate prefactors for subgrid wthv and wql fluxes
          ! at half levels
          !-----------------------------------------------------------
          qs0h = qt0h(i,j,k) - ql0h(i,j,k)
          t0h  = exnh(k) * thl0h(i,j,k) + (rlv/cp) * ql0h(i,j,k)

          den  = 1.0_field_r + (rlv**2) * qs0h / (rv * cp * (t0h**2))
          cthl = (exnh(k) * cp / rlv) * ((1.0_field_r - den) / den)
          cqt  = 1.0_field_r / den

          a_dry   = 1.0_field_r + (rv/rd - 1.0_field_r) * qt0h(i,j,k)
          b_dry   = rv/rd - 1.0_field_r
          a_moist = (1.0_field_r - qt0h(i,j,k) + rv/rd * qs0h * (1.0_field_r + rd/rv * rlv / (rd * t0h))) / den
          b_moist = a_moist * rlv / (t0h * cp) - 1.0_field_r

          c1 = merge(a_moist, a_dry, ql0h(i,j,k) > 0.0_field_r)
          c2 = merge(b_moist, b_dry, ql0h(i,j,k) > 0.0_field_r)

          !-----------------------------------------------------------
          ! Calculate subgrid fluxes at half levels
          !-----------------------------------------------------------
          ekhalf = (ekh(i,j,k)*dzf(k-1)+ekh(i,j,k-1)*dzf(k))/(2*dzh(k))
          euhalf = ( dzf(k-1) * ( ekm(i,j,k  ) + ekm(i-1,j,k  ) )  + &
                     dzf(k  ) * ( ekm(i,j,k-1) + ekm(i-1,j,k-1) ) ) * &
                      ( 0.25 * dzhi(k) )
          evhalf = ( dzf(k-1) * ( ekm(i,j,k  ) + ekm(i,j-1,k  ) )  + &
                     dzf(k  ) * ( ekm(i,j,k-1) + ekm(i,j-1,k-1) ) ) * &
                      ( 0.25 * dzhi(k) )

          wthls = -ekhalf * (thl0(i,j,k) - thl0(i,j,k-1)) * dzhi(k)

          wqts  = -ekhalf * (qt0(i,j,k) - qt0(i,j,k-1)) * dzhi(k)

          wqls  = 0.0_field_r
          if (ql0h(i,j,k) > 0.0_field_r) wqls = cthl * wthls + cqt * wqts

          wthvs = c1 * wthls + c2 * thl0h(i,j,k) * wqts
          uws = -euhalf &
                    *((u0(i,j,k)-u0(i,j,k-1))/dzh(k)+(w0(i,j,k)-w0(i-1,j,k))*dxi)
          vws = -evhalf &
                    *((v0(i,j,k)-v0(i,j,k-1))/dzh(k)+(w0(i,j,k)-w0(i,j-1,k))*dyi)
        end if

        wthls_col(k) = wthls_col(k) + wthls
        wthvs_col(k) = wthvs_col(k) + wthvs
        wqts_col(k)  = wqts_col(k)  + wqts
        wqls_col(k)  = wqls_col(k)  + wqls
        uws_col(k)   = uws_col(k)   + uws
        vws_col(k)   = vws_col(k)   + vws


        cs_col(k)    = cs_col(k)    + csz(k)
        hus_col(k)   = hus_col(k)   + (qt0(i,j,k) - ql0(i,j,k))
        hur_col(k)   = hur_col(k)   + 100.0_field_r * (qt0(i,j,k) - ql0(i,j,k)) / qsat_tab(tmp0(i,j,k), presf(k))

        ilratio = max(0._field_r,min(1._field_r,(tmp0(i,j,k)-tdn) / (tup-tdn)))
        clw_col(k)   = clw_col(k)   + ql0(i,j,k) * ilratio
        cli_col(k)   = cli_col(k)   + ql0(i,j,k) * (1.0_field_r - ilratio)
        if (ql0(i,j,k) > 0.0_field_r) cfrac_col(k) = cfrac_col(k) + 1.0_field_r

        iqr = get_tracer_index("qr")
        if (iqr > 0) then
          if (imicro == imicro_sice .or. imicro == imicro_sice2) then
              ilratio = max(0._field_r,min(1._field_r,(tmp0(i,j,k)-tdnrsg)/(tuprsg-tdnrsg)))
              plw_col(k) = plw_col(k) + sv0(i,j,k,iqr) * ilratio
              pli_col(k) = pli_col(k) + sv0(i,j,k,iqr) * (1-ilratio)
          else
            plw_col(k) = plw_col(k) + sv0(i,j,k,iqr)
          end if
        end if

        do n = 1, nsv
          call get_sv_pointer(n)
          sv_col(k)   = sv_col(k)   + svm(i,j,k,n)
          svp_col(k)  = svp_col(k)  + svp(i,j,k,n)
          if (k == 1) then
            wsvs = svflux(i,j,n)
          else
            ekhalf   = (ekh(i,j,k)*dzf(k-1) + ekh(i,j,k-1)*dzf(k)) / (2.0_field_r * dzh(k))
            wsvs = -ekhalf * (sv0(i,j,k,n) - sv0(i,j,k-1,n)) / dzh(k)
          end if
          wsvs_col(k) = wsvs_col(k) + wsvs
        end do

        sbtke_inst = e120(i,j,k)**2 * rhobf(k)
        sbtke_col(k)  = sbtke_col(k) + sbtke_inst
        if (.not. l_sbtke_beg_set) sbtke_beg_col(k,col_idx) = sbtke_inst
        sbtke_last_col(k,col_idx) = sbtke_inst
        ekm_col(k)    = ekm_col(k)    + ekm(i,j,k)
        if (ekm(i,j,k) > eps1) then
          khkm_col(k) = khkm_col(k) + ekh(i,j,k) / ekm(i,j,k)
        end if



        thltend_col(k) = thltend_col(k) + thlprad(i,j,k)

        !absolute values to handle different sign conventions in radiation code
        thllwtend_col(k) = thllwtend_col(k) + &
            (abs(lwd(i,j,k+1)) - abs(lwu(i,j,k+1)) - abs(lwd(i,j,k)) + abs(lwu(i,j,k))) / &
            (rhof(k)*exnf(k)*cp*dzf(k))
        thlswtend_col(k) = thlswtend_col(k) + &
            (abs(swd(i,j,k+1)) - abs(swu(i,j,k+1)) - abs(swd(i,j,k)) + abs(swu(i,j,k))) / &
            (rhof(k)*exnf(k)*cp*dzf(k))

        thlradls_col(k) = thlradls_col(k) + thlpcar(k)

        lwu_col(k)  = lwu_col(k)  + abs(lwu(i,j,k))
        lwd_col(k)  = lwd_col(k)  + abs(lwd(i,j,k))
        swu_col(k)  = swu_col(k)  + abs(swu(i,j,k))
        swd_col(k)  = swd_col(k)  + abs(swd(i,j,k))

        ! assume clear-sky fluxes are already calculated in modradstat and available as lwuca/lwdca/swuca/swdca; if not, these will just accumulate zeros and not contribute to the final averages
        lwuca_col(k) = lwuca_col(k) + abs(lwuca(i,j,k))
        lwdca_col(k) = lwdca_col(k) + abs(lwdca(i,j,k))
        swuca_col(k) = swuca_col(k) + abs(swuca(i,j,k))
        swdca_col(k) = swdca_col(k) + abs(swdca(i,j,k))

        thllwtendca_col(k) = thllwtendca_col(k) + &
            (-lwdca(i,j,k+1) - lwuca(i,j,k+1) + lwdca(i,j,k) + lwuca(i,j,k)) / &
            (rhof(k)*exnf(k)*cp*dzf(k))
        thlswtendca_col(k) = thlswtendca_col(k) + &
            (-swdca(i,j,k+1) - swuca(i,j,k+1) + swdca(i,j,k) + swuca(i,j,k)) / &
            (rhof(k)*exnf(k)*cp*dzf(k))

      end do

      k = 1
      !sbshr, sbbuo, sbdiss are only defined at k=1 (surface layer)
      !These are multiplied by rhobf during accumulation per modbudget convention
      sbshr_col(k)  = sbshr_col(k)  + sbshr(i,j,k) * rhobf(k)
      sbbuo_col(k)  = sbbuo_col(k)  + sbbuo(i,j,k) * rhobf(k)
      sbdiss_col(k) = sbdiss_col(k) + sbdiss(i,j,k) * rhobf(k)
      ! sbbudg is computed from components: sum of shear, buoyancy, dissipation
      ! Will be calculated during output normalization from accumulated sbshr+sbbuo+sbdiss

    end do  ! accumulation loop

    if (.not. l_sbtke_beg_set) l_sbtke_beg_set = .true.

    ! ----------------------------------------------------------------
    ! Write pass — every timeav: average, fill file buffers, and zero
    ! ----------------------------------------------------------------
    if (is_writing_timestep(ofile_id)) then
      scale_rn = 1.0_field_r / real(samples_col, kind=field_r)

      do col_idx = 1, size(i_local)

        call get_pointers(col_idx)

        rhof_col(:)   = rhof_col(:)   * scale_rn
        rhobf_col(:)  = rhobf_col(:)  * scale_rn
        rhobh_col(:)  = rhobh_col(:)  * scale_rn
        presh_col(:)  = presh_col(:)  * scale_rn
        u_col(:)      = u_col(:)      * scale_rn
        v_col(:)      = v_col(:)      * scale_rn
        w_col(:)      = w_col(:)      * scale_rn
        thl_col(:)    = thl_col(:)    * scale_rn
        thv_col(:)    = thv_col(:)    * scale_rn
        qt_col(:)     = qt_col(:)     * scale_rn
        ql_col(:)     = ql_col(:)     * scale_rn
        wthls_col(:)  = wthls_col(:)  * scale_rn
        wthvs_col(:)  = wthvs_col(:)  * scale_rn
        wqts_col(:)   = wqts_col(:)   * scale_rn
        wqls_col(:)   = wqls_col(:)   * scale_rn
        uws_col(:)    = uws_col(:)    * scale_rn
        vws_col(:)    = vws_col(:)    * scale_rn
        w2s_col(:)    = w2s_col(:)    * scale_rn
        cs_col(:)     = cs_col(:)     * scale_rn
        cfrac_col(:)  = cfrac_col(:)  * scale_rn
        hur_col(:)    = hur_col(:)    * scale_rn
        hus_col(:)    = hus_col(:)    * scale_rn
        ta_col(:)     = ta_col(:)     * scale_rn
        clw_col(:)    = clw_col(:)    * scale_rn
        cli_col(:)    = cli_col(:)    * scale_rn
        plw_col(:)    = plw_col(:)    * scale_rn
        pli_col(:)    = pli_col(:)    * scale_rn
        sbtke_col(:)  = sbtke_col(:)  * scale_rn
        sbshr_col(:)  = sbshr_col(:)  * scale_rn
        sbbuo_col(:)  = sbbuo_col(:)  * scale_rn
        sbdiss_col(:) = sbdiss_col(:) * scale_rn
        ! sbbudg = sum of shear + buoyancy + dissipation (per modbudget convention)
        sbbudg_col(:) = sbshr_col(:) + sbbuo_col(:) + sbdiss_col(:)
        sbstor_col(:)  = (sbtke_last_col(:,col_idx) - sbtke_beg_col(:,col_idx)) / max(timeav, eps1)
        sbresid_col(:) = sbbudg_col(:) - sbstor_col(:)
        ekm_col(:)    = ekm_col(:)    * scale_rn
        khkm_col(:)   = khkm_col(:)   * scale_rn
        thltend_col(:)    = thltend_col(:)    * scale_rn
        thllwtend_col(:)  = thllwtend_col(:)  * scale_rn
        thlswtend_col(:)  = thlswtend_col(:)  * scale_rn
        thlradls_col(:)   = thlradls_col(:)   * scale_rn
        lwu_col(:)    = lwu_col(:)    * scale_rn
        lwd_col(:)    = lwd_col(:)    * scale_rn
        swu_col(:)    = swu_col(:)    * scale_rn
        swd_col(:)    = swd_col(:)    * scale_rn
        lwuca_col(:)      = lwuca_col(:)      * scale_rn
        lwdca_col(:)      = lwdca_col(:)      * scale_rn
        swuca_col(:)      = swuca_col(:)      * scale_rn
        swdca_col(:)      = swdca_col(:)      * scale_rn
        thllwtendca_col(:) = thllwtendca_col(:) * scale_rn
        thlswtendca_col(:) = thlswtendca_col(:) * scale_rn
        if (nsv > 0) then
          do n = 1, nsv
            call get_sv_pointer(n)
            ! get pointers here
            sv_col(:)   = sv_col(:)   * scale_rn
            svp_col(:)  = svp_col(:)  * scale_rn
            wsvs_col(:) = wsvs_col(:) * scale_rn
          end do
        end if
      end do
      samples_col = 0
    end if

    ! zeroing of buffer accumulators is done in modnetcdf_file_t

    contains

    subroutine get_pointers(col_idx)
      integer, intent(in) :: col_idx
      call ofile%get_pointer('rhof', global_index(col_idx), rhof_col)
      call ofile%get_pointer('rhobf', global_index(col_idx), rhobf_col)
      call ofile%get_pointer('rhobh', global_index(col_idx), rhobh_col)
      call ofile%get_pointer('presh', global_index(col_idx), presh_col)
      call ofile%get_pointer('u', global_index(col_idx), u_col)
      call ofile%get_pointer('v', global_index(col_idx), v_col)
      call ofile%get_pointer('w', global_index(col_idx), w_col)
      call ofile%get_pointer('thl', global_index(col_idx), thl_col)
      call ofile%get_pointer('thv', global_index(col_idx), thv_col)
      call ofile%get_pointer('qt', global_index(col_idx), qt_col)
      call ofile%get_pointer('ql', global_index(col_idx), ql_col)
      call ofile%get_pointer('wthls', global_index(col_idx), wthls_col)
      call ofile%get_pointer('wthvs', global_index(col_idx), wthvs_col)
      call ofile%get_pointer('wqts', global_index(col_idx), wqts_col)
      call ofile%get_pointer('wqls', global_index(col_idx), wqls_col)
      call ofile%get_pointer('uws', global_index(col_idx), uws_col)
      call ofile%get_pointer('vws', global_index(col_idx), vws_col)
      call ofile%get_pointer('w2s', global_index(col_idx), w2s_col)
      call ofile%get_pointer('cs', global_index(col_idx), cs_col)
      call ofile%get_pointer('cfrac', global_index(col_idx), cfrac_col)
      call ofile%get_pointer('hur', global_index(col_idx), hur_col)
      call ofile%get_pointer('hus', global_index(col_idx), hus_col)
      call ofile%get_pointer('ta', global_index(col_idx), ta_col)
      call ofile%get_pointer('clw', global_index(col_idx), clw_col)
      call ofile%get_pointer('cli', global_index(col_idx), cli_col)
      call ofile%get_pointer('plw', global_index(col_idx), plw_col)
      call ofile%get_pointer('pli', global_index(col_idx), pli_col)

      call ofile%get_pointer('sbtke', global_index(col_idx), sbtke_col)
      call ofile%get_pointer('sbshr', global_index(col_idx), sbshr_col)
      call ofile%get_pointer('sbbuo', global_index(col_idx), sbbuo_col)
      call ofile%get_pointer('sbdiss', global_index(col_idx), sbdiss_col)
      call ofile%get_pointer('sbstor', global_index(col_idx), sbstor_col)
      call ofile%get_pointer('sbbudg', global_index(col_idx), sbbudg_col)
      call ofile%get_pointer('sbresid', global_index(col_idx), sbresid_col)
      call ofile%get_pointer('ekm', global_index(col_idx), ekm_col)
      call ofile%get_pointer('khkm', global_index(col_idx), khkm_col)
      call ofile%get_pointer('thltend', global_index(col_idx), thltend_col)
      call ofile%get_pointer('thllwtend', global_index(col_idx), thllwtend_col)
      call ofile%get_pointer('thlswtend', global_index(col_idx), thlswtend_col)
      call ofile%get_pointer('thlradls', global_index(col_idx), thlradls_col)
      call ofile%get_pointer('lwu', global_index(col_idx), lwu_col)
      call ofile%get_pointer('lwd', global_index(col_idx), lwd_col)
      call ofile%get_pointer('swu', global_index(col_idx), swu_col)
      call ofile%get_pointer('swd', global_index(col_idx), swd_col)
      call ofile%get_pointer('lwuca', global_index(col_idx), lwuca_col)
      call ofile%get_pointer('lwdca', global_index(col_idx), lwdca_col)
      call ofile%get_pointer('swuca', global_index(col_idx), swuca_col)
      call ofile%get_pointer('swdca', global_index(col_idx), swdca_col)
      call ofile%get_pointer('thllwtendca', global_index(col_idx), thllwtendca_col)
      call ofile%get_pointer('thlswtendca', global_index(col_idx), thlswtendca_col)

    end subroutine get_pointers

    subroutine get_sv_pointer(n)
      character(len=64) :: vname
      integer, intent(in) :: n

      vname = trim(tracer_prop(n)%tracname)
      call ofile%get_pointer(vname, global_index(col_idx), sv_col)
      call ofile%get_pointer(trim(vname)//'p', global_index(col_idx), svp_col)
      call ofile%get_pointer('w'//trim(vname)//'s', global_index(col_idx), wsvs_col)

    end subroutine get_sv_pointer
  end subroutine colstat


  subroutine exitcolstat

    if (allocated(i_local)) deallocate(i_local)
    if (allocated(j_local)) deallocate(j_local)
    if (allocated(global_index)) deallocate(global_index)
    if (allocated(locx)) deallocate(locx)
    if (allocated(locy)) deallocate(locy)
    if (allocated(sbtke_beg_col)) deallocate(sbtke_beg_col)
    if (allocated(sbtke_last_col)) deallocate(sbtke_last_col)

  end subroutine exitcolstat

end module modcolstat

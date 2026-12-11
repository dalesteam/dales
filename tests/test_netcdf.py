import numpy as np
import pytest
import xarray as xr

from tests.netcdf_cases import CROSSHEIGHT, CROSSPLANE, CROSSORTHO
from tests.netcdf_fixtures import (
    agscross_outputs, atmospheric_outputs, crosssection_run,
    lcrosssection_add_slice_coordinate, lparallel, lsm_outputs,
    point_outputs, process_grid, selected_points,
)
from tests.netcdf_output import open_dales_output


def test_slurbcross_outputs(crosssection_run):
    tmp_case, _ = crosssection_run
    surface = open_dales_output(str(tmp_case / "slurbcross_urb*.nc"))
    constants = open_dales_output(str(tmp_case / "slurbcross_const_2d*.nc"))
    assert surface["shf_urb"].dims == ("time", "yt", "xt")
    assert set(constants.data_vars) == {
        "z_mo", "z_mo_can", "wall_hor_a_ratio", "uv_abs_can_coef", "z0_urb",
        "theta_can", "svf_wall", "hw_can", "f_bld", "f_bld_frn", "f_win",
        "h_bld", "emiss_urb", "t_indoor", "t_soil",
    }

    for variable in constants.data_vars.values():
        assert variable.dims == ("time", "yt", "xt")
        assert np.isfinite(variable).all().item()

    np.testing.assert_allclose(constants["h_bld"], 5.0)
    np.testing.assert_allclose(constants["f_bld"], 0.5)

    for material in ("roof", "road", "wall", "win"):
        fields = open_dales_output(str(tmp_case / f"slurbcross_{material}.*.nc"))
        properties = open_dales_output(str(tmp_case / f"slurbcross_const_{material}.*.nc"))
        expected = {f"dz_{material}", f"c_{material}"}
        if material == "win":
            expected.add("absorption_win")
        # is dz_material and c_material (and absorption_win for windows) present?
        assert set(properties.data_vars) == expected

        for variable in properties.data_vars.values():
            # are dims correct?
            assert variable.dims == ("time", "yt", "xt", "zts")
            assert variable.sizes["zts"] > 1

            # are all values finite?
            assert np.isfinite(variable).all().item()

        temperature = f"t_{material}" if material in ("roof", "road") else f"t_{material}_a"
        assert fields[temperature].dims == ("time", "yt", "xt", "zts")
        assert fields[temperature].sizes["zts"] > 1
        assert np.isfinite(fields[temperature]).all().item()

        # do the zts coordinates match between fields and properties?
        xr.testing.assert_equal(fields["zts"], properties["zts"])

    # constants should only be written for 1 timestep (in future, shouldn't have time dim...)
    for path in tmp_case.glob("slurbcross_const_*.nc"):
        with xr.open_dataset(path) as dataset:
            assert dataset.sizes["time"] == 1, path


def test_depcrosssection(crosssection_run, lsm_outputs):
    tmp_case, _ = crosssection_run
    deposition = open_dales_output(str(tmp_case / "depcross*.nc"))
    surface = lsm_outputs["surface"]
    flux = deposition["drydep_no2"]

    # check that the flux has correct dimensions, units, and coordinates
    assert flux.dims == ("time", "yt", "xt")
    assert flux.attrs["units"] == "kg / (m2 * s)"
    for coord in ("time", "xt", "yt"):
        xr.testing.assert_equal(deposition[coord], surface[coord])
    # check that the flux has finite values and at least one positive value
    assert np.isfinite(flux).all().item()
    assert (flux > 0).any().item()


@pytest.mark.parametrize("name,var", [("colstat", "thl"), ("virtualmeasurement", "H")])
def test_point_coordinates(
    crosssection_run, atmospheric_outputs, point_outputs, selected_points, name, var
):
    tmp_case, _ = crosssection_run
    output = point_outputs[name][var]
    field = atmospheric_outputs["fielddump"]

    # check that output has right amount of output points
    assert output.sizes["index"] == len(selected_points)
    np.testing.assert_array_equal(output.index, np.arange(1, len(selected_points) + 1))
    assert output.index.attrs["units"] == "1"
    assert output.index.attrs["long_name"]
    for coord in ("xt", "yt"):
        assert coord in output.coords
        assert output[coord].dims == ("index",)
        assert output[coord].attrs["units"] == "m"
    # check that the output coordinates match the selected points
    expected = {
        (field.xt.values[x - 1], field.yt.values[y - 1]) for x, y in selected_points
    }
    assert set(zip(output.xt.values, output.yt.values)) == expected


def test_colstat_matches_fielddump(point_outputs, atmospheric_outputs):
    columns = point_outputs["colstat"]
    field = atmospheric_outputs["fielddump"]
    for var in ("u", "v", "w", "thl", "qt", "ql"):
        # check that the column variable has the correct coordinates and dimensions
        coordinates = set(columns[var].encoding["coordinates"].split())
        assert coordinates == set(field[var].coords)
        xdim = "xm" if "xm" in coordinates else "xt"
        ydim = "ym" if "ym" in coordinates else "yt"
        expected_dims = tuple(
            dim for dim in field[var].dims if dim not in (xdim, ydim)
        ) + ("index",)
        assert columns[var].dims == expected_dims
        # check that the column variable has the correct time coordinate
        xr.testing.assert_equal(columns[var].time, field[var].time)
        for point in range(columns[var].sizes["index"]):
            actual = columns[var].isel(index=point).drop_vars("index")
            x = actual[xdim].item()
            y = actual[ydim].item()
            xi = np.flatnonzero(np.isclose(field[xdim].values, x, rtol=1e-6, atol=1e-5))
            yi = np.flatnonzero(np.isclose(field[ydim].values, y, rtol=1e-6, atol=1e-5))
            assert xi.size == yi.size == 1, (var, point, x, y)
            expected = field[var].isel({xdim: int(xi[0]), ydim: int(yi[0])})
            # check that the column variable matches the expected field values at the selected point
            xr.testing.assert_allclose(actual, expected, rtol=1e-5, atol=1e-6)


def test_virtualmeasurement_matches_surface(point_outputs, lsm_outputs):
    measurements = point_outputs["virtualmeasurement"]
    surface = lsm_outputs["surface"]
    xr.testing.assert_equal(measurements.time, surface.time)
    for point in range(measurements.sizes["index"]):
        x = measurements.xt.isel(index=point).item()
        y = measurements.yt.isel(index=point).item()
        for var in (
            "H",
            "LE",
            "G0",
            "Qnet",
            "ustar",
            "obuk",
            "ra",
            "rsveg",
            "rssoil",
            "cliq",
            "f1",
            "f2_b",
        ):
            actual = measurements[var].isel(index=point).reset_coords(drop=True)
            expected = surface[var].sel(xt=x, yt=y).reset_coords(drop=True)
            # check that virtual measurement matches the surface value at the selected point
            xr.testing.assert_allclose(actual, expected, rtol=1e-5, atol=1e-6)


def test_crosssection_dimensions(crosssection_run, atmospheric_outputs):
    _, lcrosssection_add_slice_coordinate = crosssection_run
    crossxy = atmospheric_outputs["xy"]
    crossxz = atmospheric_outputs["xz"]
    crossyz = atmospheric_outputs["yz"]

    if not lcrosssection_add_slice_coordinate:
        assert crossxy["u"].dims == ("xm", "yt", "time")[::-1]
        assert crossxy["v"].dims == ("xt", "ym", "time")[::-1]
        assert crossxy["w"].dims == ("xt", "yt", "time")[::-1]
        assert crossxy["thl"].dims == ("xt", "yt", "time")[::-1]

        assert crossxz["u"].dims == ("xm", "zt", "time")[::-1]
        assert crossxz["v"].dims == ("xt", "zt", "time")[::-1]
        assert crossxz["w"].dims == ("xt", "zm", "time")[::-1]
        assert crossxz["thl"].dims == ("xt", "zt", "time")[::-1]

        assert crossyz["u"].dims == ("yt", "zt", "time")[::-1]
        assert crossyz["v"].dims == ("ym", "zt", "time")[::-1]
        assert crossyz["w"].dims == ("yt", "zm", "time")[::-1]
        assert crossyz["thl"].dims == ("yt", "zt", "time")[::-1]

        assert "zt" not in crossxy.dims
        assert "zm" not in crossxy.dims
        assert "yt" not in crossxz.dims
        assert "ym" not in crossxz.dims
        assert "xt" not in crossyz.dims
        assert "xm" not in crossyz.dims
    else:
        assert crossxy["u"].dims == ("xm", "yt", "zt", "time")[::-1]
        assert crossxy["v"].dims == ("xt", "ym", "zt", "time")[::-1]
        assert crossxy["w"].dims == ("xt", "yt", "zm", "time")[::-1]
        assert crossxy["thl"].dims == ("xt", "yt", "zt", "time")[::-1]

        assert crossxz["u"].dims == ("xm", "yt", "zt", "time")[::-1]
        assert crossxz["v"].dims == ("xt", "ym", "zt", "time")[::-1]
        assert crossxz["w"].dims == ("xt", "yt", "zm", "time")[::-1]
        assert crossxz["thl"].dims == ("xt", "yt", "zt", "time")[::-1]

        assert crossyz["u"].dims == ("xm", "yt", "zt", "time")[::-1]
        assert crossyz["v"].dims == ("xt", "ym", "zt", "time")[::-1]
        assert crossyz["w"].dims == ("xt", "yt", "zm", "time")[::-1]
        assert crossyz["thl"].dims == ("xt", "yt", "zt", "time")[::-1]

        assert crossxy["zt"].size == 1
        assert crossxz["yt"].size == 1
        assert crossyz["xt"].size == 1


def test_crosssection_coordinates(crosssection_run, atmospheric_outputs):
    _, lcrosssection_add_slice_coordinate = crosssection_run
    crossxy = atmospheric_outputs["xy"]
    crossxz = atmospheric_outputs["xz"]
    crossyz = atmospheric_outputs["yz"]
    fielddump = atmospheric_outputs["fielddump"]

    if lcrosssection_add_slice_coordinate:
        # -1 because fortran indexing has 1 at start, python has 0 at start
        assert crossxy["zt"].item() == fielddump["zt"].isel(zt=CROSSHEIGHT - 1).item()
        assert crossxy["zm"].item() == fielddump["zm"].isel(zm=CROSSHEIGHT - 1).item()
        assert crossxz["yt"].item() == fielddump["yt"].isel(yt=CROSSPLANE - 1).item()
        assert crossxz["ym"].item() == fielddump["ym"].isel(ym=CROSSPLANE - 1).item()
        assert crossyz["xt"].item() == fielddump["xt"].isel(xt=CROSSORTHO - 1).item()
        assert crossyz["xm"].item() == fielddump["xm"].isel(xm=CROSSORTHO - 1).item()


def test_radfield_outputs(crosssection_run):
    tmp_case, add_slice_coordinate = crosssection_run
    radfield = open_dales_output(str(tmp_case / "radfield.*.nc"))
    profiles = open_dales_output(str(tmp_case / "profiles.*.nc"))
    assert "hfls" in radfield.variables
    assert "hfss" in radfield.variables
    assert "rlds" in radfield.variables
    assert "rlus" in radfield.variables

    assert "tabot" in radfield.variables
    assert "uabot" in radfield.variables
    assert "vabot" in radfield.variables

    assert radfield["hfls"].dims == ("xt", "yt", "time")[::-1]
    assert radfield["hfss"].dims == ("xt", "yt", "time")[::-1]
    assert radfield["rlds"].dims == ("xt", "yt", "time")[::-1]
    assert radfield["rlus"].dims == ("xt", "yt", "time")[::-1]
    if add_slice_coordinate:
        assert radfield["tabot"].dims == ("xt", "yt", "zt", "time")[::-1]
        assert radfield["uabot"].dims == ("xm", "yt", "zt", "time")[::-1]
        assert radfield["vabot"].dims == ("xt", "ym", "zt", "time")[::-1]

        assert radfield.zt.item() == profiles.zt.isel(zt=0).item()
    else:
        assert radfield["tabot"].dims == ("xt", "yt", "time")[::-1]
        assert radfield["uabot"].dims == ("xm", "yt", "time")[::-1]
        assert radfield["vabot"].dims == ("xt", "ym", "time")[::-1]


def test_cape_outputs(crosssection_run):
    tmp_case, _ = crosssection_run
    cape = open_dales_output(str(tmp_case / "cape*.nc"))
    expected_variables = {
        "dcape", "dscape", "dcin", "dscin", "dcintot", "capemax", "cinmax",
        "hw2cb", "hw2max", "qtcb", "thlcb", "wcb", "buoycb", "buoymax",
        "qlcb", "lwp", "rwp", "twp", "cldtop", "surfprec", "hmix",
        "hinvsrf", "umix", "vmix", "thetavmix",
    }

    assert set(cape.data_vars) == expected_variables
    assert cape.sizes["time"] >= 1
    for variable in cape.data_vars.values():
        assert variable.dims == ("time", "yt", "xt")
        assert np.isfinite(variable).all().item()


def test_agscross_output(agscross_outputs):
    ags = agscross_outputs["ags"]
    surface = agscross_outputs["surface"]
    # check that ags has the expected variables
    assert {
        "An",
        "Resp",
        "wco2",
        "rs",
        "ra",
        "CO2",
        "tskin",
        "tsoil1",
        "LE",
        "H",
        "G0",
    } <= set(ags.data_vars)
    for var in ags.data_vars:
        assert ags[var].dims == ("time", "yt", "xt")
    xr.testing.assert_equal(ags.time, surface.time)
    for var in ("LE", "H", "G0"):
        # check that agscross matches surfcross
        xr.testing.assert_allclose(ags[var], surface[var], rtol=1e-5, atol=1e-6)


def test_slice_matches_fielddump(atmospheric_outputs):
    crossxy = atmospheric_outputs["xy"]
    crossxz = atmospheric_outputs["xz"]
    crossyz = atmospheric_outputs["yz"]
    fielddump = atmospheric_outputs["fielddump"]

    # this function checks if a cross-section slice matches the corresponding field-dump slice
    def assert_crosssection_slice(crosssection, field, var, plane_index):
        cross_var = crosssection[var].squeeze(drop=True)
        field_var = field[var]

        cross_var = cross_var.isel(time=-1)
        field_var = field_var.isel(time=-1)

        field_var = field_var.isel(plane_index).squeeze(drop=True)

        shared_dims = [dim for dim in field_var.dims if dim in cross_var.dims]
        assert set(cross_var.dims) == set(field_var.dims), (
            f"{var}: cross-section dimensions {cross_var.dims}, "
            f"field-dump dimensions after slicing {field_var.dims}"
        )
        cross_var = cross_var.transpose(*shared_dims)
        field_var = field_var.transpose(*shared_dims)

        xr.testing.assert_allclose(
            cross_var.reset_coords(drop=True),
            field_var.reset_coords(drop=True),
            rtol=1e-5,
            atol=1e-6,
        )

    xy_z_index = {"zt": CROSSHEIGHT - 1}
    xy_w_index = {"zm": CROSSHEIGHT - 1}

    for var in ("u", "v", "thl", "qt", "ql"):
        assert_crosssection_slice(crossxy, fielddump, var, xy_z_index)
    assert_crosssection_slice(crossxy, fielddump, "w", xy_w_index)

    xz_thermo_index = {"yt": CROSSPLANE - 1}
    xz_v_index = {"ym": CROSSPLANE - 1}
    xz_w_index = {"yt": CROSSPLANE - 1}

    for var in ("u", "thl", "qt", "ql"):
        assert_crosssection_slice(crossxz, fielddump, var, xz_thermo_index)
    assert_crosssection_slice(crossxz, fielddump, "v", xz_v_index)
    assert_crosssection_slice(crossxz, fielddump, "w", xz_w_index)

    yz_u_index = {"xm": CROSSORTHO - 1}
    yz_xt_index = {"xt": CROSSORTHO - 1}

    assert_crosssection_slice(crossyz, fielddump, "u", yz_u_index)
    for var in ("v", "w", "thl", "qt", "ql"):
        assert_crosssection_slice(crossyz, fielddump, var, yz_xt_index)


def test_lsm_surface_crosssection(lsm_outputs):
    surface = lsm_outputs["surface"]
    soil = lsm_outputs["xy"]
    variables = (
        "H",
        "LE",
        "G0",
        "tskin",
        "obuk",
        "ustar",
        "cliq",
        "wl",
        "ra",
        "rssoil",
        "rsveg",
        "f1",
        "f2_b",
        "Qnet",
    )

    assert surface.sizes["time"] >= 2
    assert surface.sizes["xt"] == surface.sizes["yt"] == 8
    for coord in ("time", "xt", "yt"):
        # check if the coordinates of the surface and soil datasets match for the given coord
        xr.testing.assert_equal(surface[coord], soil[coord])
    for var in variables:
        assert surface[var].dims == ("time", "yt", "xt")
        # check if the surface variable has finite values for all entries
        assert np.isfinite(surface[var]).all().item(), var


def test_lsm_crosssection_dimensions(crosssection_run, lsm_outputs):
    _, add_slice_coordinate = crosssection_run
    xy = lsm_outputs["xy"]
    xz = lsm_outputs["xz"]

    for var in ("tsoil", "phiw"):
        assert xy[var].dims == (
            ("time", "zts", "yt", "xt")
            if add_slice_coordinate
            else ("time", "yt", "xt")
        )
        assert xz[var].dims == (
            ("time", "zts", "yt", "xt")
            if add_slice_coordinate
            else ("time", "zts", "xt")
        )

    if not add_slice_coordinate:
        assert "zts" not in xy.dims
        assert "yt" not in xz.dims


def test_lsm_crosssection_coordinates(crosssection_run, lsm_outputs):
    _, add_slice_coordinate = crosssection_run
    xy = lsm_outputs["xy"]
    xz = lsm_outputs["xz"]
    expected_depth = -0.64

    assert xz["zts"].isel(zts=CROSSHEIGHT - 1).item() == pytest.approx(expected_depth)
    if add_slice_coordinate:
        assert xy["zts"].size == 1
        assert xy["zts"].item() == pytest.approx(expected_depth)

        # check if the coordinates of the xy crossection and xz crosssection match in the way we expect
        assert xz["yt"].item() == pytest.approx(xy["yt"].isel(yt=CROSSPLANE - 1).item())


def test_lsm_slices_match(crosssection_run, lsm_outputs):
    _, add_slice_coordinate = crosssection_run
    xy = lsm_outputs["xy"]
    xz = lsm_outputs["xz"]

    for var in ("tsoil", "phiw"):
        xy_slice = xy[var].isel(yt=CROSSPLANE - 1)
        xz_slice = xz[var].isel(zts=CROSSHEIGHT - 1)
        if add_slice_coordinate:
            xy_slice = xy_slice.isel(zts=0)
            xz_slice = xz_slice.isel(yt=0)
        # check if the intersection of the xy crossection and xz crosssection match in the way we expect
        xr.testing.assert_allclose(
            xy_slice.reset_coords(drop=True), xz_slice.reset_coords(drop=True)
        )

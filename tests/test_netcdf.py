import glob
import os
import shutil
import subprocess
from pathlib import Path

import f90nml
import pytest
import xarray as xr


DALES = os.environ["DALES"]
CROSSHEIGHT = 2
CROSSPLANE = 3
CROSSORTHO = 4
# general purpose function to open DALES output that was split into multiple files
def open_dales_output(pattern):
    files = sorted(glob.glob(pattern))
    with xr.open_dataset(files[0]) as template:
        variables = list(template.data_vars)
    datasets = []

    for var in variables:
        with xr.open_mfdataset(
            files,
            combine="by_coords",
            preprocess=lambda d, v=var: d[[v]],
            data_vars="all",
            coords="minimal",
            join="exact",
        ) as ds:
            datasets.append(ds.load())

    return xr.merge(datasets, join="exact")

# try both serial and parallel runs
@pytest.fixture(scope="session", params=[False, True], ids=["serial", "parallel"])
def lparallel(request):
    return request.param

# whether to add slice coordinate in cross-section NetCDF output
@pytest.fixture(scope="session", params=[False, True], ids=["no-slice-coordinate", "slice-coordinate"])
def lcrosssection_add_slice_coordinate(request):
    return request.param

# different process grid configurations for parallel runs
@pytest.fixture(scope="session", params=[(1, 1), (1, 2), (2, 1), (2, 2)], ids=["1x1", "1x2", "2x1", "2x2"])
def process_grid(request):
    return request.param

# fixture to run cross-section test case, cartesian product of al fixtures gives 32 runs
@pytest.fixture(scope="session")
def crosssection_run(tmp_path_factory, lparallel, lcrosssection_add_slice_coordinate, process_grid):
    nprocx, nprocy = process_grid
    tmp_case = tmp_path_factory.mktemp("crosssection")
    shutil.copytree(Path("cases") / "lsm_ibm", tmp_case, dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns("results*"))
    shutil.copy(tmp_case / "lsm.inp_001.nc", tmp_case / "lsm.inp_001.nc.bak")
    with xr.open_dataset(tmp_case / "lsm.inp_001.nc.bak") as lsm_ds:
        lsm_ds.isel(x=slice(0, 8), y=slice(0, 8)).load().to_netcdf(tmp_case / "lsm.inp_001.nc", mode="w")

    namopts = f90nml.read(tmp_case / "namoptions.001")
    namopts.patch({
        "DOMAIN": {
            "itot": 8,
            "jtot": 8,
        },
        "DYNAMICS": {
            "cu": 0.0,
            "cv": 0.0,
        },
        "RUN": {
            "runtime": 3,
            "nprocx": nprocx,
            "nprocy": nprocy,
            "startfile": "initd_latest_x000y000.001", # we'd like to test restarts as well
            "lwarmstart": False,
            "trestart": 2,
            "ltotruntime": True, # count runtime since last coldstart, so runtime is 5s total always
        },
        "NAMCROSSSECTION": {
            "lcross": True,
            "dtav": 1,
            "crossheight": [CROSSHEIGHT],
            "crossplane": [CROSSPLANE],
            "crossortho": [CROSSORTHO],
            "lxy": True,
            "lxz": True,
            "lyz": True,
        },
        "NAMFIELDDUMP": {
            "lfielddump": True,
            "dtav": 1,
        },
        "NAMLSMCROSSSECTION": {
            "lcross": True,
            "lcrosssoil": True,
            "dtav": 1,
            "crossheight": CROSSHEIGHT,
            "crossplane": CROSSPLANE,
        },
        "NAMNETCDFSTATS": {
            "lcrosssection_add_slice_coordinate": lcrosssection_add_slice_coordinate,
            "lparallel": lparallel,
        },
        "IBM": {"lapply_ibm": False},
    })
    namopts.write(tmp_case / "namoptions.001", force=True)

    nprocs = nprocx * nprocy
    result = subprocess.run(
        ["mpirun", "-oversubscribe", "-np", str(nprocs), DALES, "namoptions.001"],
        cwd=tmp_case,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )

    assert result.returncode == 0 and "TOTAL wall time" in result.stdout, result.stdout
    if lparallel and "Parallel I/O requested but not supported" in result.stdout:
        pytest.skip("DALES was built without parallel NetCDF support")

    # now try a restart
    namopts = f90nml.read(tmp_case / "namoptions.001")
    namopts["RUN"]["lwarmstart"] = True
    namopts.write(tmp_case / "namoptions.001", force=True)

    result = subprocess.run(
        ["mpirun", "-oversubscribe", "-np", str(nprocs), DALES, "namoptions.001"],
        cwd=tmp_case,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )
    assert result.returncode == 0 and "TOTAL wall time" in result.stdout, result.stdout

    return tmp_case, lcrosssection_add_slice_coordinate


@pytest.fixture(scope="session")
def atmospheric_outputs(crosssection_run):
    tmp_case, _ = crosssection_run
    return {
        "xy": open_dales_output(str(tmp_case / "crossxy.*.nc")),
        "xz": open_dales_output(str(tmp_case / "crossxz.*.nc")),
        "yz": open_dales_output(str(tmp_case / "crossyz.*.nc")),
        "fielddump": open_dales_output(str(tmp_case / "fielddump*.nc")),
    }


@pytest.fixture(scope="session")
def lsm_outputs(crosssection_run):
    tmp_case, _ = crosssection_run
    return {
        "xy": open_dales_output(str(tmp_case / "lsmcrossxy.*.nc")),
        "xz": open_dales_output(str(tmp_case / "lsmcrossxz.*.nc")),
    }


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


def test_slice_matches_fielddump(atmospheric_outputs):
    crossxy = atmospheric_outputs["xy"]
    crossxz = atmospheric_outputs["xz"]
    crossyz = atmospheric_outputs["yz"]
    fielddump = atmospheric_outputs["fielddump"]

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


def test_lsm_crosssection_dimensions(crosssection_run, lsm_outputs):
    _, add_slice_coordinate = crosssection_run
    xy = lsm_outputs["xy"]
    xz = lsm_outputs["xz"]

    for var in ("tsoil", "phiw"):
        assert xy[var].dims == (("time", "zts", "yt", "xt") if add_slice_coordinate
                                else ("time", "yt", "xt"))
        assert xz[var].dims == (("time", "zts", "yt", "xt") if add_slice_coordinate
                                else ("time", "zts", "xt"))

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
        xr.testing.assert_allclose(xy_slice.reset_coords(drop=True), xz_slice.reset_coords(drop=True))

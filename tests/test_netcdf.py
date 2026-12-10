import glob
import os
import shutil
import subprocess
from contextlib import ExitStack
from time import perf_counter
from pathlib import Path

import f90nml
import numpy as np
import pytest
import xarray as xr

DALES = os.environ["DALES"]
CROSSHEIGHT = 2
CROSSPLANE = 3
CROSSORTHO = 4


def report_timing(label, started):
    print(f"[netcdf timing] {label}: {perf_counter() - started:.3f}s", flush=True)


# general purpose function to open DALES output that was split into multiple files
def open_dales_output(pattern):
    started = perf_counter()
    files = sorted(glob.glob(pattern))
    with ExitStack() as stack:
        sources = [stack.enter_context(xr.open_dataset(path)) for path in files]
        template = sources[0]
        # we want to set up coordinate classes and load the data for each dimension combination separately
        variables = list(template.data_vars)
        dim_combos = set(template.data_vars[v].dims for v in variables)
        dim_dic = {
            dims: list(var for var in variables if template.data_vars[var].dims == dims)
            for dims in dim_combos
        }

        if len(files) == 1:
            result = template.load()
            report_timing(
                f"load {pattern} (1 file, {len(variables)} variables)", started
            )
            return result
        datasets = []
        report_timing(f"starting to load files, {len(dim_combos)} dim combos)", started)
        for varlist in dim_dic.values():
            datasets.append(
                xr.combine_by_coords(
                    [source[varlist] for source in sources],
                    data_vars="all",
                    coords="minimal",
                    join="exact",
                    combine_attrs="override",
                )
            )

        result = xr.merge(datasets, join="exact").load()
    report_timing(
        f"load {pattern} ({len(files)} files, {len(variables)} variables)", started
    )
    return result


def open_colstat_output(pattern):
    dataset = open_dales_output(pattern)
    variables = {}
    for name in dataset.data_vars:
        variable = dataset[name]
        coordinates = set(variable.encoding.get("coordinates", "").split())
        variables[name] = variable.drop_vars(
            [
                coord
                for coord in variable.coords
                if coord not in coordinates and coord not in variable.dims
            ]
        )
    return variables


# try both serial and parallel runs
@pytest.fixture(scope="session", params=[False, True], ids=["serial", "parallel"])
def lparallel(request):
    return request.param


# whether to add slice coordinate in cross-section NetCDF output
@pytest.fixture(
    scope="session",
    params=[False, True],
    ids=["no-slice-coordinate", "slice-coordinate"],
)
def lcrosssection_add_slice_coordinate(request):
    return request.param


# different process grid configurations for parallel runs
@pytest.fixture(
    scope="session",
    params=[(1, 1), (1, 2), (2, 1), (2, 2)],
    ids=["1x1", "1x2", "2x1", "2x2"],
)
def process_grid(request):
    return request.param


@pytest.fixture(scope="session")
def selected_points(process_grid, lparallel):
    points = ((7, 2), (2, 7), (7, 7), (2, 2))
    return ((2, 2),) if lparallel and process_grid == (2, 2) else points


# fixture to run cross-section test case, cartesian product of al fixtures gives 32 runs
@pytest.fixture(scope="session")
def crosssection_run(
    tmp_path_factory,
    lparallel,
    lcrosssection_add_slice_coordinate,
    process_grid,
    selected_points,
):
    setup_started = perf_counter()
    nprocx, nprocy = process_grid
    tmp_case = tmp_path_factory.mktemp("crosssection")
    started = perf_counter()
    shutil.copytree(
        Path("cases") / "lsm_ibm",
        tmp_case,
        dirs_exist_ok=True,
        ignore=shutil.ignore_patterns("results*"),
    )
    report_timing("copy case", started)
    started = perf_counter()
    shutil.copy(tmp_case / "lsm.inp_001.nc", tmp_case / "lsm.inp_001.nc.bak")
    with xr.open_dataset(tmp_case / "lsm.inp_001.nc.bak") as lsm_ds:
        lsm_ds.isel(x=slice(0, 8), y=slice(0, 8)).to_netcdf(
            tmp_case / "lsm.inp_001.nc", mode="w"
        )
    report_timing("prepare LSM input", started)

    started = perf_counter()
    namopts = f90nml.read(tmp_case / "namoptions.001")
    namopts.patch(
        {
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
                "startfile": "initd_latest_x000y000.001",  # we'd like to test restarts as well
                "lwarmstart": False,
                "trestart": 2,
                "ltotruntime": True,  # count runtime since last coldstart, so runtime is 5s total always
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
            "NAMCOLSTAT": {
                "lcolstat": True,
                "dtav": 1,
                "timeav": 1,
                "npoints": len(selected_points),
                "x_idx": [point[0] for point in selected_points],
                "y_idx": [point[1] for point in selected_points],
            },
            "NAMVIRTUALMEASUREMENT": {
                "lvirtualmeasurement": True,
                "dtav": 1,
                "npoints": len(selected_points),
                "x_idx": [point[0] for point in selected_points],
                "y_idx": [point[1] for point in selected_points],
            },
            "NAMLSMCROSSSECTION": {
                "lcross": True,
                "lcrosssoil": True,
                "dtav": 1,
                "crossheight": CROSSHEIGHT,
                "crossplane": CROSSPLANE,
            },
            "NAMRADFIELD": {
                "lradfield": True,
                "dtav": 1,
            },
            "NAMDEPOSITION": {"ldrydep": True},
            "NAMDEPCROSSSECTION": {"ldepcrosssection": True, "dtav": 1},
            "NAMNETCDFSTATS": {
                "lcrosssection_add_slice_coordinate": lcrosssection_add_slice_coordinate,
                "lparallel": lparallel,
            },
            "IBM": {"lapply_ibm": False},
        }
    )
    namopts.write(tmp_case / "namoptions.001", force=True)
    xr.Dataset(
        {
            "no2": (
                "z",
                np.full(namopts["DOMAIN"]["kmax"], 40.0),
                {"long_name": "no2", "unit": "ppb", "molar_mass": 48.0, "ldep": 1},
            )
        }
    ).to_netcdf(tmp_case / "tracers.001.nc")
    report_timing("prepare namelist", started)

    nprocs = nprocx * nprocy
    started = perf_counter()
    result = subprocess.run(
        ["mpirun", "-oversubscribe", "-np", str(nprocs), DALES, "namoptions.001"],
        cwd=tmp_case,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )
    report_timing("DALES cold start", started)

    assert result.returncode == 0 and "TOTAL wall time" in result.stdout, result.stdout
    if lparallel and "Parallel I/O requested but not supported" in result.stdout:
        pytest.skip("DALES was built without parallel NetCDF support")

    # now try a restart
    namopts = f90nml.read(tmp_case / "namoptions.001")
    namopts["RUN"]["lwarmstart"] = True
    namopts.write(tmp_case / "namoptions.001", force=True)

    started = perf_counter()
    result = subprocess.run(
        ["mpirun", "-oversubscribe", "-np", str(nprocs), DALES, "namoptions.001"],
        cwd=tmp_case,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )
    report_timing("DALES warm restart", started)
    assert result.returncode == 0 and "TOTAL wall time" in result.stdout, result.stdout

    report_timing("crosssection_run total", setup_started)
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
        "surface": open_dales_output(str(tmp_case / "surfcross*.nc")),
    }


def test_depcrosssection(crosssection_run, lsm_outputs):
    tmp_case, _ = crosssection_run
    deposition = open_dales_output(str(tmp_case / "depcross*.nc"))
    surface = lsm_outputs["surface"]
    flux = deposition["drydep_no2"]

    assert flux.dims == ("time", "yt", "xt")
    assert flux.attrs["units"] == "kg / (m2 * s)"
    for coord in ("time", "xt", "yt"):
        xr.testing.assert_equal(deposition[coord], surface[coord])
    assert np.isfinite(flux).all().item()
    assert (flux > 0).any().item()


@pytest.fixture(scope="session")
def agscross_outputs(
    tmp_path_factory, process_grid, lparallel, lcrosssection_add_slice_coordinate
):
    tmp_case = tmp_path_factory.mktemp("agscross")
    shutil.copytree(
        Path("cases") / "lsm_ibm",
        tmp_case,
        dirs_exist_ok=True,
        ignore=shutil.ignore_patterns("results*"),
    )
    nprocx, nprocy = process_grid
    namopts = f90nml.read(tmp_case / "namoptions.001")
    namopts.patch(
        {
            "DOMAIN": {"itot": 8, "jtot": 8},
            "DYNAMICS": {"cu": 0.0, "cv": 0.0},
            "RUN": {"runtime": 3, "nprocx": nprocx, "nprocy": nprocy},
            "NAMSURFACE": {
                "isurf": 1,
                "lrsAgs": True,
                "lCO2Ags": True,
                "thls": 293,
                "cvegav": 0.9,
                "LAIav": 5.0,
                "Cskinav": 0.0,
                "lambdaskinav": 40.0,
                "rsminav": 150.0,
                "rssoilminav": 50.0,
                "gDav": 0.03,
                "qnetav": 100.0,
                "Wlav": 0.0,
                "tsoilav": [295.0, 295.0, 295.0, 296.0],
                "tsoildeepav": 297.0,
                "phiwav": [0.3, 0.3, 0.3, 0.3],
                "rootfav": [0.35, 0.38, 0.23, 0.04],
            },
            "NAMAGSCROSS": {"lAGScross": True, "dtav": 1},
            "NAMLSMCROSSSECTION": {"lcross": True, "lcrosssoil": False, "dtav": 1},
            "NAMNETCDFSTATS": {
                "lparallel": lparallel,
                "lcrosssection_add_slice_coordinate": lcrosssection_add_slice_coordinate,
            },
            "IBM": {"lapply_ibm": False},
        }
    )
    namopts.write(tmp_case / "namoptions.001", force=True)
    xr.Dataset(
        {
            "CO2": (
                "z",
                np.full(namopts["DOMAIN"]["kmax"], 400_000.0),
                {"long_name": "carbon dioxide", "unit": "ppb"},
            )
        }
    ).to_netcdf(tmp_case / "tracers.001.nc")
    result = subprocess.run(
        [
            "mpirun",
            "-oversubscribe",
            "-np",
            str(nprocx * nprocy),
            DALES,
            "namoptions.001",
        ],
        cwd=tmp_case,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )
    assert result.returncode == 0 and "TOTAL wall time" in result.stdout, result.stdout
    if lparallel and "Parallel I/O requested but not supported" in result.stdout:
        pytest.skip("DALES was built without parallel NetCDF support")
    return {
        "ags": open_dales_output(str(tmp_case / "crossAGS.*.nc")),
        "surface": open_dales_output(str(tmp_case / "surfcross*.nc")),
    }


@pytest.fixture(scope="session")
def point_outputs(crosssection_run):
    tmp_case, _ = crosssection_run
    return {
        "colstat": open_colstat_output(str(tmp_case / "colstat*.nc")),
        "virtualmeasurement": open_dales_output(
            str(tmp_case / "virtualmeasurement*.nc")
        ),
    }


@pytest.mark.parametrize("name,var", [("colstat", "thl"), ("virtualmeasurement", "H")])
def test_point_coordinates(
    crosssection_run, atmospheric_outputs, point_outputs, selected_points, name, var
):
    tmp_case, _ = crosssection_run
    output = point_outputs[name][var]
    field = atmospheric_outputs["fielddump"]

    assert output.sizes["index"] == len(selected_points)
    np.testing.assert_array_equal(output.index, np.arange(1, len(selected_points) + 1))
    assert output.index.attrs["units"] == "1"
    assert output.index.attrs["long_name"]
    for coord in ("xt", "yt"):
        assert coord in output.coords
        assert output[coord].dims == ("index",)
        assert output[coord].attrs["units"] == "m"
    expected = {
        (field.xt.values[x - 1], field.yt.values[y - 1]) for x, y in selected_points
    }
    assert set(zip(output.xt.values, output.yt.values)) == expected

    for path in sorted(tmp_case.glob(f"{name}*.nc")):
        with xr.open_dataset(path, decode_coords=False) as raw:
            assert {"xt", "yt"} <= set(raw[var].attrs["coordinates"].split())


def test_colstat_matches_fielddump(point_outputs, atmospheric_outputs):
    columns = point_outputs["colstat"]
    field = atmospheric_outputs["fielddump"]
    for var in ("u", "v", "w", "thl", "qt", "ql"):
        coordinates = set(columns[var].encoding["coordinates"].split())
        assert coordinates == set(field[var].coords)
        xdim = "xm" if "xm" in coordinates else "xt"
        ydim = "ym" if "ym" in coordinates else "yt"
        expected_dims = tuple(
            dim for dim in field[var].dims if dim not in (xdim, ydim)
        ) + ("index",)
        assert columns[var].dims == expected_dims
        xr.testing.assert_equal(columns[var].time, field[var].time)
        for point in range(columns[var].sizes["index"]):
            actual = columns[var].isel(index=point).drop_vars("index")
            x = actual[xdim].item()
            y = actual[ydim].item()
            xi = np.flatnonzero(np.isclose(field[xdim].values, x, rtol=1e-6, atol=1e-5))
            yi = np.flatnonzero(np.isclose(field[ydim].values, y, rtol=1e-6, atol=1e-5))
            assert xi.size == yi.size == 1, (var, point, x, y)
            expected = field[var].isel({xdim: int(xi[0]), ydim: int(yi[0])})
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


def test_agscross_output(agscross_outputs):
    ags = agscross_outputs["ags"]
    surface = agscross_outputs["surface"]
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
        xr.testing.assert_allclose(ags[var], surface[var], rtol=1e-5, atol=1e-6)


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
        xr.testing.assert_equal(surface[coord], soil[coord])
    for var in variables:
        assert surface[var].dims == ("time", "yt", "xt")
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

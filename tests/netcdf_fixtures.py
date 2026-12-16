import os
import subprocess
from time import perf_counter

import f90nml
import pytest

from tests.netcdf_cases import prepare_agscross_case, prepare_crosssection_case
from tests.netcdf_output import open_colstat_output, open_dales_output, report_timing


DALES = os.environ["DALES"]


@pytest.fixture(scope="session", params=[False, True], ids=["serial", "parallel"])
def lparallel(request):
    return request.param


@pytest.fixture(scope="session", params=[False, True], ids=["no-slice-coordinate", "slice-coordinate"])
def lcrosssection_add_slice_coordinate(request):
    return request.param


@pytest.fixture(scope="session", params=[(1, 1), (1, 2), (2, 1), (2, 2)], ids=["1x1", "1x2", "2x1", "2x2"])
def process_grid(request):
    return request.param


@pytest.fixture(scope="session")
def selected_points(process_grid, lparallel):
    points = ((7, 2), (2, 7), (7, 7), (2, 2))
    return ((2, 2),) if lparallel and process_grid == (2, 2) else points


def run_dales(tmp_case, process_grid, lparallel, label=None):
    started = perf_counter()
    result = subprocess.run(
        ["mpirun", "-oversubscribe", "-np", str(process_grid[0] * process_grid[1]), DALES, "namoptions.001"],
        cwd=tmp_case,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )
    if label is not None:
        report_timing(label, started)
    assert result.returncode == 0 and "TOTAL wall time" in result.stdout, result.stdout
    if lparallel and "Parallel I/O requested but not supported" in result.stdout:
        pytest.skip("DALES was built without parallel NetCDF support")


@pytest.fixture(scope="session")
def crosssection_run(tmp_path_factory, lparallel, lcrosssection_add_slice_coordinate, process_grid, selected_points):
    started = perf_counter()
    tmp_case = tmp_path_factory.mktemp("crosssection")
    prepare_crosssection_case(tmp_case, process_grid, selected_points, lparallel, lcrosssection_add_slice_coordinate)
    run_dales(tmp_case, process_grid, lparallel, "DALES cold start")
    namopts = f90nml.read(tmp_case / "namoptions.001")
    namopts["RUN"]["lwarmstart"] = True
    namopts.write(tmp_case / "namoptions.001", force=True)
    run_dales(tmp_case, process_grid, False, "DALES warm restart")
    report_timing("crosssection_run total", started)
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


@pytest.fixture(scope="session")
def agscross_outputs(tmp_path_factory, process_grid, lparallel, lcrosssection_add_slice_coordinate):
    tmp_case = tmp_path_factory.mktemp("agscross")
    prepare_agscross_case(tmp_case, process_grid, lparallel, lcrosssection_add_slice_coordinate)
    run_dales(tmp_case, process_grid, lparallel)
    return {
        "ags": open_dales_output(str(tmp_case / "crossAGS.*.nc")),
        "surface": open_dales_output(str(tmp_case / "surfcross*.nc")),
    }


@pytest.fixture(scope="session")
def point_outputs(crosssection_run):
    tmp_case, _ = crosssection_run
    return {
        "colstat": open_colstat_output(str(tmp_case / "colstat*.nc")),
        "virtualmeasurement": open_dales_output(str(tmp_case / "virtualmeasurement*.nc")),
    }
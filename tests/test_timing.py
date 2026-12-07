import os
import shutil
import subprocess
from pathlib import Path

import f90nml
import pytest
import xarray as xr


DALES = os.environ["DALES"]
SAMPLE_INTERVAL = 0.1
FINAL_TIME = 4.0


@pytest.fixture(params=["timestat", "genstat", "fielddump"])
def output_kind(request):
    return request.param


@pytest.fixture(params=[2.0, 2.125], ids=["aligned", "between-outputs"])
def restart_time(request):
    return request.param


@pytest.fixture(params=[True, False], ids=["total-runtime", "additional-runtime"])
def total_runtime(request):
    return request.param


@pytest.fixture(params=[True, False], ids=["cold-start-phase", "warm-start-phase"])
def interval_from_cold_start(request):
    return request.param


@pytest.fixture
def warmstart_timing_run(tmp_path, output_kind, restart_time, total_runtime, interval_from_cold_start):
    shutil.copytree(Path("cases") / "bomex", tmp_path, dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns("results*"))
    namopts = f90nml.read(tmp_path / "namoptions.001")
    namopts.patch({
        "DOMAIN": {"itot": 8, "jtot": 8},
        "RUN": {
            "runtime": restart_time,
            "dtmax": 20,
            "ladaptive": True,
            "nprocx": 1,
            "nprocy": 1,
            "lwarmstart": False,
            "ltotruntime": True,
            "trestart": 0,
            "startfile": "initd_latest_x000y000.001",
        },
        "NAMTIMESTAT": {"ltimestat": output_kind == "timestat", "dtav": SAMPLE_INTERVAL},
        "NAMGENSTAT": {"lstat": output_kind == "genstat", "dtav": SAMPLE_INTERVAL,
                       "timeav": 2 * SAMPLE_INTERVAL},
        "NAMFIELDDUMP": {"lfielddump": output_kind == "fielddump", "dtav": SAMPLE_INTERVAL},
        "NAMBUDGET": {"lbudget": False},
        "NAMSTATTEND": {"ltend": False},
        "NAMSAMPLING": {"lsampcl": False, "lsampco": False,
                        "lsampup": False, "lsampbuup": False},
        "NAMCROSSSECTION": {"lcross": False},
        "NAMNETCDFSTATS": {
            "lparallel": False,
            "lstat_interval_from_cold_start": interval_from_cold_start,
        },
    })
    patterns = {"timestat": "tmser.001.nc", "genstat": "profiles.001.nc",
                "fielddump": "fielddump*.nc"}

    def run_model():
        namopts.write(tmp_path / "namoptions.001", force=True)
        result = subprocess.run(
            ["mpirun", "-oversubscribe", "-np", "1", DALES, "namoptions.001"],
            cwd=tmp_path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            universal_newlines=True,
        )
        assert result.returncode == 0 and "TOTAL wall time" in result.stdout, result.stdout

    def read_times():
        files = list(tmp_path.glob(patterns[output_kind]))
        assert len(files) == 1, files
        with xr.open_dataset(files[0], decode_times=False) as dataset:
            return dataset.time.values.copy()

    run_model()
    cold_times = read_times()
    namopts["RUN"]["lwarmstart"] = True
    namopts["RUN"]["ltotruntime"] = total_runtime
    namopts["RUN"]["runtime"] = FINAL_TIME if total_runtime else FINAL_TIME - restart_time
    run_model()
    return cold_times, read_times()


def test_output_times_across_warmstart(
    warmstart_timing_run, output_kind, restart_time, interval_from_cold_start
):
    cold_times, resumed_times = warmstart_timing_run
    interval = 2 * SAMPLE_INTERVAL if output_kind == "genstat" else SAMPLE_INTERVAL

    def scheduled_times(origin, end_time):
        count = int((end_time - origin + 1e-8) / interval)
        return [origin + step * interval for step in range(1, count + 1)]

    expected_cold = scheduled_times(0.0, restart_time)
    if interval_from_cold_start:
        expected_resumed = scheduled_times(0.0, FINAL_TIME)
    else:
        expected_resumed = expected_cold + scheduled_times(restart_time, FINAL_TIME)

    assert cold_times == pytest.approx(expected_cold)
    assert resumed_times == pytest.approx(expected_resumed)
    assert resumed_times[:len(cold_times)] == pytest.approx(cold_times)
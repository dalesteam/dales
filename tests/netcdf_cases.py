import shutil
from pathlib import Path
from time import perf_counter

import f90nml
import numpy as np
import xarray as xr

from tests.netcdf_output import report_timing


CROSSHEIGHT = 2
CROSSPLANE = 3
CROSSORTHO = 4


def prepare_crosssection_case(tmp_case, process_grid, selected_points, lparallel, add_slice_coordinate):
    nprocx, nprocy = process_grid
    started = perf_counter()
    shutil.copytree(
        Path("cases") / "lsm_ibm", tmp_case, dirs_exist_ok=True,
        ignore=shutil.ignore_patterns("results*"),
    )
    report_timing("copy case", started)
    started = perf_counter()
    shutil.copy(tmp_case / "lsm.inp_001.nc", tmp_case / "lsm.inp_001.nc.bak")
    with xr.open_dataset(tmp_case / "lsm.inp_001.nc.bak") as lsm_ds:
        lsm_ds = lsm_ds.isel(x=slice(0, 8), y=slice(0, 8)).load()
        tile_names = [name.decode().strip() for name in lsm_ds.lushort.values]
        lsm_ds["lslurb"] = ("nlu", np.array(["T" if name == "urb" else "F" for name in tile_names], dtype="S1"))
        print(lsm_ds)
        lsm_ds["cover_urb"] = xr.full_like(lsm_ds["cover_urb"], 0.7)
        lsm_ds.to_netcdf(tmp_case / "lsm.inp_001.nc", mode="w")
    xr.Dataset({"f_bld": (("y", "x"), np.full((8, 8), 0.35))}).to_netcdf(
        tmp_case / "inslurb.001.nc"
    )
    report_timing("prepare LSM input", started)

    started = perf_counter()
    namopts = f90nml.read(tmp_case / "namoptions.001")
    namopts.patch({
        "DOMAIN": {"itot": 8, "jtot": 8},
        "DYNAMICS": {"cu": 0.0, "cv": 0.0},
        "RUN": {
            "runtime": 3, "nprocx": nprocx, "nprocy": nprocy,
            "startfile": "initd_latest_x000y000.001", "lwarmstart": False,
            "trestart": 2, "ltotruntime": True,
        },
        "NAMCROSSSECTION": {
            "lcross": True, "dtav": 1, "crossheight": [CROSSHEIGHT],
            "crossplane": [CROSSPLANE], "crossortho": [CROSSORTHO],
            "lxy": True, "lxz": True, "lyz": True,
        },
        "NAMFIELDDUMP": {"lfielddump": True, "dtav": 1},
        "NAMCAPE": {"lcape": True, "dtav": 1},
        "NAMCOLSTAT": {
            "lcolstat": True, "dtav": 1, "timeav": 1,
            "npoints": len(selected_points),
            "x_idx": [point[0] for point in selected_points],
            "y_idx": [point[1] for point in selected_points],
        },
        "NAMVIRTUALMEASUREMENT": {
            "lvirtualmeasurement": True, "dtav": 1,
            "npoints": len(selected_points),
            "x_idx": [point[0] for point in selected_points],
            "y_idx": [point[1] for point in selected_points],
        },
        "NAMLSMCROSSSECTION": {
            "lcross": True, "lcrosssoil": True, "dtav": 1,
            "crossheight": CROSSHEIGHT, "crossplane": CROSSPLANE,
        },
        "NAMRADFIELD": {"lradfield": True, "dtav": 1},
        "NAMDEPOSITION": {"ldrydep": True},
        "NAMDEPCROSSSECTION": {"ldepcrosssection": True, "dtav": 1},
        "NAMSLURB": {
            "slurb_cross_output":True,
            "dtav": 1, "output_slurb_constants": True,
            "building_height": 5.0, "street_canyon_aspect_ratio": 1.0,
            "urban_roughness_length": 0.1, "building_indoor_temperature": 293.0,
            "deep_soil_temperature": 295.0,
        },
        "NAMNETCDFSTATS": {
            "lcrosssection_add_slice_coordinate": add_slice_coordinate,
            "lparallel": lparallel,
        },
        "IBM": {"lapply_ibm": False},
    })
    namopts.write(tmp_case / "namoptions.001", force=True)
    xr.Dataset({
        "no2": (
            "z", np.full(namopts["DOMAIN"]["kmax"], 40.0),
            {"long_name": "no2", "unit": "ppb", "molar_mass": 48.0, "ldep": 1},
        )
    }).to_netcdf(tmp_case / "tracers.001.nc")
    report_timing("prepare namelist", started)


def prepare_agscross_case(tmp_case, process_grid, lparallel, add_slice_coordinate):
    shutil.copytree(
        Path("cases") / "lsm_ibm", tmp_case, dirs_exist_ok=True,
        ignore=shutil.ignore_patterns("results*"),
    )
    nprocx, nprocy = process_grid
    namopts = f90nml.read(tmp_case / "namoptions.001")
    namopts.patch({
        "DOMAIN": {"itot": 8, "jtot": 8},
        "DYNAMICS": {"cu": 0.0, "cv": 0.0},
        "RUN": {"runtime": 3, "nprocx": nprocx, "nprocy": nprocy},
        "NAMSURFACE": {
            "isurf": 1, "lrsAgs": True, "lCO2Ags": True, "thls": 293,
            "cvegav": 0.9, "LAIav": 5.0, "Cskinav": 0.0,
            "lambdaskinav": 40.0, "rsminav": 150.0, "rssoilminav": 50.0,
            "gDav": 0.03, "qnetav": 100.0, "Wlav": 0.0,
            "tsoilav": [295.0, 295.0, 295.0, 296.0], "tsoildeepav": 297.0,
            "phiwav": [0.3, 0.3, 0.3, 0.3], "rootfav": [0.35, 0.38, 0.23, 0.04],
        },
        "NAMAGSCROSS": {"lAGScross": True, "dtav": 1},
        "NAMLSMCROSSSECTION": {"lcross": True, "lcrosssoil": False, "dtav": 1},
        "NAMNETCDFSTATS": {
            "lparallel": lparallel, "lcrosssection_add_slice_coordinate": add_slice_coordinate,
        },
        "IBM": {"lapply_ibm": False},
    })
    namopts.write(tmp_case / "namoptions.001", force=True)
    xr.Dataset({
        "CO2": (
            "z", np.full(namopts["DOMAIN"]["kmax"], 400_000.0),
            {"long_name": "carbon dioxide", "unit": "ppb"},
        )
    }).to_netcdf(tmp_case / "tracers.001.nc")
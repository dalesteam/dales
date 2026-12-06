import glob
import os
import subprocess

import f90nml
import pytest
import xarray as xr


DALES = os.environ["DALES"]


def open_dales_output(pattern):
    files = sorted(glob.glob(pattern))
    template = xr.open_dataset(files[0])

    variables = list(template.data_vars)
    datasets = []

    for var in variables:
        ds = xr.open_mfdataset(
            files,
            combine="by_coords",
            preprocess=lambda d, v=var: d[[v]],
            data_vars="all",
            coords="minimal",
            join="exact",
        )
        datasets.append(ds)

    template.close()
    return xr.merge(datasets, join="exact")


@pytest.mark.parametrize("lcrosssection_coordinate", [False, True])
@pytest.mark.parametrize(
    "nprocx,nprocy",
    [
        (1, 1),
        (1, 2),
        (2, 1),
        (2, 2),
    ],
)
def test_crosssection_dimensions(
    tmp_case,
    lcrosssection_coordinate,
    nprocx,
    nprocy,
):
    namopts = f90nml.read(tmp_case / "namoptions.001")
    namopts.patch({
        "DOMAIN": {
            "itot": 32,
            "jtot": 32,
        },
        "DYNAMICS": {
            "cu": 0.0,
            "cv": 0.0,
        },
        "RUN": {
            "runtime": 10,
            "nprocx": nprocx,
            "nprocy": nprocy,
        },
        "NAMCROSSSECTION": {
            "lcross": True,
            "dtav": 1,
            "crossheight": [2],
            "crossplane": [3],
            "crossortho": [4],
            "lxy": True,
            "lxz": True,
            "lyz": True,
        },
        "NAMFIELDDUMP": {
            "lfielddump": True,
            "dtav": 1,
        },
        "NAMNETCDFSTATS": {
            "lcrosssection_coordinate": lcrosssection_coordinate,
        },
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

    assert "TOTAL wall time" in result.stdout

    crossxy = open_dales_output(str(tmp_case / "crossxy.*.nc"))
    crossxz = open_dales_output(str(tmp_case / "crossxz.*.nc"))
    crossyz = open_dales_output(str(tmp_case / "crossyz.*.nc"))
    fielddump = open_dales_output(str(tmp_case / "fielddump*.nc"))

    if not lcrosssection_coordinate:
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

    crossheight = 2
    crossplane = 3
    crossortho = 4

    if lcrosssection_coordinate:
        assert crossxy["zt"].item() == fielddump["zt"].isel(zt=crossheight - 1).item()
        assert crossxy["zm"].item() == fielddump["zm"].isel(zm=crossheight - 1).item()
        assert crossxz["yt"].item() == fielddump["yt"].isel(yt=crossplane - 1).item()
        assert crossxz["ym"].item() == fielddump["ym"].isel(ym=crossplane - 1).item()
        assert crossyz["xt"].item() == fielddump["xt"].isel(xt=crossortho - 1).item()
        assert crossyz["xm"].item() == fielddump["xm"].isel(xm=crossortho - 1).item()

    def assert_crosssection_slice(crosssection, field, var, plane_index):
        cross_var = crosssection[var].squeeze(drop=True)
        field_var = field[var]

        if "time" in cross_var.dims:
            cross_var = cross_var.isel(time=-1)
        if "time" in field_var.dims:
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

    xy_z_index = {"zt": crossheight - 1}
    xy_w_index = {"zm": crossheight - 1}

    for var in ("u", "v", "thl", "qt", "ql"):
        assert_crosssection_slice(crossxy, fielddump, var, xy_z_index)
    assert_crosssection_slice(crossxy, fielddump, "w", xy_w_index)

    xz_thermo_index = {"yt": crossplane - 1}
    xz_v_index = {"ym": crossplane - 1}
    xz_w_index = {"yt": crossplane - 1}

    for var in ("u", "thl", "qt", "ql"):
        assert_crosssection_slice(crossxz, fielddump, var, xz_thermo_index)
    assert_crosssection_slice(crossxz, fielddump, "v", xz_v_index)
    assert_crosssection_slice(crossxz, fielddump, "w", xz_w_index)

    yz_u_index = {"xm": crossortho - 1}
    yz_xt_index = {"xt": crossortho - 1}

    assert_crosssection_slice(crossyz, fielddump, "u", yz_u_index)
    for var in ("v", "w", "thl", "qt", "ql"):
        assert_crosssection_slice(crossyz, fielddump, var, yz_xt_index)

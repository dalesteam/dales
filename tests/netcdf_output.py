import glob
from contextlib import ExitStack
from time import perf_counter

import xarray as xr


def report_timing(label, started):
    print(f"[netcdf timing] {label}: {perf_counter() - started:.3f}s", flush=True)


def open_dales_output(pattern):
    started = perf_counter()
    files = sorted(glob.glob(pattern))
    with ExitStack() as stack:
        sources = [stack.enter_context(xr.open_dataset(path)) for path in files]
        template = sources[0]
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

        result = xr.merge(datasets, join="exact", compat="no_conflicts").load()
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
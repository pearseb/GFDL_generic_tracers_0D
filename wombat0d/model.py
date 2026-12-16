"""Time integration for a single wet cell."""


def run(model, tracers, env, params, dt, nsteps, diagnostics="all"):
    """Advance nsteps of dt seconds. Array forcing is indexed by interval."""
    import numpy as np
    import xarray as xr

    if dt <= 0 or nsteps < 1:
        raise ValueError("dt must be positive and nsteps must be at least one")

    state = tracers.copy()
    output = {name: np.full(nsteps + 1, np.nan) for name in state}
    for name, value in state.items():
        output[name][0] = value

    for i in range(nsteps):
        forcing = {name: value if np.isscalar(value) else float(value[i])
                   for name, value in env.items()}
        state, diag = model.step(state, forcing, params, dt)

        if i == 0:
            names = list(diag) if diagnostics == "all" else list(diagnostics)
            for name in names:
                if name in state:
                    raise ValueError(f"{name} is already recorded as a tracer")
                output[name] = np.full(nsteps + 1, np.nan)

        for name, value in state.items():
            output[name][i + 1] = value
        for name in names:
            output[name][i + 1] = diag[name]

    ds = xr.Dataset(
        {name: ("time", values) for name, values in output.items()},
        coords={"time": np.arange(nsteps + 1) * dt / 86400},
        attrs={"model": model.__name__.split(".")[-1], "dt_seconds": dt,
               "dt_npzd_seconds": params["dt_npzd"]},
    )
    ds.time.attrs["units"] = "days"
    for name in state:
        ds[name].attrs["kind"] = "tracer"
    for name in names:
        ds[name].attrs["kind"] = "diagnostic"
    return ds

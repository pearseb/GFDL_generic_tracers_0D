"""Time integration for a single wet cell."""


def run(model, tracers, env, params, dt, nsteps, diagnostics="all", *, carbonate=False):
    """Advance nsteps of dt seconds. Array forcing is indexed by interval."""
    import numpy as np
    import xarray as xr
    from . import mocsy

    if dt <= 0 or nsteps < 1:
        raise ValueError("dt must be positive and nsteps must be at least one")

    state = tracers.copy()
    output = {name: np.full(nsteps + 1, np.nan) for name in state}
    for name, value in state.items():
        output[name][0] = value

    # Chemistry is a state diagnostic, including at time zero and the final row.
    if carbonate:
        for name in mocsy.units:
            output[name] = np.empty(nsteps + 1)

    for i in range(nsteps):
        forcing = {name: value if np.isscalar(value) else float(value[i])
                   for name, value in env.items()}
        if carbonate:
            carbon = mocsy.chemistry(state, forcing, params)
            for name, value in carbon.items():
                output[name][i] = value
            for name in ("co2_star", "co3", "htotal", "omega_ara", "omega_cal"):
                forcing["w_" + name] = carbon[name]

        state, diag = model.step(state, forcing, params, dt)
        if carbonate and "hco3" in diag:
            # WOMBAT also estimates bicarbonate during the reaction substeps.
            diag["local_hco3"] = diag.pop("hco3")

        if i == 0:
            names = list(diag) if diagnostics == "all" else list(diagnostics)
            if carbonate:
                names = [name for name in names if name not in mocsy.units]
            for name in names:
                if name in state:
                    raise ValueError(f"{name} is already recorded as a tracer")
                output[name] = np.full(nsteps + 1, np.nan)

        for name, value in state.items():
            output[name][i + 1] = value
        for name in names:
            output[name][i + 1] = diag[name]

    if carbonate:
        for name, value in mocsy.chemistry(state, forcing, params).items():
            output[name][-1] = value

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
    if carbonate:
        ds.attrs["carbonate_solver"] = "ACCESS-NRI/mocsy"
        for name, unit in mocsy.units.items():
            ds[name].attrs.update(kind="carbonate", units=unit)
        ds.ph.attrs["long_name"] = "pH on the total scale"
    return ds

# wombat0d

Generate readable Python for the local ecosystem reactions in WOMBAT-lite,
WOMBAT-mid and WOMBAT-full. The converter and generated steps use Python 3.10+ and its
standard library. Run from the project root with a trusted local checkout of
[ACCESS-NRI/GFDL-generic-tracers](https://github.com/ACCESS-NRI/GFDL-generic-tracers).

## Run a box experiment

Place the two checkouts side by side. From this repository run

```sh
python -m pip install -r requirements.txt
jupyter lab run_wombat.ipynb
```

[run_wombat.ipynb](run_wombat.ipynb) generates missing modules and runs a
seven-day WOMBAT-full example. Edit the source path if needed. Change
`model = full` to `mid` or `lite` and rerun from section 1. The example
includes plots and optional NetCDF export.

The shared `run(model, tracers, env, params, dt, nsteps, diagnostics="all")`
returns an xarray Dataset with time in days. Pass a list to keep selected
diagnostics or an empty list for tracers only. Each forcing is a scalar or
an array of nsteps values. Row zero stores the initial state with undefined
diagnostics. Later rows pair each end state with the preceding interval.

## Generate and test from the terminal

```sh
python convert.py ../GFDL-generic-tracers
python -m unittest -v
```

The source argument can also point directly to generic_tracers. Regenerate
after changing branches or editing Fortran. Restart a running notebook kernel
after regenerating. Generated modules are ignored by Git. Each records the
source file's SHA256. Use --output to write to a separate directory for comparison.

## One local timestep

```python
from wombat0d import lite
from test_convert import initial, env  # synthetic example only

state = initial(lite)
params = lite.params.copy()
params['dt_npzd'] = 900.
for i in range(48):
    state, diag = lite.step(state, env, params, dt=1800.)
print(state['phy'], diag['npp3d'])
```

The tracer dictionary is a zero template in native units. Supply appropriate
initial concentrations. Parameter keys retain registration spelling. The
optional dicr tracer requires an initial value when do_tracer_dicr is enabled.
Preformed dicp passes through unchanged. Sediment inventories are listed separately.

Inspect lite.required_inputs or the corresponding mid or full list.
The w_ prefix denotes a WOMBAT field, tr_ a tracer and unprefixed names local
variables in generated equations. Supply temperature, salinity, mixed layer
depth, grid depths, local and mixed-layer light, and carbonate fields as used
at the start of the Fortran ecosystem loop. Use the same native units and
depth conventions. The synthetic inputs only exercise the code.

## Scientific scope

The converter reads registrations, selected setup equations, field resets
and the inner spatial loop up to the elemental budget checks. It applies
ecosystem subcycling to a single wet cell. Returned diagnostics include
intermediate fields and the timestep means of accumulated production and
iron rates. Other fields generally reflect the last substep.

Light attenuation, carbonate chemistry, transport, coupling, sediment processes,
and post-loop tracer changes remain outside this prototype.
Holding optical and carbonate fields fixed suppresses their feedbacks.

Tests cover execution, subcycling and light response. Comparison with compiled
Fortran is outstanding. Review diffs after upstream changes, especially new
control flow, array indexing, integer arithmetic, precision and conditional
initialisation. The translator targets these three files and assumes their
current loop structure. It does not implement general Fortran semantics.

## Tracers and tendency terms

```python
updated, diag = lite.step(state, env, params, dt=1800.)
print(updated["fe"], diag["zooexcrphyfe"])
print(diag["fe_p_expl"], diag["fe_k_loss"])
```

The first dictionary contains end-of-step tracer concentrations. The second
includes WOMBAT fields and named local variables that feed tracer updates,
including indirect dependencies. The converter follows assignments, so new
local terms enter the output on regeneration. Parameters and environmental
inputs remain in their input dictionaries. A local name that collides with
a WOMBAT diagnostic gets the prefix `local_`.

Local values reflect the last assignment in the step. A local that never ran
is NaN. For shared `p_expl` and `k_loss` use the tracer-specific snapshots
(e.g. `phy_p_expl` and `fe_k_loss`). The unqualified names retain only the
last calculation. To reconstruct a budget over multiple ecosystem substeps,
record each substep separately. Only the existing accumulated rates such
as `npp3d` are timestep means.

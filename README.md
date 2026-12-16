# wombat0d

Generate readable Python for the local ecosystem reactions in WOMBAT-lite,
WOMBAT-mid and WOMBAT-full. This prototype uses only Python 3.10+ and its
standard library. Run from the project root with a trusted local checkout of
[ACCESS-NRI/GFDL-generic-tracers](https://github.com/ACCESS-NRI/GFDL-generic-tracers).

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
post-loop tracer changes and the notebook driver remain outside this prototype.
Holding optical and carbonate fields fixed suppresses their feedbacks.

Tests cover execution, subcycling and light response. Comparison with compiled
Fortran is outstanding. Review diffs after upstream changes, especially new
control flow, array indexing, integer arithmetic, precision and conditional
initialisation. The translator targets these three files and assumes their
current loop structure. It does not implement general Fortran semantics.

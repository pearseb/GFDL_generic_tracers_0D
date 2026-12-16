# wombat0d

Generate readable Python for the local ecosystem reactions in WOMBAT-lite,
WOMBAT-mid and WOMBAT-full. The converter and generated steps use Python 3.10+ and its
standard library. Run from the project root with a trusted local checkout of
[ACCESS-NRI/GFDL-generic-tracers](https://github.com/ACCESS-NRI/GFDL-generic-tracers).

## Run a box experiment

Place this repository, GFDL-generic-tracers and mocsy side by side.
Install GNU Fortran (tested with gfortran 14 on Linux). From this repository run

```sh
git clone --branch gtracers https://github.com/ACCESS-NRI/mocsy.git ../mocsy
python -m pip install -r requirements.txt
python -m wombat0d.mocsy ../mocsy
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
reaction rates. Later rows pair each end state with the preceding interval.

## Carbonate chemistry

The notebook uses `run(..., carbonate=True)`. The default for existing Python
scripts remains `carbonate=False` with prescribed fields. Direct `model.step`
calls still take five prescribed fields. The optional solver calls the actual
[ACCESS-NRI MOCSY source](https://github.com/ACCESS-NRI/mocsy/tree/ff8fe8cfe76e0a27a439972b4885e2782a0d579a)
through a small Fortran interface. The notebook builds the library if absent.
After changing MOCSY, rerun the build command and restart the kernel. Set
`FC` to a GNU Fortran executable if needed.

```python
from wombat0d import mocsy

carbon = mocsy.calculate(temp=8., salt=34.5, depth=10., dic=2150e-6,
                         alk=2300e-6, sil=15e-6, phos=25e-6/16)
print(carbon["ph"], carbon["pco2"], carbon["omega_ara"])
```

Following [the FMS defaults](https://github.com/ACCESS-NRI/GFDL-generic-tracers/blob/main/generic_tracers/FMS_ocmip2_co2calc.F90),
the interface uses potential temperature, practical salinity, concentrations
in mol/kg (alkalinity in eq/kg), depth in metres, L10 boron, M10 dissociation
constants, DG fluoride and in situ gas corrections. pCO₂ and fCO₂ are in
µatm at depth. Latitude defaults to 30°N and atmospheric pressure to 1 atm.
The driver uses w_zw, NO₃/16 for phosphate, and sil or lite's sio2_surf.

The solver runs before each outer step. CO₂*, carbonate, total hydrogen
and both saturation states feed the reactions throughout its substeps.
All 13 carbonate variables are retained even with a reduced reaction list.
Each row uses that state's concentrations and the upcoming forcing. The
final state uses the last forcing. MOCSY bicarbonate is hco3. The original
reaction estimate is local_hco3 in dynamic mode. Carbonate speciation
does not itself change DIC or alkalinity or introduce air–sea exchange.

The reference test uses a direct call to vars. Its three carbon species sum
to about 0.00019 µmol/kg above the supplied 2150 µmol/kg DIC. We retain the
solver values without renormalising them.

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

Light attenuation, transport, coupling, sediment processes,
and post-loop tracer changes remain outside this prototype.
Light is prescribed. Carbonate chemistry is dynamic in the notebook.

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

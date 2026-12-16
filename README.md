# WOMBAT in a single box

Run WOMBAT-lite, mid or full in one water parcel. The [notebook](run_wombat.ipynb)
starts with a seven-day WOMBAT-full experiment, a day–night light cycle and
dynamic carbonate chemistry. The initial conditions are synthetic.

## Quick start

### 1. Install the tools

Use Git, Python 3.10+ with `venv` and GNU Fortran. If needed, install them
with the command for your platform.

- **Ubuntu 22.04+** — `sudo apt update && sudo apt install git python3 python3-venv gfortran`
- **macOS with Homebrew** — `brew install git python gcc`

Tested on Linux with Python 3.12 and gfortran 14.

### 2. Download the three repositories and install Python packages

Start in a parent directory for all three repositories. Skip existing clones
and check that MOCSY is on `gtracers`.

```sh
git clone https://github.com/pearseb/GFDL_generic_tracers_0D.git
git clone https://github.com/ACCESS-NRI/GFDL-generic-tracers.git
git clone --branch gtracers https://github.com/ACCESS-NRI/mocsy.git

python3 -m venv .venv-wombat
source .venv-wombat/bin/activate
cd GFDL_generic_tracers_0D
python -m pip install -r requirements.txt
```

### 3. Run the example

```sh
python convert.py ../GFDL-generic-tracers
python -m wombat0d.mocsy ../mocsy
jupyter lab run_wombat.ipynb
```

In JupyterLab choose **Run → Run All Cells**. If prompted, use the Python
kernel from `.venv-wombat`. Section 5 should show an xarray dataset named
`ds` with **337 time points** (the initial state and 336 half-hour steps).
Section 8 writes `wombat_full.nc`, `wombat_mid.nc` or `wombat_lite.nc`
automatically. Change the output name before rerunning to keep an older file.

Open [plot_wombat.ipynb](plot_wombat.ipynb) and run all cells. It selects
the newest `wombat_*.nc` in the working directory. Set `file` explicitly to
choose another run. Use `diagnostics = 'all'` for complete plots. The notebook
covers all tracers, carbonate chemistry, plankton rates and quotas, detrital
sources and losses, and the microbial loop where represented.

The run notebook saves diagnostic sinking speeds (m/day) and grazer carbon
ingestion and assimilation fractions. Regenerate old output to include these
fields. [sinking.py](wombat0d/sinking.py) implements the post-reaction
Fortran speed calculations separately from the converter. It assumes the
box supplies the surface biomass and local particle composition. Speeds do
not remove material. Review these equations if upstream sinking changes.

**Next session** — From inside `GFDL_generic_tracers_0D`, run these two commands.

```sh
source ../.venv-wombat/bin/activate
jupyter lab run_wombat.ipynb
```

## Configure an experiment

| Notebook section | What to change |
| --- | --- |
| 1. Model and duration | Set `model = lite`, `mid` or `full`. Set `dt` in seconds and `nsteps` in intervals. |
| 2. Tracers | Edit `initial` in mol/kg, with alkalinity in eq/kg. Each model selects its own tracers. |
| 3. Forcing | Supply constants or arrays of length `nsteps`. Light is prescribed at the cell and mixed-layer scales. |
| 4. Parameters | Override the copied Fortran defaults in `params`. Parameter keys are case-sensitive. |
| 5. Output | Use `'all'`, a list of reaction diagnostics or `[]`. Tracers and dynamic carbonate variables are always saved. |

Rerun from the first edited cell through the end. Changing models requires
rerunning from section 1 to refresh the tracers and parameters.

## Read the output

`run()` advances the state and returns an xarray Dataset. Time is in days.
The notebook enables `carbonate=True`. The Python API defaults to prescribed
chemistry for existing scripts.

```python
# With the inputs defined in notebook sections 1–4
ds = run(model, tracers, env, params, dt, nsteps,
         diagnostics=['npp3d', 'zooexcrphyfe'], carbonate=True)
ds[['fe', 'ph', 'pco2']].isel(time=[0, -1]).to_dataframe()
```

- Tracers are concentrations at the saved time. Reaction diagnostics at day
  zero are undefined. Later rows describe the preceding interval.
- Accumulated rates such as `npp3d` are interval means. Local terms such as
  `zooexcrphyfe` retain their last assignment. A local that never ran is NaN.
  To inspect each substep, run with `dt = params['dt_npzd']` and adjust the
  forcing and step count. This also refreshes carbonate chemistry more often.
- The converter follows dependencies in tracer updates. A local that shares
  a WOMBAT diagnostic name gets a `local_` prefix. Use `fe_p_expl` and
  `fe_k_loss` for iron because other tracers reuse `p_expl` and `k_loss`.

For a single step, `updated, diag = model.step(tracers, env, params, dt)`
returns two dictionaries. This lower-level call requires all entries in
`model.required_inputs`, including five prescribed carbonate fields.
See [test_convert.py](test_convert.py) for a complete example.

## Carbonate chemistry

[The Python interface](wombat0d/mocsy.py) calls the compiled
[ACCESS-NRI MOCSY solver](https://github.com/ACCESS-NRI/mocsy/tree/ff8fe8cfe76e0a27a439972b4885e2782a0d579a)
before each outer step. CO₂*, carbonate, total hydrogen and both saturation
states feed the ecosystem substeps. The solver uses the current state and
upcoming forcing. The last row uses the final interval's forcing.

```python
from wombat0d import mocsy

carbon = mocsy.calculate(temp=8., salt=34.5, depth=10., dic=2150e-6,
                         alk=2300e-6, sil=15e-6, phos=25e-6/16)
print(carbon['ph'], carbon['pco2'], carbon['omega_ara'])
```

The [FMS defaults](https://github.com/ACCESS-NRI/GFDL-generic-tracers/blob/main/generic_tracers/FMS_ocmip2_co2calc.F90)
use potential temperature, practical salinity, L10 boron, M10 dissociation
constants, DG fluoride and in situ gas corrections. See notebook section 7
for phosphate, silicate, depth and output conventions.

The reference case gives pH ≈ 7.993 and pCO₂ ≈ 463.8 µatm. MOCSY's three
carbon species sum to about 0.00019 µmol/kg above the supplied DIC here.
The interface preserves these values.

## Update or troubleshoot

Run commands from this repository with the environment active.

| Situation | Action |
| --- | --- |
| Changed WOMBAT Fortran or switched branches | Run `python convert.py ../GFDL-generic-tracers`. Restart the kernel and run all cells. |
| Changed MOCSY or moved to another machine | Run `python -m wombat0d.mocsy ../mocsy`. Restart the kernel. |
| Different checkout locations | Replace the paths in the commands and the notebook setup cell. |
| Compiler has a versioned name | Set `export FC=gfortran-14` using the executable installed on your system before building. |
| Import fails | Check the working directory and kernel with `Path.cwd()` and `sys.executable` in the notebook. |
| Check the installation | Run `python -m unittest -v` after generation and compilation. MOCSY tests skip if the library is absent. |

The notebook generates missing files automatically. It does not detect
upstream edits. Generated Python modules record the Fortran source SHA256
and are ignored by Git. Use `convert.py --output` with another directory to
compare versions. Save the three Git revisions with your experiment.

## Scientific scope

The converter translates local ecosystem reactions and subcycling for one
wet cell. It omits vertical light attenuation, transport, sediment exchange,
air–sea fluxes and post-loop tracer adjustments. Optional `dicr` requires an
initial value when enabled. Preformed `dicp` passes through unchanged.

Tests cover execution, subcycling, forcing, output and a standalone MOCSY
reference case. Numerical equivalence of the complete ecosystem with compiled
WOMBAT remains unverified. Review generated equations after changes to
upstream control flow, indexing, precision or conditional initialisation.

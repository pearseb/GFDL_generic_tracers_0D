"""Single-cell carbonate chemistry using ACCESS-NRI/mocsy (gtracers)."""

import ctypes as ct
from functools import cache
from math import isfinite
import os
from pathlib import Path
import subprocess
import tempfile

library = Path(__file__).with_name("_mocsy_box.so")

# Output order of mocsy_vars.vars, followed by derived total hydrogen.
units = {
    "ph": "1", "pco2": "uatm", "fco2": "uatm",
    "co2_star": "mol kg-1", "hco3": "mol kg-1", "co3": "mol kg-1",
    "omega_ara": "1", "omega_cal": "1", "revelle": "1",
    "rho_sw": "kg m-3", "pressure": "dbar", "temp_insitu": "degC",
    "htotal": "mol kg-1",
}


def build(checkout):
    """Compile the solver once, using the double-precision ACCESS sources."""
    src = Path(checkout).resolve() / "src"
    modules = ("DNAD singledouble sw_adtg sw_ptmp sw_temp p80 phsolvers "
               "rho constants varsolver vars").split()
    sources = [src / f"mocsy_{name}.F90" for name in modules]
    if not sources[0].exists():
        raise FileNotFoundError(f"Expected ACCESS-NRI/mocsy (gtracers) in {src.parent}")
    with tempfile.TemporaryDirectory(dir=library.parent) as tmp:
        target = Path(tmp) / library.name
        subprocess.run([os.environ.get("FC", "gfortran"), "-O2", "-shared", "-fPIC",
                        "-DUSE_PRECISION=2", "-ffree-line-length-none", "-fno-range-check",
                        *sources, Path(__file__).with_name("mocsy_box.f90").resolve(),
                        "-o", target], cwd=tmp, check=True)
        target.replace(library)


@cache
def _solver():
    if not library.exists():
        raise FileNotFoundError("Build with python -m wombat0d.mocsy ../mocsy first")
    solve = ct.CDLL(str(library)).mocsy_box
    solve.argtypes = [ct.POINTER(ct.c_double), ct.POINTER(ct.c_double)]
    solve.restype = None
    return solve


def calculate(*, temp, salt, alk, dic, sil, phos, depth, lat=30., patm=1.):
    """Potential temperature (°C), practical salinity, eq/kg, mol/kg, m, °N, atm."""
    # Match the default bounds in FMS_ocmip2_co2calc.
    species = [min(max(x, 1.e-10), 4.) for x in (alk, dic, sil, phos)]
    sal = min(max(salt, alk * 84., 1.e-10), 200.)
    x = (ct.c_double * 9)(max(temp, -2.), sal, *species, patm, depth, lat)
    y = (ct.c_double * 12)()
    _solver()(x, y)
    if any(not isfinite(v) or abs(v) >= 1.e19 for v in y):
        raise ValueError("MOCSY returned missing carbonate chemistry. Check inputs and units.")
    return dict(zip(units, [*y, 10.**(-y[0])], strict=True))


def chemistry(state, env, params):
    """Inputs used in generic_WOMBAT*_update_from_source."""
    return calculate(temp=env["temp"], salt=env["salt"], depth=env["w_zw"],
                     alk=state["alk"], dic=state["dic"], phos=state["no3"] / 16.,
                     sil=state["sil"] if "sil" in state else params["sio2_surf"],
                     lat=env.get("lat", 30.), patm=env.get("patm", 1.))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    build(parser.parse_args().checkout)

"""Diagnostic settling speeds from generic_WOMBAT*_update_from_source.

The surface community and local particle inventories belong to the same box.
This calculation does not transport or remove material.
"""
import numpy as np


def viscosity(t, salt, depth):
    """WOMBAT-mid/full seawater viscosity (Pa s), with pressure correction."""
    s = salt * 1e-3
    a = 1.541 + 1.998e-2*t - 9.52e-5*t**2
    b = 7.974 - 7.561e-2*t + 4.724e-4*t**2
    rho = (999.842594 + 6.793952e-2*t - 9.095290e-3*t**2
           + 1.001685e-4*t**3 - 1.120083e-6*t**4 + 6.536332e-9*t**5)
    r = rho / (1 - 9.81*1025*depth*1e-6/2200) / 322
    theta = (t + 273.15) / 647.096
    u = 1 / theta
    mu0 = 100*np.sqrt(theta) / (1.67752 + 2.20462*u + 0.6366564*u**2 - 0.241605*u**3)

    # Rows indexed by density power j, columns by temperature power i.
    coeff = [
        [0.520094, 0.0850895, -1.08374, -0.289555],
        [0.222531, 0.999115, 1.88797, 1.26613, 0, 0.120573],
        [-0.281378, -0.906851, -0.772479, -0.489837, -0.257040],
        [0.161913, 0.257399], [-0.0325372, 0, 0, 0.0698452],
        [0, 0, 0, 0, 0.00872102], [0, 0, 0, -0.00435673, 0, -0.000593264],
    ]
    poly = sum(h*(u-1)**i*(r-1)**j for j, row in enumerate(coeff)
               for i, h in enumerate(row) if h)
    return (1 + a*s + b*s*s) * mu0 * np.exp(r*poly) * 1e-6


def speeds(ds, env, p):
    """Return downwards speeds in m/day at each saved state."""
    def forcing(key):
        values = np.asarray(env[key])
        # Row zero uses the first forcing. Later states use the interval just completed.
        return values if values.ndim == 0 else np.r_[values[0], values]

    scale = 1000 * p['Rho_0']
    if 'det' in ds:
        excess = np.maximum(0, ds.phy.values*scale - p['phybiot'])
        pic = np.maximum(0, ds.caco3.values)
        speed = p['wdetbio'] * excess**0.21
        speed += 10/86400 * pic / (np.maximum(0, ds.det.values) + pic + 1e-30)
        speed += np.maximum(0, forcing('w_zw') / 5000 * (p['wdetmax'] - speed))
        return {'wdet': speed * 86400}

    mu = 1e-3
    if p['do_viscous_sinking']:
        mu = viscosity(forcing('temp'), forcing('salt'), forcing('w_zm'))

    def pool(key):
        return np.maximum(ds[key].values, 1e-30) * scale

    def rubey(det, alg, grazer, mineral, mineral_mass, mineral_rho):
        x, y = pool(alg), pool(grazer)
        ra = p[alg+'rad0'] * x**0.217 * 0.62e-6
        rg = p[grazer+'rad0'] * (y**0.355 * 0.62e-6 if grazer == 'zoo' else y**0.33 * 0.5e-6)
        radius = np.clip((ra*x + rg*y) / (x+y), 1e-6, 1e-3)
        organic = pool(det) * 30e-6
        ballast = pool(mineral) * mineral_mass * 1e-6
        density = (organic + ballast) / (organic/p['detrho'] + ballast/mineral_rho)
        density = np.where(organic + ballast > 1e-30, density, p['detrho'])
        phi = p[det+'phi']
        bulk = (1-phi)*density + phi*1025
        root = np.sqrt(4/3 * 9.8 * 1025 * (bulk-1025) * radius**3 + 9*mu**2)
        return 86400 * (root - 3*mu) / (1025 * radius)

    return {'wsdet': rubey('sdet', 'phy', 'zoo', 'caco3', 100, p['caco3rho']),
            'wldet': rubey('ldet', 'dia', 'mes', 'ldetsi', 60, p['bsirho'])}

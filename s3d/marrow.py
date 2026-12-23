"""Shared bone-marrow set: a bone segment cut open lengthwise, trabeculae, a sinusoid, and a crowd of marrow cells."""
import math, numpy as np
import kit
from kit import mat

def build(seed=3, n_cells=260):
    rng = np.random.default_rng(seed)
    out = {}
    L, R = 7.0, 2.2
    # cortical shell (half cylinder, cut open toward the camera at -y)
    V = kit.Vessel('cortex', -L / 2, L / 2, R, [('cort', 0.45, (0.95, 0.92, 0.84), 0.75)], th0=-0.62 * math.pi, th1=0.62 * math.pi, nx=60, nth=60)
    V.update(lambda TH, X: np.zeros_like(X))
    for o in V.objs:
        o.rotation_euler = (0, math.pi / 2, 0)                      # bone axis vertical (z)
    out['cortex'] = V
    # trabeculae: struts inside the shell
    tm = mat('m_trab', (0.96, 0.90, 0.78), 0.7)
    trab = []
    for k in range(34):
        a = rng.uniform(0, math.pi); z = rng.uniform(-L / 2 + 0.3, L / 2 - 0.3)
        p0 = np.array([R * 0.95 * math.cos(a), R * 0.95 * math.sin(a), z])
        p1 = p0 + rng.normal(0, 1.0, 3) * np.array([1.0, 0.6, 0.8]); p1[1] = abs(p1[1]) * 0.8; p1 = p1 * np.array([0.9, 0.9, 1])
        rr = np.linalg.norm(p1[:2]); p1[:2] *= min(1, (R * 0.9) / max(rr, 1e-3))
        P = [p0 * (1 - u) + p1 * u + np.array([0, 0, 0.2 * math.sin(u * 3)]) for u in np.linspace(0, 1, 14)]
        me = kit.tube_mesh(f'tb{k}', P, 0.10 + 0.05 * rng.random(), 10); me.materials.append(tm)
        trab.append(dict(ob=kit.instance(f'trab{k}', me), mid=np.mean(P, 0)))
    out['trab'] = trab
    # sinusoid: a vessel snaking up the middle-back
    sp = np.array([(0.4 * math.sin(z * 0.9), 1.0 + 0.2 * math.cos(z), z) for z in np.linspace(-L / 2 - 0.5, L / 2 + 0.5, 50)])
    sm = kit.tube_mesh('sinus', sp, 0.42, 18); sm.materials.append(mat('m_sinus', (0.66, 0.10, 0.12), 0.4, coat=0.3)); out['sinus'] = (kit.instance('sinusoid', sm), sp)
    # cell positions: fill the half cylinder
    pos = []
    while len(pos) < n_cells:
        p = np.array([rng.uniform(-R, R), rng.uniform(-0.2, R), rng.uniform(-L / 2 + 0.2, L / 2 - 0.2)])
        if np.hypot(p[0], p[1]) < R - 0.35 and p[1] > -0.1:
            pos.append(p)
    out['pos'] = np.array(pos); out['rng'] = rng; out['L'] = L; out['R'] = R
    return out


def cell_mesh(name, r, col, nuc_col=None, nuc=0.6, emis=0.0, ecc=0.0):
    """round cell with a visible nucleus bulge (nucleus as a second sphere poking through on one side)"""
    me = kit.blob_mesh(name, r, 0.06, seed=len(name), nu=24, nv=14)
    me.materials.append(mat('m_' + name, col, 0.45, emis=col, estr=emis, coat=0.3))
    if nuc_col is None:
        return me, None
    nm = kit.sphere_mesh(name + '_n', r * nuc, 20, 12); nm.materials.append(mat('m_' + name + '_n', nuc_col, 0.4, coat=0.2))
    return me, nm

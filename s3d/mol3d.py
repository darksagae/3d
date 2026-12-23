"""PDB -> smooth molecular surface meshes (Gaussian density + marching cubes), one per chain, plus ligand ball-and-stick."""
import numpy as np, math
from skimage.measure import marching_cubes
from scipy.ndimage import gaussian_filter

VDW = {'C': 1.7, 'N': 1.55, 'O': 1.52, 'S': 1.8, 'P': 1.8, 'H': 1.1, 'MG': 1.73, 'F': 1.47, 'CL': 1.75}
CPK = {'C': (0.42, 0.45, 0.50), 'O': (0.92, 0.16, 0.14), 'N': (0.25, 0.42, 1.0), 'S': (1.0, 0.85, 0.2), 'P': (1.0, 0.55, 0.1),
       'F': (0.5, 1.0, 0.5), 'CL': (0.3, 0.9, 0.3), 'MG': (0.4, 1.0, 0.4), 'H': (0.95, 0.95, 0.95)}


def parse(path, chains=None, het=False, resn=None):
    out = []
    for ln in open(path):
        if ln.startswith('ENDMDL'):
            break
        rec = ln[:6].strip()
        if rec not in ('ATOM', 'HETATM') or ln[16] not in ' A':
            continue
        rn = ln[17:20].strip()
        if rn == 'HOH':
            continue
        is_het = rec == 'HETATM'
        if resn is not None:
            if rn not in resn:
                continue
        elif is_het != het:
            continue
        if chains and ln[21] not in chains:
            continue
        el = (ln[76:78].strip() or ln[12:16].strip()[0]).upper()
        out.append(dict(p=(float(ln[30:38]), float(ln[38:46]), float(ln[46:54])), el=el, ch=ln[21], res=int(ln[22:26] or 0), rn=rn, name=ln[12:16].strip()))
    return out


def surface(atoms, spacing=0.9, blur=1.25, level=0.32, pad=6.0):
    """returns verts (Å), faces of a smooth 'blobby' surface"""
    P = np.array([a['p'] for a in atoms]); r = np.array([VDW.get(a['el'], 1.7) for a in atoms])
    lo = P.min(0) - pad; hi = P.max(0) + pad
    shape = np.ceil((hi - lo) / spacing).astype(int) + 1
    G = np.zeros(shape, np.float32)
    idx = np.round((P - lo) / spacing).astype(int)
    np.add.at(G, tuple(idx.T), (r / 1.7) ** 3)
    G = gaussian_filter(G, blur / spacing * 1.0)
    G /= G.max() / 1.0
    v, f, n, _ = marching_cubes(G, level * G.max() * 0.12 / 0.32 if False else np.percentile(G[G > 0], 0) + level * 0.1, spacing=(spacing,) * 3)
    return v + lo, f


def surface_iso(atoms, spacing=0.8, sigma=1.6, iso=0.5):
    """sum of gaussians at each atom (radius-scaled); iso 0.5 ~ vdW-ish blobby surface"""
    P = np.array([a['p'] for a in atoms]); r = np.array([VDW.get(a['el'], 1.7) for a in atoms])
    lo = P.min(0) - 6; hi = P.max(0) + 6
    shape = np.ceil((hi - lo) / spacing).astype(int) + 1
    G = np.zeros(shape, np.float32)
    idx = np.round((P - lo) / spacing).astype(int)
    np.add.at(G, tuple(idx.T), 1.0)
    G = gaussian_filter(G, sigma / spacing)
    # normalise so a single isolated atom peaks at 1
    one = np.zeros((41, 41, 41), np.float32); one[20, 20, 20] = 1; pk = gaussian_filter(one, sigma / spacing).max()
    G /= pk
    v, f, _, _ = marching_cubes(G, iso, spacing=(spacing,) * 3)
    return (v + lo).astype(np.float32), f.astype(np.int32)


def bonds(atoms, maxd=1.9):
    P = np.array([a['p'] for a in atoms]); out = []
    for i in range(len(P)):
        d = np.linalg.norm(P[i + 1:] - P[i], axis=1)
        for j in np.where(d < maxd)[0]:
            out.append((i, i + 1 + j))
    return out

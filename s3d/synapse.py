"""Shared chemical-synapse set: cut-open presynaptic bouton with vesicles, cleft, postsynaptic membrane with receptors."""
import math, numpy as np
import kit
from kit import mat


def build(prefix, col_bouton=(0.80, 0.70, 0.90), col_post=(0.90, 0.78, 0.70), col_rec=(0.45, 0.75, 1.0), n_ves=26, seed=1):
    rng = np.random.default_rng(seed)
    out = {}
    # bouton: hemisphere-ish dome above the cleft, cut open toward the camera (-y)
    me = kit.blob_mesh(prefix + 'bout', 1.0, 0.03, seed=seed, nu=72, nv=40, squash=(3.2, 2.4, 2.6))
    V = np.array([v.co[:] for v in me.vertices]) + np.array([0, 0, 3.0]); F = [p.vertices[:] for p in me.polygons]
    keep = [f for f in F if not (V[list(f)].mean(0)[1] < -0.3) and V[list(f)].mean(0)[2] > 0.75]
    out['bouton'] = kit.mesh_obj(prefix + 'bouton', V, keep, mat('m_' + prefix + 'bout', col_bouton, 0.5, coat=0.2))
    # postsynaptic membrane: a gently curved slab under the cleft
    gx, gy = np.meshgrid(np.linspace(-4.5, 4.5, 60), np.linspace(-0.2, 3.5, 30), indexing='ij')
    Vp = np.stack([gx, gy, -0.3 - 0.05 * gx ** 2], -1).reshape(-1, 3)
    out['post'] = kit.mesh_obj(prefix + 'post', Vp, kit.grid_faces(60, 30), mat('m_' + prefix + 'post', col_post, 0.5))
    # receptors: little cups on the postsynaptic surface
    rme = kit.blob_mesh(prefix + 'rec', 0.28, 0.1, seed=3, nu=20, nv=12, squash=(1, 1, 1.4)); rme.materials.append(mat('m_' + prefix + 'rec', col_rec, 0.4, emis=col_rec, estr=0.0))
    recs = []
    for x in np.linspace(-2.4, 2.4, 7):
        for y in (0.3, 1.3):
            recs.append(kit.instance(f'{prefix}r{len(recs)}', rme, (x, y, -0.3 - 0.05 * x * x + 0.25)))
    out['recs'] = recs; out['rec_mat'] = rme.materials[0]
    # vesicles inside the bouton
    vme = kit.sphere_mesh(prefix + 'ves', 0.32, 20, 12); vme.materials.append(mat('m_' + prefix + 'ves', (0.95, 0.92, 0.98), 0.3, coat=0.4))
    ves = []
    while len(ves) < n_ves:
        p = np.array([rng.uniform(-2.4, 2.4), rng.uniform(-0.1, 1.8), rng.uniform(1.4, 4.6)])
        if ((p[0] / 2.9) ** 2 + (p[1] / 2.1) ** 2 + ((p[2] - 3.0) / 2.2) ** 2) < 0.85:
            ves.append(dict(ob=kit.instance(f'{prefix}v{len(ves)}', vme, tuple(p)), p=p))
    out['ves'] = ves
    out['rng'] = rng
    return out

"""Shared pieces for the sickle-cell pilot: translucent membrane, red cell <-> sickle morph, HbS fibres, real haemoglobin surfaces."""
import math, numpy as np, bpy
import kit, mol3d
from kit import mat, ramp, ease
PD = '/home/claude/s3d/pdb/'
RED, DARK, YEL = (0.86, 0.07, 0.06), (0.40, 0.05, 0.12), (1.0, 0.80, 0.22)


def glass(name, col, rough=0.18, trans=0.85, ior=1.12, alpha=1.0):
    m = mat(name, col, rough, coat=0.35); P = m.node_tree.nodes['Principled BSDF']
    P.inputs['Transmission Weight'].default_value = trans; P.inputs['IOR'].default_value = ior
    return m


def cell_grid(nu=72, nv=40):
    """unit red cell: (V, F) with parameter arrays kept so the same topology can morph"""
    th = np.linspace(0, 2 * np.pi, nu, endpoint=False)
    a = np.linspace(0, np.pi, nv)                       # 0 = top centre, pi = bottom centre
    rr = np.sin(a) ** 0.9; sg = np.sign(np.cos(a)); x = np.clip(rr, 0, 1)
    h = 0.5 * np.sqrt(np.clip(1 - x * x, 0, 1)) * (0.21 + 2.0 * x * x - 1.12 * x ** 4) * 1.15
    X = np.array([[rr[j] * math.cos(t), rr[j] * math.sin(t), sg[j] * h[j]] for t in th for j in range(nv)])
    F = kit.grid_faces(nu, nv, wrap_u=True)
    return X, F


def sickled(X, k, L=1.55, W=0.42, bend=0.62, tz=0.30):
    """k: 0 disc -> 1 sickle. Works on points of the unit disc cell."""
    x, y, z = X[:, 0], X[:, 1], X[:, 2]
    s = np.clip(np.abs(x), 0, 1); taper = np.clip(1 - s ** 2.2, 0, 1) ** 0.75
    d = np.sqrt(np.clip(1 - x * x, 1e-4, 1)); yn = y / np.maximum(d, 0.06); yn = np.clip(yn, -1, 1)
    r = np.sqrt(np.clip(1 - yn * yn, 0, 1))
    S = np.column_stack([L * x, W * taper * yn + bend * (x * x - 0.35), np.sign(z) * tz * taper * r])
    return X * (1 - k) + S * k


def fibre_paths(n=26, seed=3, L=1.42, W=0.30, tz=0.17):
    """fibres laid along the long axis of the (sickled) cell; returned as functions of k and growth"""
    rng = np.random.default_rng(seed); out = []
    while len(out) < n:
        a, b = rng.uniform(-1, 1, 2)
        if a * a + b * b < 1:
            out.append((a, b, rng.uniform(-0.25, 0.25), rng.uniform(0.6, 1.0), rng.uniform(0, 1)))
    return out


def fibre_pts(p, k, g, L=1.42, W=0.30, tz=0.17, bend=0.62, m=22):
    a, b, c, ln, _ = p
    u = np.linspace(max(-0.97, c - ln * g), min(0.97, c + ln * g), m)
    tap = np.clip(1 - np.abs(u) ** 2.2, 0, 1) ** 0.75
    kk = max(k, 0.0); Lx = 0.80 * (1 - kk) + L * kk
    return np.column_stack([Lx * u, (W * (1 - 0.0 * kk)) * a * tap + kk * bend * (u * u - 0.35), tz * b * tap * (0.8 + 0.2 * kk)])


def tube_vf(path, r, nth=8):
    me = kit.tube_mesh('_t', path, r, nth); V = np.array([v.co[:] for v in me.vertices]); F = [tuple(p.vertices[:]) for p in me.polygons]
    bpy.data.meshes.remove(me); return V, F


def backdrop(col=(0.09, 0.02, 0.03), r=70, emis=0.6):
    me = kit.sphere_mesh('bgm', r, 32, 16); m = mat('m_bg', col, 1.0, emis=col, estr=emis, spec=0.0); me.materials.append(m)
    return kit.instance('bg', me)


def post_vig(f, im):
    """soft vignette + slight bloom, same on every shot"""
    import cv2
    H, W = im.shape[:2]; y, x = np.mgrid[0:H, 0:W].astype(np.float32)
    v = 1 - 0.55 * np.clip((((x - W / 2) / (W * .75)) ** 2 + ((y - H * .45) / (H * .62)) ** 2), 0, 1)
    b = cv2.resize(cv2.GaussianBlur(cv2.resize(np.clip(im - 175, 0, 255), (W // 4, H // 4)), (0, 0), 9), (W, H))
    return im * v[..., None] + b * 0.5


# ---------------------------------------------------------------- haemoglobin (2HBS: deoxy HbS double strand; 2DN1: oxy HbA)
_c = {}
def hbs():
    if 'a' not in _c:
        at = mol3d.parse(PD + '2HBS.pdb'); he = mol3d.parse(PD + '2HBS.pdb', het=True); _c['a'] = (at, he)
    return _c['a']
CELL_A = np.array([63.344, 0, 0])
TET = ('ABCD', 'EFGH')
def tet_centre(i):
    at, _ = hbs(); return np.array([a['p'] for a in at if a['ch'] in TET[i]]).mean(0)
STR_C = None
def strand_centre():
    return (tet_centre(0) + tet_centre(1)) / 2
CH_COL = {0: (0.80, 0.20, 0.24), 1: (0.55, 0.10, 0.22)}          # alpha, beta


def hb_mats(tag='', a=(0.86, 0.30, 0.30), b=(0.62, 0.10, 0.18)):
    return mat('m_hba' + tag, a, 0.42, coat=0.3), mat('m_hbb' + tag, b, 0.42, coat=0.3)


def tet_data(i, S, spacing=1.0, sigma=1.7, tag='', cols=None):
    """tetramer i as one mesh (two materials: alpha, beta), coordinates relative to the strand centre, scaled"""
    at, _ = hbs(); C = strand_centre(); ma, mb = hb_mats(tag, *(cols or ()))
    V, F, cl, o = [], [], [], 0
    for q, c in enumerate(TET[i]):
        v, f = mol3d.surface_iso([a for a in at if a['ch'] == c], spacing, sigma, 0.5)
        V.append((v - C) * S); F.append(f[:, ::-1] + o); cl += [q % 2] * len(f); o += len(v)
    V, F = np.vstack(V), np.vstack(F)
    me = bpy.data.meshes.new(f'tet{i}{tag}'); me.vertices.add(len(V)); me.vertices.foreach_set('co', V.astype(np.float32).ravel())
    me.loops.add(len(F) * 3); me.loops.foreach_set('vertex_index', F.astype(np.int32).ravel()); me.polygons.add(len(F))
    me.polygons.foreach_set('loop_start', np.arange(0, len(F) * 3, 3, dtype=np.int32)); me.polygons.foreach_set('loop_total', np.full(len(F), 3, np.int32))
    me.materials.append(ma); me.materials.append(mb); me.polygons.foreach_set('material_index', np.array(cl, np.int32)); me.polygons.foreach_set('use_smooth', np.ones(len(F), bool)); me.update()
    return me


def res_atoms(ch, rs):
    at, _ = hbs(); return [a for a in at if a['ch'] == ch and a['res'] in rs]


def res_mesh(name, atoms, S, material, rb=0.75, rs=0.35):
    C = strand_centre(); P = (np.array([a['p'] for a in atoms]) - C) * S
    parts = [kit._sphere_vf(p, rb * S, 14, 9) for p in P] + [kit._cyl_vf(P[i], P[j], rs * S) for i, j in mol3d.bonds(atoms)]
    return kit.merge_data(name, parts, material)


def oxyhb():
    """full oxy tetramer (2DN1, two-fold applied): list of (atoms, kind)"""
    at = mol3d.parse(PD + '2DN1.pdb'); he = mol3d.parse(PD + '2DN1.pdb', het=True)
    out = []
    for sym in (0, 1):
        fn = (lambda p: p) if sym == 0 else (lambda p: (p[1], p[0], -p[2]))
        for c in 'AB':
            out.append(([dict(a, p=fn(a['p'])) for a in at if a['ch'] == c], 'AB'.index(c)))
            out.append(([dict(a, p=fn(a['p'])) for a in he if a['ch'] == c and a['rn'] == 'HEM'], 2))
            out.append(([dict(a, p=fn(a['p'])) for a in he if a['ch'] == c and a['rn'] == 'OXY'], 3))
    return out


# ---------------------------------------------------------------- vessel
def radius_fn(x, wide=2.6, narrow=1.02, a=-3.2, b=-0.6, c=5.2, d=7.8):
    x = np.asarray(x, float); s = lambda u: np.clip(u, 0, 1) ** 2 * (3 - 2 * np.clip(u, 0, 1))
    return narrow + (wide - narrow) * (1 - s((x - a) / (b - a)) + s((x - c) / (d - c)))


def vessel(x0=-11, x1=13, th0=-0.08 * math.pi, th1=1.08 * math.pi, nx=170, nth=44, wall=0.30, col=(0.93, 0.50, 0.48), Rf=radius_fn, name='ves'):
    """half-open capillary (front removed): inner endothelium + outer wall, with bulging endothelial nuclei"""
    x = np.linspace(x0, x1, nx); th = np.linspace(th0, th1, nth); X, T = np.meshgrid(x, th, indexing='ij'); R = Rf(X)
    nuc = np.zeros_like(X); rng = np.random.default_rng(5); nl = []
    for i in range(20):
        cx, ct = rng.uniform(x0, x1), rng.uniform(0.15, 0.85) * math.pi; nl.append((cx, ct))
        nuc += 0.17 * np.exp(-((X - cx) / 0.75) ** 2 - ((T - ct) * Rf(cx) / 0.42) ** 2)
    ri = R - nuc; ro = R + wall
    P = lambda r: np.stack([X, r * np.sin(T), r * np.cos(T)], -1).reshape(-1, 3)
    n = nx * nth; F = kit.grid_faces(nx, nth) + kit.grid_faces(nx, nth, off=n, flip=True)
    for j in (0, nth - 1):
        for i in range(nx - 1):
            q = (i * nth + j, (i + 1) * nth + j); F.append((q[0], q[1], n + q[1], n + q[0]))
    return kit.mesh_obj(name, np.vstack([P(ri), P(ro)]), F, mat('m_' + name, col, 0.38, coat=0.35)), nl


def squeeze(X, r_lumen, Rc=1.55, tail=0.0):
    """unit disc cell (axis z) -> cell travelling along +x inside a lumen of radius r_lumen; becomes a parachute when narrow"""
    k = np.clip((Rc * 1.12 - r_lumen) / 0.75, 0, 1); q = min(1.0, (r_lumen - 0.10) / Rc)
    r = np.hypot(X[:, 0], X[:, 1]); st = 1.0 + 0.9 * k
    x = X[:, 2] * Rc * st - k * 1.25 * (r ** 2 - 0.4)
    return np.column_stack([x, X[:, 1] * Rc * q, X[:, 0] * Rc * q])


def rotm(ax, a):
    c, s = math.cos(a), math.sin(a)
    return {'x': np.array([[1, 0, 0], [0, c, -s], [0, s, c]]), 'y': np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]), 'z': np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])}[ax]

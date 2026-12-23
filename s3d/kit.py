"""Shared bpy model kit for CPU (Jolteon) medical shots. Z-up, metres (scene scale is arbitrary units)."""
import bpy, bmesh, math
import numpy as np
from mathutils import Vector, Matrix

sc = bpy.context.scene


def reset():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    global sc
    sc = bpy.context.scene
    return sc


def lin(c):
    return tuple(((x + 0.055) / 1.055) ** 2.4 if x > 0.04045 else x / 12.92 for x in c)


def mat(name, col, rough=0.45, metal=0.0, emis=None, estr=0.0, coat=0.0, spec=0.5):
    m = bpy.data.materials.get(name) or bpy.data.materials.new(name)
    m.use_nodes = True; m.use_backface_culling = False
    P = m.node_tree.nodes['Principled BSDF']
    P.inputs['Base Color'].default_value = (*lin(col), 1)
    P.inputs['Roughness'].default_value = rough; P.inputs['Metallic'].default_value = metal
    try:
        P.inputs['Coat Weight'].default_value = coat
        P.inputs['Specular IOR Level'].default_value = spec
    except Exception:
        pass
    if emis is not None:
        P.inputs['Emission Color'].default_value = (*lin(emis), 1); P.inputs['Emission Strength'].default_value = estr
    return m


def set_emis(m, strength, col=None):
    P = m.node_tree.nodes['Principled BSDF']
    if col is not None:
        P.inputs['Emission Color'].default_value = (*lin(col), 1)
    P.inputs['Emission Strength'].default_value = float(strength)


def set_col(m, col):
    m.node_tree.nodes['Principled BSDF'].inputs['Base Color'].default_value = (*lin(col), 1)


def mesh_obj(name, V, F, material=None, smooth=True, link=True):
    me = bpy.data.meshes.new(name)
    me.from_pydata([tuple(map(float, v)) for v in V], [], [tuple(int(i) for i in f) for f in F])
    me.update()
    if smooth:
        me.shade_smooth() if hasattr(me, 'shade_smooth') else [setattr(p, 'use_smooth', True) for p in me.polygons]
    if material:
        me.materials.append(material)
    ob = bpy.data.objects.new(name, me)
    if link:
        sc.collection.objects.link(ob)
    return ob


def set_verts(ob, V):
    ob.data.vertices.foreach_set('co', np.asarray(V, np.float32).ravel()); ob.data.update()


def instance(name, me, loc=(0, 0, 0), rot=(0, 0, 0), scale=1.0):
    ob = bpy.data.objects.new(name, me); sc.collection.objects.link(ob)
    ob.location = loc; ob.rotation_euler = rot; ob.scale = (scale,) * 3 if np.isscalar(scale) else scale
    return ob


# ------------------------------------------------------------------ parametric surfaces
def grid_faces(nu, nv, wrap_u=False, wrap_v=False, off=0, flip=False):
    F = []
    U = nu if wrap_u else nu - 1; Vn = nv if wrap_v else nv - 1
    for i in range(U):
        for j in range(Vn):
            a = off + i * nv + j; b = off + ((i + 1) % nu) * nv + j
            c = off + ((i + 1) % nu) * nv + (j + 1) % nv; d = off + i * nv + (j + 1) % nv
            F.append((a, d, c, b) if flip else (a, b, c, d))
    return F


def sphere_mesh(name, r=1.0, nu=32, nv=16, fn=None):
    """UV sphere; fn(theta, phi, xyz)->radius scale (vectorised) for blobby shapes."""
    th = np.linspace(0, 2 * np.pi, nu, endpoint=False); ph = np.linspace(0.0001, np.pi - 0.0001, nv)
    T, P = np.meshgrid(th, ph, indexing='ij')
    X = np.stack([np.sin(P) * np.cos(T), np.sin(P) * np.sin(T), np.cos(P)], -1)
    R = r * (fn(T, P, X) if fn else 1.0)
    V = (X * np.asarray(R)[..., None] if not np.isscalar(R) else X * R).reshape(-1, 3)
    F = grid_faces(nu, nv, wrap_u=True)
    n = len(V); V = np.vstack([V, [[0, 0, r * (fn(0, 0, np.array([0, 0, 1.0])) if fn else 1)]], [[0, 0, -r * (fn(0, np.pi, np.array([0, 0, -1.0])) if fn else 1)]]])
    for i in range(nu):
        F.append((n, ((i + 1) % nu) * nv, i * nv)); F.append((n + 1, i * nv + nv - 1, ((i + 1) % nu) * nv + nv - 1))
    me = bpy.data.meshes.new(name); me.from_pydata(V.tolist(), [], F); me.update()
    for p in me.polygons:
        p.use_smooth = True
    return me


def rbc_mesh(name='rbc', r=1.0, nu=40, nv=24):
    """Evans–Fung biconcave red cell, diameter 2r, axis z."""
    th = np.linspace(0, 2 * np.pi, nu, endpoint=False); s = np.linspace(-1, 1, nv)
    V = []
    for t in th:
        for k in s:
            rho = math.sin(k * math.pi / 2) if False else None
    # build top/bottom profile in polar (rho), z = ±h(rho)
    rho = np.sin(np.linspace(0, np.pi / 2, nv // 2))[::-1]          # 1 → 0
    rr = np.concatenate([rho, rho[::-1][1:]])
    sign = np.concatenate([np.ones(len(rho)), -np.ones(len(rho) - 1)])
    x = rr
    h = 0.5 * np.sqrt(np.clip(1 - x * x, 0, 1)) * (0.21 + 2.0 * x * x - 1.12 * x ** 4)
    h = np.maximum(h, 0.035)
    h[0] = 0; h[len(rho) - 1] = h[len(rho) - 1]
    Z = sign * h
    V = np.array([[r * rr[j] * math.cos(t), r * rr[j] * math.sin(t), r * Z[j]] for t in th for j in range(len(rr))])
    nvv = len(rr)
    F = grid_faces(nu, nvv, wrap_u=True)
    me = bpy.data.meshes.new(name); me.from_pydata(V.tolist(), [], F); me.update()
    bm = bmesh.new(); bm.from_mesh(me); bmesh.ops.remove_doubles(bm, verts=bm.verts, dist=1e-5); bm.to_mesh(me); bm.free()
    for p in me.polygons:
        p.use_smooth = True
    return me


def platelet_mesh(name='plt', r=1.0, spiky=0.0, seed=0):
    rng = np.random.default_rng(seed); dirs = rng.normal(size=(9, 3)); dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    def fn(T, P, X):
        base = 1.0 / np.sqrt((X[..., 0] ** 2 + X[..., 1] ** 2) + (X[..., 2] / 0.35) ** 2 + 1e-9)
        sp = 0
        for d in dirs:
            dd = X @ d
            sp = sp + np.clip(dd, 0, 1) ** 40
        return base * (1 + spiky * 2.6 * sp)
    return sphere_mesh(name, r, 40, 24, fn)


def blob_mesh(name, r=1.0, rough=0.15, seed=0, nu=40, nv=24, squash=(1, 1, 1)):
    rng = np.random.default_rng(seed); K = rng.normal(size=(6, 3)); ph = rng.uniform(0, 6.28, 6)
    def fn(T, P, X):
        s = 0
        for k, p in zip(K, ph):
            s = s + np.sin(X @ k * 2.2 + p)
        sx = 1 / np.sqrt((X[..., 0] / squash[0]) ** 2 + (X[..., 1] / squash[1]) ** 2 + (X[..., 2] / squash[2]) ** 2)
        return sx * (1 + rough * s / 6)
    return sphere_mesh(name, r, nu, nv, fn)


def tube_mesh(name, path, radius, nth=16, cap=False):
    """Swept circle along Nx3 path; radius scalar or per-point array."""
    path = np.asarray(path, float); n = len(path)
    rad = np.full(n, radius) if np.isscalar(radius) else np.asarray(radius)
    T = np.gradient(path, axis=0); T /= np.linalg.norm(T, axis=1)[:, None] + 1e-12
    up = np.array([0, 0, 1.0]) if abs(T[0][2]) < 0.9 else np.array([1.0, 0, 0])
    N0 = np.cross(T[0], up); N0 /= np.linalg.norm(N0)
    Ns = [N0]
    for i in range(1, n):
        Nn = Ns[-1] - T[i] * (Ns[-1] @ T[i]); Nn /= np.linalg.norm(Nn) + 1e-12; Ns.append(Nn)
    Ns = np.array(Ns); Bs = np.cross(T, Ns)
    th = np.linspace(0, 2 * np.pi, nth, endpoint=False)
    V = (path[:, None, :] + rad[:, None, None] * (np.cos(th)[None, :, None] * Ns[:, None, :] + np.sin(th)[None, :, None] * Bs[:, None, :])).reshape(-1, 3)
    F = grid_faces(n, nth, wrap_v=True)
    me = bpy.data.meshes.new(name); me.from_pydata(V.tolist(), [], F); me.update()
    for p in me.polygons:
        p.use_smooth = True
    return me


# ------------------------------------------------------------------ layered vessel cut-away
class Vessel:
    """Straight vessel along +x from x0..x1, cut open (theta from th0..th1 kept, the rest removed so we see inside).
    layers: list of (name, thickness, colour, rough). radius function rin(theta, x) gives the lumen (intima inner) radius."""

    def __init__(self, name, x0, x1, R, layers, th0=-0.15 * math.pi, th1=1.15 * math.pi, nx=120, nth=64):
        self.x = np.linspace(x0, x1, nx); self.th = np.linspace(th0, th1, nth); self.R = R
        self.layers = layers; self.objs = []; self.name = name
        X, TH = np.meshgrid(self.x, self.th, indexing='ij'); self.X, self.TH = X, TH
        self.nx, self.nth = nx, nth
        for li, (ln, thick, col, rough) in enumerate(layers):
            F = []
            n = nx * nth
            F += grid_faces(nx, nth, off=0, flip=True)          # inner surface
            F += grid_faces(nx, nth, off=n)                     # outer surface
            # cut faces along th0 and th1 (long edges)
            for j in (0, nth - 1):
                for i in range(nx - 1):
                    a, b = i * nth + j, (i + 1) * nth + j
                    F.append((a, b, n + b, n + a) if j == 0 else (a, n + a, n + b, b))
            # end rings
            for i in (0, nx - 1):
                for j in range(nth - 1):
                    a, b = i * nth + j, i * nth + j + 1
                    F.append((a, b, n + b, n + a) if i == 0 else (a, n + a, n + b, b))
            ob = mesh_obj(f'{name}_{ln}', np.zeros((2 * n, 3)), F, mat(f'm_{name}_{ln}', col, rough))
            self.objs.append(ob)
        self.update(lambda TH, X: np.zeros_like(X))

    def update(self, bump, wall_bump=None, thick_fn=None, gap_fn=None):
        """bump(TH,X) = inward displacement of the lumen (plaque height; negative = aneurysmal bulge).
        thick_fn(li, TH, X) -> thickness multiplier per layer; gap_fn(TH, X) -> separation between layer 0 and 1 (dissection)."""
        b = bump(self.TH, self.X)
        r = self.R - b
        for li, (ln, thick, col, rough) in enumerate(self.layers):
            rin = r if li == 0 else rout_prev
            if li == 1 and gap_fn is not None:
                rin = rin + gap_fn(self.TH, self.X)
            k = thick_fn(li, self.TH, self.X) if thick_fn else 1.0
            rout = rin + thick * k + (np.clip(b, 0, None) * (0.85 if li == 0 else 0.0))
            P = lambda rr: np.stack([self.X, rr * np.cos(self.TH), rr * np.sin(self.TH)], -1).reshape(-1, 3)
            set_verts(self.objs[li], np.vstack([P(rin), P(rout)]))
            rout_prev = rout
        self.lumen = r
        return r


# ------------------------------------------------------------------ camera / lights / misc
def camera(lens=40, name='cam'):
    cd = bpy.data.cameras.new(name); cam = bpy.data.objects.new(name, cd); sc.collection.objects.link(cam); sc.camera = cam
    cd.lens = lens; cd.sensor_fit = 'VERTICAL'; cd.sensor_height = 36; cd.clip_start = 0.01; cd.clip_end = 500
    return cam


def look(cam, pos, tgt, up=(0, 0, 1)):
    """aim camera from pos at tgt; 'up' is the world direction that should point up on screen."""
    p, t, u = Vector(pos), Vector(tgt), Vector(up).normalized()
    f = (t - p).normalized(); r = f.cross(u)
    if r.length < 1e-6:
        r = f.cross(Vector((0, 1, 0)))
    r.normalize(); uu = r.cross(f)
    M = Matrix(((r.x, uu.x, -f.x), (r.y, uu.y, -f.y), (r.z, uu.z, -f.z)))
    cam.location = p; cam.rotation_euler = M.to_euler()


def light(name, kind, loc, energy, col=(1, 1, 1), tgt=(0, 0, 0), size=1.0):
    if kind == 'AREA':           # glTF has no area lights: use a wide soft spot
        kind = 'SPOT'
    ld = bpy.data.lights.new(name, kind); ld.energy = energy; ld.color = col
    if kind == 'SPOT':
        ld.spot_size = math.radians(110); ld.spot_blend = 1.0; ld.shadow_soft_size = size
    ob = bpy.data.objects.new(name, ld); sc.collection.objects.link(ob); ob.location = loc
    ob.rotation_euler = (Vector(tgt) - Vector(loc)).to_track_quat('-Z', 'Y').to_euler()
    return ob


def ease(x):
    x = min(1.0, max(0.0, x)); return x * x * (3 - 2 * x)


def ramp(t, a, b):
    return ease((t - a) / max(1e-6, b - a))


# ------------------------------------------------------------------ molecules
def merge_data(name, parts, material):
    ob = merge_mesh(name, parts, material, link=False); return ob.data


def merge_mesh(name, parts, material, link=True):
    """parts: list of (V, F) numpy arrays -> one object"""
    Vs, Fs, o = [], [], 0
    for V, F in parts:
        Vs.append(np.asarray(V)); Fs.extend([tuple(int(i) + o for i in f) for f in F]); o += len(V)
    return mesh_obj(name, np.vstack(Vs), Fs, material, link=link)


def _sphere_vf(c, r, nu=12, nv=8):
    th = np.linspace(0, 2 * np.pi, nu, endpoint=False); ph = np.linspace(0, np.pi, nv)
    T, P = np.meshgrid(th, ph, indexing='ij')
    V = np.stack([np.sin(P) * np.cos(T), np.sin(P) * np.sin(T), np.cos(P)], -1).reshape(-1, 3) * r + c
    return V, np.array(grid_faces(nu, nv, wrap_u=True))


def _cyl_vf(a, b, r, n=8):
    a, b = np.asarray(a), np.asarray(b); d = b - a; L = np.linalg.norm(d); d /= L
    u = np.cross(d, [0, 0, 1.0] if abs(d[2]) < 0.9 else [1.0, 0, 0]); u /= np.linalg.norm(u); w = np.cross(d, u)
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    ring = np.cos(th)[:, None] * u + np.sin(th)[:, None] * w
    V = np.vstack([a + r * ring, b + r * ring]); F = [(i, (i + 1) % n, n + (i + 1) % n, n + i) for i in range(n)]
    return V, np.array(F)


def ball_stick(name, atoms, scale, center, colors, rball=0.42, rstick=0.16, mats=None):
    """atoms from mol3d.parse; returns list of objects (one per element) incl. a shared stick object."""
    import mol3d
    P = (np.array([a['p'] for a in atoms]) - center) * scale
    els = [a['el'] for a in atoms]; objs = []
    for el in sorted(set(els)):
        parts = [_sphere_vf(P[i], rball * scale * (0.85 if el == 'H' else 1.0)) for i in range(len(P)) if els[i] == el]
        m = (mats or {}).get(el) or mat(f'm_{name}_{el}', colors.get(el, (0.8, 0.8, 0.8)), 0.3, coat=0.5)
        objs.append(merge_mesh(f'{name}_{el}', parts, m))
    B = mol3d.bonds(atoms)
    if B:
        parts = [_cyl_vf(P[i], P[j], rstick * scale) for i, j in B]
        objs.append(merge_mesh(f'{name}_bonds', parts, (mats or {}).get('bond') or mat(f'm_{name}_bond', (0.85, 0.85, 0.88), 0.35)))
    return objs, P


def mol_surface(name, atoms, scale, center, col, rough=0.5, spacing=0.8, sigma=1.6, iso=0.5):
    import mol3d
    V, F = mol3d.surface_iso(atoms, spacing, sigma, iso)
    return mesh_obj(name, (V - center) * scale, F[:, ::-1], mat(f'm_{name}', col, rough, coat=0.25))


class Rebuilt:
    """An object whose mesh is replaced every frame (marching-cubes models). mats: list of materials; cls: per-face material index."""

    def __init__(self, name, mats):
        self.name = name; self.mats = mats; self.ob = None

    def set(self, V, F, cls=None):
        me = bpy.data.meshes.new(self.name + '_m')
        me.from_pydata(V.tolist() if len(V) < 1 else [], [], [])
        me.vertices.add(0)
        me = bpy.data.meshes.new(self.name + '_m')
        me.vertices.add(len(V)); me.vertices.foreach_set('co', np.asarray(V, np.float32).ravel())
        F = np.asarray(F, np.int32)
        me.loops.add(len(F) * 3); me.loops.foreach_set('vertex_index', F.ravel())
        me.polygons.add(len(F)); me.polygons.foreach_set('loop_start', np.arange(0, len(F) * 3, 3, dtype=np.int32))
        me.polygons.foreach_set('loop_total', np.full(len(F), 3, np.int32))
        for m in self.mats:
            me.materials.append(m)
        if cls is not None:
            me.polygons.foreach_set('material_index', np.asarray(cls, np.int32))
        me.polygons.foreach_set('use_smooth', np.ones(len(F), bool))
        me.update(); me.validate()
        if self.ob is None:
            self.ob = bpy.data.objects.new(self.name, me); sc.collection.objects.link(self.ob)
        else:
            old = self.ob.data; self.ob.data = me; bpy.data.meshes.remove(old)
        return self.ob


def icosphere_pts(n_sub=2):
    """points on a unit icosphere (for capsid subunits / spikes)"""
    t = (1 + 5 ** 0.5) / 2
    V = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    V = [np.array(v, float) / np.linalg.norm(v) for v in V]
    for _ in range(n_sub):
        cache = {}; F2 = []
        def mid(a, b):
            k = (min(a, b), max(a, b))
            if k not in cache:
                m = V[a] + V[b]; V.append(m / np.linalg.norm(m)); cache[k] = len(V) - 1
            return cache[k]
        for a, b, c in F:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a); F2 += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        F = F2
    return np.array(V), F


def slab(name, ztop_fn, zbot_fn, col, rough=0.5, xr=(-4, 4), yr=(0, 3), nx=100, ny=36, material=None):
    """closed block between two height fields over an (x, y) grid; the y=yr[0] face is the visible cut face."""
    gx, gy = np.meshgrid(np.linspace(*xr, nx), np.linspace(*yr, ny), indexing='ij')
    zt, zb = ztop_fn(gx, gy), zbot_fn(gx, gy)
    T = np.stack([gx, gy, zt], -1).reshape(-1, 3); B = np.stack([gx, gy, zb], -1).reshape(-1, 3); n = nx * ny
    F = grid_faces(nx, ny) + [tuple(i + n for i in f[::-1]) for f in grid_faces(nx, ny)]
    for i in range(nx - 1):
        a, b = i * ny, (i + 1) * ny; F.append((a, n + a, n + b, b))
    for j in range(ny - 1):
        for i in (0, nx - 1):
            a, b = i * ny + j, i * ny + j + 1; F.append((a, b, n + b, n + a) if i == 0 else (a, n + a, n + b, b))
    ob = mesh_obj(name, np.vstack([T, B]), F, material or mat('m_' + name, col, rough))
    ob['grid'] = (nx, ny)
    return ob


def slab_update(ob, ztop_fn, zbot_fn, xr=(-4, 4), yr=(0, 3)):
    nx, ny = ob['grid']
    gx, gy = np.meshgrid(np.linspace(*xr, nx), np.linspace(*yr, ny), indexing='ij')
    T = np.stack([gx, gy, ztop_fn(gx, gy)], -1).reshape(-1, 3); B = np.stack([gx, gy, zbot_fn(gx, gy)], -1).reshape(-1, 3)
    set_verts(ob, np.vstack([T, B]))


def yab_data(name, col, s=1.0, emis=0.6):
    parts = [_cyl_vf((0, 0, 0), (0, 0, 0.35 * s), 0.06 * s, 8), _cyl_vf((0, 0, 0.35 * s), (-0.25 * s, 0, 0.62 * s), 0.06 * s, 8), _cyl_vf((0, 0, 0.35 * s), (0.25 * s, 0, 0.62 * s), 0.06 * s, 8)]
    return merge_data(name, parts, mat('m_' + name, col, 0.3, emis=col, estr=emis))


def std_camera(cam, t, tgt, d, az0=-96.0, el=14.0, swing=14.0, total=35.0, up=(0, 0, 1)):
    az = math.radians(az0 + swing * math.sin(t / total * math.pi)); e = math.radians(el)
    look(cam, np.asarray(tgt) + d * np.array([math.cos(az) * math.cos(e), math.sin(az) * math.cos(e), math.sin(e)]), tgt, up)


def std_lights(extra_at=None):
    light('key', 'POINT', (-5, -9, 8), 140, (1, 0.95, 0.9)); light('rim', 'POINT', (6, 6, 3), 90, (0.6, 0.75, 1.0))
    if extra_at is not None:
        light('key_x', 'POINT', tuple(np.asarray(extra_at) + np.array([-5, -9, 8])), 140, (1, 0.95, 0.9))

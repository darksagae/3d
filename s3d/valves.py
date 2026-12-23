"""Parametric heart valves (cusps / leaflets as surfaces, solidified by thickness). Units: cm. Flow axis +z."""
import numpy as np, math


def lerp(a, b, t):
    return a + (b - a) * t


def aortic_cusps(R=1.2, H=1.0, open_=0.0, gap=0.0, nu=36, nv=14, limit=1.0, n=3, rot=90.0):
    """3 semilunar cusps. open_ 0 closed (meet at centre), 1 fully open (pressed to the wall).
    limit<1 restricts opening (stenosis); gap>0 leaves a central hole when closed (regurgitation).
    returns list of (V[nu*nv,3], F) one per cusp"""
    out = []
    o = min(open_, limit)
    half = 180.0 / n
    for k in range(n):
        th0 = math.radians(rot + 360.0 / n * k - half); th1 = math.radians(rot + 360.0 / n * k + half)
        u = np.linspace(0, 1, nu); v = np.linspace(0, 1, nv)
        th = th0 + (th1 - th0) * u
        # attachment: U-shaped line on the wall, nadir mid-cusp
        att = np.stack([R * np.cos(th), R * np.sin(th), -H * (1 - (2 * u - 1) ** 2)], -1)
        # free edge closed: commissure -> centre(+gap) -> commissure
        cA = np.array([R * math.cos(th0), R * math.sin(th0), 0.0]); cB = np.array([R * math.cos(th1), R * math.sin(th1), 0.0])
        thm = (th0 + th1) / 2; cen = np.array([gap * math.cos(thm), gap * math.sin(thm), -0.12 * H])
        uu = u[:, None]
        closed = np.where(uu < 0.5, lerp(cA, cen, 2 * uu), lerp(cen, cB, 2 * uu - 1))
        # sag of free edge when closed (coaptation height)
        openw = np.stack([0.9 * R * np.cos(th), 0.9 * R * np.sin(th), 0.08 * H * np.ones_like(th)], -1)
        # small free-edge bowing so an open valve shows a rounded triangle
        bow = 1 - 0.35 * np.sin(np.pi * u) * (1 - o)
        fe = lerp(closed, openw, o)
        V = []
        for j, vv in enumerate(v):
            p = lerp(att, fe, vv)
            # belly: closed cusp sags toward the ventricle (down), open cusp bulges to the wall
            belly = np.sin(np.pi * vv) * np.sin(np.pi * u)
            p = p + np.stack([np.zeros_like(u), np.zeros_like(u), -0.35 * H * belly * (1 - o)], -1)
            rad = np.linalg.norm(p[:, :2], axis=1, keepdims=True) + 1e-9
            p[:, :2] = p[:, :2] + p[:, :2] / rad * (0.18 * R * belly * o)[:, None]
            V.append(p)
        V = np.stack(V, 1).reshape(-1, 3)
        F = []
        for i in range(nu - 1):
            for j in range(nv - 1):
                a = i * nv + j; F.append((a, a + nv, a + nv + 1, a + 1))
        out.append((V.astype(np.float32), np.array(F, np.int32)))
    return out


def mitral_leaflets(Rx=1.5, Ry=1.1, D=1.6, open_=0.0, gap=0.0, fuse=0.0, prolapse=0.0, nu=40, nv=16):
    """D-shaped annulus in the xy plane (z=0), looking from the atrium (+z) down into the LV (-z).
    anterior leaflet (y>0 side) and posterior (y<0). open_ 1 = hanging down into the LV.
    fuse: commissural fusion (restricts the orifice to a central fish-mouth). gap: systolic non-coaptation."""
    out = []
    for side in (1, -1):
        u = np.linspace(0, 1, nu); v = np.linspace(0, 1, nv)
        th = np.pi * u if side > 0 else np.pi + np.pi * u
        ry = Ry * (1.0 if side > 0 else 1.15)
        ann = np.stack([Rx * np.cos(th), ry * np.sin(th), np.zeros_like(th)], -1)
        # closed: free edge meets along the coaptation line (slightly toward the posterior side), z slightly below annulus
        cl = np.stack([Rx * 0.95 * np.cos(th), (-0.15 * Ry + side * gap * np.sin(np.pi * u)) * np.ones_like(th), -0.35 - 0.4 * prolapse * side * np.sin(np.pi * u) * -1], -1)
        # open: free edge hangs down toward the papillary muscles; restricted by fusion near the commissures
        frac = np.sin(np.pi * u) ** (1 + 4 * fuse)
        op = np.stack([Rx * 0.8 * np.cos(th), side * ry * (0.55 * frac + 0.05), -D * np.ones_like(th)], -1)
        o = open_
        fe = lerp(cl, op, o)
        V = []
        for vv in v:
            p = lerp(ann, fe, vv)
            belly = np.sin(np.pi * vv) * np.sin(np.pi * u)
            p[:, 2] -= 0.25 * belly * (1 - o) * (1 + 1.2 * prolapse * (side > 0))
            V.append(p)
        V = np.stack(V, 1).reshape(-1, 3)
        F = [(i * nv + j, (i + 1) * nv + j, (i + 1) * nv + j + 1, i * nv + j + 1) for i in range(nu - 1) for j in range(nv - 1)]
        out.append((V.astype(np.float32), np.array(F, np.int32)))
    return out


def solidify(V, F, th):
    """two-sided thin shell: offset along vertex normals, add rim faces."""
    V = np.asarray(V, np.float64); F = np.asarray(F)
    N = np.zeros_like(V)
    for q in F:
        a, b, c = V[q[0]], V[q[1]], V[q[2]]; n = np.cross(b - a, c - a); N[list(q)] += n
    N /= np.linalg.norm(N, axis=1, keepdims=True) + 1e-12
    th = np.broadcast_to(np.asarray(th, float), (len(V),))
    A = V + N * th[:, None] / 2; B = V - N * th[:, None] / 2
    n = len(V)
    F2 = np.vstack([F, F[:, ::-1] + n])
    # rim: boundary edges
    from collections import Counter
    E = Counter()
    for q in F:
        for i in range(len(q)):
            e = (q[i], q[(i + 1) % len(q)]); E[tuple(sorted(e))] += 1
    rim = []
    for q in F:
        for i in range(len(q)):
            a, b = q[i], q[(i + 1) % len(q)]
            if E[tuple(sorted((a, b)))] == 1:
                rim.append((b, a, a + n, b + n))
    F2 = np.vstack([F2, np.array(rim)]) if rim else F2
    return np.vstack([A, B]).astype(np.float32), F2

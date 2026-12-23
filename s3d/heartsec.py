"""Implicit 4-chamber heart section (cut through the long axis), rebuilt every frame with marching cubes.
Units: cm. Apex down (-z), patient's left = +x (LV on the right of the screen), cut plane y=0, camera at -y."""
import numpy as np
from skimage.measure import marching_cubes

DEF = dict(lv_c=(1.1, 0.0, -0.9), lv_in=(1.3, 1.3, 3.05), lv_wall=1.0, lv_cav=1.0,
           sept_extra=0.0, sept_z=(-2.5, 2.0),
           rv_c=(-1.35, 0.15, -0.5), rv_r=(2.3, 2.5, 3.5), rv_wall=0.42, rv_squash=0.0,
           la_c=(1.2, 0.35, 3.2), la_r=(1.45, 1.4, 1.15), la_scale=1.0,
           ra_c=(-1.5, 0.25, 2.95), ra_r=(1.5, 1.45, 1.3), ra_scale=1.0, atr_wall=0.24,
           mv_open=1.0, tv_open=1.0, peri=0.0, peri_gap=0.12)
LO = np.array([-4.6, -0.02, -5.6]); HI = np.array([4.8, 3.6, 5.8]); STEP = 0.075


def ell(P, c, r, taper=0.0):
    c = np.array(c); r = np.array(r, float)
    q = P - c
    if taper:
        k = 1.0 - taper * np.clip(-q[..., 2] / r[2], 0, 1) ** 1.5      # narrower towards the apex (-z)
        q = q / np.stack([k, k, np.ones_like(k)], -1)
    q = q / r; k0 = np.linalg.norm(q, axis=-1)
    return (k0 - 1.0) * min(r)


def lfnoise(P, amp=0.12):
    X, Y, Z = P[..., 0], P[..., 1], P[..., 2]
    return amp * (np.sin(X * 1.3 + Z * 0.9 + 1.0) * np.sin(Y * 1.1 + 0.4) + 0.5 * np.sin(Z * 2.1 - X * 1.7))


def smin(a, b, k=0.25):
    h = np.clip(0.5 + 0.5 * (b - a) / k, 0, 1); return b * (1 - h) + a * h - k * h * (1 - h)


def fields(prm):
    p = dict(DEF); p.update(prm)
    ax = np.arange(LO[0], HI[0], STEP); ay = np.arange(LO[1], HI[1], STEP); az = np.arange(LO[2], HI[2], STEP)
    P = np.stack(np.meshgrid(ax, ay, az, indexing='ij'), -1)
    w = p['lv_wall']
    lv_in_r = np.array(p['lv_in']) * p['lv_cav']; lv_out_r = lv_in_r + w * np.array([1, 1, 0.8])
    lv_out = ell(P, p['lv_c'], lv_out_r, 0.38) + lfnoise(P, 0.06); lv_in = ell(P, p['lv_c'], lv_in_r, 0.45)
    # septal bulge (HCM): thicken LV wall on the septal (-x) side in a z band
    if p['sept_extra'] > 0:
        z0, z1 = p['sept_z']
        band = np.clip((P[..., 2] - z0) / 1.0, 0, 1) * np.clip((z1 - P[..., 2]) / 1.0, 0, 1)
        side = np.clip((p['lv_c'][0] - P[..., 0]) / 1.2, 0, 1)
        lv_in = lv_in + p['sept_extra'] * band * side
        lv_out = lv_out - 0.25 * p['sept_extra'] * band * side
    rvr = np.array(p['rv_r']); rv_out = ell(P, p['rv_c'], rvr, 0.35) + lfnoise(P, 0.08)
    rv_in = ell(P, (p['rv_c'][0] + p['rv_squash'] * 0.6, p['rv_c'][1], p['rv_c'][2]), rvr - p['rv_wall'] - np.array([p['rv_squash'], 0, 0]), 0.4)
    rv_in = np.maximum(rv_in, -lv_out)                       # septum belongs to the LV
    la_r = np.array(p['la_r']) * p['la_scale']; ra_r = np.array(p['ra_r']) * p['ra_scale']
    la_out = ell(P, p['la_c'], la_r + p['atr_wall']) + lfnoise(P + 3, 0.1); la_in = la_out + p['atr_wall'] * 1.0
    ra_out = ell(P, p['ra_c'], ra_r + p['atr_wall']) + lfnoise(P - 2, 0.1); ra_in = ra_out + p['atr_wall'] * 1.0
    # AV openings: short cylinders joining atria to ventricles (mitral / tricuspid annulus)
    def chan(c0, c1, rad):
        c0, c1 = np.array(c0), np.array(c1); d = c1 - c0; L = np.linalg.norm(d); d = d / L
        q = P - c0; t = np.clip(q @ d, 0, L); rr = np.linalg.norm(q - t[..., None] * d, axis=-1)
        return rr - rad
    mv = chan((p['lv_c'][0] + 0.1, 0.2, 1.7), (p['la_c'][0], 0.3, p['la_c'][2] - 0.4), 0.85 * max(p['mv_open'], 0.05))
    tv = chan((p['rv_c'][0] + 0.1, 0.2, 1.9), (p['ra_c'][0], 0.25, p['ra_c'][2] - 0.4), 0.9 * max(p['tv_open'], 0.05))
    # trabeculae: ridged noise on the ventricular cavities, strongest towards the apex
    X, Y, Z = P[..., 0], P[..., 1], P[..., 2]
    nz = (np.sin(X * 5.1 + Z * 1.3) * np.sin(Y * 4.3 - Z * 0.7) + 0.6 * np.sin(X * 9.7 - Y * 7.9 + Z * 2.1)) / 1.6
    apex_w = np.clip((p['lv_c'][2] + 1.0 - Z) / 3.0, 0, 1) * 0.55 + 0.15
    lv_in = lv_in + 0.10 * np.abs(nz) * apex_w
    rv_in = rv_in + 0.08 * np.abs(nz) * apex_w
    # papillary muscles (anterolateral + posteromedial), part of the LV wall
    lc = np.array(p['lv_c']); li = lv_in_r
    pap1 = ell(P, (lc[0] + 0.78 * li[0], 0.55, lc[2] - 0.7), (0.42, 0.40, 1.0), 0.5)
    pap2 = ell(P, (lc[0] + 0.1 * li[0], 0.82 * li[1] + 0.25, lc[2] - 0.9), (0.40, 0.42, 1.0), 0.5)
    out_pap = np.minimum(pap1, pap2)
    outer = smin(smin(lv_out, rv_out, 0.35), smin(la_out, ra_out, 0.3), 0.45)
    cav = np.minimum.reduce([lv_in, rv_in, la_in, ra_in, mv, tv])
    cav = np.maximum(cav, -out_pap)
    myo = np.maximum(outer, -cav)
    myo = np.maximum(myo, -P[..., 1])                         # cut away the front half (y<0)
    out = dict(myo=myo, cav=cav, P=P, prm=p, outer=outer)
    # AV-groove fat (yellow) and leaflets
    groove = np.abs(Z - 1.95) - 0.45
    out['fat'] = np.maximum(np.maximum(groove, np.abs(outer) - 0.18), -Y)
    out['leaf'] = leaflets(P, p)
    if p['peri'] > 0:                                          # pericardial fluid layer around the heart
        fl = np.maximum(outer - p['peri'], -outer + 0.02)
        out['fluid'] = np.maximum(fl, -P[..., 1] + 0.01)
        sac = np.maximum(outer - p['peri'] - 0.12, -(outer - p['peri']))
        out['sac'] = np.maximum(sac, -P[..., 1] + 0.005)
    return out


def mesh(field):
    v, f, n, _ = marching_cubes(np.pad(field, 1, constant_values=1.0), 0.0, spacing=(STEP,) * 3)
    v = v - STEP + LO
    return v.astype(np.float32), f[:, ::-1].astype(np.int32)


def split_faces(V, F, cav_field, eps=0.06):
    """classify faces: 0 = epicardium, 1 = cut face, 2 = endocardium"""
    C = V[F].mean(1)
    cut = np.abs(C[:, 1]) < 0.02
    idx = np.clip(np.round((C - LO) / STEP).astype(int), 0, np.array(cav_field.shape) - 1)
    cv = cav_field[idx[:, 0], idx[:, 1], idx[:, 2]]
    endo = (np.abs(cv) < 0.12) & ~cut
    cls = np.zeros(len(F), np.int8); cls[cut] = 1; cls[endo] = 2
    return cls


def _rot(P, piv, axis, ang):
    piv = np.array(piv); a = np.array(axis, float); a /= np.linalg.norm(a)
    q = P - piv; c, s_ = np.cos(ang), np.sin(ang)
    return piv + q * c + np.cross(a, q) * s_ + a * (q @ a)[..., None] * (1 - c)


def leaflets(P, p):
    """mitral (2) + tricuspid (2) leaflets as thin curved slabs hinged at the annulus. open 1 = hanging into the
    ventricle (diastole), 0 = closed (systole, meeting across the orifice)."""
    out = []
    for (cx, cz, r, op, stiff) in ((p['lv_c'][0] + 0.1, 1.7, 0.85, p['mv_open'], p.get('mv_thick', 0.0)),
                                    (p['rv_c'][0] + 0.1, 1.9, 0.9, p['tv_open'], 0.0)):
        for side in (-1, 1):
            hinge = (cx + side * r, 0.0, cz)
            ang = side * (np.radians(8) + (1 - min(op, 1.0)) * np.radians(78))   # 0 → hangs down
            Q = _rot(P, hinge, (0, 1, 0), -ang)
            L = 1.05 * r + 0.15
            th = 0.07 + 0.18 * stiff
            # slab hanging down from the hinge, slightly curved toward the orifice
            cz_ = hinge[2] - L / 2; cxq = hinge[0] - side * (0.10 + 0.06 * ((Q[..., 2] - cz_) / L) ** 2)
            d = np.maximum(np.abs(Q[..., 0] - cxq) - th, ell(Q, (hinge[0], 0.45, cz_), (0.6, 1.25, L / 2)))
            out.append(d)
    lf = np.minimum.reduce(out)
    return np.maximum(lf, -P[..., 1])


def classify(V, F, f, eps=0.12):
    """0 epicardium, 1 cut face, 2 endocardium, 3 fat"""
    C = V[F].mean(1)
    idx = np.clip(np.round((C - LO) / STEP).astype(int), 0, np.array(f['cav'].shape) - 1)
    g = lambda k: f[k][idx[:, 0], idx[:, 1], idx[:, 2]]
    cut = np.abs(C[:, 1]) < 0.02
    endo = (np.abs(g('cav')) < eps) & ~cut
    fat = (g('fat') < 0.0) & ~cut & ~endo
    cls = np.zeros(len(F), np.int8); cls[endo] = 2; cls[fat] = 3; cls[cut] = 1
    return cls

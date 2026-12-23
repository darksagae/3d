"""2D animation engine for the antiarrhythmic-drug series.
Each video = list of (spoken sentence, cue dict). Cues are sticky: each widget keeps its state until changed.
render_video(meta, script, out_mp4) does TTS, timeline, frames (cairo), music, mux."""
import cairo, math, json, os, subprocess, wave, random, sys
import numpy as np

LAND = os.environ.get('MEDVID_LAND') == '1'
W, H, FPS = (1920, 1080, 24) if LAND else (1080, 1920, 24)
VOICE = '/home/claude/tts/v.onnx'
NA, K, CA = (0.70, 0.52, 1.0), (0.38, 0.95, 0.50), (0.35, 0.85, 1.0)
YEL, RED, WHITE, DIM = (1.0, 0.82, 0.32), (1.0, 0.38, 0.38), (1, 1, 1), (0.62, 0.65, 0.72)
ORANGE = (1.0, 0.62, 0.25)
CH = {
    'IK1': dict(col=(0.30, 0.80, 0.45), ion=K, d=-1, name='IK1', sub='Kir2.x'),
    'Nav': dict(col=(0.58, 0.48, 1.0), ion=NA, d=1, name='INa', sub='Nav1.5'),
    'Ito': dict(col=(0.25, 0.78, 0.78), ion=K, d=-1, name='Ito', sub='Kv4.3'),
    'CaL': dict(col=(0.25, 0.68, 0.98), ion=CA, d=1, name='ICa,L', sub='Cav1.2'),
    'IKr': dict(col=(0.70, 0.90, 0.30), ion=K, d=-1, name='IKr', sub='hERG'),
    'IKs': dict(col=(0.45, 0.85, 0.60), ion=K, d=-1, name='IKs', sub='KCNQ1'),
    'HCN': dict(col=(1.0, 0.60, 0.25), ion=NA, d=1, name='If', sub='HCN4'),
    'KACh': dict(col=(0.35, 0.95, 0.80), ion=K, d=-1, name='IKACh', sub='GIRK'),
    'NaK': dict(col=(0.92, 0.76, 0.42), ion=NA, d=-1, name='Na/K pump', sub='ATPase'),
    'NaL': dict(col=(0.75, 0.55, 0.95), ion=NA, d=1, name='INaL', sub='late Na'),
}
FONT = 'Inter'


def ease(x):
    x = min(1, max(0, x)); return x * x * (3 - 2 * x)


def font(c, size, bold=True):
    c.select_font_face(FONT, 0, 1 if bold else 0); c.set_font_size(size)


def text(c, x, y, s, size=30, col=WHITE, bold=True, anchor='l', alpha=1.0):
    font(c, size, bold)
    e = c.text_extents(s)
    if anchor == 'c':
        x -= e.x_advance / 2
    elif anchor == 'r':
        x -= e.x_advance
    c.set_source_rgba(0, 0, 0, 0.55 * alpha); c.move_to(x + 2, y + 2); c.show_text(s)
    c.set_source_rgba(*col, alpha); c.move_to(x, y); c.show_text(s)
    return e.x_advance


def rrect(c, x, y, w, h, r):
    r = min(r, h / 2, w / 2)
    c.new_sub_path()
    c.arc(x + w - r, y + r, r, -math.pi / 2, 0); c.arc(x + w - r, y + h - r, r, 0, math.pi / 2)
    c.arc(x + r, y + h - r, r, math.pi / 2, math.pi); c.arc(x + r, y + r, r, math.pi, 1.5 * math.pi); c.close_path()


def glow(c, x, y, r, col, a=1.0):
    g = cairo.RadialGradient(x, y, 0, x, y, r * 2.6)
    g.add_color_stop_rgba(0, *col, 0.55 * a); g.add_color_stop_rgba(1, *col, 0)
    c.set_source(g); c.arc(x, y, r * 2.6, 0, 6.2832); c.fill()
    g = cairo.RadialGradient(x - r * .35, y - r * .35, 0, x, y, r)
    g.add_color_stop_rgba(0, 1, 1, 1, a); g.add_color_stop_rgba(0.45, *col, a); g.add_color_stop_rgba(1, *(v * .55 for v in col), a)
    c.set_source(g); c.arc(x, y, r, 0, 6.2832); c.fill()


def panel(c, r, title=None):
    x, y, w, h = r
    rrect(c, x, y, w, h, 26); c.set_source_rgba(0.04, 0.05, 0.08, 0.55); c.fill()
    if title:
        text(c, x + 28, y + 46, title, 28, DIM)


# =================================================================== action potential
def ap_vent(t, drug=None):
    """ventricular AP, t in ms (0..470). returns mV"""
    t = t - 50
    up0, up1, p2end, p3end = 20, 22.5, 230, 320
    if drug == 'IA':
        up1, p2end, p3end = 28, 255, 370
    elif drug == 'IB':
        up1, p2end, p3end = 24, 205, 290
    elif drug == 'IC':
        up1 = 36
    elif drug == 'III':
        p2end, p3end = 300, 405
    elif drug == 'kout':   # hyperkalaemia-style resting shift
        pass
    rest = -90
    if t < up0:
        return rest
    if t < up1:
        return rest + (30 - rest) * ease((t - up0) / (up1 - up0)) ** 0.8
    if t < up1 + 15:
        return 30 - 20 * (1 - math.exp(-(t - up1) / 5))
    if t < p2end:
        return 10 - 15 * ((t - up1 - 15) / (p2end - up1 - 15)) ** 1.6
    if t < p3end:
        u = (t - p2end) / (p3end - p2end)
        return -5 + (rest + 5) * (0.5 - 0.5 * math.cos(math.pi * u))
    return rest


def ap_node(t, drug=None, period=420):
    """SA-node AP; drug slows phase 4 (II/IV/ivab) or upstroke (IV)"""
    t = t % period
    slope_end = 170 if drug is None else 250
    if t < slope_end:
        u = t / slope_end
        return -62 + 22 * u ** 1.3
    up = 45 if drug != 'IV' else 65
    if t < slope_end + up:
        return -40 + 50 * ease((t - slope_end) / up)
    if t < slope_end + up + 120:
        u = (t - slope_end - up) / 120
        return 10 - 72 * (0.5 - 0.5 * math.cos(math.pi * u))
    return -62


PH = {'p4': (0, 70), 'p0': (70, 73), 'p1': (73, 88), 'p2': (88, 280), 'p3': (280, 370), 'rest': (370, 470)}


def w_ap(c, r, st, t, tl):
    x, y, w, h = r
    panel(c, r, st.get('title', 'Action potential (one heart muscle cell)'))
    gx, gy, gw, gh = x + 110, y + 80, w - 150, h - 150
    kind = st.get('kind', 'vent')
    vmin, vmax = -100, 50
    Y = lambda v: gy + gh * (vmax - v) / (vmax - vmin)
    tmax = 470 if kind == 'vent' else 840
    X = lambda tm: gx + gw * tm / tmax
    # grid
    c.set_line_width(1.5)
    for v, lab in ((30, '+30'), (0, '0'), (-90, '−90') if kind == 'vent' else (-60, '−60')):
        c.set_source_rgba(1, 1, 1, 0.12); c.move_to(gx, Y(v)); c.line_to(gx + gw, Y(v)); c.stroke()
        text(c, gx - 14, Y(v) + 9, lab, 24, DIM, False, 'r')
    text(c, gx - 14, gy - 18, 'mV', 22, DIM, False, 'r')
    text(c, gx + gw, gy + gh + 44, 'time →', 22, DIM, False, 'r')
    # highlight phase band
    hl = st.get('hl')
    if hl and kind == 'vent' and hl in PH:
        a, b = PH[hl]
        pulse = 0.18 + 0.06 * math.sin(t * 4)
        c.set_source_rgba(*YEL, pulse); c.rectangle(X(a) - 6, gy, max(12, X(b) - X(a) + 12), gh); c.fill()
    # trace up to 'upto' (fraction), animated from 'upto0'
    u0, u1 = st.get('upto0', st.get('upto', 1)), st.get('upto', 1)
    dur = st.get('_dur', 1)
    frac = u0 + (u1 - u0) * ease(tl / max(0.5, dur * 0.8))
    def curve(fn, upto, col, width, dash=None, alpha=1.0):
        c.set_source_rgba(*col, alpha); c.set_line_width(width)
        if dash:
            c.set_dash(dash)
        n = 500
        for i in range(n + 1):
            tm = tmax * upto * i / n
            px, py = X(tm), Y(fn(tm))
            (c.move_to if i == 0 else c.line_to)(px, py)
        c.stroke(); c.set_dash([])
        return X(tmax * upto), Y(fn(tmax * upto))
    base = (lambda tm: ap_vent(tm)) if kind == 'vent' else (lambda tm: ap_node(tm))
    curve(base, 1.0, WHITE, 2, [6, 8], 0.18)
    px, py = curve(base, max(0.002, frac), WHITE, 5)
    if frac < 0.999:
        glow(c, px, py, 9, YEL)
    drug = st.get('drug')
    if drug:
        fn = (lambda tm: ap_vent(tm, drug)) if kind == 'vent' else (lambda tm: ap_node(tm, drug))
        da = ease(tl / 1.5) if st.get('_drugnew') else 1
        curve(fn, 1.0, YEL, 5, [14, 9], da)
        text(c, gx + gw - 10, gy + 40, st.get('druglabel', 'with drug'), 26, YEL, True, 'r', da)
    if st.get('khigh'):
        c.set_source_rgba(*K, 0.9); c.set_dash([10, 8]); c.set_line_width(4)
        c.move_to(gx, Y(-78)); c.line_to(X(70), Y(-78)); c.stroke(); c.set_dash([])
        text(c, X(75), Y(-70), 'high outside K⁺: rest rises', 24, K, True)
    # phase numbers
    if kind == 'vent' and st.get('phases', True):
        for lab, tm, dv in (('0', 71.5, -45), ('1', 80, 16), ('2', 180, 16), ('3', 340, 10), ('4', 425, -14), ('4', 30, -14)):
            if tm / tmax <= frac + 0.01:
                on = hl and lab == hl[-1]
                text(c, X(tm) + (14 if lab == '0' else 0), Y(ap_vent(tm)) - dv, lab, 34 if on else 28, YEL if on else DIM, True, 'c')
    if kind == 'node':
        text(c, X(60), Y(-48), '4: slow drift up', 24, ORANGE, True)
        text(c, X(250), Y(20), '0: Ca²⁺ upstroke', 24, CA, True)
    for k, s in st.get('notes', []):
        text(c, gx + 10, gy + 40 + 34 * k, s, 26, YEL)


# =================================================================== membrane with channels
_BG = None


def bg_ions():
    global _BG
    if _BG is None:
        rr = np.random.default_rng(3)
        _BG = dict(out=[(rr.uniform(0, 1), rr.uniform(0, 1), rr.uniform(0, 6.28), i % 7) for i in range(46)],
                   inn=[(rr.uniform(0, 1), rr.uniform(0, 1), rr.uniform(0, 6.28), i % 7) for i in range(42)])
    return _BG


def draw_drug(c, x, y, name, a=1.0):
    for dx, dy in ((0, 0), (14, -8), (-14, -8), (0, 16), (14, 8), (-14, 8)):
        glow(c, x + dx, y + dy, 8, YEL, a)
    text(c, x, y - 34, name, 24, YEL, True, 'c', a)


def w_mem(c, r, st, t, tl):
    x, y, w, h = r
    panel(c, r, st.get('title'))
    my = y + h * 0.5; th = 120
    top, bot = my - th / 2, my + th / 2
    # outside / inside tint
    text(c, x + 28, y + (90 if st.get('title') else 50), 'OUTSIDE the cell', 24, (0.6, 0.75, 1.0))
    text(c, x + 28, y + h - 30, 'INSIDE the cell', 24, (1.0, 0.75, 0.55))
    # background ions (gradients)
    bgi = bg_ions(); show_bg = st.get('bg', True)
    if show_bg:
        for (u, v, ph, k) in bgi['out']:
            col = NA if k < 5 else (CA if k < 6 else K)
            px = x + 40 + (w - 80) * u + 8 * math.sin(t * 0.7 + ph); py = y + 110 + (top - y - 150) * v + 6 * math.cos(t * 0.9 + ph)
            glow(c, px, py, 8, col, 0.75)
        for (u, v, ph, k) in bgi['inn']:
            col = K if k < 6 else NA
            px = x + 40 + (w - 80) * u + 8 * math.sin(t * 0.7 + ph); py = bot + 40 + (y + h - bot - 100) * v + 6 * math.cos(t * 0.8 + ph)
            glow(c, px, py, 8, col, 0.75)
    # bilayer
    c.set_source_rgba(0.55, 0.42, 0.30, 0.9); c.rectangle(x + 10, top + 14, w - 20, th - 28); c.fill()
    for yy in (top + 8, bot - 8):
        xx = x + 18
        while xx < x + w - 10:
            g = cairo.RadialGradient(xx - 3, yy - 3, 0, xx, yy, 9)
            g.add_color_stop_rgb(0, 1, .97, .9); g.add_color_stop_rgb(1, .80, .70, .55)
            c.set_source(g); c.arc(xx, yy, 8.5, 0, 6.283); c.fill(); xx += 19
    chans = st.get('chans', [])
    n = len(chans)
    active = st.get('active', []); block = st.get('block', {}); rates = st.get('rates', {})
    for i, nm in enumerate(chans):
        cx = x + w * (i + 0.5) / n
        info = CH[nm]; on = nm in active
        col = info['col']
        cw = 92 if nm != 'NaK' else 120
        a = 1.0 if on or not active else 0.55
        # channel body: two halves with pore gap
        for side in (-1, 1):
            rrect(c, cx - cw / 2 if side < 0 else cx + 7, top - 26, cw / 2 - 7, th + 52, 16)
            g = cairo.LinearGradient(cx - cw / 2, 0, cx + cw / 2, 0)
            g.add_color_stop_rgba(0, *(v * .6 for v in col), a); g.add_color_stop_rgba(.5, *col, a); g.add_color_stop_rgba(1, *(v * .6 for v in col), a)
            c.set_source(g); c.fill()
        if on:
            c.set_source_rgba(*col, 0.35 + 0.15 * math.sin(t * 5)); c.set_line_width(4)
            rrect(c, cx - cw / 2 - 6, top - 32, cw + 12, th + 64, 20); c.stroke()
        # label
        text(c, cx, bot + 70, info['name'], 26, col if a > .9 else DIM, True, 'c')
        text(c, cx, bot + 100, info['sub'], 20, DIM, False, 'c')
        # Nav gates
        if nm == 'Nav':
            ns = st.get('nav', 'closed')
            # m gate (outer flap)
            ang = 0 if ns == 'closed' else -1.2
            c.save(); c.translate(cx - 10, top - 26); c.rotate(ang)
            c.set_source_rgba(1, 1, 1, 0.9); c.set_line_width(7); c.move_to(0, 0); c.line_to(26, 0); c.stroke(); c.restore()
            text(c, cx + 58, top - 20, 'm', 26, WHITE, True)
            # h gate ball on chain
            hb = (cx, bot + 30) if ns == 'inact' else (cx + 34, bot + 52)
            c.set_source_rgba(1, 1, 1, 0.6); c.set_line_width(3); c.move_to(cx + 36, bot + 20); c.line_to(*hb); c.stroke()
            glow(c, hb[0], hb[1], 12, (1, 0.5, 0.5), 0.95)
            text(c, hb[0] + 22, hb[1] + 8, 'h', 26, (1, 0.6, 0.6), True)
        # ion flux
        if on and nm not in block:
            ion = info['ion']; rate = rates.get(nm, 4.0); T = 1.6
            npart = max(1, int(rate * T))
            fade = ease(tl / 0.6)
            for j in range(npart):
                u = (t / T + j / npart + i * 0.37) % 1.0
                sx = cx + 70 * math.sin(j * 2.4 + i)
                if info['d'] > 0:   # inward: outside -> inside
                    y0, y1 = top - 130, bot + 140
                else:
                    y0, y1 = bot + 140, top - 130
                if u < 0.35:
                    k = u / 0.35; px = sx + (cx - sx) * ease(k); py = y0 + ((top - 10 if info['d'] > 0 else bot + 10) - y0) * ease(k)
                elif u < 0.6:
                    k = (u - 0.35) / 0.25; px = cx
                    py = (top - 10) + (th + 20) * k if info['d'] > 0 else (bot + 10) - (th + 20) * k
                else:
                    k = (u - 0.6) / 0.4; px = cx + (sx - cx) * ease(k) * 1.3
                    py = ((bot + 10) if info['d'] > 0 else (top - 10)) + (y1 - ((bot + 10) if info['d'] > 0 else (top - 10))) * ease(k)
                al = fade * min(1, u * 6, (1 - u) * 6)
                glow(c, px, py, 10, ion, al)
            if nm == 'NaK':  # pump: K in as well
                for j in range(2):
                    u = (t / T + j / 2 + 0.25) % 1.0
                    py = top - 120 + (th + 260) * u
                    glow(c, cx + 20, py, 10, K, fade * min(1, u * 6, (1 - u) * 6))
        if nm in block:
            ba = ease(tl / 1.0) if st.get('_blocknew') else 1
            draw_drug(c, cx, my, block[nm], ba)
            c.set_source_rgba(*RED, 0.85 * ba); c.set_line_width(7)
            c.move_to(cx - 30, top - 70); c.line_to(cx + 30, top - 10); c.move_to(cx + 30, top - 70); c.line_to(cx - 30, top - 10); c.stroke()
            if on:  # ions piling up, blocked
                ion = info['ion']
                for j in range(4):
                    yy = (top - 60 if info['d'] > 0 else bot + 60) + 10 * math.sin(t * 3 + j)
                    glow(c, cx - 45 + 30 * j, yy, 10, ion, 0.8)
    # legend
    lx = x + w - 360; ly = y + 50 if not st.get('title') else y + 100
    for k_, (col, s) in enumerate(((NA, 'Na⁺'), (K, 'K⁺'), (CA, 'Ca²⁺'))):
        glow(c, lx + 110 * k_, ly - 8, 9, col); text(c, lx + 110 * k_ + 18, ly, s, 24, col)


# =================================================================== ECG
def ecg_wave(tt, rhythm='sinus', mods=None):
    """returns (mV, list of beat dicts) for strip time tt (s)"""
    m = dict(pr=1, qrs=1, qt=1, rate=1)
    if mods:
        m.update(mods)
    g = lambda x, mu, s, a: a * math.exp(-0.5 * ((x - mu) / s) ** 2)
    v = 0.0
    hr = {'sinus': 72, 'brady': 45, 'tachy': 125, 'avb1': 70, 'svt': 180, 'wpw': 75}.get(rhythm, 72) * m['rate']
    if rhythm in ('sinus', 'brady', 'tachy', 'avb1', 'svt', 'wpw'):
        rr = 60 / hr; k = math.floor(tt / rr); out = []
        for b in (k - 1, k, k + 1):
            t0 = b * rr
            pr = (0.16 if rhythm != 'avb1' else 0.34) * m['pr'] * (0.75 if rhythm == 'wpw' else 1)
            qrsw = 0.035 * m['qrs']; qt = (0.38 if rhythm != 'tachy' else 0.32) * m['qt'] * (0.8 if rhythm == 'svt' else 1)
            if rhythm != 'svt':
                v += g(tt, t0, 0.025, 0.15)
            q = t0 + pr
            if rhythm == 'wpw':
                v += 0.35 * max(0, min(1, (tt - (q - 0.06)) / 0.06)) * (tt < q + 0.02)
            v += g(tt, q, qrsw * 0.4, -0.12) + g(tt, q + qrsw, qrsw * 0.45, 1.25) + g(tt, q + 2 * qrsw, qrsw * 0.45, -0.25)
            v += g(tt, q + qt - 0.09, 0.05 * m['qt'], 0.32)
            out.append(dict(p=t0, q=q, s=q + 2.6 * qrsw, tend=q + qt))
        return v, out
    if rhythm == 'af':
        v += 0.05 * math.sin(tt * 37) + 0.04 * math.sin(tt * 51 + 1) + 0.03 * math.sin(tt * 23 + 2)
        rng = random.Random(9); tq = -1.0; out = []
        while tq < tt + 2:
            tq += rng.uniform(0.38, 1.05)
            v += g(tt, tq, 0.016, 1.2) + g(tt, tq + 0.03, 0.015, -0.2) + g(tt, tq + 0.25, 0.05, 0.25)
        return v, out
    if rhythm == 'flutter':
        f = (tt * 5.0) % 1.0; v += -0.25 * f + 0.12
        for b in range(int(tt / 0.8) - 1, int(tt / 0.8) + 2):
            q = b * 0.8 + 0.1; v += g(tt, q, 0.014, 1.2) + g(tt, q + 0.03, 0.014, -0.2)
        return v, []
    if rhythm == 'avb3':
        for b in range(int(tt / 0.75) - 1, int(tt / 0.75) + 2):
            v += g(tt, b * 0.75, 0.025, 0.15)
        for b in range(int(tt / 1.6) - 1, int(tt / 1.6) + 2):
            q = b * 1.6 + 0.3; v += g(tt, q, 0.05, 1.0) + g(tt, q + 0.08, 0.05, -0.5) + g(tt, q + 0.45, 0.07, -0.3)
        return v, []
    if rhythm == 'vt':
        ph = (tt * 2.8) % 1.0
        v += 1.1 * math.sin(2 * math.pi * ph) * (1 if ph < 0.5 else 0.6)
        return v, []
    if rhythm == 'vf':
        v += 0.5 * math.sin(tt * 31) * math.sin(tt * 3.1) + 0.3 * math.sin(tt * 47 + 1) + 0.2 * math.sin(tt * 19)
        return v, []
    if rhythm == 'torsades':
        env = 0.4 + 0.6 * abs(math.sin(tt * 1.4))
        v += env * math.sin(tt * 30)
        return v, []
    return v, []


def w_ecg(c, r, st, t, tl):
    x, y, w, h = r
    panel(c, r, st.get('title', 'ECG'))
    gx, gy, gw, gh = x + 30, y + 70, w - 60, h - 110
    # paper grid
    c.set_line_width(1)
    for i in range(0, int(gw), 20):
        c.set_source_rgba(1, 0.4, 0.4, 0.10 if i % 100 else 0.22); c.move_to(gx + i, gy); c.line_to(gx + i, gy + gh); c.stroke()
    for j in range(0, int(gh), 20):
        c.set_source_rgba(1, 0.4, 0.4, 0.10 if j % 100 else 0.22); c.move_to(gx, gy + j); c.line_to(gx + gw, gy + j); c.stroke()
    win = st.get('win', 3.0); rhythm = st.get('rhythm', 'sinus'); mods = st.get('mods')
    speed = 0 if st.get('frozen') else 1
    t0 = t * speed - win
    mid = gy + gh * 0.62; amp = gh * 0.42
    Xs = lambda tt: gx + gw * (tt - t0) / win
    beats = []
    def trace(md, col, width, dash=None, alpha=1):
        c.set_source_rgba(*col, alpha); c.set_line_width(width)
        if dash:
            c.set_dash(dash)
        for i in range(0, 601):
            tt = t0 + win * i / 600
            v, bs = ecg_wave(tt, rhythm, md)
            (c.move_to if i == 0 else c.line_to)(Xs(tt), mid - amp * v)
        c.stroke(); c.set_dash([])
    trace(None if st.get('drugmods') else mods, (0.45, 1.0, 0.6), 4)
    if st.get('drugmods'):
        trace(st['drugmods'], YEL, 4, [12, 8], ease(tl / 1.5))
    _, bs = ecg_wave(t0 + win * 0.5, rhythm, st.get('drugmods') or mods)
    hl = st.get('hl')
    if hl and bs:
        b = [bb for bb in bs if Xs(bb['p']) > gx + 40 and Xs(bb['tend']) < gx + gw - 20]
        if b:
            b = b[0]
            seg = {'P': (b['p'] - 0.05, b['p'] + 0.05), 'PR': (b['p'] - 0.04, b['q']), 'QRS': (b['q'] - 0.02, b['s']),
                   'QT': (b['q'] - 0.02, b['tend']), 'T': (b['tend'] - 0.16, b['tend'])}.get(hl)
            if seg:
                c.set_source_rgba(*YEL, 0.22); c.rectangle(Xs(seg[0]), gy, Xs(seg[1]) - Xs(seg[0]), gh); c.fill()
                text(c, (Xs(seg[0]) + Xs(seg[1])) / 2, gy + 40, hl, 34, YEL, True, 'c')
    if st.get('label'):
        text(c, x + w - 30, y + 46, st['label'], 28, YEL, True, 'r')


# =================================================================== heart conduction diagram
HP = dict(SA=(-215, -215), AV=(-25, -30), HIS=(5, 45), APEX=(30, 250), RBB=(-95, 215), LBB=(140, 200))


def heart_outline(c, cx, cy, s):
    c.new_path()
    c.move_to(cx - 60 * s, cy - 290 * s)
    c.curve_to(cx - 300 * s, cy - 310 * s, cx - 330 * s, cy - 60 * s, cx - 250 * s, cy + 60 * s)
    c.curve_to(cx - 170 * s, cy + 200 * s, cx - 20 * s, cy + 290 * s, cx + 40 * s, cy + 320 * s)
    c.curve_to(cx + 180 * s, cy + 230 * s, cx + 330 * s, cy + 80 * s, cx + 300 * s, cy - 110 * s)
    c.curve_to(cx + 280 * s, cy - 290 * s, cx + 80 * s, cy - 330 * s, cx - 60 * s, cy - 290 * s)
    c.close_path()


def w_heart(c, r, st, t, tl):
    x, y, w, h = r
    panel(c, r, st.get('title', 'The heart\'s electrical wiring'))
    s = min(w / 760, (h - 100) / 700); cx, cy = x + w / 2, y + h / 2 + 30 * s
    P = lambda k: (cx + HP[k][0] * s, cy + HP[k][1] * s)
    mode = st.get('mode', 'normal')
    period = {'brady': 1.5, 'tachy': 0.55, 'normal': 1.0}.get(mode, 1.0) * st.get('period', 1.0)
    avd = st.get('slow_av', 1.0)
    cyc = (t % (period * (1 + 0.15 * (avd - 1)))) / (period * (1 + 0.15 * (avd - 1)))
    a0, a1 = 0.0, 0.12; v0 = 0.27 + 0.15 * (avd - 1); v1 = v0 + 0.06; w0, w1 = v1, v1 + 0.13
    atr_act = ease((cyc - a0) / (a1 - a0)) * (1 - ease((cyc - 0.35) / 0.2))
    ven_act = ease((cyc - w0) / (w1 - w0)) * (1 - ease((cyc - 0.75) / 0.2))
    ven_on = True
    if mode == 'avb3':
        ven_on = False
        vc = (t % 1.8) / 1.8; ven_act = ease(vc / 0.13) * (1 - ease((vc - 0.45) / 0.2))
    if mode in ('af',):
        atr_act = 0
    if mode == 'vf':
        ven_act = 0
    # contraction squeeze
    sq_a = 1 - 0.03 * atr_act; sq_v = 1 - 0.035 * ven_act
    # heart body
    c.save(); c.translate(cx, cy); c.scale(1, sq_v); c.translate(-cx, -cy)
    heart_outline(c, cx, cy, s)
    g = cairo.RadialGradient(cx - 80 * s, cy - 120 * s, 40 * s, cx, cy, 380 * s)
    g.add_color_stop_rgb(0, 0.78, 0.30, 0.30); g.add_color_stop_rgb(1, 0.40, 0.10, 0.12)
    c.set_source(g); c.fill_preserve(); c.set_source_rgba(1, 0.7, 0.7, 0.5); c.set_line_width(3); c.stroke()
    # chambers
    def blob(px, py, rx, ry, col, a, sc=1.0):
        c.save(); c.translate(cx + px * s, cy + py * s); c.scale(rx * s * sc, ry * s * sc); c.arc(0, 0, 1, 0, 6.283); c.restore()
        c.set_source_rgba(*col, a); c.fill()
    for (px, py, rx, ry, nm) in ((-160, -150, 110, 95, 'RA'), (130, -170, 105, 85, 'LA')):
        blob(px, py, rx, ry, (0.25, 0.08, 0.10), 0.85, sq_a)
        blob(px, py, rx, ry, ORANGE, 0.55 * atr_act, sq_a)
    for (px, py, rx, ry, nm) in ((-110, 90, 120, 150, 'RV'), (120, 80, 130, 175, 'LV')):
        blob(px, py, rx, ry, (0.25, 0.08, 0.10), 0.85)
        blob(px, py, rx, ry, ORANGE, 0.55 * ven_act)
    for nm, (px, py) in (('RA', (-160, -150)), ('LA', (130, -170)), ('RV', (-120, 110)), ('LV', (130, 100))):
        text(c, cx + px * s, cy + py * s + 10, nm, 30, (1, 0.85, 0.85), True, 'c', 0.8)
    c.restore()
    # AF chaos
    if mode == 'af':
        rr = random.Random(int(t * 12))
        for _ in range(14):
            px = cx + rr.uniform(-260, 230) * s; py = cy + rr.uniform(-260, -90) * s
            glow(c, px, py, 7, ORANGE, 0.9)
    if mode == 'vf':
        rr = random.Random(int(t * 12))
        for _ in range(16):
            glow(c, cx + rr.uniform(-220, 240) * s, cy + rr.uniform(-10, 260) * s, 8, ORANGE, 0.9)
    # conduction system lines
    c.set_line_width(7 * s + 2)
    def path(pts, lit):
        c.set_source_rgba(*(YEL if lit else (0.95, 0.85, 0.6)), 0.95 if lit else 0.55)
        c.move_to(*pts[0])
        for p in pts[1:]:
            c.line_to(*p)
        c.stroke()
    his_lit = v0 <= cyc < v1 + 0.05 and mode not in ('avb3', 'af')
    path([P('SA'), (cx - 120 * s, cy - 120 * s), P('AV')], a0 <= cyc < a1 + 0.05 and mode != 'af')
    path([P('AV'), P('HIS')], his_lit)
    path([P('HIS'), (cx - 20 * s, cy + 140 * s), P('RBB')], his_lit or (w0 <= cyc < w1))
    path([P('HIS'), (cx + 60 * s, cy + 130 * s), P('LBB')], his_lit or (w0 <= cyc < w1))
    # purkinje branches
    rr = random.Random(4)
    for base in ('RBB', 'LBB'):
        bx, by = P(base)
        for k in range(5):
            ang = -1.2 - 0.35 * k if base == 'LBB' else -1.95 + 0.35 * k
            ex, ey = bx + math.cos(ang) * 110 * s * (1 if base == 'LBB' else -1) ** 0, by + math.sin(ang) * 110 * s
            c.set_line_width(3); c.set_source_rgba(*(YEL if w0 <= cyc < w1 + 0.05 else (0.95, 0.85, 0.6)), 0.7)
            c.move_to(bx, by); c.line_to(ex, ey); c.stroke()
    # nodes
    sa = P('SA'); av = P('AV')
    glow(c, *sa, 16 * s + 6, YEL if cyc < 0.1 and mode != 'af' else ORANGE, 1)
    avcol = RED if mode in ('avb3',) else (YEL if a1 <= cyc < v0 + 0.02 else ORANGE)
    glow(c, *av, 14 * s + 6, avcol, 1)
    if mode == 'avb3':
        c.set_source_rgba(*RED, 1); c.set_line_width(6)
        c.move_to(av[0] - 22, av[1] - 22); c.line_to(av[0] + 22, av[1] + 22); c.move_to(av[0] + 22, av[1] - 22); c.line_to(av[0] - 22, av[1] + 22); c.stroke()
    # labels
    lab = st.get('labels', True)
    if lab:
        for k_, (pt, s_, dx, dy) in {'SA': (sa, 'SA node', -40, -40), 'AV': (av, 'AV node', 40, -16),
                                      'HIS': (P('HIS'), 'Bundle of His', 30, 10), 'PK': (P('LBB'), 'Purkinje fibres', -10, 60)}.items():
            on = st.get('hl') == k_
            text(c, pt[0] + dx, pt[1] + dy, s_, 30 if on else 24, YEL if on else WHITE, True, 'l' if dx > 0 else 'r')
    # special modes
    if mode == 'reentry':
        ox, oy, rad = cx + 140 * s, cy + 120 * s, 70 * s
        c.set_source_rgba(1, 1, 1, 0.5); c.set_line_width(3); c.arc(ox, oy, rad, 0, 6.283); c.stroke()
        a = t * 4.5; glow(c, ox + rad * math.cos(a), oy + rad * math.sin(a), 12, YEL)
        text(c, ox, oy + rad + 44, 're-entry circuit', 26, YEL, True, 'c')
    if mode == 'wpw':
        ax0, ay0, ax1, ay1 = cx + 230 * s, cy - 110 * s, cx + 250 * s, cy + 10 * s
        c.set_source_rgba(*YEL, 0.6 + 0.4 * math.sin(t * 6)); c.set_line_width(8); c.move_to(ax0, ay0); c.line_to(ax1, ay1); c.stroke()
        text(c, ax1 + 18, ay1 + 10, 'accessory pathway', 24, YEL, True, 'r' if ax1 > x + w - 260 else 'l')
    if mode in ('ectopic', 'latent'):
        ex, ey = cx + 60 * s, cy + 230 * s
        pul = 0.5 + 0.5 * math.sin(t * 7)
        glow(c, ex, ey, 14, RED, 0.6 + 0.4 * pul)
        text(c, ex + 26, ey + 8, 'ectopic focus' if mode == 'ectopic' else 'latent pacemaker', 24, RED, True)
    if st.get('note'):
        text(c, x + w / 2, y + h - 30, st['note'], 26, YEL, True, 'c')


# =================================================================== cards, map, signal, title
def wrap(c, s, size, maxw, bold=False):
    font(c, size, bold); words = s.split(); lines = []; cur = ''
    for wd in words:
        tst = (cur + ' ' + wd).strip()
        if c.text_extents(tst).x_advance > maxw and cur:
            lines.append(cur); cur = wd
        else:
            cur = tst
    if cur:
        lines.append(cur)
    return lines


def w_card(c, r, st, t, tl):
    x, y, w, h = r
    panel(c, r)
    col = st.get('col', YEL)
    text(c, x + 40, y + 70, st.get('title', ''), 40, col)
    items = st.get('items', []); n = st.get('n', len(items))
    fs = 40 if h > 900 else 32
    lh = int(fs * 1.3)
    yy = y + 150
    for i, it in enumerate(items):
        if i < n:
            a = ease((tl - 0.25 * max(0, i - (st.get('_n0', 0)))) / 0.6) if i >= st.get('_n0', 0) else 1
        else:
            a = 0
        lines = wrap(c, it, fs, w - 150)
        glow(c, x + 56, yy - fs * 0.3, 10, col, max(a, 0.25))
        for j, ln in enumerate(lines):
            text(c, x + 90, yy + lh * j, ln, fs, WHITE, False, 'l', 0.22 + 0.78 * a)
        yy += lh * len(lines) + fs
        if yy > y + h - 40:
            break


CLASSES = [('I', 'Na⁺ channel blockers', 'IA quinidine · IB lidocaine · IC flecainide', NA),
           ('II', 'β-blockers', 'metoprolol · esmolol · propranolol', ORANGE),
           ('III', 'K⁺ channel blockers', 'amiodarone · sotalol · dofetilide', K),
           ('IV', 'Ca²⁺ channel blockers', 'verapamil · diltiazem', CA),
           ('Other', 'Miscellaneous', 'adenosine · digoxin · ivabradine · Mg²⁺', (0.95, 0.75, 0.95))]


def w_map(c, r, st, t, tl):
    x, y, w, h = r
    panel(c, r, st.get('title', 'Vaughan Williams classification'))
    hl = st.get('hl', []); n = st.get('n', 5)
    rh = (h - 110) / 5
    for i, (cl, tg, ex, col) in enumerate(CLASSES[:n]):
        yy = y + 80 + i * rh
        on = not hl or cl in hl
        a = 1 if on else 0.35
        rrect(c, x + 24, yy, w - 48, rh - 16, 18); c.set_source_rgba(*col, 0.16 * a + (0.12 if cl in hl else 0)); c.fill()
        text(c, x + 50, yy + rh / 2 + 4, 'Class ' + cl if cl != 'Other' else 'Others', 34, col, True, 'l', a)
        text(c, x + 280, yy + rh / 2 - 10, tg, 30, WHITE, True, 'l', a)
        text(c, x + 280, yy + rh / 2 + 28, ex, 24, DIM, False, 'l', a)


def w_signal(c, r, st, t, tl):
    x, y, w, h = r
    panel(c, r, st.get('title'))
    nodes = st.get('nodes', []); n = st.get('n', len(nodes)); blk = st.get('block')
    rowh = (h - 120) / max(1, len(nodes))
    for i, (lab, col) in enumerate(nodes[:n]):
        yy = y + 90 + i * rowh
        a = ease((tl - 0.3 * (i - st.get('_n0', 0))) / 0.6) if i >= st.get('_n0', 0) else 1
        rrect(c, x + 120, yy, w - 240, rowh * 0.62, 22); c.set_source_rgba(*col, 0.25 * a); c.fill_preserve()
        c.set_source_rgba(*col, 0.9 * a); c.set_line_width(3); c.stroke()
        text(c, x + w / 2, yy + rowh * 0.31 + 11, lab, 32, WHITE, True, 'c', a)
        if i + 1 < n:
            ay0, ay1 = yy + rowh * 0.62 + 4, yy + rowh - 4
            c.set_source_rgba(1, 1, 1, 0.7 * a); c.set_line_width(4); c.move_to(x + w / 2, ay0); c.line_to(x + w / 2, ay1); c.stroke()
            c.move_to(x + w / 2 - 12, ay1 - 14); c.line_to(x + w / 2, ay1); c.line_to(x + w / 2 + 12, ay1 - 14); c.stroke()
        if blk and blk[0] == i:
            draw_drug(c, x + 70, yy + rowh * 0.31, '', 1)
            text(c, x + w - 110, yy + rowh * 0.31 + 11, blk[1], 28, YEL, True, 'l')
            c.set_source_rgba(*RED, 0.9); c.set_line_width(6)
            bx, by = x + w - 140, yy + rowh * 0.31
            c.move_to(bx - 18, by - 18); c.line_to(bx + 18, by + 18); c.move_to(bx + 18, by - 18); c.line_to(bx - 18, by + 18); c.stroke()


def w_title(c, r, st, t, tl):
    x, y, w, h = r
    a = ease(tl / 0.8)
    lines = wrap(c, st.get('big', ''), 76, w - 80, True)
    yy = y + h / 2 - 60 * len(lines) / 2
    for ln in lines:
        text(c, x + w / 2, yy, ln, 76, WHITE, True, 'c', a); yy += 88
    for ln in wrap(c, st.get('small', ''), 38, w - 120):
        text(c, x + w / 2, yy + 20, ln, 38, YEL, False, 'c', a); yy += 50


WIDGETS = dict(ap=w_ap, mem=w_mem, ecg=w_ecg, heart=w_heart, card=w_card, map=w_map, signal=w_signal, title=w_title)


def slots(n):
    if LAND:
        top, bottom = 215, 860
        if n == 1:
            return [(60, top, 1800, bottom - top)]
        ww = (1800 - 30 * (n - 1)) / n
        return [(60 + i * (ww + 30), top, ww, bottom - top) for i in range(n)]
    top, bottom = 230, 1490
    if n == 1:
        return [(50, top, 980, bottom - top)]
    if n == 2:
        hh = (bottom - top - 30) / 2
        return [(50, top, 980, hh), (50, top + hh + 30, 980, hh)]
    hh = (bottom - top - 60) / 3
    return [(50, top + i * (hh + 30), 980, hh) for i in range(3)]


# =================================================================== captions
KEYCOL = [('sodium', NA), ('Sodium', NA), ('potassium', K), ('Potassium', K), ('calcium', CA), ('Calcium', CA)]


SPK_COL = {'F': (1.0, 0.55, 0.62), 'M': (0.45, 0.75, 1.0)}


def draw_caption(c, s, a, spk=None):
    if spk is None:
        spk, s = split_speaker(s)
    if spk:
        rrect(c, W / 2 - 60, 880 if LAND else 1496, 120, 8, 4); c.set_source_rgba(*SPK_COL[spk], 0.9 * a); c.fill()
    fs = 46
    cw, maxl = (1720, 2) if LAND else (960, 4)
    lines = wrap(c, s, fs, cw, True)
    while len(lines) > maxl and fs > 32:
        fs -= 3; lines = wrap(c, s, fs, cw + 20, True)
    y0 = 940 if LAND else 1590
    font(c, fs, True)
    for i, ln in enumerate(lines[:5]):
        words = ln.split(' '); tw = c.text_extents(ln).x_advance; xx = (W - tw) / 2; sp = c.text_extents(' ').x_advance
        for wd in words:
            col = WHITE
            for kw, kc in KEYCOL:
                if wd.startswith(kw):
                    col = kc
            text(c, xx, y0 + int(fs * 1.25) * i, wd, fs, col, True, 'l', a)
            font(c, fs, True); xx += c.text_extents(wd).x_advance + sp


# =================================================================== timeline, audio, render
TTS_CACHE = os.environ.get('MEDVID_TTS_CACHE', os.path.expanduser('~/.cache/medvid_tts'))


VOICES = {'F': os.environ.get('MEDVID_VOICE_F', 'piper'), 'M': os.environ.get('MEDVID_VOICE_M', 'am_fenrir')}
KOKORO_DIR = os.environ.get('MEDVID_KOKORO', '/home/claude/kokoro')
_KOK = None


def split_speaker(s):
    """'F|text' or 'M|text' -> ('F', 'text'); plain text -> (None, text)"""
    if len(s) > 2 and s[1] == '|' and s[0] in 'FM':
        return s[0], s[2:]
    return None, s


def tts(script, d):
    global _KOK
    import hashlib
    d = TTS_CACHE   # shared cache: a sentence spoken once is reused by every video
    os.makedirs(d, exist_ok=True)
    meta = []
    for i, (s, cue) in enumerate(script):
        spk, txt = split_speaker(s)
        if spk and VOICES[spk] == 'piper':
            import re as _re
            spk, s = None, txt
            for a_, b_ in ((r'\bSA\b', 'S-A'), (r'\bAV\b', 'A-V'), (r'\bPR\b', 'P-R'), (r'\bQRS\b', 'Q-R-S'), (r'\bQT\b', 'Q-T'),
                           (r'\bSVT\b', 'S-V-T'), (r'\bECG\b', 'E-C-G'), (r'\bhERG\b', 'H-E-R-G'), (r'\bIKr\b', 'I-K-r'), (r'\bAMP\b', 'A-M-P')):
                s = _re.sub(a_, b_, s)
        if spk:
            sp = cue.get('speed', 1.0) if isinstance(cue, dict) else 1.0
            p = f'{d}/k_' + hashlib.md5(f'kokoro|{VOICES[spk]}|{sp}|{txt}'.encode()).hexdigest()[:16] + '.wav'
            if not os.path.exists(p):
                if _KOK is None:
                    from kokoro_onnx import Kokoro
                    _KOK = Kokoro(f'{KOKORO_DIR}/kokoro-v1.0.onnx', f'{KOKORO_DIR}/voices-v1.0.bin')
                a, srk = _KOK.create(txt, voice=VOICES[spk], speed=sp, lang='en-us')
                wv = wave.open(p, 'wb'); wv.setnchannels(1); wv.setsampwidth(2); wv.setframerate(srk)
                wv.writeframes((np.clip(a, -1, 1) * 32767).astype(np.int16).tobytes()); wv.close()
        else:
            p = f'{d}/' + hashlib.md5((VOICE + '|1.08|' + s).encode()).hexdigest()[:16] + '.wav'
            if not os.path.exists(p):
                subprocess.run(['python3', '-m', 'piper', '-m', VOICE, '-f', p, '--length-scale', '1.08', '--sentence-silence', '0.25'],
                               input=s.encode(), check=True, capture_output=True)
        wv = wave.open(p); sr = wv.getframerate(); x = np.frombuffer(wv.readframes(wv.getnframes()), np.int16).astype(np.float32) / 32768
        nz = np.where(np.abs(x) > 0.01)[0]; x = x[max(0, nz[0] - 300): nz[-1] + 3000]
        rms = np.sqrt(np.mean(x[np.abs(x) > 0.02] ** 2)) if (np.abs(x) > 0.02).any() else 0.1
        x = x * (0.12 / max(rms, 1e-3))          # same loudness for both voices
        meta.append((x, sr))
    return meta


def build_timeline(script, audio, gap=0.6):
    tl, cur = [], 1.4
    for (s, cue), (x, sr) in zip(script, audio):
        dur = len(x) / sr
        hold = cue.get('hold', 0)
        tl.append(dict(start=cur, dur=dur, text=s, cue=cue, x=x, sr=sr))
        cur += dur + cue.get('gap', 0.42 if split_speaker(s)[0] else gap) + hold
    return tl, cur + 2.5


def mix_audio(tl, total, out):
    SR = 44100; N = int(total * SR) + SR
    voice = np.zeros(N, np.float32)
    for e in tl:
        x = e['x']; sr = e['sr']
        y = np.interp(np.arange(int(len(x) * SR / sr)) / SR * sr, np.arange(len(x)), x)
        o = int(e['start'] * SR); voice[o:o + len(y)] += y[:N - o]
    voice /= np.abs(voice).max() + 1e-9; voice *= 0.9
    t = np.arange(N) / SR; rng = np.random.default_rng(1)
    note = lambda m: 440 * 2 ** ((m - 69) / 12)
    chords = [[57, 60, 64], [53, 57, 60], [48, 55, 60], [55, 59, 62]]
    pad = np.zeros(N, np.float32); bar = 4.0
    for k in range(int(total / bar) + 2):
        cds = chords[k % 4]; s0 = k * bar
        i0, i1 = max(0, int((s0 - 0.6) * SR)), min(N, int((s0 + bar + 1.2) * SR))
        if i1 <= i0:
            continue
        tt = t[i0:i1] - s0
        env = np.clip((tt + 0.6) / 1.2, 0, 1) * np.clip((bar + 1.2 - tt) / 1.4, 0, 1)
        sig = np.zeros(i1 - i0, np.float32)
        for m in cds:
            for det in (-0.1, 0.1):
                sig += np.sin(2 * np.pi * note(m) * 2 ** (det / 12) * tt + rng.uniform(0, 6)) / 2
        sig += 0.6 * np.sin(2 * np.pi * note(cds[0] - 12) * tt)
        pad[i0:i1] += sig * env * 0.05
    from scipy.signal import lfilter
    a = np.exp(-2 * np.pi * 1500 / SR); pad = lfilter([1 - a], [1, -a], pad).astype(np.float32)
    venv = np.convolve(np.abs(voice), np.ones(int(0.15 * SR)) / int(0.15 * SR), mode='same')
    mix = pad * (1 - 0.6 * np.clip(venv * 18, 0, 1)) + voice
    fl = int(2 * SR); mix[-fl:] *= np.linspace(1, 0, fl)
    mix /= np.abs(mix).max() / 0.95
    wv = wave.open(out, 'wb'); wv.setnchannels(1); wv.setsampwidth(2); wv.setframerate(SR)
    wv.writeframes((mix * 32767).astype(np.int16).tobytes()); wv.close()


def render_video(meta, script, outdir, stills=None):
    os.makedirs(outdir, exist_ok=True)
    audio = tts(script, f'{outdir}/tts')
    tl, total = build_timeline(script, audio)
    if stills is None:
        mix_audio(tl, total, f'{outdir}/audio.wav')
    # resolve sticky states per sentence
    states = []; cur = {}; show = ['title']
    for i, e in enumerate(tl):
        cue = e['cue']; new = {}
        for k, v in cue.items():
            if k in WIDGETS:
                prev = dict(cur.get(k, {}))
                if v.get('reset'):
                    prev = {}
                if 'upto' in v:
                    prev['upto0'] = prev.get('upto', 0 if not v.get('reset') else 0)
                    if v.get('from') is not None:
                        prev['upto0'] = v['from']
                else:
                    prev.pop('upto0', None)
                prev['_drugnew'] = 'drug' in v and v.get('drug') != prev.get('drug')
                prev['_blocknew'] = 'block' in v
                if 'n' in v:
                    prev['_n0'] = prev.get('n', 0) if not v.get('reset') else 0
                prev.update(v); prev['_t0'] = e['start']; prev['_dur'] = e['dur']
                cur[k] = prev
        if 'show' in cue:
            show = cue['show']
        if cue.get('head'):
            head = cue['head']
        elif i == 0:
            head = None
        states.append((e['start'], dict(show=list(show), head=head, st={k: dict(v) for k, v in cur.items()})))
    nfr = int(total * FPS)
    tmp = f'{outdir}/video_tmp.mp4'
    frames = range(nfr) if stills is None else [int(tl[i]['start'] * FPS + 45) for i in stills]
    ff = None if stills is not None else subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgra', '-s', f'{W}x{H}', '-r', str(FPS), '-i', '-',
                           '-i', f'{outdir}/audio.wav', '-c:v', 'libx264', '-preset', 'superfast', '-crf', '21', '-pix_fmt', 'yuv420p',
                           '-c:a', 'aac', '-b:a', '160k', '-shortest', '-movflags', '+faststart', tmp], stdin=subprocess.PIPE)
    surf = cairo.ImageSurface(cairo.FORMAT_ARGB32, W, H)
    si = 0
    for f in frames:
        t = f / FPS
        si = 0
        while si + 1 < len(states) and states[si + 1][0] <= t:
            si += 1
        start, S = states[si]
        c = cairo.Context(surf)
        g = cairo.LinearGradient(0, 0, 0, H)
        g.add_color_stop_rgb(0, 0.06, 0.10, 0.17); g.add_color_stop_rgb(0.55, 0.09, 0.07, 0.10); g.add_color_stop_rgb(1, 0.14, 0.07, 0.05)
        c.set_source(g); c.paint()
        # header
        rrect(c, 50, 70, 300, 52, 16); c.set_source_rgba(0.36, 0.2, 0.92, 0.95); c.fill()
        text(c, 200, 106, meta.get('tag', f"Video {meta['n']} of {meta.get('of', 9)}"), 28, WHITE, True, 'c')
        text(c, 380, 108, meta['short'], 28, DIM, False)
        if S.get('head'):
            text(c, 54, 186, S['head'], 48, WHITE, True)
        sh = S['show']
        if t < 1.4 and si == 0:
            sh = ['title']
        for rect, wn in zip(slots(len(sh)), sh):
            st = S['st'].get(wn, {})
            if wn == 'title' and not st:
                st = dict(big=meta['title'], small=meta.get('sub', ''), _t0=0)
            WIDGETS[wn](c, rect, st, t, t - st.get('_t0', 0))
        # caption for the active sentence
        e = tl[si]
        if t >= e['start'] - 0.05 and t <= e['start'] + e['dur'] + 0.5:
            a = min(1, (t - e['start'] + 0.2) / 0.25, (e['start'] + e['dur'] + 0.5 - t) / 0.25)
            spk, txt = split_speaker(e['text'])
            draw_caption(c, meta['cap'](txt), max(0, a), spk)
        # end card
        if t > total - 2.5:
            a = ease((t - (total - 2.5)) / 0.6)
            c.set_source_rgba(0.03, 0.04, 0.07, 0.85 * a); c.paint()
            text(c, W / 2, H / 2 - 80, meta['title'], 56, WHITE, True, 'c', a)
            text(c, W / 2, H / 2, meta.get('next', ''), 36, YEL, False, 'c', a)
        surf.flush()
        if ff is None:
            surf.write_to_png(f'{outdir}/still_{f:06d}.png'); continue
        ff.stdin.write(bytes(surf.get_data()))
        if f % 900 == 0:
            print(f"{meta['n']}: frame {f}/{nfr}", flush=True)
    if ff is None:
        return None, total
    ff.stdin.close(); ff.wait()
    final = f"{outdir}/{meta['file']}"
    os.replace(tmp, final)
    print('DONE', final, round(total, 1), 's')
    return final, total

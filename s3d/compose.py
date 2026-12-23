"""Compose a rendered s3d shot into narrated 9:16 + 16:9 clips with labels, banners and captions.
python3 compose.py SCENE   (reads TXT dict literal from scenes/SCENE.py, frames from frames/SCENE)"""
import sys, os, json, ast, subprocess, hashlib, re
sys.path.insert(0, '/home/claude/series')
import numpy as np, cairo
import engine as E

name = sys.argv[1]; S3 = '/home/claude/s3d'
src = f'{S3}/frames/{name}'; outd = f'{S3}/out'; os.makedirs(outd, exist_ok=True)
tree = ast.parse(open(f'{S3}/scenes/{name}.py').read())
TXT = [ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign) and getattr(n.targets[0], 'id', '') == 'TXT'][0]
FPS = 24
tr = json.load(open(f'{src}/track.json'))['track']; NF = len(tr)
SR = 44100; CACHE = '/home/claude/lec/cache'
VOICES = {'F': ('/home/claude/tts/v.onnx', 1.07), 'M': ('/home/claude/tts/male/ryan_med.onnx', 1.10)}
SAY = TXT.get('say', {})
_V = {}


def synth(spk, text):
    path, ls = VOICES[spk]
    key = hashlib.md5(f'{path}|{ls}|s3d|{text}'.encode()).hexdigest()[:20]; f = f'{CACHE}/s3d_{key}.npy'
    if os.path.exists(f):
        return np.load(f)
    from piper import PiperVoice, SynthesisConfig
    if path not in _V:
        _V[path] = PiperVoice.load(path)
    v = _V[path]; s = text
    for a, b in SAY.items():
        s = re.sub(r'\b' + re.escape(a) + r'\b', b, s)
    sents = [x for x in re.split(r'(?<=[.!?])\s+', s.strip()) if x]; out = []
    for i, ss in enumerate(sents):
        cfg = SynthesisConfig(length_scale=ls, noise_scale=0.7, noise_w_scale=0.9)
        a = np.concatenate([c.audio_float_array for c in v.synthesize(ss, cfg)]).astype(np.float32); sr = v.config.sample_rate
        a = np.interp(np.arange(int(len(a) * SR / sr)) * sr / SR, np.arange(len(a)), a).astype(np.float32)
        nz = np.where(np.abs(a) > 0.01)[0]; a = a[max(0, nz[0] - 300):nz[-1] + 1500]
        out.append(a)
        if i < len(sents) - 1:
            out.append(np.zeros(int(0.30 * SR), np.float32))
    a = np.concatenate(out); rms = np.sqrt(np.mean(a[np.abs(a) > 0.02] ** 2)); a = a * (0.12 / max(rms, 1e-3))
    np.save(f, a); return a


LABCOL = {'w': (1, 1, 1), 'y': E.YEL, 'r': E.RED if hasattr(E, 'RED') else (1, 0.4, 0.4), 'b': (0.5, 0.8, 1.0), 'g': (0.45, 1.0, 0.6)}


def label(c, x, y, lx, ly, s, col, a, side, size):
    c.set_source_rgba(*col, 0.85 * a); c.set_line_width(3); c.move_to(x, y); c.line_to(lx, ly); c.stroke()
    E.glow(c, x, y, 7, col, a)
    E.font(c, size, True); tw = c.text_extents(s).x_advance
    bx = lx + 8 if side == 'l' else lx - 8 - tw
    E.rrect(c, bx - 12, ly - size + 2, tw + 24, size * 1.45, 12); c.set_source_rgba(0.02, 0.03, 0.06, 0.62 * a); c.fill()
    E.text(c, lx + (8 if side == 'l' else -8), ly + size * 0.17, s, size, col, True, side, a)


def fade(t, a, b, k=0.4):
    return max(0.0, min(1.0, (t - a) / k, (b - t) / k))


def overlay(c, W, H, fr, t, total, tl, wide):
    P = tr[str(min(fr, NF - 1))]
    hw = H * 9 / 16 if wide else W; hx = (W * 0.06) if wide else 0
    px = lambda k: (hx + P[k][0] * hw, P[k][1] * H)
    if wide:
        g = cairo.LinearGradient(W * 0.36, 0, W * 0.52, 0); g.add_color_stop_rgba(0, 0, 0, 0, 0); g.add_color_stop_rgba(1, 0.01, 0.01, 0.02, 0.72)
        c.set_source(g); c.rectangle(W * 0.36, 0, W * 0.64, H); c.fill()
    if not wide:
        g = cairo.LinearGradient(0, 0, 0, 300); g.add_color_stop_rgba(0, 0, 0, 0, 0.65); g.add_color_stop_rgba(1, 0, 0, 0, 0)
        c.set_source(g); c.rectangle(0, 0, W, 300); c.fill()
    tx, ty = 60, 90
    tag = TXT.get('tag', '3D')
    E.font(c, 25, True); tw = c.text_extents(tag).x_advance + 40
    E.rrect(c, tx - 6, ty - 22, tw, 50, 16); c.set_source_rgba(0.85, 0.2, 0.25, 0.95); c.fill()
    E.text(c, tx - 6 + tw / 2, ty + 12, tag, 25, E.WHITE, True, 'c')
    E.text(c, tx - 4, ty + 92, TXT['title'], 46 if not wide else 44, E.WHITE, True)
    sz = 30 if not wide else 26
    for (k, s, t0, t1, side, col) in TXT.get('labels', []):
        a = fade(t, t0, t1)
        if a <= 0 or k not in P or not (0.02 < P[k][0] < 0.98 and 0.05 < P[k][1] < 0.95) or P[k][2] <= 0:
            continue
        x, y = px(k); off = TXT.get('lab_off', {}).get(k, (0, 0))
        lx = (hx + 40) if side == 'l' else (hx + hw - 40)
        label(c, x, y, lx, y + off[1], s, LABCOL[col], a, side, sz)
    # banner (key point)
    cur = [(m, s) for (m, s) in TXT.get('banners', []) if t >= m]
    if cur:
        m0, s = cur[-1]; aa = min(1, (t - m0) / 0.5)
        if wide:
            bxc, by = W * 0.70, 300; E.font(c, 30, True); bw = min(W * 0.5, c.text_extents(s).x_advance + 60)
        else:
            bxc, by = W / 2, 1420; E.font(c, 32, True); bw = min(W - 60, c.text_extents(s).x_advance + 60)
        E.rrect(c, bxc - bw / 2, by, bw, 66, 22); c.set_source_rgba(0.03, 0.04, 0.07, 0.8 * aa); c.fill()
        c.set_source_rgba(*E.ORANGE, aa); E.rrect(c, bxc - bw / 2, by, 10, 66, 5); c.fill()
        E.text(c, bxc, by + 44, s, 32 if not wide else 30, E.YEL, True, 'c', aa)
    if not wide:
        g = cairo.LinearGradient(0, 1500, 0, H); g.add_color_stop_rgba(0, 0, 0, 0, 0); g.add_color_stop_rgba(0.35, 0, 0, 0, 0.6)
        g.add_color_stop_rgba(1, 0, 0, 0, 0.8); c.set_source(g); c.rectangle(0, 1500, W, H - 1500); c.fill()
    for e in tl:
        if e['start'] - 0.05 <= t <= e['start'] + e['dur'] + 0.4:
            aa = max(0, min(1, (t - e['start'] + 0.2) / 0.25, (e['start'] + e['dur'] + 0.4 - t) / 0.25))
            if wide:
                E.font(c, 38, True); lines = E.wrap(c, e['text'], 38, W * 0.40, True)
                yy = H * 0.55 - 26 * (len(lines) - 1)
                c.set_source_rgba(*E.draw_caption.__globals__['SPK_COL'][e['spk']], 0.9 * aa); E.rrect(c, W * 0.70 - 60, yy - 70, 120, 8, 4); c.fill()
                for ln in lines:
                    E.text(c, W * 0.70, yy, ln, 38, E.WHITE, True, 'c', aa); yy += 52
            else:
                E.draw_caption(c, e['text'], aa, e['spk'])
    if t < 0.5:
        c.set_source_rgba(0, 0, 0, 1 - t / 0.5); c.paint()
    if t > total - 1.0:
        c.set_source_rgba(0, 0, 0, E.ease((t - total + 1.0) / 1.0)); c.paint()


def fname(s):
    return re.sub(r'[^A-Za-z0-9 .\-]', '', s.replace('·', '-').replace('–', '-').replace('+', ' plus ')).strip()


def main():
    tl, prev = [], 0.0
    for (t0, s) in TXT['lines']:
        spk, tx = s[0], s[2:]
        x = synth(spk, tx); st = max(t0, prev + 0.35)
        tl.append(dict(start=st, dur=len(x) / SR, text=tx, spk=spk, x=x, sr=SR)); prev = st + len(x) / SR
    total = max(NF / FPS, prev + 1.4)
    print(name, 'narration ends %.1f, frames %.1f, clip %.1f' % (prev, NF / FPS, total), flush=True)
    wav = f'/tmp/s3d_{name}.wav'; E.mix_audio(tl, total + 0.5, wav)
    pad = max(0, total - NF / FPS); base = fname(f"3D - {TXT['title']}")
    for wide in (False, True):
        W, H = (1920, 1080) if wide else (1080, 1920)
        E.W = W                                   # draw_caption centres on E.W
        out = f'{outd}/{base} ({"16x9" if wide else "9x16"}).mp4'
        if wide:
            vf = (f'[0:v]tpad=stop_mode=clone:stop_duration={pad:.2f},split[a][c];'
                  f'[c]scale={W}:-2,crop={W}:{H},boxblur=40:2,eq=brightness=-0.22:saturation=0.75[bg];'
                  f'[a]scale=-2:{H}:flags=lanczos[fg];[bg][fg]overlay={W * 0.06:.0f}:0[b];'
                  f'[b][1:v]overlay=format=auto,format=yuv420p[v]')
        else:
            vf = f'[0:v]scale={W}:{H}:flags=lanczos,tpad=stop_mode=clone:stop_duration={pad:.2f}[b];[b][1:v]overlay=format=auto,format=yuv420p[v]'
        ff = subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-framerate', '24', '-i', f'{src}/%04d.jpg',
                               '-f', 'rawvideo', '-pix_fmt', 'bgra', '-s', f'{W}x{H}', '-r', str(FPS), '-i', '-', '-i', wav,
                               '-filter_complex', vf, '-map', '[v]', '-map', '2:a', '-c:v', 'libx264', '-preset', 'veryfast', '-crf', '19',
                               '-c:a', 'aac', '-b:a', '160k', '-t', f'{total:.2f}', '-movflags', '+faststart', out + '.tmp.mp4'], stdin=subprocess.PIPE)
        surf = cairo.ImageSurface(cairo.FORMAT_ARGB32, W, H)
        for fr in range(int(total * FPS)):
            c = cairo.Context(surf); c.set_operator(cairo.OPERATOR_CLEAR); c.paint(); c.set_operator(cairo.OPERATOR_OVER)
            overlay(c, W, H, fr, fr / FPS, total, tl, wide)
            surf.flush(); ff.stdin.write(bytes(surf.get_data()))
        ff.stdin.close(); ff.wait()
        if ff.returncode == 0:
            os.replace(out + '.tmp.mp4', out); print('wrote', out, flush=True)
    fmt = lambda s: '%02d:%02d:%02d,%03d' % (s // 3600, s % 3600 // 60, s % 60, (s - int(s)) * 1000)
    with open(f'{outd}/{base} (English).srt', 'w') as f:
        for i, e in enumerate(tl):
            f.write(f'{i + 1}\n{fmt(e["start"])} --> {fmt(e["start"] + e["dur"] + 0.3)}\n{e["text"]}\n\n')


if __name__ == '__main__':
    main()

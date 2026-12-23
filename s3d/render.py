"""Generic CPU shot renderer: bpy scene script -> per-frame glTF -> Jolteon fast -> JPG over a studio backdrop.
python3 render.py SCENE [--frames a-b] [--every N] [--rres 810x1440] [--still]"""
import sys, os, time, json, subprocess, argparse, math
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument('scene'); ap.add_argument('--frames'); ap.add_argument('--every', type=int, default=1)
ap.add_argument('--rres', default='810x1440'); ap.add_argument('--out'); ap.add_argument('--track-only', action='store_true')
A = ap.parse_args()
S3 = '/home/claude/s3d'; J = '/home/claude/rust3d/jolteon/target/release/jolteon'
OUT = A.out or f'{S3}/frames/{A.scene}'; os.makedirs(OUT, exist_ok=True); TMP = f'{OUT}/_tmp'; os.makedirs(TMP, exist_ok=True)
sys.path.insert(0, S3)
import bpy
from mathutils import Vector
from bpy_extras.object_utils import world_to_camera_view
import cv2
import kit
kit.reset()
g = {'__name__': 'scene', '__file__': f'{S3}/scenes/{A.scene}.py'}
exec(open(g['__file__']).read(), g)
sc = bpy.context.scene; cam = sc.camera; NF = g['NF']; META = g.get('META', {}); LM = g.get('LM', {})
W, H = 1080, 1920
sc.render.resolution_x, sc.render.resolution_y = W, H
rw, rh = [int(x) for x in A.rres.split('x')]


def backdrop():
    y, x = np.mgrid[0:H, 0:W].astype(np.float32)
    top, bot = np.array(META.get('bg_top', (0.035, 0.05, 0.10))), np.array(META.get('bg_bot', (0.008, 0.01, 0.025)))
    v = (y / H)[..., None]; img = top * (1 - v) + bot * v
    cx, cy = W * 0.5, H * 0.42; d = np.sqrt(((x - cx) / W) ** 2 + ((y - cy) / H) ** 2)
    img = img + np.array(META.get('bg_glow', (0.05, 0.07, 0.13)))[None, None] * np.exp(-(d / 0.32) ** 2)[..., None]
    return (img[..., ::-1] * 255).astype(np.float32)


BG = backdrop()


def export(path):
    bpy.ops.object.select_all(action='DESELECT')
    vl = bpy.context.view_layer.objects
    for o in vl:
        if o.type in ('MESH', 'CURVE', 'CAMERA', 'LIGHT') and not o.hide_render:
            o.select_set(True)
    bpy.ops.export_scene.gltf(filepath=path, use_selection=True, export_cameras=True, export_lights=True,
                              export_apply=True, export_animations=False, export_yup=True)


def jrender(glb, png):
    mode = META.get('mode', 'fast').replace('--taa 8', '--taa 4').split()
    cmd = [J, 'render', glb, '--mode', *mode, '--res', f'{rw}x{rh}', '--env', META.get('env', 'product_dark_rim'),
           '--env-bg-ev', '-12', '--ev', str(META.get('ev', 0.6)), '--tone', META.get('tone', 'agx'), '--transparent', '--no-strict', '--out', png]
    if META.get('env_rot') is not None:
        cmd += ['--env-rot', str(META['env_rot'])]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if not os.path.exists(png):
        raise RuntimeError(r.stdout[-800:] + r.stderr[-800:])


frames = list(range(NF))
if A.frames:
    a, b = [int(x) for x in A.frames.split('-')]; frames = list(range(a, min(b, NF - 1) + 1))
frames = frames[::A.every]
trp = f'{OUT}/track.json'
track = json.load(open(trp))['track'] if os.path.exists(trp) else {}
t0 = time.time(); n = 0
for f in frames:
    fp = f'{OUT}/{f:04d}.jpg'
    g['frame'](f)
    bpy.context.view_layer.update()
    pos = {}
    for k, fn in LM.items():
        p = fn() if callable(fn) else fn
        v = world_to_camera_view(sc, cam, Vector(tuple(p))); pos[k] = [round(v.x, 4), round(1 - v.y, 4), round(v.z, 2)]
    track[str(f)] = pos
    if os.path.exists(fp) or A.track_only:
        continue
    for k in ('a.png',):
        if os.path.exists(f'{TMP}/{k}'):
            os.remove(f'{TMP}/{k}')
    export(f'{TMP}/a.glb'); jrender(f'{TMP}/a.glb', f'{TMP}/a.png')
    im = cv2.imread(f'{TMP}/a.png', cv2.IMREAD_UNCHANGED).astype(np.float32)
    im = cv2.resize(im, (W, H), interpolation=cv2.INTER_CUBIC)
    al = np.clip(im[..., 3:4] / 255.0, 0, 1)
    out = im[..., :3] * al + BG * (1 - al)
    xk = g['xray_k'](f) if 'xray_k' in g else 0.0
    if xk > 0.01:                     # x-ray pass: chosen objects drawn through everything else, with a soft halo
        hid = {o.name: o.hide_render for o in bpy.data.objects}
        keep = set(o.name for o in g['XRAY']())
        for o in bpy.data.objects:
            if o.type in ('MESH', 'CURVE') and o.name not in keep:
                o.hide_render = True
        export(f'{TMP}/x.glb'); jrender(f'{TMP}/x.glb', f'{TMP}/x.png')
        for o in bpy.data.objects:
            o.hide_render = hid[o.name]
        xi = cv2.resize(cv2.imread(f'{TMP}/x.png', cv2.IMREAD_UNCHANGED).astype(np.float32), (W, H), interpolation=cv2.INTER_CUBIC)
        xa = np.clip(xi[..., 3:4] / 255.0, 0, 1)
        halo = cv2.GaussianBlur(xa[..., 0], (0, 0), 18)[..., None]
        hc = np.array(g.get('XRAY_HALO', (60, 170, 255)), np.float32)   # BGR
        out = out * (1 - xk * xa) + xi[..., :3] * xa * xk
        out = out + hc * np.clip(halo * 1.6 - xa, 0, 1) * xk * 0.55
    if 'post' in g:
        out = g['post'](f, out)
    cv2.imwrite(fp, np.clip(out, 0, 255).astype(np.uint8), [cv2.IMWRITE_JPEG_QUALITY, 92])
    n += 1
    if n % 10 == 1:
        json.dump({'shot': A.scene, 'fps': 24, 'frames': NF, 'track': track}, open(trp, 'w'))
    print(f'frame {f} {(time.time() - t0) / n:.2f} s/frame', flush=True)
json.dump({'shot': A.scene, 'fps': 24, 'frames': NF, 'track': track}, open(trp, 'w'))
print('SHOT DONE', A.scene, n, 'frames', round(time.time() - t0), 's', flush=True)

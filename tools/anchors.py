"""python3 tools/anchors.py FILM CLIP : where each labelled 3D part is on the screen in every rendered frame -> films/FILM/anch_CLIP.json"""
import sys,os,json; FILM,CLIP=sys.argv[1:3]; ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ns={}; exec(open(f'{ROOT}/films/{FILM}/edit.py').read(),ns); scene,env,fr=ns['CLIPS'][CLIP]
os.environ.update(env); src=open(ROOT+'/tools/scene.py').read(); src=src[:src.index('os.makedirs(os.path.dirname(_OUT)')]; __file__=ROOT+'/tools/scene.py'; sys.argv=['scene.py',FILM,scene,'0','/tmp/none%03d.jpg','1','720','1280']; exec(src)
from bpy_extras.object_utils import world_to_camera_view as _w2c
_spec={}
for l in ns['LABELS']:
    if l[3]==CLIP: _spec[l[4]]=l[5]
_out={k:[] for k in _spec}
for _f in fr:
    frame(_f); f=_f; bpy.context.view_layer.update(); _c=scn.camera
    for _k,_e in _spec.items(): _p=eval(_e); _u=_w2c(scn,_c,Vector([float(q) for q in _p])); _out[_k].append([round(_u.x,4),round(1-_u.y,4)])
json.dump(dict(frames=list(fr),uv=_out),open(f'{ROOT}/films/{FILM}/anch_{CLIP}.json','w')); print(CLIP,{k:(v[0],v[-1]) for k,v in _out.items()})

"""python3 tools/hand.py NN : for films whose LABELS give the pointer by eye as [(frame,x,y),...]; writes anch_CLIP.json with one position per rendered frame"""
import sys,os,json,numpy as np; H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+f'/films/{sys.argv[1]}/'; ns={}; exec(open(H+'script.py').read(),ns); exec(open(H+'edit.py').read(),ns); out={}
for l in ns['LABELS']:
    k=np.array(l[5],float); fr=list(ns['CLIPS'][l[3]][2]); d=out.setdefault(l[3],dict(frames=fr,uv={}))
    v=[[round(float(np.interp(f,k[:,0],k[:,j])),4) for j in (1,2)] for f in fr]; assert d['uv'].get(l[4],v)==v,('same name, two places',l[4]); d['uv'][l[4]]=v
for c,d in out.items(): json.dump(d,open(H+f'anch_{c}.json','w'))
print(FILM if 0 else sys.argv[1],{c:len(d['uv']) for c,d in out.items()})

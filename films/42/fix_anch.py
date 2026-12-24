"""run once after anchors.py: small pointer corrections checked by eye on the rendered frames"""
import json,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__))
def go(clip,sh={},abs_={}):
    p=f'{H}/anch_{clip}.json'; d=json.load(open(p)); assert not d.get('fixed'),'already fixed'
    for k,(dx,dy) in sh.items(): d['uv'][k]=[[round(u+dx,4),round(v+dy,4)] for u,v in d['uv'][k]]
    for k,(f,x,y) in abs_.items(): d['uv'][k]=[[round(float(np.interp(q,f,x)),4),round(float(np.interp(q,f,y)),4)] for q in d['frames']]
    d['fixed']=1; json.dump(d,open(p,'w'))
go('perf',{},{'A hole through the wall':([0],[.4886],[.795])})
go('pump',{},{'Mitochondria':([0],[.19],[.70])})
go('stomach',{'Antrum':(.14,.025),'Exit of the stomach':(.045,.002)})
go('ulcer',{'Dead tissue':(0,-.007),'New vessels':(-.033,0),'Scar':(0,-.02)})
go('pylori',{},{'Tails (flagella)':([42,56,72],[.115,.17,.184],[.092,.159,.207])})

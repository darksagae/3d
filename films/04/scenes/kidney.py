# aorta, the two kidneys and their arteries, seen from the front (the person's right is on the left). 0-20 normal, 20-130 a plaque narrows the artery of the left kidney, 60-170 that kidney shrinks, 170-199 loop
exec(open(HERE+'/leglib.py').read()); r=R3(2)
def bean(P,d0):   # kidney: an ellipsoid with a hollow on the inner side
    q=P*A_([1/1.05,1/.62,1/1.85]); d=(np.linalg.norm(q,axis=-1)-1)*.72; h=.62-np.linalg.norm((P-A_([-1.28,0,0]))*A_([1,.9,.62]),axis=-1); k=.30; t=np.clip(.5+.5*(d-h)/k,0,1); return h*(1-t)+d*t+k*t*(1-t)+.0*d0
KV,KF,KN=solid([((0,0,0),(0,0,.1),.5,.5,1)],(-1.5,-1.1,-2.3),(1.5,1.1,2.3),.05,.2,bean); m=vmat('kid',rough=.34,bump=.22,ns=3,coat=.5,mott=.12); kc=np.tile(A_([.50,.13,.105]),(len(KV),1))*(1+.07*nz(KV,1.6,3)+.04*nz(KV,5,4))[:,None]; KO=[]
for s in (-1,1): Q=KV*A_([s,1,1]); KO.append((cmesh(f'k{s}',Q,KF if s>0 else KF[:,::-1],kc,m),Q,s,A_([2.62*s,.35,-.55-.12*(s<0)*3]),-.17*s))
adm=F_('adr',(.86,.62,.28),bump=.4,nscale=4,coat=.3); av,af=ico(4); ab=av*A_([.72,.24,.34]); ab[:,2]+=.30*np.exp(-(ab[:,0]/.28)**2); ab[:,2]-=.16*ab[:,0]**2; ad=data(ab*(1+.05*nz(av,3,4))[:,None],af,adm); AD=[(inst(ad),s) for s in (-1,1)]
from scipy.interpolate import splprep,splev
def spl(P,n): t,_=splprep(A_(P,float).T,s=0,k=min(3,len(P)-1)); return A_(splev(np.linspace(0,1,n),t)).T
ar=F_('art',(.74,.07,.05),bump=.12,coat=.45); ve=F_('ven',(.20,.18,.47),bump=.12,coat=.45); ur=F_('ure',(.86,.72,.50),bump=.15,coat=.35)
tube(spl([(0,.1,5.2),(0,.05,2),(0,0,0),(.03,.0,-2.6)],60),.44,ar,24); [tube(spl([(0,0,-2.45),(.45*s,-.02,-3.1),(1.0*s,.1,-4.2),(1.5*s,.4,-5.4)],40),.29,ar,18) for s in (-1,1)]
tube(spl([(-1.02,.55,5.2),(-1.0,.42,2),(-.98,.40,0),(-.95,.40,-2.7),(-1.5,.6,-4.4),(-1.9,.7,-5.6)],70),.50,ve,24)
# right side: artery runs behind the great vein; left vein crosses in front of the aorta
RA=spl([(-.3,.35,.0),(-1.0,.95,-.15),(-1.55,.62,-.52),(-1.95,.42,-.80)],60); tube(RA,.185,ar,16); LP=spl([(.30,-.05,-.42),(.85,-.25,-.72),(1.35,-.22,-.84),(1.98,.12,-.70)],90); LA=obj(np.zeros((90*21,3)),grid(90,21),ar)
tube(spl([(1.95,.12,-.10),(1.3,-.42,.22),(.5,-.62,.42),(-.3,-.55,.42),(-.85,.05,.35)],70),.22,ve,16); tube(spl([(-1.95,.28,-.72),(-1.55,.18,-.55),(-1.1,.3,-.35)],40),.22,ve,16)
[tube(spl([(1.85*s,.45,-.95-.36*(s<0)),(1.62*s,.50,-1.7),(1.52*s,.55,-3.0),(1.25*s,.6,-4.5),(1.15*s,.7,-5.6)],60),.105,ur,12) for s in (-1,1)]
# arteries inside: a window ring that shows the plaque at the narrow place
def tbv(P,rad,n=21):
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[0,1.,0]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(T,N); a=np.linspace(0,2*np.pi,n); return (P[:,None]+rad[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+np.sin(a)[None,:,None]*B[:,None])).reshape(-1,3)
yl=F_('plq',(.90,.72,.34),bump=.3,coat=.3); PV=[inst(ball(yl,4,(.12,.09,.07),b=.15,seed=k),LP[30]+A_(o)) for k,o in ((1,(-.02,-.13,.02)),(2,(.10,-.10,-.06)),(3,(-.10,-.09,.09)))]
view=std((.9,-16.5,2.2),(.0,0,-.62),lens=39,fs=20)
def frame(f):
    k=ss(f,20,130); sh=ss(f,60,170); p=(f%40)/40.; pu=float(sm(p/.2)*(1-sm((p-.25)/.6))); u=np.linspace(0,1,90); rad=.190*(1-.66*k*np.exp(-((u-.34)/.085)**2))*(1+.03*pu)*(1-.18*sh*sm((u-.4)/.2)); setv(LA,tbv(LP,rad))
    for i,o in enumerate(PV): o.scale=(max(.001,k*1.0),)*3
    for o,Q,s,pos,t in KO:
        z=1-.30*sh*(s>0); W=Q*z; W=np.column_stack([W[:,0]*math.cos(t)+W[:,2]*math.sin(t),W[:,1],-W[:,0]*math.sin(t)+W[:,2]*math.cos(t)]); W=W+pos+A_([-.25*sh*(s>0),0,0]); setv(o,W); setc(o,paint(kc,.55*sh*(s>0),(.52,.30,.25)))
    for o,s in AD: z=1-.30*sh*(s>0); put(o,(2.18*s-.18*sh*(s>0),.30,-.62-.30*(s<0)+1.98*z),(0,.12*s,0))

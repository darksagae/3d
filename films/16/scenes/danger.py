# real brain, seen from the left front (0-140): blood collects over the surface under the skull (24-120) and presses the brain aside
O=organ('brain'); C0=A_([0,-90,1562.]); K=1/21.; e=empty(); gm=F_('gm',(.80,.56,.52),bump=.30,nscale=3,mottled=.16,coat=.35); cb=F_('cbm',(.70,.44,.42),bump=.5,nscale=9,coat=.3); st=F_('stm',(.88,.76,.66),bump=.2,coat=.3); B=[]
for k,(V,F) in O.items():
    if k=='wm': continue
    o=obj((V-C0)*K,F,cb if k=='cbl' else st if k in('pons','med','mid') else gm); o.parent=e; B.append((o,(V-C0)*K))
from scipy.spatial import cKDTree as KD
A=np.vstack([V for _,V in B]); v,f_=ico(6); D0=A_([1.0,-.35,.45]); D0/=np.linalg.norm(D0); Cc=A_([.0,.3,.2]); w=A-Cc; L_=np.linalg.norm(w,axis=1); kd=KD(w/L_[:,None])
cs=v@D0; pick=cs>.62; ids=np.where(pick)[0]; idm=-np.ones(len(v),int); idm[ids]=np.arange(len(ids)); FF=f_[pick[f_].all(1)]; dirs=v[ids]; rad=np.array([L_[j].max() for j in kd.query_ball_point(dirs,.10)]); 
E_=np.vstack([FF[:,[0,1]],FF[:,[1,2]],FF[:,[2,0]]]); nb=[[] for _ in range(len(v))]
for a,b in E_: nb[a].append(b); nb[b].append(a)
ri=dict(zip(ids,rad))
for _ in range(12): ri={i:(ri[i]*.4+.6*np.mean([ri[j] for j in nb[i]]) if nb[i] else ri[i]) for i in ids}
rad=np.array([ri[i] for i in ids]); ang=np.arccos(np.clip(dirs@D0,-1,1)); wob=1+.10*np.sin(5*np.arctan2(dirs[:,2],dirs[:,1]))+.06*nz(dirs,4,3); blm=F_('hem',(.36,.015,.02),rough=.22,bump=.18,nscale=2.5,mottled=.25,coat=.7); H=obj(np.zeros((len(ids),3)),idm[FF],blm); H.parent=e
view=std((8.5,-13.5,3.2),(.2,0,.35),fs=30)
def frame(f):
    e.rotation_euler=(0,0,.16*math.sin(2*np.pi*f/280)); g=ss(f,24,120); R=.06+.60*g**.7; t=np.clip(1-(ang/(R*wob))**2,0,1)**.5; setv(H,Cc+dirs*(rad-.22+(.22+.20*g)*t*min(1,g*12)-.25*(t<=0))[:,None]); H.hide_render=g<=0
    for o,V in B: q=V-Cc; n=q/(np.linalg.norm(q,axis=1)[:,None]+1e-9); k=np.exp(-((1-n@D0)/.16)); setv(o,V-D0[None]*(.26*g*k)[:,None])

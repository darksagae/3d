# helper T cells disappear over the years as viruses multiply. 0..200. DRUG=1: played as recovery (viruses go, cells return)
exec(open(HERE+'/lib.py').read()); DR=bool(os.environ.get('DRUG')); r=R3(6); T=[]; P=[]
for _ in range(4000):
    p=A_([r.uniform(-3.1,3.1),r.uniform(-.2,2.2),r.uniform(-5.6,5.6)])
    if all(np.linalg.norm((p-q)*A_([1,.35,1]))>1.42 for q in P): P.append(p)
    if len(P)>=22: break
for i,p in enumerate(P): T.append((Tcell(.68,i+2),p,r.permutation(22)[0]/22.))
od=np.argsort(r.uniform(0,1,len(T))); vz=hivirus(.30,cut=False,cone=False,nsp=9); hide(vz['e'],True); ms=[c.data for c in vz['e'].children]; cp=[(c.data,tuple(c.location),tuple(c.rotation_euler),tuple(c.scale)) for c in vz['e'].children]
VV=[]
for i in range(64):
    e=empty(); [inst(d,l,ro,s,e) for d,l,ro,s in cp]; VV.append((e,A_([r.uniform(-3.3,3.3),r.uniform(-1.6,1.),r.uniform(-5.8,5.8)]),r.uniform(0,6,3),r.uniform()))
view=std((.3,-15,.6),(0,0,0)); fr_=ball(F_('deb',(.60,.66,.78),bump=.4),3,(1,.8,.8),b=.25)
DB=[(inst(fr_),i,r.normal(0,1,3)) for i in range(len(T)) for _ in range(7)]
def frame(f):
    g=f if not DR else 190-f*.93; n=len(T)
    for k,i in enumerate(od):
        c,p,_=T[i]; t0=22+k*7.6; u=ss(g,t0,t0+16); keep=k>=n-3; u=0 if keep else u; c.at(p+.10*np.sin(f*.05+i+A_([0,1,2])),(0,.1*math.sin(f*.04+i),0),sc=max(1-.25*u,1e-3)); hide(c.e,u>.72)
        for o,j,v in DB:
            if j==i: q=(g-t0-11)/26.; put(o,p+v*(.35+.9*max(q,0)),v*3+f*.02,s=.16*max(0,1-q)+1e-3,hide=keep or DR or q<=0 or q>=1)
    for i,(e,p,rt,u) in enumerate(VV): w=ss(g,u*150-10,u*150+10); put(e,p+.18*np.sin(f*.05+rt),rt+f*.01,s=max(w,1e-3)); hide(e,w<=.02)

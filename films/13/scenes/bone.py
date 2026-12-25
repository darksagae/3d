# the wall of the skull, cut open (0-180): the marrow between the two plates fills with young cells and grows; the outer plate becomes thin, thin spikes of bone stand up
exec(open(HERE+'/lib.py').read()); r=R3(17); RC_=9.; CZ=-9.6; bn=F_('bn',(.90,.82,.66),rough=.55,bump=.35,nscale=6,mottled=.12,coat=.15); sk=F_('skn',(.60,.36,.25),rough=.55,bump=.25,nscale=6,coat=.15); mu=F_('scp',(.80,.50,.36),rough=.5,bump=.3,nscale=5,coat=.2)
NA=60; TH_=np.linspace(-.52,.52,NA)
def slabm(m): 
    F=[]; 
    for ring in range(4):
        for i in range(NA-1): a=ring*NA; b=((ring+1)%4)*NA; F.append([a+i,a+i+1,b+i+1,b+i])
    return obj(np.zeros((4*NA,3)),np.array(F),m)
wv=lambda s,k:.035*np.sin(TH_*k+s)+.02*np.sin(TH_*k*2.3+s*2)
def slab(o,r0,r1,yf,s): 
    P=[]
    for rr,y,q in ((r0,yf,s),(r1,yf,s+2),(r1,yf+4.5,s+2),(r0,yf+4.5,s)): R_=rr+wv(q,23); P.append(np.column_stack([R_*np.sin(TH_),np.full(NA,y),R_*np.cos(TH_)+CZ]))
    setv(o,np.vstack(P))
INN,OUT,SCP,SKN,BK=[slabm(m) for m in (bn,bn,mu,sk,F_('mrb',(.34,.045,.04),bump=.6,nscale=3,mottled=.4,coat=.2))]
PZ=[(t+r.uniform(-.015,.015),r.uniform(-.02,.02),r.uniform(0,6),r.uniform(-.5,.8)) for t in np.linspace(-.36,.36,11)]; PM=[inst(tubedr(np.column_stack([np.zeros(16),np.zeros(16),np.linspace(0,1,16)]),.1,bn,10)) for _ in PZ]; TT=np.arange(11)/10*2*np.pi
ER=[proto(eryth(k,R=.27,seed=3+k)) for k in (0,1,2)]; CL=[]; RB=rbcd(.24)
for k in range(8):
    for t in np.arange(-.34,.345,.062): t=t+.031*(k%2)+r.uniform(-.006,.006); CL.append((inst(RB) if r.uniform()<.12 else clone(ER[int(r.integers(3))]),k,t,r.uniform(-.05,.05),r.uniform(-.12,.12),r.uniform(0,6)))
view=std((.4,-12.0,1.9),(0,0,.65),fs=1.7)
def frame(f):
    g=ss(f,16,160); r0=RC_-.35; th=1.02+2.35*g; ti=.34-.04*g; to=.40-.25*g; slab(INN,r0-ti,r0,-1.,1.); slab(OUT,r0+th,r0+th+to,-1.,2.); slab(SCP,r0+th+to+.02,r0+th+to+.40,-.95,3.); slab(SKN,r0+th+to+.41,r0+th+to+.60,-1.,4.); slab(BK,r0+.02,r0+th-.02,.1,1.5)
    for (t,dt,ph,y),o in zip(PZ,PM):
        u=np.linspace(0,1,16); R_=r0-.05+(th+.10)*u; a=t+dt*u+.012*np.sin(u*6+ph)*(1-.6*g); w=(.15-.075*g)*(1+.7*(2*u-1)**4+.15*np.sin(u*9+ph)); C=np.column_stack([R_*np.sin(a),np.full(16,-.55+.25*y),R_*np.cos(a)+CZ]); setv(o,(C[:,None]+w[:,None,None]*np.stack([np.outer(np.ones(16),np.cos(TT)),np.outer(np.ones(16),np.sin(TT)),np.zeros((16,11))],2)).reshape(-1,3))
    for o,k,t,dr,dy,ph in CL:
        R_=r0+.31+.445*k+dr; room=ss(r0+th-R_,.12,.42); put(o,(R_*math.sin(t),-.80+dy,R_*math.cos(t)+CZ),(0,.15*math.sin(f*.04+ph),0),s=room+1e-3,hide=room<.02)

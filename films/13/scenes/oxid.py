# G6PD (0-160): a see-through red cell without its shield. oxidants come in, haemoglobin turns brown, falls into lumps, and the lumps stick to the inside of the skin
exec(open(HERE+'/lib.py').read()); r=R3(10); S=A_([0,0,.75]); R=1.95; mm=see('mox',(.74,.05,.04),.34,rough=.25,coat=.5); ce=obj(DISC*R,RF,mm)
hm=vmat('hbv',rough=.45,bump=.3,ns=9,coat=.25); P4=A_([[.09,.05,.05],[-.09,-.05,.05],[-.09,.05,-.05],[.09,-.05,-.05]]); vb,fb=ico(2); V4=np.vstack([vb*.105+p for p in P4]); F4=np.vstack([fb+i*len(vb) for i in range(4)])
LU=[A_([.70,-.12,.52]),A_([-.80,-.10,.22]),A_([-.18,-.12,-.84]),A_([.62,-.12,-.60])]; HB=[]
for i in range(150):
    a=r.uniform(0,6.28); q=math.sqrt(r.uniform(0,1))*.86; p=A_([q*math.cos(a),r.uniform(-.09,.09)*(1.6 if q>.45 else .8),q*math.sin(a)]); o=cmesh(f'hx{i}',V4,F4,np.tile(A_([.62,.035,.045]),(len(V4),1)),hm); j=i%4 if i<112 else None; HB.append((o,p,j,r.normal(0,1,3),r.uniform(26,96),r.uniform(0,6,3)))
ox=[beads([[0,0,0],[.09,.05,0]],[.085,.06],F_('oxd',(.95,.72,.12),rough=.3,coat=.5),l=2)]; OX=[(inst(ox[0]),(lambda a:A_([math.cos(a),-.2,math.sin(a)]))(r.uniform(0,6.28)),r.uniform(0,95),r.uniform(0,6,3),r.uniform(.25,.8)) for _ in range(60)]
BG=[(inst(rbcd(.7)),r.uniform(-8,8),r.uniform(3.5,7),r.uniform(-6,7),r.uniform(0,6,3),r.uniform(.8,1.2)) for _ in range(24)]; fog(3.0,.30); view=std((.5,-12.0,1.5),(0,0,.55),fs=1.8); LB=[None]*len(HB)
def frame(f):
    Rm=A_(Euler((.16+.05*math.sin(f*.04),.10*math.sin(f*.03),.10*math.sin(f*.026))).to_matrix()); un=DISC/(np.linalg.norm(DISC,axis=1)[:,None]+1e-9); V=DISC.copy(); g=ss(f,80,140)
    for l in LU: d=l/np.linalg.norm(l); V=V+d[None]*(.10*g*np.exp((un@d-1)/.03))[:,None]
    setv(ce,V*R@Rm.T+S)
    for i,(o,p,j,v,t0,ph) in enumerate(HB):
        k=ss(f,t0,t0+16) if j is not None else 0; m=ss(f,t0+8,t0+42) if j is not None else 0; w=.03*A_([math.sin(f*.07+ph[0]),.3*math.sin(f*.05+ph[1]),math.cos(f*.06+ph[2])]); q=(p+w)*(1-m)
        if j is not None: q=q+m*(LU[j]*.93+v*A_([.075,.05,.075]))
        put(o,Rm@(q*R)+S,ph+f*.012*(1-m)); c=A_([.62,.035,.045])*(1-k)+A_([.20,.095,.035])*k
        if LB[i]!=k: setc(o,np.tile(c,(len(V4),1))); LB[i]=k
    for o,d,t0,ph,dd in OX: t=(f-t0)/42.; u=d/np.linalg.norm(d); q=S+Rm@(u*R*(2.4-(2.4-dd)*min(1,max(0,t))))+A_([.1*math.sin(f*.08+ph[0]),-.12,.1*math.cos(f*.07+ph[1])]); put(o,q,ph+f*.04,s=(1-ss(t,.85,1.05))*ss(t,-.15,.05)+1e-3,hide=t>1.05 or t<-.15)
    for o,x,y,z,rt,sp in BG: X_=-8+(x+8+f*.05*sp)%16; put(o,(X_,y,z),rt+X_*.25)

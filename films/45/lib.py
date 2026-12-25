# Film 45 kit: bile, bilirubin, blood proteins
fib=lambda n:(lambda i:(lambda ph,th:np.column_stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]))(np.arccos(1-2*i/n),np.pi*(1+5**.5)*i))(np.arange(n)+.5)
def aim(o,d,up='Y'): o.rotation_euler=Vector(d).to_track_quat('Z',up).to_euler(); return o
GLUm=lambda:F_('glu',(.93,.88,.76),bump=.15,coat=.4); GALm=lambda:F_('gal',(.72,.80,.90),bump=.15,coat=.4); NAm=lambda:F_('na',(.58,.34,.80),coat=.5); FATm=lambda:F_('fat',(.95,.76,.28),rough=.2,coat=.7,bump=.05,mottled=.06); BSm=lambda:F_('bsg',(.38,.62,.24),coat=.4,bump=.2); LIP=lambda:F_('lipase',(.30,.52,.74),bump=.3,nscale=7,coat=.35)
AAC=[(.84,.36,.30),(.36,.62,.80),(.92,.70,.26),(.46,.70,.42),(.70,.48,.76),(.90,.56,.40),(.62,.64,.70)]
AAm=lambda i:F_('aa%d'%(i%7),AAC[i%7],bump=.15,coat=.45)
def hexring(R=.16,m=None):   # one sugar: a six-sided ring of soft beads
    a=np.arange(6)*np.pi/3; return beads(np.column_stack([np.cos(a)*R,0*a,np.sin(a)*R]),R*.62,m or GLUm(),j=.03,l=2)
def bilesalt(s=1.):   # green flat head, two-sided
    return beads(A_([[-.10,0,0],[0,0,0],[.10,0,0],[.17,0,.05]])*s,A_([.062,.066,.062,.045])*s,BSm(),l=2)
def water(s=.055): 
    v,f=ico(2); a=1.82/2; P=[(v*s,F_('wo',(.62,.80,.94),coat=.5)),]; return data(np.vstack([v*s,v*s*.62+[s*.95*math.sin(a),0,s*.95*math.cos(a)],v*s*.62+[-s*.95*math.sin(a),0,s*.95*math.cos(a)]]),np.vstack([f,f+len(v),f+2*len(v)]),F_('wat',(.55,.80,.96),rough=.15,coat=.6,mottled=.03))
class LoopRed:
    def __init__(s,n,x,y,z,R=1.,T=120,seed=1,turns=1):
        r=R3(seed); s.T=T; s.x=x; s.o=[]; me=rbcd(R); P=[]
        for _ in range(n*80):
            if len(P)>=n: break
            p=A_([r.uniform(*x),r.uniform(*y),r.uniform(*z)])
            if all(np.linalg.norm(p-q)>1.75*R for q in P): P.append(p); s.o.append((inst(me),p,r.uniform(0,6,3),r.choice((-1,1))))
        s.k=turns
    def go(s,f):
        L=s.x[1]-s.x[0]
        for o,p,rt,k in s.o: put(o,((p[0]-s.x[0]+L*s.k*f/s.T)%L+s.x[0],p[1],p[2]),rt+A_([0,k*2*np.pi*f/s.T,0]))
class Jaw:   # an enzyme: two soft lobes around a cleft; k 0 open, 1 shut
    def __init__(s,m,R=.55,seed=1):
        s.e=empty(); s.R=R; s.h=[]
        for sg in (1,-1):
            q=R3(seed+sg+1); th=np.linspace(.35,2.5,7); P=np.column_stack([-.62*np.sin(th*.95)+.35,q.normal(0,.10,7),sg*(.30+.30*np.sin(th))]); P=np.vstack([P,[[-.45,.05,sg*.20],[-.62,-.05,sg*.42],[-.10,.10,sg*.72],[.28,.0,sg*.62],[-.40,.1,sg*.70]]]); h=empty((-.45*R,0,0)); h.parent=s.e; inst(beads(P*R+A_([.45*R,0,0]),q.uniform(.26,.36,len(P))*R,m,l=3),par=h); s.h.append(h)
    def at(s,p,r=(0,0,0),k=0,sc=1.): put(s.e,p,r,sc); s.h[0].rotation_euler=(0,-.42*(1-k),0); s.h[1].rotation_euler=(0,.42*(1-k),0)
ALm=lambda:F_('alb',(.36,.56,.82),bump=.25,nscale=6,coat=.4); BRm=lambda:F_('bilr',(.96,.78,.12),coat=.6,bump=.1); GRm=lambda:F_('bilc',(.52,.66,.14),coat=.6,bump=.1); IGm=lambda:F_('igg',(.74,.52,.74),bump=.25,coat=.35); CRm=lambda:F_('crp',(.90,.42,.26),bump=.25,coat=.4); FGm=lambda:F_('fbg',(.88,.70,.42),bump=.25,coat=.35); BILEm=lambda:F_('bile',(.34,.44,.08),rough=.12,coat=.9,bump=.05)
def albumin(s=1.):   # heart shape: three lobes
    q=R3(3); C=[(-.30,0,.16),(.30,0,.16),(0,0,-.26)]; P=[];R=[]
    for c in C:
        for d in fib(7): P.append(A_(c)+d*A_([.17,.13,.17])); R.append(q.uniform(.12,.155))
    return beads(A_(P)*s,A_(R)*s,ALm(),l=2)
def bilir(s=1.,m=None): return beads(A_([[-.21,0,.03],[-.08,0,-.03],[.08,0,-.03],[.21,0,.03]])*s,.095*s,m or BRm(),l=2)
def igg(s=.3): return beads(A_([[0,0,-.95],[0,0,-.62],[0,0,-.30],[0,0,0],[-.22,0,.24],[-.42,0,.50],[-.60,0,.76],[.22,0,.24],[.42,0,.50],[.60,0,.76]])*s,A_([.20,.20,.18,.17,.17,.17,.19,.17,.17,.19])*s*1.15,IGm(),l=2)
def crp(s=.3): a=np.arange(5)*2*np.pi/5; return beads(np.vstack([np.column_stack([np.cos(a)*.62,0*a,np.sin(a)*.62]),np.column_stack([np.cos(a+.3)*.42,0*a+.05,np.sin(a+.3)*.42])])*s,np.r_[np.full(5,.34),np.full(5,.20)]*s,CRm(),l=2)
def fibrinogen(s=.3): return beads(A_([[-1.5,0,0],[-1.25,.1,.12],[-1.0,0,0],[-.7,0,0],[-.45,0,0],[-.18,0,.08],[.0,.1,0],[.18,0,-.06],[.45,0,0],[.7,0,0],[1.,0,0],[1.25,.1,-.12],[1.5,0,0]])*s,A_([.26,.24,.14,.10,.12,.22,.24,.22,.12,.10,.14,.24,.26])*s*1.1,FGm(),l=2)
def spread(n,box,dmin,seed,tries=80):   # points that keep their distance
    r=R3(seed); P=[]
    for _ in range(n*tries):
        if len(P)>=n: break
        p=A_([r.uniform(*b) for b in box])
        if all(np.linalg.norm(p-q)>dmin for q in P): P.append(p)
    return A_(P)
HM=lambda:F_('hep',(.62,.26,.16),bump=.35); HC=lambda:F_('hepc',(.80,.46,.32),rough=.6,bump=.5,nscale=7,mottled=.35); MI=lambda:F_('mit',(.56,.20,.18)); GL=lambda:F_('gly',(.92,.72,.52),mottled=.1)
at=lambda P,k:P[int(k*(len(P)-1))]*(1-(k*(len(P)-1))%1)+P[min(int(k*(len(P)-1))+1,len(P)-1)]*((k*(len(P)-1))%1)
def ramp(m,c,mot=.25): R_=[n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements; R_[1].color=(*[float(q) for q in c],1); R_[0].color=(*[float(q)*(1-mot) for q in c],1)
mixc=lambda a,b,u:tuple(float(q) for q in A_(a)*(1-u)+A_(b)*u)

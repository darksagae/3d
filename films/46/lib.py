# Film 46 kit: hepatitis viruses, hepatocytes, antibodies
fib=lambda n:(lambda i:(lambda ph,th:np.column_stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]))(np.arccos(1-2*i/n),np.pi*(1+5**.5)*i))(np.arange(n)+.5)
SAG=lambda:F_('sag',(.92,.60,.20),bump=.25,nscale=9,coat=.35); LIP=lambda:F_('lipc',(.90,.76,.52),bump=.2,nscale=7,coat=.3); COR=lambda:F_('cor',(.22,.42,.74),bump=.25,nscale=9,coat=.35); DNm=lambda:F_('dnv',(.16,.62,.58),coat=.4); DNn=lambda:F_('dnn',(.88,.88,.80),coat=.4); RNm=lambda:F_('rnv',(.82,.18,.38),coat=.4); POL=lambda:F_('polm',(.42,.72,.26),bump=.3,nscale=7,coat=.35)
def aim(o,d,up='Y'): o.rotation_euler=Vector(d).to_track_quat('Z',up).to_euler(); return o
def shellbeads(n,R,r,m,par,cut=9.,s=None,j=.04):
    me=ball(m,2,s or (1,1,1),b=j); O=[]
    for d in fib(n):
        if d[1]<-cut: continue
        o=inst(me,d*R,s=r,par=par); aim(o,d); O.append((o,d))
    return O
def loopdna(R,par,a0=0,a1=2*np.pi,wob=.0,m1=None,m2=None,r=.05,tw=9,y=0,sq=1.):
    """circular double helix, second strand only from a0 to a1"""
    O=[]
    for k,(m,A,B) in enumerate(((m1 or DNm(),0,2*np.pi),(m2 or DNn(),a0,a1))):
        t=np.linspace(A,B,int(200*(B-A)/6.283)+4); c=np.column_stack([np.cos(t)*R,0*t+y,np.sin(t)*R*sq]); n=np.column_stack([np.cos(t),0*t,np.sin(t)]); ph=t*tw+k*2.4; O.append(tube(c+n*(r*1.3*np.cos(ph))[:,None]+A_([0,1,0])*(r*1.3*np.sin(ph))[:,None],r*.55,m,7,par))
    return O
def rnacoil(L,par,m=None,r=.02,n=7,amp=.12,seed=1): q=R3(seed); u=np.linspace(0,1,120); return tube(np.column_stack([(u-.5)*L,amp*.5*np.cos(u*n*6.28*1.3),amp*np.sin(u*n*6.28)+.06*np.sin(u*9+seed)]),r,m or RNm(),7,par)
def core(R,par=None,cut=None,n=150,dna=True,pol=True):
    e=empty(); e.parent=par; B=shellbeads(n,R,R*.155,COR(),e,9. if cut is None else cut,(1,1,1.15)); d=[]
    if dna: d+=loopdna(R*.60,e,.3,5.0,r=R*.05,y=-.02)
    if pol: d.append(inst(blob(POL(),6,R*.2,3),(R*.55,-R*.1,R*.28),par=e))
    return dict(e=e,B=B,dna=d)
def coat(R,par,cut=None,n=170,stud=None,lip=None,sr=.10):
    """lipid coat with surface proteins; cut: open towards the camera"""
    v,f=ico(5); W=1+.010*nz(v,6,2); O=[]
    k=v[:,1]>(-cut if cut is not None else -9); G=f[k[f].all(1)]; O.append(inst(data(v*(R*W)[:,None],G,lip or LIP()),par=par))
    if cut is not None: O.append(inst(data(v*(R*.90*W)[:,None],G[:,::-1],F_('ins',(.80,.60,.42),bump=.4,nscale=9)),par=par)); a=np.linspace(0,2*np.pi,140); q=R*math.sqrt(1-cut**2); O.append(inst(tubed(np.column_stack([np.cos(a)*q*.95,0*a-cut*R,np.sin(a)*q*.95]),.055*R,lip or LIP(),8),par=par))
    S=shellbeads(n,R*1.03,R*sr,stud or SAG(),par,9. if cut is None else cut-.03,(1,1,1.5)); return O,S
def hbv(R=1.05,cut=.22,par=None,n=170,dna=True):
    e=empty(); e.parent=par; O,S=coat(R,e,cut,n); c=core(R*.66,e,.20 if cut is not None else None,dna=dna,pol=dna); return dict(e=e,shell=O,S=S,core=c)
def closed(R,m,par=None,n=60,l=3):   # one light mesh: closed coated particle
    v,f=ico(l); w,g=ico(1); V=[v*R]; F=[f]; c=len(v)
    for d in fib(n): V.append(w*R*.13+d*R*1.02); F.append(g+c); c+=len(w)
    o=data(np.vstack(V),np.vstack(F),m); return o
HM=lambda:F_('hep',(.62,.26,.16),bump=.35); HC=lambda:F_('hepc',(.80,.46,.32),rough=.6,bump=.5,nscale=7,mottled=.35); MI=lambda:F_('mit',(.56,.20,.18)); GL=lambda:F_('gly',(.92,.72,.52),mottled=.1)
def hepatocyte(R,seed,l=4,n=(40,22),nuc=((.03,.04,.29,.29,0),),**k): return Cell(R,seed,mem=HM(),cyt=HC(),nuc=nuc,gran=((MI(),n[0],.03,.055),(GL(),n[1],.025,.05)),rough=.035,squash=(1,.8,1),l=l,**k)
def antibody(s=.3): return beads(A_([[0,0,-.95],[0,0,-.62],[0,0,-.30],[0,0,0],[-.22,0,.24],[-.42,0,.50],[-.60,0,.76],[.22,0,.24],[.42,0,.50],[.60,0,.76]])*s,A_([.20,.20,.18,.17,.17,.17,.19,.17,.17,.19])*s*1.15,F_('ab',(.36,.62,.90),bump=.25,coat=.4),l=2)
class LoopRed:   # red cells drifting along x; closes exactly after T frames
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

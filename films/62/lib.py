# film 62 shared parts: Treponema as a thin screw that turns (ready-made phases)
TPH=16; _tp={}
def trepd(L=1.,w=.075,turns=9,rad=.026,cut=None):   # along x, length L. returns TPH meshes
    k_=(L,w,turns,rad)
    if k_ in _tp: return _tp[k_]
    m=F_('tre',(.22,.62,.58),rough=.32,bump=.10,nscale=12,coat=.5,mottled=.12); O=[]
    for k in range(TPH):
        u=np.linspace(0,1,150); a=2*np.pi*(turns*u-k/TPH); e=np.clip(np.minimum(u,1-u)/.07,0,1)**.7; bend=.05*L*np.sin(2*np.pi*(u*.8+0*k/TPH)); P=np.column_stack([(u-.5)*L,w*e*np.cos(a),w*e*np.sin(a)+bend]); O.append(tubedr(P,rad*(.35+.65*e),m,8))
    _tp[k_]=O; return O
def turn(o,me,f,ph=0,v=1.): o.data=me[int(f*v+ph*TPH)%TPH]
def iggd(s=.35): m=F_('igg',(.92,.62,.26),coat=.35); P=[[0,0,.52],[0,0,.30],[0,0,.10],[-.17,0,-.10],[-.30,0,-.28],[-.40,0,-.46],[.17,0,-.10],[.30,0,-.28],[.40,0,-.46]]; return beads(A_(P)*s,A_([.15,.13,.11,.12,.13,.12,.12,.13,.12])*s,m)
def cellm(c):   # reuse a cut cell as a light copy: list of its meshes
    L=[(o.data,(0,0,0),(1,1,1)) for o,_ in c.M]+[(g[0].data,tuple(g[0].location),tuple(g[0].scale)) for g in c.G]; hide(c.e,True); return L
def copy(L,par=None): e=empty(); e.parent=par; [put(inst(d,p,par=e),s=s) for d,p,s in L]; return e
def pack2(n,x,z,d,seed,ok=None,tries=200):
    q=R3(seed); P=[]
    for _ in range(n*tries):
        if len(P)>=n: break
        p=A_([q.uniform(*x),q.uniform(*z)])
        if (ok is None or ok(p)) and all(np.hypot(*(p-w))>d for w in P): P.append(p)
    return A_(P)
class VRing:   # small vessel cut across: lining cells that can swell, red cells inside, wall
    def __init__(s,c,R=.42,n=11,seed=1,nr=4,y=-.10):
        s.c=A_([c[0],y,c[1]],float); s.R=R; s.n=n; r=R3(seed); v,f=ico(3); s.v=v; en,nu=F_('ven',(.90,.44,.38),bump=.25,coat=.35),F_('nu',(.34,.12,.30)); s.E=[inst(ball(en,3,(1,1,1),b=.05,seed=i)) for i in range(n)]; s.N=[inst(ball(nu,3)) for _ in range(n)]; a=np.linspace(0,2*np.pi,61); s.a=a
        s.W=obj(np.zeros((61*12,3)),grid(61,12),F_('vwa',(.80,.44,.40),bump=.3,coat=.2)); s.b=np.linspace(0,2*np.pi,12); q=np.linspace(0,1,8); Q,A=np.meshgrid(q,a,indexing='ij'); inst(data(np.column_stack([(Q*np.cos(A)).ravel()*R*1.02,0*Q.ravel()+.06,(Q*np.sin(A)).ravel()*R*1.02]),grid(8,61),F_('vlu',(.42,.08,.09),rough=.5)),s.c); s.B=[(inst(rbcd(R*.42)),r.uniform(0,6.28),r.uniform(.05,.42),r.uniform(0,6,3)) for _ in range(nr)]
    def set(s,sw=0,f=0,al=1.):   # sw 0..1 swelling
        R=s.R; t=.09+.10*sw; setv(s.W,(s.c+np.stack([(R+t*.5+t*.6*np.cos(s.b)[None,:])*np.cos(s.a)[:,None],np.broadcast_to(.10*np.sin(s.b)[None,:],(61,12)),(R+t*.5+t*.6*np.cos(s.b)[None,:])*np.sin(s.a)[:,None]],-1)).reshape(-1,3)); h=R*(.11+.34*sw); L=2*np.pi*R/s.n*.52
        for i,(e,n_) in enumerate(zip(s.E,s.N)): a=i/s.n*2*np.pi; p=s.c+A_([(R-h*.75)*math.cos(a),-.04,(R-h*.75)*math.sin(a)]); put(e,p,(0,-a,0),(h,h*.8,L)); put(n_,p+A_([0,-h*.62,0]),(0,-a,0),(h*.42,h*.35,min(L*.5,h*1.1)))
        for i,(o,a,q,rt) in enumerate(s.B): lim=max(.02,(1-1.1*sw)); put(o,s.c+A_([R*q*lim*math.cos(a+f*.02),-.06,R*q*lim*math.sin(a+f*.02)]),rt+f*.01,s=1-.35*sw,hide=sw>.72 and i>0)

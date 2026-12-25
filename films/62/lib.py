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

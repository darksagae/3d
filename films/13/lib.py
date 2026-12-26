# film 13 kit: the cells of film 9, and red cells that can change shape and colour
def proto(C):   # turn a Cell into a list of (mesh data, position, rotation, scale) that can be cloned cheaply
    L_=[(o.data,(0,0,0),(1,1,1)) for o,_ in C.M]+[(g[0].data,tuple(g[0].location),tuple(g[0].scale)) for g in C.G]
    for o,_ in C.M: bpy.data.objects.remove(o)
    for g in C.G: bpy.data.objects.remove(g[0])
    bpy.data.objects.remove(C.e); return L_
def clone(P,p=(0,0,0),r=(0,0,0),s=1.):
    e=empty(tuple(float(q) for q in p)); e.rotation_euler=r; e.scale=(s,)*3
    for d,q,k in P: inst(d,q,(0,0,0),k,e)
    return e
PUR=(.30,.12,.36); K_=lambda **k:dict(dict(l=4),**k)
def blast(R=1,seed=1,**k): return Cell(R,seed,mem=F_('bm',(.50,.44,.68),bump=.3),cyt=F_('bc',(.62,.58,.84),rough=.55,coat=.1),nuc=((.04,.02,.68,.66,0),),rough=.045,nucm=F_('bn',(.38,.16,.44),bump=.45,nscale=3.5,mottled=.3),**K_(**k))
def stemc(R=1,seed=7,**k): return Cell(R,seed,mem=F_('sm',(.80,.62,.30),bump=.25,coat=.3),cyt=F_('sc',(.96,.80,.50),rough=.5,coat=.1),nuc=((.04,.02,.66,.64,0),),rough=.03,nucm=F_('sn',(.42,.20,.42),bump=.4,nscale=3.5,mottled=.25),**K_(**k))
EST=[((.26,.34,.66),(.36,.46,.82),.66,(.36,.14,.42)),((.46,.38,.58),(.62,.50,.70),.54,(.32,.12,.38)),((.62,.20,.20),(.76,.30,.28),.40,(.20,.07,.26))]
def eryth(k=0,R=1,seed=3,**kw): a,b,n,c=EST[k]; return Cell(R,seed,mem=F_(f'em{k}',a,bump=.2),cyt=F_(f'ec{k}',b,rough=.5,coat=.1),nuc=((.03,.02,n,n,0),),rough=.03,nucm=F_(f'en{k}',c,bump=.4,nscale=5,mottled=.3),**K_(**kw))
def myelo(R=1,seed=5,**k): return Cell(R,seed,mem=F_('ym',(.78,.60,.64),bump=.3),cyt=F_('yc',(.90,.74,.76),rough=.55,coat=.1),nuc=((-.22,.10,.50,.42,.5),),gran=((F_('yg',(.62,.26,.42)),34,.03,.055),),rough=.04,nucm=F_('nn',PUR,bump=.4,nscale=4),**K_(**k))
def megak(R=1,seed=6,**k): return Cell(R,seed,mem=F_('gm',(.70,.46,.62),bump=.4,nscale=3),cyt=F_('gc',(.88,.66,.76),rough=.55,bump=.4,nscale=14,coat=.1),nuc=((-.25,.12,.22,.24,.4),(.0,.26,.24,.20,-.2),(.24,.10,.22,.25,.3),(.05,-.12,.26,.20,.1),(-.18,-.12,.2,.2,0)),gran=((F_('gg',(.60,.28,.50)),110,.012,.022),),rough=.05,nucm=F_('gn',(.34,.13,.38),bump=.4,nscale=3),**K_(**k))
FAT=lambda:F_('fat',(.93,.78,.44),rough=.28,bump=.06,mottled=.10,coat=.5)
def pack(n,rad,x,z,seed,avoid=None,it=400):   # soft circles pushed apart until they lie side by side
    r=R3(seed); R=A_(rad); P=np.column_stack([r.uniform(*x,n),r.uniform(*z,n)])
    for _ in range(it):
        D=P[:,None]-P[None]; d=np.linalg.norm(D,axis=2)+np.eye(n)*9; o=np.clip((R[:,None]+R[None])*1.0-d,0,None); P+=(D/d[...,None]*o[...,None]).sum(1)*.32
        if avoid: P+=avoid(P,R)
        P[:,0]=np.clip(P[:,0],*x); P[:,1]=np.clip(P[:,1],*z)
    D=np.linalg.norm(P[:,None]-P[None],axis=2)+np.eye(n)*9; ks=[]
    for i in np.argsort(-R):
        if all(D[i,j]>(R[i]+R[j])*.86 for j in ks): ks.append(i)
    return P,sorted(ks)
class Twin:   # one cell becomes two: both halves are clamped at the plane between them, so the whole never jumps
    def __init__(s,mk): s.a,s.b=mk(),mk()
    def go(s,c,d,an,sc=1.,ca=None,cb=None):   # c centre, d half distance (0 = still one cell), an angle of the axis in the picture
        u=A_([math.cos(an),0,math.sin(an)])
        hide(s.b.e,d<1e-3)
        for C,g,cc in ((s.a,-1,ca),(s.b,1,cb)):
            def fn(V):
                W=V*sc; t=W@u*g; lim=-d; q=np.where(t<lim,lim,t) if d>=1e-3 else t; return W+((q-t)*g)[:,None]*u
            C.deform(fn); put(C.e,(A_(c)+u*g*d) if cc is None else cc)
def closeloop(TV,m=3):   # cell i and cell i+m look the same, so moving m spacings closes the loop exactly
    n=round(TV.per/TV.sp); assert n%m==0,n; out=[]
    for k in range(0,len(TV.c),n):
        ch=TV.c[k:k+n]
        for i,c in enumerate(ch): q=ch[i%m]; out.append((c[0],q[1],q[2],q[3],q[4],c[5]))
    TV.c=out
def fog(y,a=.5,col=(.030,.010,.013)):   # dark veil that pushes the crowd behind it back
    m=see(f'fog{y}',col,a,rough=1.,coat=0); m.node_tree.nodes['Principled BSDF'].inputs['Specular IOR Level'].default_value=0; return obj([[-14,y,-16],[14,y,-16],[14,y,16],[-14,y,16]],[[0,1,2,3]],m)

ST=lambda t:t*t*(3-2*t)
cl=lambda t:min(1.,max(0.,t))
_u,_v=72,36; _X0,RF=SL.cell_grid(_u,_v); RF=np.array(RF); FACE_=lambda V:np.column_stack([V[:,0],-V[:,2],V[:,1]])   # hollow side towards us
DISC=FACE_(_X0); _d=_X0/(np.linalg.norm(_X0,axis=1)[:,None]+1e-9); _a=np.linspace(0,np.pi,_v); _t=np.linspace(0,2*np.pi,_u,endpoint=False)
SPH=FACE_(np.array([[math.sin(b)*math.cos(t),math.sin(b)*math.sin(t),math.cos(b)] for t in _t for b in _a])); SIK=FACE_(SL.sickled(_X0,1.,1.62,.31,.62,.23))
RCOL=A_([.46,.012,.012]); RRAD=np.hypot(DISC[:,0],DISC[:,2])
RVM=lambda:vmat('rbv',rough=.45,bump=.18,ns=9,coat=.15)
class RC:   # red cell with its own points and colours
    def __init__(s,R=.6,m=None,col=RCOL): s.R=R; s.o=cmesh(f'rc{id(s)}',DISC*R,RF,np.tile(A_(col),(len(DISC),1)),m or RVM()); s.k=None
    def shape(s,V): setv(s.o,np.asarray(V)*s.R)
    def mix(s,a=0,b=0):   # a: towards ball, b: towards sickle
        if s.k!=(a,b): s.shape(DISC*(1-a-b)+SPH*.80*a+SIK*b); s.k=(a,b)
    def col(s,c): setc(s.o,np.clip(np.broadcast_to(c,(len(DISC),3)),0,1))
    def put(s,*a,**k): put(s.o,*a,**k)
def ab_igg(col=(.96,.70,.24),s=1.,name='igg'): return beads(A_([[0,0,.26],[0,0,.17],[0,0,.09],[.075,0,.0],[.13,0,-.075],[-.075,0,0],[-.13,0,-.075]])*s,A_([.052,.045,.05,.045,.052,.045,.052])*s,F_(name,col,bump=.2,nscale=6,coat=.4),l=2)
def vnorm(V,F=RF):
    n=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); N=np.zeros_like(V); [np.add.at(N,F[:,k],n) for k in range(F.shape[1])]; N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; return N*np.sign(np.sum(N*(V-V.mean(0)),1).sum())
def aim(n,tw=0.):   # turn +z to n
    from mathutils import Vector; q=Vector([float(a) for a in n]).to_track_quat('Z','Y'); return A_((q.to_matrix()@Euler((0,0,tw)).to_matrix()).to_euler())
def spots(V,F,k,r,front=True):   # k places on the cell, well apart, mostly where we can see them
    c=[]; idx=r.permutation(len(V)); d=np.ptp(V)*.115
    for i in idx:
        if front and V[i,1]>.25*np.ptp(V[:,1]): continue
        if all(np.linalg.norm(V[i]-V[j])>d for j in c): c.append(i)
        if len(c)==k: break
    return c

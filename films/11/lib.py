# film 11 kit: the cells of film 9, plus iron and its carriers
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

FE=lambda s=.075:ball(F_('fe',(.86,.30,.045),rough=.28,bump=.05,mottled=.05,coat=.6),2,(s,)*3)
FE3=lambda s=.075:ball(F_('fe3',(.42,.16,.07),rough=.7,bump=.5,nscale=20,mottled=.3,coat=0),2,(s,)*3)
def haem(s=.2):   # flat ring of four small rings, iron in the middle
    m=F_('hm',(.56,.03,.06),rough=.35,bump=.1,coat=.4); P=[]
    for k in range(4): a=k*np.pi/2+np.pi/4; P+=[(s*(.62*math.cos(a)+.24*math.cos(b)),0,s*(.62*math.sin(a)+.24*math.sin(b))) for b in np.linspace(0,2*np.pi,6)[:-1]]
    P+=[(s*.58*math.cos(a),0,s*.58*math.sin(a)) for a in np.arange(4)*np.pi/2]; return beads(P,[s*.13]*20+[s*.12]*4,m,l=2)
TFM=lambda:F_('tf',(.26,.60,.50),bump=.3,nscale=6,coat=.35)
def transf(R=.3):  # transferrin: two lobes, each with a pocket for one iron
    P=[]; 
    for s in (-1,1): P+=[(s*R*.78,0,R*.42),(s*R*1.05,R*.1,0),(s*R*.70,0,-R*.42),(s*R*.42,R*.22,R*.05)]
    return beads(P+[(0,R*.15,-R*.2)],[R*.50,R*.44,R*.50,R*.40]*2+[R*.30],TFM(),l=3)
POCK=lambda R=.3:[A_([s*R*.80,-R*.42,R*.0]) for s in (-1,1)]
ST=lambda t:t*t*(3-2*t)
cl=lambda t:min(1.,max(0.,t))
def cage(R=1.,m=None,rr=.30):   # ferritin: 24 protein blocks that make a hollow ball; returns positions and the block mesh
    P=[]
    for ax in range(3):
        for s in (-1,1):
            for k in range(4): a=k*np.pi/2+.42; v=[0,0,0]; v[ax]=s*.86; v[(ax+1)%3]=.51*math.cos(a*1.)*1.; v[(ax+2)%3]=.51*math.sin(a)*1.; P.append(v)
    P=A_(P); P/=np.linalg.norm(P,axis=1)[:,None]; return P*R

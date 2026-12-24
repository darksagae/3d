# film 30 kit (from film 29): Salmonella (with or without the Vi sugar coat), antibodies, dendritic cell, gut lining
F_("nu",(.34,.12,.30),bump=.35,nscale=6,mottled=.3)
SALM=lambda:F_('sal',(.24,.50,.30),bump=.3,nscale=9,coat=.35); ECOL=lambda:F_('eco',(.62,.44,.20),bump=.3,nscale=9,coat=.35)
def germ(m=None,L=.30,R=.12,vi=False,fl=7,seed=1):
    """rod with flagella all round; vi=True adds a clear sugar coat"""
    q=R3(seed); m=m or SALM(); e=empty(); e.rotation_mode='XYZ'; inst(rodd(L,R,m),par=e); F=[]
    fm=F_('flg',(.60,.76,.56),coat=.2)
    for i in range(fl):
        a=q.uniform(0,2*np.pi); x0=q.uniform(-.8,.7)*L; u=np.linspace(0,1,36); d=A_([-1.15,.42*math.cos(a),.42*math.sin(a)]); n=A_([0,-math.sin(a),math.cos(a)]); P=A_([x0,R*.9*math.cos(a),R*.9*math.sin(a)])+u[:,None]*d*L*1.5+np.sin(u*17+i)[:,None]*n*.036*(L/.3)*np.minimum(1,u*5)[:,None]; F.append(tube(P,.009*L/.3,fm,5,e))
    if vi: inst(rodd(L+.06*L/.3,R*1.62,see('vic',(.96,.78,.40),.24,rough=.25,coat=.5)),par=e)
    return e
def igY(m=None,s=1.): m=m or F_('igg',(.92,.74,.20),coat=.3); return beads(A_([[0,0,-.15],[0,0,-.06],[0,0,.02],[.07,0,.09],[.13,0,.16],[-.07,0,.09],[-.13,0,.16]])*s,A_([.045,.04,.045,.04,.048,.04,.048])*s,m,l=2)
def _yp(o,a,s):   # one Y, stem at o, pointing along angle a in the xz plane
    P=A_([[0,-.15],[0,-.06],[0,.02],[.07,.09],[.13,.16],[-.07,.09],[-.13,.16]])*s; c,q=math.cos(a),math.sin(a); return [[o[0]+x*c+z*q,0,o[1]-x*q+z*c] for x,z in P]
def igA(m=None,s=1.): m=m or F_('iga',(.32,.78,.80),coat=.3); P=_yp((.17*s,0),np.pi/2,s)+_yp((-.17*s,0),-np.pi/2,s)+[[0,0,0]]; return beads(P,.046*s,m,l=2)
def igM(m=None,s=1.): m=m or F_('igm',(.82,.46,.78),coat=.3); P=[]; [P.extend(_yp((.27*s*math.sin(a),.27*s*math.cos(a)),a,s)) for a in np.arange(5)*2*np.pi/5]; return beads(P+[[0,0,0]],.046*s,m,l=2)
DCm=lambda:F_('dcm',(.88,.62,.34),bump=.35,nscale=5); DCc=lambda:F_('dcc',(.96,.80,.58),rough=.55,bump=.3,coat=.1)
def dendritic(R=.9,seed=5,arms=9,La=1.1,cut=-.33):
    """dendritic cell: small body cut open, long tapering arms"""
    q=R3(seed); A=np.arange(arms)*2*np.pi/arms+q.uniform(-.2,.2,arms); c=Cell(R,seed,mem=DCm(),cyt=DCc(),nuc=((0,.02,.42,.30,.5),),feet=[((math.cos(a),.05,math.sin(a)),.30,.05) for a in A],gran=((F_('dg',(.80,.42,.30)),14,.04,.07),),rough=.05,nuccol=(.40,.16,.34),cut=cut); c.arm=[]
    for i,a in enumerate(A):
        l=La*q.uniform(.75,1.2)*R; u=np.linspace(0,1,40); b=q.uniform(-.5,.5); th=a+b*u**1.5; P=np.column_stack([np.cos(th),q.uniform(-.25,.25)*u,np.sin(th)])*(R*.92+l*u)[:,None]; o=inst(tubedr(P,R*(.17*(1-u)**1.1+.025),DCm(),10),par=c.e); c.arm.append((o,P,a))
        for k in (.45,.7): j=int(k*39); s_=(-1)**i*(1 if k<.5 else -1); v=np.linspace(0,1,20); d=A_([math.cos(th[j]+.9*s_),0,math.sin(th[j]+.9*s_)]); inst(tubedr(P[j]+v[:,None]*d*l*.32,R*(.075*(1-v)+.016),DCm(),8),par=c.e)
    return c
EPc=(.90,.58,.50)
def epcell(w=.62,h=2.0,kind='ent',seed=0,par=None):
    """tall gut lining cell cut open at the front, foot at z=0, brush border on top. kind: ent, gob (goblet), M"""
    e=empty(); e.parent=par; q=R3(abs(seed)+3); mem=F_('ep'+kind,{'ent':EPc,'gob':(.86,.60,.54),'M':(.70,.60,.74)}[kind],bump=.25,nscale=5,coat=.2); cy=F_('epc'+kind,{'ent':(.96,.74,.66),'gob':(.94,.76,.70),'M':(.86,.78,.88)}[kind],rough=.6,bump=.25,coat=.05)
    n=40; th=np.linspace(0,np.pi,n); zz=np.linspace(0,1,50); wd=w*.485*(1-.07*np.sin(np.pi*zz)+(0 if kind!='gob' else -.10*np.exp(-((zz-.12)/.15)**2))); Z=zz*h
    V=np.stack([wd[:,None]*np.sign(np.cos(th))*np.abs(np.cos(th))**.45,.0+.95*np.abs(np.sin(th))**.45*np.ones((50,1)),np.repeat(Z[:,None],n,1)],-1); o=obj(V.reshape(-1,3),grid(50,n),mem); o.parent=e
    X=np.linspace(-1,1,16); FV=np.stack([wd[:,None]*X[None],.012*np.sin(9*Z[:,None]+4*X[None]+seed),np.repeat(Z[:,None],16,1)],-1); o=obj(FV.reshape(-1,3),grid(50,16)[:,::-1],cy); o.parent=e
    for s_ in (-1,1): o=inst(tubedr(np.column_stack([s_*wd,0*Z-.01,Z]),.022,mem,6),par=e)
    T=np.linspace(-1,1,16); Yt=np.linspace(0,.95,12); o=obj(np.stack(np.meshgrid(T*wd[-1],Yt,[h],indexing='ij'),-1).reshape(-1,3),grid(16,12)[:,::-1],mem); o.parent=e
    nu=F_('nu'); inst(ball(nu,3,(w*.27,w*.2,w*.42),b=.05,seed=abs(seed)),(0,.0,h*(.26 if kind!='gob' else .16)),par=e)
    if kind=='ent': 
        mv=tubed([[0,0,0],[0,0,.08],[0,0,.17]],.017,F_('mvl',(.98,.76,.68),coat=.3),6); [inst(mv,(x,y,h),par=e) for x in np.linspace(-.44,.44,11)*w*1.0 for y in np.arange(.0,.95,.09)]
        mt=ball(F_('mit',(.60,.22,.18)),2,(.035,.03,.08)); [inst(mt,(q.uniform(-.30,.30)*w,-.0,h*q.uniform(.50,.90)),(0,q.uniform(-.5,.5),0),par=e) for _ in range(9)]
    if kind=='gob': mu=ball(F_('mug',(.62,.84,.80),rough=.25,coat=.5),2); [inst(mu,(q.uniform(-.34,.34)*w*(.6+.6*k),-.01+q.uniform(-.02,.03),h*(.42+.56*k)),s=q.uniform(.06,.095),par=e) for k in q.uniform(0,1,46)]
    tj=F_('tj',(.36,.20,.52),coat=.4); [inst(ball(tj,2,(.045,.045,.10)),(s_*w*.485,-.02,h*.93),par=e) for s_ in (-1,1)]
    return e
def pack(n,inside,x,z,d,seed=1,P0=None):
    """n random points (x,z) at least d apart where inside(x,z) is true"""
    q=R3(seed); P=[] if P0 is None else list(P0); k0=len(P)
    for _ in range(n*60):
        if len(P)-k0>=n: break
        p=(q.uniform(*x),q.uniform(*z))
        if inside(*p) and (not P or ((A_(P)-A_(p))**2).sum(1).min()>d*d): P.append(p)
    return P[k0:]
def flag(kind=1,pep=(.95,.22,.20),par=None):
    """HLA molecule standing on a membrane: class 1 (one long chain and a small ball) or class 2 (two equal chains); a groove on top holds a peptide"""
    e=empty(); e.parent=par; m1,m2=((F_('h1a',(.24,.56,.66),bump=.2,coat=.35),F_('h1b',(.60,.80,.82),coat=.35)) if kind==1 else (F_('h2a',(.26,.58,.40),bump=.2,coat=.35),F_('h2b',(.52,.76,.44),bump=.2,coat=.35)))
    inst(beads([[-.05,0,-.12],[-.05,0,.02],[-.06,0,.15],[-.09,0,.30],[-.13,0,.40]],[.035,.04,.07,.075,.065],m1,l=2),par=e); inst(beads([[.08,0,.15],[.12,0,.33],[.12,0,.42]] if kind==1 else [[.06,0,-.12],[.06,0,.02],[.07,0,.15],[.10,0,.30],[.13,0,.40]],[.065,.05,.05] if kind==1 else [.035,.04,.07,.075,.065],m2 if kind!=1 else m2,l=2),par=e)
    if kind==1: inst(beads([[.03,0,.30],[.06,0,.40],[.13,0,.36]],[.075,.055,.055],m1,l=2),par=e)
    if pep is not None: inst(beads([[-.05,-.02,.47],[0,-.03,.49],[.05,-.02,.47]],[.036,.042,.036],glow(f'pep{pep}',pep,.35),l=2),par=e)
    return e

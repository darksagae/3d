# coronary artery opened along its length. state(): plaque height H (0..1), core, crack, clot, spasm
RL,TI,TM,TA=2.05,.10,.32,.40; NX,NA=300,150; XA,XB=-10,10; A0,A1=-math.pi*.73,math.pi*.60; PH0=A0+.55
xs=np.linspace(XA,XB,NX); an=np.linspace(A0,A1,NA); Xg,Ag=np.meshgrid(xs,an,indexing='ij')
def plaque(x,a,H,L=3.1,W=1.25): return H*1.95*np.exp(-np.abs(x/L)**2.6)*np.exp(-np.abs(((a-PH0+np.pi)%(2*np.pi)-np.pi)/W)**2.4)
INT,MED,ADV=(.80,.34,.27),(.55,.10,.09),(.74,.50,.34); CAP,CORE,FOAM=(.86,.62,.50),(.78,.40,.03),(.86,.56,.12)
wm=vmat('wall',ns=3.2,bump=.32); cm=vmat('cutface',ns=5,bump=.30,coat=.12,rough=.5)
def cyl(X,A,r): return np.stack([X,r*np.cos(A),r*np.sin(A)],-1).reshape(-1,3)
def RB(x,s): return RL*(1-s.get('spasm',0)*.62*np.exp(-(x/2.2)**2))   # wall position; in spasm the muscle pulls the whole wall in
def lum(x,a,s): return RB(x,s)*(1-.05*s.get('tone',0))*(1+.012*np.sin(3*a+x))-plaque(x,a,s['H'])
rO=lambda x,a:RL+TI+TM+TA+.06*np.sin(1.3*x+2*a)+.05*np.sin(3.1*x-3*a)
G=grid(NX,NA); inn=cmesh('inn',cyl(Xg,Ag,np.full_like(Xg,RL)),G,np.ones((NX*NA,3)),wm); out=cmesh('outw',cyl(Xg,Ag,rO(Xg,Ag)),G[:,::-1],np.tile(ADV,(NX*NA,1)),wm)
NR=90; us=np.linspace(0,1,NR); FC=[]
for k,a in enumerate((A0,A1)):
    Xc,Uc=np.meshgrid(xs,us,indexing='ij'); FC.append((cmesh(f'cut{k}',np.zeros((NX*NR,3)),grid(NX,NR) if k else grid(NX,NR)[:,::-1],np.ones((NX*NR,3)),cm),a,Xc,Uc))
def setart(s):
    setv(out,cyl(Xg,Ag,rO(Xg,Ag)-.62*(RL-RB(Xg,s)))); r=lum(Xg,Ag,s); V=cyl(Xg,Ag,r); setv(inn,V); h=plaque(Xg,Ag,s['H']).ravel()/1.95; n=nz(V,1.6,3); st=np.clip(s.get('streak',0)*np.exp(-np.abs(Xg/3.4)**2.4)*np.exp(-np.abs((Ag-PH0)/1.3)**2.4),0,1).ravel()*np.clip(.65+.5*n,0,1); c=mix(INT,(.86,.55,.14),np.clip(st*.9+.75*np.clip(h*1.6,0,1),0,1)*(1-.45*np.clip(h*1.4-.3,0,1)))
    ck=s.get('crack',0)
    if ck: d=np.exp(-((Xg-.35+.16*np.sin(6*Ag))/(.10+.42*ck))**2)*np.exp(-np.abs((Ag-A0-.25)/.62)**4); V=cyl(Xg,Ag,r+.55*ck*d); setv(inn,V); d=d.ravel(); c=c*(1-d[:,None]*ck)+np.array([.55,.09,.05])*d[:,None]*ck
    setc(inn,c)
    for o,a,Xc,Uc in FC:
        x=Xc; ri=lum(x,np.full_like(x,a),s); 
        if ck: ri=ri+.55*ck*np.exp(-((x-.35+.16*np.sin(6*a))/(.10+.42*ck))**2)*np.exp(-np.abs((a-A0-.25)/.62)**4)
        ckd=(ck*np.exp(-((x-.35+.16*np.sin(6*a))/(.10+.34*ck))**4)*np.exp(-np.abs((a-A0-.25)/.62)**4)).ravel() if ck else 0.; dR=RL-RB(x,s); ro=rO(x,np.full_like(x,a))-.62*dR; r=ri+(ro-ri)*Uc; V=cyl(x,np.full_like(x,a),r); setv(o,V); q=(r).ravel(); X1=x.ravel(); B_=(RL-dR).ravel(); TMs=TM+.38*dR.ravel(); hh=(RL-dR-ri).ravel().clip(0); n=nz(np.column_stack([X1,q]),3.2,7); n2=nz(np.column_stack([X1,q]),7,8)
        C=np.tile(np.array(INT)*.95,(len(q),1)); t=sm((q-(B_+TI)+.03*n)/.05); C=C*(1-t[:,None])+mix(MED,(.72,.26,.21),np.clip(.5+.45*np.sin(q*62+1.5*n+.4*np.sin(X1*2)),0,1))*t[:,None]; t=sm((q-(B_+TI+TMs)+.05*n)/.07); C=C*(1-t[:,None])+mix(ADV,(.90,.78,.62),np.clip(.5+.5*n2,0,1))*t[:,None]
        dep=q-ri.ravel(); cap=(.17+.04*n)*(1-ckd)-.12*ckd; ins=np.clip(hh/.5,0,1); fib=(1-ckd)*ins*(q<B_+TI)*sm((hh-dep+.02)/.05*0+1); C=C*(1-fib[:,None])+mix(CAP,(.95,.80,.70),np.clip(.5+.4*np.sin(dep*60+2*n),0,1))*fib[:,None]
        core=s.get('core',1)*sm((dep-cap)/.07)*sm((B_-.05-q)/.08+.4)*sm((hh-.42)/.25); C=C*(1-core[:,None])+mix(CORE,(.95,.72,.22),np.clip(.5+.55*n2,0,1))*core[:,None]; st=s.get('streak',0)*np.exp(-np.abs(X1/3.4)**2.4)*(q<B_+TI)*(1-ins)*(1 if a==A0 else 0); C=C*(1-st[:,None])+np.array(FOAM)*st[:,None]
        setc(o,C.clip(0,1))
Xr,Fr=SL.cell_grid(40,22); rb=cyc.flesh('rb',(.46,.010,.010),sss=0,rough=.46,bump=.22,nscale=9,mottled=.3,coat=.06,nscale2=2.); rme=kit.mesh_obj('rme',Xr*.36,Fr,rb,link=False).data
lanes=[]
def cells(n=150,sp=2.6):
    for l in range(n):
        a,q,p0=rng.uniform(0,6.28),rng.uniform(0,1)**.5*.84,rng.uniform(0,1); k=int((XB-XA)/sp)+1
        for i in range(k): lanes.append((kit.instance('c',rme),a,q,p0,i,rng.uniform(0,6,3)))
    return sp
def flow(ph,s,sp,stop=None,vel=1,mp=None):
    """cells move one spacing per loop; they speed up and crowd through a narrowing"""
    for o,a,q,p0,i,rt in lanes:
        x=XA+((i+p0+ph*vel)*sp)%((int((XB-XA)/sp)+1)*sp); aa=a; x,gone=mp(x,q) if mp else (x,False); r=np.array([lum(np.array(x),np.array(aa+2*np.pi*k),s) for k in (0,)])[0]; r=max(.25,float(r)-.36)*(.72 if -2.5<(aa-(A0-.9)+np.pi)%(2*np.pi)-np.pi<.9 and ((aa+np.pi)%(2*np.pi)-np.pi<A0 or (aa+np.pi)%(2*np.pi)-np.pi>A1) else 1); y,z=r*q*math.cos(aa),r*q*math.sin(aa); hid=x>XB
        if stop is not None and x>stop: hid=True
        hid=hid or gone
        # keep clear of the plaque from the other side
        o.hide_render=hid; o.location=(x,y,z); o.rotation_euler=tuple(rt+np.array([1.,.6,.3])*(x*.35))
cam=kit.camera(42)
def view(loc=(-3.4,-15.6,4.6),tgt=(-.2,0,-.2),up=(.42,0,1),fs=.6): kit.look(cam,loc,tgt,up); cam.data.dof.use_dof=True; cam.data.dof.focus_distance=float(np.linalg.norm(np.array(loc)-np.array(tgt)))-1.3; cam.data.dof.aperture_fstop=fs
world(); area3()

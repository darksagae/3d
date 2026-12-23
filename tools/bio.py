# shared kit: cells, germs, membranes, vessels, tissue, organs. Runs inside tools/scene.py. Camera looks along +y; z is up.
from mathutils import Euler,Matrix,Vector
from scipy.spatial import cKDTree
A_=np.array; R3=lambda s:np.random.default_rng(s); ss=lambda f,a,b:float(sm((f-a)/(b-a))); _M={}
def F_(n,col=(.8,.4,.3),**k):
    if n not in _M: d=dict(sss=0,rough=.42,bump=.25,nscale=6,mottled=.2,coat=.2); d.update(k); _M[n]=cyc.flesh(n,col,**d)
    return _M[n]
def glow(n,col,st):
    m=F_(n,col); P=m.node_tree.nodes['Principled BSDF']; P.inputs['Emission Color'].default_value=(*col,1); P.inputs['Emission Strength'].default_value=st; return m
def see(n,col,alpha,rough=.35,coat=.2):   # thin, partly see-through surface
    m=F_(n,col,rough=rough,bump=.1,mottled=.05,coat=coat); m.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=alpha; return m
scn.cycles.transparent_max_bounces=16
_I={}
def ico(l):
    if l not in _I: v,f=kit.icosphere_pts(l); _I[l]=(v,np.array(f))
    return _I[l]
_n=[0]
def data(V,F,m): _n[0]+=1; return kit.mesh_obj(f'd{_n[0]}',np.asarray(V,float),np.asarray(F),m,link=False).data
def obj(V,F,m): _n[0]+=1; return kit.mesh_obj(f'o{_n[0]}',np.asarray(V,float),np.asarray(F),m)
def ball(m,l=3,s=(1,1,1),b=.0,fr=4,seed=1): v,f=ico(l); return data(v*A_(s)*(1+b*nz(v,fr,seed))[:,None],f,m)
def inst(me,p=(0,0,0),r=(0,0,0),s=1.,par=None):
    o=kit.instance('i',me); o.location=tuple(p); o.rotation_euler=tuple(r); o.scale=(s,)*3 if np.isscalar(s) else tuple(s)
    if par: o.parent=par
    return o
def put(o,p=None,r=None,s=None,hide=None):
    if p is not None: o.location=tuple(float(q) for q in p)
    if r is not None: o.rotation_euler=tuple(float(q) for q in r)
    if s is not None: o.scale=(float(s),)*3 if np.isscalar(s) else tuple(s)
    if hide is not None: o.hide_render=bool(hide)
def hide(e,h):
    e.hide_render=bool(h)
    for c in e.children: hide(c,h)
def empty(p=(0,0,0)): e=bpy.data.objects.new('e',None); scn.collection.objects.link(e); e.location=p; return e
def tubed(P,r,m,n=8): _n[0]+=1; me=kit.tube_mesh(f't{_n[0]}',np.asarray(P,float),r,n); me.materials.clear(); me.materials.append(m); return me
def tube(P,r,m,n=8,par=None): return inst(tubed(P,r,m,n),par=par)
def rot(e): return A_(Euler(tuple(e)).to_matrix())
RBCM=lambda:F_('rb',(.46,.010,.010),bump=.2,nscale=9,mottled=.3,coat=.1,nscale2=2.); _Xr,_Fr=SL.cell_grid(44,24)
def rbcd(R=1.,m=None): return data(_Xr*R,_Fr,m or RBCM())
class Drift:   # red cells drifting along x inside a box, optional avoid function
    def __init__(s,n,x,y,z,R=1.,v=.05,seed=1,gap=1.15):
        r=R3(seed); s.o=[]; me=rbcd(R); s.x=x; s.v=v; P=[]
        for _ in range(n*60):
            if len(P)>=n: break
            p=A_([r.uniform(*x),r.uniform(*y),r.uniform(*z)])
            if all(np.linalg.norm(p-q)>2*R*gap*.8 for q in P): P.append(p); s.o.append((inst(me),p,r.uniform(0,6,3),r.uniform(.8,1.2)))
    def go(s,f,v=None):
        L=s.x[1]-s.x[0]
        for o,p,rt,k in s.o: put(o,[(p[0]-s.x[0]+f*(v or s.v)*1.)%L+s.x[0],p[1],p[2]],rt+f*.02*k)
class Cell:
    """cell cut open towards the camera. nuc: list of (x,z,rx,rz,angle); gran: list of (material,count,rmin,rmax). M holds deformable meshes"""
    def __init__(s,R=1.,seed=1,mem=None,cyt=None,nucm=None,nuc=((-.3,-.25,.4,.32,.3),),gran=(),rough=.06,feet=(),cut=-.33,l=5,squash=(1,1,1),par=None,nuccol=(.34,.12,.30)):
        s.R=R; s.e=empty(); s.e.parent=par; mem=mem or F_('mc',(.60,.34,.52),bump=.4,nscale=5); cyt=cyt or F_('cy',(.74,.50,.60),rough=.55,bump=.3,coat=.1); nucm=nucm or F_('nu',nuccol,bump=.35,nscale=6,mottled=.3); s.M=[]; s.G=[]; r=R3(seed); sq=A_(squash)
        def shp(P): d=P/np.linalg.norm(P,axis=1)[:,None]; return 1+rough*nz(d,3.,seed)+rough*.55*nz(d,8,seed+1)+sum(a*np.exp(-((d-A_(q)/np.linalg.norm(q))**2).sum(1)/w) for q,a,w in feet)
        v,f=ico(l); V=v*shp(v)[:,None]*R; k=V[:,1]>cut*R; fm=f[k[f].all(1)]; ang=np.linspace(0,2*np.pi,220); hy=np.full(220,cut)
        for _ in range(30): di=np.column_stack([np.cos(ang)*np.sqrt(1-hy**2),hy,np.sin(ang)*np.sqrt(1-hy**2)]); hy=(.5*hy+.5*cut/shp(di)).clip(-.95,.95)
        bd=di*shp(di)[:,None]*R; e_=np.sort(np.vstack([fm[:,[0,1]],fm[:,[1,2]],fm[:,[2,0]]]),1); eu,ec=np.unique(e_,axis=0,return_counts=True); bv=np.unique(eu[ec==1]); V[bv]=bd[cKDTree(bd).query(V[bv])[1]]
        rad=np.linspace(0,1,24); FV=(rad[:,None,None]*(bd*[1,0,1])[None]).reshape(-1,3); FV[:,1]=cut*R-.03*R*nz(FV/R,2.5,seed)*(1-np.repeat(rad,220)**4)
        for V_,F2,m in ((V,fm,mem),(FV,grid(24,220),cyt)): V_=V_*sq; o=obj(V_,F2,m); o.parent=s.e; s.M.append((o,V_))
        s.nuc=[]
        for x,z,rx,rz,a in nuc:
            v3,f3=ico(4); q=v3*(1+.05*nz(v3,4,seed+3))[:,None]*A_([rx,min(rx,rz)*.75,rz])*R; c,s_=math.cos(a),math.sin(a); q=np.column_stack([q[:,0]*c-q[:,2]*s_,q[:,1],q[:,0]*s_+q[:,2]*c])+A_([x*R,cut*R,z*R]); q=q*sq; o=obj(q,f3,nucm); o.parent=s.e; s.M.append((o,q)); s.nuc.append((o,q))
        pts=[]
        for m,n,a,b in gran:
            me=ball(m,2,b=.03); c=0
            for _ in range(n*80):
                if c>=n: break
                th,q=r.uniform(0,2*np.pi),r.uniform(0,1)**.5*.93; bb=bd[int(th/2/np.pi*219)]; p=A_([bb[0],0,bb[2]])*q; g=r.uniform(a,b)*R
                if np.hypot(p[0]-bb[0],p[2]-bb[2])<g*1.2 or any(((p[0]/R-x)/(rx+g/R))**2+((p[2]/R-z)/(rz+g/R))**2<1. for x,z,rx,rz,_a in nuc) or any(np.hypot(p[0]-u[0],p[2]-u[2])<(g+u[3])*.98 for u in pts): continue
                pts.append((p[0],0,p[2],g)); c+=1; p=(p+A_([0,cut*R*1.03,0]))*sq; s.G.append([inst(me,p,s=g,par=s.e),p,g,r.uniform()])
        s.bd=bd*sq; s.cut=cut*R
    def deform(s,fn):
        for o,V in s.M: setv(o,fn(V))
        for g in s.G: g[0].location=tuple(fn(g[1][None])[0])
    def at(s,p,r=None,sc=None): put(s.e,p,r,sc)
VIO=lambda:F_('nu',(.34,.12,.30)); 
def neutrophil(R=1.,seed=1,**k): return Cell(R,seed,mem=F_('nm',(.78,.62,.66),bump=.35,nscale=6),cyt=F_('nc',(.88,.72,.74),rough=.55,coat=.1),nuc=((-.45,.12,.25,.2,.5),(-.12,.38,.26,.2,-.2),(.26,.22,.25,.21,.6),(.36,-.18,.22,.2,0)),gran=((F_('ng',(.70,.36,.46)),70,.025,.05),),nuccol=(.30,.10,.34),**k)
def lymphocyte(R=.8,seed=2,col=(.52,.62,.74),**k): return Cell(R,seed,mem=F_(f'lm{col}',col,bump=.3),cyt=F_(f'lc{col}',tuple(min(1,q*1.25) for q in col),rough=.55,coat=.1),nuc=((.05,0,.66,.64,0),),rough=.05,nucm=F_('ln',(.26,.12,.36),bump=.4,nscale=4,mottled=.35),**k)
def macrophage(R=1.4,seed=3,**k): d=dict(feet=(((.8,-.1,.6),.4,.06),((-.7,0,.7),.35,.05),((.6,0,-.8),.32,.05)),gran=((F_('mg',(.52,.30,.50)),26,.04,.09),)); d.update(k); return Cell(R,seed,**d)
def plasma(R=.9,seed=4,**k): return Cell(R,seed,mem=F_('pm',(.36,.42,.66)),cyt=F_('pc',(.48,.54,.80),rough=.5),nuc=((-.38,.1,.36,.34,0),),squash=(1.25,1,1),**k)
def mastcell(R=1.2,seed=5,n=130,**k): return Cell(R,seed,mem=F_('mm',(.70,.46,.62)),cyt=F_('mcy',(.86,.68,.76),rough=.55),nuc=((0,.05,.36,.33,0),),gran=((F_('hi',(.36,.06,.40),rough=.35,coat=.4),n,.045,.075),),**k)
# germs
def cocci(m=None,R=.16,cap=None):
    m=m or F_('coc',(.16,.36,.62),bump=.25,nscale=9); e=empty(); v,f=ico(3)
    d=data(np.vstack([v*R*A_([1.12,1,1])+[-R*.92,0,0],v*R*A_([1.12,1,1])+[R*.92,0,0]]),np.vstack([f,f+len(v)]),m); inst(d,par=e)
    if cap: inst(data(v*A_([2.25,1.45,1.45])*R*(1+.04*nz(v,5,2))[:,None],f,see('caps',(.62,.80,.92),.22)),par=e)
    return e
def rodd(L=.5,R=.1,m=None,bend=0): t=np.linspace(-1,1,26); m=m or F_('rod',(.30,.50,.30)); x=t*L; return tubedr(np.column_stack([x,0*t,bend*t**2]),R*np.sqrt(np.clip(1-np.abs(t)**8,0.003,1)),m,14)
def tubedr(P,rad,m,n=12):
    P=np.asarray(P,float); T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[.13,.97,.21]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N); t=np.arange(n+1)/n*2*np.pi; rad=np.broadcast_to(rad,len(P)); V=(P[:,None]+rad[:,None,None]*(np.cos(t)[None,:,None]*N[:,None]+np.sin(t)[None,:,None]*B[:,None])).reshape(-1,3); return data(V,grid(len(P),n+1),m)
def collagen(n,x,y,z,seed=1,avoid=None,r=(.018,.05),col=(.86,.68,.58)):
    q=R3(seed); m=F_('co',col,rough=.5,nscale=5,mottled=.15,coat=.1); t=np.linspace(x[0],x[1],50); O=[]
    for i in range(n):
        c=np.column_stack([t,q.uniform(*y)+.3*np.sin(t*q.uniform(.4,.9)+q.uniform(0,6)),q.uniform(*z)+.2*np.sin(t*q.uniform(.4,1.1)+q.uniform(0,6))])
        if avoid is not None and avoid(c): continue
        O.append(tube(c,q.uniform(*r),m,7))
    return O
class Endo:   # sheet of flat lining cells at height z; gap(i) separates neighbours at the front row
    def __init__(s,z=0,w=2.05,nx=5,rows=4,y0=-1.2,m=None,seed=0):
        m=m or F_('en',(.80,.30,.24),bump=.3,nscale=4,coat=.25); g=np.linspace(-1,1,50); X,Y=np.meshgrid(g,g,indexing='ij'); e=np.maximum(np.abs(X)**5,np.abs(Y)**5); ed=(1-e).clip(0,1)**.5; GF=grid(50,50); s.o=[]; s.w=w
        for j in range(rows):
            for i in range(-nx,nx+1):
                top=.10*ed+.30*np.exp(-(X/.42)**2-(Y/.42)**2)*ed; W=.05*nz(np.stack([X+i*2,Y+j*2],-1).reshape(-1,2),1.2,3+seed).reshape(X.shape); V=np.vstack([np.stack([X*w*.4925,Y*1.16,top+W],-1).reshape(-1,3),np.stack([X*w*.4925,Y*1.16,-.14*ed+W],-1).reshape(-1,3)]); s.o.append((obj(V,np.vstack([GF[:,::-1],GF+2500]),m),i*w+(j%2)*w/2,y0+j*2.35,z,i,j))
        s.gap(0)
    def gap(s,g,only=None,dz=None):
        for o,x,y,z,i,j in s.o: k=1-g if only is None or (i,j) in only else 1; o.location=(x,y,z+(dz(x) if dz else 0)); o.scale=(k,1,1+.8*(1-k))
class Mem:    # lipid membrane sheet cut at the front
    def __init__(s,x=(-5.2,5.3),y=(-1.3,4.2),h=.165,r=.085,col=(.80,.42,.30),th=.34,tails=True):
        hm=ball(F_(f'hd{col}',col,rough=.38,bump=.12,nscale=8,mottled=.12,coat=.25),2); tm_=ball(F_('tl',(.92,.80,.55),rough=.5,coat=.1),2,(.35,.35,1.6)); s.o=[]; s.th=th; q=R3(1)
        for i,xx in enumerate(np.arange(*x,h)):
            for j,yy in enumerate(np.arange(*y,h)):
                for k in ((0,1) if j<3 else (0,)): s.o.append((inst(hm,s=r),xx+(j%2)*h/2,yy,-th*k,q.uniform(0,1,2)))
            if tails:
                for k in (.3,.7): s.o.append((inst(tm_,s=r),xx,y[0],-th*k,q.uniform(0,1,2)))
        s.go()
    def go(s,zf=None,hid=None):
        P=A_([[x,y,z] for _,x,y,z,_ in s.o]); Z=zf(P[:,0],P[:,1]) if zf else 0*P[:,0]; H=hid(P[:,0],P[:,1],A_([q for *_,q in s.o])) if hid else np.zeros(len(P),bool); D=0*P[:,:2]
        if isinstance(Z,tuple): Z,D=Z
        for (o,*_),p,z,h,d in zip(s.o,P,Z,H,D): o.location=(p[0]+d[0],p[1]+d[1],p[2]+z); o.hide_render=bool(h)
def beads(P,R,m,j=.05,l=3):  # protein built from soft beads
    v,f=ico(l); return data(np.vstack([v*r*(1+j*nz(v,5,i))[:,None]+p for i,(p,r) in enumerate(zip(np.asarray(P,float),np.broadcast_to(R,len(P))))]),np.vstack([f+len(v)*i for i in range(len(P))]),m)
def blob(m,n=9,R=.3,seed=1,sp=.6,l=3): q=R3(seed); P=q.normal(0,sp*R,(n,3)); return beads(P,q.uniform(.45,.75,n)*R,m,l=l)
def dna(L=6,r=.32,turns=4,m1=None,m2=None,rung=True,par=None,fn=None):
    m1=m1 or F_('d1',(.16,.34,.66)); m2=m2 or F_('d2',(.80,.52,.16)); t=np.linspace(0,1,int(60*turns)); a=t*turns*2*np.pi; fn=fn or (lambda P:P); O=[]
    for ph,m in ((0,m1),(2.4,m2)): O.append(tube(fn(np.column_stack([(t-.5)*L,r*np.cos(a+ph),r*np.sin(a+ph)])),r*.2,m,8,par))
    if rung:
        for k in np.arange(3,len(t),6): p,q=[A_([(t[k]-.5)*L,r*math.cos(a[k]+ph),r*math.sin(a[k]+ph)]) for ph in (0,2.4)]; O.append(tube(fn(np.vstack([p,(p+q)/2,q])),r*.10,F_('d3',(.78,.74,.70)),6,par))
    return O
def cutring(R,th,cols,m=None,x=0,z=0): pass
def section(xr,zt,zb,colf,m=None,y=-1.3,nx=420,nz_=260,back=3.8,topcol=None,ny=60,topf=None,hole=None):
    """block of tissue: painted front face plus its upper surface. zt(x,y)->height, colf(x,z,depth)->rgb"""
    m=m or vmat('sec',rough=.5,bump=.22,ns=5,coat=.12); X=np.linspace(*xr,nx); U=np.linspace(0,1,nz_); Xg,Ug=np.meshgrid(X,U,indexing='ij'); T=zt(Xg,np.full_like(Xg,y)); Z=T+(zb-T)*Ug; o1=cmesh(f's{_n[0]}',np.stack([Xg,np.full_like(Xg,y),Z],-1).reshape(-1,3),(lambda G_:G_ if hole is None else G_[~hole(Xg.ravel(),Z.ravel())[G_].any(1)])(grid(nx,nz_)),np.clip(colf(Xg.ravel(),Z.ravel(),(T-Z).ravel()),0,1),m)
    Y=np.linspace(y,back,ny); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); T=zt(Xg,Yg); c=topf(Xg.ravel(),Yg.ravel(),T.ravel()) if topf else np.tile(topcol or (.8,.4,.35),(Xg.size,1)); _n[0]+=1; o2=cmesh(f's{_n[0]}',np.stack([Xg,Yg,T],-1).reshape(-1,3),grid(nx,ny)[:,::-1],np.clip(c,0,1),m); return o1,o2
def paint(c,mask,col): mask=np.broadcast_to(np.clip(np.asarray(mask,float),0,1),(len(c),))[:,None]; return c*(1-mask)+A_(col)[None]*mask if np.ndim(col)==1 else c*(1-mask)+col*mask
O2=lambda s=.09:data(np.vstack([ico(2)[0]*s+[-s*.8,0,0],ico(2)[0]*s+[s*.8,0,0]]),np.vstack([ico(2)[1],ico(2)[1]+len(ico(2)[0])]),F_('o2',(.72,.86,.98),rough=.3,mottled=.05,coat=.3))
CO2=lambda s=.08:data(np.vstack([ico(2)[0]*s*1.15,ico(2)[0]*s+[-s*1.8,0,0],ico(2)[0]*s+[s*1.8,0,0]]),np.vstack([ico(2)[1]+k*len(ico(2)[0]) for k in range(3)]),F_('co2',(.36,.38,.46),rough=.3,mottled=.05,coat=.3))
def organ(f,c=None,s=None):
    D=np.load(ROOT+f'/organs/{f}.npz'); K=[k[:-2] for k in D.files if k.endswith('_v')]; return {k:(D[k+'_v'].astype(float),D[k+'_f']) for k in K}
def capface(meshes,axis,val,xr,zr,n=(500,400)):
    """which closed mesh contains each point of the plane axis=val; returns grid points and one mask per mesh (ray parity)"""
    from mathutils.bvhtree import BVHTree
    a,b=[q for q in range(3) if q!=axis]; X=np.linspace(*xr,n[0]); Z=np.linspace(*zr,n[1]); H=[]
    for V,F in meshes:
        P=V[F]; mk=np.zeros(n,bool); lo,hi=P[:,:,axis].min(1),P[:,:,axis].max(1); P=P[(lo<=val)&(hi>=val)]; S=[]
        for t in P:
            q=[]
            for i in range(3):
                p0,p1=t[i],t[(i+1)%3]; d0,d1=p0[axis]-val,p1[axis]-val
                if (d0<0)!=(d1<0): u=d0/(d0-d1); w=p0+(p1-p0)*u; q.append((w[a],w[b]))
            if len(q)==2: S.append(q)
        S=A_(S).reshape(-1,2,2); C=np.zeros((n[0],n[1]+1),int)
        for (x0,z0),(x1,z1) in S:
            if x0>x1: x0,z0,x1,z1=x1,z1,x0,z0
            i0,i1=np.searchsorted(X,[x0,x1])
            for i in range(i0,i1): zz=z0+(z1-z0)*(X[i]-x0)/(x1-x0+1e-12); C[i,np.searchsorted(Z,zz)]+=1
        H.append(np.cumsum(C,1)[:,:-1]%2==1)
    return X,Z,H
def clipmesh(V,F,axis,val,keep=1): k=(V[:,axis]-val)*keep>=0; return V,F[k[F].all(1)]
def std(loc=(.6,-12,2.2),tgt=(0,0,0),lens=40,fs=1.,up=(0,0,1),bg=(.040,.012,.014)):
    c=kit.camera(lens); world(bg=bg); area3(); 
    def v(loc=loc,tgt=tgt): kit.look(c,loc,tgt,up); c.data.dof.use_dof=fs<20; c.data.dof.focus_distance=float(np.linalg.norm(A_(loc)-A_(tgt)))-.6; c.data.dof.aperture_fstop=fs
    v(); return v
class Tube:   # small vessel along x, opened at the front. set(R(x)->radius) ; cells flow inside
    def __init__(s,x=(-7,7),z=0,y=0,wall=.16,m=None,m2=None,n=0,Rc=.42,seed=1,sp=2.4,q=.7,back=True,rb=None):
        s.x=np.linspace(*x,160); s.a=np.linspace(0,np.pi,60); s.X,s.A=np.meshgrid(s.x,s.a,indexing='ij'); s.z=z; s.y=y; s.w=wall; m=m or F_('ti',(.80,.30,.24),bump=.3,nscale=4); m2=m2 or F_('to',(.72,.46,.36),bump=.35,nscale=4); g=grid(160,60); s.i=obj(np.zeros((9600,3)),g,m); s.o=obj(np.zeros((9600,3)),g[:,::-1],m2); s.r=[obj(np.zeros((320,3)),grid(160,2) if k else grid(160,2)[:,::-1],m2) for k in (0,1)]
        r=R3(seed); me=rbcd(Rc,rb); s.c=[(inst(me),r.uniform(0,2*np.pi),r.uniform(0,1)**.5*q,r.uniform(),r.uniform(0,6,3),i) for _ in range(n) for i in range(int((x[1]-x[0])/sp)+1)]; s.sp=sp; s.L=x; s.Rc=Rc; s.per=(int((x[1]-x[0])/sp)+1)*sp   # whole number of spacings: no gap in the stream
    def set(s,R,f=None,cz=None,v=1.,T=40,stop=None,mp=None):
        Rx=np.broadcast_to(np.asarray(R(s.x),float),s.x.shape); zc=(cz(s.x) if cz else 0*s.x)+s.z; s.Rx=Rx; s.zc=zc
        def cyl(r): return np.stack([s.X,s.y+r[:,None]*np.sin(s.A),zc[:,None]+r[:,None]*np.cos(s.A)],-1).reshape(-1,3)
        setv(s.i,cyl(Rx)); setv(s.o,cyl(Rx+s.w))
        for k,o in zip((1,-1),s.r): setv(o,np.stack([np.repeat(s.x,2),np.full(320,s.y),np.column_stack([zc+k*Rx,zc+k*(Rx+s.w)]).ravel()],-1))
        if f is not None:
            for o,a,q,p,rt,i in s.c:
                x=s.L[0]+((i+p+f/T*v)*s.sp)%s.per; x,gone=mp(x,q) if mp else (x,False); R_=float(np.interp(x,s.x,Rx)); z_=float(np.interp(x,s.x,zc)); r=max(.02,R_-s.Rc*.85)*q; put(o,(x,s.y+.15+abs(r*math.sin(a)),z_+r*math.cos(a)),rt+x*.4,hide=gone or x>s.L[1] or (stop is not None and stop(x)))

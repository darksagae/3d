# film 48 shared parts. real units (mm) from BodyParts3D: x<0 is the patient's right, y smaller is the front
def thyroid(h=1.35):   # modelled gland around the real trachea: smooth union of two lobes, isthmus. cached
    p=HERE+'/thy_mesh.npz'
    if not os.path.exists(p):
        from skimage.measure import marching_cubes as mc
        X,Y,Z=[np.arange(a,b,h) for a,b in ((-40,40),(-135,-65),(1355,1450))]; G=np.stack(np.meshgrid(X,Y,Z,indexing='ij'),-1); D=[]
        for s in (-1,1):
            for c,r in (((19.5*s,-97,1386),(10,11,16)),((20.5*s,-94,1402),(8.5,9.5,17)),((21.5*s,-91,1417),(5.5,6.5,15))): D.append((np.linalg.norm((G-A_(c))/A_(r),axis=-1)-1)*min(r))
        for x in (-10,-5,0,5,10): D.append((np.linalg.norm((G-A_([x,-116.5+abs(x)**2*.055,1388]))/A_([7,3.0,7.5]),axis=-1)-1)*3.6)
        k=.55; F=-np.log(sum(np.exp(-k*d) for d in D))/k; v,f,_,_=mc(F,0.); v=v*h+A_([X[0],Y[0],Z[0]]); fl=h*A_(np.gradient(F)).reshape(3,-1).T; fl/=np.linalg.norm(fl,axis=1)[:,None]+1e-9; n=fl[cKDTree(G.reshape(-1,3)).query(v)[1]]; j=cKDTree(v).query(v,90)[1]
        for _ in range(3): n=n[j].mean(1); n/=np.linalg.norm(n,axis=1)[:,None]+1e-9
        np.savez(p,v=v,f=f,n=n)
    Q=np.load(p); return Q['v'],Q['f'][:,::-1],Q['n']
def larynx():   # thyroid cartilage (shield, open behind) and cricoid ring
    a=np.radians(np.linspace(-118,118,90)); u=np.linspace(0,1,40); A,U=np.meshgrid(a,u,indexing='ij'); r=17+1.5*U; pk=np.exp(-(A/.30)**2); X=r*np.sin(A)*1.05; Y=-98-r*np.cos(A)*1.05-5.5*pk*(.35+.65*U); Zt=1452-9*np.exp(-(A/.22)**2)+3*np.abs(A)/2; Zb=1428+2*np.abs(np.sin(A)); Z=Zb+(Zt-Zb)*U; n=np.stack([np.sin(A),-np.cos(A),0*A],-1); P=np.stack([X,Y,Z],-1); V1=(P+n*1.1).reshape(-1,3); V2=(P-n*1.1).reshape(-1,3); g=grid(90,40); m=3600; ed=[]
    for r_ in (list(range(0,40)),list(range(89*40,90*40)),[i*40 for i in range(90)],[i*40+39 for i in range(90)]): q=A_(r_); ed.append(np.column_stack([q[:-1],q[1:],q[1:]+m])); ed.append(np.column_stack([q[:-1],q[1:]+m,q[:-1]+m]))
    t=np.linspace(0,2*np.pi,90); ring=np.column_stack([15.5*np.sin(t),-98-16*np.cos(t),1421.5+3.*(1-np.cos(t))]); return (np.vstack([V1,V2]),[g[:,::-1],g+m,np.vstack(ed)]),ring
iod=lambda s=.055:ball(glow('iod',(.56,.22,.92),.55),2,(s,)*3)
def hormd(n=4,s=.062):   # hormone: two rings with n iodines (T4 = 4, T3 = 3)
    v,f=ico(2); P=[(-.95,0,0),(.95,0,0),(0,0,.25)]; Q=[(-1.75,0,.95),(-1.75,0,-.95),(1.75,0,.95),(1.75,0,-.95)][:n]; a=data(np.vstack([v*s*1.1+A_(p)*s*1.25 for p in P]),np.vstack([f+i*len(v) for i in range(3)]),F_('hor',(.99,.74,.22),coat=.4,rough=.3)); b=data(np.vstack([v*s*.95+A_(p)*s*1.25 for p in Q]),np.vstack([f+i*len(v) for i in range(n)]),glow('iod',(.56,.22,.92),.55)); return a,b
def horm(me,par=None): e=empty(); e.parent=par; [inst(m,par=e) for m in me]; return e
def igg(m=None,s=1.,par=None):   # antibody, arms along -z
    m=m or F_('igg',(.90,.36,.30),coat=.35); P=[[0,0,.52],[0,0,.30],[0,0,.10],[-.17,0,-.10],[-.30,0,-.28],[-.40,0,-.46],[.17,0,-.10],[.30,0,-.28],[.40,0,-.46]]; return inst(beads(A_(P)*s,A_([.15,.13,.11,.12,.13,.12,.12,.13,.12])*s,m),par=par)
class Fol:   # follicle cut open: ring of cells and a pool. set(h, rin scallop, R)
    def __init__(s,c=(0,0,0),R=2.5,n=20,dep=.7,cut=-.40,seed=1,l=5,cy=(.93,.64,.60),me=(.70,.32,.34),nu=True,ph=0,tag=''):
        s.c=A_(c,float); s.R=R; s.n=n; s.seed=seed; r=R3(seed); v,f=ico(l); q=np.sign(v)*np.abs(v)**.5; q=q/np.abs(q).max(0); s.q=q; s.cut=cut; s.dep=dep; s.O=[]; s.jit=r.uniform(-1,1,(n,3)); mm,cc=F_('fm'+tag,me,bump=.3,nscale=5),F_('fc'+tag,cy,rough=.55,bump=.25,coat=.1); s.th=ph+np.arange(n)/n*2*np.pi
        for i in range(n): s.O.append((obj(q*0,f,cc),obj(q*0,f,mm)))
        s.N=[inst(ball(F_('nu',(.34,.12,.30),bump=.35),4 if l>4 else 3,(.5,.36,.5),b=.04,seed=i)) for i in range(n)] if nu else []
        s.pu=np.linspace(0,1,26); s.pa=np.linspace(0,2*np.pi,181); U,A=np.meshgrid(s.pu,s.pa,indexing='ij'); s.U,s.A=U.ravel(),A.ravel(); xz=np.column_stack([s.U*np.cos(s.A),s.U*np.sin(s.A)]); col=mix((.96,.62,.20),(.99,.78,.38),np.clip(.5+.35*nz(xz,1.6,seed)+.5*(s.U-.5),0,1)); s.P=cmesh(f'pool{seed}{tag}',np.zeros((len(s.U),3)),grid(26,181),col,vmat('pool',rough=.18,bump=.04,ns=2,coat=.7))
    def rad(s,a): return s.R
    def set(s,h=.72,sc=0.,k=None,R=None,ks=1.):   # h: cell height, k: per-cell life 0..1, ks: whole scale
        R=(R or s.R); d=2*np.pi/s.n; k=np.ones(s.n) if k is None else k
        for i,(o1,o2) in enumerate(s.O):
            hi=h*(1+.07*s.jit[i,0]); g=max(1e-3,float(k[i]))
            for o,e,yo in ((o1,1.,0),(o2,1.03,.05)):
                rr=R-hi*(.5-.5*s.q[:,2]*e*g); rr=np.where(s.q[:,2]<0,rr,rr); th=s.th[i]+s.q[:,0]*e*g*d*.485; y=np.maximum(s.q[:,1]*s.dep*g,s.cut)+yo; setv(o,np.column_stack([rr*np.cos(th),y,rr*np.sin(th)])*ks+s.c); o.hide_render=g<.02
            if s.N: r_=R-hi*(.36+.05*s.jit[i,1]); w=min(d*R*.62,.62)*.62; put(s.N[i],A_([r_*math.cos(s.th[i]),s.cut-.02,r_*math.sin(s.th[i])])*ks+s.c,(0,-s.th[i],0),A_([min(h*.52,w*1.15),w*.6,w])*ks*g,hide=g<.05)
        s.ri=R-h; w=np.abs(((s.A-s.th[0])/d)%1-.5)*2; r_=(R-h*(.965))-sc*(1-w**2)*.26; r_=r_*s.U; setv(s.P,np.column_stack([r_*np.cos(s.A),s.cut-.05+.10*s.U**4*0+0*r_,r_*np.sin(s.A)])*ks+s.c)

# the brain from below (front of the head is at the top). 0..15 clean; 15..125 grey jelly spreads over the base and wraps nerves and arteries; 120..215 the arteries narrow and a piece of brain dies
exec(open(HERE+'/lib.py').read()); exec(open(HERE+'/brainlib.py').read()); r=R3(6); c_=kit.camera(42); world(bg=(.030,.012,.016)); c_.data.dof.use_dof=False
B=brain(); cyc.area('k',(-4,-9,-14),(0,0,0),6,2300,(1,.95,.9)); cyc.area('f',(8,4,-14),(0,0,0),8,1100,(.9,.92,1)); cyc.area('r',(0,-14,3),(0,0,0),5,900,(1,.7,.6))
def tubv(P,rad,n=12):
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[.13,.97,.21]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; Bn=np.cross(T,N); t=np.arange(n+1)/n*2*np.pi; return (P[:,None]+rad[:,None,None]*(np.cos(t)[None,:,None]*N[:,None]+np.sin(t)[None,:,None]*Bn[:,None])).reshape(-1,3)
VS=[]; _art=art
def art(P,r0,r1,m=None,n=70,par=None):   # keep every artery so that it can narrow
    from scipy.interpolate import PchipInterpolator as PI
    P=A_(P,float); P=np.vstack([P[1]*.45+P[2]*.55,P[2:]]) if P[0,2]<1450 else P[1:] if P[0,2]<1475 else P; Q=PI(np.linspace(0,1,len(P)),P)(np.linspace(0,1,n)); R=np.linspace(r0,r1,n)*K; o=obj(tubv(W3(Q),R),grid(n,13),m or AV()); VS.append((o,Q,R)); return o
base_arteries()
nv=F_('nerve',(.95,.86,.58),bump=.2,nscale=6,coat=.4); NV=lambda P,R:inst(tubedr(W3(curve(P,60)),np.full(60,R*K),nv,10))
for s in (1,-1):
    NV([[1.*s,-126,1545.5],[5*s,-133,1546],[9*s,-141,1546],[13*s,-150,1545]],2.1); NV([[2*s,-124,1546],[8*s,-119,1545.5],[14*s,-114,1545]],1.9)          # optic nerve and tract
    NV([[4*s,-109,1541.5],[8*s,-116,1539],[13*s,-126,1538],[17*s,-136,1539]],1.05)                                                                       # third
    NV([[16*s,-100,1522],[22*s,-108,1521],[27*s,-117,1524]],1.9); NV([[5*s,-98,1511.5],[8*s,-106,1512],[12*s,-116,1518],[16*s,-126,1527]],.8); NV([[13*s,-92,1512],[22*s,-92,1511],[31*s,-91,1513]],1.2)   # fifth, sixth, seventh and eighth
v,f_=ico(5); gm=see('gel',(.72,.72,.46),.58,rough=.22,coat=.9); G=[]; r2=R3(2)
def zlow(x,y):   # lowest brain surface near a point, so that the jelly lies on it
    i=_T2.query_ball_point([x,y],4.); return _P2[i,2].min() if i else 1545.
_P2=np.vstack([V for k,(V,F) in BR.items() if k!='cbl' and k!='wm']); _T2=cKDTree(_P2[:,:2]); PT=[]
for x,y,s in ((0,-131,10),(0,-121,10),(8,-126,9),(-8,-126,9),(9,-116,9),(-9,-116,9),(0,-113,8),(17,-123,8.5),(-17,-123,8.5),(26,-122,7.5),(-26,-122,7.5),(34,-120,6),(-34,-120,6),(13,-107,8),(-13,-107,8),(20,-98,7.5),(-20,-98,7.5),(0,-104,8),(7,-104,7),(-7,-104,7),(0,-96,7),(9,-95,6.5),(-9,-95,6.5),(0,-142,7),(5,-149,5),(-5,-149,5),(22,-88,6),(-22,-88,6)):
    d=math.hypot(x,(y+122)*.9); z=max(min(zlow(x,y),1546.),1507.); sh=1+.14*nz(v,3.,int(abs(x)+y+300))+.05*nz(v,9,int(x+60)); G.append((inst(data(v*sh[:,None]*A_([s,s*1.05,s*.42]),f_,gm)),A_([x,y,z-.2]),16+d*1.55,r2.uniform(0,6)))
for o,*_ in G: o.data.vertices.foreach_set('co',(lambda a:(a*K).astype(np.float32).ravel())(np.array([q.co for q in o.data.vertices])))
rm=tbrod(.085,.018,.02); RO=[(inst(rm),G[int(r.integers(12))][1]+A_([r.uniform(-6,6),r.uniform(-6,6),-4.6]),r.uniform(20,80),r.uniform(0,6.28)) for _ in range(46)]; DC=A_([-37,-112,1550.])
def frame(f):
    a=.22*math.sin(2*np.pi*f/120.); u=ss(f,0,60); kit.look(c_,(1.9*math.sin(a),-5.6,-13.6),(0,-1.55,-.9),(0,-1,0))
    for o,p,t0,ph in G: k=ss(f,t0,t0+44); put(o,W3(p+A_([0,0,2.5*(1-k)])),s=(max(k,.01),max(k,.01),max(k,.01)*(1+.03*math.sin(2*np.pi*f/60.+ph))),hide=k<=.01)
    for o,p,t0,a_ in RO: k=ss(f,t0,t0+20); put(o,W3(p),(.2,.1,a_),s=max(k,1e-3),hide=k<=0)
    nr=ss(f,122,196)
    for o,Q,R in VS: d=np.minimum(np.linalg.norm((Q-A_([-25,-122,1549]))*A_([1,1,.5]),axis=1)/11.,1.4*np.linalg.norm((Q-A_([12,-122,1549]))*A_([1,1,.5]),axis=1)/11.); s=1-.72*nr*np.exp(-d**2); far=(Q[:,0]<-30)&(Q[:,1]>-126)&(Q[:,1]<-112); setv(o,tubv(W3(Q),R*np.where(far,1-.45*nr,s)))
    q=ss(f,150,214)
    for o,V,c in B:
        if o.name[:3] in('cbl','pon','med','mid'): continue
        if q>0 or f==_FRS[0]: d=np.linalg.norm((V-DC)*A_([1,.9,1]),axis=1)+3*nz(V,.14,7); setc(o,paint(c,(1-sm((d-25*q)/5))*(V[:,0]<-12)*(q>0)*.95,(.17,.07,.11))); o.data.update()

# no MODE, loop 160: the germ close up, turning; antibodies drift past and find little to hold. MODE=sleep, loop 160: a few germs lie almost still between the fibres, lymphocytes pass by
exec(open(HERE+'/lib.py').read()); SL_=os.environ.get('MODE')=='sleep'; r=R3(4)
if not SL_:
    L,W,TU=9.2,.62,7.; mo=F_('ome',(.24,.64,.60),rough=.28,bump=.14,nscale=10,coat=.6,mottled=.12); NU=460; u=np.linspace(0,1,NU); th=np.linspace(0,2*np.pi,25)
    def core(ph): a=2*np.pi*(TU*u-ph); e=np.clip(np.minimum(u,1-u)/.06,0,1)**.7; return np.column_stack([(u-.5)*L,W*e*np.cos(a),W*e*np.sin(a)]),e
    def skin(P,rad): T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[1,0,0]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N); return P,T,N,B,(P[:,None]+rad[:,None,None]*(np.cos(th)[None,:,None]*N[:,None]+np.sin(th)[None,:,None]*B[:,None])).reshape(-1,3)
    RT=empty((0,0,.55)); RT.rotation_euler=(0,-.62,0); G=obj(np.zeros((NU*25,3)),grid(NU,25),mo); G.parent=RT; fl=F_('fla',(.94,.76,.36),coat=.5,rough=.25); FL=[obj(np.zeros((NU*25,3)),grid(NU,25),fl) for _ in (0,1)]; [setattr(o,'parent',RT) for o in FL]
    pr=beads([[0,0,.05],[.05,0,.14],[-.05,0,.15]],.065,F_('omp',(.86,.36,.34),coat=.4)); PR=[(inst(pr,par=RT),i,t) for i,t in ((52,1.2),(118,3.6),(171,5.2),(226,.6),(281,2.6),(334,4.4),(402,1.9))]
    ab=iggd(.42); AB=[(inst(ab),A_([r.uniform(-3.4,3.4),r.uniform(-2.4,-1.1) if i%2 else r.uniform(1.2,2.8),r.uniform(-4.4,5.6)]),r.uniform(0,6,3),r.normal(0,1,3)) for i in range(26)]
    co=collagen(16,(-7,7),(2.6,4.6),(-6,7),seed=5,r=(.05,.13),col=(.70,.46,.42))
    view=std((.6,-13.0,1.8),(0,0,.5),fs=1.8)
    def frame(f):
        ph=f/40.; P,e=core(ph); rad=.235*(.30+.70*e); P,T,N,B,V=skin(P,rad); setv(G,V); RT.rotation_euler=(.10*math.sin(2*np.pi*f/160),-.62+.07*math.sin(2*np.pi*f/160),.10*math.cos(2*np.pi*f/160))
        for j,o in enumerate(FL): a=2*np.pi*(TU*u*1.0+ph*2)+j*1.1+u*34; Q=P+(rad*1.00)[:,None]*(np.cos(a)[:,None]*N+np.sin(a)[:,None]*B); d=np.gradient(Q,axis=0); d/=np.linalg.norm(d,axis=1)[:,None]; n_=np.cross(d,T); n_/=np.linalg.norm(n_,axis=1)[:,None]+1e-9; b_=np.cross(d,n_); setv(o,(Q[:,None]+(.034*np.clip(e*1.4-.4,.05,1))[:,None,None]*(np.cos(th)[None,:,None]*n_[:,None]+np.sin(th)[None,:,None]*b_[:,None])).reshape(-1,3))
        for o,i,t in PR: d=math.cos(t)*N[i]+math.sin(t)*B[i]; o.location=tuple(P[i]+d*rad[i]); o.rotation_euler=Vector(tuple(d)).to_track_quat('Z','Y').to_euler()
        for o,p,rt,v in AB: k=2*np.pi*f/160; put(o,p+A_([.55*math.sin(k+rt[0]),.25*math.sin(k+rt[1]),.6*math.cos(k+rt[2])]),(rt[0]+.5*math.sin(k+rt[1]),rt[1]+.6*math.sin(k+rt[2]),rt[2]))
else:
    def bg(x,z,d): q=np.column_stack([x,z]); n=nz(q,1.2,3); w=np.sin(z*3.2+1.5*np.sin(x*.8)+1.6*n); c=mix((.62,.34,.34),(.80,.52,.48),np.clip(.5+.5*w,0,1)); return paint(c,(w>.92)*.6,(.94,.76,.68))
    section((-5,5),lambda x,y:0*x+8,-8,bg,y=1.6,nx=300,nz_=420,back=2.5); collagen(46,(-6,6),(-.2,1.5),(-6,7),seed=7,r=(.05,.13)); collagen(12,(-6,6),(-1.5,-.7),(-6,7),seed=9,r=(.04,.09),avoid=lambda c:any(np.min(np.hypot(c[:,0]-x,c[:,2]-z))<.75 for x,z in ((-1.3,2.2),(1.2,.4),(-.7,-1.5),(1.7,3.2))))
    ME=trepd(1.9,.085,9,.030); G=[(inst(ME[0]),A_([x,-.62,z]),a,p) for x,z,a,p in ((-1.3,2.2,.5,.1),(1.2,.4,-.4,.5),(-.7,-1.5,.2,.8),(1.7,3.2,1.0,.3))]
    fb=[inst(tubedr(np.column_stack([np.linspace(-1,1,30),0*np.linspace(0,1,30),.12*np.sin(np.linspace(0,3,30))]),.16*np.sqrt(np.clip(1-np.linspace(-1,1,30)**2,.004,1)),F_('fib',(.86,.60,.62),bump=.2),12),(x,-.25,z),(0,a,0)) for x,z,a in ((-2.3,.6,.4),(2.1,1.9,-.5),(.4,3.9,.1),(-1.9,-2.9,-.3),(1.9,-2.0,.6),(-2.4,4.4,.2))]; [inst(ball(F_('nu',(.34,.12,.30)),3,(.26,.10,.09)),A_(o.location)+[0,-.12,0],tuple(o.rotation_euler)) for o in fb]
    c=lymphocyte(.42,3,l=4); c2=lymphocyte(.42,5,l=4); CL=[cellm(c),cellm(c2)]; LY=[(copy(CL[i%2]),z,p,s) for i,(z,p,s) in enumerate(((1.3,.0,1),(-2.4,.45,-1),(4.7,.7,1)))]
    view=std((.5,-13.0,1.4),(0,0,.45),fs=2.2)
    def frame(f):
        k=2*np.pi*f/160
        for i,(o,p,a,ph) in enumerate(G): turn(o,ME,f/160.*32,ph); put(o,p+.05*np.sin(k+A_([i,i*2,i*3])),(0,a+.06*math.sin(k+i),0))
        for i,(e,z,p,s) in enumerate(LY): u=(f/160.+p)%1; x=s*(-5.2+10.4*u); put(e,(x,-1.45,z+.35*math.sin(2*np.pi*u*2+i)),(0,s*2*np.pi*u*2,0),1+.05*math.sin(k*2+i))

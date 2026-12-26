# back of the right eye, as seen through the ophthalmoscope (nose on the right). 0-20 healthy, 20-70 arteries narrow and press the veins, 70-120 flame bleeds and pale patches, 130-180 the disc swells, 180-199 still
r=R3(9); from scipy.interpolate import splprep,splev; from scipy.ndimage import gaussian_filter
def spl(P,n): t,_=splprep(A_(P,float).T,s=0,k=min(3,len(P)-1)); return A_(splev(np.linspace(0,1,n),t)).T
RR=2.95; D0=A_([1.05,.05]); M0=A_([-.95,-.12]); n=560; g=np.linspace(-RR,RR,n); X,Z=np.meshgrid(g,g,indexing='ij'); x,z=X.ravel(),Z.ravel(); rad=np.hypot(x,z); dd=np.hypot((x-D0[0])/.90,z-D0[1]); md=np.hypot(x-M0[0],z-M0[1]); P=np.column_stack([x,z])
bowl=lambda x,z:-.055*(np.asarray(x)**2+np.asarray(z)**2)+.55
base=np.tile(A_([.78,.25,.105]),(n*n,1))*(1+.09*nz(P,.8,2)+.05*nz(P,3.,3)+.03*nz(P,11.,5))[:,None]; base=paint(base,.55*np.exp(-(md/.50)**2),(.33,.06,.03)); base=paint(base,.35*np.exp(-(md/.10)**2),(.95,.62,.40)); base=base*(1-.55*sm((rad-1.7)/1.3))[:,None]
disc=1-sm((dd-.47)/.05); cup=1-sm((dd-.17)/.08); rimc=np.exp(-((dd-.51)/.045)**2)
ANG=np.arctan2(z-D0[1],x-D0[0])
m=vmat('ret',rough=.42,bump=.08,ns=6,coat=.45,mott=.04); G=grid(n,n); G=G[(rad<RR*.985)[G].all(1)]; S=cmesh('ret',np.column_stack([x,bowl(x,z),z]),G,base,m)
T_=np.linspace(0,2*np.pi,120); tube(np.column_stack([RR*np.cos(T_),np.full(120,float(bowl(RR,0))-.02),RR*np.sin(T_)]),.05,F_('edge',(.02,.012,.014),bump=0,coat=0),10)
am=F_('art',(.80,.09,.055),bump=.05,coat=.6,rough=.25); vm=F_('vei',(.40,.03,.045),bump=.05,coat=.6,rough=.25); VS=[]
def add(pts,r0,r1,kind): q=spl(pts,90); q=q+np.column_stack([.022*np.sin(np.arange(90)*.21+r0*90),.022*np.cos(np.arange(90)*.17+r1*200)])*np.linspace(0,1,90)[:,None]; o=obj(np.zeros((90*13,3)),grid(90,13),am if kind=='a' else vm); VS.append([o,q,np.linspace(r0,r1,90),kind,np.ones(90)])
for sz in (1,-1):
    j=.06 if sz>0 else -.03
    add([(1.02,.05),(1.00,.45*sz),(.62,1.02*sz),(-.20,1.42*sz+j),(-1.2,1.35*sz),(-2.3,.95*sz)],.050,.020,'a'); add([(1.10,.03),(1.12,.42*sz),(.80,1.22*sz),(-.15,1.18*sz+j),(-1.1,1.62*sz),(-2.1,1.35*sz)],.066,.028,'v')
    add([(1.06,.08),(1.22,.45*sz),(1.62,1.00*sz),(2.0,1.75*sz)],.040,.018,'a'); add([(1.12,.02),(1.34,.42*sz),(1.55,1.22*sz),(1.68,2.1*sz)],.052,.024,'v')
    add([(.62,1.02*sz),(.50,1.55*sz),(.10,2.2*sz),(-.1,2.6*sz)],.028,.013,'a'); add([(.80,1.22*sz),(.92,1.70*sz),(.78,2.4*sz)],.034,.018,'v')
    add([(-.20,1.42*sz+j),(-.70,1.02*sz),(-.95,.62*sz),(-.92,.42*sz)],.020,.007,'a'); add([(-.15,1.18*sz+j),(-.45,.86*sz),(-.62,.55*sz),(-.70,.35*sz)],.024,.008,'v'); add([(-1.2,1.35*sz),(-1.7,1.75*sz),(-2.1,2.0*sz)],.018,.009,'a')
add([(1.12,.06),(1.6,.12),(2.2,.02),(2.7,.12)],.026,.012,'a'); add([(1.10,.0),(1.6,-.10),(2.3,-.18),(2.7,-.10)],.030,.014,'v')
AP=np.vstack([q[8:] for _,q,_,k,_ in VS if k=='a']); TA=cKDTree(AP); NX=[TA.query(q)[0] if k=='v' else None for _,q,_,k,_ in VS]
def fibre(px,pz,L,wd,seed):    # flame: bleeds lie between the nerve fibres and point to the disc
    d=D0-A_([px,pz]); a=math.atan2(d[1],d[0]); u=(x-px)*math.cos(a)+(z-pz)*math.sin(a); v=-(x-px)*math.sin(a)+(z-pz)*math.cos(a); st=np.exp(-(u/L)**4)*np.exp(-(v/(wd*(1-.45*np.clip(u/L,-1,1))))**2); return np.clip(1.5*st*(.68+.50*np.sin(v*95+3*np.sin(u*5+seed)))-.12,0,1)
FL=[(fibre(a,b,L,w,i),t) for i,(a,b,L,w,t) in enumerate([(.25,.70,.30,.085,72),(.45,-.72,.28,.08,78),(1.55,.62,.26,.075,84),(-.35,1.75,.28,.07,88),(-.62,-1.62,.30,.08,92),(1.60,-.75,.24,.07,96),(.55,.42,.20,.05,100)])]
def fuzz(px,pz,s,seed): return 1-sm((np.hypot((x-px)/1.25,z-pz)*(1+.16*nz(P,5.,seed))-s*.55)/(s*.75))
CW=[(fuzz(a,b,s,i+3),t) for i,(a,b,s,t) in enumerate([(-.10,.98,.19,80),(.12,-1.62,.17,88),(1.98,.55,.15,94),(.70,1.62,.14,98)])]
EX=np.zeros(n*n)
for i in range(30): a=r.uniform(0,2*np.pi); q=r.uniform(.30,.66); EX=np.maximum(EX,1-sm((np.hypot(x-M0[0]-q*math.cos(a),z-M0[1]-q*math.sin(a))-r.uniform(.012,.035))/.018))
view=std((0,-13.0,.0),(0,0,-.55),lens=43,fs=20)
def frame(f):
    k=ss(f,20,70); sw=ss(f,130,178); W=bowl(x,z)-sw*.30*np.exp(-(dd/.52)**4)+(1-sw)*.05*cup; setv(S,np.column_stack([x,W,z]))
    c=paint(base,disc*(1-.35*sw),(1.,.70,.38)); c=paint(c,cup*(1-sw),(.98,.86,.68)); c=paint(c,rimc*.35*(1-sw),(.40,.13,.07)); hal=np.exp(-(dd/.72)**4); stz=.5+.5*np.sin(ANG*46+3*np.sin(dd*6)); c=paint(c,sw*hal*(.55+.25*stz),(.93,.50,.36)); c=paint(c,sw*np.exp(-((dd-.52)/.13)**2)*np.clip(stz*1.6-.95,0,1)*.9,(.55,.03,.03))
    for w,t in CW: c=paint(c,w*ss(f,t,t+34)*.92,(.97,.90,.78))
    c=paint(c,EX*ss(f,96,128),(.98,.84,.40))
    for w,t in FL: c=paint(c,w*ss(f,t,t+26),(.42,.012,.018))
    setc(S,c)
    for (o,q,R,kind,_),nx in zip(VS,NX):
        R=R*.80; rr=R*(1-.40*k) if kind=='a' else R*(1-.80*k*np.exp(-(nx/.055)**2))*(1+.18*sw); lift=.30*sw*np.exp(-(np.hypot((q[:,0]-D0[0])/.90,q[:,1]-D0[1])/.52)**4); y=bowl(q[:,0],q[:,1])-lift-R*(.35 if kind=='v' else 1.2)-.01; Q=np.column_stack([q[:,0],y,q[:,1]]); T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[0,1.,0]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(T,N); a=np.linspace(0,2*np.pi,13); setv(o,(Q[:,None]+rr[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+.55*np.sin(a)[None,:,None]*B[:,None])).reshape(-1,3))

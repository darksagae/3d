# back of the right eye (nose on the right), diabetes. 0-20 healthy, 20-75 tiny red dots on the capillaries, 60-120 larger bleeds and yellow deposits near the centre, 125-185 wild new vessels grow from the disc, 190-239 they tear and blood sinks down in front of the retina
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
V2=np.array([(a,b) for a,b in [(-1.35,.32),(-.62,.62),(-1.22,-.55),(-.30,.35),(-1.60,-.20),(-.55,-.72),(.15,.55),(-1.05,.95),(.30,-.62),(-1.75,.62),(-.20,-.98),(-1.5,-.95),(1.55,.78),(1.62,-.95),(-.05,1.72),(-.35,-1.95),(.55,1.95),(.75,-1.85),(-.72,-.38),(-1.95,-.55)]])
MA=[(1-sm((np.hypot(x-a,z-b)-.022-.012*(i%3))/.014),22+2.6*i) for i,(a,b) in enumerate(V2)]
BL=[(1-sm((np.hypot((x-a)*(1+.3*(i%2)),z-b)*(1+.22*nz(P,6.,i+4))-w)/.03),62+6*i) for i,(a,b,w) in enumerate([(-1.45,.98,.105),(.42,.80,.085),(-.28,-1.32,.115),(-1.85,-1.05,.09),(1.75,.30,.08),(-.55,1.95,.10),(1.05,-1.55,.09)])]
EX=[]
for i in range(44): a=r.uniform(-.6,3.6); q=r.normal(.62,.09); c0=(M0[0]+q*math.cos(a),M0[1]+q*math.sin(a)); EX.append((1-sm((np.hypot(x-c0[0],z-c0[1])*(1+.25*nz(P,9.,i))-r.uniform(.014,.040))/.016),80+r.uniform(0,34)))
nm=F_('neo',(.90,.10,.06),bump=.05,coat=.6,rough=.25); NV=[]
for i in range(26):   # new vessels: thin loops in front of the disc
    a=i/26*2*np.pi+r.normal(0,.12); L=r.uniform(.55,1.15); pts=[D0+A_([math.cos(a),math.sin(a)])*.12]; d=a
    for _ in range(9): d+=r.normal(0,.55); pts.append(pts[-1]+A_([math.cos(d),math.sin(d)])*L/9)
    q=spl(pts,60); NV.append((obj(np.zeros((60*9,3)),grid(60,9),nm),q,r.uniform(.010,.017),126+r.uniform(0,22),r.uniform(.10,.22)))
def ringv(o,q,y,rr,n,fl=1.):
    Q=np.column_stack([q[:,0],y,q[:,1]]); T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[0,1.,0]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N); a=np.linspace(0,2*np.pi,n); setv(o,(Q[:,None]+rr[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+fl*np.sin(a)[None,:,None]*B[:,None])).reshape(-1,3))
for o,q,R,kind,_ in VS: R=R*.80; ringv(o,q,bowl(q[:,0],q[:,1])-R*(.35 if kind=='v' else 1.2)-.01,R,13,.55)
setv(S,np.column_stack([x,bowl(x,z)+.05*cup,z])); b0=paint(base,disc,(1.,.70,.38)); b0=paint(b0,cup,(.98,.86,.68)); b0=paint(b0,rimc*.35,(.40,.13,.07))
bn=150; bx=np.linspace(-1,1,bn); BX,BU=np.meshgrid(bx,np.linspace(0,1,60),indexing='ij'); BO=obj(np.zeros((bn*60,3)),grid(bn,60),F_('pre',(.36,.008,.012),bump=.04,coat=.75,rough=.18)); dm=ball(F_('pre'),2,(.045,.03,.06)); DR=[(inst(dm),r.uniform(),r.normal(0,1,2)) for _ in range(34)]
view=std((0,-13.0,.0),(0,0,-.55),lens=43,fs=20)
def frame(f):
    c=b0.copy()
    for w,t in EX: c=paint(c,w*ss(f,t,t+14),(.99,.86,.42))
    for w,t in BL: c=paint(c,w*ss(f,t,t+18),(.40,.012,.018))
    for w,t in MA: c=paint(c,w*ss(f,t,t+8),(.52,.012,.015))
    setc(S,c)
    for o,q,R,t,h in NV:
        g=ss(f,t,t+34); n=np.linspace(0,1,60)*max(g,.02)*59; Q=np.column_stack([np.interp(n,np.arange(60),q[:,k]) for k in (0,1)]); ringv(o,Q,bowl(Q[:,0],Q[:,1])-.05-h*np.linspace(0,1,60)*g,R*np.sqrt(np.clip(1.02-np.linspace(0,1,60)**6,0,1)),9); o.hide_render=g<=.01
    u=ss(f,198,238); hw=.2+1.05*u; dp=.05+.62*u; zt=-.72; xb=BX*hw+.55; zb=zt-BU*dp*np.sqrt(np.clip(1-BX**2,0,1)); yb=bowl(xb,zb)-.03-.12*np.sqrt(np.clip(1-BX**2,0,1))*np.sin(np.pi*np.clip(BU*.92+.05,0,1)); setv(BO,np.stack([xb,yb,zb],-1).reshape(-1,3)); BO.hide_render=f<198
    for o,u0,v in DR: t=188+u0*34; k=min(max((f-t)/18.,0),1); p0=D0+v*A_([.30,.22])-A_([.25,.1]); p1=A_([.55+.55*v[0]*.6,zt-.12]); p=p0*(1-k**1.6)+p1*k**1.6; put(o,(p[0],float(bowl(p[0],p[1]))-.24,p[1]),s=ss(k,0,.15)*(1-ss(k,.88,1))+1e-3,hide=k<=0 or k>=1)

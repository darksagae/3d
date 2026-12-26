# head and neck cut in the middle, face to the left. One swallow: tongue pushes, soft palate lifts, voice box rises, lid folds, upper gate opens, food passes behind the airway. 0..120 (0 and 120 match)
# MODE=stroke: water; palate and voice box hardly move, water enters the windpipe with bacteria, some into the nose. 0..160
exec(open(HERE+'/lib.py').read()); import cv2; from scipy.interpolate import CubicSpline
ST=os.environ.get('MODE')=='stroke'; T=160. if ST else 120.; r=R3(5); view=std((.2,-15.4,1.2),(-.15,0,-.45),fs=6.); backwall((.16,.07,.075),6.)
x0,x1,z0,z1=-4.6,4.6,-8.2,6.6; NX,NZ=560,900; xs,zs=np.linspace(x0,x1,NX),np.linspace(z0,z1,NZ); XX,ZZ=np.meshgrid(xs,zs,indexing='ij'); S=obj(np.zeros((NX*NZ,3)),grid(NX,NZ),vmat('hd',rough=.42,bump=.10,ns=6,coat=.35,mott=.06)); S.data.color_attributes.new('c','FLOAT_COLOR','POINT')
n1=nz(np.stack([XX,ZZ],-1).reshape(-1,2),1.6,3).reshape(XX.shape); n2=nz(np.stack([XX,ZZ],-1).reshape(-1,2),6,5).reshape(XX.shape); fibr=nz(np.stack([XX*1.2,ZZ*7],-1).reshape(-1,2),1.,9).reshape(XX.shape)
def sp(P,n=140,closed=True):
    P=A_(P); Q=np.vstack([P,P[:1]]) if closed else P; d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1)**.5)]; return CubicSpline(d,Q,bc_type='periodic' if closed else 'natural')(np.linspace(0,d[-1],n))
SC=16; tp=lambda P:np.round(np.c_[(A_(P)[:,1]-z0)/(z1-z0)*(NZ-1),(A_(P)[:,0]-x0)/(x1-x0)*(NX-1)]*SC).astype(np.int32)   # picture rows = x, columns = z
def fill(P): m=np.zeros((NX,NZ),np.uint8); cv2.fillPoly(m,[tp(P)],255,cv2.LINE_AA,4); return m/255.
def line(P,w): m=np.zeros((NX,NZ),np.uint8); cv2.polylines(m,[tp(P)],False,255,max(1,int(round(w/(x1-x0)*NX))),cv2.LINE_AA,4); return m/255.
blur=lambda m,s:cv2.GaussianBlur(m.astype(np.float32),(0,0),s)
FACE=sp([(-2.05,6.6),(-2.25,5.6),(-2.30,4.95),(-2.45,4.3),(-2.95,3.35),(-3.12,2.92),(-2.90,2.66),(-2.62,2.55),(-2.86,2.18),(-2.80,1.96),(-2.62,1.86),(-2.80,1.70),(-2.76,1.42),(-2.56,1.22),(-2.72,.72),(-2.50,.22),(-1.95,.02),(-1.35,-.25),(-1.12,-.85),(-1.28,-1.55),(-1.22,-2.6),(-1.30,-4.2),(-1.65,-6.0),(-2.4,-8.2)],300,False); HEAD=np.vstack([FACE,[[4.6,-8.2],[4.6,6.6]]]); mH=fill(HEAD); mSk=np.clip(line(FACE,.30),0,1)
TUR=[sp([(-1.95,z_),(-1.2,z_+.22),(-.2,z_+.16),(.05,z_-.02),(-.4,z_-.14),(-1.4,z_-.16)]) for z_ in (3.05,3.62)]
NOSE=sp([(-2.72,2.74),(-2.3,2.62),(-1.2,2.58),(-.1,2.62),(.60,2.60),(1.02,2.40),(1.12,2.95),(.85,3.45),(.1,4.15),(-1.0,4.40),(-1.9,4.25),(-2.45,3.45),(-2.78,3.0)]); VT=[(2.02+.10*math.sin(k*.6),4.0-1.12*k) for k in range(11)]
mV=sum(fill(sp([(x-.42,z+.40),(x+.42,z+.36),(x+.44,z-.40),(x-.40,z-.38)],80)) for x,z in VT); mSpC=fill(np.vstack([np.c_[[2.72+.10*math.sin(k*.3) for k in range(21)],np.linspace(6.6,-8.2,21)],np.c_[[3.02+.10*math.sin(k*.3) for k in range(21)],np.linspace(6.6,-8.2,21)][::-1]])); mBr=fill(sp([(-1.75,6.9),(-1.4,5.3),(.2,5.0),(1.6,5.2),(2.6,4.8),(3.3,4.4),(4.4,4.6),(4.7,7.2)],100)); mJ=fill(sp([(-2.52,1.05),(-2.22,1.25),(-2.08,.75),(-2.20,.34),(-2.42,.38)])); mT=fill(sp([(-2.42,2.32),(-2.22,2.32),(-2.24,1.90),(-2.36,1.80)]))+fill(sp([(-2.46,1.12),(-2.26,1.12),(-2.26,1.58),(-2.36,1.70)]))
STAT=dict(V=mV,C=mSpC,B=mBr,J=mJ,T=np.clip(mT,0,1),K=mSk,H=mH)
def lp(a,b,u): return A_(a)*(1-u)+A_(b)*u
PW=lambda z:1.10+.05*math.sin(z)     # back wall of the throat
def shapes(tg,pu,pal,lar,lid,ues,ob,obr,jaw):
    up=.62*lar; fw=-.16*lar; L=lambda P:A_(P)+A_([fw,up])
    # tongue: rest, tip pressed up, then base driven back
    tr=A_([(-2.12,1.72),(-1.75,2.02),(-1.1,1.98),(-.45,1.62),(-.02,1.02),(.08,.35),(-.02,-.20),(-.55,-.35),(-1.3,.05),(-1.95,.85)]); t1=A_([(-2.10,2.10),(-1.70,2.34),(-1.0,2.18),(-.40,1.60),(.02,1.02),(.10,.35),(.0,-.15),(-.55,-.35),(-1.3,.05),(-1.95,.95)]); t2=A_([(-2.08,2.12),(-1.65,2.36),(-.95,2.44),(-.18,2.22),(.50,1.62),(.78,.70),(.42,.02),(-.45,-.20),(-1.3,.10),(-1.95,.95)]); to=lp(lp(tr,t1,tg),t2,pu)
    pr=A_([(-.35,2.56),(.10,2.48),(.42,2.05),(.52,1.50),(.40,1.32),(.28,1.60),(.05,2.08),(-.35,2.34)]); p2=A_([(-.35,2.56),(.20,2.72),(.78,2.78),(1.14,2.60),(1.12,2.28),(.75,2.36),(.20,2.38),(-.35,2.34)]); so=lp(pr,p2,pal)
    hard=A_([(-2.40,2.56),(-1.2,2.60),(-.3,2.57),(-.3,2.35),(-1.2,2.40),(-2.1,2.30),(-2.40,2.34)])
    return dict(tongue=to,soft=so,hard=hard,mouth=A_([(-2.25,1.78),(-2.20,2.30),(-1.2,2.42),(-.2,2.40),(.40,2.42),(.75,1.7),(.6,.9),(-.4,.6),(-1.6,.9),(-2.2,1.3)]),
      phar=A_([(.36,2.62),(.95,2.66),(1.12,2.2),(1.13,1.2),(1.10,.2),(1.08,-.7+.3*lar),(.98,-1.32+.4*lar),(.72,-1.42+.4*lar),(.52,-1.0+.5*lar),(.10,-.55+.5*lar),(-.02,.05+.3*lar),(.05,.8),(.25,1.6)]),
      air=np.vstack([L([(.34,-.62),(.05,-.62),(-.30,-1.05),(-.42,-1.55)]),A_([(-.62,-2.3+up*.7),(-.66,-3.2),(-.72,-5.6),(-.86,-8.4),(.06,-8.4),(.14,-5.6),(.20,-3.2),(.18,-2.3+up*.7)]),L([(.20,-1.55),(.36,-1.15),(.52,-.86)])]),
      vent=L([(-.42,-1.44),(-.62,-1.52),(-.42,-1.62)]),cord=L([(-.52,-1.62),(-.16+.20*lid,-1.66),(-.16+.20*lid,-1.80),(-.52,-1.92)]),cord2=L([(.26,-1.60),(-.08+.10*lid,-1.66),(-.08+.10*lid,-1.80),(.26,-1.92)]),
      epi=(lambda b,a,l:np.vstack([b+np.outer(np.linspace(0,l,14),[math.cos(a),math.sin(a)])+np.outer(np.sin(np.linspace(0,np.pi,14))*(.16-.30*lid),[math.sin(a),-math.cos(a)])]))(A_([-.02+fw,-.62+up]),1.30*(1-lid)-.62*lid,1.05),
      ary=L([(.34,-.98),(.62,-.92),(.66,-1.35),(.50,-1.9),(.30,-1.9)]),crico=[L([(.30,-1.95),(.52,-1.95),(.52,-2.55),(.30,-2.5)]),L([(-.72,-2.05),(-.56,-2.05),(-.56,-2.32),(-.72,-2.32)])],thy=L([(-.98,-.95),(-.80,-.90),(-.62,-1.7),(-.82,-1.8)]),hyo=L([(-.62,-.30),(-.36,-.24),(-.34,-.44),(-.60,-.50)]),
      eso=(lambda zz:np.vstack([np.c_[.86-ww(zz,ues,ob,obr),zz],np.c_[.86+ww(zz,ues,ob,obr)*.55,zz][::-1]]))(np.linspace(-1.05,-8.4,120)))
def ww(z,ues,ob,obr): g=np.exp(-((z+1.55)/.45)**2); return .055+(.40*np.exp(-((z-ob)/.62)**4)*obr if ob is not None else 0)+.30*ues*g+.05*(1-g)*0
def paintall(P,wet=0):
    fl=lambda q:fill(sp(q)); mouth=fill(sp(P['mouth'])); phar=fill(sp(P['phar'])); air=fill(sp(P['air'],260)); eso=fill(P['eso']); nose=mN; A=np.maximum.reduce([mouth,phar,air,eso,nose,fl(P['vent'])]); lin=np.clip(blur(np.maximum.reduce([cv2.dilate(m,np.ones((9,9),np.uint8)) for m in (mouth,phar,nose,eso)]),1.),0,1); wall=np.clip(blur(cv2.dilate(eso,np.ones((25,25),np.uint8)),1.3),0,1); trw=np.clip(blur(cv2.dilate(air,np.ones((15,15),np.uint8)),1.),0,1)
    to,so,ha=fl(P['tongue']),fl(P['soft']),fill(P['hard']); ep=line(P['epi'],.17); co=np.maximum(fl(P['cord']),fl(P['cord2'])); ar=fl(P['ary']); ca=np.maximum.reduce([fl(P['crico'][0]),fl(P['crico'][1]),fl(P['thy'])]); hy=fl(P['hyo'])
    rings=np.zeros_like(A)
    for k in range(9): z=-2.75-.58*k; rings=np.maximum(rings,fl([(-.92-.02*k,z+.17),(-.74-.02*k,z+.17),(-.74-.02*k,z-.17),(-.92-.02*k,z-.17)]))
    front=np.maximum.reduce([to,so,ha,ep,co,ar,STAT['T']]); Ao=np.clip(A-front,0,1)
    c=np.broadcast_to(A_([.72,.33,.27]),(XX.size,3))*(1+.07*n1.ravel()+.012*n2.ravel())[:,None]; f=lambda c,m,col:paint(c,m.ravel(),col)
    c=f(c,np.clip((XX-1.4)/.6,0,1)*.7,(.66,.24,.20)); c=f(c,np.clip((XX-3.05)/.3,0,1)*.6,(.86,.66,.40)); c=f(c,STAT['B'],(.90,.70,.66)); c=f(c,STAT['B']*np.exp(-(np.sin(XX*3.1+1.6*np.sin(ZZ*2.3+.6*XX)+.8*n1)/.20)**2)*.6,(.62,.34,.34)); c=f(c,STAT['V'],(.94,.86,.70)); c=f(c,STAT['C'],(.95,.88,.62)); c=f(c,STAT['K'],(.60,.36,.24)); c=f(c,STAT['J'],(.94,.86,.70))
    c=f(c,wall,(.70,.22,.19)); c=f(c,trw*.9,(.88,.62,.56)); c=f(c,lin,(.92,.58,.52)); c=f(c,rings,(.84,.88,.90)); c=f(c,ca,(.82,.87,.90)); c=f(c,hy,(.95,.88,.72)); c=f(c,Ao,(.50,.20,.18)); c=f(c,ha,(.93,.84,.68)); c=f(c,so,(.90,.50,.45)); 
    te=np.clip(to-np.clip(cv2.erode(to.astype(np.float32),np.ones((9,9),np.uint8)),0,1),0,1); c=f(c,to,(.78,.34,.32)); c=f(c,to*np.clip(.5+fibr,0,1)*.35,(.62,.20,.19)); c=f(c,te,(.94,.62,.58)); c=f(c,ar,(.90,.58,.52)); c=f(c,ep,(.96,.80,.62)); c=f(c,co,(.97,.92,.88)); c=f(c,STAT['T'],(.97,.95,.88))
    for m in mTU: c=f(c,m,(.90,.52,.48))
    tm=np.maximum.reduce(mTU); D=blur(np.clip(Ao-tm,0,1),1.6); B=blur(front,2.2)*.10+blur(np.maximum.reduce([STAT['V'],ca,rings,hy]),2.)*.06+.005*n2; y=-B+.95*D; return c,y
mN=fill(NOSE); mTU=[fill(t) for t in TUR]
fb=inst(lump(7,1.,F_('fo',(.92,.74,.42),rough=.5,bump=.5,nscale=6,coat=.4),.10,5)); ox=beads(A_([[-.055,0,0],[.055,0,0]]),.07,F_('o2',(.70,.86,1.),coat=.6),l=2)
BR=CubicSpline(np.linspace(0,1,9),A_([(-3.9,2.45),(-2.55,2.80),(-1.3,2.80),(.2,2.95),(.88,2.1),(.70,.6),(.25,-.95),(-.10,-2.4),(-.40,-7.9)])); OX=[(inst(ox),r.uniform(),r.uniform(-1,1),r.uniform(0,6,3)) for _ in range(46)]
mo=ball(see('trv_',(.86,.90,.96),.0),2)
if ST:
    wt=ball(F_('wt',(.40,.68,.95),rough=.08,coat=1.,mottled=.04),3); ro=rodd(.10,.038,F_('rd',(.50,.30,.62)),.02); PF=CubicSpline(np.linspace(0,1,7),A_([(-1.35,2.18),(-.45,2.05),(.42,1.30),(.62,.30),(.62,-.55),(.86,-1.7),(.86,-7.8)])); PA=CubicSpline(np.linspace(0,1,7),A_([(-1.35,2.18),(-.45,2.05),(.42,1.20),(.50,.10),(.22,-.95),(-.10,-2.4),(-.38,-7.9)])); PN=CubicSpline(np.linspace(0,1,6),A_([(-1.35,2.18),(-.45,2.05),(.55,1.75),(.88,2.5),(.1,2.95),(-3.0,2.70)]))
    WT=[]
    for i in range(210): u=r.uniform(); p=(PA if u<.50 else PF if u<.90 else PN); WT.append((inst(wt),p,r.uniform(),A_([r.uniform(-1,1),r.uniform(-1,1)]),r.uniform(.07,.125),u<.50,u>=.90))
    RD=[(inst(ro),r.uniform(),A_([r.uniform(-1,1),r.uniform(-1,1)]),r.uniform(0,6,3)) for _ in range(46)]
PB=CubicSpline(np.linspace(0,1,9),A_([(-1.25,2.22),(-.62,2.16),(.12,1.72),(.66,.95),(.78,.10),(.74,-.75),(.77,-1.55),(.75,-3.2),(.75,-8.6)]))
def frame(f):
    a=.35 if ST else 1.
    if not ST:
        kb=np.interp(f,[0,14,40,52,64,76,104,120],[-.02,0,.10,.36,.62,.76,1.,1.]); tg=ss(f,8,26)*(1-ss(f,84,108)); pu=ss(f,34,54)*(1-ss(f,72,96)); pal=ss(f,30,42)*(1-ss(f,76,94)); lar=ss(f,36,50)*(1-ss(f,76,98)); lid=ss(f,40,52)*(1-ss(f,76,92)); ues=ss(f,50,60)*(1-ss(f,74,86)); p=PB(max(kb,0)); ob=float(p[1]) if kb>.62 else None; obr=ss(kb,.60,.72)
        sq=1+.35*(kb>.3)*sm((kb-.3)/.2); vis=ss(f,1,9); put(fb,(p[0],-.10,p[1]),(0,2.5*kb,0),hide=f<1 or kb>=.995); fb.scale=(.36*vis/sq,.32*vis,.34*vis*sq)
        stop=ss(f,24,32)*(1-ss(f,88,100)); ph=(np.interp(f,[0,28,94,120],[0,.36,.64,1.])); 
    else:
        w=2*np.pi*f/T; tg=ss(f,8,26)*(1-ss(f,120,150)); pu=.45*ss(f,26,56)*(1-ss(f,104,140)); pal=.25*ss(f,30,48)*(1-ss(f,110,140)); lar=.22*ss(f,40,60)*(1-ss(f,110,140)); lid=.12*ss(f,40,60)*(1-ss(f,110,140)); ues=.55*ss(f,60,74)*(1-ss(f,124,146)); ob,obr=-1.9,.35*ues; hide(fb,True); ph=f/T; stop=.4*ss(f,40,60)
        for o,p,u,j,s,isA,isN in WT:
            t=(f-24-70*u)/(52. if isN else 62.); h=A_([-1.35+.55*j[0]*1.0,2.24+.05*j[1]]); k=max(t,0)**1.25; q=p(min(k,1.)); wd=np.interp(k,[0,.1,.3,.5,.65,1],[.30,.16,.16,.13,.18,.26])*(.35 if (not isA and not isN and k>.75) else 1); x=h*(1-sm(k/.12))+(q+j*wd*(.6 if isN else 1))*sm(k/.12); put(o,(x[0],-.16+.30*j[0]*min(1,k*4),x[1]),s=s*ss(f,0+8*u,8+8*u)*(1-ss(k,.93,1.))+1e-3,hide=k>=1)
        for o,u,j,rt in RD:
            t=(f-34-66*u)/64.; k=max(t,0)**1.2; q=PA(min(k,1)); put(o,(q[0]+j[0]*.18,-.42+.1*j[1],q[1]+j[1]*.2),rt+A_([0,f*.06,0]),s=ss(k,.14,.24)*(1-ss(k,.93,1))+1e-3,hide=t<=0 or k>=1)
    c,y=paintall(shapes(tg,pu,pal,lar,lid,ues,ob,obr,0)); y=np.where(STAT['H']>.5,y,9.+0*y); setv(S,np.stack([XX,y,ZZ],-1).reshape(-1,3)); setc(S,np.clip(c,0,1))
    for o,u,j,rt in OX: k=(u+2*ph)%1; q=BR(k); put(o,(q[0]+j*.14,-.02+.2*j,q[1]+.06*j),rt+A_([0,5*k*2*np.pi*0+ph*2*np.pi,0]),s=.85*min(1,10*k,10*(1-k))*(1-stop)+1e-3,hide=stop>.98)

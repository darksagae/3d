# skin, cut open, with naked nerve endings. MODE burn 0-159: hot oil lands, skin reddens, a blister rises, light runs down the nerves
# MODE sore 0-179: the damaged cells send out prostaglandins, vessels widen, a sleeve touches and the nerves fire | MODE calm 0-219: cool water, ibuprofen, the alarm fades, the skin settles
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','burn'); q=R3(8); X=np.linspace(-4.2,4.2,420); ZS=lambda x,y=0:1.55+.035*np.sin(3.1*x+1.3*y)+.02*np.sin(7*x-2*y); BL=lambda x:1.08+.16*np.sin(x*5.2+.6); YF=-.6
nz_=250; T=np.linspace(0,1,nz_); s0=ZS(X,YF); Xg=np.repeat(X[:,None],nz_,1); Zg=s0[:,None]-T[None]*11.; x,z=Xg.ravel(),Zg.ravel(); n=nz(np.column_stack([x,z]),1.4,3); n2=nz(np.column_stack([x,z]),6,5); c=np.tile(A_([.84,.52,.46]),(len(x),1))*(1+.08*n+.05*n2)[:,None]; c=paint(c,sm((z-BL(x))/.05),(.50,.27,.18)); c=paint(c,np.exp(-((z-BL(x))/.05)**2)*.8,(.20,.09,.06)); c=paint(c,sm((-2.6+.15*np.sin(2*x)-z)/.10),(.92,.76,.40)); FC=cmesh('fc',np.column_stack([x,0*x+YF,z]),grid(420,nz_),np.clip(c,0,1),vmat('sknf',rough=.5,bump=.16,ns=8,coat=.2,mott=.06)); FV=np.column_stack([x,0*x+YF,z])
Y=np.linspace(YF,5.2,150); Xt,Yt=np.meshgrid(X,Y,indexing='ij'); xt,yt=Xt.ravel(),Yt.ravel(); tc=np.tile(A_([.40,.215,.14]),(len(xt),1))*(1+.09*nz(np.column_stack([xt,yt]),3.5,4)+.05*nz(np.column_stack([xt,yt]),11,6))[:,None]; TV=np.column_stack([xt,yt,ZS(xt,yt)]); tm=vmat('sknt',rough=.5,bump=.30,ns=16,coat=.15,mott=.06); TP=cmesh('tp',TV,grid(420,150),tc,tm)
rt=np.hypot(xt/2.0,(yt-.35)/1.35)+.10*nz(np.column_stack([xt,yt]),1.6,9); rf=np.hypot(x/2.0,.7)+.05*n; BC=[(-.75,.05,.75,.42),(.85,.35,.60,.34),(-.1,1.35,.5,.28)]
bump=lambda a,b:np.max([h*np.clip(1-((a-p)**2+(b-r)**2)/w**2,0,1)**.7 for p,r,w,h in BC],0); bt,bf=bump(xt,yt),bump(x,0*x+YF)
def P_(K,n=60): K=A_(K); return _PI(np.linspace(0,1,len(K)),K)(np.linspace(0,1,n))
vs=F_('cap',(.72,.16,.12),bump=.2,coat=.5); inst(tubed(P_([[-5,YF,-1.95],[-2,YF,-1.85],[0,YF,-2.0],[2,YF,-1.88],[5,YF,-1.95]],90),.16,F_('art',(.70,.12,.09),bump=.2,coat=.5),14)); inst(tubed(P_([[-5,YF,-2.36],[-1.5,YF,-2.45],[1,YF,-2.32],[5,YF,-2.4]],90),.19,F_('ven',(.36,.12,.24),bump=.2,coat=.5),14)); LO=[]; LT=[]
for i,x0 in enumerate((-3.5,-2.3,-1.05,.35,1.75,3.1)):
    K=P_([[x0-.18,YF-.06,-1.85],[x0-.22,YF-.06,-.4],[x0-.16,YF-.06,.55],[x0,YF-.06,.82],[x0+.16,YF-.06,.55],[x0+.24,YF-.06,-.5],[x0+.2,YF-.06,-2.3]]); LO.append(K); o=obj(np.zeros((60*10,3)),grid(60,10),vs); LT.append((o,K))
def tubeV(K,r,m=10): t=np.gradient(K,axis=0); t/=np.linalg.norm(t,axis=1)[:,None]; N=np.cross(t,[0,1,0]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(t,N); g=np.linspace(0,2*np.pi,m); return (K[:,None]+r*(np.cos(g)[None,:,None]*N[:,None]+np.sin(g)[None,:,None]*B[:,None])).reshape(-1,3)
# nerves: trunks from below, branches ending naked between the skin cells
nm=F_('nrv',(.96,.86,.50),coat=.4,bump=.1); sp=ball(glow('spk',(1.,.58,.14),2.4),3); NB=[]; YN=YF-.10
for x0,ends in ((-1.75,(-2.75,-2.0,-1.45)),(.98,(-.35,.75,1.25)),(2.65,(2.25,2.75,3.45))):
    base=[[x0*.55+.2,YN,-6.5],[x0*.62+.1,YN,-4.2],[x0*.85,YN,-1.6],[x0,YN,-.35]]; inst(tubedr(P_(base,80),np.linspace(.085,.065,80),nm,10))
    for e in ends:
        K=P_([[x0,YN,-.45],[x0+(e-x0)*.45,YN,.15],[e-.05,YN,.62],[e+.04,YN,1.0],[e,YN,1.30]],50); inst(tubedr(K,np.linspace(.055,.020,50),nm,8)); inst(ball(nm,2),K[-1],s=.036); NB.append(np.vstack([K[::-1],P_(base[::-1],70)[2:]]))
PU=[[inst(sp) for _ in range(3)] for _ in NB]; rb=rbcd(.080); FL=[(inst(rb),LO[i%6],q.uniform(),q.uniform(0,6,3)) for i in range(40)]
pg=molecule('pge2',(.93,.40,.20),.038,r=.75,b=.30); PGs=[]
for i in range(26): a=A_([q.uniform(-1.7,1.7),YF-.14,q.uniform(.75,1.35)]); e=NB[int(np.argmin([abs(k[0][0]-a[0])+q.uniform(0,.8) for k in NB]))]; PGs.append((inst(pg),a,A_([e[0][0]+q.uniform(-.5,.5),YF-.22,q.uniform(-.75,1.1)]),q.uniform(0,45),q.uniform(0,6,3)))
ib=molecule('ibuprofen',(.42,.72,.36),.058,r=.72,b=.28); IB=[(inst(ib),LO[1+i%4],A_([-1.6+3.3*((i*.618)%1),YF-.24,-.7+1.75*((i*.37)%1)]),q.uniform(0,34),q.uniform(0,6,3)) for i in range(10)]
oil=see('oil',(.95,.66,.16),.62,rough=.05,coat=1.); OD=inst(ball(oil,4)); a_=np.linspace(0,2*np.pi,60); sl=see('slv',(.24,.42,.62),1.,rough=.7,coat=0); gx=np.linspace(-1.9,1.9,150); gy=np.linspace(-.35,3.2,90); Gx,Gy=[u.ravel() for u in np.meshgrid(gx,gy,indexing='ij')]; SL=obj(np.column_stack([Gx,Gy,0*Gx]),grid(150,90),sl)
wm=see('wat',(.55,.80,1.),.26,rough=.05,coat=1.); WS=obj(TV,grid(420,150),wm); JET=obj(np.zeros((40*24,3)),grid(40,24),wm)
view=std((.3,-12.4,5.2),(0,.4,.1),fs=2.6); hl=cyc.area('hot',(0,-1.5,4.5),(0,.5,1.5),1.5,0,(1.,.45,.15))
def frame(f):
    v_=ss(f,0,150); view((.3+.5*v_,-12.0+.3*v_,5.0+.5*v_),(0,.5,-.25))
    if MD=='burn': red=ss(f,42,120); bl=ss(f,70,150); infl=red*.6
    elif MD=='sore': red=1.; bl=1.; infl=.6+.4*ss(f,10,90)
    else: red=1-.62*ss(f,70,215); bl=1-.78*ss(f,60,215); infl=1-.85*ss(f,90,190)
    C=paint(tc,red*.80*(1-sm((rt-.55-.35*infl)/.35)),(.66,.13,.09)); C=paint(C,.55*bl*sm(bt/.10),(.86,.56,.42)); V=TV.copy(); V[:,2]+=bl*bt; setv(TP,V); setc(TP,C)
    D=paint(c,.55*infl*(1-sm((np.hypot(x/2.6,(z-1.0)/2.4)-.55)/.45))*(1-sm((z-BL(x))/.05)),(.80,.17,.14)); w=FV.copy(); up=sm((z-BL(x)+.02)/.07); w[:,2]+=bl*bf*up; D=paint(D,bl*np.minimum(1,bf/.08)*np.exp(-((z-BL(x)-.015)/.045)**2),(.93,.80,.46)); setv(FC,w); setc(FC,np.clip(D,0,1)); TP.data.update(); FC.data.update()
    for o,K in LT: setv(o,tubeV(K,.048+.040*infl*math.exp(-(K[0,0]/2.6)**2)))
    for o,K,u,r in FL: s=(u+f/80.)%1; put(o,K[int(s*59)]+A_([0,-.075,0]),r+f*.05)
    per=dict(burn=44,sore=40,calm=52)[MD]
    for i,(K,P) in enumerate(zip(NB,PU)):
        near=math.exp(-(K[0][0]/2.1)**2)
        for j,o in enumerate(P):
            t0=dict(burn=44,sore=6,calm=-50)[MD]+per*j+7*(i%4)+(6 if i>5 else 0); 
            if MD=='sore' and j==2: t0=108+3*(i%4)
            if MD=='calm' and j==2: t0=400
            u=(f-t0)/64.; r_=.085*math.sin(np.pi*np.clip(u,0,1))**.4*(1 if (near>.25 or (MD=='sore' and j==2)) else 0); put(o,K[int(np.clip(u,0,1)*(len(K)-1))]+A_([0,-.05,0]),s=max(r_,1e-3),hide=r_<.006)
    for o,a,b,t,h in PGs:
        if MD=='burn': hide(o,True); continue
        e=ss(f,t,t+50) if MD=='sore' else 1.; g=ss(f,t,t+8) if MD=='sore' else 1-ss(f,96+1.6*t,112+1.6*t); put(o,a*(1-e)+b*e+.05*A_([math.sin(f*.06+h[0]),0,math.cos(f*.05+h[1])]),h+f*.012,s=max(g,.01),hide=g<.02)
    for o,K,b,t,h in IB:
        if MD!='calm': hide(o,True); continue
        t0=60+t; u=np.clip((f-t0+34)/34.,0,1); e=ss(f,t0-4,t0+30); p=K[int((.45*u)*59)]+A_([0,-.16,0]); put(o,p*(1-e)+b*e+.05*e*A_([math.sin(f*.06+h[0]),0,math.cos(f*.05+h[1])]),h+f*.015,s=max(ss(f,t0-34,t0-24),.01),hide=f<=t0-34)
    if MD=='burn':
        fz=np.clip((f-10)/28.,0,1); m=ss(f,37,58); fade=1-ss(f,96,140); zc=5.6-3.75*fz**2; r=.42; put(OD,(0,.1,zc*(1-m)+1.60*m),s=(r+1.25*m,r+.70*m,(r*1.15)*(1-m)+.09*m),hide=fade<.02); alpha_of(oil,.62*fade); hl.data.energy=110*ss(f,36,50)*(1-ss(f,80,130))
    else: hide(OD,True); hl.data.energy=0
    if MD=='sore': d=ss(f,72,110)-.75*ss(f,146,176); z_=ZS(Gx,Gy)+bump(Gx,Gy)+.07+3.4*(1-d)+.10*np.sin(Gx*3.2+Gy*.8)*(1-.6*d)+.012*np.sin(Gx*46)+.012*np.sin(Gy*46)+.25*np.clip(np.abs(Gx)-1.4,0,1)**2*(1-d); setv(SL,np.column_stack([Gx,Gy,z_])); hide(SL,d<.01)
    else: hide(SL,True)
    k=ss(f,2,14)*(1-ss(f,62,82)) if MD=='calm' else 0; hide(WS,k<.02); hide(JET,k<.02)
    if k>=.02:
        W=TV.copy(); W[:,2]+=bl*bt+.10*k*np.clip(1.25-.12*np.hypot(xt,yt-.8)**1.2,.02,1)+.025*np.sin(np.hypot(xt,yt-.8)*7-f*.45); setv(WS,W); alpha_of(wm,.28*k); zz=np.linspace(6.8,1.65,40); g=np.linspace(0,2*np.pi,24); R=(.24+.03*np.sin(zz*3+f*.5)+.35*np.exp(-(zz-1.65)*4))*k; setv(JET,np.stack([R[:,None]*np.cos(g)-.02*np.sin(zz*2+f*.3)[:,None],.8+R[:,None]*np.sin(g),np.repeat(zz[:,None],24,1)],-1).reshape(-1,3))

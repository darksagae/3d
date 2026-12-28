# hookworm on the bowel lining (0-160): it bites a villus and drinks (0-84), lets go and bites the next one (88-120), the old bite keeps bleeding
exec(open(HERE+'/lib.py').read()); r=R3(12); vi=F_('vil',(.82,.34,.30),bump=.35,nscale=7,mottled=.25,coat=.35); flo=F_('flo',(.70,.26,.23),bump=.5,nscale=3,coat=.3); VL=[]
def villus(L,R,sd): u=np.linspace(0,1,44); q=R3(sd); return tubedr(np.column_stack([.12*np.sin(u*2.4+sd)*u*2,.10*np.sin(u*2+sd)*u,u*L]),R*np.sqrt(np.clip(1-np.clip((u-.72)/.28,0,1)**2.4,.0004,1))*(1+.05*np.sin(u*26+sd)),vi,26)
ZF=-3.9; X=np.linspace(-7,7,80); Y=np.linspace(-1.6,6,50); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); obj(np.stack([Xg,Yg,ZF+.12*np.sin(Xg*2)+.1*np.sin(Yg*2.4)],-1).reshape(-1,3),grid(80,50)[:,::-1],flo); obj(np.stack([Xg,np.full_like(Xg,-1.6),ZF+.05-(Yg+1.6)*.6],-1).reshape(-1,3),grid(80,50),flo)
MS=[villus(3.3,.52,i) for i in range(6)]; FRONT=[(-2.95,-.55),(-1.35,-.75),(.45,-.60),(2.15,-.75),(3.75,-.5)]
for i,(x,y) in enumerate(FRONT): inst(MS[i%6],(x,y,ZF-.05),(0,0,0),1.)
for j,yy in enumerate((.75,2.1,3.5,4.9)):
    for i,xx in enumerate(np.arange(-5.4,5.6,1.45)): inst(MS[(i*2+j)%6],(xx+.7*(j%2)+r.uniform(-.15,.15),yy+r.uniform(-.2,.2),ZF),(r.uniform(-.08,.08),r.uniform(-.1,.1),r.uniform(0,6)),r.uniform(.92,1.12))
skw=see('wsk',(.90,.80,.66),.40,rough=.3,coat=.5); gut=F_('wgu',(.42,.03,.03),bump=.2,coat=.3); mth=F_('wmo',(.80,.62,.42),bump=.2,coat=.4); too=F_('wto',(.30,.16,.07),rough=.3,coat=.5); NW=150
def tb(n,k,m): return obj(np.zeros((n*k,3)),grid(n,k),m)
W1,W2=tb(NW,25,skw),tb(NW,17,gut); HD=empty(); inst(ball(mth,4,(.27,.27,.30),b=.03),(0,0,.05),par=HD); cup=np.linspace(0,1,14); inst(tubedr(np.column_stack([0*cup,0*cup,-.10-.22*cup]),.20+.05*np.sin(np.pi*cup)-.02*cup,mth,22),par=HD); [inst(tubedr([[.13*math.cos(a),.13*math.sin(a),-.24],[.10*math.cos(a),.10*math.sin(a),-.34],[.05*math.cos(a),.05*math.sin(a),-.42]],[.05,.035,.004],too,8),par=HD) for a in (.4,1.4,2.4,3.5,4.6,5.7)]
B1=A_([.35,-1.02,-.72]); B2=A_([2.10,-1.18,-.95]); RM=rbcd(.115); DP=[(inst(RM),i,r.normal(0,1,3),r.uniform(0,6,3)) for i in range(120)]; POOL=[inst(ball(F_('bld',(.40,.012,.015),rough=.2,bump=.1,coat=.7),4,(1,1,.35),b=.08,seed=k)) for k in (1,2)]
view=std((.8,-12.2,2.4),(.1,0,-.1),fs=1.4); th=np.arange(25)/24*2*np.pi; th2=np.arange(17)/16*2*np.pi
def swp(C,R,th):
    T=np.gradient(C,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[0,1,0]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N); return (C[:,None]+R[:,None,None]*(np.cos(th)[None,:,None]*N[:,None]+np.sin(th)[None,:,None]*B[:,None])).reshape(-1,3)
def frame(f):
    mv=ss(f,88,120); h=B1*(1-mv)+B2*mv+A_([0,-.25*math.sin(np.pi*mv),1.15*math.sin(np.pi*mv)]); pull=.06*math.sin(f*.35)*(1-math.sin(np.pi*mv)); h=h+A_([0,0,.42+pull])
    u=np.linspace(0,1,NW); s=u*7.0; ph=f*.045; C=np.column_stack([h[0]-.10*np.sin(s*.9)-.55*s*.55+.42*np.sin(s*1.25+ph)*np.clip(s/1.2,0,1),h[1]-.30*np.sin(s*.8)-.05*s,h[2]+.62*np.minimum(s,3.0)+.62*np.sin(np.clip(s-1.0,0,6)*.62)*1.2+.16*np.sin(s*1.9-ph*1.3)*np.clip(s/1.5,0,1)-.20*np.clip(s-3.2,0,9)])
    rad=.27*np.sqrt(np.clip(1-u**9,.0004,1))*(1-.35*u**3)*(.80+.2*np.clip(s/.8,0,1)); setv(W1,swp(C,rad,th)); fill=ss(f,0,70)*.35+.65; setv(W2,swp(C,rad*(.46+.16*np.sin(s*4.2-f*.42)*fill)*np.clip(1-(u/.96)**14,.02,1),th2))
    d=C[3]-C[0]; tilt=math.atan2(d[0],d[2]); put(HD,C[0]+A_([0,0,-.02]),(0,tilt,f*.02*0))
    for k,(o,B,t0) in enumerate(((POOL[0],B1,10),(POOL[1],B2,122))): g=ss(f,t0,t0+70); put(o,B+A_([.03,-.02,-.12-.10*g]),(0,0,0),(.05+.34*g,.05+.16*g,.05+.42*g),hide=f<t0)
    for o,i,v,rt in DP:   # drops of blood leave the bites: a few beside the mouth, many after it has gone
        two=i%5==0; B=B2 if two else B1; t0=(122+i*.32) if two else (14+i*1.18 if i<62 else 90+(i-62)*1.12); d=f-t0; e_=max(0,d); u=1-math.exp(-e_/20.); put(o,B+A_([(.30*v[0]+.10)*u+.010*e_,-.18-.10*abs(v[1]),-.25*u-.016*e_-.05*v[2]]),rt+.04*e_,s=min(1,e_/6.)+1e-3,hide=d<=0)
